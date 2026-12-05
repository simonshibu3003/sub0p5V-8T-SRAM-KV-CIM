#!/usr/bin/env python3
"""
Step 8: energy, latency and throughput of GPT-2 small decoding with its KV cache in the 0.45 V 8T CIM tiles.

    python step8_energy.py --smoke          # tiny random GPT-2, stand-in numbers, checks the code
    python step8_energy.py                  # GPT-2 small, 4 WikiText-2 windows, all 144 heads (a few minutes)
    python step8_energy.py --windows 8
    python step8_energy.py                             # the chosen design: 0.45 V, always on, yield at NBL 110 mV / 200 ps
    python step8_energy.py --vdds 0.45 0.50            # operating-voltage comparison (studied 2 Dec 2026, not chosen)
    python step8_energy.py --with-retention            # add idle-layer retention (rejected: hold failures, see report)

Inputs (defaults are the files of this project):
  logic_char.json               step 6 cell energies / delays / leakage (this folder)
  ../step7_array/macro_results.csv   step 7 macro model ('8T-RW final' rows: 0.45 V, NBL 110 mV, 128 rows)
  gpt2_kv_cim_results.json      optional: the KVTile8 replay - its per-step counters are re-derived here and must match
  ../step7_array/retention_char.json   retention leakage + hold failures of idle tiles (retention_char.py)
  ../step7_array/disturb_tr_out/       Monte Carlo yield per VDD (mc_disturb_tr.py) - best NBL / pulse found here
RETENTION MODE  While a layer is not being computed, its 12 tiles keep their data at VRET: the array supply drops to
  VRET, periphery and CIM logic are power-gated (residual GATE_RES of their leakage). A tile is at full VDD during
  its own layer and the layer before (pre-wake, so no latency is added). Wake energy = C_rail x VDD x (VDD - VRET)
  per tile per token with C_rail = 1 fF per cell (assumption). VRET is the lowest measured value whose hold failures
  stay below 10 % of the yield budget at 27 and 85 C, unless --vret is given. Off unless --with-retention or --vret.
YIELD COLUMN  By default the Monte Carlo point of the macro's own design (its NBL, T_NBL 200 ps, T0 50 ps), e.g. the
  0.45 V final design NBL 110 mV; --mc-point best picks the point that minimises the worse of 27 and 85 C instead.

HOW IT WORKS
  1. GPT-2 runs in INT8-tile mode over N WikiText-2 test windows. For every layer, head and decode step (= query
     position, n = tokens in the cache) the exact KVTile8 counters are computed from p in closed form:
       q.K^T cycles = min(n, 128);   p.V cycles = number of (p bit, group) pairs with at least one 1 among the group's
       8 tokens;   read-wordline pulses = number of 1 bits in p (each pulse happens in all 4 banks).
     Checked against the step-by-step KVTile8 replay (gpt2_kv_cim_results.json) when it is present.
  2. Energy per decode step per tile = writes + q.K^T reads and MACs + softmax + p.V pulses, adder trees, accumulators
     + recombine + tile I/O.  Latency per token = sum over layers of the slowest head's cycles x the cycle time.
  3. Leakage: every tile (array + periphery from step 7, CIM logic from step 6 x cell counts) leaks the whole time.
  4. Baseline for comparison: the same SRAM read conventionally (every K and V row through the macro's normal 128-bit
     access, one access per cycle) with the same MAC hardware outside.
ASSUMPTIONS (all flagged in the output; change the constants below)
  Multiplier 8x8 = 64 AND2 + 56 FA; 16-product lane tree = 255 FA-ops; 4-bank reduction = 66 FA-ops; recombine =
  64 x 8 x 26 FA-ops (energies from the step-6 cells, random-activity values).  Softmax unit energy = 0 (not designed
  yet; sensitivity printed); softmax adds ceil(n/8) cycles (online max/sum during q.K^T, one normalise pass after).
  K and V written in one cycle. MAC pipeline fill ignored. Logic area = transistors x LOGIC_UM2_PER_T.
  Tile I/O per token: q, k, v in (12 x 128-bit) and 64 outputs x 26 bit out (13 x 128-bit) through the H-tree.
"""
import os, sys, math, json, csv, argparse, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BANKS, COLS, SUBS, ROWS = 4, 128, 8, 128
N_TREE8, N_ACC, N_DFF_ACC = BANKS * COLS, BANKS * COLS, BANKS * COLS * 18
N_LANES, N_MULT = BANKS * SUBS, BANKS * SUBS * 16
MULT_AND, MULT_FA = 64, 56
LANE_TREE_FA, REDUCE_FA, RECOMB_FA = 255, 66, 64 * 8 * 26
N_RWL_DRIVERS = BANKS * 16 * ROWS                    # every read wordline of the tile has a (level-shifted) driver
IO_ACCESSES = 12 + 13
E_SOFTMAX_PER_SCORE = 0.0                            # J  (unit not designed yet)
LOGIC_UM2_PER_T = 3 * 0.446 / 8                      # um^2 per logic transistor: 3x the 8T cell's area per transistor
LOGIC_T = N_TREE8 * 266 + N_ACC * (414 + 18 * 18) + N_MULT * (MULT_AND * 6 + MULT_FA * 28) + \
          N_LANES * LANE_TREE_FA * 28 + SUBS * REDUCE_FA * 28


# ===================================================================================== inputs
def load_logic(path, vdd):
    R = json.load(open(path))["results"]
    def g(cell, corner, T, f):
        x = R.get(f"{cell}|{vdd:.2f}|{corner}|{T}")
        if x is None or "error" in x:
            raise KeyError(f"{cell} {vdd} {corner} {T} missing in {path}")
        return x[f]
    cells = ["INV", "NAND2", "AND2", "XOR2", "HA", "FA", "TREE8", "ACC18", "DFF", "RWLDRV"]
    E = {c: g(c, "tt", 27, "energy") for c in cells}
    leak = {(c, k, T): g(c, k, T, "leakage") for c in cells for k, T in (("tt", 27), ("ff", 85))}
    worst_delay = {}
    for c in cells:
        worst_delay[c] = max(R[k]["delay"] for k in R if k.startswith(c + f"|{vdd:.2f}|") and "delay" in R[k]
                             and not math.isnan(R[k]["delay"]))
    return E, leak, worst_delay


def load_macro(path, vdd):
    """'8T-RW final' rows (0.45 V design point) if they match vdd, else the regular 8T-RW rows at that VDD."""
    allr = list(csv.DictReader(open(path)))
    rows = [r for r in allr if r["design"] == "8T-RW final" and r["rows"] == "128" and abs(float(r["vdd"]) - vdd) < 1e-6]
    if not rows:
        rows = [r for r in allr if r["design"] == "8T-RW" and r["rows"] == "128" and abs(float(r["vdd"]) - vdd) < 1e-6]
    if not rows:
        sys.exit(f"no 8T-RW 128-row rows at {vdd} V in {path} - rerun macro_model.py (step 7)")
    def num(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return v
    return {int(float(r["temp_C"])): {k: num(v) for k, v in r.items()} for r in rows}


# ===================================================================================== counters (closed form = KVTile8)
def counters_from_p(p_int):
    """p_int: torch (H, T, T) of exact integers 0..255 (row i = decode step with n = i+1 tokens).
       Returns numpy (H, T) arrays: p.V cycles, read-wordline pulses (per bank)."""
    import torch
    H, T, _ = p_int.shape
    P = torch.zeros(H, T, SUBS * ROWS, dtype=torch.uint8)
    P[:, :, :T] = p_int.to(torch.uint8)
    P = P.view(H, T, SUBS, ROWS)                        # token t = s*128 + r
    cyc = torch.zeros(H, T, dtype=torch.int64)
    pulses = torch.zeros(H, T, dtype=torch.int64)
    for b in range(8):
        Bb = (P >> b) & 1
        cyc += Bb.amax(dim=2).sum(dim=-1).to(torch.int64)          # groups (rows r) with any 1 among the 8 subarrays
        pulses += Bb.sum(dim=(2, 3)).to(torch.int64)
    return cyc.numpy(), pulses.numpy()


def collect(model, attn, wins, forward):
    """Runs GPT-2 in INT8-tile mode; returns cyc_pv[w][L] (H, T) and pulses[w][L] (H, T)."""
    import torch
    out = []
    for w in wins:
        rec = {}
        attn.on_p = lambda L, p, rec=rec: rec.__setitem__(L, counters_from_p(p))
        with torch.no_grad():
            forward(model, w, attn)
        attn.on_p = None
        out.append(rec)
    return out


# ===================================================================================== energy / latency model
def per_op_energies(E, macro27):
    m = macro27
    e = {}
    e["rwl_pulse"] = E["RWLDRV"] + E["NAND2"]
    e["row_read"] = m["E_rd_bitline_pJ"] * 1e-12 + m["E_rd_sense_pJ"] * 1e-12 + e["rwl_pulse"]   # one bank, 128 columns
    e["row_write"] = (m["E_wr_bitline_pJ"] + m["E_wr_nbl_gen_pJ"] + m["E_wr_wordline_pJ"]) * 1e-12
    e["mult8"] = MULT_AND * E["AND2"] + MULT_FA * E["FA"]
    e["score_mac"] = 64 * e["mult8"] + BANKS * LANE_TREE_FA * E["FA"] + REDUCE_FA * E["FA"]
    e["pv_cycle_logic"] = N_TREE8 * E["TREE8"] + N_ACC * E["ACC18"] + N_DFF_ACC * E["DFF"]
    e["recombine"] = RECOMB_FA * E["FA"]
    e["io_access"] = m["E_rd_periph_pJ"] * 1e-12
    e["conv_read"] = m["E_read_pJ"] * 1e-12                         # conventional 128-bit macro read (with H-tree)
    return e


def tile_step(n, cyc_pv, pulses, e):
    """Energy (J) and cycles of one decode step of one tile with n tokens in the cache."""
    E = dict(write=2 * BANKS * e["row_write"],
             qk_reads=n * BANKS * e["row_read"],
             qk_mac=n * e["score_mac"],
             softmax=n * E_SOFTMAX_PER_SCORE,
             pv_pulses=pulses * BANKS * e["row_read"],
             pv_logic=cyc_pv * e["pv_cycle_logic"],
             recombine=e["recombine"],
             io=IO_ACCESSES * e["io_access"])
    cyc = 1 + min(n, ROWS) + math.ceil(n / 8) + cyc_pv
    return E, cyc


def conv_step(n, e):
    E = dict(kv_reads=2 * n * BANKS * e["conv_read"], qk_mac=n * e["score_mac"], pv_mac=n * 64 * e["mult8"],
             softmax=n * E_SOFTMAX_PER_SCORE, write=2 * BANKS * e["row_write"], io=IO_ACCESSES * e["io_access"])
    cyc = 2 * BANKS + 2 * n * BANKS + math.ceil(n / 8)
    return E, cyc


def logic_leak(leak, key):
    k, T = key
    L = lambda c: leak[(c, k, T)]
    return (N_TREE8 * L("TREE8") + N_ACC * L("ACC18") + N_DFF_ACC * L("DFF") + N_MULT * (MULT_AND * L("AND2") + MULT_FA * L("FA"))
            + (N_LANES * LANE_TREE_FA + SUBS * REDUCE_FA) * L("FA") + N_RWL_DRIVERS * L("RWLDRV"))


def _ppf(p):
    from statistics import NormalDist
    return NormalDist().inv_cdf(min(max(p, 1e-300), 1 - 1e-16))


def load_mc_yield(mc_dir):
    """Best transient design point per VDD from mc_disturb_tr.py results: the (T_NBL, NBL) that minimises the worse of
       the 27 C and 85 C P_cell. Returns {vdd: dict(p={27: P, 85: P}, point='...')}."""
    out = {}
    if not os.path.isdir(mc_dir):
        return out
    sys.path.insert(0, os.path.dirname(os.path.abspath(mc_dir)))
    try:
        import mc_disturb_tr as d
    except Exception as e:
        print(f"(Monte Carlo yields not loaded: {e})")
        return out
    files = {f[:-5]: os.path.join(mc_dir, f) for f in os.listdir(mc_dir) if f.endswith(".json")}
    for vdd, scan in d.SCAN.items():
        tag = f"v{int(round(vdd * 1000))}"
        best = None
        grid = {}
        for tn in (50, 100, 200, 300, 400):
            for z in (50, 150):
                ks = {T: (f"{tag}_T{T}_hold_n500", f"{tag}_T{T}_write_tr_t{tn}_z{z}_n500", f"{tag}_T{T}_dist_tr_t{tn}_z{z}_n500") for T in (27, 85)}
                if not all(k in files for T in ks for k in ks[T]):
                    continue
                J = {T: [json.load(open(files[k])) for k in ks[T]] for T in ks}
                for n_mv in scan:
                    P = {}
                    for T, (h, w, di) in J.items():
                        P[T] = 2 * h["p"] + 2 * d.p_of(w, n_mv / 1e3)[0] + d.p_of(di, n_mv / 1e3)[0]
                    worst = max(P.values())
                    grid[(tn, z, int(n_mv))] = P
                    if best is None or worst < best[0]:
                        best = (worst, P, f"NBL {n_mv} mV, T0 {z} ps, T_NBL {tn} ps")
        if best:
            out[round(vdd, 2)] = dict(p=best[1], point=best[2], grid=grid)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--windows", type=int, default=4)
    ap.add_argument("--vdds", nargs="+", type=float, default=[0.45])
    ap.add_argument("--with-retention", action="store_true", help="also evaluate idle-layer retention (automatic VRET)")
    ap.add_argument("--mc-point", choices=["design", "best"], default="design")
    ap.add_argument("--vret", type=float, default=None, help="retention VDD of idle tiles (default: automatic)")
    ap.add_argument("--retention", default=os.path.join(HERE, "..", "step7_array", "retention_char.json"))
    ap.add_argument("--mc-dir", default=os.path.join(HERE, "..", "step7_array", "disturb_tr_out"))
    ap.add_argument("--gate-res", type=float, default=0.05, help="residual leakage of power-gated periphery/logic")
    ap.add_argument("--c-rail", type=float, default=1e-15, help="array supply capacitance per cell (F)")
    ap.add_argument("--logic", default=os.path.join(HERE, "logic_char.json"))
    ap.add_argument("--macro", default=os.path.join(HERE, "..", "step7_array", "macro_results.csv"))
    ap.add_argument("--replay", default=os.path.join(HERE, "gpt2_kv_cim_results.json"))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out", default="step8_results.json")
    a = ap.parse_args()
    import torch
    torch.set_num_threads(a.threads)
    sys.path.insert(0, HERE)
    import gpt2_kv_cim as g
    from transformers import GPT2LMHeadModel, GPT2Config
    if a.smoke:
        model = GPT2LMHeadModel(GPT2Config(n_layer=2, n_head=2, n_embd=128, n_positions=1024, vocab_size=1000)).eval()
        gen = torch.Generator().manual_seed(1)
        wins = [torch.randint(0, 1000, (1024,), generator=gen) for _ in range(a.windows)]
        calib = [torch.randint(0, 1000, (1024,), generator=gen) for _ in range(2)]
        print("SMOKE TEST: random GPT-2 - numbers are meaningless")
    else:
        from transformers import GPT2TokenizerFast
        tok = GPT2TokenizerFast.from_pretrained("gpt2")
        model = GPT2LMHeadModel.from_pretrained("gpt2").eval()
        wins = g.windows(g.wikitext_ids(tok, "test"), 1024, a.windows)
        calib = g.windows(g.wikitext_ids(tok, "train"), 1024, 8)
    cfg = model.config
    Lyr, H = cfg.n_layer, cfg.n_head
    attn = g.Int8KVAttention(g.calibrate(model, calib))
    t0 = time.time()
    C = collect(model, attn, wins, g.forward)
    print(f"counters for {len(wins)} windows x {Lyr} layers x {H} heads x 1,024 decode steps ({time.time()-t0:.0f} s)")

    # ---- cross-check against the step-by-step KVTile8 replay of window 0
    if os.path.exists(a.replay) and not a.smoke:
        rep = json.load(open(a.replay))
        bad = 0; checked = 0
        for st in rep.get("tile_stats", []):
            L, h = st["layer"], st["head"]
            cyc, pul = C[0][L]
            for x in st["steps"]:
                i = x["tokens"] - 1
                checked += 1
                if cyc[h, i] != x["cyc_pv"] or pul[h, i] != x["rwl_pulses"] // BANKS:
                    bad += 1
        print(f"cross-check vs KVTile8 replay: {checked} decode steps, {bad} mismatches" + ("" if bad else "  -> counters exact"))
        if bad:
            sys.exit("counter mismatch - stopping")

    retj = json.load(open(a.retention)) if os.path.exists(a.retention) else None
    ret = retj["results"] if retj else {}
    mc = load_mc_yield(a.mc_dir)
    n_tiles = Lyr * H
    T = 1024
    steps = np.arange(1, T + 1)
    CORN = {"27C TT": ("tt", 27), "85C FF": ("ff", 85)}
    budget = 1 - 0.99 ** (1 / 1048576)
    # ---- retention voltage (common to all VDDs)
    vret = a.vret
    if not (a.with_retention or a.vret is not None):
        ret = {}
    if vret is None and ret:
        cands = sorted({float(k.split("|")[1]) for k in ret if k.startswith("hold|")})
        ok = [v for v in cands if all(("error" not in ret.get(f"hold|{v:.2f}|{Tc}|fs", {"error": 1}))
                                      and 2 * ret[f"hold|{v:.2f}|{Tc}|fs"]["p_lobe"] <= 0.1 * budget for Tc in (27, 85))]
        vret = min(ok) if ok else (max(cands) if cands else None)
        if not ok and cands:
            print(f"WARNING: no measured VRET keeps hold failures below 10 % of the budget; using {vret} V")
    table = []
    out_all = {}
    for vdd in a.vdds:
        E_cell, leak, wdelay = load_logic(a.logic, vdd)
        M = load_macro(a.macro, vdd)
        e = per_op_energies(E_cell, M[27])
        t_cyc_array = M[27]["t_cycle_ns"] * 1e-9
        t_logic = wdelay["TREE8"] + wdelay["ACC18"] + wdelay["DFF"]
        t_cyc = max(t_cyc_array, t_logic)
        Edyn = {}; ops = np.zeros(T); lat = np.zeros(T)
        Econv = np.zeros(T); lat_conv = np.zeros(T)
        busy = np.zeros((len(C), T, Lyr))                         # per window, step, layer: busy time (s)
        for w, rec in enumerate(C):
            for i, n in enumerate(steps):
                for L in range(Lyr):
                    cyc, pul = rec[L]
                    hc = []
                    for h in range(H):
                        Ed, c = tile_step(int(n), int(cyc[h, i]), int(pul[h, i]), e)
                        for k, v in Ed.items():
                            Edyn.setdefault(k, np.zeros(T))[i] += v / len(C)
                        hc.append(c)
                    busy[w, i, L] = max(hc) * t_cyc
                lat[i] += busy[w, i].sum() / len(C)
                Ec, cc = conv_step(int(n), e)
                Econv[i] += sum(Ec.values()) * Lyr * H / len(C)
                lat_conv[i] += Lyr * cc * t_cyc / len(C)
                ops[i] = Lyr * H * 2 * (2 * n * 64)
        Edyn_tot = sum(Edyn.values())
        area_tile = M[27]["area_mm2"] + LOGIC_T * LOGIC_UM2_PER_T * 1e-6
        area = n_tiles * area_tile
        res = dict(vdd=vdd, cycle_ns=t_cyc * 1e9, area_mm2=area, per_op_J=e, breakdown_J={k: float(np.mean(v)) for k, v in Edyn.items()})
        for corner, (k_, T_) in CORN.items():
            Mt = M[T_]
            P_logic = logic_leak(leak, (k_, T_))
            P_act = Mt[f"P_leak_total_{k_}_uW"] * 1e-6 + P_logic
            P_conv = Mt[f"P_leak_total_{k_}_uW"] * 1e-6
            # always-on
            leak_on = n_tiles * P_act * lat
            # retention
            leak_ret = None
            if vret is not None and f"leak|{vret:.2f}|{T_}|{k_}" in ret:
                p_cell = ret[f"leak|{vret:.2f}|{T_}|{k_}"]["p_avg"]
                P_periph = Mt[f"P_leak_periph_{k_}_uW"] * 1e-6
                P_ret = 1048576 * p_cell + a.gate_res * (P_periph + P_logic)
                e_wake = 1048576 * a.c_rail * vdd * max(0.0, vdd - vret)
                leak_ret = np.zeros(T)
                for w in range(len(C)):
                    for i in range(T):
                        b = busy[w, i]
                        tt = b.sum()
                        act = np.minimum(b + np.roll(b, 1), tt)       # own layer + the layer before (pre-wake)
                        leak_ret[i] += (H * (P_act * act + P_ret * (tt - act)).sum() + n_tiles * e_wake) / len(C)
                res[f"P_ret_tile_W_{corner}"] = P_ret
            conv_tot = Econv + n_tiles * P_conv * lat_conv
            for mode, lk in (("always-on", leak_on), (f"retention {vret} V" if vret else "retention", leak_ret)):
                if lk is None:
                    continue
                Et = Edyn_tot + lk
                r = dict(E_dyn=float(np.mean(Edyn_tot)), E_leak=float(np.mean(lk)), E_tot=float(np.mean(Et)),
                         lat=float(np.mean(lat)), tok_s=float(1 / np.mean(lat)), ops=float(np.mean(ops)),
                         topsw=float(np.mean(ops) / np.mean(Et) / 1e12), topsw_dyn=float(np.mean(ops) / np.mean(Edyn_tot) / 1e12),
                         topsmm=float(np.mean(ops) / np.mean(lat) / area / 1e12),
                         E_full=float(Et[-1]), lat_full=float(lat[-1]),
                         conv_E=float(np.mean(conv_tot)), conv_lat=float(np.mean(lat_conv)))
                # yield: operation (best MC point at this VDD) + retention hold failures (only in retention mode)
                y = mc.get(round(vdd, 2))
                if y and a.mc_point == "design":
                    key = (200, 50, int(round(M[27]["nbl_mV"])))
                    if key in y["grid"]:
                        y = dict(p=y["grid"][key], point=f"NBL {key[2]} mV, T0 50 ps, T_NBL 200 ps (design)")
                p_op = y["p"][T_] if y else None
                p_ret = (2 * ret[f"hold|{vret:.2f}|{T_}|fs"]["p_lobe"]) if (mode.startswith("retention") and vret is not None
                                                                         and f"hold|{vret:.2f}|{T_}|fs" in ret) else 0.0
                if p_op is not None:
                    pt = p_op + p_ret
                    r.update(P_cell=pt, sigma=float(-_ppf(pt)) if pt > 0 else 99.0,
                             Y128=float(math.exp(1048576 * math.log1p(-min(pt, 0.999999)))),
                             mc_point=y["point"])
                res[f"{mode}|{corner}"] = r
                table.append((vdd, mode, corner, r))
        out_all[f"{vdd:.2f}"] = res

    # ---- print
    print(f"\n=========== STEP 8: {'GPT-2 small' if not a.smoke else 'SMOKE model'} attention, KV cache in {n_tiles} CIM tiles ===========")
    print("scope: the attention-with-KV-cache part of each generated token (projections, MLP, LM head run elsewhere)")
    for vdd in a.vdds:
        r = out_all[f"{vdd:.2f}"]
        print(f"VDD {vdd:.2f} V: cycle {r['cycle_ns']:.1f} ns, area {r['area_mm2']:.1f} mm2, per-op: row read {r['per_op_J']['row_read']*1e12:.3f} pJ,"
              f" RWL pulse {r['per_op_J']['rwl_pulse']*1e15:.1f} fJ, p.V cycle logic {r['per_op_J']['pv_cycle_logic']*1e12:.2f} pJ,"
              f" score MAC {r['per_op_J']['score_mac']*1e12:.2f} pJ")
    if vret is not None:
        print(f"retention: VRET = {vret} V for idle layers, periphery + CIM logic gated (residual {a.gate_res:.0%}),"
              f" rail cap {a.c_rail*1e15:.1f} fF/cell")
    print("\n--- DECISION TABLE (averages over a 1,024-token sequence; full-cache values in brackets) ---")
    print(" VDD   mode               corner   E/token uJ (full)      E_leak uJ  latency ms (full)  tokens/s  TOPS/W  TOPS/W dyn"
          "  | conventional uJ  ms   | MC yield: sigma  Y128   (MC point)")
    for vdd, mode, corner, r in table:
        ys = (f"{r['sigma']:5.2f}  {r['Y128']:6.3f}  ({r['mc_point']})" if "sigma" in r else "no Monte Carlo data for this VDD")
        print(f" {vdd:.2f}  {mode:17s}  {corner}  {r['E_tot']*1e6:8.2f} ({r['E_full']*1e6:7.2f})  {r['E_leak']*1e6:9.2f}"
              f"  {r['lat']*1e3:6.3f} ({r['lat_full']*1e3:6.3f})  {r['tok_s']:8.0f}  {r['topsw']:6.3f}  {r['topsw_dyn']:9.2f}"
              f"  | {r['conv_E']*1e6:10.2f} {r['conv_lat']*1e3:6.2f} | {ys}")
    for vdd in a.vdds:
        bd = out_all[f"{vdd:.2f}"]["breakdown_J"]; tot = sum(bd.values())
        print(f"\ndynamic energy per token at {vdd:.2f} V (27 C TT): " + ", ".join(f"{k} {v*1e9:.1f} nJ ({100*v/tot:.0f} %)"
              for k, v in sorted(bd.items(), key=lambda kv: -kv[1]) if v > 0))
    print("\nassumptions: softmax energy 0 (+1 pJ/score adds "
          f"{n_tiles*np.mean(steps)*1e-12*1e9:.1f} nJ/token); MAC/recombine energies from FA/AND cells; logic area 3x SRAM"
          " density; MAC pipeline fill ignored" + ("; 0.50 V uses the step-7 0.50 V macro point (NBL 80 mV)." if 0.5 in a.vdds else "."))
    json.dump(dict(windows=len(wins), vret=vret, gate_res=a.gate_res, c_rail=a.c_rail, results=out_all,
                   table=[dict(vdd=v, mode=m, corner=c, **r) for v, m, c, r in table], smoke=a.smoke), open(a.out, "w"), indent=1)
    print(f"-> {a.out}")


if __name__ == "__main__":
    main()
