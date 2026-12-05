#!/usr/bin/env python3
"""
Row power gating of the 0.45 V 8T-RW KV-cache array: one high-Vt footer per 128-cell row (array only; periphery as now).
Needs, in this folder (step7_array): sram_char.py, mc_sram.py, mc_assist.py, array_char.py, macro_results.csv,
disturb_tr_out/ (P_cell of the design), ../cim_gpt2/step8_results.json (energy per token), and the PDK's VTH models.

    python3 power_gating.py --quick                          # smoke test (a few minutes)
    caffeinate -i nice -n 19 python3 power_gating.py --jobs 4
    python3 power_gating.py --summary-only

THE IDEA. In a KV cache token t lives in row t, so a row is the natural gating unit. Each row's storage latch (the two
pull-down NMOS of the 8T) returns to ground through its own virtual ground VVSS_row:
  footer   high-Vt NMOS, VVSS -> VSS, gate SLP (on = row active; driven to 0.55 V from the existing read-wordline
           boost rail, because a high-Vt device at 0.45 V gate drive is barely on). Sized so VVSS rises <= 5 % of VDD (22.5 mV) while the
           whole row is written (all 128 cells flipping at once, ideal -110 mV NBL pulse of the yield model).
  clamp    diode-connected low-Vt NMOS, VVSS -> enable NMOS (high-Vt, gate RET) -> VSS. With SLP off and RET on, the
           cells' own leakage lifts VVSS until the diode carries it: the row KEEPS its data at a raised ground
           (RETENTION). With RET off too the row floats and loses its data (OFF: only for rows with no token yet).
  read     the 8T read stack keeps its own, ungated ground, so reads are unaffected (row-wide reads put no current
           through the footer).
Row states: ACTIVE (SLP on), RETENTION (written rows while the tile is idle), OFF (rows not yet written).

WHAT IS MEASURED (VDD 0.45 V)
 1 cell, ideal virtual ground VVSS = 0 ... 250 mV:
     leakage of one cell (VDD + both bitlines + read bitline, WL = RWL = 0, bitlines precharged), 5 corners, 27 / 85 C;
     hold yield at the FS corner (importance sampling, A_VT 2.4 mV*um, 500 samples, the mc_assist/retention machinery
     with the pull-down sources on VVSS): raising VSS shrinks the cell supply but also reverse-biases the NMOS bodies.
     The highest VVSS whose hold failures keep P_cell within the 99 %-of-128 KB budget at 27 C is the retention target.
 2 row (128 cells as one cell with m = 128, real footer + clamp + enable, VVSS wire 0.08 fF per cell):
     footer width for the 5 % rail drop (worst corner at 27 C); clamp width for the retention target at FS 27 C;
     VVSS, leakage per cell in ACTIVE / RETENTION / OFF at 5 corners x 27 / 85 C; wake-up time (VVSS back below 5 %)
     and wake-up energy per row; break-even idle time; area of footers, clamps and their row drivers.
 3 tile and GPT-2: leakage per tile by state (scaling the macro model's cell leakage), and energy per token against the
     fraction of time the tiles sit idle (0-90 %), for: no gating / empty rows OFF / empty rows OFF + written rows in
     RETENTION while idle (one wake per token), at the average context fill of a 1,024-token generation (50 %) and full.
Assumptions stated in the summary: VVSS wire capacitance, 0.25 um2 per um of width for footer/clamp, 0.167 um2 per
transistor for the row drivers, write yield with the footer on not re-simulated (rail drop <= 5 % by construction).
"""
import os, sys, math, json, time, argparse, csv, zlib, glob
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
import multiprocessing as mp
from statistics import NormalDist
import numpy as np
import sram_char as sc
import mc_sram as mm
import mc_assist as ma
import array_char as ac

VDD = 0.45
LEVELS = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25]
TEMPS = [27, 85]
CORNERS = ["tt", "ss", "ff", "sf", "fs"]
AVT = 2.4
N_IS = 500
SEED = 20261203
BITS = 1048576
ROWS_TILE = 8192                    # 4 banks x 16 subarrays x 128 rows
COLS = 128
TILES = 144
P_BUDGET = 1 - 0.99 ** (1 / BITS)   # 9.585e-9
RAIL = 0.05 * VDD                   # allowed VVSS rise while active (5 %)
SLP_BOOST = 0.10                    # footer gate driven from the existing +100 mV read-wordline boost rail (high-Vt at 0.45 V)
C_WIRE_CELL = 0.08e-15              # VVSS wire per cell (47 um row, ~0.2 fF/um): assumption
UM2_PER_UM_W = 0.25
UM2_PER_T = 3 * 0.44585 / 8
L_CLAMP = 50e-9
OUT = "power_gating_out"
ND = NormalDist()

PG = {"vvss": None, "m": 1}         # set inside a worker: ideal virtual-ground level (V), or "node" for a real footer
_orig_run = sc.run_ngspice
PD_NAMES = ("Mpd1 ", "Mpd2 ", "Mpda ", "Mpdb ")
CELL_DEV = ("Mpu1 ", "Mpu2 ", "Mpd1 ", "Mpd2 ", "Max1 ", "Max2 ", "Mrda ", "Mrdb ")


def _patch(body):
    lines = body.split("\n")
    out = []
    for ln in lines:
        if ln.startswith(PD_NAMES):
            f = ln.split(" ")
            f[3] = "vvss"                       # source to the virtual ground; body stays at 0 (reverse body bias)
            ln = " ".join(f)
        if PG["m"] > 1 and ln.startswith(CELL_DEV):
            ln += f" m={PG['m']}"
        out.append(ln)
    if isinstance(PG["vvss"], float):
        out.insert(1, f"Vvss vvss 0 {PG['vvss']:.6g}")
    return "\n".join(out)


def run_patched(tag, body, analysis, vectors):
    if PG["vvss"] is not None:
        body = _patch(body)
    return _orig_run(tag, body, analysis, vectors)


sc.run_ngspice = run_patched


def sig_eq(p):
    return -ND.inv_cdf(min(max(p, 1e-300), 1 - 1e-16))


def y128(p):
    return math.exp(BITS * math.log1p(-min(p, 0.999999)))


def vth_header(corner):
    cn, cp = sc.CORNERS[corner]
    d = f"{sc.PDK_DIR}/{sc.MODEL_SUBDIR}"
    return (sc.header(corner) + f'.include "{d}/models_{cn}/NMOS_VTH.inc"\n.include "{d}/models_{cn}/NMOS_VTL.inc"\n')


# ===================================================================================== 1. cell at an ideal VVSS
def cell_leak(corner, tag):
    """Leakage power of one cell by component (W): VDD, bitlines, read bitline; average of the two stored values."""
    kind, sz = ac.CELLS["8T-RW"]
    comp = []
    for st, (q0, qb0) in (("q1", (VDD, 0.0)), ("q0", (0.0, VDD))):
        b = [sc.header(corner), f"Vdd vdd 0 {VDD}", "Vwl wl 0 0", f"Vbl bl 0 {VDD}", f"Vblb blb 0 {VDD}",
             "Vrwl rwl 0 0", f"Vrbl rbl 0 {VDD}"] + sc.full_cell(kind, sz)
        b.append(f".nodeset v(q)={q0} v(qb)={qb0}")
        _, cur = sc.run_ngspice(f"{tag}_{st}", "\n".join(b), f"dc Vdd {VDD} {VDD} 1", ["i(Vdd)", "i(Vbl)", "i(Vblb)", "i(Vrbl)"])
        comp.append([-float(c[0]) * VDD for c in cur])
    c = np.mean(np.array(comp), axis=0)
    return dict(p=float(c.sum()), p_vdd=float(c[0]), p_bl=float(c[1] + c[2]), p_rbl=float(c[3]))


def task_cell(spec):
    kind, v, T, corner, n_is = spec
    t0 = time.time()
    try:
        PG["vvss"], PG["m"] = float(v), 1
        if kind == "leak":
            ac.setup("8T-RW", VDD, T)
            sc.WORKDIR = os.path.join("runs_pg", f"w{os.getpid()}")
            sc.KEEP_FILES = False
            r = cell_leak(corner, f"lk_{int(v*1000)}_{T}_{corner}")
        else:
            ma.setup("c8rw", VDD, nbl=0)
            sc.TEMP = T
            sc.WORKDIR = os.path.join("runs_pg", f"w{os.getpid()}")
            ma.ensure_sign()
            sig = ma.sig_dict("c8rw", AVT)
            mm.g_event = ma.g_event_ext
            zstar, g_nom, iters, note = mm.hlrf("hold", sig)
            rng = np.random.default_rng([SEED, zlib.crc32(f"{v}_{T}".encode())])
            eps = rng.standard_normal((n_is, len(mm.CORE)))
            p, se, ess, hits, errs = mm.is_estimate("hold", zstar, eps, sig)
            r = dict(p_lobe=p, se=se, ess=ess, hits=hits, errors=errs, beta=float(np.linalg.norm(zstar)),
                     hold_snm_mV=(g_nom * 1e3 if g_nom is not None else None), note=note)
        r["seconds"] = time.time() - t0
        return spec, r
    except Exception as e:
        return spec, dict(error=repr(e))


# ===================================================================================== 2. one row with a real footer
LC = L_CLAMP                         # clamp length, set by size_row


def row_body(corner, wf, wc, slp, ret, extra=None, ic=None, nodeset=None, lc=None):
    kind, sz = ac.CELLS["8T-RW"]
    b = [vth_header(corner), f"Vdd vdd 0 {VDD}"]
    b += extra or ["Vwl wl 0 0", f"Vbl bl 0 {VDD}", f"Vblb blb 0 {VDD}"]
    b += ["Vrwl rwl 0 0", f"Vrbl rbl 0 {VDD}"] + sc.full_cell(kind, sz)
    b += [f"Mft vvss slp 0 0 NMOS_VTH W={wf:.6g} L={sc.L:.6g}",
          f"Mcl vvss vvss cx 0 NMOS_VTL W={wc:.6g} L={(lc or LC):.6g}",
          f"Men cx ret 0 0 NMOS_VTH W={max(wc, 0.09e-6):.6g} L={sc.L:.6g}",
          f"Cvv vvss 0 {C_WIRE_CELL * COLS:.6g}",
          slp if isinstance(slp, str) else f"Vslp slp 0 {slp}",
          f"Vret ret 0 {ret}"]
    if ic:
        b.append(".ic " + " ".join(f"v({k})={v:.6g}" for k, v in ic.items()))
    if nodeset:
        b.append(".nodeset " + " ".join(f"v({k})={v:.6g}" for k, v in nodeset.items()))
    return "\n".join(b)


def row_dc(corner, wf, wc, state, tag):
    """Per-cell leakage (W) and VVSS for a row state: active / retention / off. Average of the two stored values."""
    slp, ret = {"active": (VDD + SLP_BOOST, VDD), "retention": (0.0, VDD), "off": (0.0, 0.0)}[state]
    P, V, nodes = [], [], []
    for st, (q0, qb0) in (("q1", (VDD, 0.0)), ("q0", (0.0, VDD))):
        body = row_body(corner, wf, wc, slp, ret, nodeset=dict(q=q0, qb=qb0, vvss=(0.0 if state == "active" else 0.15)), lc=LC)
        _, ys = sc.run_ngspice(f"{tag}_{st}", body, f"dc Vdd {VDD} {VDD} 1",
                               ["i(Vdd)", "i(Vbl)", "i(Vblb)", "i(Vrbl)", "v(vvss)", "v(q)", "v(qb)"])
        P.append(sum(-float(y[0]) * VDD for y in ys[:4]) / COLS)
        V.append(float(ys[4][0]))
        nodes.append(dict(q=float(ys[5][0]), qb=float(ys[6][0]), vvss=float(ys[4][0])))
    return dict(p_cell=float(np.mean(P)), vvss=float(np.mean(V)), vvss_max=float(max(V)), nodes=nodes,
                keeps=bool(nodes[0]["q"] > nodes[0]["qb"] and nodes[1]["q"] < nodes[1]["qb"]))


def row_write_bump(corner, wf, wc, tag):
    """Whole row written (all 128 cells 1 -> 0 at once) with the yield model's ideal pulse: largest |VVSS| excursion
    (the rise from crowbar current, and the dip when the -NBL bitline pulls the '0' node below VVSS) and success."""
    ts, tf, t0, tr, tn = 0.2e-9, 30e-12, 50e-12, 20e-12, 200e-12
    te = ts + tf + t0 + tr + tn
    nbl = 0.110
    bl = (f"Vbl bl 0 PWL(0 {VDD} {ts:.4g} {VDD} {ts+tf:.4g} 0 {ts+tf+t0:.4g} 0 {ts+tf+t0+tr:.4g} {-nbl} "
          f"{te:.4g} {-nbl} {te+tr:.4g} {VDD})")
    wl = f"Vwl wl 0 PWL(0 0 {ts:.4g} 0 {ts+20e-12:.4g} {VDD} {te:.4g} {VDD} {te+20e-12:.4g} 0)"
    body = row_body(corner, wf, wc, VDD + SLP_BOOST, VDD, extra=[wl, bl, f"Vblb blb 0 {VDD}"], ic=dict(q=VDD, qb=0.0, vvss=0.0),
                    lc=LC)
    t = None
    for opt, an in (("", f"tran 1p {te + 1.5e-9:.4g}"), (".options method=gear\n", f"tran 0.5p {te + 1.5e-9:.4g} 0 2p"),
                    (".options method=gear reltol=1e-3\n", f"tran 2p {te + 1.5e-9:.4g} 0 5p")):
        try:
            t, (vv, q, qb) = sc.run_ngspice(tag, opt + body, an, ["v(vvss)", "v(q)", "v(qb)"])
        except Exception:
            continue
        if t[-1] >= te and (t >= ts).any():
            break
    if t is None:
        return dict(bump=float("inf"), bump_up=float("inf"), bump_down=float("-inf"), ok=False)
    k = t >= ts
    if not k.any() or t[-1] < te:
        return dict(bump=float("inf"), bump_up=float("inf"), bump_down=float("-inf"), ok=False)   # did not converge
    return dict(bump=float(np.abs(vv[k]).max()), bump_up=float(vv[k].max()), bump_down=float(vv[k].min()), ok=bool(q[-1] < qb[-1]))


def row_wake(corner, wf, wc, ret_nodes, p_active_cell, tag):
    """From retention (VVSS raised) to active: time until VVSS < 5 % of VDD, and the energy per row above leakage."""
    t_on, tstop = 0.2e-9, 30e-9
    slp = f"Vslp slp 0 PWL(0 0 {t_on:.4g} 0 {t_on + 50e-12:.4g} {VDD + SLP_BOOST})"
    body = row_body(corner, wf, wc, slp, VDD, ic=ret_nodes, lc=LC)
    t, ys = sc.run_ngspice(tag, body, f"tran 5p {tstop:.4g}",
                           ["v(vvss)", "i(Vdd)", "i(Vbl)", "i(Vblb)", "i(Vrbl)", "i(Vslp)", "v(q)", "v(qb)"])
    vv = ys[0]
    idx = np.where((t > t_on) & (vv <= RAIL))[0]
    t_wake = float(t[idx[0]] - t_on) if len(idx) else None
    p = -(ys[1] + ys[2] + ys[3] + ys[4]) * VDD
    trapz = getattr(np, "trapezoid", None) or np.trapz
    e_sup = float(trapz(p, t)) - p_active_cell * COLS * tstop
    e_gate = float(trapz(-ys[4 + 1] * (VDD + SLP_BOOST), t))     # charge drawn from the SLP driver (boost rail)
    kept = bool((ret_nodes["q"] > ret_nodes["qb"]) == (ys[6][-1] > ys[7][-1]))
    return dict(t_wake=t_wake, e_row=max(e_sup, 0.0) + max(e_gate, 0.0), e_supply=e_sup, e_gate=e_gate, kept=kept)


def task_row(spec):
    """One (corner, T) characterisation of the sized row."""
    global LC
    corner, T, wf, wc, lc = spec
    LC = lc
    try:
        ac.setup("8T-RW", VDD, T)
        sc.WORKDIR = os.path.join("runs_pg", f"w{os.getpid()}")
        sc.KEEP_FILES = False
        PG["vvss"], PG["m"] = "node", COLS
        tag = f"row_{corner}_{T}"
        r = {s: row_dc(corner, wf, wc, s, f"{tag}_{s}") for s in ("active", "retention", "off")}
        r["write"] = row_write_bump(corner, wf, wc, f"{tag}_wr")
        r["wake"] = row_wake(corner, wf, wc, r["retention"]["nodes"][0], r["active"]["p_cell"], f"{tag}_wk")
        return spec, r
    except Exception as e:
        return spec, dict(error=repr(e))


def size_row(target_v, quick=False):
    """Footer width for <= 5 % rail drop (worst of 5 corners at 27 C); clamp width for VVSS = target at FS 27 C."""
    ac.setup("8T-RW", VDD, 27)
    sc.WORKDIR = os.path.join("runs_pg", "size")
    sc.KEEP_FILES = False
    PG["vvss"], PG["m"] = "node", COLS
    wc0 = 1e-6
    corners = ["tt", "ff"] if quick else CORNERS

    def bump(wf):
        out = []
        for c in corners:
            try:
                out.append(row_write_bump(c, wf, wc0, f"sz_{c}")["bump"])
            except Exception:
                out.append(float("inf"))
        return max(out)
    global LC
    lo, hi = 0.2e-6, 0.2e-6
    while bump(hi) > RAIL and hi < 100e-6:
        lo, hi = hi, hi * 2
    for _ in range(6 if quick else 9):
        mid = math.sqrt(lo * hi)
        if bump(mid) > RAIL:
            lo = mid
        else:
            hi = mid
    wf = hi
    # clamp: VVSS in retention falls as the diode gets stronger. Strength s: s >= 1 -> W = s x 90 nm at L = 50 nm;
    # s < 1 -> W = 90 nm, L = 50 nm / s (a long, weak diode). Bisect (log) for the target at FS 27 C.
    def geom(s_):
        return (0.09e-6 * s_, L_CLAMP) if s_ >= 1 else (0.09e-6, L_CLAMP / s_)

    def lvl(s_):
        global LC
        w_, LC = geom(s_)
        return row_dc("fs", wf, w_, "retention", "szc")["vvss_max"]
    a, b = 1 / 40, 400.0
    if lvl(a) <= target_v:
        s_ = a
    elif lvl(b) > target_v:
        s_ = b
    else:
        for _ in range(8 if quick else 12):
            m = math.sqrt(a * b)
            if lvl(m) > target_v:
                a = m
            else:
                b = m
        s_ = b
    wc, LC = geom(s_)
    return dict(wf=wf, wc=wc, lc=LC, bump_worst=bump(wf), vvss_fs27=lvl(s_), slp_high=VDD + SLP_BOOST)


# ===================================================================================== main
def run_pool(fn, specs, jobs):
    if jobs > 1 and len(specs) > 1:
        with mp.Pool(min(jobs, len(specs))) as pool:
            return list(pool.imap_unordered(fn, specs))
    return [fn(s) for s in specs]


def p_cell_ref(T):
    """P_cell of the chosen design (mc_disturb_tr, 0.45 V, NBL 110 mV, 50 + 200 ps), without its hold part."""
    try:
        import mc_disturb_tr as dtr
        w = dtr.p_of(json.load(open(f"disturb_tr_out/v450_T{T}_write_tr_t200_z50_n500.json")), 0.110)[0]
        d = dtr.p_of(json.load(open(f"disturb_tr_out/v450_T{T}_dist_tr_t200_z50_n500.json")), 0.110)[0]
        return 2 * w + d
    except Exception:
        return {27: 4.19e-10, 85: 2.10e-8}[T] - 0.0


def main():
    global OUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--levels", type=float, nargs="+", default=LEVELS, help="ideal VVSS levels (V)")
    ap.add_argument("--n-is", type=int, default=N_IS)
    ap.add_argument("--target-mv", type=float, default=None, help="force the retention VVSS level (mV) instead of the yield rule")
    ap.add_argument("--summary-only", action="store_true")
    a = ap.parse_args()
    if a.quick:
        OUT = "power_gating_quick"
        a.levels, a.n_is = [0.0, 0.15], 30
        mm.HLRF_ITERS = 2
    temps = [27] if a.quick else TEMPS
    corners = ["tt", "ff", "fs"] if a.quick else CORNERS
    os.makedirs(OUT, exist_ok=True)
    st = os.path.join(OUT, "state.json")
    S = json.load(open(st)) if os.path.exists(st) else {}
    save = lambda: json.dump(S, open(st, "w"), indent=1)
    t0 = time.time()
    print(f"PDK = {sc.PDK_DIR}, VDD {VDD} V, VVSS levels {a.levels}, temps {temps}, jobs {a.jobs}", flush=True)
    if not a.summary_only:
        specs = [("leak", v, T, c, 0) for v in a.levels for T in temps for c in corners]
        specs += [("hold", v, T, "fs", a.n_is) for v in a.levels for T in temps]
        specs = [s for s in specs if f"{s[0]}|{s[1]:.3f}|{s[2]}|{s[3]}" not in S]
        if specs:
            print(f"1) cell at an ideal virtual ground: {len(specs)} tasks", flush=True)
            specs.sort(key=lambda s: s[0] != "hold")
            for spec, r in run_pool(task_cell, specs, a.jobs):
                S[f"{spec[0]}|{spec[1]:.3f}|{spec[2]}|{spec[3]}"] = r
                if "error" in r:
                    print("  ERROR", spec, r["error"][:300], flush=True)
                elif spec[0] == "hold":
                    print(f"  hold VVSS {spec[1]*1e3:3.0f} mV {spec[2]} C: P/lobe {r['p_lobe']:.2e} (ESS {r['ess']:.0f}), "
                          f"nominal hold SNM {r['hold_snm_mV'] or float('nan'):.1f} mV  ({r['seconds']:.0f} s)", flush=True)
                save()
        # retention target: highest level whose hold failures keep P_cell within budget at 27 C
        tgt = None
        for v in sorted(a.levels):
            h = S.get(f"hold|{v:.3f}|27|fs")
            if h and "error" not in h and 2 * h["p_lobe"] + p_cell_ref(27) <= P_BUDGET:
                tgt = v
        S["target_meets_budget"] = tgt is not None and tgt > 0
        if a.target_mv is not None:
            tgt, S["target_meets_budget"] = a.target_mv / 1e3, None
        elif not tgt:
            tgt = min(v for v in a.levels if v > 0)    # no level meets the budget: characterise the smallest one anyway
        if S.get("target") not in (None, tgt):
            for k in [k for k in S if k.startswith("row|")] + ["size"]:
                S.pop(k, None)
        S["target"] = tgt
        print(f"  retention level: VVSS = {tgt*1e3:.0f} mV"
              + {True: " (highest level within the 27 C budget)", False: " (NO level meets the 27 C budget: smallest level shown)",
                 None: " (forced by --target-mv)"}[S["target_meets_budget"]], flush=True)
        if tgt and "size" not in S:
            print("2) sizing the row footer and clamp", flush=True)
            S["size"] = size_row(tgt, a.quick)
            z = S["size"]
            print(f"  footer {z['wf']*1e6:.2f} um, gate {z['slp_high']:.2f} V (rail rise {z['bump_worst']*1e3:.1f} mV worst corner), "
                  f"clamp {z['wc']*1e6:.2f}/{z['lc']*1e9:.0f} nm "
                  f"-> retention VVSS {z['vvss_fs27']*1e3:.0f} mV at FS 27 C", flush=True)
            save()
        if "size" in S:
            z = S["size"]
            specs = [(c, T, z["wf"], z["wc"], z["lc"]) for T in temps for c in corners if f"row|{c}|{T}" not in S]
            if specs:
                print(f"   row states at {len(specs)} corner/temperature points", flush=True)
            for spec, r in run_pool(task_row, specs, a.jobs):
                S[f"row|{spec[0]}|{spec[1]}"] = r
                if "error" in r:
                    print("  ERROR row", spec, r["error"][:300], flush=True)
                save()
    summarize(S, a.levels, temps, corners)
    print(f"({time.time()-t0:.0f} s)")


def macro_rows():
    M = {}
    for r in csv.DictReader(open("macro_results.csv")):
        if r["design"] == "8T-RW final" and r["rows"] == "128" and abs(float(r["vdd"]) - VDD) < 1e-6:
            M[int(float(r["temp_C"]))] = r
    return M


def summarize(S, levels, temps, corners):
    L = []
    g = lambda k: (S.get(k) if S.get(k) and "error" not in S.get(k) else None)
    L.append(f"\n=== Row power gating of the 8T-RW array at {VDD} V (high-Vt footer per 128-cell row; read stack ungated) ===")
    L.append(f"Hold-yield budget: P_cell <= {P_BUDGET:.3e}; P_cell of the design without hold: "
             + ", ".join(f"{T} C {p_cell_ref(T):.2e}" for T in temps))
    L.append("\n-- 1. one cell at an ideal virtual ground (pull-down sources on VVSS, bodies at 0) --")
    L.append(f"{'VVSS':>6s} {'T':>3s} " + " ".join(f"{('leak ' + c.upper()):>9s}" for c in corners)
             + f" {'vs 0 mV':>8s} {'hold SNM':>9s} {'beta':>5s} {'P/lobe (ESS)':>16s} {'P_cell':>9s} {'sigma':>6s} {'Y128':>6s}")
    L.append(f"{'mV':>6s} {'C':>3s} " + " ".join(f"{'nW':>9s}" for _ in corners) + f" {'(TT)':>8s} {'mV':>9s}")
    for v in levels:
        for T in temps:
            lk = {c: g(f"leak|{v:.3f}|{T}|{c}") for c in corners}
            l0 = g(f"leak|0.000|{T}|tt")
            h = g(f"hold|{v:.3f}|{T}|fs")
            row = f"{v*1e3:6.0f} {T:3d} " + " ".join(f"{(lk[c]['p']*1e9 if lk[c] else float('nan')):9.4f}" for c in corners)
            row += f" {((lk['tt']['p'] / l0['p']) if (lk.get('tt') and l0) else float('nan')):8.3f}"
            if h:
                pc = 2 * h["p_lobe"] + p_cell_ref(T)
                row += (f" {h['hold_snm_mV'] or float('nan'):9.1f} {h['beta']:5.2f} {h['p_lobe']:9.2e} ({h['ess']:3.0f})"
                        f" {pc:9.2e} {sig_eq(pc):6.2f} {100*y128(pc):6.1f}")
            L.append(row)
    l0 = g("leak|0.000|27|tt")
    if l0:
        L.append(f"  cell leakage at VVSS 0, TT 27 C: {l0['p']*1e9:.3f} nW = VDD {l0['p_vdd']*1e9:.3f} + bitlines {l0['p_bl']*1e9:.3f}"
                 f" + read bitline {l0['p_rbl']*1e9:.3f} nW")
    tgt = S.get("target")
    mb = S.get("target_meets_budget")
    L.append(f"  -> retention level used: VVSS = {('%.0f mV' % (tgt*1e3)) if tgt is not None else '-'} "
             + {True: "(highest level whose hold failures keep P_cell within budget at 27 C)",
                False: "(NO raised level keeps P_cell within budget at 27 C: RETENTION below is NOT yield-safe)",
                None: "(forced with --target-mv)"}.get(mb, ""))
    z = S.get("size")
    rows = {(c, T): g(f"row|{c}|{T}") for T in temps for c in corners}
    if z:
        L.append("\n-- 2. one row with a real footer (128 cells) --")
        L.append(f"  footer high-Vt NMOS {z['wf']*1e6:.2f} um per row, gate driven to {z['slp_high']:.2f} V from the read-wordline boost rail"
                 f" (VVSS rise {z['bump_worst']*1e3:.1f} mV, limit {RAIL*1e3:.1f} mV, row-wide write, worst corner at 27 C"
                 + ("; LIMIT NOT MET at the 100 um cap" if z['bump_worst'] > RAIL else "") + ")")
        L.append(f"  clamp low-Vt diode W/L {z['wc']*1e6:.2f} um / {z['lc']*1e9:.0f} nm + high-Vt enable; retention VVSS at FS 27 C "
                 f"{z['vvss_fs27']*1e3:.0f} mV (target {tgt*1e3:.0f} mV)")
        L.append(f"  {'corner':>6s} {'T':>3s} {'ACTIVE nW':>10s} {'RET nW':>8s} {'RET VVSS':>9s} {'keeps':>5s} {'OFF nW':>8s}"
                 f" {'write bump':>10s} {'wake ns':>8s} {'wake fJ/row':>11s} {'break-even':>11s}")
        for T in temps:
            for c in corners:
                r = rows[(c, T)]
                if not r:
                    continue
                pa, pr, po = r["active"]["p_cell"], r["retention"]["p_cell"], r["off"]["p_cell"]
                w = r["wake"]
                be = (w["e_row"] / ((pa - pr) * COLS)) if pa > pr else float("inf")
                L.append(f"  {c.upper():>6s} {T:3d} {pa*1e9:10.4f} {pr*1e9:8.4f} {r['retention']['vvss_max']*1e3:7.0f}mV"
                         f" {('yes' if r['retention']['keeps'] else 'NO'):>5s} {po*1e9:8.4f} {r['write']['bump']*1e3:8.1f}mV"
                         f" {(w['t_wake']*1e9 if w['t_wake'] else float('nan')):8.2f} {w['e_row']*1e15:11.1f} {be*1e9:9.1f}ns")
        a_row = (UM2_PER_UM_W * (z["wf"] + z["wc"] * max(1.0, z["lc"] / L_CLAMP) + max(z["wc"], 0.09e-6)) * 1e6
                 + 2 * 4 * UM2_PER_T)                                                   # footer + clamp + enable + 2 drivers
        a_tile = a_row * ROWS_TILE * 1e-6
        M = macro_rows()
        area = float(M[27]["area_mm2"]) if M else 1.3332
        L.append(f"  area: {a_row:.2f} um2 per row -> {a_tile:.4f} mm2 per tile ({100*a_tile/area:.1f} % of {area:.4f} mm2)")
        S["area_tile_mm2"] = a_tile
    # ---- 3. tile and GPT-2
    try:
        M = macro_rows()
        s8 = json.load(open(os.path.join("..", "cim_gpt2", "step8_results.json")))["results"]["0.45"]
    except Exception as ex:
        M, s8 = {}, None
        L.append(f"(tile / GPT-2 part skipped: {ex})")
    if z and M and s8:
        L.append("\n-- 3. tile leakage and GPT-2 energy per token (144 tiles; periphery and CIM logic unchanged) --")
        for T, corner, key in ((27, "tt", "27C TT"), (85, "ff", "85C FF")):
            r = rows.get((corner, T))
            if T not in temps or not r:
                continue
            m = M[T]
            pc, pp = float(m[f"P_leak_cells_{corner}_uW"]) * 1e-6, float(m[f"P_leak_periph_{corner}_uW"]) * 1e-6
            r8 = s8[f"always-on|{key}"]
            p_tot8 = r8["E_leak"] / r8["lat"]
            p_logic = p_tot8 - TILES * (pc + pp)
            pa, pr, po = r["active"]["p_cell"], r["retention"]["p_cell"], r["off"]["p_cell"]
            base = (g(f"leak|0.000|{T}|{corner}") or {}).get("p", pa)
            k_a, k_r, k_o = pa / base, pr / base, po / base       # state leakage relative to the macro model's cell
            e_wake = r["wake"]["e_row"]
            L.append(f"  {key}: per tile, cells {pc*1e6:.0f} uW + periphery {pp*1e6:.0f} uW (macro model) + CIM logic "
                     f"{p_logic/TILES*1e6:.0f} uW; cell states vs no gating: ACTIVE x{k_a:.3f}, RETENTION x{k_r:.3f}, OFF x{k_o:.4f}")
            for fill in (0.5, 1.0):
                cells_act = pc * (fill * k_a + (1 - fill) * k_o)
                cells_idl = pc * (fill * k_r + (1 - fill) * k_o)
                L.append(f"   fill {fill*100:.0f} %: tile cell leakage {pc*1e6:.0f} -> {cells_act*1e6:.0f} uW (empty rows OFF), "
                         f"{cells_idl*1e6:.0f} uW while idle (+ written rows in RETENTION)")
                L.append(f"   {'idle':>6s} {'no gating':>11s} {'empty OFF':>11s} {'+ RET idle':>11s}   (energy per token, uJ; saving vs no gating)")
                for idle in (0.0, 0.25, 0.5, 0.75, 0.9):
                    ta = r8["lat"]
                    ti = ta * idle / (1 - idle)
                    e0 = r8["E_dyn"] + (TILES * (pc + pp) + p_logic) * (ta + ti)
                    e1 = r8["E_dyn"] + (TILES * (cells_act + pp) + p_logic) * (ta + ti)
                    nw = TILES * ROWS_TILE * fill if idle > 0 else 0.0
                    e2 = (r8["E_dyn"] + (TILES * (cells_act + pp) + p_logic) * ta + (TILES * (cells_idl + pp) + p_logic) * ti
                          + nw * e_wake)
                    L.append(f"   {idle*100:5.0f}% {e0*1e6:11.2f} {e1*1e6:8.2f} ({100*(1-e1/e0):3.0f}%) {e2*1e6:8.2f} ({100*(1-e2/e0):3.0f}%)")
        L.append("  Energy per token = dynamic + leakage x (active time + idle time); idle time = active x idle/(1 - idle). "
                 "With RETENTION, every written row wakes once per token.")
    L.append("\nAssumptions: VVSS wire 0.08 fF per cell; footer/clamp area 0.25 um2 per um of width, row drivers 0.167 um2 per "
             "transistor; bitlines stay precharged in every state; write yield with the footer on not re-simulated (rail rise "
             "<= 5 % by construction); the hold yield at the real retention level is read from the ideal-VVSS results.")
    txt = "\n".join(L)
    print(txt)
    open(os.path.join(OUT, "summary.txt"), "w").write(txt + "\n")
    print(f"-> {OUT}/summary.txt")


if __name__ == "__main__":
    main()
