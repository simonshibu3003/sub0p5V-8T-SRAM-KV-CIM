#!/usr/bin/env python3
"""
Time-limited column disturb + NBL refinement for the 8T row-wide cell (90/180/90), A_VT = 2.4 mV*um.
Needs sram_char.py, mc_sram.py and mc_assist.py in the same folder (hand-off versions).

    python3 mc_disturb_tr.py --quick                    # ALWAYS first: tiny run, checks it works (~2-4 min)
    python3 mc_disturb_tr.py --jobs 4 --pause 5         # full run (VDD 0.45 V), resumable; roughly 20-30 min at 4 jobs
    python3 mc_disturb_tr.py --vdd 0.40 0.45 --jobs 4   # also 0.40 V (doubles the time)
    python3 mc_disturb_tr.py --summary-only             # rebuild the tables from finished work

WHY: mc_assist.py tests the column-disturb event STATICALLY (BL held at -NBL forever). In the array the bitline is
negative only for a short window, so the static test is pessimistic. This script replaces it (and the static write
event, which assumes an infinitely long write) by TRANSIENT tests with the same bitline waveform:

    BL:  VDD --(30 ps)--> 0 V --[T0]--(20 ps)--> -NBL --[T_NBL]--(50 ps)--> VDD        BLB = VDD
         (for a negative "NBL" n, i.e. a BL low level above 0 V, the first level is -n too: a single-level pulse)
    selected cell   (write):   WL = VDD from the start of the BL fall until the end of T_NBL; SF corner, start Q = 1.
                               PASS if Q = 0 after WL falls and 1 ns of settling.
    unselected cell (disturb): WL = 0 throughout, same column; FS corner, start Q = 1 (BL side high).
                               FAIL if the state is lost after the pulse and 1 ns of settling.

MARGINS (volts, so importance sampling has a smooth function; found by bisection to ~0.05 mV):
    write:   q_w(x) = smallest NBL level that still writes cell x within the pulse        fails at level n if q_w > n
    disturb: q_d(x) = smallest NBL level that flips unselected cell x within the pulse    fails at level n if q_d <= n
One importance-sampling run per event, centred on the most probable failure point at the centre NBL, gives P(n) for every
NBL in the scan by re-using the same samples (the effective sample size per level is printed - trust levels with ESS > 30).
Also run at every temperature, for comparison and validation: hold (static, FS) and the STATIC write / disturb
events of mc_assist.py in the same threshold form (at 27 C they should reproduce mc_assist's numbers).
P_cell(n) = 2 P_hold + 2 P_write(n) + P_disturb(n)  (same multiplicities as mc_assist.py);  PASS = (1-P)^1048576 >= 99 %.
Not modelled: driver/bitline RC (ideal edges), decay of the boosted level (~2-3 mV at 85 C, see macro_model.py),
read-stack disturb (none: the 8T read stack does not touch the storage nodes during a write).
"""
import os, sys, math, json, argparse, time, zlib, glob
import multiprocessing as mp
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
import numpy as np
import sram_char as sc
import mc_sram as mm
import mc_assist as ma

AVT = 2.4
CORE = "c8rw"
CENTRE = {0.40: 90, 0.45: 70, 0.50: 80}            # mV: best IS-verified NBL from mc_assist.py
SCAN = {0.40: list(range(60, 131, 10)), 0.45: list(range(40, 111, 10)), 0.50: list(range(50, 121, 10))}
TEMPS = [27, 85]
T_NBL = [50, 100, 200]                             # ps the bitline is held at -NBL
T0 = 50                                            # ps the bitline sits at 0 V before the boost
N_IS = 500
SEED = 20261201
OUT = "disturb_tr_out"
W_LO, W_HI = -0.30, 0.40                           # V, bisection range of the write threshold (negative = BL low level above 0 V)
D_LO, D_HI = 0.0, 0.60                             # V, bisection range of the disturb threshold
BISECT = 14                                        # 0.7 V / 2^14 = 0.04 mV
SETTLE = 1e-9
YIELD_TARGET = 0.99
BITS = 1048576


# ------------------------------------------------------------------------------ waveforms and single simulations
def times(t0_ps, tn_ps):
    ts = 0.3e-9
    t_fall = ts + 30e-12
    t_boost = t_fall + t0_ps * 1e-12
    t_neg = t_boost + 20e-12
    t_end = t_neg + tn_ps * 1e-12
    return ts, t_fall, t_boost, t_neg, t_end


def bl_pwl(vdd, n, t0_ps, tn_ps):
    ts, tf, tb, tg, te = times(t0_ps, tn_ps)
    tr = te + 20e-12                    # BL starts to return after the WL has fallen
    l0 = max(0.0, -n)                   # first low level: 0 V (real two-step NBL) when n >= 0; for n < 0 (BL low level
                                        # above 0 V, only reached by easily-written cells) a single level, so the write
                                        # threshold stays a smooth function of the mismatch
    return (f"PWL(0 {vdd} {ts:.5g} {vdd} {tf:.5g} {l0:.5g} {tb:.5g} {l0:.5g} {tg:.5g} {-n:.5g} {tr:.5g} {-n:.5g} "
            f"{tr+50e-12:.5g} {vdd})"), tr + 50e-12


def tran_state(mode, vdd, n, t0_ps, tn_ps, tag):
    """Run one transient; returns True if the cell ends in Q=1 (its start state)."""
    cell = "8T"
    corner = "sf" if mode == "write" else "fs"
    ts, tf, tb, tg, te = times(t0_ps, tn_ps)
    pwl, t_last = bl_pwl(vdd, n, t0_ps, tn_ps)
    if mode == "write":
        wl = f"PWL(0 0 {ts:.5g} 0 {ts+20e-12:.5g} {vdd} {te:.5g} {vdd} {te+20e-12:.5g} 0)"
    else:
        wl = "0"
    b = [sc.header(corner), f"Vdd vdd 0 {vdd}", f"Vwl wl 0 {wl}", f"Vbl bl 0 {pwl}", f"Vblb blb 0 {vdd}"]
    b += sc.full_cell(cell, sc.SIZES[cell])
    b += ["Vrwl rwl 0 0", "Vrbl rbl 0 0", f".ic v(q)={vdd} v(qb)=0"]
    tstop = t_last + SETTLE
    t, (q, qb) = sc.run_ngspice(tag, "\n".join(b), f"tran 2p {tstop:.5g} 0 5p", ["v(q)", "v(qb)"])
    return bool(q[-1] > qb[-1])


def bisect(pred_fail, lo, hi):
    """pred_fail(n) monotone in n (False below the threshold, True above). Returns the threshold."""
    if pred_fail(lo):
        return lo
    if not pred_fail(hi):
        return hi + 0.01
    for _ in range(BISECT):
        mid = 0.5 * (lo + hi)
        if pred_fail(mid):
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def _q_write(dv, vdd, t0_ps, tn_ps):
    """Smallest NBL level that writes cell x within the pulse (writing is monotone in the NBL level)."""
    mm.set_dvt(dv)

    def writes(n):
        return not tran_state("write", vdd, n, t0_ps, tn_ps, "tw")
    if writes(W_LO):
        return W_LO
    if not writes(W_HI):
        return W_HI + 0.01
    lo, hi = W_LO, W_HI                 # writes(lo) False, writes(hi) True
    for _ in range(BISECT):
        mid = 0.5 * (lo + hi)
        if writes(mid):
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def q_dist_tr(dv, vdd, t0_ps, tn_ps):
    mm.set_dvt(dv)
    return bisect(lambda n: not tran_state("dist", vdd, n, t0_ps, tn_ps, "td"), D_LO, D_HI)


def q_write_dc(dv):
    """Static: smallest NBL that writes = -(highest flipping BL with no assist)."""
    keep = sc.ASSIST["nbl"]
    sc.ASSIST["nbl"] = 0.0
    try:
        return -mm.write_margin(dv)
    finally:
        sc.ASSIST["nbl"] = keep


def q_dist_dc(dv):
    """Static: smallest NBL at which the disturbed SNM lobe collapses (<= FAIL_EPS)."""
    keep = sc.ASSIST["nbl"]
    idx = mm.CTX["dist_idx"]

    def fails(n):
        sc.ASSIST["nbl"] = n
        return ma.lobes_dist(dv)[idx] <= mm.FAIL_EPS
    try:
        return bisect(fails, D_LO, D_HI)
    finally:
        sc.ASSIST["nbl"] = keep


# ------------------------------------------------------------------------------ one task
def threshold_fn(ev, vdd, t0_ps, tn_ps):
    if ev == "write_tr":
        return lambda dv: _q_write(dv, vdd, t0_ps, tn_ps), "write"
    if ev == "dist_tr":
        return lambda dv: q_dist_tr(dv, vdd, t0_ps, tn_ps), "dist"
    if ev == "write_dc":
        return q_write_dc, "write"
    if ev == "dist_dc":
        return q_dist_dc, "dist"
    raise ValueError(ev)


def task(spec):
    t0 = time.time()
    try:
        vdd, T, ev = spec["vdd"], spec["temp"], spec["ev"]
        nc = CENTRE[vdd] / 1e3
        ma.setup(CORE, vdd, nbl=CENTRE[vdd])       # sizes, assists (RB), workdir, dist lobe index at the centre NBL
        sc.TEMP = T
        sc.WORKDIR = os.path.join("runs_dtr", f"w{os.getpid()}")
        ma.ensure_sign()
        sig = ma.sig_dict(CORE, AVT)
        rng = np.random.default_rng([SEED, zlib.crc32(spec["key"].encode())])
        eps = rng.standard_normal((spec["n_is"], len(mm.CORE)))
        if ev == "hold":
            mm.g_event = ma.g_event_ext
            zstar, g_nom, iters, note = mm.hlrf("hold", sig)
            p, se, ess, hits, errs = mm.is_estimate("hold", zstar, eps, sig)
            res = dict(spec=spec, beta=float(np.linalg.norm(zstar)), g_nominal=g_nom, p=p, se=se, ess=ess, hits=hits,
                       errors=errs, note=note)
        else:
            qfn, kind = threshold_fn(ev, vdd, spec.get("t0_ps", T0), spec.get("tn_ps", 0))
            # margin at the centre NBL (fail <= 0), used only to find the most probable failure point
            if kind == "write":
                def g(e, dv):
                    q = qfn(dv); return None if q is None else nc - q
            else:
                def g(e, dv):
                    q = qfn(dv); return None if q is None else q - nc
            mm.g_event = g
            zstar, g_nom, iters, note = mm.hlrf(ev, sig)
            zz = 0.5 * float(zstar @ zstar)
            qs, ws = [], []
            errs = 0
            for k in range(len(eps)):
                z = zstar + eps[k]
                try:
                    q = qfn({d: z[i] * sig[d] for i, d in enumerate(mm.CORE)})
                except Exception:
                    q, errs = None, errs + 1
                qs.append(q)
                ws.append(math.exp(-float(z @ zstar) + zz))
            res = dict(spec=spec, kind=kind, beta=float(np.linalg.norm(zstar)), g_nominal=g_nom, iters=iters, note=note,
                       q_nominal=(nc - g_nom if kind == "write" else g_nom + nc) if g_nom is not None else None,
                       q=qs, w=ws, errors=errs)
        res["seconds"] = time.time() - t0
        json.dump(res, open(spec["file"], "w"))
        if spec.get("pause"):
            time.sleep(spec["pause"])
        return spec, res, None
    except Exception as e:
        return spec, None, repr(e)


def p_of(res, n):
    """P(fail at NBL level n) from stored samples; failed simulations count as failures (conservative)."""
    q, w = res["q"], np.asarray(res["w"])
    if res["kind"] == "write":
        f = np.array([1.0 if (x is None or x > n) else 0.0 for x in q])
    else:
        f = np.array([1.0 if (x is None or x <= n) else 0.0 for x in q])
    v = f * w
    p = float(v.mean())
    sq = float((v ** 2).sum())
    ess = float(v.sum() ** 2 / sq) if sq > 0 else 0.0
    return p, ess, int(f.sum())


# ------------------------------------------------------------------------------ specs / reporting
def build_specs(vdds, temps, tnbls, n_is, static, pause):
    os.makedirs(OUT, exist_ok=True)
    specs = []
    for v in vdds:
        for T in temps:
            evs = [("hold", None)]
            if static:
                evs += [("write_dc", None), ("dist_dc", None)]
            for tn in tnbls:
                evs += [("write_tr", tn), ("dist_tr", tn)]
            for ev, tn in evs:
                key = f"v{int(round(v*1000))}_T{T}_{ev}" + (f"_t{tn}_z{T0}" if tn else "") + f"_n{n_is}"
                specs.append(dict(vdd=v, temp=T, ev=ev, tn_ps=tn, t0_ps=T0, n_is=n_is, key=key, pause=pause,
                                  file=os.path.join(OUT, key + ".json")))
    return specs


def yield_of(p):
    return math.exp(BITS * math.log1p(-min(p, 0.999999))) if p < 1 else 0.0


def summarize(specs):
    R = {}
    for s in specs:
        if os.path.exists(s["file"]):
            R[s["key"]] = json.load(open(s["file"]))
    lines = []
    vdds = sorted({s["vdd"] for s in specs}); temps = sorted({s["temp"] for s in specs})
    tnbls = sorted({s["tn_ps"] for s in specs if s["tn_ps"]})
    n_is = specs[0]["n_is"]
    best = []
    for v in vdds:
        for T in temps:
            hk = f"v{int(round(v*1000))}_T{T}_hold_n{n_is}"
            if hk not in R:
                lines.append(f"\n[VDD {v:.2f} V, {T} C] hold result missing - run first"); continue
            ph = R[hk]["p"]
            lines.append(f"\n=== VDD {v:.2f} V, {T} C   (A_VT {AVT} mV*um, N_IS {n_is}; hold P = {ph:.2e} per lobe, beta {R[hk]['beta']:.2f})")
            variants = []
            if f"v{int(round(v*1000))}_T{T}_write_dc_n{n_is}" in R:
                variants.append(("STATIC (mc_assist-style)", f"v{int(round(v*1000))}_T{T}_write_dc_n{n_is}",
                                 f"v{int(round(v*1000))}_T{T}_dist_dc_n{n_is}"))
            for tn in tnbls:
                variants.append((f"TRANSIENT, T_NBL {tn} ps, T0 {T0} ps", f"v{int(round(v*1000))}_T{T}_write_tr_t{tn}_z{T0}_n{n_is}",
                                 f"v{int(round(v*1000))}_T{T}_dist_tr_t{tn}_z{T0}_n{n_is}"))
            for name, wk, dk in variants:
                if wk not in R or dk not in R:
                    lines.append(f"  {name}: not finished"); continue
                rw, rd = R[wk], R[dk]
                lines.append(f"  {name}:  nominal thresholds  write needs NBL >= {rw['q_nominal']*1e3:.1f} mV,"
                             f"  disturb flips at NBL >= {rd['q_nominal']*1e3:.1f} mV   (MPP beta write {rw['beta']:.2f}, dist {rd['beta']:.2f})")
                lines.append("   NBL[mV]   P_write     ESS   P_dist      ESS   P_cell     sigma   Y128    pass")
                bestrow = None
                for n_mv in SCAN[v]:
                    n = n_mv / 1e3
                    pw, ew, _ = p_of(rw, n)
                    pd, ed, _ = p_of(rd, n)
                    pc = min(1.0, 2 * ph + 2 * pw + pd)
                    se = mm.sigma_eq(pc) if pc > 0 else 99.0
                    y = yield_of(pc)
                    flag = "PASS" if y >= YIELD_TARGET else ""
                    low = " (low ESS)" if min(ew if pw > 0 else 99, ed if pd > 0 else 99) < 30 else ""
                    lines.append(f"   {n_mv:5d}   {pw:9.2e} {ew:6.0f}  {pd:9.2e} {ed:6.0f}  {pc:9.2e}  {se:6.2f}  {y:5.3f}  {flag:4s}{low}")
                    if bestrow is None or pc < bestrow[1]:
                        bestrow = (n_mv, pc, se, y, low)
                lines.append(f"   best: NBL {bestrow[0]} mV, sigma {bestrow[2]:.2f}, Y128 {bestrow[3]:.3f}{bestrow[4]}")
                best.append((v, T, name, bestrow))
    if best:
        lines.append("\n=== BEST NBL PER CASE ===")
        for v, T, name, b in best:
            lines.append(f" VDD {v:.2f}  {T:3d} C  {name:34s} NBL {b[0]:4d} mV  sigma {b[2]:5.2f}  Y128 {b[3]:.3f}"
                         + ("  PASS" if b[3] >= YIELD_TARGET else "") + b[4])
        lines.append(" A design point passes only if ONE (NBL, T_NBL) passes at EVERY temperature.")
    s = "\n".join(lines)
    print(s)
    open(os.path.join(OUT, "summary.txt"), "w").write(s + "\n")
    print(f"\n-> {OUT}/summary.txt")


def main():
    global N_IS, T_NBL, T0
    ap = argparse.ArgumentParser()
    ap.add_argument("--vdd", nargs="+", type=float, default=[0.45])
    ap.add_argument("--temp", nargs="+", type=int, default=TEMPS)
    ap.add_argument("--t-nbl", nargs="+", type=int, default=T_NBL, help="ps the BL is held at -NBL")
    ap.add_argument("--t0", type=int, default=T0, help="ps the BL sits at 0 V before the boost")
    ap.add_argument("--n-is", type=int, default=N_IS)
    ap.add_argument("--no-static", action="store_true", help="skip the static comparison events")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--pause", type=float, default=0.0, help="seconds to rest after each task (keeps the laptop cooler)")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--summary-only", action="store_true")
    a = ap.parse_args()
    T0 = a.t0
    if a.quick:
        a.temp, a.t_nbl, a.n_is, a.no_static = [27], [100], 30, False
        global OUT
        OUT = "disturb_tr_quick"
    for v in a.vdd:
        if v not in CENTRE:
            sys.exit(f"VDD {v} not set up (CENTRE / SCAN at the top)")
    specs = build_specs(a.vdd, a.temp, a.t_nbl, a.n_is, not a.no_static, a.pause)
    if not a.summary_only:
        if not os.path.isdir(sc.PDK_DIR):
            sys.exit(f"PDK_DIR not found: {sc.PDK_DIR}")
        if "bl_v" not in sc.run_vtc.__code__.co_varnames or not hasattr(mm, "hlrf"):
            sys.exit("sram_char.py / mc_sram.py are too old - use the hand-off versions")
        todo = [s for s in specs if not os.path.exists(s["file"])]
        print(f"{len(todo)} of {len(specs)} task(s) to run, jobs={a.jobs}, PDK = {sc.PDK_DIR}", flush=True)
        t0 = time.time()
        it = mp.Pool(a.jobs).imap_unordered(task, todo) if a.jobs > 1 and len(todo) > 1 else map(task, todo)
        bad = 0
        for k, (spec, res, err) in enumerate(it, 1):
            if err:
                bad += 1
                print(f"  [{k}/{len(todo)}] {spec['key']}  ERROR {err}", flush=True)
                if bad >= 3 and k == bad:
                    sys.exit("first 3 tasks failed; stopping")
            else:
                print(f"  [{k}/{len(todo)}] {spec['key']}  {res['seconds']:.0f} s   (elapsed {time.time()-t0:.0f} s)", flush=True)
    summarize(specs)


if __name__ == "__main__":
    main()
