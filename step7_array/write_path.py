#!/usr/bin/env python3
"""
Real write path for the 8T-RW KV-cache column: driver width, boost capacitor and NBL pulse length, with the write and the
column-disturb yield simulated on the ACTUAL bitline waveform (FreePDK3D45 VTG, ngspice).
Needs, in this folder (step7_array): awac_char.py, sram_char.py, mc_sram.py, mc_assist.py, mc_disturb_tr.py,
macro_results.csv and disturb_tr_out/ (hold results).

    python3 write_path.py --quick                                   # smoke test (a few minutes)
    caffeinate -i nice -n 19 python3 write_path.py --jobs 4         # 0.45 V, 27 and 85 C (resumable)
    caffeinate -i nice -n 19 python3 write_path.py --vdd 0.50 --jobs 4
    python3 write_path.py --summary-only [--vdd 0.50]

WHY: mc_disturb_tr.py (and so the 0.45 V / 27 C PASS) drove the bitline with an IDEAL source: 0 V in 30 ps, -NBL 50 ps
later in 20 ps, held for T_NBL = 200 ps. A real column pulls a 40 fF bitline through a write-driver NMOS whose source is
the boosted NVSS node, against the selected cell and the leakage of the other 127 cells. The bitline then ramps instead
of stepping, so for the same pulse it reaches less negative levels for less time. Checked on single cells: with the
0.5 um driver of awac_char.py the bitline reached -19 mV while NVSS reached -96 mV; with 4 um and C0 = 27 fF the cell at
the ideal-waveform failure point (6.3 sigma) needed a ~1 ns pulse. A longer pulse also lengthens the column disturb.

THE COLUMN (awac_char.column, 'base' mode = the chosen design): selected 8T-RW cell, bitlines lumped to C_BL (macro
model, 40.6 fF), the other cells as a 126/127x access device storing the worst data, precharge, '0'-side write driver NMOS
(width W_D) with source NVSS, NBL generator C0 + clamp N0 + boost inverter (scaled with C0), '1' side driven by a PMOS.
Timing: WL and driver on at T_S, boost T0 = 50 ps after the bitline has fallen to 5 % of VDD at SF, WL off T_NBL after the
boost. For the disturb test an extra unselected cell (WL = 0, Q = 1 on the BL side) sits on the same bitlines.

DESIGN GRID: W_D x T_NBL (defaults 1, 2, 4 um x 300, 600, 1000 ps). For each point the boost capacitor is the LEVEL that
is scanned, like the NBL level in mc_disturb_tr.py:
    write   (SF, mismatch on the selected cell):  q_w(x) = smallest C0 that writes cell x          fails at C0 if q_w > C0
    disturb (FS, mismatch on the unselected cell): q_d(x) = smallest C0 that flips the unselected x  fails at C0 if q_d <= C0
found by bisection (13 steps; for the write, negative levels = no boost and the bitline low level raised above 0 V,
so cells that write without assist still have a continuous threshold, as in mc_disturb_tr.py). Most probable failure point (HL-RF) at the centre C0 (the C0 that gives -110 mV on the
bitline of a typical cell at SF), then N_IS importance samples whose thresholds give P(C0) for every C0 of the scan.
P_cell(C0) = 2 P_hold + 2 P_write + P_disturb (hold from disturb_tr_out, unchanged). Best C0 per design point.
AREA of the write path per column (assumptions, stated in the summary): C0 as a MOS capacitor at 9 fF/um2; driver and
boost inverter at 0.25 um2 per um of width. One write path per column (row-wide writes: 8,192 per tile).
OUTPUT: write_path_out/summary_v450.txt, results_v450.json and chosen_v450.json (smallest-area design point that passes
at the rated 27 C, or the best one if none passes) - awac_char.py uses chosen_v450.json as its baseline.
"""
import os, sys, math, json, time, argparse, csv, zlib
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
import multiprocessing as mp
from statistics import NormalDist
import numpy as np
import sram_char as sc
import mc_sram as mm
import awac_char as A

OUT = "write_path_out"
TEMPS = [27, 85]
WD_UM = [1, 2, 4]
TN_PS = [300, 600, 1000]
NBL_REF = 0.110                     # V: centre of the C0 scan = C0 giving this level on the bitline (typical, SF)
N_IS = 500
BIS = 13
SEED = 20261204
CAP_DENS = 9.0                      # fF/um2 (MOS capacitor)
UM2_PER_UM_W = 0.25                 # um2 per um of transistor width (driver, boost inverter)
COLS_PER_TILE = 8192
BITS = 1048576
ND = NormalDist()


def sig_eq(p):
    return -ND.inv_cdf(min(max(p, 1e-300), 1 - 1e-16))


def y128(p):
    return math.exp(BITS * math.log1p(-min(p, 0.999999)))


def vtag(vdd):
    return f"v{int(round(vdd * 1000))}"


def c_bl():
    for r in csv.DictReader(open("macro_results.csv")):
        if r["design"] == "8T-RW final" and r["rows"] == "128" and abs(float(r["vdd"]) - 0.45) < 1e-6:
            return float(r["C_BL_fF"]) * 1e-15, r
    raise SystemExit("no '8T-RW final' row in macro_results.csv")


def setup(vdd, T, wd_um=None, tn_ps=None):
    A.VDD = vdd
    A.setup(T)
    if wd_um is not None:
        A.W["drv"] = wd_um * 1000
    if tn_ps is not None:
        A.TNBL_PS = tn_ps
    sc.WORKDIR = os.path.join("runs_wpath", f"w{os.getpid()}")


# ------------------------------------------------------------------------------ single simulations
def times(t_fall, tn_ps):
    t_b = A.T_S + t_fall + A.T0_PS * 1e-12
    return t_b, t_b + 20e-12 + tn_ps * 1e-12


def level_kw(x_ff, spec):
    """Signed level x (fF): 0 <= x <= 4 c_c -> boost capacitor x fF (physical range, where the yield is read);
    x < 0 -> no boost and the driven-low bitline raised by |x| / c_c * NBL_REF volts (write cells that need no assist);
    x > 4 c_c -> C0 = 4 c_c plus a negative clamp source (disturb of nominal-like cells). Both extensions only keep the
    thresholds continuous for the most-probable-point search."""
    c_max = 4 * spec["c_c"]
    if x_ff < 0:
        return dict(c0_abs=0.0, v_src=-x_ff / spec["c_c"] * NBL_REF)
    if x_ff <= c_max:
        return dict(c0_abs=x_ff * 1e-15)
    # beyond the physical range (only used by the disturb MPP search near nominal): largest C0 plus a negative clamp
    # source, so the disturb threshold stays continuous
    return dict(c0_abs=c_max * 1e-15, v_src=-(x_ff - c_max) / spec["c_c"] * NBL_REF)


def run_once(spec, x_ff, dv):
    """True = the event happens (write: cell written; dist: unselected cell flipped) at signed level x (fF)."""
    cbl = spec["cbl"]
    kw = level_kw(x_ff, spec)
    if spec["event"] == "write":
        sc.DVT.clear(); sc.DVT.update(dv)
        if spec["mode"] == "awac":
            r = A.simulate("awac", "sf", cbl, t_win=spec["t_win"], tag="wa", **kw)
        else:
            r = A.simulate("base", "sf", cbl, t_fall=spec["t_fall"], tag="wb", t_boost=spec["t_boost"], t_end=spec["t_end"], **kw)
        sc.DVT.clear()
        return r["ok"]
    sc.DVT.clear()
    r = A.simulate(spec.get("mode", "base") if spec.get("mode") != "awac" else "base", "fs", cbl, t_fall=spec["t_fall"],
                   tag="wd", t_boost=spec["t_boost"], t_end=spec["t_end"], victim=dv, **kw)
    return not r["victim_ok"]


def threshold(spec, dv):
    """Smallest signed level (fF) at which the event happens; c_hi + 1 if not within the range, c_lo if already at c_lo."""
    lo, hi = spec["c_lo"], spec["c_hi"]
    if run_once(spec, lo, dv):
        return lo
    if not run_once(spec, hi, dv):
        return hi + 1.0
    for _ in range(BIS):
        mid = 0.5 * (lo + hi)
        if run_once(spec, mid, dv):
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def is_task(spec):
    """MPP + importance sampling of the threshold. spec: vdd, T, wd, tn, event, mode, dims, c_c, c_hi, timing, file."""
    t0 = time.time()
    try:
        setup(spec["vdd"], spec["T"], spec["wd"], spec["tn"])
        dims = list(mm.CORE) if spec["dims"] == "core" else list(A.DIMS)
        sig_all = A.sigmas()
        sig = {d: sig_all[d] for d in dims}
        keep_core = mm.CORE
        mm.CORE = dims                                  # hlrf works on mm.CORE
        cc = spec.get("c_centre", spec["c_c"])

        def g(ev, dv):
            q = threshold(spec, dv)
            return (cc - q) if spec["event"] == "write" else (q - cc)
        mm.g_event = g
        try:
            zstar, g0, it, note = mm.hlrf("write", sig)
        finally:
            mm.CORE = keep_core
        zstar = np.array(zstar, float)
        rng = np.random.default_rng([SEED, zlib.crc32(spec["key"].encode()), spec["T"], spec["seed"]])
        eps = rng.standard_normal((spec["n"], len(dims)))
        zz = 0.5 * float(zstar @ zstar)
        qs, ws, errs = [], [], 0
        for k in range(spec["n"]):
            z = zstar + eps[k]
            try:
                q = threshold(spec, {d: z[i] * sig[d] for i, d in enumerate(dims)})
            except Exception:
                q, errs = None, errs + 1
            qs.append(q)
            ws.append(math.exp(-float(z @ zstar) + zz))
        res = dict(spec={k: v for k, v in spec.items() if k != "file"}, beta=float(np.linalg.norm(zstar)), g_nominal=g0,
                   iters=it, note=note, q=qs, w=ws, errors=errs, seconds=time.time() - t0)
        json.dump(res, open(spec["file"], "w"))
        return spec, res, None
    except Exception as e:
        return spec, None, repr(e)


def p_of(res, c_ff):
    q, w = res["q"], np.asarray(res["w"])
    if res["spec"]["event"] == "write":
        f = np.array([1.0 if (x is None or x > c_ff) else 0.0 for x in q])
    else:
        f = np.array([1.0 if (x is None or x <= c_ff) else 0.0 for x in q])
    v = f * w
    sq = float((v ** 2).sum())
    return float(v.mean()), (float(v.sum() ** 2 / sq) if sq > 0 else 0.0)


# ------------------------------------------------------------------------------ nominal sizing
def nominal_task(spec):
    """BL fall time at SF and the centre C0 (bitline of a typical cell reaches -NBL_REF at SF) for one design point."""
    try:
        setup(spec["vdd"], spec["T"], spec["wd"], spec["tn"])
        cbl = spec["cbl"]
        sc.DVT.clear()
        body, _, _ = A.column("base", "sf", cbl, t_fall=8e-9)
        t, (bl,) = sc.run_ngspice("fall", body, "tran 2p 8e-9 0 5p", ["v(bl)"])
        idx = np.where((t > A.T_S) & (bl <= 0.05 * spec["vdd"]))[0]
        t_fall = float(t[idx[0]] - A.T_S) if len(idx) else 6e-9
        t_b, t_e = times(t_fall, spec["tn"])

        def bl_at(c_ff, corner="sf"):
            r = A.simulate("base", corner, cbl, t_fall=t_fall, tag="nm", c0_abs=c_ff * 1e-15, t_boost=t_b, t_end=t_e)
            return r["bl_min"], r
        lo, hi = 1.0, 20.0
        while bl_at(hi)[0] > -NBL_REF and hi < 400:
            lo, hi = hi, hi * 2
        for _ in range(10):
            mid = 0.5 * (lo + hi)
            if bl_at(mid)[0] > -NBL_REF:
                lo = mid
            else:
                hi = mid
        c_c = hi
        grid = {}
        for f in (0.5, 0.75, 1.0, 1.5, 2.0, 3.0):
            b_sf, r_sf = bl_at(c_c * f, "sf")
            b_fs, _ = bl_at(c_c * f, "fs")
            grid[f"{c_c * f:.3f}"] = dict(bl_sf=b_sf, bl_fs=b_fs, nvss_sf=r_sf["nvss_min"], ok_sf=r_sf["ok"])
        _, r_tt = bl_at(c_c, "tt")
        out = dict(t_fall=t_fall, t_boost=t_b, t_end=t_e, c_c=c_c, grid=grid, e_tt=r_tt["energy"],
                   window=t_e - A.T_S)
        return spec, out, None
    except Exception as e:
        return spec, None, repr(e)


def run_pool(fn, specs, jobs):
    if jobs > 1 and len(specs) > 1:
        with mp.Pool(min(jobs, len(specs))) as pool:
            return list(pool.imap_unordered(fn, specs))
    return [fn(s) for s in specs]


def p_hold(vdd, T):
    try:
        return json.load(open(os.path.join("disturb_tr_out", f"{vtag(vdd)}_T{T}_hold_n500.json")))["p"]
    except Exception:
        return None


def area_um2(wd_um, c_ff, cbl):
    k = (c_ff * 1e-15) / A.c0_for(cbl)
    return c_ff / CAP_DENS + UM2_PER_UM_W * (wd_um + k * (A.W["bn"] + A.W["bp"]) * 1e-3)


# ------------------------------------------------------------------------------ main
def main():
    global OUT, BIS
    ap = argparse.ArgumentParser()
    ap.add_argument("--vdd", type=float, default=0.45)
    ap.add_argument("--temps", type=int, nargs="+", default=TEMPS)
    ap.add_argument("--wd", type=float, nargs="+", default=WD_UM, help="driver widths, um")
    ap.add_argument("--tnbl", type=int, nargs="+", default=TN_PS, help="NBL pulse lengths, ps")
    ap.add_argument("--n-is", type=int, default=N_IS)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--summary-only", action="store_true")
    a = ap.parse_args()
    if a.quick:
        OUT, a.temps, a.wd, a.tnbl, a.n_is, BIS = "write_path_quick", [27], [2], [600], 16, 10
        mm.HLRF_ITERS = 2
    os.makedirs(os.path.join(OUT, "is"), exist_ok=True)
    cbl, mrow = c_bl()
    vt = vtag(a.vdd)
    st_path = os.path.join(OUT, f"nominal_{vt}.json")
    N = json.load(open(st_path)) if os.path.exists(st_path) else {}
    t0 = time.time()
    print(f"PDK = {sc.PDK_DIR}, VDD {a.vdd} V, C_BL {cbl*1e15:.1f} fF, driver {a.wd} um, T_NBL {a.tnbl} ps, "
          f"temps {a.temps}, jobs {a.jobs}", flush=True)
    pts = [(T, wd, tn) for T in a.temps for wd in a.wd for tn in a.tnbl]
    key = lambda T, wd, tn: f"T{T}_wd{wd:g}_tn{tn}"
    if not a.summary_only:
        specs = [dict(vdd=a.vdd, T=T, wd=wd, tn=tn, cbl=cbl) for T, wd, tn in pts if key(T, wd, tn) not in N]
        if specs:
            print(f"nominal sizing: {len(specs)} design points", flush=True)
        for spec, out, err in run_pool(nominal_task, specs, a.jobs):
            if err:
                print("  ERROR nominal", spec, err[:300]); continue
            N[key(spec["T"], spec["wd"], spec["tn"])] = out
            print(f"  {key(spec['T'], spec['wd'], spec['tn'])}: BL fall {out['t_fall']*1e12:.0f} ps, C0 for -110 mV on the BL "
                  f"{out['c_c']:.1f} fF, window {out['window']*1e9:.2f} ns", flush=True)
            json.dump(N, open(st_path, "w"), indent=1)
        specs = []
        for T, wd, tn in pts:
            k = key(T, wd, tn)
            if k not in N:
                continue
            nm_ = N[k]
            for ev in ("write", "dist"):
                f = os.path.join(OUT, "is", f"{vt}_{k}_{ev}_n{a.n_is}.json")
                if os.path.exists(f):
                    continue
                specs.append(dict(vdd=a.vdd, T=T, wd=wd, tn=tn, event=ev, mode="base", dims="core", cbl=cbl,
                                  c_c=nm_["c_c"], c_lo=(-2 * nm_["c_c"] if ev == "write" else 0.0), c_hi=(4 if ev == "write" else 12) * nm_["c_c"], t_fall=nm_["t_fall"], t_boost=nm_["t_boost"],
                                  t_end=nm_["t_end"], n=a.n_is, seed=0, key=f"{k}_{ev}", file=f))
        if specs:
            print(f"importance sampling: {len(specs)} runs of {a.n_is} samples (+ MPP search), longest first", flush=True)
            specs.sort(key=lambda s: -s["tn"])
            for spec, res, err in run_pool(is_task, specs, a.jobs):
                if err:
                    print("  ERROR IS", spec["key"], err[:300]); continue
                p, ess = p_of(res, spec["c_c"])
                print(f"  {spec['key']:28s} beta {res['beta']:.2f}  P at centre C0 {p:.2e} (ESS {ess:.0f})  "
                      f"{res['seconds']/60:.1f} min  {res['note']}", flush=True)
    summarize(a, N, pts, key, cbl, mrow)
    print(f"({time.time()-t0:.0f} s)")


def summarize(a, N, pts, key, cbl, mrow):
    vt = vtag(a.vdd)
    L = [f"\n=== Real write path of the 8T-RW column at {a.vdd} V (actual bitline waveform; write at SF, disturb at FS) ===",
         f"C_BL {cbl*1e15:.1f} fF; NBL pulse = time from the boost to WL off; level scanned = boost capacitor C0.",
         f"Area per column: C0 at {CAP_DENS} fF/um2 + driver and boost inverter at {UM2_PER_UM_W} um2/um (assumptions); x {COLS_PER_TILE} per tile.",
         f"Yield target: P_cell <= {1-0.99**(1/BITS):.3e} (99 % of 128 KB)."]
    rows = []
    for T, wd, tn in pts:
        k = key(T, wd, tn)
        nm_ = N.get(k)
        fw = os.path.join(OUT, "is", f"{vt}_{k}_write_n{a.n_is}.json")
        fd = os.path.join(OUT, "is", f"{vt}_{k}_dist_n{a.n_is}.json")
        if not nm_ or not (os.path.exists(fw) and os.path.exists(fd)):
            continue
        rw, rd = json.load(open(fw)), json.load(open(fd))
        ph = p_hold(a.vdd, T) or 0.0
        best = None
        for f in np.linspace(0.5, 3.0, 101):
            c = nm_["c_c"] * f
            pw, ew = p_of(rw, c)
            pd, ed = p_of(rd, c)
            pc = 2 * ph + 2 * pw + pd
            if best is None or pc < best["pc"]:
                best = dict(c=c, pw=pw, ew=ew, pd=pd, ed=ed, pc=pc)
        grid = sorted(((float(c), v) for c, v in nm_["grid"].items()), key=lambda x: x[0])
        cs = [g[0] for g in grid]
        bl_sf = float(np.interp(best["c"], cs, [g[1]["bl_sf"] for g in grid]))
        bl_fs = float(np.interp(best["c"], cs, [g[1]["bl_fs"] for g in grid]))
        ar = area_um2(wd, best["c"], cbl)
        rows.append(dict(T=T, wd=wd, tn=tn, c_c=nm_["c_c"], beta_w=rw["beta"], beta_d=rd["beta"], ph=ph, bl_sf=bl_sf,
                         bl_fs=bl_fs, window_ns=nm_["window"] * 1e9, area_um2=ar,
                         area_tile_mm2=ar * COLS_PER_TILE * 1e-6, **best))
    L.append(f"\n{'T':>3s} {'W_D':>4s} {'T_NBL':>6s} {'window':>7s} {'best C0':>8s} {'BL SF/FS':>13s} {'P_write':>13s} "
             f"{'P_disturb':>13s} {'P_cell':>9s} {'sigma':>6s} {'Y128':>6s} {'area/col':>9s} {'per tile':>9s}")
    L.append(f"{'C':>3s} {'um':>4s} {'ps':>6s} {'ns':>7s} {'fF':>8s} {'mV':>13s} {'(ESS)':>13s} {'(ESS)':>13s} "
             f"{'':>9s} {'':>6s} {'%':>6s} {'um2':>9s} {'mm2':>9s}")
    for r in rows:
        L.append(f"{r['T']:3d} {r['wd']:4g} {r['tn']:6d} {r['window_ns']:7.2f} {r['c']:8.1f} "
                 f"{r['bl_sf']*1e3:6.0f}/{r['bl_fs']*1e3:<6.0f} {r['pw']:8.1e}({r['ew']:3.0f}) {r['pd']:8.1e}({r['ed']:3.0f}) "
                 f"{r['pc']:9.2e} {sig_eq(r['pc']):6.2f} {100*y128(r['pc']):6.1f} {r['area_um2']:9.2f} {r['area_tile_mm2']:9.4f}")
    # chosen: rated temperature 27 C; smallest area among passing points; else best sigma
    r27 = [r for r in rows if r["T"] == 27]
    passing = [r for r in r27 if y128(r["pc"]) >= 0.99]
    ch = min(passing, key=lambda r: (r["area_um2"], r["window_ns"])) if passing else (min(r27, key=lambda r: r["pc"]) if r27 else None)
    if ch:
        hot = next((r for r in rows if r["T"] == 85 and r["wd"] == ch["wd"] and r["tn"] == ch["tn"]), None)
        L.append(f"\nCHOSEN ({'smallest area that passes at 27 C' if passing else 'NO design point passes at 27 C: best one'}): "
                 f"driver {ch['wd']:g} um, T_NBL {ch['tn']} ps, C0 {ch['c']:.1f} fF -> 27 C: {sig_eq(ch['pc']):.2f} sigma, "
                 f"Y128 {100*y128(ch['pc']):.1f} %"
                 + (f"; 85 C at the same C0: see the 85 C row ({sig_eq(hot['pc']):.2f} sigma at its own best C0)" if hot else ""))
        if hot:
            rw = json.load(open(os.path.join(OUT, "is", f"{vt}_{key(85, ch['wd'], ch['tn'])}_write_n{a.n_is}.json")))
            rd = json.load(open(os.path.join(OUT, "is", f"{vt}_{key(85, ch['wd'], ch['tn'])}_dist_n{a.n_is}.json")))
            pw, _ = p_of(rw, ch["c"]); pd, _ = p_of(rd, ch["c"])
            pc85 = 2 * hot["ph"] + 2 * pw + pd
            ch["pc85_same_c"] = pc85
            L.append(f"   85 C with the 27 C design (C0 {ch['c']:.1f} fF): P_write {pw:.2e}, P_disturb {pd:.2e}, P_cell {pc85:.2e}"
                     f" -> {sig_eq(pc85):.2f} sigma, Y128 {100*y128(pc85):.1f} %")
        wc = float(mrow["t_cycle_write_ns"]) - float(mrow["t_write_pulse_ns"]) + ch["window_ns"]
        L.append(f"   write window {ch['window_ns']:.2f} ns (ideal model: {float(mrow['t_write_pulse_ns']):.2f} ns); write cycle "
                 f"{wc:.2f} ns vs tile clock {float(mrow['t_cycle_ns']):.2f} ns (0.45 V macro)")
        L.append(f"   write-path area {ch['area_tile_mm2']:.4f} mm2 per tile ({100*ch['area_tile_mm2']/float(mrow['area_mm2']):.1f} % of "
                 f"{float(mrow['area_mm2']):.4f} mm2; the ideal-waveform model had none)")
        json.dump(dict(vdd=a.vdd, wd_um=ch["wd"], tn_ps=ch["tn"], c0_fF=ch["c"], passes_27C=bool(passing), row=ch),
                  open(os.path.join(OUT, f"chosen_{vt}.json"), "w"), indent=1, default=str)
    L.append("\nReference (ideal bitline source, mc_disturb_tr.py): 0.45 V 6.14 sigma at 27 C, 5.48 sigma at 85 C; "
             "0.50 V 6.80 / 6.35 sigma. ESS < 30 in brackets: that probability is an order of magnitude only.")
    txt = "\n".join(L)
    print(txt)
    open(os.path.join(OUT, f"summary_{vt}.txt"), "w").write(txt + "\n")
    json.dump(dict(rows=rows, nominal=N), open(os.path.join(OUT, f"results_{vt}.json"), "w"), indent=1, default=str)
    print(f"-> {OUT}/summary_{vt}.txt")


if __name__ == "__main__":
    main()
