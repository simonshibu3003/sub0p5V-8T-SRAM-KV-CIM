#!/usr/bin/env python3
"""
Recipe step 5: Monte Carlo with mismatch, importance sampling for the tail.   Needs sram_char.py alongside.
Run from AMCAS_final:

    python3 mc_sram.py --quick                     # ALWAYS FIRST: one case, 100+100 samples (~30 s): checks it runs and times it
    python3 mc_sram.py --jobs 8                    # everything: 5 designs x VDD 0.35-0.50 x A_VT 1-4   (hours on 1 core)
    python3 mc_sram.py --design 6T-A --vdd 0.4 0.45 --avt 2 3 --jobs 4
    python3 mc_sram.py --summary-only              # rebuild the summary CSVs / tables from finished cases
    python3 mc_sram.py --design 6T-A --jobs 2 --max-cases 4 --pause 30   # a small, cool batch; rerun the same line for the next 4

METHOD (reported with every number, as the lecture asks)
  Variation  : independent threshold-voltage mismatch per transistor, zero mean, sigma_Vth = A_VT / sqrt(W*L)
               (Pelgrom).  The same A_VT is used for NMOS and PMOS.  Nothing else varies.  A_VT is a parameter.
  Corners    : stability (hold SNM, read / half-select SNM) at FS, write margin at SF, read current at SS.
               Assist levels are fixed at the designed values (not re-trimmed per sample).
  Failure    : write margin <= 0 (cell cannot be written) or an SNM lobe <= 0.5 mV (collapsed = state lost; a collapsed
               lobe sits at ~0, it never goes negative).
               SNM = the smaller of two butterfly lobes, and a write can be of either polarity, so each event is
               counted for both mirror cases:  P_event = 2 * P(one lobe / one polarity)  (exact for these symmetric cells).
  Estimator  : MEAN-SHIFT IMPORTANCE SAMPLING.  The shift point is the most probable failure point found with
               HL-RF iterations on finite-difference sensitivities; N_IS shifted samples are then simulated for real
               and weighted by the likelihood ratio, so P_fail is MEASURED down to ~1e-11, not extrapolated.
  Cross-check: a plain Monte Carlo of N_MC samples (same A_VT) gives mean, sigma, skewness, kurtosis, empirical failures
               and the 'naive Gaussian' tail P = Phi(-mean/sigma) - the extrapolation the lecture warns about.
  Array yield: Y = (1 - P_cell)^bits for a 32 KB (262,144 bits) and a 128 KB (1,048,576 bits) macro, no repair.
               PASS = Y(128 KB) >= 99 %.  The sigma-equivalent of P_cell is also compared with K = 6.6.
"""
import os, sys, math, json, argparse, time, csv, glob
import multiprocessing as mp
from statistics import NormalDist
import numpy as np
import sram_char as sc

# ============================ USER CONFIG ====================================
VDDS = [0.35, 0.40, 0.45, 0.50]
A_VT = [1.0, 2.0, 3.0, 4.0]                 # mV*um
N_MC, N_IS = 1000, 1000                     # plain-MC samples and importance-sampling samples per event
SEED = 20261128
HV = 0.005                                  # V, finite-difference step for sensitivities
HLRF_ITERS = 5
RMAX = 14.0                                 # sigma: search limit for the failure boundary
FAIL_EPS = 0.5e-3                           # V: an SNM lobe <= this counts as collapsed (a collapsed lobe sits at ~0, never below)
K_SIGMA = 6.6
BITS = {"32KB": 262144, "128KB": 1048576}
YIELD_TARGET = 0.99
OUT = "mc_results"
VTC_DIV_MC = 800                            # SNM sweep resolution during MC (VDD/800)

A6 = {0.35: (93, 150, 0), 0.40: (54, 105, 0), 0.45: (21, 55, 0), 0.50: (0, 20, 0)}
DESIGNS = {
    "6T":      dict(cell="6T", sizes=dict(pu=90, ax=120, pd=180), assist=None, regimes=["6T"]),
    "8T":      dict(cell="8T", sizes=dict(pu=90, ax=180, pd=90, rda=180, rdb=180), assist=None, regimes=["HS", "RW"]),
    "6T-A":    dict(cell="6T", sizes=dict(pu=90, ax=90, pd=180), assist=A6, regimes=["6T"]),
    "8T-HS-A": dict(cell="8T", sizes=dict(pu=90, ax=90, pd=180, rda=180, rdb=180),
                    assist={v: (a[0], a[1], 100) for v, a in A6.items()}, regimes=["HS"]),
    "8T-RW-A": dict(cell="8T", sizes=dict(pu=90, ax=180, pd=90, rda=180, rdb=180),
                    assist={v: (0, 0, 100) for v in A6}, regimes=["RW"]),
}
EVENTS = {"6T": ["hold", "stab", "write"], "HS": ["hold", "stab", "write"], "RW": ["hold", "write"]}
# =============================================================================

ND = NormalDist()
CORE = ["pu1", "pd1", "ax1", "pu2", "pd2", "ax2"]
CTX = {}


def sigma_eq(p):
    p = min(max(p, 1e-300), 1 - 1e-16)
    return -ND.inv_cdf(p)


# ----------------------------------------------------------------------------- simulation wrappers
def set_dvt(dv):
    sc.DVT.clear()
    sc.DVT.update({k: float(v) for k, v in dv.items() if v})


def lobes(kind, dv):
    cell, vdd = CTX["cell"], CTX["vdd"]
    set_dvt(dv)
    wl = 0.0 if kind == "hold" else (sc.wl_read(vdd) if cell == "6T" else sc.wl_write(vdd))
    x, oa, ob = sc.run_vtc(cell, "fs", vdd, False, "t", wl_v=wl)
    return sc.snm_lobes(x, oa, ob)


def write_margin(dv):
    """Highest BL that still flips the cell (+NBL), coarse sweep then a 0.2 mV refinement of the bracket."""
    cell, vdd = CTX["cell"], CTX["vdd"]
    set_dvt(dv)
    nbl = sc.ASSIST["nbl"]

    def body(start):
        b = [sc.header("sf"), f"Vdd vdd 0 {vdd}", f"Vwl wl 0 {sc.wl_write(vdd)}", f"Vbl bl 0 {start}", f"Vblb blb 0 {vdd}"]
        b += sc.full_cell(cell, sc.SIZES[cell])
        if cell == "8T":
            b += ["Vrwl rwl 0 0", "Vrbl rbl 0 0"]
        b.append(f".nodeset v(q)={vdd} v(qb)=0")
        return "\n".join(b)

    bl, (q, qb) = sc.run_ngspice("w1", body(vdd), f"dc Vbl {vdd} {-sc.BL_SWEEP_FLOOR} -{vdd/200:.6g}", ["v(q)", "v(qb)"])
    fl = q < qb
    if fl[0]:
        return vdd + nbl                                        # flips even with BL at VDD
    if not fl.any():
        return nbl - sc.BL_SWEEP_FLOOR - 0.01                   # no flip down to the floor: clear failure
    k = int(np.argmax(fl))
    hi, lo = float(bl[k - 1]), float(bl[k])
    bl2, (q2, qb2) = sc.run_ngspice("w2", body(hi), f"dc Vbl {hi:.6g} {lo:.6g} -0.0002", ["v(q)", "v(qb)"])
    f2 = q2 < qb2
    if f2[0] or not f2.any():
        return lo + nbl
    return float(bl2[int(np.argmax(f2))]) + nbl


def g_event(ev, dv):
    """Margin (V) of one failure event for one lobe / one write polarity; None on a simulator failure."""
    try:
        if ev == "write":
            return write_margin(dv)
        return lobes(ev, dv)[0]
    except Exception:
        return None


def eval_all(dv):
    """Every metric of one mismatch sample (plain Monte Carlo)."""
    cell, vdd = CTX["cell"], CTX["vdd"]
    o = {}
    try:
        a, b = lobes("hold", dv); o["hold_a"], o["hold_b"] = a, b
        if CTX["has_stab"]:
            a, b = lobes("stab", dv); o["stab_a"], o["stab_b"] = a, b
        o["write"] = write_margin(dv)
        set_dvt(dv)
        _, _, i, flip = sc.measure_read_op(cell, "ss", vdd, "r")
        o["ln_iread"] = math.log(i) if i > 0 else float("nan")
        o["read_flip"] = bool(flip)
        o["err"] = 0
    except Exception:
        o["err"] = 1
    return o


# ----------------------------------------------------------------------------- importance sampling
def thr_of(ev):
    return 0.0 if ev == "write" else FAIL_EPS


def hlrf(ev, sig):
    """Most probable failure point (standard-normal space): alternate (1) bisection along the current direction to the
    failure boundary and (2) a finite-difference gradient there to update the direction (HL-RF style)."""
    n = len(CORE)
    thr = thr_of(ev)

    def g_at(z):
        return g_event(ev, {d: z[i] * sig[d] for i, d in enumerate(CORE)})

    def grad_at(z):
        gr = np.zeros(n)
        for i, d in enumerate(CORE):
            h = HV / sig[d]
            zp, zm = z.copy(), z.copy()
            zp[i] += h
            zm[i] -= h
            gp, gm = g_at(zp), g_at(zm)
            if gp is not None and gm is not None:
                gr[i] = (gp - gm) / (2 * h)
        return gr

    z0 = np.zeros(n)
    g0 = g_at(z0)
    if g0 is None:
        return z0, None, 0, "nominal simulation failed"
    if g0 <= thr:
        return z0, g0, 0, "nominal already fails"
    grad = grad_at(z0)
    if np.linalg.norm(grad) < 1e-12:
        return z0, g0, 0, "flat"
    d = -grad / np.linalg.norm(grad)
    z, iters = z0, 0
    for it in range(HLRF_ITERS):
        ghi = g_at(RMAX * d)
        if ghi is not None and ghi > thr:
            return RMAX * d, g0, it, f"no failure within {RMAX:.0f} sigma along the gradient direction"
        lo, hi = 0.0, RMAX
        for _ in range(9):
            mid = 0.5 * (lo + hi)
            gm = g_at(mid * d)
            if gm is None or gm <= thr:
                hi = mid
            else:
                lo = mid
        z = hi * d
        iters = it + 1
        gr = grad_at(0.92 * z)                   # gradient slightly inside the safe side (avoids the collapse kink)
        nr = np.linalg.norm(gr)
        if nr < 1e-12:
            break
        dn = -gr / nr
        if float(d @ dn) > 0.999:
            break
        d = dn
    return z, g0, iters, ""


def is_estimate(ev, zstar, eps, sig):
    n = len(eps)
    vals = np.zeros(n)
    errs = 0
    zz = 0.5 * float(zstar @ zstar)
    for k in range(n):
        z = zstar + eps[k]
        g = g_event(ev, {d: z[i] * sig[d] for i, d in enumerate(CORE)})
        if g is None or math.isnan(g):
            errs += 1
            fail = True                                         # conservative: a failed simulation counts as a failure
        else:
            fail = g <= thr_of(ev)
        vals[k] = math.exp(-float(z @ zstar) + zz) if fail else 0.0
    p = float(vals.mean())
    se = float(vals.std(ddof=1) / math.sqrt(n))
    sq = float((vals ** 2).sum())
    ess = float(vals.sum() ** 2 / sq) if sq > 0 else 0.0
    return p, se, ess, int((vals > 0).sum()), errs


def mstats(x):
    x = np.asarray([v for v in x if v is not None and not math.isnan(v)], float)
    if len(x) < 5:
        return dict(mean=float("nan"), std=float("nan"), skew=float("nan"), exkurt=float("nan"), min=float("nan"))
    m, s = x.mean(), x.std(ddof=1)
    return dict(mean=float(m), std=float(s), skew=float(((x - m) ** 3).mean() / s ** 3),
                exkurt=float(((x - m) ** 4).mean() / s ** 4 - 3), min=float(x.min()))


# ----------------------------------------------------------------------------- one case
def check_delvto_sign():
    """NMOS and PMOS must both get weaker (less current) for dv > 0 with the PSIGN in sram_char."""
    def cur(dv):
        sc.DVT.clear(); sc.DVT["tn"] = dv; sc.DVT["tp"] = dv
        b = [sc.header("tt"), "Vdd vdd 0 0.4", "Vgn gn 0 0.4", "Vgp gp 0 0", "Vn dn 0 0.4", "Vp dp 0 0",
             sc.mos("tn", "dn", "gn", "0", "0", "n", 90e-9), sc.mos("tp", "dp", "gp", "vdd", "vdd", "p", 90e-9)]
        _, (i1, i2) = sc.run_ngspice("sgn", "\n".join(b), "dc Vdd 0.4 0.4 1", ["i(Vn)", "i(Vp)"])
        sc.DVT.clear()
        return abs(float(i1[0])), abs(float(i2[0]))
    n0, p0 = cur(0.0)
    n1, p1 = cur(0.03)
    return n1 < n0 and p1 < p0, (n0, n1, p0, p1)


def run_case(spec):
    t0 = time.time()
    sc.WORKDIR = os.path.join("runs_mc", f"w{os.getpid()}")
    sc.KEEP_FILES = False
    sc.VTC_DIV = VTC_DIV_MC
    D = DESIGNS[spec["design"]]
    cell, vdd, avt = D["cell"], spec["vdd"], spec["avt"]
    sc.SIZES[cell] = {k: v * 1e-9 for k, v in D["sizes"].items()}
    ud, nbl, rb = D["assist"][vdd] if D["assist"] else (0, 0, 0)
    sc.ASSIST.update(wl_ud_read=(ud / 1e3 if cell == "6T" else 0.0), wl_ud_write=ud / 1e3, nbl=nbl / 1e3,
                     rwl_boost=(rb / 1e3 if cell == "8T" else 0.0))
    ok, cur = check_delvto_sign()
    if not ok:
        sc.PSIGN = -sc.PSIGN
        ok, cur = check_delvto_sign()
        if not ok:
            raise RuntimeError(f"delvto sign check failed (currents {cur}); the mismatch direction cannot be trusted")
    alldev = CORE + (["rda", "rdb"] if cell == "8T" else [])
    wmap = {"pu1": "pu", "pu2": "pu", "pd1": "pd", "pd2": "pd", "ax1": "ax", "ax2": "ax", "rda": "rda", "rdb": "rdb"}
    sig = {d: avt * 1e-3 / math.sqrt((D["sizes"][wmap[d]] * 1e-3) * (sc.L * 1e6)) for d in alldev}
    has_stab = any(r in ("6T", "HS") for r in D["regimes"])
    CTX.update(cell=cell, vdd=vdd, has_stab=has_stab)
    events = ["hold"] + (["stab"] if has_stab else []) + ["write"]
    di = list(DESIGNS).index(spec["design"])

    # ---- plain Monte Carlo (same random numbers for every VDD and A_VT of this design)
    rng = np.random.default_rng([SEED, di, 0])
    Z = rng.standard_normal((spec["n_mc"], len(alldev)))
    rows = [eval_all({d: Z[k, i] * sig[d] for i, d in enumerate(alldev)}) for k in range(spec["n_mc"])]
    good = [r for r in rows if r.get("err") == 0]
    mc = {}
    for key in ("hold_a", "hold_b", "stab_a", "stab_b", "write", "ln_iread"):
        if good and key in good[0]:
            mc[key] = mstats([r[key] for r in good])
    mc["n_errors"] = len(rows) - len(good)
    mc["read_flips"] = int(sum(1 for r in good if r.get("read_flip")))
    mc["fail_hold"] = int(sum(1 for r in good if min(r["hold_a"], r["hold_b"]) <= FAIL_EPS))
    mc["fail_stab"] = int(sum(1 for r in good if has_stab and min(r["stab_a"], r["stab_b"]) <= FAIL_EPS))
    mc["fail_write"] = int(sum(1 for r in good if r["write"] <= 0))
    mc["fail_hold_lobe_a"] = int(sum(1 for r in good if r["hold_a"] <= FAIL_EPS))
    mc["fail_stab_lobe_a"] = int(sum(1 for r in good if has_stab and r["stab_a"] <= FAIL_EPS))

    # ---- importance sampling per event
    evres = {}
    for ei, ev in enumerate(events):
        zstar, g_nom, iters, note = hlrf(ev, sig)
        eps = np.random.default_rng([SEED, di, 1 + ei]).standard_normal((spec["n_is"], len(CORE)))
        p, se, ess, hits, errs = is_estimate(ev, zstar, eps, sig)
        key = {"hold": "hold_a", "stab": "stab_a", "write": "write"}[ev]
        st = mc.get(key, {})
        naive_p1 = ND.cdf(-st["mean"] / st["std"]) if st and st.get("std", 0) > 0 else float("nan")
        evres[ev] = dict(g_nominal=g_nom, beta_hl=float(np.linalg.norm(zstar)), hlrf_iters=iters, note=note,
                         p_one=p, se_one=se, ess=ess, hits=hits, sim_errors=errs, k=2,
                         p_event=min(1.0, 2 * p), naive_p_event=min(1.0, 2 * naive_p1) if not math.isnan(naive_p1) else float("nan"),
                         zstar=[float(v) for v in zstar])
    return dict(design=spec["design"], vdd=vdd, avt=avt, n_mc=spec["n_mc"], n_is=spec["n_is"], seed=SEED,
                sigma_vth_mV={d: sig[d] * 1e3 for d in alldev}, events=evres, mc=mc, assist_mV=dict(ud=ud, nbl=nbl, rb=rb),
                regimes=D["regimes"], seconds=time.time() - t0)


# ----------------------------------------------------------------------------- summary
def yield_of(p, bits):
    return math.exp(bits * math.log1p(-min(p, 1 - 1e-16)))


def summarize(out):
    cases = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(out, "cases", "*.json")))]
    if not cases:
        print("no finished cases in", out); return
    cell_rows, ev_rows = [], []
    for c in cases:
        for ev, r in c["events"].items():
            ev_rows.append(dict(design=c["design"], vdd=c["vdd"], avt=c["avt"], event=ev, g_nominal_mV=r["g_nominal"] * 1e3,
                                beta_hl=r["beta_hl"], p_event_IS=r["p_event"], se_rel=(2 * r["se_one"] / r["p_event"]) if r["p_event"] > 0 else float("nan"),
                                sigma_eq_IS=sigma_eq(r["p_event"]) if r["p_event"] > 0 else float("inf"),
                                p_event_naive_gauss=r["naive_p_event"], ess=r["ess"], is_hits=r["hits"], sim_errors=r["sim_errors"],
                                n_is=c["n_is"], n_mc=c["n_mc"]))
        for rg in c["regimes"]:
            evs = EVENTS[rg]
            p = min(1.0, sum(c["events"][e]["p_event"] for e in evs))
            pn = sum(c["events"][e]["naive_p_event"] for e in evs)
            cell_rows.append(dict(design=c["design"], regime=rg, vdd=c["vdd"], avt=c["avt"], UD=c["assist_mV"]["ud"],
                                  NBL=c["assist_mV"]["nbl"], RB=c["assist_mV"]["rb"], p_cell=p,
                                  sigma_eq=sigma_eq(p) if p > 0 else float("inf"),
                                  yield_32KB=yield_of(p, BITS["32KB"]), yield_128KB=yield_of(p, BITS["128KB"]),
                                  pass_99pct_128KB=yield_of(p, BITS["128KB"]) >= YIELD_TARGET,
                                  pass_6p6_sigma=(sigma_eq(p) if p > 0 else 99) >= K_SIGMA,
                                  p_cell_naive_gauss=pn, n_is=c["n_is"], n_mc=c["n_mc"], seed=c["seed"],
                                  limiting_event=max(evs, key=lambda e: c["events"][e]["p_event"])))
    os.makedirs(out, exist_ok=True)
    for name, rows in (("mc_events.csv", ev_rows), ("mc_cells.csv", cell_rows)):
        with open(os.path.join(out, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    # minimum passing VDD
    vm = []
    for key in sorted({(r["design"], r["regime"], r["avt"]) for r in cell_rows}):
        rs = sorted([r for r in cell_rows if (r["design"], r["regime"], r["avt"]) == key], key=lambda r: r["vdd"])
        ps = [r["vdd"] for r in rs if r["pass_99pct_128KB"]]
        p6 = [r["vdd"] for r in rs if r["pass_6p6_sigma"]]
        vm.append(dict(design=key[0], regime=key[1], avt=key[2], vdds_tested=" ".join(f"{r['vdd']:.2f}" for r in rs),
                       vmin_yield99_128KB=min(ps) if ps else "none tested passes", vmin_6p6_sigma=min(p6) if p6 else "none tested passes"))
    with open(os.path.join(out, "mc_vmin.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(vm[0])); w.writeheader(); w.writerows(vm)
    n = cases[0]
    print(f"\nMETHOD: threshold mismatch, sigma_Vth = A_VT/sqrt(W*L); mean-shift importance sampling "
          f"(N_IS = {n['n_is']} per event) + plain MC (N_MC = {n['n_mc']}); seed {n['seed']}.")
    print("Fail = margin <= 0; P_cell = sum of hold + read/half-select + write events (x2 for lobe/polarity); "
          "yield = (1-P)^bits, no repair.")
    for key in sorted({(r["design"], r["regime"]) for r in cell_rows}):
        print(f"\n=== {key[0]} [{key[1]}]   (sigma_eq = Phi^-1 of P_cell; PASS = yield(128KB) >= 99%)")
        print("  A_VT  VDD   UD NBL RB |   P_cell    sigma_eq  naive-Gauss P | Y(32KB)  Y(128KB) | limiting  pass99 pass6.6")
        for r in sorted([r for r in cell_rows if (r["design"], r["regime"]) == key], key=lambda r: (r["avt"], r["vdd"])):
            print(f"  {r['avt']:4.1f}  {r['vdd']:.2f} {r['UD']:4.0f}{r['NBL']:4.0f}{r['RB']:4.0f} | {r['p_cell']:9.2e}  {r['sigma_eq']:7.2f}   {r['p_cell_naive_gauss']:9.2e} |"
                  f" {r['yield_32KB']:7.4f}  {r['yield_128KB']:7.4f} | {r['limiting_event']:7s}  {'yes' if r['pass_99pct_128KB'] else 'NO':>5s}  {'yes' if r['pass_6p6_sigma'] else 'NO':>5s}")
    print("\nLowest tested VDD that passes (yield(128KB) >= 99%):")
    for r in vm:
        print(f"  {r['design']:8s} [{r['regime']}]  A_VT={r['avt']:.1f}:  {r['vmin_yield99_128KB']}   (6.6 sigma: {r['vmin_6p6_sigma']})")
    print(f"\nFiles: {out}/mc_cells.csv, mc_events.csv, mc_vmin.csv")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", nargs="+", default=list(DESIGNS), choices=list(DESIGNS))
    ap.add_argument("--vdd", nargs="+", type=float, default=VDDS)
    ap.add_argument("--avt", nargs="+", type=float, default=A_VT)
    ap.add_argument("--n-mc", type=int, default=N_MC)
    ap.add_argument("--n-is", type=int, default=N_IS)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--max-cases", type=int, default=0, help="run at most this many unfinished cases, then stop (batching)")
    ap.add_argument("--pause", type=float, default=0.0, help="seconds to rest after each case (lets the Mac cool)")
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--quick", action="store_true", help="design 6T-A, VDD 0.40, A_VT 2, 100 + 100 samples")
    ap.add_argument("--summary-only", action="store_true")
    ap.add_argument("--redo", action="store_true", help="recompute cases that already have a result file")
    a = ap.parse_args()
    if a.summary_only:
        summarize(a.out); return
    if a.quick:
        a.design, a.vdd, a.avt, a.n_mc, a.n_is = ["6T-A"], [0.40], [2.0], 100, 100
    missing = [n for n in ("DVT", "PSIGN", "VTC_DIV", "KEEP_FILES", "snm_lobes") if not hasattr(sc, n)]
    if missing:
        sys.exit("sram_char.py in this folder is out of date (missing: " + ", ".join(missing) + ").\n"
                 "Copy the sram_char.py that came with this mc_sram.py into the same folder, then run again.")
    if not os.path.isdir(sc.PDK_DIR):
        sys.exit(f"PDK_DIR not found: {sc.PDK_DIR}")
    os.makedirs(os.path.join(a.out, "cases"), exist_ok=True)
    specs = []
    for d in a.design:
        for v in a.vdd:
            for t in a.avt:
                fn = os.path.join(a.out, "cases", f"{d}_{int(round(v*1000))}mV_avt{t:g}.json")
                if os.path.exists(fn) and not a.redo:
                    continue
                specs.append(dict(design=d, vdd=v, avt=t, n_mc=a.n_mc, n_is=a.n_is, file=fn, pause=a.pause))
    if a.max_cases:
        specs = specs[:a.max_cases]
    print(f"{len(specs)} case(s) to run (N_MC={a.n_mc}, N_IS={a.n_is}, jobs={a.jobs}); finished cases are skipped.", flush=True)
    t0 = time.time()
    ok = bad = 0
    last = ""
    stop = False
    if a.jobs > 1 and len(specs) > 1:
        pool = mp.Pool(a.jobs)
        for k, (spec, res, err) in enumerate(pool.imap_unordered(run_case_safe, specs), 1):
            report(k, len(specs), spec, res, err, t0)
            ok, bad, last = ok + (err is None), bad + (err is not None), (err or last)
            if ok == 0 and bad >= 3:
                stop = True
                pool.terminate()
                break
        if not stop:
            pool.close()
        pool.join()
    else:
        for k, spec in enumerate(specs, 1):
            spec, res, err = run_case_safe(spec)
            report(k, len(specs), spec, res, err, t0)
            ok, bad, last = ok + (err is None), bad + (err is not None), (err or last)
            if ok == 0 and bad >= 3:
                stop = True
                break
    if stop:
        sys.exit(f"The first 3 cases all failed, so I stopped. Last error: {last}")
    summarize(a.out)


def run_case_safe(spec):
    try:
        res = run_case(spec)
        with open(spec["file"], "w") as fh:
            json.dump(res, fh)
        if spec.get("pause"):
            time.sleep(spec["pause"])
        return spec, res, None
    except Exception as e:
        return spec, None, str(e)


def report(k, n, spec, res, err, t0):
    tag = f"{spec['design']} VDD={spec['vdd']:.2f} A_VT={spec['avt']:g}"
    if err:
        print(f"[{k}/{n}] {tag}  ERROR: {err}", flush=True); return
    s = " ".join(f"{e}:P={r['p_event']:.1e}" for e, r in res["events"].items())
    print(f"[{k}/{n}] {tag}  {s}   ({res['seconds']:.0f} s, elapsed {time.time()-t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
