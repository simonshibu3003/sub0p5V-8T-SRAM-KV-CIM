#!/usr/bin/env python3
"""
Assist-strength sweep WITH mismatch (A_VT = 2.4 mV*um): do the assists work?   Needs sram_char.py and mc_sram.py alongside.

    python3 mc_assist.py --quick                 # tiny test (~2-3 min): checks it runs with your PDK
    python3 mc_assist.py --screen-only --jobs 4  # stage 1 only: first-order screen of the whole grid (cheap)
    python3 mc_assist.py --jobs 4 --pause 10     # stage 1 + importance-sampling verification of the few points that matter
    python3 mc_assist.py --summary-only          # rebuild tables from finished work, runs nothing

CIRCUITS (6):  6T 90/120/180 and 6T 90/90/180, each with a shared wordline (underdrive on read AND write) or row-wide writes
               (underdrive on reads only);  8T 90/90/180 with half-select (underdrive on the write wordline);
               8T 90/180/90 with row-wide writes (no underdrive, negative bitline only).  8T read-wordline boost = 100 mV.
SWEEP:         VDD 0.30-0.50 V, UD (underdrive) 0-175 mV in 25 mV steps, NBL (negative bitline) 0-250 mV in 10 mV steps.
EVENTS (failure = margin <= 0, SNM lobe <= 0.5 mV):
  hold     hold SNM, FS                                         x2 (two lobes)
  stab     read / half-select SNM at WL = VDD - UD, FS            x2     (not for the row-wide 8T)
  write    write margin (highest flipping BL + NBL), SF           x2 (both polarities)
  dist     COLUMN DISTURB: an unselected cell in the written column (WL = 0, BL = -NBL, BLB = VDD), SNM lobe that
           NBL degrades, FS.  Static test, so conservative for a short write pulse.                    x1
  P_cell = sum of events.   PASS = (1 - P_cell)^bits >= 99 % for the 128 KB macro (32 KB also shown).
STAGE 1 (screen):   nominal margin and first-order sigma from finite differences, P = k * Phi(-margin/sigma).  A Gaussian
                    extrapolation - the lecture warns it can be badly wrong in a tail - so it is used ONLY to choose where to look.
STAGE 2 (verify):   mean-shift importance sampling (N_IS samples per event, see mc_sram.py) at the cheapest passing point,
                    a near-pass and the best point the screen can reach.  Those are the numbers to quote.
Costs shown next to every result: nominal read current vs underdrive (6T), nominal NBL leakage per cell (FF) and per 128-cell column.
"""
import os, sys, math, json, argparse, time, csv, zlib, glob
import multiprocessing as mp
from statistics import NormalDist
import numpy as np
import sram_char as sc
import mc_sram as mm

# ============================ USER CONFIG ====================================
AVT = 2.4                                    # mV*um (45 nm line of your lecture slide)
VDDS = [0.30, 0.35, 0.40, 0.45, 0.50]
UD_GRID = [0, 25, 50, 75, 100, 125, 150, 175]          # mV
NBL_GRID = list(range(0, 251, 10))                     # mV
NBL_COARSE = [50, 100, 150, 200, 250]                  # mV, where the disturb event / leakage are simulated (interpolated between)
RB = 100                                               # mV, 8T read-wordline boost
N_IS = 500
SEED = 20261129
PREV_CAPS = (100, 150)                                 # UD / NBL limits used in earlier sweeps; beyond them is flagged with *
SCREEN_MIN = 3.5                                       # first-order sigma-equivalent a point needs to be worth verifying
NEAR_PASS = 4.5                                        # ... and the level counted as a "near pass"
MAX_VERIFY = 3
YIELD_TARGET = 0.99
OUT = "mc_assist_out"

CORES = {
    "c6a":  dict(cell="6T", sizes=dict(pu=90, ax=120, pd=180)),
    "c6b":  dict(cell="6T", sizes=dict(pu=90, ax=90, pd=180)),
    "c8hs": dict(cell="8T", sizes=dict(pu=90, ax=90, pd=180, rda=180, rdb=180)),
    "c8rw": dict(cell="8T", sizes=dict(pu=90, ax=180, pd=90, rda=180, rdb=180)),
}
CIRCUITS = {
    "6T 90/120/180 shared-WL":  dict(core="c6a", kind="6T-shared"),
    "6T 90/120/180 row-wide":   dict(core="c6a", kind="6T-rowwide"),
    "6T 90/90/180 shared-WL":   dict(core="c6b", kind="6T-shared"),
    "6T 90/90/180 row-wide":    dict(core="c6b", kind="6T-rowwide"),
    "8T half-select 90/90/180": dict(core="c8hs", kind="8T-HS"),
    "8T row-wide 90/180/90":    dict(core="c8rw", kind="8T-RW"),
}
# =============================================================================
ND = NormalDist()
K = {"hold": 2, "stab": 2, "write": 2, "dist": 1}
WMAP = {"pu1": "pu", "pu2": "pu", "pd1": "pd", "pd2": "pd", "ax1": "ax", "ax2": "ax"}


def sig_dict(core, avt):
    S = CORES[core]["sizes"]
    return {d: avt * 1e-3 / math.sqrt((S[WMAP[d]] * 1e-3) * (sc.L * 1e6)) for d in mm.CORE}


# ----------------------------------------------------------------------------- simulation state
def lobes_dist(dv):
    cell, vdd = mm.CTX["cell"], mm.CTX["vdd"]
    mm.set_dvt(dv)
    x, oa, ob = sc.run_vtc(cell, "fs", vdd, False, "t", wl_v=0.0, bl_v=-sc.ASSIST["nbl"])
    return sc.snm_lobes(x, oa, ob)


def g_event_ext(ev, dv):
    try:
        if ev == "write":
            return mm.write_margin(dv)
        if ev == "dist":
            return lobes_dist(dv)[mm.CTX["dist_idx"]]
        return mm.lobes(ev, dv)[0]
    except Exception:
        return None


def setup(core, vdd, ud_r=0.0, ud_w=0.0, nbl=0.0):
    C = CORES[core]
    cell = C["cell"]
    sc.WORKDIR = os.path.join("runs_mc", f"w{os.getpid()}")
    sc.KEEP_FILES = False
    sc.VTC_DIV = mm.VTC_DIV_MC
    sc.SIZES[cell] = {k: v * 1e-9 for k, v in C["sizes"].items()}
    sc.ASSIST.update(wl_ud_read=ud_r / 1e3, wl_ud_write=ud_w / 1e3, nbl=nbl / 1e3, rwl_boost=(RB / 1e3 if cell == "8T" else 0.0))
    mm.CTX.update(cell=cell, vdd=vdd, has_stab=True)
    mm.g_event = g_event_ext                      # mm.hlrf / mm.is_estimate call g_event through the module
    if nbl > 0:
        a, b = lobes_dist({})
        mm.CTX["dist_idx"] = 0 if a <= b else 1


def ensure_sign():
    ok, cur = mm.check_delvto_sign()
    if not ok:
        sc.PSIGN = -sc.PSIGN
        ok, cur = mm.check_delvto_sign()
        if not ok:
            raise RuntimeError(f"delvto sign check failed (currents {cur})")


def fo(ev, sig):
    """First-order estimate: [nominal margin (V), sigma of the margin (V)] from central finite differences."""
    g0 = g_event_ext(ev, {})
    if g0 is None:
        return None
    var = 0.0
    for d in mm.CORE:
        gp, gm = g_event_ext(ev, {d: mm.HV}), g_event_ext(ev, {d: -mm.HV})
        if gp is None or gm is None:
            return None
        var += ((gp - gm) / (2 * mm.HV) * sig[d]) ** 2
    return [g0, math.sqrt(var)]


# ----------------------------------------------------------------------------- stage 1: per core and VDD
def core_task(spec):
    t0 = time.time()
    core, vdd, avt = spec["core"], spec["vdd"], spec["avt"]
    cell = CORES[core]["cell"]
    try:
        setup(core, vdd)
        ensure_sign()
        sig = sig_dict(core, avt)
        out = dict(core=core, vdd=vdd, avt=avt, stab={}, wm0={}, dist={}, iread={}, leak={})
        out["hold"] = fo("hold", sig)
        for ud in (UD_GRID if core != "c8rw" else [0]):
            setup(core, vdd, ud_r=(ud if cell == "6T" else 0), ud_w=ud)
            if core != "c8rw":
                out["stab"][str(ud)] = fo("stab", sig)
            out["wm0"][str(ud)] = fo("write", sig)
            if cell == "6T" or ud == 0:
                mm.set_dvt({})
                out["iread"][str(ud)] = sc.measure_read_op(cell, "ss", vdd, "r")[2]
        for nbl in NBL_COARSE:
            setup(core, vdd, nbl=nbl)
            out["dist"][str(nbl)] = fo("dist", sig)
            mm.set_dvt({})
            out["leak"][str(nbl)] = list(sc.measure_nbl_leak(cell, "ff", vdd, "n"))
        out["seconds"] = time.time() - t0
        with open(spec["file"], "w") as fh:
            json.dump(out, fh)
        if spec.get("pause"):
            time.sleep(spec["pause"])
        return spec, out, None
    except Exception as e:
        return spec, None, repr(e)


# ----------------------------------------------------------------------------- screening maths
def interp_dist(cd, nbl):
    xs = [0] + NBL_COARSE
    gs = [cd["hold"][0]] + [cd["dist"][str(n)][0] for n in NBL_COARSE]
    ss = [cd["hold"][1]] + [cd["dist"][str(n)][1] for n in NBL_COARSE]
    return float(np.interp(nbl, xs, gs)), float(np.interp(nbl, xs, ss))


def leak_at(cd, nbl):
    """nA per unselected cell (FF, nominal) by log-linear interpolation; 0 for nbl = 0."""
    if nbl <= 0:
        return 0.0
    ys = [math.log(max(cd["leak"][str(n)][0], 1e-15)) for n in NBL_COARSE]
    if nbl < NBL_COARSE[0]:
        sl = (ys[1] - ys[0]) / (NBL_COARSE[1] - NBL_COARSE[0])
        return math.exp(ys[0] + sl * (nbl - NBL_COARSE[0])) * 1e9
    return math.exp(float(np.interp(nbl, NBL_COARSE, ys))) * 1e9


def screen(kind, cd, ud, nbl):
    ev = {"hold": cd["hold"]}
    if kind != "8T-RW":
        ev["stab"] = cd["stab"][str(ud)]
    udw = ud if kind in ("6T-shared", "8T-HS") else 0
    w = cd["wm0"][str(udw)]
    if any(v is None for v in ev.values()) or w is None:
        return None
    ev["write"] = [w[0] + nbl / 1e3, w[1]]
    if nbl > 0:
        ev["dist"] = list(interp_dist(cd, nbl))
    per, P = {}, 0.0
    for k, (g, s) in ev.items():
        p = K[k] * ND.cdf(-g / s) if s > 0 else (0.0 if g > 0 else 1.0)
        per[k] = p
        P += p
    return min(P, 1.0), per


def yield_of(p, bits):
    return mm.yield_of(p, bits)


def circuit_points(cname, cd):
    kind = CIRCUITS[cname]["kind"]
    pts = []
    for ud in (UD_GRID if kind != "8T-RW" else [0]):
        for nbl in NBL_GRID:
            r = screen(kind, cd, ud, nbl)
            if r is None:
                continue
            P, per = r
            i0 = cd["iread"].get("0")
            ir = cd["iread"].get(str(ud), i0)
            lk = leak_at(cd, nbl)
            pts.append(dict(circuit=cname, vdd=cd["vdd"], ud=ud, nbl=nbl, P=P, per=per,
                            sig_eq=mm.sigma_eq(P) if P > 0 else 99.0, y32=yield_of(P, mm.BITS["32KB"]), y128=yield_of(P, mm.BITS["128KB"]),
                            iread_uA=ir * 1e6 if ir else float("nan"), iread_rel=(ir / i0) if (ir and i0) else float("nan"),
                            leak_nA=lk, leak_col_uA=lk * 128 / 1e3, beyond=(ud > PREV_CAPS[0] or nbl > PREV_CAPS[1]), cost=ud + nbl))
    return pts


def pick_verify(pts):
    if not pts:
        return []
    best = max(pts, key=lambda p: (p["sig_eq"], -p["cost"]))
    passing = [p for p in pts if p["y128"] >= YIELD_TARGET]
    v = []
    if passing:
        v.append(min(passing, key=lambda p: (p["cost"], -p["sig_eq"])))
    else:
        near = [p for p in pts if p["sig_eq"] >= NEAR_PASS]
        if near:
            v.append(min(near, key=lambda p: (p["cost"], -p["sig_eq"])))
    if best["sig_eq"] >= SCREEN_MIN and all((best["ud"], best["nbl"]) != (x["ud"], x["nbl"]) for x in v):
        v.append(best)
    return v[:MAX_VERIFY]


# ----------------------------------------------------------------------------- stage 2: importance sampling per event
def event_specs(cname, vdd, ud, nbl, avt, n_is, outdir):
    kind, core = CIRCUITS[cname]["kind"], CIRCUITS[cname]["core"]
    cell = CORES[core]["cell"]
    evs = [("hold", 0, 0, 0)]
    if kind != "8T-RW":
        evs.append(("stab", ud if cell == "6T" else 0, ud, 0))
    evs.append(("write", 0, ud if kind in ("6T-shared", "8T-HS") else 0, nbl))
    if nbl > 0:
        evs.append(("dist", 0, 0, nbl))
    out = []
    for ev, ur, uw, nb in evs:
        key = f"{core}_{int(round(vdd*1000))}_{ev}_{ur}_{uw}_{nb}_a{avt:g}"
        out.append(dict(core=core, vdd=vdd, avt=avt, ev=ev, ud_r=ur, ud_w=uw, nbl=nb, n_is=n_is, key=key,
                        file=os.path.join(outdir, "is", key + ".json")))
    return out


def is_task(spec):
    t0 = time.time()
    try:
        core, vdd = spec["core"], spec["vdd"]
        setup(core, vdd, ud_r=spec["ud_r"], ud_w=spec["ud_w"], nbl=spec["nbl"])
        ensure_sign()
        sig = sig_dict(core, spec["avt"])
        ev = spec["ev"]
        zstar, g_nom, iters, note = mm.hlrf(ev, sig)
        eps = np.random.default_rng([SEED, zlib.crc32(spec["key"].encode())]).standard_normal((spec["n_is"], len(mm.CORE)))
        p, se, ess, hits, errs = mm.is_estimate(ev, zstar, eps, sig)
        res = dict(spec=dict((k, v) for k, v in spec.items() if k != "file"), g_nominal=g_nom, beta_hl=float(np.linalg.norm(zstar)),
                   p_one=p, se_one=se, ess=ess, hits=hits, sim_errors=errs, note=note, seconds=time.time() - t0)
        with open(spec["file"], "w") as fh:
            json.dump(res, fh)
        if spec.get("pause"):
            time.sleep(spec["pause"])
        return spec, res, None
    except Exception as e:
        return spec, None, repr(e)


# ----------------------------------------------------------------------------- orchestration / reporting
def run_pool(fn, specs, jobs, label):
    if not specs:
        return 0
    print(f"{label}: {len(specs)} task(s), jobs={jobs}", flush=True)
    bad = ok = 0
    t0 = time.time()
    it = mp.Pool(jobs).imap_unordered(fn, specs) if jobs > 1 and len(specs) > 1 else map(fn, specs)
    for k, (spec, res, err) in enumerate(it, 1):
        name = spec.get("key") or f"{spec.get('core')} VDD={spec.get('vdd')}"
        if err:
            bad += 1
            print(f"  [{k}/{len(specs)}] {name}  ERROR: {err}", flush=True)
            if ok == 0 and bad >= 3:
                sys.exit("The first 3 tasks all failed; stopping.")
        else:
            ok += 1
            print(f"  [{k}/{len(specs)}] {name}  ({res['seconds']:.0f} s, elapsed {time.time()-t0:.0f} s)", flush=True)
    return bad


def load_core(out, core, vdd, avt):
    fn = os.path.join(out, "core", f"{core}_{int(round(vdd*1000))}_a{avt:g}.json")
    return json.load(open(fn)) if os.path.exists(fn) else None


def verified_result(out, cname, p, avt, n_is):
    evs = event_specs(cname, p["vdd"], p["ud"], p["nbl"], avt, n_is, out)
    tot, per = 0.0, {}
    for e in evs:
        if not os.path.exists(e["file"]):
            return None
        r = json.load(open(e["file"]))
        per[e["ev"]] = r
        tot += min(1.0, K[e["ev"]] * r["p_one"])
    tot = min(tot, 1.0)
    return dict(P=tot, per=per, sig_eq=mm.sigma_eq(tot) if tot > 0 else 99.0, y32=yield_of(tot, mm.BITS["32KB"]),
                y128=yield_of(tot, mm.BITS["128KB"]), n_is=n_is)


def summarize(out, circuits, vdds, avt, n_is):
    rows_screen, rows_ver, best_tab = [], [], {}
    for cname in circuits:
        print(f"\n=== {cname}   (A_VT = {avt:g} mV.um;  PASS = yield(128KB) >= {YIELD_TARGET:.0%};  * = beyond the earlier caps UD<=100 / NBL<=150 mV)")
        print(" VDD | result                          UD NBL | screen sig_eq  Y128 | IS sig_eq   Y128  pass  limiting | IREAD/IREAD0  leak/cell[nA] per col[uA]")
        for vdd in vdds:
            cd = load_core(out, CIRCUITS[cname]["core"], vdd, avt)
            if cd is None:
                print(f" {vdd:.2f} | (stage 1 not run)"); continue
            pts = circuit_points(cname, cd)
            if not pts:
                print(f" {vdd:.2f} | no usable points (simulation failures)"); continue
            for p in pts:
                rows_screen.append(dict(circuit=cname, vdd=vdd, ud=p["ud"], nbl=p["nbl"], P_screen=p["P"], sigma_eq_screen=p["sig_eq"],
                                        yield_32KB=p["y32"], yield_128KB=p["y128"], pass_screen=p["y128"] >= YIELD_TARGET,
                                        iread_nominal_uA=p["iread_uA"], iread_rel=p["iread_rel"], leak_nA_per_cell=p["leak_nA"],
                                        leak_uA_per_128_column=p["leak_col_uA"], beyond_earlier_caps=p["beyond"],
                                        **{f"P_{k}": v for k, v in p["per"].items()}))
            best = max(pts, key=lambda p: (p["sig_eq"], -p["cost"]))
            passing = [p for p in pts if p["y128"] >= YIELD_TARGET]
            ver = pick_verify(pts)
            shown = False
            for p in ver:
                vr = verified_result(out, cname, p, avt, n_is)
                tag = "cheapest pass (screen)" if (passing and p is min(passing, key=lambda q: (q["cost"], -q["sig_eq"]))) else (
                      "best the screen reaches" if (p["ud"], p["nbl"]) == (best["ud"], best["nbl"]) else "near-pass (screen)")
                star = "*" if p["beyond"] else " "
                if vr:
                    lim = max(vr["per"], key=lambda e: K[e] * vr["per"][e]["p_one"])
                    isc = f"{vr['sig_eq']:6.2f}  {vr['y128']:6.3f}  {'PASS' if vr['y128'] >= YIELD_TARGET else 'fail'}  {lim:7s}"
                    rows_ver.append(dict(circuit=cname, vdd=vdd, ud=p["ud"], nbl=p["nbl"], P_cell_IS=vr["P"], sigma_eq_IS=vr["sig_eq"],
                                         yield_32KB=vr["y32"], yield_128KB=vr["y128"], pass_IS=vr["y128"] >= YIELD_TARGET, n_is=vr["n_is"],
                                         limiting_event=lim, **{f"P_{e}_IS": min(1.0, K[e] * r["p_one"]) for e, r in vr["per"].items()},
                                         **{f"ess_{e}": r["ess"] for e, r in vr["per"].items()}))
                    prev = best_tab.get((cname, vdd), (-99, False))
                    best_tab[(cname, vdd)] = (max(prev[0], vr["sig_eq"]), prev[1] or vr["y128"] >= YIELD_TARGET)
                else:
                    isc = "   -       -           (not verified)"
                print(f" {vdd:.2f} | {tag:26s} {p['ud']:4d}{p['nbl']:4d}{star}| {p['sig_eq']:7.2f}  {p['y128']:6.3f} | {isc} |"
                      f" {p['iread_rel']:8.2f}      {p['leak_nA']:9.2f}  {p['leak_col_uA']:8.2f}")
                shown = True
            if not shown:
                print(f" {vdd:.2f} | hopeless: best screen sig_eq = {best['sig_eq']:.2f} at UD={best['ud']} NBL={best['nbl']}"
                      f" (needs about 5.6) | IREAD/IREAD0 {best['iread_rel']:.2f}")
                best_tab.setdefault((cname, vdd), (best["sig_eq"], False))
            if not any(r for r in ver):
                pass
    # cross-circuit table
    print("\n=== Best sigma-equivalent reached by each circuit (importance-sampling value if verified, else first-order screen; yes = passes 99 % / 128 KB)")
    print(" VDD | " + " | ".join(f"{c[:26]:26s}" for c in circuits))
    for vdd in vdds:
        cells = []
        for c in circuits:
            v = best_tab.get((c, vdd))
            cells.append(f"{(f'{v[0]:5.2f}  ' + ('PASS' if v[1] else 'fail')) if v else '   -':26s}")
        print(f" {vdd:.2f} | " + " | ".join(cells))
    os.makedirs(out, exist_ok=True)
    for name, rows in (("assist_screen.csv", rows_screen), ("assist_verified.csv", rows_ver)):
        if rows:
            keys = sorted({k for r in rows for k in r}, key=lambda k: list(rows[0]).index(k) if k in rows[0] else 99)
            with open(os.path.join(out, name), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print(f"\nFiles: {out}/assist_screen.csv (every grid point), {out}/assist_verified.csv (importance-sampling results)")
    print("Method: mean-shift importance sampling at the verified points, N_IS per event; the screen is a first-order Gaussian estimate used only to choose them.")


def main():
    global UD_GRID, NBL_GRID, N_IS
    ap = argparse.ArgumentParser()
    ap.add_argument("--circuit", nargs="+", default=list(CIRCUITS), choices=list(CIRCUITS))
    ap.add_argument("--vdd", nargs="+", type=float, default=VDDS)
    ap.add_argument("--avt", type=float, default=AVT)
    ap.add_argument("--n-is", type=int, default=N_IS)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--pause", type=float, default=0.0)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--screen-only", action="store_true")
    ap.add_argument("--summary-only", action="store_true")
    ap.add_argument("--quick", action="store_true", help="2 circuits, VDD 0.45, coarse grid, 60 samples")
    a = ap.parse_args()
    missing = [n for n in ("DVT", "PSIGN", "VTC_DIV", "KEEP_FILES", "snm_lobes") if not hasattr(sc, n)]
    if missing or "bl_v" not in sc.run_vtc.__code__.co_varnames:
        sys.exit("sram_char.py in this folder is out of date; copy the sram_char.py that came with this mc_assist.py and rerun.")
    if a.quick:
        a.circuit, a.vdd, a.n_is = ["6T 90/90/180 row-wide", "8T row-wide 90/180/90"], [0.45], 60
        UD_GRID, NBL_GRID = [0, 50, 100], list(range(0, 251, 25))
        a.out = a.out + "_quick"
    N_IS = a.n_is
    if a.summary_only:
        summarize(a.out, a.circuit, a.vdd, a.avt, a.n_is); return
    if not os.path.isdir(sc.PDK_DIR):
        sys.exit(f"PDK_DIR not found: {sc.PDK_DIR}")
    for sub in ("core", "is"):
        os.makedirs(os.path.join(a.out, sub), exist_ok=True)
    cores = sorted({CIRCUITS[c]["core"] for c in a.circuit})
    specs = [dict(core=c, vdd=v, avt=a.avt, pause=a.pause,
                  file=os.path.join(a.out, "core", f"{c}_{int(round(v*1000))}_a{a.avt:g}.json"))
             for c in cores for v in a.vdd]
    run_pool(core_task, [s for s in specs if not os.path.exists(s["file"])], a.jobs, "Stage 1 (first-order screen)")
    if not a.screen_only:
        tasks = {}
        for cname in a.circuit:
            for vdd in a.vdd:
                cd = load_core(a.out, CIRCUITS[cname]["core"], vdd, a.avt)
                if cd is None:
                    continue
                for p in pick_verify(circuit_points(cname, cd)):
                    for e in event_specs(cname, vdd, p["ud"], p["nbl"], a.avt, a.n_is, a.out):
                        e["pause"] = a.pause
                        if not os.path.exists(e["file"]):
                            tasks[e["key"]] = e
        run_pool(is_task, list(tasks.values()), a.jobs, "Stage 2 (importance-sampling verification)")
    summarize(a.out, a.circuit, a.vdd, a.avt, a.n_is)


if __name__ == "__main__":
    main()
