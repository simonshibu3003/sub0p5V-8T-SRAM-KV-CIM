#!/usr/bin/env python3
"""
Retention mode for idle KV-cache tiles: how low can an idle tile's array supply go, and how much leakage does it save?
Needs sram_char.py, array_char.py, mc_sram.py and mc_assist.py in this folder (the step7_array versions).

    python3 retention_char.py --quick        # 0.30 V, 27 C, few samples: checks it runs (about 1 min)
    python3 retention_char.py --jobs 4       # VRET 0.20/0.25/0.30/0.35 V, 27 and 85 C (a few minutes)

For the chosen 8T-RW cell (90/180/90 + 180/180 read stack) at each retention VDD:
  leakage   standby power of one cell (array_char.meas_cleak: WL = RWL = 0, bitlines at the retention VDD), 5 corners
  hold      importance-sampling probability that a cell loses its data (hold SNM lobe <= 0.5 mV, FS corner, A_VT 2.4,
            N_IS 500, same machinery as mc_assist.py / mc_disturb_tr.py); P_ret per cell = 2 x P_hold per lobe
Periphery and CIM logic of an idle tile are assumed power-gated (step8_energy.py applies a residual).
The 0.45 V operating values are measured too, as the reference for the leakage saving.
"""
import os, sys, math, json, argparse, time, zlib
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
import multiprocessing as mp
import numpy as np
import sram_char as sc
import mc_sram as mm
import mc_assist as ma
import array_char as ac

VRETS = [0.20, 0.25, 0.30, 0.35]
REF = 0.45
TEMPS = [27, 85]
CORNERS = ["tt", "ss", "ff", "sf", "fs"]
AVT = 2.4
N_IS = 500
SEED = 20261202
BITS = 1048576


def task(spec):
    kind, v, T, corner, n_is = spec
    t0 = time.time()
    try:
        if kind == "leak":
            ac.POINTS.setdefault(v, dict(nbl=0, rb=0))
            _, r = ac.task(("8T-RW", v, T, "cleak", corner))
        else:
            ma.setup("c8rw", v, nbl=0)
            sc.TEMP = T
            sc.WORKDIR = os.path.join("runs_ret", f"w{os.getpid()}")
            ma.ensure_sign()
            sig = ma.sig_dict("c8rw", AVT)
            mm.g_event = ma.g_event_ext
            zstar, g_nom, iters, note = mm.hlrf("hold", sig)
            rng = np.random.default_rng([SEED, zlib.crc32(f"{v}_{T}".encode())])
            eps = rng.standard_normal((n_is, len(mm.CORE)))
            p, se, ess, hits, errs = mm.is_estimate("hold", zstar, eps, sig)
            r = dict(p_lobe=p, se=se, ess=ess, hits=hits, errors=errs, beta=float(np.linalg.norm(zstar)),
                     hold_snm_nominal_mV=(g_nom * 1e3 if g_nom is not None else None), note=note)
        r["seconds"] = time.time() - t0
        return spec, r
    except Exception as e:
        return spec, dict(error=repr(e))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--vret", nargs="+", type=float, default=VRETS)
    ap.add_argument("--out", default="retention_char.json")
    a = ap.parse_args()
    if not os.path.isdir(sc.PDK_DIR):
        sys.exit(f"PDK_DIR not found: {sc.PDK_DIR}")
    vrets, temps, corners, n_is = (([0.30], [27], ["tt", "ff"], 40) if a.quick else (a.vret, TEMPS, CORNERS, N_IS))
    specs = [("leak", v, T, k, 0) for v in vrets + [REF] for T in temps for k in corners]
    specs += [("hold", v, T, "fs", n_is) for v in vrets for T in temps]
    print(f"{len(specs)} tasks, jobs={a.jobs}, PDK = {sc.PDK_DIR}", flush=True)
    t0 = time.time()
    R = {}
    it = mp.Pool(a.jobs).imap_unordered(task, specs) if a.jobs > 1 else map(task, specs)
    for n, (spec, r) in enumerate(it, 1):
        R[f"{spec[0]}|{spec[1]:.2f}|{spec[2]}|{spec[3]}"] = r
        if "error" in r:
            print("  ERROR", spec, r["error"][:300], flush=True)
        if n % 10 == 0 or spec[0] == "hold":
            print(f"  {n}/{len(specs)}  {spec}  {time.time()-t0:.0f} s", flush=True)
    json.dump(dict(meta=dict(vrets=vrets, ref=REF, temps=temps, corners=corners, avt=AVT, n_is=n_is, quick=a.quick,
                             cell="8T-RW 90/180/90 + 180/180", pdk=sc.PDK_DIR), results=R), open(a.out, "w"), indent=1)
    # ---- table
    def g(k):
        x = R.get(k)
        return None if (x is None or "error" in x) else x
    print("\n=== RETENTION: one 8T-RW cell (A_VT 2.4 mV*um) ===")
    print(" VDD     T   leak TT nW  leak FF nW  vs 0.45 V (TT)   hold SNM nom mV  beta   P_hold/lobe   P_ret/cell   sigma   Y128(ret only)")
    for v in vrets + [REF]:
        for T in temps:
            ltt = g(f"leak|{v:.2f}|{T}|tt"); lff = g(f"leak|{v:.2f}|{T}|ff"); ref = g(f"leak|{REF:.2f}|{T}|tt")
            h = g(f"hold|{v:.2f}|{T}|fs")
            ratio = (ltt["p_avg"] / ref["p_avg"]) if (ltt and ref) else float("nan")
            row = f" {v:.2f}  {T:3d}  {ltt['p_avg']*1e9 if ltt else float('nan'):10.4f}  {lff['p_avg']*1e9 if lff else float('nan'):10.4f}   {ratio:12.3f}"
            if h:
                pc = 2 * h["p_lobe"]
                s = -float(np.asarray(__import__('statistics').NormalDist().inv_cdf(max(pc, 1e-300)))) if pc > 0 else 99.0
                y = math.exp(BITS * math.log1p(-min(pc, 0.999999)))
                row += f"   {h['hold_snm_nominal_mV'] or float('nan'):14.2f}  {h['beta']:5.2f}   {h['p_lobe']:10.2e}   {pc:10.2e}  {s:6.2f}   {y:8.4f}"
            elif v != REF:
                row += "   (hold not run)"
            print(row)
    print(f"\n-> {a.out}  ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
