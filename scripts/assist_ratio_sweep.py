#!/usr/bin/env python3
"""
Recipe step 3 WITH assists: find the sizing band when read and write are decoupled by assists.
Needs sram_char.py alongside.  Run from AMCAS_final:

    python3 assist_ratio_sweep.py
    python3 assist_ratio_sweep.py --cell 6T --vdd 0.4 0.5 --target 70 90

Idea
  For every design point (PU, AX, PD) and VDD we simulate three curves vs wordline underdrive UD:
     SNM(UD)   half-select / read SNM at FS         (6T: WL = VDD-UD on read and write; 8T: write wordline)
     WM0(UD)   write margin at SF with NO negative bitline  (highest BL that still flips)
     IREAD(UD) read current at SS                   (6T: falls with UD; 8T: set by read-wordline boost RB)
  A negative bitline NBL adds exactly one-for-one to the write margin, so for any margin target T:
     UD_needed  = smallest UD with SNM(UD) >= T
     NBL_needed = max(0, T - WM0(UD_needed))
  The band is the set of points where UD_needed <= UD_CAP and NBL_needed <= NBL_CAP.  The score is the
  normalised distance from BOTH caps, so the best point is away from both boundaries (recipe step 3).
  UD_CAP bounds the read-speed loss, NBL_CAP bounds negative-bitline leakage/droop.

  8T has two regimes:  'HS'   = half-selected cells exist  (needs UD like the 6T)
                       'noHS' = row-wide writes             (UD = 0; only NBL, limited by the hold SNM)
Targets T are plain margins in mV (sigma budget = T / 6.6).  No Monte Carlo here.
"""
import os, math, csv, glob, argparse, itertools
import numpy as np
import sram_char as sc

# ============================ USER CONFIG ====================================
VDDS = [0.35, 0.40, 0.45, 0.50]
UDG = [0, 25, 50, 75, 100, 125, 150]          # mV underdrive grid
TARGETS = [60, 80, 100]                       # mV margin targets (sigma budget = T/6.6)
UD_CAP, NBL_CAP, RB = 100, 150, 100           # mV: max underdrive, max negative bitline, 8T read-wordline boost
GRID = {"6T": dict(pu=[90, 120], ax=[90, 120, 150], pd=[90, 120, 180, 240]),
        "8T": dict(pu=[90, 120], ax=[90, 135, 180, 270], pd=[90, 120, 180])}
RDSTACK = 180                                 # 8T read-stack width (nm), fixed in step 3
TOP = 6
# =============================================================================

sc.WORKDIR = "runs_aratio"


def clean(tag):
    for f in glob.glob(os.path.join(sc.WORKDIR, tag + "*")):
        try:
            os.remove(f)
        except OSError:
            pass


def points(cell):
    g = GRID[cell]
    out = []
    for pu, ax, pd in itertools.product(g["pu"], g["ax"], g["pd"]):
        p = dict(pu=pu, ax=ax, pd=pd)
        if cell == "8T":
            p.update(rda=RDSTACK, rdb=RDSTACK)
        out.append(p)
    return out


def gate_width(cell, p):
    a = 2 * (p["pu"] + p["ax"] + p["pd"])
    return a + (p["rda"] + p["rdb"] if cell == "8T" else 0)


def curves(cell, vdd, k):
    d = dict(snm=[], wm0=[], iread=[])
    for ud in UDG:
        sc.ASSIST.update(wl_ud_read=(ud / 1e3 if cell == "6T" else 0.0), wl_ud_write=ud / 1e3, nbl=0.0,
                         rwl_boost=(RB / 1e3 if cell == "8T" else 0.0))
        x, oa, ob = sc.run_vtc(cell, "fs", vdd, False, f"{k}_s{ud}", wl_v=sc.wl_write(vdd))
        d["snm"].append(sc.snm_from_vtc(x, oa, ob))
        wm, _ = sc.measure_write_margin(cell, "sf", vdd, f"{k}_w{ud}")
        d["wm0"].append(-sc.BL_SWEEP_FLOOR if math.isnan(wm) else wm)
        if cell == "6T" or ud == UDG[0]:
            d["iread"].append(sc.measure_read_op(cell, "ss", vdd, f"{k}_i{ud}")[2])
        clean(f"{k}_")
    if cell == "8T":
        d["iread"] = d["iread"] * len(UDG)
    x, oa, ob = sc.run_vtc(cell, "fs", vdd, False, f"{k}_h", wl_v=0.0)
    d["hold"] = sc.snm_from_vtc(x, oa, ob)
    clean(f"{k}_")
    sc.ASSIST.update(wl_ud_read=0.0, wl_ud_write=0.0, nbl=0.0, rwl_boost=0.0)
    return d


def need(d, T_mV, regime):
    """-> (UD_needed [mV], NBL_needed [mV], IREAD at UD_needed [A]) or None if the target is unreachable."""
    T = T_mV / 1e3
    ud = np.array(UDG, float)
    if T > d["hold"]:
        return None
    snm = np.maximum.accumulate(np.array(d["snm"]))
    if regime == "noHS" or snm[0] >= T:
        un = 0.0
    elif snm[-1] < T:
        return None
    else:
        un = float(np.interp(T, snm, ud))
    wm0 = float(np.interp(un, ud, d["wm0"])) * 1e3
    nbl = max(0.0, T_mV - wm0)
    ir = float(np.exp(np.interp(un, ud, np.log(np.array(d["iread"])))))
    return un, nbl, ir


def score(r):
    if r is None:
        return None
    un, nbl, _ = r
    if un > UD_CAP or nbl > NBL_CAP:
        return None
    return min(1 - un / UD_CAP, 1 - nbl / NBL_CAP)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", nargs="+", default=["6T", "8T"], choices=["6T", "8T"])
    ap.add_argument("--vdd", nargs="+", type=float, default=VDDS)
    ap.add_argument("--target", nargs="+", type=float, default=TARGETS)
    a = ap.parse_args()
    os.makedirs(sc.WORKDIR, exist_ok=True)
    for cell in a.cell:
        pts = points(cell)
        base = {k: dict(v) for k, v in sc.SIZES.items()}
        allc = {}
        for vdd in a.vdd:
            print(f"  simulating {cell} VDD={vdd:.2f}: {len(pts)} design points ...", flush=True)
            for i, p in enumerate(pts):
                sc.SIZES[cell] = {k: v * 1e-9 for k, v in p.items()}
                allc[(vdd, i)] = curves(cell, vdd, f"{cell}_{int(vdd*1000)}_{i}")
        sc.SIZES.update(base)
        regimes = ["6T"] if cell == "6T" else ["HS", "noHS"]
        rows_csv = []
        for vdd in a.vdd:
            for T in a.target:
                for rg in regimes:
                    lst = []
                    for i, p in enumerate(pts):
                        d = allc[(vdd, i)]
                        r = need(d, T, "noHS" if rg == "noHS" else "HS")
                        s = score(r)
                        rows_csv.append(dict(cell=cell, regime=rg, vdd=vdd, target_mV=T, **p, beta=p["pd"] / p["ax"],
                                             gamma=p["pu"] / p["ax"], gate_w=gate_width(cell, p),
                                             ud_needed=None if r is None else r[0], nbl_needed=None if r is None else r[1],
                                             iread_uA=None if r is None else r[2] * 1e6, score=s,
                                             hold_snm_fs=d["hold"] * 1e3))
                        if s is not None:
                            lst.append((s, p, r, d))
                    lst.sort(key=lambda t: (-t[0], gate_width(cell, t[1])))
                    print(f"\n=== {cell}{'' if cell == '6T' else ' [' + rg + ']'}  VDD={vdd:.2f} V  target margin T={T:.0f} mV "
                          f"(sigma budget {T/6.6:.1f} mV)   caps: UD<={UD_CAP}, NBL<={NBL_CAP} mV   "
                          f"feasible {len(lst)}/{len(pts)}")
                    if not lst:
                        print("    none feasible"); continue
                    print("    PU   AX   PD | beta gamma | gateW | UD[mV] NBL[mV] | IREAD[uA]  vs UD=0 | score")
                    for s, p, r, d in lst[:TOP]:
                        i0 = d["iread"][0]
                        print(f"   {p['pu']:4d} {p['ax']:4d} {p['pd']:4d} | {p['pd']/p['ax']:4.2f} {p['pu']/p['ax']:5.2f} |"
                              f" {gate_width(cell, p):5d} | {r[0]:6.0f} {r[1]:7.0f} | {r[2]*1e6:9.3f}  {r[2]/i0:6.2f}  | {s:5.2f}")
        name = f"assist_ratio_{cell}.csv"
        with open(name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows_csv[0])); w.writeheader(); w.writerows(rows_csv)
        print(f"  -> {name}")


if __name__ == "__main__":
    main()
