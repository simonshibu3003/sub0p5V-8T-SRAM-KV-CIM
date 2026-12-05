#!/usr/bin/env python3
"""
Phase 1 assist study with IDEAL voltage offsets (no assist circuits yet).  Needs sram_char.py alongside.
Run from AMCAS_final:

    python3 assist_sweep.py
    python3 assist_sweep.py --cell 6T --vdd 0.4
    python3 assist_sweep.py --min-snm 80 --min-wm 80 --min-iread 1.0      # list assist settings meeting targets

What is swept (mV):
    UD   wordline underdrive.  6T: applied to read AND write wordline.  8T: write wordline (protects half-selected cells).
    NBL  negative-bitline level during write (BL driven to -NBL).  Write margin = (highest BL that flips) + NBL.
    RB   8T only: read-wordline boost (RWL = VDD + RB).
Corners (recipe step 4): stability at FS, write at SF, read current at SS, negative-BL leakage at FF.
Sizes come from sram_char.SIZES.  No Monte Carlo; targets are margins in mV, not sigma-adjusted.
"""
import os, math, csv, glob, argparse
import sram_char as sc

# ============================ USER CONFIG ====================================
VDDS = [0.30, 0.40, 0.50]
UD = [0, 25, 50, 75, 100, 150]          # mV
NBL = [0, 50, 100, 150, 200]            # mV
RB = [0, 50, 100, 150]                  # mV (8T)
C_STAB, C_WRITE, C_SPEED, C_LEAK = "fs", "sf", "ss", "ff"
# =============================================================================

sc.WORKDIR = "runs_assist"


def clean(tag):
    for f in glob.glob(os.path.join(sc.WORKDIR, tag + "*")):
        try:
            os.remove(f)
        except OSError:
            pass


def snm(cell, corner, vdd, wl, tag):
    x, oa, ob = sc.run_vtc(cell, corner, vdd, False, tag, wl_v=wl)
    clean(tag)
    return sc.snm_from_vtc(x, oa, ob)


def setA(cell, ud=0, nbl=0, rb=0):
    sc.ASSIST.update(wl_ud_read=(ud / 1e3 if cell == "6T" else 0.0), wl_ud_write=ud / 1e3,
                     nbl=nbl / 1e3, rwl_boost=rb / 1e3)


def study(cell, vdd):
    R = dict(cell=cell, vdd=vdd, ud={}, wm={}, nbl={}, rb={})
    k = f"{cell}_{int(vdd*1000)}"
    for ud in UD:
        setA(cell, ud=ud)
        d = {}
        d["rsnm"] = snm(cell, C_STAB, vdd, sc.wl_read(vdd) if cell == "6T" else 0.0, f"{k}_r{ud}") if cell == "6T" else float("nan")
        d["hsnm"] = snm(cell, C_STAB, vdd, sc.wl_write(vdd), f"{k}_h{ud}")
        vq, _, _, _ = sc.measure_read_op(cell, C_STAB, vdd, f"{k}_v{ud}"); clean(f"{k}_v{ud}")
        d["vread"] = vq
        _, _, i, _ = sc.measure_read_op(cell, C_SPEED, vdd, f"{k}_i{ud}"); clean(f"{k}_i{ud}")
        d["iread"] = i
        R["ud"][ud] = d
        for nbl in NBL:
            setA(cell, ud=ud, nbl=nbl)
            wm, note = sc.measure_write_margin(cell, C_WRITE, vdd, f"{k}_w{ud}_{nbl}"); clean(f"{k}_w{ud}_{nbl}")
            R["wm"][(ud, nbl)] = wm
    for nbl in NBL:
        if nbl == 0:
            continue
        setA(cell, nbl=nbl)
        R["nbl"][nbl] = sc.measure_nbl_leak(cell, C_LEAK, vdd, f"{k}_n{nbl}"); clean(f"{k}_n{nbl}")
    if cell == "8T":
        for rb in RB:
            setA(cell, rb=rb)
            _, _, i, _ = sc.measure_read_op(cell, C_SPEED, vdd, f"{k}_b{rb}"); clean(f"{k}_b{rb}")
            R["rb"][rb] = i
    setA(cell)
    return R


def f(x, s=1e3, spec="{:7.1f}"):
    return "    n/a" if x is None or (isinstance(x, float) and math.isnan(x)) else spec.format(x * s)


def report(R):
    cell, vdd = R["cell"], R["vdd"]
    print(f"\n=== {cell}  VDD={vdd:.2f} V   stability@{C_STAB.upper()}  write@{C_WRITE.upper()}  "
          f"read current@{C_SPEED.upper()}  NBL leakage@{C_LEAK.upper()}")
    print(f"   UD[mV]  " + ("readSNM  " if cell == "6T" else "") + "HSNM   VREAD  IREAD[uA]  IREAD/IREAD(0)")
    i0 = R["ud"][UD[0]]["iread"]
    for ud in UD:
        d = R["ud"][ud]
        print(f"   {ud:5d}  " + (f"{f(d['rsnm'])} " if cell == "6T" else "") + f"{f(d['hsnm'])} {f(d['vread'])}"
              f" {f(d['iread'],1e6,'{:9.4f}')}   {d['iread']/i0:8.2f}")
    print(f"\n   write margin [mV] @{C_WRITE.upper()}   rows: UD   cols: NBL [mV]")
    print("   UD\\NBL " + "".join(f"{n:>8d}" for n in NBL))
    for ud in UD:
        print(f"   {ud:5d}  " + "".join(f"{f(R['wm'][(ud, n)]):>8s}" for n in NBL))
    print(f"\n   NBL cost on an unselected cell (WL=0, BL=-NBL, BLB=VDD) @{C_LEAK.upper()}")
    print("   NBL[mV]  leak[nA]  droop[mV]  state kept")
    for n, (lk, dr, ok) in R["nbl"].items():
        print(f"   {n:5d}  {lk*1e9:9.3f}  {dr*1e3:9.2f}   {'yes' if ok else 'NO'}")
    if cell == "8T":
        print(f"\n   8T read-wordline boost: IREAD@{C_SPEED.upper()}")
        for rb, i in R["rb"].items():
            print(f"   RB={rb:4d} mV  {i*1e6:9.4f} uA   x{i/R['rb'][RB[0]]:.2f}")


def feasible(R, min_snm, min_wm, min_iread):
    out = []
    for ud in UD:
        d = R["ud"][ud]
        snm_v = d["rsnm"] if R["cell"] == "6T" else float("inf")
        if min_snm is not None and (math.isnan(snm_v) or min(snm_v, d["hsnm"]) * 1e3 < min_snm):
            continue
        if min_iread is not None and d["iread"] * 1e6 < min_iread and R["cell"] == "6T":
            continue
        for n in NBL:
            wm = R["wm"][(ud, n)]
            if min_wm is not None and (math.isnan(wm) or wm * 1e3 < min_wm):
                continue
            ok = R["nbl"].get(n, (0, 0, True))[2]
            if ok:
                out.append((ud + n, ud, n, wm, d["hsnm"], d["iread"]))
    return sorted(out)


def write_csv(cell, results):
    rows = []
    for R in results:
        for ud in UD:
            for n in NBL:
                d = R["ud"][ud]
                lk = R["nbl"].get(n, (float("nan"),) * 3)
                rows.append(dict(cell=cell, vdd=R["vdd"], ud_mV=ud, nbl_mV=n, rsnm=d["rsnm"], hsnm=d["hsnm"],
                                 vread=d["vread"], iread_ss=d["iread"], wm_sf=R["wm"][(ud, n)],
                                 nbl_leak=lk[0], nbl_droop=lk[1]))
    name = f"assist_{cell}.csv"
    with open(name, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"  -> {name}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", nargs="+", default=["6T", "8T"], choices=["6T", "8T"])
    ap.add_argument("--vdd", nargs="+", type=float, default=VDDS)
    ap.add_argument("--min-snm", type=float, help="target for read SNM / half-select SNM [mV]")
    ap.add_argument("--min-wm", type=float, help="target write margin [mV]")
    ap.add_argument("--min-iread", type=float, help="6T: minimum IREAD at the slow corner [uA]")
    a = ap.parse_args()
    os.makedirs(sc.WORKDIR, exist_ok=True)
    for cell in a.cell:
        res = []
        for vdd in a.vdd:
            print(f"  running {cell} VDD={vdd:.2f} ...", flush=True)
            R = study(cell, vdd); res.append(R); report(R)
            if any(x is not None for x in (a.min_snm, a.min_wm, a.min_iread)):
                fe = feasible(R, a.min_snm, a.min_wm, a.min_iread)
                print(f"\n   settings meeting targets (SNM>={a.min_snm}, WM>={a.min_wm}, IREAD>={a.min_iread}), smallest total assist first:")
                for tot, ud, n, wm, hs, i in fe[:6]:
                    print(f"     UD={ud:4d} NBL={n:4d} mV   WM={wm*1e3:6.1f}  HSNM={hs*1e3:6.1f}  IREAD={i*1e6:7.3f} uA")
                if not fe:
                    print("     none in the swept grid")
        write_csv(cell, res)


if __name__ == "__main__":
    main()
