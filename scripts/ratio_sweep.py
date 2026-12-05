#!/usr/bin/env python3
"""
Recipe step 3: sweep the sizing ratios, find the band, pick a point away from both boundaries.
Needs sram_char.py in the same folder.  Run from AMCAS_final:

    python3 ratio_sweep.py                    # 6T and 8T
    python3 ratio_sweep.py --cell 6T --vdd 0.4 0.5

Metrics per design point and VDD (worst corner for each, per recipe step 4 logic):
    rsnm  read SNM at FS (fast NMOS / slow PMOS)  [8T: WL=0, equals hold SNM]
    wm    write margin at SF (slow NMOS / fast PMOS)
    iread read current at TT
Nothing here is a Monte Carlo number; no pass windows are applied.
"""
import os, math, csv, glob, argparse
import sram_char as sc

# ============================ USER CONFIG ====================================
VDDS = [0.40, 0.50]
READ_CORNER, WRITE_CORNER, SPEED_CORNER = "fs", "sf", "tt"
HALF_SELECT = True              # 8T: also compute SNM with WL=VDD, BL=BLB=VDD (half-selected cell on a write row)
GRID_NM = 5                       # widths are rounded to this grid (not verified against the PDK grid)

# 6T: widths = ratio * AX.  beta = PD/AX, gamma = PU/AX.  Points with any width < W_MIN are skipped.
AX_6T = [90, 135, 180]            # nm
BETAS = [1.0, 1.5, 2.0, 2.5, 3.0]
GAMMAS = [0.5, 0.75, 1.0, 1.5, 2.0]

# 8T core: absolute widths (nm).  The read stack is held at minimum here (swept separately below).
AX_8T = [90, 135, 180, 270]
PU_8T = [90, 135]
PD_8T = [90, 135, 180]
RD_8T = [90, 135, 180, 270, 360]  # read-stack widths (both devices), swept for IREAD only
# =============================================================================

BASE_SIZES = {k: dict(v) for k, v in sc.SIZES.items()}   # pristine copy; the sweeps overwrite sc.SIZES
sc.WORKDIR = "runs_sweep"
Wmin_nm = sc.W_MIN * 1e9


def snap(w_nm):
    return round(w_nm / GRID_NM) * GRID_NM


def clean(tag):
    for f in glob.glob(os.path.join(sc.WORKDIR, tag + "*")):
        try:
            os.remove(f)
        except OSError:
            pass


def area_proxy(cell, s):
    a = 2 * (s["pu"] + s["pd"] + s["ax"])
    if cell == "8T":
        a += s["rda"] + s["rdb"]
    return a * 1e9          # total gate width in nm (NOT layout area)


def measure(cell, sz, vdd, tag):
    sc.SIZES[cell] = sz
    o = {}
    try:
        x, oa, ob = sc.run_vtc(cell, READ_CORNER, vdd, cell == "6T", tag + "_r")
        o["rsnm"] = sc.snm_from_vtc(x, oa, ob)
        if cell == "8T" and HALF_SELECT:
            x, oa, ob = sc.run_vtc(cell, READ_CORNER, vdd, True, tag + "_h")
            o["hsnm"] = sc.snm_from_vtc(x, oa, ob)
        wm, note = sc.measure_write_margin(cell, WRITE_CORNER, vdd, tag + "_w")
        o["wm"], o["wm_note"] = wm, note
        o["iread"] = sc.measure_read_op(cell, SPEED_CORNER, vdd, tag + "_i")[2]
    except Exception as e:
        o["error"] = str(e)
    clean(tag)
    return o


def points_6T():
    seen, pts = set(), []
    for ax in AX_6T:
        for b in BETAS:
            for g in GAMMAS:
                pd, pu = snap(b * ax), snap(g * ax)
                if pd < Wmin_nm or pu < Wmin_nm or (ax, pd, pu) in seen:
                    continue
                seen.add((ax, pd, pu))
                pts.append(dict(pu=pu, ax=ax, pd=pd))
    return pts


def points_8T():
    return [dict(pu=pu, ax=ax, pd=pd, rda=Wmin_nm, rdb=Wmin_nm)
            for ax in AX_8T for pu in PU_8T for pd in PD_8T]


def run_cell(cell, pts):
    rows = []
    for k, p in enumerate(pts):
        sz = {key: v * 1e-9 for key, v in p.items()}
        r = dict(cell=cell, **p, area_nm=area_proxy(cell, sz),
                 beta=p["pd"] / p["ax"], gamma=p["pu"] / p["ax"])
        for vdd in VDDS:
            m = measure(cell, sz, vdd, f"{cell}_{k}_{int(vdd*1000)}")
            for key, v in m.items():
                r[f"{key}_{int(vdd*1000)}"] = v
        wm_ok = lambda v: 0.0 if (v is None or (isinstance(v, float) and math.isnan(v))) else v
        sc_list = []
        for vdd in VDDS:
            t = int(vdd * 1000)
            if f"error_{t}" in r:
                sc_list.append(float("nan")); continue
            sc_list.append(min(r[f"rsnm_{t}"], wm_ok(r[f"wm_{t}"]), r.get(f"hsnm_{t}", float("inf"))))
        r["score"] = min(sc_list) if all(not math.isnan(s) for s in sc_list) else float("nan")
        rows.append(r)
        print(f"  {cell} point {k+1}/{len(pts)}  {p}  score={r['score']*1e3:.1f} mV", flush=True)
    return rows


def pareto(rows):
    ok = [r for r in rows if not math.isnan(r["score"])]
    return [r for r in ok if not any(o["score"] >= r["score"] and o["area_nm"] <= r["area_nm"]
                                     and (o["score"] > r["score"] or o["area_nm"] < r["area_nm"]) for o in ok)]


def f(x):
    return "  n/a" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x*1e3:5.0f}"


def report(cell, rows):
    print(f"\n=== {cell}: read SNM@{READ_CORNER.upper()} / write margin@{WRITE_CORNER.upper()}  [mV]; "
          f"score = min of the two, worst over VDD {VDDS}")
    if cell == "6T":
        for vdd in VDDS:
            t = int(vdd * 1000)
            for ax in AX_6T:
                print(f"\n VDD={vdd:.2f} V  AX={ax} nm   rows: beta=PD/AX   cols: gamma=PU/AX   cell: RSNM/WM")
                gs = sorted({round(r['gamma'], 2) for r in rows if r['ax'] == ax})
                print("  beta\\gamma " + "".join(f"{g:>12.2f}" for g in gs))
                for b in sorted({round(r['beta'], 2) for r in rows if r['ax'] == ax}):
                    line = f"  {b:9.2f}  "
                    for g in gs:
                        m = [r for r in rows if r['ax'] == ax and round(r['beta'], 2) == b and round(r['gamma'], 2) == g]
                        line += (f"{f(m[0].get(f'rsnm_{t}'))}/{f(m[0].get(f'wm_{t}'))}".rjust(12) if m else " " * 11 + "-")
                    print(line)
    top = sorted([r for r in rows if not math.isnan(r["score"])], key=lambda r: -r["score"])[:8]
    par = {id(r) for r in pareto(rows)}
    print(f"\n Top points by score (* = Pareto in score vs total gate width):")
    print("   PU   AX   PD  | beta gamma | score[mV] | gate-W[nm]" + "".join(f" | RSNM/WM@{v:.2f}" for v in VDDS)
          + "".join(f" | IREAD@{v:.2f}[uA]" for v in VDDS))
    for r in top:
        print(f" {'*' if id(r) in par else ' '}{r['pu']:4.0f} {r['ax']:4.0f} {r['pd']:4.0f} | {r['beta']:4.2f} {r['gamma']:5.2f} |"
              f" {r['score']*1e3:8.1f}  | {r['area_nm']:8.0f}  "
              + "".join(f" | {f(r.get(f'rsnm_{int(v*1000)}'))}/{f(r.get(f'wm_{int(v*1000)}'))}" for v in VDDS)
              + "".join(f" | {r.get(f'iread_{int(v*1000)}', float('nan'))*1e6:9.2f}" for v in VDDS))


def report_8T_full(rows):
    print(f"\n 8T all points: HSNM(half-select, WL=VDD)@{READ_CORNER.upper()} / WM@{WRITE_CORNER.upper()}  [mV]   (RSNM = hold SNM is in the CSV)")
    print("   PU   AX   PD |" + "".join(f"   HSNM/WM@{v:.2f}" for v in VDDS))
    for r in sorted(rows, key=lambda r: (r["ax"], r["pu"], r["pd"])):
        print(f" {r['pu']:4.0f} {r['ax']:4.0f} {r['pd']:4.0f} |" + "".join(
            f"{f(r.get(f'hsnm_{int(v*1000)}'))}/{f(r.get(f'wm_{int(v*1000)}'))}".rjust(16) for v in VDDS))


def read_stack_sweep():
    print(f"\n=== 8T read-stack width sweep (both devices), IREAD at {SPEED_CORNER.upper()} [uA]")
    base6 = BASE_SIZES["6T"]
    rows = []
    sc.SIZES["8T"] = dict(BASE_SIZES["8T"])
    print("  width[nm] " + "".join(f"{v:>10.2f}V" for v in VDDS))
    for w in RD_8T:
        s = dict(sc.SIZES["8T"]); s["rda"] = s["rdb"] = w * 1e-9
        line, rec = f"  {w:8.0f} ", {"rd_nm": w}
        for vdd in VDDS:
            sc.SIZES["8T"] = s
            i = sc.measure_read_op("8T", SPEED_CORNER, vdd, f"rd_{w}_{int(vdd*1000)}")[2]
            clean(f"rd_{w}"); rec[f"iread_{int(vdd*1000)}"] = i; line += f"{i*1e6:11.3f}"
        print(line); rows.append(rec)
    line = "  6T cell  "
    for vdd in VDDS:
        sc.SIZES["6T"] = base6
        i = sc.measure_read_op("6T", SPEED_CORNER, vdd, f"rd6_{int(vdd*1000)}")[2]
        clean("rd6"); line += f"{i*1e6:11.3f}"
    print(line + "   (6T baseline, PU:AX:PD = 1:1.5:2)")
    return rows


def write_csv(name, rows):
    if not rows:
        return
    keys = sorted({k for r in rows for k in r})
    with open(name, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print(f"  -> {name}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", nargs="+", default=["6T", "8T"], choices=["6T", "8T"])
    ap.add_argument("--vdd", nargs="+", type=float)
    ap.add_argument("--no-readstack", action="store_true")
    ap.add_argument("--eval", nargs="+", metavar="X",
                    help="evaluate ONE design: CELL PU AX PD [RDA RDB] in nm, e.g. --eval 6T 90 120 180")
    ap.add_argument("--no-halfselect", action="store_true", help="8T: skip the half-select SNM (use if writes are row-wide)")
    a = ap.parse_args()
    global VDDS, HALF_SELECT
    if a.no_halfselect:
        HALF_SELECT = False
    if a.vdd:
        VDDS = a.vdd
    os.makedirs(sc.WORKDIR, exist_ok=True)
    if a.eval:
        cell, w = a.eval[0], [float(x) for x in a.eval[1:]]
        sz = dict(pu=w[0], ax=w[1], pd=w[2])
        if cell == "8T":
            sz.update(rda=w[3] if len(w) > 3 else Wmin_nm, rdb=w[4] if len(w) > 4 else Wmin_nm)
        szm = {k: v * 1e-9 for k, v in sz.items()}
        print(f"{cell} {sz}  gate-W={area_proxy(cell, szm):.0f} nm")
        for vdd in VDDS:
            m = measure(cell, szm, vdd, f"eval_{int(vdd*1000)}")
            print(f"  VDD={vdd:.2f}: " + "  ".join(f"{k}={v*1e3:.1f}mV" if k in ("rsnm","hsnm","wm") else
                  (f"{k}={v*1e6:.3f}uA" if k == "iread" else f"{k}={v}") for k, v in m.items()))
        return
    if "6T" in a.cell:
        rows = run_cell("6T", points_6T()); report("6T", rows); write_csv("sweep_6T.csv", rows)
    if "8T" in a.cell:
        rows = run_cell("8T", points_8T()); report("8T", rows)
        if HALF_SELECT:
            report_8T_full(rows)
        write_csv("sweep_8T.csv", rows)
        if not a.no_readstack:
            write_csv("sweep_8T_readstack.csv", read_stack_sweep())


if __name__ == "__main__":
    main()
