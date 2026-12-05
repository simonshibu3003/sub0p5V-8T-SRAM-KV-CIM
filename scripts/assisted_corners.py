#!/usr/bin/env python3
"""
Recipe step 4 WITH assists: all five corners for the chosen sizes, using the assist levels the assisted ratio
sweep (assist_ratio_sweep.py) found for a margin target T at each VDD.  Needs sram_char.py alongside.
Run from AMCAS_final:

    python3 assisted_corners.py                       # T = 80 mV, VDD 0.35 0.40 0.45 0.50, 6T + 8T-HS + 8T-RW
    python3 assisted_corners.py --variant 6T 8T-HS --vdd 0.4 0.5 --target 80

Assist levels are read from assist_ratio_8T.csv (and assist_ratio_6T.csv if it has the row).  The 6T core and the
8T-HS core are the same 90/90/180 cell with identical margins, so the 8T file also serves the 6T.
Variants:  6T     90/90/180, UD on read+write wordline, NBL
           8T-HS  90/90/180 + 180 nm read stack, UD on write wordline, NBL, read-wordline boost RB
           8T-RW  90/180/90 + 180 nm read stack, NO underdrive (row-wide writes), NBL, RB
UD is rounded to 1 mV and NBL is rounded UP to ROUND_MV (rounding UD up would cost write margin).  Corner roles: FS stability, SF write, SS read
current, FF negative-bitline leakage.  Sigma budget = margin / K_SIGMA.  No Monte Carlo, 27 C only.
"""
import os, csv, math, argparse
import sram_char as sc

# ============================ USER CONFIG ====================================
VDDS = [0.35, 0.40, 0.45, 0.50]
TARGET_MV = 80
RB_MV = 100                    # 8T read-wordline boost
ROUND_MV = 5
UD_CAP, NBL_CAP = 100, 150     # same caps as assist_ratio_sweep.py (only used to flag)
K_SIGMA = 6.6
CORNERS = ["tt", "ss", "ff", "sf", "fs"]
CSV_8T, CSV_6T = "assist_ratio_8T.csv", "assist_ratio_6T.csv"
# =============================================================================

VARIANTS = {"6T": ("6T", "HS"), "8T-HS": ("8T", "HS"), "8T-RW": ("8T", "noHS")}


def lookup(variant, vdd, T):
    """-> (ud_mV, nbl_mV) from the sweep CSVs, or None."""
    cell, regime = VARIANTS[variant]
    sz = {k: round(v * 1e9) for k, v in sc.SIZE_SETS[variant].items()}
    files = ([(CSV_6T, "6T", "HS")] if variant == "6T" else []) + [(CSV_8T, "8T", regime)]
    for fn, c, rg in files:
        if not os.path.exists(fn):
            continue
        with open(fn) as fh:
            for r in csv.DictReader(fh):
                try:
                    if (r["cell"] == c and r["regime"] == rg and round(float(r["vdd"]), 2) == round(vdd, 2)
                            and float(r["target_mV"]) == T and all(round(float(r[k])) == sz[k] for k in ("pu", "ax", "pd"))):
                        if r["ud_needed"] in ("", "None") or r["nbl_needed"] in ("", "None"):
                            return None
                        return float(r["ud_needed"]), float(r["nbl_needed"])
                except (KeyError, ValueError):
                    continue
    return None


def up(x):
    return ROUND_MV * math.ceil(x / ROUND_MV - 1e-9)


def set_assist(variant, ud, nbl):
    cell, regime = VARIANTS[variant]
    sc.ASSIST.update(wl_ud_read=(ud / 1e3 if cell == "6T" else 0.0), wl_ud_write=ud / 1e3,
                     nbl=nbl / 1e3, rwl_boost=(RB_MV / 1e3 if cell == "8T" else 0.0))


def worst(rows, key, fn):
    c = [(r[key], k) for k, r in rows.items() if key in r and not (isinstance(r[key], float) and math.isnan(r[key]))]
    return fn(c) if c else (float("nan"), "-")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", nargs="+", default=list(VARIANTS), choices=list(VARIANTS))
    ap.add_argument("--vdd", nargs="+", type=float, default=VDDS)
    ap.add_argument("--target", type=float, default=TARGET_MV)
    ap.add_argument("--no-drv", action="store_true")
    a = ap.parse_args()
    if not os.path.isdir(sc.PDK_DIR):
        raise SystemExit(f"PDK_DIR not found: {sc.PDK_DIR}")
    os.makedirs(sc.WORKDIR, exist_ok=True)
    for variant in a.variant:
        cell, regime = VARIANTS[variant]
        sc.SIZES[cell] = dict(sc.SIZE_SETS[variant])
        sched = {}
        for vdd in a.vdd:
            r = lookup(variant, vdd, a.target)
            if r is None:
                print(f"  {variant} VDD={vdd:.2f}: no feasible assist for T={a.target:.0f} mV in the sweep CSV - skipped")
                continue
            ud, nbl = round(r[0]), up(r[1])   # UD to nearest 1 mV (rounding UD up costs write margin); NBL rounded UP
            sched[vdd] = (ud, nbl)
            flag = "  (BEYOND CAPS)" if ud > UD_CAP or nbl > NBL_CAP else ""
            print(f"  {variant} VDD={vdd:.2f}: UD={ud:.0f} mV  NBL={nbl:.0f} mV" + (f"  RB={RB_MV} mV" if cell == "8T" else "") + flag)
        if not sched:
            continue
        data = {}          # data[vdd][corner] = row dict
        drv = {}
        for corner in CORNERS:
            allrows = []
            for vdd, (ud, nbl) in sched.items():
                set_assist(variant, ud, nbl)
                row = sc.characterise(cell, corner, [vdd])[0]
                row.update(ud_mV=ud, nbl_mV=nbl, rb_mV=(RB_MV if cell == "8T" else 0))
                data.setdefault(vdd, {})[corner] = row
                allrows.append(row)
            if not a.no_drv:
                set_assist(variant, 0, 0)
                try:
                    drv[corner] = sc.measure_drv(cell, corner, f"{variant}_{corner}_drv")[0]
                except Exception as e:
                    drv[corner] = float("nan"); print("  DRV error:", e)
            # per-corner table
            print(f"\n=== {variant}  corner={corner}  sizes(nm)={ {k: round(v*1e9) for k, v in sc.SIZES[cell].items()} }")
            print(" VDD  UD  NBL | holdSNM  HSNM  rdSNM  VREAD  IREAD[uA]  WM[mV] tW[ns] | NBLleak[nA] droop[mV]")
            for r in allrows:
                if "error" in r:
                    print(f" {r['vdd']:.2f} ERROR {r['error']}"); continue
                print(f" {r['vdd']:.2f} {r['ud_mV']:3.0f} {r['nbl_mV']:4.0f} | {r['hold_snm']*1e3:7.1f} {r['hsnm']*1e3:6.1f} {r['read_snm']*1e3:6.1f}"
                      f" {r['vread']*1e3:6.2f} {r['iread']*1e6:9.4f} {r['wm']*1e3:7.1f} {r['wtime']*1e9:6.3f} |"
                      f" {r.get('nbl_leak', float('nan'))*1e9:10.3f} {r.get('nbl_droop', float('nan'))*1e3:9.2f}")
            vt = "_rw" if variant == "8T-RW" else ""
            fn = os.path.join(sc.WORKDIR, f"results_{cell}{vt}_{corner}_sched_T{int(a.target)}.csv" if cell == "8T"
                              else os.path.join(f"results_6T_{corner}_sched_T{int(a.target)}.csv"))
            keys = ["vdd", "ud_mV", "nbl_mV", "rb_mV", "hold_snm", "hsnm", "read_snm", "vread", "vtrip_read", "vtrip_write",
                    "iread", "wm", "wtime", "nbl_leak", "nbl_droop", "nbl_ok", "read_flip", "wm_note", "wt_note", "error"]
            with open(fn, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore"); w.writeheader(); w.writerows(allrows)
        set_assist(variant, 0, 0)

        # ----- worst-corner summary -----
        print(f"\n########  {variant}: WORST CORNER SUMMARY (target margin T={a.target:.0f} mV, sigma budget = margin/{K_SIGMA})")
        if regime == "noHS":
            print("   (row-wide writes: half-select SNM is not applicable and is excluded from the margin)")
        print(" VDD  UD  NBL | hold(FS) hsnm(FS) rdSNM(FS) WM(SF) | MARGIN  vs T   sigma | IREAD(SS)[uA] VREAD  tW(SF)[ns] | NBLleak(FF)[nA] droop")
        for vdd in sched:
            rows = data[vdd]
            if any("error" in r for r in rows.values()):
                print(f" {vdd:.2f} ERROR in a corner"); continue
            hold = worst(rows, "hold_snm", min); hs = worst(rows, "hsnm", min); rd = worst(rows, "read_snm", min)
            wm = worst(rows, "wm", min); ir = worst(rows, "iread", min); vr = worst(rows, "vread", max)
            tw = worst(rows, "wtime", max); lk = worst(rows, "nbl_leak", max); dr = worst(rows, "nbl_droop", max)
            comp = [wm[0]]
            if regime == "HS":
                comp.append(hs[0])
            comp.append(hold[0] if cell == "8T" else rd[0])
            m = min(comp) * 1e3
            ud, nbl = sched[vdd]
            print(f" {vdd:.2f} {ud:3.0f} {nbl:4.0f} | {hold[0]*1e3:6.1f}{hold[1].upper():>3s} {hs[0]*1e3:6.1f}{hs[1].upper():>3s} {rd[0]*1e3:7.1f}{rd[1].upper():>3s}"
                  f" {wm[0]*1e3:6.1f}{wm[1].upper():>3s} | {m:6.1f} {m - a.target:+5.1f} {m/K_SIGMA:6.1f} |"
                  f" {ir[0]*1e6:8.3f}{ir[1].upper():>3s} {vr[0]*1e3:6.2f} {tw[0]*1e9:8.3f}{tw[1].upper():>3s} |"
                  f" {lk[0]*1e9:10.3f}{lk[1].upper():>3s} {dr[0]*1e3:6.2f}")
        if drv:
            ok = {c: d for c, d in drv.items() if not math.isnan(d)}
            if ok:
                w = max(ok, key=ok.get)
                print(f" DRV (unassisted hold) worst: {ok[w]*1e3:.0f} mV ({w.upper()})   all: " +
                      ", ".join(f"{c.upper()} {d*1e3:.0f}" for c, d in ok.items()))


if __name__ == "__main__":
    main()
