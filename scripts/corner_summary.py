#!/usr/bin/env python3
"""
Recipe step 4 summary: reads runs/results_<cell>_<corner>.csv written by sram_char.py and prints, per VDD,
the worst value of each metric over the corners and which corner it is, plus margin / K_SIGMA.

    python3 corner_summary.py                    # both cells, VDD 0.30 0.35 0.40 0.45 0.50
    python3 corner_summary.py --cell 6T --vdd 0.4 0.5 --dir runs
    python3 corner_summary.py --cell 6T --tag _ur75_uw75_nbl100          # an assisted run
"""
import os, csv, math, argparse

K_SIGMA = 6.6
CORNERS = ["tt", "ss", "ff", "sf", "fs"]
# metric: (CSV column, worst = "min"|"max", scale, unit, label)
METRICS = [("hold_snm", "min", 1e3, "mV", "hold SNM"),
           ("read_snm", "min", 1e3, "mV", "read SNM"),
           ("hsnm",     "min", 1e3, "mV", "half-sel SNM"),
           ("wm",       "min", 1e3, "mV", "write margin"),
           ("vread",    "max", 1e3, "mV", "VREAD"),
           ("iread",    "min", 1e6, "uA", "IREAD"),
           ("wtime",    "max", 1e9, "ns", "write time")]
SIGMA_METRICS = {"hold_snm", "read_snm", "hsnm", "wm"}


def load(path):
    rows, drv = {}, float("nan")
    with open(path) as fh:
        for line in fh:
            if line.startswith("# DRV_V"):
                try:
                    drv = float(line.split(",")[1])
                except ValueError:
                    pass
    with open(path) as fh:
        for r in csv.DictReader(l for l in fh if not l.startswith("#")):
            try:
                rows[round(float(r["vdd"]), 2)] = r
            except (ValueError, TypeError):
                pass
    return rows, drv


def fnum(r, k):
    try:
        return float(r[k])
    except (ValueError, TypeError, KeyError):
        return float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", nargs="+", default=["6T", "8T"])
    ap.add_argument("--vdd", nargs="+", type=float, default=[0.30, 0.35, 0.40, 0.45, 0.50])
    ap.add_argument("--dir", default="runs")
    ap.add_argument("--tag", default="", help="assist suffix of the result files, e.g. _ur75_uw75_nbl100")
    a = ap.parse_args()
    for cell in a.cell:
        data, drvs = {}, {}
        for c in CORNERS:
            p = os.path.join(a.dir, f"results_{cell}_{c}{a.tag}.csv")
            if os.path.exists(p):
                data[c], drvs[c] = load(p)
        if not data:
            print(f"{cell}: no result files in {a.dir}/"); continue
        print(f"\n=== {cell}: worst corner per metric (corners found: {', '.join(data)}); "
              f"sigma budget = worst margin / {K_SIGMA}")
        print(f" {'metric':14s}" + "".join(f"{v:>16.2f} V" for v in a.vdd))
        for key, worst, sc, unit, label in METRICS:
            line = f" {label + ' [' + unit + ']':14s}"
            for v in a.vdd:
                cand = [(fnum(data[c][v], key), c) for c in data if v in data[c] and not math.isnan(fnum(data[c][v], key))]
                if not cand:
                    line += f"{'n/a':>18s}"; continue
                val, c = (min if worst == "min" else max)(cand)
                s = f"{val*sc:.3g} ({c.upper()})"
                line += f"{s:>18s}"
            print(line)
            if key in SIGMA_METRICS:
                line = f" {'  -> sigma_max':14s}"
                for v in a.vdd:
                    cand = [fnum(data[c][v], key) for c in data if v in data[c] and not math.isnan(fnum(data[c][v], key))]
                    line += f"{(min(cand)*1e3/K_SIGMA if cand else float('nan')):>15.1f} mV" if cand else f"{'n/a':>18s}"
                print(line)
        dv = {c: d for c, d in drvs.items() if not math.isnan(d)}
        if dv:
            w = max(dv, key=dv.get)
            print(f" DRV worst: {dv[w]*1e3:.0f} mV ({w.upper()})   all: " +
                  ", ".join(f"{c.upper()} {d*1e3:.0f}" for c, d in dv.items()))
    print("\n Note: files written before the assist update have no half-select SNM column (shown n/a).")


if __name__ == "__main__":
    main()
