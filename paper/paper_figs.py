"""Column-sized figures for the IEEE term paper (vector PDF). Data from the user's run outputs."""
import csv, json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

S1, S2, S3, S4 = "#257de0", "#f47230", "#00b894", "#6a4ce2"
TXT, TXT2, GRID = "#191919", "#555555", "#e3e3e3"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.edgecolor": TXT2, "axes.labelcolor": TXT,
                     "xtick.color": TXT2, "ytick.color": TXT2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True,
                     "legend.frameon": False, "savefig.bbox": "tight", "pdf.fonttype": 42, "lines.linewidth": 1.4})
import os
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "figs")
U = os.path.join(HERE, "..") + os.sep
CW = 3.45  # IEEE column width in inches


def pareto():
    rows = list(csv.DictReader(open(U + "step7_array/pareto_out/pareto.csv")))
    for r in rows:
        for k in ("vdd", "snm_mV", "snm_stat_mV", "E_read_fJ_bit"):
            r[k] = float(r[k])
    D = [("8T-RW", S1, "8T row-wide (ours)"), ("6T 90/120/180", "#888888", "6T 90/120/180 (reference)"),
         ("6T-iso-up", S2, "6T iso-area, upsized"), ("6T-iso-best", S3, "6T iso-area, best SNM"),
         ("6T-iso-up+A", "#e0a000", "6T iso-area upsized + UD/NBL"), ("6T-iso-best+A", S4, "6T iso-area best + UD/NBL")]
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 2.35))
    for ax, (m, lab) in zip(axs, (("snm_mV", "Nominal worst-corner read SNM (mV)"),
                                  ("snm_stat_mV", "Statistical SNM at 5.62σ (mV)"))):
        for name, c, ln in D:
            rr = sorted([r for r in rows if r["design"] == name], key=lambda r: r["vdd"])
            ax.plot([r["E_read_fJ_bit"] for r in rr], [r[m] for r in rr], color=c, lw=1.6 if name == "8T-RW" else 1.0,
                    zorder=3 if name == "8T-RW" else 2, label=ln)
            ok = [r for r in rr if r["snm_stat_mV"] > 0]
            no = [r for r in rr if r["snm_stat_mV"] <= 0]
            ax.scatter([r["E_read_fJ_bit"] for r in ok], [r[m] for r in ok], s=9, color=c, zorder=4)
            ax.scatter([r["E_read_fJ_bit"] for r in no], [r[m] for r in no], s=9, facecolor="white", edgecolor=c,
                       lw=0.8, zorder=4)
            if name == "8T-RW":
                for r in rr[:4]:
                    ax.annotate(f"{r['vdd']:.2f} V", (r["E_read_fJ_bit"], r[m]), fontsize=5.6, color=TXT2,
                                xytext=(-18, 4), textcoords="offset points")
        ax.set_ylabel(lab); ax.set_xlabel("Read energy (fJ/bit)"); ax.set_xlim(60, 720)
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=3, fontsize=6.2, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout()
    fig.savefig(f"{OUT}/pareto.pdf"); plt.close(fig)


def screen():
    data = [("8T row-wide", [3.63, 5.17, 5.93], S1), ("6T 90/90/180 RW", [np.nan, 3.38, 4.41], S2),
            ("6T 90/120/180 RW", [3.11, 3.85, 4.23], S4)]
    x = np.arange(3); w = 0.26
    fig, ax = plt.subplots(figsize=(CW, 1.75))
    for k, (name, vals, c) in enumerate(data):
        bars = ax.bar(x + (k - 1) * w, np.nan_to_num(vals), w, color=c, label=name)
        for b, val in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, (0 if np.isnan(val) else val) + 0.08,
                    "<3.5" if np.isnan(val) else f"{val:.2f}", ha="center", fontsize=5.6, color=TXT)
    ax.axhline(5.62, color=TXT2, lw=0.8, ls=(0, (4, 3)))
    ax.text(-0.42, 5.75, "target 5.62σ", fontsize=6, color=TXT2, ha="left")
    ax.set_xticks(x, ["0.40 V", "0.45 V", "0.50 V"]); ax.set_ylabel("σ-equivalent of $P_{cell}$"); ax.set_ylim(0, 6.6)
    ax.legend(loc="upper center", fontsize=6, ncol=3, bbox_to_anchor=(0.5, -0.13))
    fig.savefig(f"{OUT}/screen.pdf"); plt.close(fig)


def nbl():
    n = [40, 50, 60, 70, 80, 90, 100, 110]
    t27 = [3.72, 4.03, 4.42, 4.79, 5.11, 5.47, 5.81, 6.14]
    t85 = [3.55, 3.84, 4.19, 4.52, 4.83, 5.17, 5.49, 5.48]
    s27 = [4.31, 4.71, 5.06, 5.17, 4.91, 4.62, 4.32, 4.01]
    fig, ax = plt.subplots(figsize=(CW, 2.0))
    ax.axhline(5.62, color=TXT2, lw=0.8, ls=(0, (4, 3)))
    ax.text(41, 5.68, "target 5.62σ", color=TXT2, fontsize=6)
    ax.plot(n, t27, color=S1, marker="o", ms=2.8, label="200 ps pulse, 27 °C")
    ax.plot(n, t85, color=S2, marker="o", ms=2.8, label="200 ps pulse, 85 °C")
    ax.plot(n, s27, color=S3, marker="s", ms=2.8, ls=(0, (4, 2)), label="static (held), 27 °C")
    ax.annotate("6.14σ", xy=(110, 6.14), xytext=(97, 6.3), fontsize=6.2, arrowprops=dict(arrowstyle="-", color=TXT2, lw=0.6))
    ax.set_xlabel("NBL level (mV)"); ax.set_ylabel("σ-equivalent of $P_{cell}$"); ax.set_ylim(3.3, 6.6)
    ax.legend(loc="lower right", fontsize=6)
    fig.savefig(f"{OUT}/nbl.pdf"); plt.close(fig)


def exposure():
    t = [50, 100, 200, 500, 1000, 2000, 4000]
    p27 = [3.33e-14, 2.22e-12, 6.15e-11, 1.59e-07, 1.77e-06, 7.42e-06, 2.06e-05]
    p85 = [1.04e-12, 1.67e-10, 1.77e-08, 1.61e-06, 2.02e-05, 6.64e-05, 1.80e-04]
    fig, ax = plt.subplots(figsize=(CW, 1.9))
    ax.loglog(t, p27, color=S1, marker="o", ms=2.8, label="27 °C")
    ax.loglog(t, p85, color=S2, marker="o", ms=2.8, label="85 °C")
    for x, lab in ((200, "chosen\n200 ps"), (2300, "AWAC\n≈2.3 ns")):
        ax.axvline(x, color=TXT2, lw=0.7, ls=(0, (4, 3)))
        ax.text(x * 1.08, 3e-14, lab, fontsize=6, color=TXT)
    ax.set_xlabel("Time at −110 mV on the bitline (ps)"); ax.set_ylabel("$P_{disturb}$ per cell")
    ax.set_ylim(1e-14, 2e-3); ax.legend(loc="upper left", fontsize=6)
    fig.savefig(f"{OUT}/exposure.pdf"); plt.close(fig)


def pv():
    g = json.load(open(U + "cim_gpt2/gpt2_kv_cim_results.json"))
    pick = [(0, 11, S1, "L0 H11 (broad)"), (11, 0, S2, "L11 H0"), (6, 0, S3, "L6 H0 (sharp)")]
    fig, ax = plt.subplots(figsize=(CW, 1.9))
    for L, H, c, lab in pick:
        st = next(h for h in g["tile_stats"] if h["layer"] == L and h["head"] == H)["steps"]
        ax.plot([s["tokens"] for s in st], [s["cyc_pv"] for s in st], color=c, lw=0.6, label=lab)
    xs = list(range(1, 1025))
    ax.plot(xs, [8 * min(k, 128) for k in xs], color=TXT2, lw=0.8, ls=(0, (4, 3)), label="no skipping")
    ax.set_xlabel("Tokens in the KV cache"); ax.set_ylabel("p·V cycles per step"); ax.set_ylim(0, 1120)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=4, fontsize=5.8)
    fig.savefig(f"{OUT}/pv.pdf"); plt.close(fig)


def energy():
    s8 = json.load(open(U + "cim_gpt2/step8_results.json"))
    bd = s8["results"]["0.45"]["breakdown_J"]
    names = {"pv_logic": "p·V adder trees", "qk_mac": "q·Kᵀ multipliers", "qk_reads": "q·Kᵀ row reads",
             "pv_pulses": "p·V read pulses", "io": "tile I/O", "write": "KV write", "recombine": "recombination"}
    items = [(names[k], v * 1e9) for k, v in sorted(bd.items(), key=lambda kv: kv[1]) if v > 0]
    fig, ax = plt.subplots(figsize=(CW, 1.75))
    y = range(len(items))
    ax.barh(list(y), [v for _, v in items], color=S1, height=0.6)
    ax.set_yticks(list(y)); ax.set_yticklabels([n for n, _ in items])
    for i, (_, v) in enumerate(items):
        ax.text(v + 4, i, f"{v:.1f}", va="center", fontsize=6, color=TXT)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Dynamic energy per token (nJ), 0.45 V, 27 °C"); ax.set_xlim(0, 330)
    fig.savefig(f"{OUT}/energy.pdf"); plt.close(fig)


if __name__ == "__main__":
    import os
    os.makedirs(OUT, exist_ok=True)
    pareto(); screen(); nbl(); exposure(); pv(); energy()
    print("ok")
