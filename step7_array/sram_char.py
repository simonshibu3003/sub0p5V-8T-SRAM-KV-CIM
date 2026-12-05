#!/usr/bin/env python3
"""
6T / 8T SRAM cell characterisation with ngspice (no assist circuits).
Run from the AMCAS_final folder:   python3 sram_char.py
Options:                           python3 sram_char.py --cell 6T --vdd 0.4 0.5 --corner tt
Assists (mV):                      python3 sram_char.py --cell 6T --wl-ud-read 75 --wl-ud-write 75 --nbl 100
                                   python3 sram_char.py --cell 8T --rwl-boost 100 --wl-ud-write 75 --nbl 100
                                   (assisted results go to runs/results_<cell>_<corner>_<assist>.csv)

Numbers extracted (cell design sheet, slide 21):
  VREAD, Vtrip, read SNM, IREAD, write margin, write time, DRV (+ hold SNM)
NOT done here (need the array): Taccess, dBIT, read-SNM tail.
"""
import os, sys, math, argparse, subprocess, csv
import numpy as np

# ============================ USER CONFIG ====================================
PDK_DIR = os.environ.get(
    "PDK_DIR",
    "/Users/simonshibu/Documents/IIITH/freepdk45-for-3d-ic-v11/FreePDK3D45/ncsu_basekit")
MODEL_SUBDIR = "models/hspice/tran_models"   # contains models_nom / models_ss / models_ff
NGSPICE = "ngspice"
VT = "VTG"                                   # NMOS_VTG / PMOS_VTG
TEMP = 27

# Verified from techfile/FreePDK3D45.tf: poly minWidth 0.05 um, active minWidth 0.09 um
W_MIN = 90e-9
L_MIN = 50e-9
L = L_MIN

# Transistor widths (m).  Fixed by the assisted ratio sweep (assist_ratio_sweep.py), recipe step 3 with assists.
#   6T    : PU/AX/PD = 90/90/180 nm (beta = 2, gamma = 1)
#   8T-HS : same core + 180 nm read stack; for arrays where half-selected cells exist (column-multiplexed writes)
#   8T-RW : write-optimised core 90/180/90 + 180 nm read stack; for row-wide writes (no half-select)
# Earlier (unassisted) picks, kept for reference: 6T 90/120/180, 8T-A 90/180/90.
SIZE_SETS = {
    "6T":    dict(pu=90e-9, ax=90e-9,  pd=180e-9),
    "8T-HS": dict(pu=90e-9, ax=90e-9,  pd=180e-9, rda=180e-9, rdb=180e-9),
    "8T-RW": dict(pu=90e-9, ax=180e-9, pd=90e-9,  rda=180e-9, rdb=180e-9),
}
VARIANT = "hs"                                  # 8T variant used by default (--variant hs|rw)
SIZES = {"6T": dict(SIZE_SETS["6T"]), "8T": dict(SIZE_SETS["8T-HS"])}

# Assist settings in VOLTS (all zero = unassisted baseline).  Set from the command line in mV.
#   wl_ud_read  : wordline underdrive during a 6T read          (WL = VDD - wl_ud_read)
#   wl_ud_write : wordline underdrive on the write wordline     (6T write, and 6T/8T half-selected cells)
#   nbl         : negative bitline level during write           (BL driven to -nbl)
#   rwl_boost   : 8T read-wordline boost                        (RWL = VDD + rwl_boost)
ASSIST = dict(wl_ud_read=0.0, wl_ud_write=0.0, nbl=0.0, rwl_boost=0.0)
BL_SWEEP_FLOOR = 0.30      # write-margin BL sweep runs from VDD down to -BL_SWEEP_FLOOR

VDDS = [round(0.30 + 0.05 * i, 2) for i in range(17)]   # 0.30 ... 1.10 V
DRV_TOP, DRV_BOTTOM, DRV_STEP = 1.10, 0.02, 0.005
DRV_RETAIN_FRAC = 0.10        # state counts as retained while |Q-QB| > 10 % of VDD

WL_DELAY, WL_RISE = 1e-9, 20e-12   # write-time transient: WL 0->VDD ramp
WRITE_TSTOP = 100e-9               # give up if no flip by here (reported as ">")

WORKDIR = "runs"
# =============================================================================

CORNERS = {"tt": ("nom", "nom"), "ss": ("ss", "ss"), "ff": ("ff", "ff"),
           "sf": ("ss", "ff"),   # slow NMOS, fast PMOS
           "fs": ("ff", "ss")}   # fast NMOS, slow PMOS


def wl_read(vdd):
    return max(0.0, vdd - ASSIST["wl_ud_read"])


def wl_write(vdd):
    return max(0.0, vdd - ASSIST["wl_ud_write"])


def assist_tag():
    a = ASSIST
    if not any(a.values()):
        return ""
    return "_" + "_".join(f"{k}{int(round(v*1000))}" for k, v in
                          (("ur", a["wl_ud_read"]), ("uw", a["wl_ud_write"]), ("nbl", a["nbl"]), ("rb", a["rwl_boost"])) if v)


# ------------------------------ netlist helpers ------------------------------
def header(corner):
    cn, cp = CORNERS[corner]
    d = f"{PDK_DIR}/{MODEL_SUBDIR}"
    return (f'.include "{d}/models_{cn}/NMOS_{VT}.inc"\n'
            f'.include "{d}/models_{cp}/PMOS_{VT}.inc"\n'
            f".options reltol=1e-4 abstol=1e-15\n.temp {TEMP}\n")


# ---- mismatch hook (used by mc_sram.py) --------------------------------------------------------------
# DVT[device] = threshold shift in volts, defined so that POSITIVE = HIGHER |Vth| (weaker device) for NMOS and PMOS.
# Physical devices: pu1 pd1 ax1 (drive/load node Q), pu2 pd2 ax2 (node QB), rda rdb (8T read stack).
DVT = {}
PSIGN = -1.0         # ngspice BSIM4: positive delvto STRENGTHENS a PMOS, so use -dv (verified in mc_sram.py at start-up)
ALIAS = {"pua": "pu1", "pda": "pd1", "axa": "ax1", "pub": "pu2", "pdb": "pd2", "axb": "ax2"}   # half-cell names in run_vtc
VTC_DIV = 400        # VTC / write-margin sweep resolution: step = VDD / VTC_DIV
KEEP_FILES = True    # False: delete each run's netlist/data/log after reading (Monte Carlo)


def mos(name, d, g, s, b, kind, w):
    model = ("NMOS_" if kind == "n" else "PMOS_") + VT
    dv = DVT.get(ALIAS.get(name, name), 0.0)
    extra = f" delvto={(dv if kind == 'n' else PSIGN * dv):.6g}" if dv else ""
    return f"M{name} {d} {g} {s} {b} {model} W={w:.6g} L={L:.6g}{extra}"


def read_stack(sz, gate):
    # decoupled read stack: RBL - [RWL] - mid - [gate=QB] - gnd
    return [mos("rda", "rbl", "rwl", "rmid", "0", "n", sz["rda"]),
            mos("rdb", "rmid", gate, "0", "0", "n", sz["rdb"])]


def full_cell(cell, sz):
    q, qb = "q", "qb"
    L_ = [mos("pu1", q, qb, "vdd", "vdd", "p", sz["pu"]),
          mos("pd1", q, qb, "0", "0", "n", sz["pd"]),
          mos("ax1", "bl", "wl", q, "0", "n", sz["ax"]),
          mos("pu2", qb, q, "vdd", "vdd", "p", sz["pu"]),
          mos("pd2", qb, q, "0", "0", "n", sz["pd"]),
          mos("ax2", "blb", "wl", qb, "0", "n", sz["ax"])]
    if cell == "8T":
        L_ += read_stack(sz, qb)      # stack gated by QB; conducts when QB=1 (Q=0)
    return L_


def run_ngspice(tag, body, analysis, vectors):
    os.makedirs(WORKDIR, exist_ok=True)
    net = os.path.abspath(os.path.join(WORKDIR, tag + ".cir"))
    out = os.path.abspath(os.path.join(WORKDIR, tag + ".dat"))
    log = os.path.abspath(os.path.join(WORKDIR, tag + ".log"))
    if os.path.exists(out):
        os.remove(out)
    with open(net, "w") as f:
        f.write(f"* {tag}\n{body}\n.control\nset wr_singlescale\n{analysis}\n"
                f"wrdata {out} {' '.join(vectors)}\nquit\n.endc\n.end\n")
    r = subprocess.run([NGSPICE, "-b", net], capture_output=True, text=True, timeout=600)
    if KEEP_FILES or not os.path.exists(out):
        with open(log, "w") as f:
            f.write(r.stdout + "\n" + r.stderr)
    if not os.path.exists(out):
        raise RuntimeError(f"{tag}: no output; see {log}")
    a = np.loadtxt(out, ndmin=2)
    if not KEEP_FILES:
        for fn in (net, out, log):
            if os.path.exists(fn):
                os.remove(fn)
    n = len(vectors)
    if a.shape[1] == 1 + n:
        return a[:, 0], [a[:, i + 1] for i in range(n)]
    if a.shape[1] == 2 * n:
        return a[:, 0], [a[:, 2 * i + 1] for i in range(n)]
    raise RuntimeError(f"{tag}: unexpected column count {a.shape[1]}")


# ------------------------------- VTC / SNM -----------------------------------
def run_vtc(cell, corner, vdd, wl_on, tag, wl_v=None, bl_v=None):
    """Loop-broken butterfly: both half-cells swept by one source.
       half A: input=QB (nin) -> output=Q (oa), access MA1 on Q
       half B: input=Q  (nin) -> output=QB (ob), access MA2 on QB (+ read stack gate in 8T)"""
    sz = SIZES[cell]
    wlv = wl_v if wl_v is not None else (vdd if wl_on else 0.0)
    b = [header(corner), f"Vdd vdd 0 {vdd}", f"Vwl wl 0 {wlv}", f"Vbl bl 0 {bl_v if bl_v is not None else vdd}",
         f"Vblb blb 0 {vdd}", "Vsw nin 0 0",
         mos("pua", "oa", "nin", "vdd", "vdd", "p", sz["pu"]),
         mos("pda", "oa", "nin", "0", "0", "n", sz["pd"]),
         mos("axa", "bl", "wl", "oa", "0", "n", sz["ax"]),
         mos("pub", "ob", "nin", "vdd", "vdd", "p", sz["pu"]),
         mos("pdb", "ob", "nin", "0", "0", "n", sz["pd"]),
         mos("axb", "blb", "wl", "ob", "0", "n", sz["ax"])]
    if cell == "8T":
        b += [f"Vrwl rwl 0 {vdd}", f"Vrbl rbl 0 {vdd}"] + read_stack(sz, "ob")
    x, (oa, ob) = run_ngspice(tag, "\n".join(b), f"dc Vsw 0 {vdd} {vdd/VTC_DIV:.6g}",
                              ["v(oa)", "v(ob)"])
    return x, oa, ob


def snm_from_vtc(vin, oa, ob):
    """Max inscribed square (45-degree rotation).  Returns the smaller lobe, >= 0."""
    s2 = math.sqrt(2.0)
    u1, w1 = (vin - oa) / s2, (vin + oa) / s2          # curve 1: (x=QB=vin, y=Q=oa)
    u2, w2 = (ob - vin) / s2, (ob + vin) / s2          # curve 2: (x=QB=ob,  y=Q=vin)
    o = np.argsort(u1); u1, w1 = u1[o], w1[o]
    o = np.argsort(u2); u2, w2 = u2[o], w2[o]
    lo, hi = max(u1[0], u2[0]), min(u1[-1], u2[-1])
    g = np.linspace(lo, hi, 4000)
    d = np.interp(g, u1, w1) - np.interp(g, u2, w2)
    return max(0.0, min(d.max(), (-d).max()) / s2)


def snm_lobes(vin, oa, ob):
    """Both lobes of the butterfly (a collapsed lobe sits at ~0: the two curves always meet at the rails, so it never goes negative).
       lobe_a is the d>0 lobe; swapping the two half-cells exchanges lobe_a and lobe_b."""
    s2 = math.sqrt(2.0)
    u1, w1 = (vin - oa) / s2, (vin + oa) / s2
    u2, w2 = (ob - vin) / s2, (ob + vin) / s2
    o = np.argsort(u1); u1, w1 = u1[o], w1[o]
    o = np.argsort(u2); u2, w2 = u2[o], w2[o]
    lo, hi = max(u1[0], u2[0]), min(u1[-1], u2[-1])
    g = np.linspace(lo, hi, 4000)
    d = np.interp(g, u1, w1) - np.interp(g, u2, w2)
    return d.max() / s2, (-d).max() / s2


def vtrip_from_vtc(vin, ob):
    """Switching threshold of inverter B (input Q, output QB): where Vout = Vin."""
    g = ob - vin
    idx = np.where(np.sign(g[:-1]) * np.sign(g[1:]) < 0)[0]
    if len(idx) == 0:
        return float("nan")
    i = idx[0]
    return float(vin[i] + (vin[i + 1] - vin[i]) * g[i] / (g[i] - g[i + 1]))


# ------------------------------ other measurements ---------------------------
def measure_read_op(cell, corner, vdd, tag):
    """VREAD and IREAD at the read operating point, stored Q=0, QB=1."""
    sz = SIZES[cell]
    wlv = wl_read(vdd) if cell == "6T" else 0.0
    b = [header(corner), f"Vdd vdd 0 {vdd}", f"Vwl wl 0 {wlv}", f"Vbl bl 0 {vdd}", f"Vblb blb 0 {vdd}"]
    b += full_cell(cell, sz)
    vec = ["v(q)", "v(qb)", "i(Vbl)"]
    if cell == "8T":
        b += [f"Vrwl rwl 0 {vdd + ASSIST['rwl_boost']}", f"Vrbl rbl 0 {vdd}"]
        vec = ["v(q)", "v(qb)", "i(Vrbl)"]
    b.append(f".nodeset v(q)=0 v(qb)={vdd}")
    _, (q, qb, i) = run_ngspice(tag, "\n".join(b), f"dc Vdd {vdd} {vdd} 1", vec)
    return float(q[0]), float(qb[0]), abs(float(i[0])), bool(q[0] > qb[0])


def measure_write_margin(cell, corner, vdd, tag):
    """BL swept VDD -> -BL_SWEEP_FLOOR, WL = write level, BLB = VDD, start Q=1.
       flip = highest BL at which the cell has flipped.  Margin = flip - (driven low level) = flip + nbl,
       so with no negative-BL assist this is the plain 'highest BL that still writes'."""
    sz = SIZES[cell]
    b = [header(corner), f"Vdd vdd 0 {vdd}", f"Vwl wl 0 {wl_write(vdd)}", f"Vbl bl 0 {vdd}", f"Vblb blb 0 {vdd}"]
    b += full_cell(cell, sz)
    if cell == "8T":
        b += ["Vrwl rwl 0 0", "Vrbl rbl 0 0"]
    b.append(f".nodeset v(q)={vdd} v(qb)=0")
    bl, (q, qb) = run_ngspice(tag, "\n".join(b), f"dc Vbl {vdd} {-BL_SWEEP_FLOOR} -{vdd/VTC_DIV:.6g}", ["v(q)", "v(qb)"])
    flipped = q < qb
    if flipped[0]:
        return float("nan"), "unstable-start"
    if not flipped.any():
        return float("nan"), "no-write"
    return float(bl[np.argmax(flipped)]) + ASSIST["nbl"], ""


def measure_nbl_leak(cell, corner, vdd, tag):
    """Cost of the negative bitline on an UNSELECTED cell in the same column: WL=0, BL=-nbl, BLB=VDD.
       Returns (worst |I| drawn from the BL driver over both stored states, droop of the stored-1 node on the BL side)."""
    sz = SIZES[cell]
    out = []
    for st, (q0, qb0) in (("q1", (vdd, 0.0)), ("q0", (0.0, vdd))):
        b = [header(corner), f"Vdd vdd 0 {vdd}", "Vwl wl 0 0", f"Vbl bl 0 {-ASSIST['nbl']}", f"Vblb blb 0 {vdd}"]
        b += full_cell(cell, sz)
        if cell == "8T":
            b += ["Vrwl rwl 0 0", "Vrbl rbl 0 0"]
        b.append(f".nodeset v(q)={q0} v(qb)={qb0}")
        _, (q, qb, i) = run_ngspice(f"{tag}_{st}", "\n".join(b), f"dc Vdd {vdd} {vdd} 1", ["v(q)", "v(qb)", "i(Vbl)"])
        out.append((abs(float(i[0])), float(vdd - q[0]) if st == "q1" else 0.0, bool((q[0] > qb[0]) == (q0 > qb0))))
    return max(o[0] for o in out), max(o[1] for o in out), all(o[2] for o in out)


def measure_write_time(cell, corner, vdd, vtrip, tag):
    """Time from WL 50 % to Q crossing Vtrip (writing 0 into Q: BL=0, BLB=VDD, start Q=1)."""
    sz = SIZES[cell]
    b = [header(corner), f"Vdd vdd 0 {vdd}",
         f"Vwl wl 0 PWL(0 0 {WL_DELAY:.6g} 0 {WL_DELAY+WL_RISE:.6g} {wl_write(vdd)})",
         f"Vbl bl 0 {-ASSIST['nbl']}", f"Vblb blb 0 {vdd}"]
    b += full_cell(cell, sz)
    if cell == "8T":
        b += ["Vrwl rwl 0 0", "Vrbl rbl 0 0"]
    b.append(f".ic v(q)={vdd} v(qb)=0")
    t, (q, qb) = run_ngspice(tag, "\n".join(b),
                             f"tran 20p {WRITE_TSTOP:.6g} 0 {WRITE_TSTOP/5000:.6g}", ["v(q)", "v(qb)"])
    t50 = WL_DELAY + WL_RISE / 2
    if math.isnan(vtrip):
        return float("nan"), "no-vtrip"
    m = (t > t50) & (q <= vtrip)
    if not m.any() or not (q[-1] < qb[-1]):
        return float("nan"), f">{WRITE_TSTOP*1e9:.0f}ns"
    i = np.argmax(m)
    tc = t[i - 1] + (t[i] - t[i - 1]) * (q[i - 1] - vtrip) / (q[i - 1] - q[i]) if i > 0 else t[i]
    return float(tc - t50), ""


def measure_drv(cell, corner, tag):
    """Hold (WL=0, BL=BLB=VDD): sweep VDD down for both stored states; DRV = lowest VDD still retaining."""
    sz = SIZES[cell]
    res = []
    for st, (q0, qb0) in (("q1", (1, 0)), ("q0", (0, 1))):
        b = [header(corner), f"Vdd vdd 0 {DRV_TOP}", "Vwl wl 0 0", "Vbl bl vdd 0", "Vblb blb vdd 0"]
        b += full_cell(cell, sz)
        if cell == "8T":
            b += ["Vrwl rwl 0 0", "Vrbl rbl 0 0"]
        b.append(f".nodeset v(q)={q0*DRV_TOP} v(qb)={qb0*DRV_TOP}")
        v, (q, qb) = run_ngspice(f"{tag}_{st}", "\n".join(b),
                                 f"dc Vdd {DRV_TOP} {DRV_BOTTOM} -{DRV_STEP}", ["v(q)", "v(qb)"])
        sep = (q - qb) if q0 == 1 else (qb - q)
        lost = sep < DRV_RETAIN_FRAC * v
        if lost[0]:
            res.append(float("nan")); continue
        res.append(float(v[np.argmax(lost) - 1]) if lost.any() else float(v[-1]))
    return max(res), res


# --------------------------------- driver ------------------------------------
def characterise(cell, corner, vdds):
    rows = []
    for vdd in vdds:
        tg = f"{cell}_{corner}_{int(round(vdd*1000))}mV"
        r = dict(vdd=vdd)
        try:
            x, oa, ob = run_vtc(cell, corner, vdd, False, tg + "_hold")
            r["hold_snm"] = snm_from_vtc(x, oa, ob)
            wl_r = wl_read(vdd) if cell == "6T" else 0.0
            x, oa, ob = run_vtc(cell, corner, vdd, False, tg + "_read", wl_v=wl_r)
            r["read_snm"] = snm_from_vtc(x, oa, ob)
            r["vtrip_read"] = vtrip_from_vtc(x, ob)
            x, oa, ob = run_vtc(cell, corner, vdd, False, tg + "_wr", wl_v=wl_write(vdd))   # write-row bias: BL=BLB=VDD
            r["hsnm"] = snm_from_vtc(x, oa, ob)        # SNM of a half-selected / write-row cell
            r["vtrip_write"] = vtrip_from_vtc(x, ob)
            vq, vqb, ir, flip = measure_read_op(cell, corner, vdd, tg + "_rdop")
            r["vread"], r["iread"], r["read_flip"] = vq, ir, flip
            r["wm"], r["wm_note"] = measure_write_margin(cell, corner, vdd, tg + "_wm")
            if ASSIST["nbl"] > 0:
                r["nbl_leak"], r["nbl_droop"], r["nbl_ok"] = measure_nbl_leak(cell, corner, vdd, tg + "_nbl")
            r["wtime"], r["wt_note"] = measure_write_time(cell, corner, vdd, r["vtrip_write"], tg + "_wt")
        except Exception as e:
            r["error"] = str(e)
        rows.append(r)
        print(f"  {cell} {corner} VDD={vdd:.2f}  done" + (f"  ERROR: {r['error']}" if "error" in r else ""),
              flush=True)
    return rows


def fmt(x, scale, spec="{:8.2f}"):
    return spec.format(x * scale) if x is not None and not (isinstance(x, float) and math.isnan(x)) else "     n/a"


def print_table(cell, corner, rows):
    a = ASSIST
    print(f"\n=== {cell}  corner={corner}  VT={VT}  L={L*1e9:.0f}nm  sizes(nm)="
          + str({k: round(v * 1e9) for k, v in SIZES[cell].items()}))
    print("    assist [mV]: " + ", ".join(f"{k}={v*1e3:.0f}" for k, v in a.items()) if any(a.values())
          else "    assist: none (baseline)")
    nbl = a["nbl"] > 0
    print(" VDD[V] holdSNM readSNM   HSNM  VREAD  Vtrip(r) Vtrip(w)  IREAD[uA]  WM[mV]  tWrite[ns]"
          + ("  NBLleak[nA] NBLdroop[mV]" if nbl else "") + "  notes")
    print("         [mV]    [mV]    [mV]   [mV]    [mV]     [mV]                           ")
    for r in rows:
        if "error" in r:
            print(f" {r['vdd']:.2f}   ERROR {r['error']}"); continue
        note = " ".join(n for n in (r.get("wm_note"), r.get("wt_note"), "READ-FLIP" if r["read_flip"] else "",
                                    "NBL-FLIPS-STATE" if nbl and not r.get("nbl_ok", True) else "") if n)
        print(f" {r['vdd']:.2f}  {fmt(r['hold_snm'],1e3)} {fmt(r['read_snm'],1e3)} {fmt(r['hsnm'],1e3)} {fmt(r['vread'],1e3)}"
              f" {fmt(r['vtrip_read'],1e3)} {fmt(r['vtrip_write'],1e3)} {fmt(r['iread'],1e6,'{:10.4f}')}"
              f" {fmt(r['wm'],1e3)} {fmt(r['wtime'],1e9,'{:10.3f}')}"
              + (f" {fmt(r.get('nbl_leak'),1e9,'{:11.3f}')} {fmt(r.get('nbl_droop'),1e3,'{:11.2f}')}" if nbl else "")
              + f"  {note}")


def write_csv(cell, corner, rows, drv):
    os.makedirs(WORKDIR, exist_ok=True)
    vt = "_rw" if (cell == "8T" and VARIANT == "rw") else ""
    p = os.path.join(WORKDIR, f"results_{cell}{vt}_{corner}{assist_tag()}.csv")
    keys = ["vdd", "hold_snm", "read_snm", "hsnm", "vread", "vtrip_read", "vtrip_write", "iread", "wm",
            "wtime", "nbl_leak", "nbl_droop", "nbl_ok", "read_flip", "wm_note", "wt_note", "error"]
    with open(p, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader(); w.writerows(rows)
        f.write(f"# DRV_V,{drv}\n")
    print(f"  -> {p}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", nargs="+", default=["6T", "8T"], choices=["6T", "8T"])
    ap.add_argument("--corner", nargs="+", default=["tt"], choices=list(CORNERS))
    ap.add_argument("--vdd", nargs="+", type=float, default=VDDS)
    ap.add_argument("--no-drv", action="store_true")
    ap.add_argument("--variant", choices=["hs", "rw"], default="hs", help="8T core: hs = half-select present, rw = row-wide writes")
    ap.add_argument("--wl-ud-read", type=float, default=0.0, help="6T read wordline underdrive [mV]")
    ap.add_argument("--wl-ud-write", type=float, default=0.0, help="write-wordline underdrive [mV] (6T write; 6T/8T half-select)")
    ap.add_argument("--nbl", type=float, default=0.0, help="negative bitline level during write [mV]")
    ap.add_argument("--rwl-boost", type=float, default=0.0, help="8T read-wordline boost [mV]")
    a = ap.parse_args()
    global VARIANT
    VARIANT = a.variant
    SIZES["8T"] = dict(SIZE_SETS["8T-" + a.variant.upper()])
    ASSIST.update(wl_ud_read=a.wl_ud_read / 1e3, wl_ud_write=a.wl_ud_write / 1e3, nbl=a.nbl / 1e3, rwl_boost=a.rwl_boost / 1e3)
    if not os.path.isdir(PDK_DIR):
        sys.exit(f"PDK_DIR not found: {PDK_DIR}  (edit it at the top of this file or set env PDK_DIR)")
    for cell in a.cell:
        for corner in a.corner:
            rows = characterise(cell, corner, a.vdd)
            print_table(cell, corner, rows)
            drv = float("nan")
            if not a.no_drv:
                try:
                    drv, per = measure_drv(cell, corner, f"{cell}_{corner}_drv")
                    print(f" DRV = {drv*1e3:.0f} mV   (Q=1: {per[0]*1e3:.0f} mV, Q=0: {per[1]*1e3:.0f} mV)")
                except Exception as e:
                    print(f" DRV ERROR: {e}")
            write_csv(cell, corner, rows, drv)


if __name__ == "__main__":
    main()
