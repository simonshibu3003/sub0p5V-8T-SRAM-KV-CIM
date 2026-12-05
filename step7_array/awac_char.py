#!/usr/bin/env python3
"""
8T row-wide KV-cache column WITH and WITHOUT the Adaptive Write-Assist Circuit (AWAC) of
  G. Qiu et al., "A Novel High-Performance SRAM Design Using Adaptive Write-Assist Circuit and Successive Improvement
  Offset of SA", IEEE TCAS-I, vol. 73, no. 5, pp. 3128-3138, May 2026 (Fig. 5).
Transistor level in ngspice on FreePDK3D45 (VTG; the fail detector uses VTL devices as in the paper).
Needs, in this folder (step7_array): sram_char.py, mc_sram.py, mc_assist.py, mc_disturb_tr.py, macro_results.csv,
disturb_tr_out/ (0.45 V results) and ../cim_gpt2/step8_results.json (for the per-token effect).

    python3 write_path.py --quick && python3 awac_char.py --quick          # smoke tests
    caffeinate -i nice -n 19 python3 write_path.py --jobs 4               # FIRST: sizes the real write path (baseline)
    caffeinate -i nice -n 19 python3 awac_char.py --jobs 4
    python3 awac_char.py --summary-only                # comparison table from finished work
Resumable: finished pieces are kept in awac_out/.

v3: the baseline is the REAL write path chosen by write_path.py (driver width, boost capacitor, NBL pulse length;
write_path_out/chosen_v450.json), shared by all three columns. The ideal-waveform model of mc_disturb_tr.py is no longer
the baseline: with a real driver the bitline ramps (v2 showed -19 mV on the bitline for -96 mV on NVSS).
Yield in v3: P_write and P_disturb by threshold importance sampling (write_path.is_task: bisection on the boost
capacitor, most probable point, 500 samples) for 'NBL, same window', AWAC write (with the C-element mismatch) and the
disturb of an unselected cell while AWAC assists (boost at the median detection time, NBL to the end of the window);
'NBL always' comes from write_path.py. The share of writes that fire AWAC stays an indicator estimate (two stages, 1200).

THE THREE COLUMNS (one 128-row column of the 0.45 V 8T-RW tile, writing Q: 1 -> 0, i.e. BL is the '0' side)
  common   selected 8T-RW cell (90/180/90 + read stack), BL and BLB lumped to C_BL of the macro model (macro_results.csv),
           the 127 unselected cells as one access device of 127x width per bitline storing the value that leaks most
           (worst data pattern), precharge PMOS 0.5 um per bitline, '0'-side write driver NMOS (width from write_path.py), source =
           NVSS node, NBL generator = boost capacitor C0 + clamp NMOS N0 (1 um) + boost inverter.
           Driver width, C0 and NBL pulse: the real write path chosen by write_path.py (same in all three columns).
  NBL always (the chosen design): '1' side driven by a PMOS 0.5 um; boost on every write T0 = 50 ps after the bitline
           has fallen (at SF), WL off T_NBL later (write_path.py).
  NBL, same window (control): identical circuit, but the write window is as long as AWAC's and the same NBL pulse
           comes at its end. Separates what AWAC gains from the assist from what it gains from simply having more time.
  AWAC     (paper Fig. 5): '1' side passed through an NMOS N3 (0.5 um) from DW = VDD, i.e. only weakly held, so a
           failing cell pulls it down. Write-Failed Detect = Muller C-element on BL/BLB (VTL, series 540 nm PMOS and
           90 nm NMOS, weak 90/600 nm keeper: sized so it can trip at 0.45 V); ASSIST = C AND write-window (NAND2 + INV);
           the boost fires only on ASSIST and stays on until the window ends (as in the paper); Self-Recovery = PMOS
           0.5 um restoring the '1' side while ASSIST is high. Window = 1.6 x the detection time of a cell that cannot
           be written at 0 V + 0.5 ns.
  Paper-to-tile differences (stated in the report): one AWAC per column per subarray (our writes are row-wide, the
  paper has one per I/O); no column mux; sizes are ours (the paper gives none); VDD 0.45 V instead of 0.81 V.

WHAT IS MEASURED (VDD 0.45 V, 27 and 85 C)
  nominal   write energy per column write (incl. bitline restore) for a typical and a weak cell at TT/SF/FF, whether
            AWAC fires and when (and whether it fires after the cell has already flipped: bitline-leakage false trigger),
            standby leakage of the column periphery (TT, FF), transistor count.
  yield     see 'v3' above; P_cell = 2 P_hold + 2 P_write + P_dist (hold from disturb_tr_out, unchanged); for AWAC
            P_dist is multiplied by the share of columns in which any of the other 127 cells fires: 1 - (1 - P_need)^127.
  tile      area (transistors x 0.167 um2, the CIM logic density of step 8), periphery leakage x 8,192 columns,
            write energy per bit, write cycle vs the tile clock, and the change of the GPT-2 energy per token (step 8).
"""
import os, sys, math, json, time, argparse, csv, glob
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
import multiprocessing as mp
from statistics import NormalDist
import numpy as np
import sram_char as sc
import mc_sram as mm
import mc_assist as ma
import mc_disturb_tr as dtr

OUT = "awac_out"
VDD = 0.45
NBL = 0.110
T0_PS, TNBL_PS = 50, 200
TEMPS = [27, 85]
AVT = 2.4
N_IS = 1200                              # per event (a pilot of N_IS/3 first, see is_task)
STATE_VERSION = 3
CHOSEN = None                            # real write path from write_path_out/chosen_v450.json (set in main)
C_BL_REF = 40.6e-15                      # set from macro_results.csv in main
C0_SCALE = 1.0                           # C0 and boost-inverter multiplier, set per temperature by the SF calibration
SEED = 20261203
ROWS = 128
COLS_PER_TILE = 128 * 64                 # one AWAC per column per subarray: 128 columns x 16 subarrays x 4 banks
UM2_PER_T = 3 * 0.44585 / 8              # same logic density rule as step8_energy.py (3x SRAM transistor density)
CAP_DENS = 9.0                           # fF/um2, MOS capacitor (thin oxide) for C0 (assumption)
W = dict(pre=500, drv=500, pas=500, src=500, n0=1000, bp=1000, bn=500, mcep=540, mcen=90, keep=90, lgn=90, lgp=180)
L_KEEP = 600                             # nm, long-channel weak keeper of the C-element (sized for 0.45 V)
T_S = 0.3e-9                             # write starts (precharge off, WL and driver on)
T_REST = 1.5e-9                          # bitline restore after the write
CELL8 = dict(pu=90, ax=180, pd=90, rda=180, rdb=180)
MCE_DEV = ["mcp1", "mcp2", "mcn1", "mcn2"]
ND = NormalDist()
TRAPZ = getattr(np, "trapezoid", None) or getattr(np, "trapz")
BITS = 1048576
P_REQ = 1 - 0.99 ** (1 / BITS)


# ===================================================================================== netlist
def nm(x):
    return x * 1e-9


def mosx(name, d, g, s, b, kind, w_nm, vt=None, l_nm=None):
    """sram_char.mos with optional device flavour (VTL) and length; mismatch from sc.DVT[name] (positive = weaker)."""
    model = ("NMOS_" if kind == "n" else "PMOS_") + (vt or sc.VT)
    dv = sc.DVT.get(name, 0.0)
    extra = f" delvto={(dv if kind == 'n' else sc.PSIGN * dv):.6g}" if dv else ""
    return f"M{name} {d} {g} {s} {b} {model} W={nm(w_nm):.6g} L={(nm(l_nm) if l_nm else sc.L):.6g}{extra}"


def inv(name, a, y, sup="vddp", wn=None, wp=None):
    return [mosx(name + "p", y, a, sup, sup, "p", wp or W["lgp"]), mosx(name + "n", y, a, "0", "0", "n", wn or W["lgn"])]


def nand2(name, a, b, y, sup="vddp"):
    return [mosx(name + "pa", y, a, sup, sup, "p", W["lgp"]), mosx(name + "pb", y, b, sup, sup, "p", W["lgp"]),
            mosx(name + "na", y, a, name + "x", "0", "n", 2 * W["lgn"]), mosx(name + "nb", name + "x", b, "0", "0", "n", 2 * W["lgn"])]


def header(corner):
    h = sc.header(corner)
    cn, cp = sc.CORNERS[corner]
    d = f"{sc.PDK_DIR}/{sc.MODEL_SUBDIR}"
    return h + f'.include "{d}/models_{cn}/NMOS_VTL.inc"\n.include "{d}/models_{cp}/PMOS_VTL.inc"\n'


def c0_for(cbl):
    """Boost capacitor giving -NBL on the bitline: C0 (VDD) = (C0 + C_BL + C_par) NBL."""
    return (cbl + 1.0e-15) * NBL / (VDD - NBL)


def victim_cell(dv):
    """An unselected 8T cell on the same bitlines (WL = 0, Q = 1 on the BL side) with its own mismatch dv."""
    keep = dict(sc.DVT)
    sc.DVT.clear(); sc.DVT.update(dv)
    try:
        lines = sc.full_cell("8T", {k: nm(x) for k, x in CELL8.items()})
    finally:
        sc.DVT.clear(); sc.DVT.update(keep)
    ren = {"q": "vq", "qb": "vqb", "wl": "0", "rbl": "vrbl", "rwl": "0", "rmid": "vrmid"}
    out = []
    for ln in lines:
        f = ln.split()
        f[0] = "Mv" + f[0][1:]
        f[1:5] = [ren.get(x, x) for x in f[1:5]]
        out.append(" ".join(f))
    return out + [f"Vvrbl vrbl 0 {VDD}"]


def column(mode, corner, cbl, t_win=None, t_fall=None, idle=False, ideal_bst=None, c0_abs=None, t_boost=None,
           t_end=None, victim=None, v_src=0.0):
    """Netlist of one column. mode 'base', 'base_iw' or 'awac'. Returns (body, tstop, t_wl_off).
    c0_abs: boost capacitor in F (else c0_for(cbl) x C0_SCALE); the boost inverter is scaled with C0.
    t_boost / t_end (base modes): explicit boost time and end of the write window.
    victim: mismatch dict of an unselected cell on the same column (column-disturb test); None = no victim.
    v_src: DC level of the clamp source (0 V normally; > 0 raises the driven-low bitline: a 'negative NBL' level that
    keeps write thresholds continuous for cells that write without assist)."""
    v = VDD
    ax = CELL8["ax"]
    c0 = c0_abs if c0_abs is not None else c0_for(cbl) * C0_SCALE
    c0 = max(c0, 1e-18)
    k_bst = max(c0 / c0_for(cbl), 0.05)
    if mode != "awac" and t_boost is not None:
        t_b, t_off = t_boost, t_end
    elif mode == "base":
        t_b = T_S + t_fall + T0_PS * 1e-12
        t_off = t_b + 20e-12 + TNBL_PS * 1e-12
    elif mode == "base_iw":                       # same NBL pulse, but at the END of the (AWAC-length) window
        t_off = T_S + t_win
        t_b = max(t_off - 20e-12 - TNBL_PS * 1e-12, T_S + t_fall + T0_PS * 1e-12)
    else:
        t_off = T_S + t_win
    tstop = t_off + 50e-12 + T_REST
    e = 20e-12

    def pwl(*pts):
        return "PWL(" + " ".join(f"{t:.5g} {x:.5g}" for t, x in pts) + ")"
    b = [header(corner), f"Vdd vdd 0 {v}", f"Vddp vddp 0 {v}", "Vrwl rwl 0 0", f"Vrbl rbl 0 {v}",
         f"Vqv qv 0 {v}", "Vqz qz 0 0"]
    if idle:
        b += ["Vwl wl 0 0", "Vpreb preb 0 0", "Vwen wen 0 0", f"Vwenb wenb 0 {v}"]
    else:
        b += [f"Vwl wl 0 {pwl((0, 0), (T_S, 0), (T_S + e, v), (t_off, v), (t_off + e, 0))}",
              f"Vpreb preb 0 {pwl((0, 0), (T_S - 50e-12, 0), (T_S - 30e-12, v), (t_off + 50e-12, v), (t_off + 70e-12, 0))}",
              f"Vwen wen 0 {pwl((0, 0), (T_S, 0), (T_S + e, v), (t_off, v), (t_off + e, 0))}",
              f"Vwenb wenb 0 {pwl((0, v), (T_S, v), (T_S + e, 0), (t_off, 0), (t_off + e, v))}"]
    b += sc.full_cell("8T", {k: nm(x) for k, x in CELL8.items()})
    b += [f"Cbl bl 0 {cbl:.5g}", f"Cblb blb 0 {cbl:.5g}",
          # 127 unselected cells, worst data pattern: BL side stores 1 (leaks into the low BL), BLB side stores 0
          mosx("ubl", "bl", "0", "qv", "0", "n", (126 if victim is not None else 127) * ax),
          mosx("ublb", "blb", "0", "qz", "0", "n", (126 if victim is not None else 127) * ax),
          mosx("prea", "bl", "preb", "vddp", "vddp", "p", W["pre"]), mosx("preb", "blb", "preb", "vddp", "vddp", "p", W["pre"]),
          mosx("drv0", "bl", "wen", "nvss", "0", "n", W["drv"]),                 # '0'-side driver, source = NVSS
          f"C0 nvss bx {c0:.5g}", mosx("n0", "nvss", "clmp", "nsrc", "0", "n", W["n0"]), f"Vnsrc nsrc 0 {v_src:.6g}"]
    b += inv("bst", "bdl" if mode == "awac" else "bin", "bx", wn=W["bn"] * k_bst, wp=W["bp"] * k_bst)   # boost inverter: input high -> bx falls
    if mode != "awac":
        b += [mosx("drv1", "blb", "wenb", "vddp", "vddp", "p", W["drv"])]         # '1' side strongly driven
        if idle:
            b += ["Vbin bin 0 0", f"Vclmp clmp 0 {v}"]
        else:
            tb2 = t_b + e
            b += [f"Vbin bin 0 {pwl((0, 0), (t_b, 0), (tb2, v), (t_off, v), (t_off + e, 0))}",
                  f"Vclmp clmp 0 {pwl((0, v), (t_b - 10e-12, v), (t_b, 0), (t_off + e, 0), (t_off + 2 * e, v))}"]
    else:
        b += [mosx("n3", "vddp", "wen", "blb", "0", "n", W["pas"])]              # '1' side via N3 from DW = VDD (weak)
        # Write-Failed Detect: Muller C-element on (BL, BLB), VTL, X = 1 only when both are low
        b += [mosx("mcp1", "cx1", "bl", "vddp", "vddp", "p", W["mcep"], "VTL"),
              mosx("mcp2", "x", "blb", "cx1", "vddp", "p", W["mcep"], "VTL"),
              mosx("mcn1", "x", "bl", "cx2", "0", "n", W["mcen"], "VTL"),
              mosx("mcn2", "cx2", "blb", "0", "0", "n", W["mcen"], "VTL")]
        b += inv("kf", "x", "xb")                                                # keeper: X -> XB -> X (weak)
        b += [mosx("kbp", "x", "xb", "vddp", "vddp", "p", W["keep"], None, L_KEEP),
              mosx("kbn", "x", "xb", "0", "0", "n", W["keep"], None, L_KEEP)]
        b += nand2("ga", "x", "wen", "nab")                                      # ASSIST = X AND window
        b += inv("gi", "nab", "bin")
        b += inv("gc", "bin", "clmp")                                            # clamp N0 off while ASSIST
        b += inv("d1", "bin", "bd1") + inv("d2", "bd1", "bdl")                   # boost fires after the clamp is off
        b += [mosx("src", "blb", "nab", "vddp", "vddp", "p", W["src"])]          # Self-Recovery of the '1' side
    if victim is not None:
        b += victim_cell(victim)
    b += [f".ic v(q)={v} v(qb)=0 v(bl)={v} v(blb)={v} v(nvss)={v_src:.6g}" + (" v(x)=0" if mode == "awac" else "")
          + (f" v(vq)={v} v(vqb)=0" if victim is not None else "")]
    return "\n".join(b), tstop, t_off


PERIPH_PREFIX = ("Mprea", "Mpreb", "Mdrv", "Mn0", "Mbst", "Mn3", "Mmc", "Mkf", "Mkb", "Mga", "Mgi", "Mgc", "Msrc", "Md1", "Md2")


def count_t(mode):
    body, _, _ = column(mode, "tt", 40e-15, t_win=2e-9, t_fall=0.5e-9)
    return sum(1 for ln in body.splitlines() if ln.startswith(PERIPH_PREFIX))


def simulate(mode, corner, cbl, t_win=None, t_fall=None, tag="s", **kw):
    body, tstop, t_off = column(mode, corner, cbl, t_win, t_fall, **kw)
    vic = kw.get("victim") is not None
    vec = (["v(q)", "v(qb)", "v(bl)", "v(blb)", "v(nvss)", "i(Vdd)", "i(Vddp)"] + (["v(bin)"] if mode == "awac" else [])
           + (["v(vq)", "v(vqb)"] if vic else []))
    t, ys = sc.run_ngspice(tag, body, f"tran 2p {tstop:.5g} 0 {('5p' if tstop < 8e-9 else '20p')}", vec)
    q, qb, bl, blb, nvss, idd, iddp = ys[:7]
    ok = bool(qb[-1] > q[-1])
    e = -VDD * float(TRAPZ(idd + iddp, t))

    def cross(y, lvl, rising, t_from=0.0):
        m = t >= t_from
        tt, yy = t[m], y[m]
        idx = np.where(yy >= lvl)[0] if rising else np.where(yy <= lvl)[0]
        return float(tt[idx[0]]) if len(idx) else None
    r = dict(ok=ok, energy=e, t_off=t_off, t_flip=cross(q, VDD / 2, False, T_S), bl_min=float(bl.min()),
             nvss_min=float(nvss.min()), blb_min=float(blb[(t > T_S) & (t < t_off)].min()))
    if vic:
        r["victim_ok"] = bool(ys[-2][-1] > ys[-1][-1])                     # victim still holds Q = 1
    if mode == "awac":
        td = cross(ys[7], VDD / 2, True, T_S)
        r.update(fired=td is not None, t_detect=(td - T_S) if td is not None else None)
    else:
        r.update(fired=True, t_detect=None)
    return r


def idle_leak(mode, corner, cbl, tag):
    body, _, _ = column(mode, corner, cbl, t_win=2e-9, t_fall=0.5e-9, idle=True)
    body = body.replace(".ic ", ".nodeset ").replace("Vqz qz 0 0", f"Vqz qz 0 {VDD}")   # periphery only
    t, (ip,) = sc.run_ngspice(tag, body, "op", ["i(Vddp)"])
    return VDD * abs(float(ip[0]))


# ===================================================================================== helpers
def setup(T, c0_scale=None, chosen=None):
    """Temperature, work dir; chosen = the real write path from write_path.py (driver width, NBL pulse, C0)."""
    global C0_SCALE, TNBL_PS, VDD
    ch = chosen or CHOSEN
    if ch:
        VDD = ch["vdd"]
        W["drv"] = ch["wd_um"] * 1000
        TNBL_PS = ch["tn_ps"]
        C0_SCALE = ch["c0_fF"] * 1e-15 / c0_for(C_BL_REF)
    if c0_scale is not None:
        C0_SCALE = c0_scale
    ma.setup("c8rw", VDD, nbl=NBL * 1e3)
    sc.TEMP = T
    sc.WORKDIR = os.path.join("runs_awac", f"w{os.getpid()}")
    sc.KEEP_FILES = False
    ma.ensure_sign()


def c_bl():
    """C_BL and timing of the 0.45 V macro row (the bitline capacitance does not depend on VDD)."""
    for r in csv.DictReader(open("macro_results.csv")):
        if r["design"] == "8T-RW final" and r["rows"] == str(ROWS) and abs(float(r["vdd"]) - 0.45) < 1e-6:
            return float(r["C_BL_fF"]) * 1e-15, r
    raise SystemExit("no '8T-RW final' row in macro_results.csv")


def sigmas():
    s = ma.sig_dict("c8rw", AVT)
    for d in MCE_DEV:
        w = W["mcep"] if d.startswith("mcp") else W["mcen"]
        s[d] = AVT * 1e-3 / math.sqrt((w * 1e-3) * (sc.L * 1e6))
    return s


DIMS = list(mm.CORE) + MCE_DEV


def mpp(kind, T, quick):
    """Most probable failure point (cell devices) for 'base write fails at NBL 110 mV' (transient, mc_disturb_tr.py
    waveform) or 'cannot be written at 0 V at all' (static write margin < 0: the cells AWAC must catch)."""
    if kind == "write":
        qfn, _ = dtr.threshold_fn("write_tr", VDD, T0_PS, TNBL_PS)
        lvl = NBL
    else:
        qfn, _ = dtr.threshold_fn("write_dc", VDD, 0, 0)                     # cannot be written at 0 V at all (static)
        lvl = 0.0
    sig = ma.sig_dict("c8rw", AVT)
    mm.g_event = lambda ev, dv: (lambda q: None if q is None else lvl - q)(qfn(dv))
    if quick:
        mm.HLRF_ITERS = 2
    z, g0, it, note = mm.hlrf("write", sig)
    return [float(x) for x in z], note


# ===================================================================================== tasks
def nominal_task(spec):
    T = spec["T"]
    setup(T, chosen=spec["chosen"])
    cbl = spec["cbl"]
    wp = spec["wp_nom"]                          # write_path.py nominal of the chosen design point at this temperature
    out = dict(t_fall=wp["t_fall"], c_c=wp["c_c"], c0_scale=C0_SCALE)
    try:
        sc.DVT.clear()
        r = simulate("base", "sf", cbl, t_fall=wp["t_fall"], tag="c0")
        out.update(nvss_sf_typ=r["nvss_min"], bl_sf_typ=r["bl_min"])
        # weak cell = the 'cannot be written at 0 V' point pushed further out until AWAC fires (long window)
        sig = sigmas()
        t_det, scale, weak = None, None, {}
        for scale in (1.1, 1.3, 1.6, 2.0):
            zn = np.array(spec["z_need"]) * scale
            weak = {d: zn[i] * sig[d] for i, d in enumerate(mm.CORE)}
            sc.DVT.clear(); sc.DVT.update(weak)
            r = simulate("awac", "sf", cbl, t_win=60e-9, tag="cal")
            sc.DVT.clear()
            if r["t_detect"]:
                t_det = r["t_detect"]
                break
        out["weak_scale"] = scale
        if t_det is None:
            t_det = 40e-9
        t_win = spec.get("t_win") or max(1.5e-9, 1.6 * t_det + 0.5e-9)
        out.update(t_detect_weak_cal=t_det, t_win=t_win)
        for corner in ("tt", "sf", "ff"):
            for label, dv in (("typical", {}), ("weak", weak)):
                sc.DVT.clear(); sc.DVT.update(dv)
                rb = simulate("base", corner, cbl, t_fall=wp["t_fall"], tag="nb")
                ri = simulate("base_iw", corner, cbl, t_fall=wp["t_fall"], t_win=t_win, tag="ni")
                ra = simulate("awac", corner, cbl, t_win=t_win, tag="na")
                out[f"{corner}|{label}"] = dict(base=rb, base_iw=ri, awac=ra)
        sc.DVT.clear()
        for corner in ("tt", "ff"):
            out[f"leak|{corner}"] = dict(base=idle_leak("base", corner, cbl, "lb"), awac=idle_leak("awac", corner, cbl, "la"))
        return spec, out, None
    except Exception as e:
        return spec, None, repr(e)


def is_task(spec):
    """One importance-sampling batch: indicator of failure (or of AWAC firing) for each sample.
    Proposal = equal mixture of N(s_k, I) over spec['shifts']; the zero shift is always one of them (defensive: the
    weight is bounded, and events that are not rare, like AWAC firing at 85 C, are estimated like plain Monte Carlo)."""
    T = spec["T"]
    setup(T, spec["c0_scale"], spec["chosen"])
    try:
        sig = sigmas()
        shifts = [np.array(list(s_) + [0.0] * (len(DIMS) - len(s_))) for s_ in spec["shifts"]]
        rng = np.random.default_rng([SEED, T, {"base": 1, "awac": 2, "need": 3, "base_iw": 4}[spec["ev"]],
                                     spec["batch"], spec.get("stage", 0)])
        eps = rng.standard_normal((spec["n"], len(DIMS)))
        rows = []
        for k in range(spec["n"]):
            z = shifts[k % len(shifts)] + eps[k]
            w = 1.0 / float(np.mean([math.exp(float(z @ s_) - 0.5 * float(s_ @ s_)) for s_ in shifts]))
            sc.DVT.clear(); sc.DVT.update({d: z[i] * sig[d] for i, d in enumerate(DIMS)})
            try:
                if spec["ev"] in ("base", "base_iw"):
                    r = simulate(spec["ev"], "sf", spec["cbl"], t_fall=spec["t_fall"], t_win=spec["t_win"], tag="ib")
                    ind = 0 if r["ok"] else 1
                else:
                    r = simulate("awac", "sf", spec["cbl"], t_win=spec["t_win"], tag="ia")
                    ind = (1 if r["fired"] else 0) if spec["ev"] == "need" else (0 if r["ok"] else 1)
                row = dict(w=w, ind=ind, t_detect=r.get("t_detect"), fired=r.get("fired"))
            except Exception:
                row = dict(w=w, ind=1, err=True)
            if spec.get("stage", 0) == 0:
                row["z"] = [round(float(x), 4) for x in z]
            rows.append(row)
        sc.DVT.clear()
        return spec, rows, None
    except Exception as e:
        return spec, None, repr(e)


def adapt_shifts(rows, fallback, k=3):
    """Shifts for the main stage: the k most likely failing pilot samples (smallest |z|, mutually > 1 apart)."""
    fails = sorted((np.array(r["z"]) for r in rows if r["ind"] and "z" in r and not r.get("err")), key=lambda z: float(z @ z))
    out = []
    for z in fails:
        if float(np.linalg.norm(z)) < 0.5:
            continue                                  # the zero shift is already in the mixture
        if all(float(np.linalg.norm(z - o)) > 1.0 for o in out):
            out.append(z)
        if len(out) == k:
            break
    return [list(map(float, z)) for z in out] or fallback


def is_stats(rows):
    w = np.array([r["w"] for r in rows]); f = np.array([r["ind"] for r in rows], float)
    v = w * f
    p = float(v.mean())
    se = float(v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else float("nan")
    ess = float(v.sum() ** 2 / (v ** 2).sum()) if v.sum() > 0 else 0.0
    return dict(p=p, se=se, ess=ess, hits=int(f.sum()), n=len(rows), errors=sum(1 for r in rows if r.get("err")))


def sig_eq(p):
    return -ND.inv_cdf(min(max(p, 1e-300), 1 - 1e-16))


def y128(p):
    return math.exp(BITS * math.log1p(-min(p, 0.999999)))


# ===================================================================================== driver
def run_pool(fn, specs, jobs):
    if jobs > 1 and len(specs) > 1:
        with mp.Pool(min(jobs, len(specs))) as pool:
            return list(pool.imap_unordered(fn, specs))
    return [fn(s) for s in specs]


def wquant(pairs, q):
    """weighted quantile of [(w, x)]"""
    if not pairs:
        return None
    pairs = sorted(pairs, key=lambda p: p[1])
    w = np.array([p[0] for p in pairs]); c = np.cumsum(w) / w.sum()
    return pairs[min(int(np.searchsorted(c, q)), len(pairs) - 1)][1]


def main():
    global OUT, CHOSEN, C_BL_REF
    ap = argparse.ArgumentParser()
    ap.add_argument("--vdd", type=float, default=0.45)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--n-is", type=int, default=N_IS, help="samples of the AWAC-firing estimate")
    ap.add_argument("--n-thr", type=int, default=500, help="samples of each threshold importance sampling")
    ap.add_argument("--t-win", type=float, default=None, help="AWAC write window in ns (default: from the weak-cell detection)")
    ap.add_argument("--summary-only", action="store_true")
    a = ap.parse_args()
    import write_path as wpath
    vt = f"v{int(round(a.vdd * 1000))}"
    wdir = "write_path_quick" if a.quick else wpath.OUT
    try:
        CHOSEN = json.load(open(os.path.join(wdir, f"chosen_{vt}.json")))
        WPN = json.load(open(os.path.join(wdir, f"nominal_{vt}.json")))
    except FileNotFoundError:
        sys.exit(f"run write_path.py{' --quick' if a.quick else ''} --vdd {a.vdd} first: it sizes the real write path "
                 f"({wdir}/chosen_{vt}.json) that this comparison uses as the 'NBL always' baseline")
    if a.quick:
        OUT = "awac_quick"
        mm.HLRF_ITERS = 2
        wpath.BIS = 10
    OUT = OUT + ("" if vt == "v450" else "_" + vt)
    os.makedirs(os.path.join(OUT, "is"), exist_ok=True)
    temps = [27] if a.quick else TEMPS
    n_is = 60 if a.quick else a.n_is
    n_thr = 16 if a.quick else a.n_thr
    cbl, mrow = c_bl()
    C_BL_REF = cbl
    c0s = CHOSEN["c0_fF"] * 1e-15 / c0_for(cbl)
    st_path = os.path.join(OUT, "state.json")
    S = json.load(open(st_path)) if os.path.exists(st_path) else {}
    if S.get("version") != STATE_VERSION or S.get("chosen") != CHOSEN:
        if S:
            os.replace(st_path, os.path.join(OUT, f"state_v{S.get('version', 1)}_old.json"))
            print(f"older results moved to {OUT}/state_v{S.get('version', 1)}_old.json (model or baseline changed)")
        S = {"version": STATE_VERSION, "chosen": CHOSEN}
    save = lambda: json.dump(S, open(st_path, "w"), indent=1)
    t0 = time.time()
    wkey = lambda T: f"T{T}_wd{CHOSEN['wd_um']:g}_tn{CHOSEN['tn_ps']}"
    print(f"PDK = {sc.PDK_DIR}, VDD {CHOSEN['vdd']} V, C_BL {cbl*1e15:.1f} fF, baseline write path (write_path.py): driver "
          f"{CHOSEN['wd_um']:g} um, NBL pulse {CHOSEN['tn_ps']} ps, C0 {CHOSEN['c0_fF']:.1f} fF, jobs {a.jobs}", flush=True)
    if not a.summary_only:
        # 1) the 'cannot be written at 0 V' point (static): weak-cell calibration and AWAC-firing proposals
        specs = [T for T in temps if f"mpp|need|{T}" not in S]
        if specs:
            print(f"most probable 'needs assist' points: {len(specs)} searches", flush=True)
            for spec, z, note, err in run_pool(_mpp_task, [dict(kind="need", T=T, quick=a.quick, chosen=CHOSEN) for T in specs], a.jobs):
                if err:
                    print("  ERROR", spec, err[:300]); continue
                S[f"mpp|need|{spec['T']}"] = dict(z=z, beta=float(np.linalg.norm(z)), note=note)
                print(f"  need {spec['T']} C: beta {np.linalg.norm(z):.2f}  {note}", flush=True)
            save()
        # 2) nominal characterisation
        specs = [dict(T=T, cbl=cbl, z_need=S[f"mpp|need|{T}"]["z"], t_win=(a.t_win * 1e-9 if a.t_win else None), chosen=CHOSEN,
                      wp_nom=WPN[wkey(T)]) for T in temps if f"nom|{T}" not in S and f"mpp|need|{T}" in S and wkey(T) in WPN]
        for spec, out, err in run_pool(nominal_task, specs, a.jobs):
            if err:
                print("  ERROR nominal", spec["T"], err[:300]); continue
            S[f"nom|{spec['T']}"] = out
            sv = out["sf|typical"]
            print(f"  nominal {spec['T']} C: BL {out['bl_sf_typ']*1e3:.0f} mV / NVSS {out['nvss_sf_typ']*1e3:.0f} mV at SF; weak-cell "
                  f"detection {out['t_detect_weak_cal']*1e9:.2f} ns -> AWAC window {out['t_win']*1e9:.2f} ns; SF typical writes: "
                  f"base {sv['base']['ok']}, same-window {sv['base_iw']['ok']}, AWAC {sv['awac']['ok']}", flush=True)
        save()
        # 3) share of writes that fire AWAC (frequent event: indicator sampling, pilot + main stage)
        nb = max(1, min(a.jobs, 6))
        for stage, tag in ((0, "pilot"), (1, "is")):
            specs = []
            for T in temps:
                if f"nom|{T}" not in S or f"is|need|{T}" in S or (stage == 0 and f"pilot|need|{T}" in S):
                    continue
                nomT = S[f"nom|{T}"]
                zero = [0.0] * len(DIMS)
                if stage == 0:
                    shifts, n = [zero, S[f"mpp|need|{T}"]["z"]], int(math.ceil(n_is / 3))
                else:
                    if f"pilot|need|{T}" not in S:
                        continue
                    shifts, n = [zero] + S[f"pilot|need|{T}"]["next"], n_is
                per = int(math.ceil(n / nb))
                specs += [dict(T=T, ev="need", batch=bi, n=per, shifts=shifts, cbl=cbl, stage=stage, c0_scale=c0s, chosen=CHOSEN,
                               t_fall=nomT["t_fall"], t_win=nomT["t_win"], key=f"{tag}|need|{T}") for bi in range(nb)]
            if not specs:
                continue
            print(f"AWAC firing rate, {'pilot' if stage == 0 else 'main stage'}: {len(specs)} batches", flush=True)
            acc = {}
            for spec, rows, err in run_pool(is_task, specs, a.jobs):
                if err:
                    print("  ERROR IS", spec["key"], err[:300]); continue
                acc.setdefault(spec["key"], []).extend(rows)
            for k, rows in acc.items():
                st = is_stats(rows)
                if stage == 0:
                    S[k] = dict(stats=st, next=adapt_shifts(rows, [S[f"mpp|need|{int(k.split('|')[2])}"]["z"]]))
                else:
                    S[k] = dict(stats=st, fired=[(r["w"], r["t_detect"]) for r in rows if r.get("fired") and r.get("t_detect")][:3000])
                print(f"  {k:16s} P = {st['p']:.3e}  ESS {st['ess']:.0f}  hits {st['hits']}/{st['n']}", flush=True)
            save()
        # 4) threshold importance sampling on the real column (write_path.py method; level = boost capacitor)
        specs = []
        for T in temps:
            nomT, wpn = S.get(f"nom|{T}"), WPN.get(wkey(T))
            if not nomT or not wpn or f"is|need|{T}" not in S:
                continue
            t_win = nomT["t_win"]
            fired = S[f"is|need|{T}"].get("fired") or []
            t_det = wquant(fired, 0.5) or nomT["t_detect_weak_cal"]
            S[f"t_det_med|{T}"] = t_det
            common = dict(vdd=CHOSEN["vdd"], T=T, wd=CHOSEN["wd_um"], tn=CHOSEN["tn_ps"], cbl=cbl, c_c=wpn["c_c"],
                          c_centre=CHOSEN["c0_fF"],
                          t_fall=wpn["t_fall"], t_win=t_win, n=n_thr, seed=1)
            jobs_ = [("base_iw_write", dict(event="write", mode="base", dims="core", c_lo=-2 * wpn["c_c"], c_hi=4 * wpn["c_c"],
                                             t_boost=max(T_S + t_win - 20e-12 - CHOSEN["tn_ps"] * 1e-12, wpn["t_boost"]),
                                             t_end=T_S + t_win)),
                     ("awac_write", dict(event="write", mode="awac", dims="all", c_lo=-2 * wpn["c_c"], c_hi=4 * wpn["c_c"],
                                         t_boost=None, t_end=None)),
                     # unselected cell while AWAC assists: boost ~30 ps after detection (median), NBL until the window ends
                     ("awac_dist", dict(event="dist", mode="base", dims="core", c_lo=0.0, c_hi=12 * wpn["c_c"],
                                        t_boost=T_S + t_det + 30e-12, t_end=T_S + t_win))]
            for name, extra in jobs_:
                f = os.path.join(OUT, "is", f"{vt}_T{T}_{name}_n{n_thr}.json")
                if not os.path.exists(f):
                    specs.append(dict(common, **extra, key=f"T{T}_{name}", file=f))
        save()
        if specs:
            print(f"threshold importance sampling: {len(specs)} runs of {n_thr} samples (+ MPP search)", flush=True)
            for spec, res, err in run_pool(wpath.is_task, specs, a.jobs):
                if err:
                    print("  ERROR", spec["key"], err[:300]); continue
                p, ess = wpath.p_of(res, CHOSEN["c0_fF"])
                print(f"  {spec['key']:20s} beta {res['beta']:.2f}  P at C0 {CHOSEN['c0_fF']:.1f} fF = {p:.2e} (ESS {ess:.0f})  "
                      f"{res['seconds']/60:.1f} min  {res['note']}", flush=True)
    summarize(S, temps, cbl, mrow, vt, n_thr, wdir)
    print(f"({time.time()-t0:.0f} s)")


def _mpp_task(spec):
    try:
        setup(spec["T"], chosen=spec.get("chosen"))
        z, note = mpp(spec["kind"], spec["T"], spec["quick"])
        return spec, z, note, None
    except Exception as e:
        return spec, None, None, repr(e)


# ===================================================================================== summary
def p_hold(T, vt):
    try:
        return json.load(open(os.path.join("disturb_tr_out", f"{vt}_T{T}_hold_n500.json")))["p"]
    except Exception:
        return None


def summarize(S, temps, cbl, mrow, vt="v450", n_thr=500, wdir="write_path_out"):
    import write_path as wpath
    ch = S.get("chosen") or CHOSEN
    c0 = ch["c0_fF"]
    L = []
    nt_b, nt_a = count_t("base"), count_t("awac")
    DES = ("base", "base_iw", "awac")
    HDR = ("NBL always", "NBL, same window", "AWAC")
    L.append(f"\n=== 8T row-wide column at {ch['vdd']} V: NBL always (chosen design, real write path) vs AWAC (Qiu et al., TCAS-I 2026) ===")
    L.append(f"Write path of all three (write_path.py): driver {ch['wd_um']:g} um, C0 {c0:.1f} fF, NBL pulse {ch['tn_ps']} ps"
             f" ({'passes' if ch.get('passes_27C') else 'does NOT pass'} at 27 C on its own). C_BL {cbl*1e15:.1f} fF, A_VT {AVT} mV*um.")
    L.append("'NBL, same window' = the same NBL pulse at the end of a write window as long as AWAC's (control).")
    rows = []
    wn = lambda T: f"T{T}_wd{ch['wd_um']:g}_tn{ch['tn_ps']}"

    def ld(path):
        return json.load(open(path)) if os.path.exists(path) else None
    for T in temps:
        nom = S.get(f"nom|{T}")
        if not nom:
            continue
        ph = p_hold(T, vt)
        nb = wpath.OUT if not wdir else wdir
        g1 = sorted(glob.glob(os.path.join(nb, "is", f"{vt}_{wn(T)}_write_n*.json")))
        g2 = sorted(glob.glob(os.path.join(nb, "is", f"{vt}_{wn(T)}_dist_n*.json")))
        r_bw = ld(g1[-1]) if g1 else None
        r_bd = ld(g2[-1]) if g2 else None
        r_iw = ld(os.path.join(OUT, "is", f"{vt}_T{T}_base_iw_write_n{n_thr}.json"))
        r_aw = ld(os.path.join(OUT, "is", f"{vt}_T{T}_awac_write_n{n_thr}.json"))
        r_ad = ld(os.path.join(OUT, "is", f"{vt}_T{T}_awac_dist_n{n_thr}.json"))
        pe = lambda r: wpath.p_of(r, c0) if r else (None, 0)
        (pw_b, ew_b), (pd_b, ed_b) = pe(r_bw), pe(r_bd)
        (pw_i, ew_i) = pe(r_iw)
        (pw_a, ew_a), (pd_a1, ed_a) = pe(r_aw), pe(r_ad)
        need = S.get(f"is|need|{T}")
        pn = need["stats"]["p"] if need else None
        ess_n = need["stats"]["ess"] if need else 0
        f_col = 1 - (1 - min(pn, 1.0)) ** (ROWS - 1) if pn is not None else None
        t_det = S.get(f"t_det_med|{T}")
        pw = dict(base=pw_b, base_iw=pw_i, awac=pw_a)
        ew = dict(base=ew_b, base_iw=ew_i, awac=ew_a)
        pd = dict(base=pd_b, base_iw=pd_b, awac=(pd_a1 * f_col) if None not in (pd_a1, f_col) else None)
        ed = dict(base=ed_b, base_iw=ed_b, awac=ed_a)
        pc = {d: (2 * ph + 2 * pw[d] + pd[d]) if None not in (ph, pw[d], pd[d]) else None for d in DES}
        expo = (nom["t_win"] - t_det) * 1e12 if t_det else None
        rows.append(dict(T=T, pw=pw, ew=ew, pd=pd, ed=ed, pc=pc, pn=pn, ess_n=ess_n, f_col=f_col, ph=ph, t_det=t_det,
                         expo_ps=expo, nom=nom))
        L.append(f"\n-- {T} C --")
        L.append(f" bitline at SF (typical cell): {nom['bl_sf_typ']*1e3:.0f} mV (NVSS {nom['nvss_sf_typ']*1e3:.0f} mV); write window: base "
                 f"{(nom['tt|typical']['base']['t_off']-T_S)*1e9:.2f} ns, same-window and AWAC {nom['t_win']*1e9:.2f} ns"
                 f" (weak-cell detection {nom['t_detect_weak_cal']*1e9:.2f} ns, median detection {(t_det or 0)*1e9:.2f} ns)")
        for c in ("tt", "sf", "ff"):
            for lab in ("typical", "weak"):
                x = nom[f"{c}|{lab}"]
                aw = x["awac"]
                late = aw["fired"] and aw["t_flip"] is not None and aw["t_detect"] is not None and aw["t_flip"] - T_S < aw["t_detect"]
                L.append(f"  {c.upper()} {lab:7s}: base ok={x['base']['ok']!s:5} BL {x['base']['bl_min']*1e3:6.1f} mV E {x['base']['energy']*1e15:5.1f} fJ"
                         f" | same-win ok={x['base_iw']['ok']!s:5}"
                         f" | AWAC ok={aw['ok']!s:5} fired={aw['fired']!s:5} E {aw['energy']*1e15:5.1f} fJ"
                         f" t_det {('%.2f ns' % (aw['t_detect']*1e9)) if aw['t_detect'] else '   -   '}"
                         + ("  <- fired AFTER the cell had flipped (bitline leakage)" if late else ""))
        L.append(f"  periphery leakage per column: TT base {nom['leak|tt']['base']*1e9:.2f} nW, AWAC {nom['leak|tt']['awac']*1e9:.2f} nW;"
                 f" FF base {nom['leak|ff']['base']*1e9:.2f} nW, AWAC {nom['leak|ff']['awac']*1e9:.2f} nW")
    L.append("\n--- COMPARISON (per 128 KB tile unless stated; * = ESS < 30, order of magnitude only) ---")
    L.append(f"{'metric':50s} {HDR[0]:>17s} {HDR[1]:>17s} {HDR[2]:>17s}")

    def fmt(x, f):
        if x is None:
            return "-"
        return f.format(x) if isinstance(x, (int, float)) else str(x)

    def line(name, xs, f="{:.3g}"):
        L.append(f"{name:50s} " + " ".join(f"{fmt(x, f):>17s}" for x in xs))

    def pe_(p, ess):
        return None if p is None else f"{p:.2e}" + ("*" if ess < 30 else "")
    for r in rows:
        T = r["T"]
        line(f"P_write per cell, {T} C", [pe_(r["pw"][d], r["ew"][d]) for d in DES], "{}")
        line(f"cell writes that fire the assist, {T} C", [1.0, 1.0, pe_(r["pn"], r["ess_n"])], "{}")
        line(f"columns that ever see NBL, {T} C", [1.0, 1.0, r["f_col"]], "{:.3f}")
        line(f"NBL time seen by unselected cells, {T} C (ps)", [ch["tn_ps"], ch["tn_ps"], r["expo_ps"]], "{:.0f}")
        line(f"P_disturb per cell, {T} C", [pe_(r["pd"][d], r["ed"][d]) for d in DES], "{}")
        line(f"P_cell, {T} C", [r["pc"][d] for d in DES], "{:.2e}")
        line(f"sigma / Y128, {T} C", [(f"{sig_eq(r['pc'][d]):.2f} / {100*y128(r['pc'][d]):.1f}%" if r["pc"][d] else None) for d in DES], "{}")
    if rows:
        nom = rows[0]["nom"]
        tt = nom["tt|typical"]
        wk = next((nom[f"{c}|weak"] for c in ("tt", "sf", "ff") if nom[f"{c}|weak"]["awac"]["fired"]), nom["sf|weak"])
        pn = min(rows[0]["pn"] or 0.0, 1.0)
        e = dict(base=tt["base"]["energy"], base_iw=tt["base_iw"]["energy"],
                 awac=(1 - pn) * tt["awac"]["energy"] + pn * wk["awac"]["energy"])
        line(f"write energy per column, TT {rows[0]['T']} C (fJ)", [e[d] * 1e15 for d in DES], "{:.1f}")
        line("  change vs NBL always (fJ per written bit)", [(e[d] - e["base"]) * 1e15 for d in DES], "{:+.2f}")
        win = dict(base=(tt["base"]["t_off"] - T_S) * 1e9, base_iw=nom["t_win"] * 1e9, awac=nom["t_win"] * 1e9)
        line("write window (ns)", [win[d] for d in DES], "{:.2f}")
        wc_b = float(mrow["t_cycle_write_ns"])
        wc = {d: wc_b - float(mrow["t_write_pulse_ns"]) + win[d] for d in DES}
        rc = float(mrow["t_cycle_ns"])
        line("write cycle of the macro (ns, 0.45 V periphery)", [wc[d] for d in DES], "{:.2f}")
        line("read cycle = tile clock (ns, unchanged)", [rc] * 3, "{:.2f}")
        extra = {d: max(0, math.ceil(wc[d] / rc) - 1) for d in DES}
        line("extra clock cycles per KV write", [extra[d] for d in DES], "{:d}")
        line("periphery transistors per column", [nt_b, nt_b, nt_a], "{:d}")
        da = (nt_a - nt_b) * UM2_PER_T * COLS_PER_TILE * 1e-6
        line("added area per tile vs NBL always (mm2)", [0.0, 0.0, da], "{:.4f}")
        try:
            wa = json.load(open(os.path.join(wdir, f"chosen_{vt}.json")))["row"]["area_tile_mm2"]
            wa = float(wa)
        except Exception:
            wa = 0.0
        line("tile area incl. real write path (mm2)", [float(mrow["area_mm2"]) + wa] * 2 + [float(mrow["area_mm2"]) + wa + da], "{:.4f}")
        for c, T in (("tt", 27), ("ff", 85)):
            if f"nom|{T}" in S:
                lk = S[f"nom|{T}"][f"leak|{c}"]
                line(f"periphery leakage per tile, {c.upper()} {T} C (uW)",
                     [lk["base"] * COLS_PER_TILE * 1e6] * 2 + [lk["awac"] * COLS_PER_TILE * 1e6], "{:.1f}")
        try:
            s8 = json.load(open(os.path.join("..", "cim_gpt2", "step8_results.json")))["results"]["0.45"]
            for c, T, corner in (("tt", 27, "27C TT"), ("ff", 85, "85C FF")):
                if f"nom|{T}" not in S:
                    continue
                r8 = s8[f"always-on|{corner}"]
                lk = S[f"nom|{T}"][f"leak|{c}"]
                d_leak = dict(base=0.0, base_iw=0.0, awac=144 * (lk["awac"] - lk["base"]) * COLS_PER_TILE * r8["lat"])
                d_wr = {d: 144 * 8 * ROWS * (e[d] - e["base"]) for d in DES}
                line(f"GPT-2 energy per token, {corner} (uJ, vs step 8)", [(r8["E_tot"] + d_leak[d] + d_wr[d]) * 1e6 for d in DES], "{:.2f}")
                line(f"  of which leakage / write change (uJ)", [f"{d_leak[d]*1e6:+.2f} / {d_wr[d]*1e6:+.4f}" for d in DES], "{}")
                line(f"tokens/s, {corner}", [1 / (r8["lat"] + 12 * extra[d] * rc * 1e-9) for d in DES], "{:.0f}")
        except Exception as ex:
            L.append(f"(step 8 effect skipped: {ex})")
    L.append("\nAll three columns use the same real write path (driver, C0, 127-cell bitline leakage). P_write and P_disturb:"
             " threshold importance sampling on the full column netlist (level = boost capacitor, read at the chosen C0),"
             " the 'NBL always' numbers come from write_path.py. AWAC disturb: an unselected cell on a column whose AWAC fired"
             " at the median detection time, NBL until the window ends, times the share of columns in which any of the other"
             " 127 cells fires. AWAC write includes the C-element mismatch. Hold unchanged (disturb_tr_out).")
    txt = "\n".join(L)
    print(txt)
    open(os.path.join(OUT, "summary.txt"), "w").write(txt + "\n")
    json.dump(dict(rows=rows, nt_base=nt_b, nt_awac=nt_a, chosen=ch, cbl=cbl, designs=DES, headers=HDR),
              open(os.path.join(OUT, "comparison.json"), "w"), indent=1, default=str)
    print(f"-> {OUT}/summary.txt")


if __name__ == "__main__":
    main()
