#!/usr/bin/env python3
"""
Recipe step 7 - array effects that one cell cannot show, measured with ngspice on FreePDK3D45 (VTG).
Needs sram_char.py in the same folder (it reuses its netlist helpers, PDK path and corner definitions).

    python3 array_char.py --quick          # ALWAYS first: ~100 simulations, checks that everything runs
    python3 array_char.py                  # full set, about 2,500 short DC/transient runs (a few minutes on the M2)
    python3 array_char.py --jobs 2         # same, 2 processes

Writes array_char.json (read by macro_model.py) and prints the tables.

CELLS     8T-RW 90/180/90 + 180/180 read stack (the yield-passing design)  and  6T 90/120/180 (baseline reference).
VDD/assist  0.40 V: NBL 90 mV | 0.45 V: NBL 70 mV | 0.50 V: NBL 80 mV  (8T read-wordline boost RB = 100 mV)
            1.00 V: no assist (CACTI anchor).  The 6T is unassisted everywhere.
TEMP      27 C and 85 C.     CORNERS  tt ss ff sf fs (SF = NMOS ss + PMOS ff, as in sram_char.py)

WHAT IS MEASURED (per cell, VDD, temperature; corner in brackets)
  caps   [tt]   effective switched capacitance per cell on each line, from the charge drawn by a 0->VDD ramp:
                bitline (access drain), read bitline (read-access drain), write wordline (2 access gates),
                read wordline (read-access gate). Diffusions get AD/PD of a contact shared with the mirrored
                neighbour (67.5 nm = poly-contact 35 + half contact 32.5), which sram_char.py does not set.
  iread  [all]  read current, nominal cell, and the WEAK cell: the two read-path devices shifted on a circle of
                radius Z_TAIL sigma (Pelgrom, A_VT 2.4 mV*um), the minimum over 7 angles = the ~5.6-sigma tail.
                8T: rda/rdb (RWL = VDD + RB, RBL = VDD).  6T: ax1/pd1 (WL = VDD, BL = VDD, Q = 0).
  bleak  [all]  bitline leakage of ONE unselected cell on a precharged bitline, worst data (8T: QB = 1 so the lower
                read device is on; 6T: Q = 0 on the BL side) and best data; plus the mismatch-averaged worst-data
                leakage (3x3 Gauss-Hermite over the two leaking devices) - a column sums many cells, so the mean counts.
  cleak  [all]  standby leakage power of one cell (WL = RWL = 0, BL = BLB = RBL = VDD), both stored states averaged.
  nbl    [tt,ff] column-disturb current of one unselected cell in a written column (WL = 0, BL = -NBL, BLB = VDD)
                (sram_char.measure_nbl_leak), 8T only.
  wtime  [sf]   cell write time at the NBL level (sram_char.measure_write_time, ideal driver, 20 ps WL ramp).
  fo4    [tt,ss] FO4 inverter delay (NMOS 180 nm, PMOS 360 nm), to scale CACTI's periphery delays.
  ioff   [tt,ff] off current per um of a VTG NMOS and PMOS at |Vds| = VDD, to scale CACTI's periphery leakage.
  ion    [ss]   on current per um: write-driver NMOS (gate VDD, source -NBL, drain at mid swing) and precharge PMOS.
NOT simulated: real WL pulse (recipe step 6), wire RC (taken from CACTI), sense-amplifier offset.
"""
import os, sys, math, json, argparse, time
os.environ.setdefault("OMP_NUM_THREADS", "1")   # ngspice OpenMP threads can oversubscribe the CPU when --jobs > 1
os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
import multiprocessing as mp
import numpy as np
import sram_char as sc

AVT = 2.4e-3 * 1e-6          # V*m  (2.4 mV*um, lecture slide)
Z_TAIL = 5.6                 # sigma of the weak-cell read current (per-cell target for 99 % yield of 128 KB)
DIFF_LEN = 0.0675e-6         # m, per-cell share of a shared drain contact region
POINTS = {0.40: dict(nbl=90, rb=100), 0.45: dict(nbl=70, rb=100), 0.50: dict(nbl=80, rb=100), 1.00: dict(nbl=0, rb=0)}
TEMPS = [27, 85]
CORNERS = ["tt", "ss", "ff", "sf", "fs"]
CELLS = {"8T-RW": ("8T", dict(sc.SIZE_SETS["8T-RW"])), "6T": ("6T", dict(pu=90e-9, ax=120e-9, pd=180e-9))}
GH3 = [(-math.sqrt(3), 1 / 6), (0.0, 2 / 3), (math.sqrt(3), 1 / 6)]   # probabilists' Gauss-Hermite, 3 points


def setup(cellname, vdd, temp):
    kind, sz = CELLS[cellname]
    sc.SIZES[kind] = dict(sz)
    sc.TEMP = temp
    p = POINTS[vdd]
    is8 = kind == "8T"
    sc.ASSIST.update(wl_ud_read=0.0, wl_ud_write=0.0, nbl=(p["nbl"] / 1e3 if is8 else 0.0),
                     rwl_boost=(p["rb"] / 1e3 if is8 else 0.0))
    sc.DVT.clear()
    return kind, sz


def sigma(w):
    return AVT / math.sqrt(w * sc.L)


def mos_ad(name, d, g, s, b, kind, w):
    """Device with drain/source diffusion of a shared contact (AD = W x 67.5 nm, PD = W + 135 nm)."""
    ad, pd = w * DIFF_LEN, w + 2 * DIFF_LEN
    return sc.mos(name, d, g, s, b, kind, w) + f" AD={ad:.4g} PD={pd:.4g} AS={ad:.4g} PS={pd:.4g}"


def ramp_charge(tag, corner, vdd, lines, src):
    """Charge drawn by source `src` (a PWL ramp 0 -> vdd) - returns C_eff = Q / vdd."""
    body = "\n".join([sc.header(corner)] + lines)
    t, (i,) = sc.run_ngspice(tag, body, "tran 2p 2.2n", [f"i({src})"])
    trap = getattr(np, "trapezoid", None) or np.trapz
    q = abs(trap(i, t))
    return q / vdd


def meas_caps(cellname, vdd, tag):
    kind, sz = CELLS[cellname]
    ramp = f"PWL(0 0 0.1n 0 1.1n {vdd})"
    out = {}
    # bitline: access drain on BL, gate off, storage node held at vdd/2
    out["c_bl"] = ramp_charge(tag + "_cbl", "tt", vdd,
                              [f"Vb bl 0 {ramp}", f"Vq q 0 {vdd/2}", mos_ad("ax1", "bl", "0", "q", "0", "n", sz["ax"])], "Vb")
    # write wordline: two access gates, both sides at 0 V (inversion when on)
    out["c_wl"] = ramp_charge(tag + "_cwl", "tt", vdd,
                              [f"Vw wl 0 {ramp}", mos_ad("ax1", "0", "wl", "0", "0", "n", sz["ax"]),
                               mos_ad("ax2", "0", "wl", "0", "0", "n", sz["ax"])], "Vw")
    if kind == "8T":
        out["c_rbl"] = ramp_charge(tag + "_crbl", "tt", vdd,
                                   [f"Vb rbl 0 {ramp}", "Vm rmid 0 0",
                                    mos_ad("rda", "rbl", "0", "rmid", "0", "n", sz["rda"])], "Vb")
        out["c_rwl"] = ramp_charge(tag + "_crwl", "tt", vdd,
                                   [f"Vw rwl 0 {ramp}", mos_ad("rda", "0", "rwl", "0", "0", "n", sz["rda"])], "Vw")
    return out


def iread_at(kind, corner, vdd, tag, shifts):
    """(read current, cell flipped?).  A flipped cell is a read-STABILITY failure (counted in the Monte Carlo), not a
       slow read, so it is excluded from the weak-current search."""
    sc.DVT.clear(); sc.DVT.update(shifts)
    try:
        q, qb, i, flip = sc.measure_read_op(kind, corner, vdd, tag)
        return i, flip
    finally:
        sc.DVT.clear()


def meas_iread(cellname, corner, vdd, tag):
    kind, sz = CELLS[cellname]
    devs = ("rda", "rdb") if kind == "8T" else ("ax1", "pd1")
    wmap = {"rda": sz.get("rda"), "rdb": sz.get("rdb"), "ax1": sz["ax"], "pd1": sz["pd"]}
    nom, flip0 = iread_at(kind, corner, vdd, tag + "_n", {})
    worst, worst_th, nflip = nom, None, 0
    for k, th in enumerate(np.linspace(0, math.pi / 2, 7)):
        sh = {devs[0]: Z_TAIL * sigma(wmap[devs[0]]) * math.cos(th), devs[1]: Z_TAIL * sigma(wmap[devs[1]]) * math.sin(th)}
        i, flip = iread_at(kind, corner, vdd, f"{tag}_w{k}", sh)
        if flip:
            nflip += 1
            continue
        if i < worst:
            worst, worst_th = i, float(th)
    return dict(nom=nom, nom_flipped=flip0, weak=worst, n_flipped=nflip,
                weak_angle_deg=(math.degrees(worst_th) if worst_th is not None else None))


def bl_leak_once(kind, corner, vdd, tag, worst, shifts=None):
    """Current drawn from the (precharged) bitline by one unselected cell."""
    sz = sc.SIZES[kind]
    sc.DVT.clear(); sc.DVT.update(shifts or {})
    try:
        b = [sc.header(corner), f"Vdd vdd 0 {vdd}", "Vwl wl 0 0", f"Vbl bl 0 {vdd}", f"Vblb blb 0 {vdd}"]
        b += sc.full_cell(kind, sz)
        if kind == "8T":
            b += ["Vrwl rwl 0 0", f"Vrbl rbl 0 {vdd}"]
            vec = ["v(q)", "v(qb)", "i(Vrbl)"]
            q0, qb0 = (0.0, vdd) if worst else (vdd, 0.0)      # QB = 1 turns the lower read device on
        else:
            vec = ["v(q)", "v(qb)", "i(Vbl)"]
            q0, qb0 = (0.0, vdd) if worst else (vdd, 0.0)      # Q = 0 on the BL side: full VDD across ax1
        b.append(f".nodeset v(q)={q0} v(qb)={qb0}")
        _, (q, qb, i) = sc.run_ngspice(tag, "\n".join(b), f"dc Vdd {vdd} {vdd} 1", vec)
        return abs(float(i[0]))
    finally:
        sc.DVT.clear()


def meas_bleak(cellname, corner, vdd, tag):
    kind, sz = CELLS[cellname]
    w = bl_leak_once(kind, corner, vdd, tag + "_w", True)
    bst = bl_leak_once(kind, corner, vdd, tag + "_b", False)
    devs = ("rda", "rdb") if kind == "8T" else ("ax1", "pd1")
    wmap = {"rda": sz.get("rda"), "rdb": sz.get("rdb"), "ax1": sz["ax"], "pd1": sz["pd"]}
    mean = 0.0
    for a, wa in GH3:
        for c, wc in GH3:
            sh = {devs[0]: a * sigma(wmap[devs[0]]), devs[1]: c * sigma(wmap[devs[1]])}
            mean += wa * wc * bl_leak_once(kind, corner, vdd, f"{tag}_gh", True, sh)
    return dict(worst=w, best=bst, worst_mean_mm=mean)


def meas_cleak(cellname, corner, vdd, tag):
    """Standby power of one cell = sum of V*I over every source (VDD and the precharged bitlines)."""
    kind, sz = CELLS[cellname]
    pw = []
    for st, (q0, qb0) in (("q1", (vdd, 0.0)), ("q0", (0.0, vdd))):
        b = [sc.header(corner), f"Vdd vdd 0 {vdd}", "Vwl wl 0 0", f"Vbl bl 0 {vdd}", f"Vblb blb 0 {vdd}"]
        b += sc.full_cell(kind, sz)
        vec = ["i(Vdd)", "i(Vbl)", "i(Vblb)"]
        if kind == "8T":
            b += ["Vrwl rwl 0 0", f"Vrbl rbl 0 {vdd}"]
            vec.append("i(Vrbl)")
        b.append(f".nodeset v(q)={q0} v(qb)={qb0}")
        _, cur = sc.run_ngspice(f"{tag}_{st}", "\n".join(b), f"dc Vdd {vdd} {vdd} 1", vec)
        pw.append(sum(-float(c[0]) * vdd for c in cur))     # ngspice: current INTO the + node is positive
    return dict(p_avg=float(np.mean(pw)), p_q1=pw[0], p_q0=pw[1])


def meas_fo4(corner, vdd, tag):
    """5-stage chain, every stage drives 4 copies of itself; delay of stage 3 (average of rise and fall)."""
    wn, wp = 180e-9, 360e-9
    b = [sc.header(corner), f"Vdd vdd 0 {vdd}", f"Vin n0 0 PULSE(0 {vdd} 0.2n 10p 10p 1.5n 3n)"]
    for k in range(5):
        a, y = f"n{k}", f"n{k+1}"
        b += [sc.mos(f"p{k}", y, a, "vdd", "vdd", "p", wp), sc.mos(f"n{k}", y, a, "0", "0", "n", wn)]
        for j in range(3):     # three extra loads (fanout 4)
            b += [sc.mos(f"lp{k}{j}", f"x{k}{j}", y, "vdd", "vdd", "p", wp), sc.mos(f"ln{k}{j}", f"x{k}{j}", y, "0", "0", "n", wn)]
    tstop = 6e-9 if vdd > 0.7 else 60e-9
    per = 3e-9 if vdd > 0.7 else 30e-9
    b[2] = f"Vin n0 0 PULSE(0 {vdd} 0.2n 10p 10p {per/2:.4g} {per:.4g})"
    t, (v2, v3) = sc.run_ngspice(tag, "\n".join(b), f"tran {per/3000:.4g} {tstop:.4g}", ["v(n2)", "v(n3)"])
    h = vdd / 2

    def crossings(v):
        s = np.sign(v - h)
        idx = np.where(s[:-1] * s[1:] < 0)[0]
        return [(t[i] + (t[i + 1] - t[i]) * (h - v[i]) / (v[i + 1] - v[i]), v[i + 1] > v[i]) for i in idx]
    c2, c3 = crossings(v2), crossings(v3)
    d = []
    for tc, rising in c2:
        nxt = [x for x in c3 if x[0] > tc and x[1] != rising]
        if nxt:
            d.append(nxt[0][0] - tc)
    if len(d) < 2:
        return float("nan")
    return float(np.mean(d[:2]))


def meas_ioff(corner, vdd, tag):
    w = 1e-6
    b = [sc.header(corner), f"Vdn dn 0 {vdd}", f"Vdp dp 0 0", f"Vs vdd 0 {vdd}",
         sc.mos("nn", "dn", "0", "0", "0", "n", w), sc.mos("pp", "dp", "vdd", "vdd", "vdd", "p", w)]
    _, (i_n, i_p) = sc.run_ngspice(tag, "\n".join(b), f"dc Vs {vdd} {vdd} 1", ["i(Vdn)", "i(Vdp)"])
    return dict(n=abs(float(i_n[0])) / (w * 1e6), p=abs(float(i_p[0])) / (w * 1e6))   # A/um


def meas_ion(corner, vdd, nbl, tag):
    w = 1e-6
    mid_n = (vdd - nbl) / 2                    # bitline half-way through its swing (VDD -> -NBL)
    b = [sc.header(corner), f"Vg g 0 {vdd}", f"Vs src 0 {-nbl}", f"Vd d 0 {mid_n}",
         sc.mos("wd", "d", "g", "src", "src", "n", w),
         f"Vdd vdd 0 {vdd}", f"Vdp dp 0 {vdd/2}", sc.mos("pre", "dp", "0", "vdd", "vdd", "p", w)]
    _, (i_n, i_p) = sc.run_ngspice(tag, "\n".join(b), f"dc Vdd {vdd} {vdd} 1", ["i(Vd)", "i(Vdp)"])
    return dict(wd_n=abs(float(i_n[0])) / (w * 1e6), pre_p=abs(float(i_p[0])) / (w * 1e6))   # A/um


def meas_wtime(cellname, vdd, tag):
    kind, sz = CELLS[cellname]
    x, oa, ob = sc.run_vtc(kind, "sf", vdd, False, tag + "_vtc", wl_v=sc.wl_write(vdd))
    vtrip = sc.vtrip_from_vtc(x, ob)
    t, note = sc.measure_write_time(kind, "sf", vdd, vtrip, tag + "_wt")
    return dict(t=t, note=note, vtrip=vtrip)


def meas_nbl(cellname, corner, vdd, tag):
    if sc.ASSIST["nbl"] <= 0:
        return None
    leak, droop, ok = sc.measure_nbl_leak(CELLS[cellname][0], corner, vdd, tag)
    return dict(leak=leak, droop=droop, state_ok=ok)


# ------------------------------------------------------------------------------------------------------------
def task(spec):
    cellname, vdd, temp, what, corner = spec
    sc.WORKDIR = os.path.join("runs_array", f"w{os.getpid()}")
    sc.KEEP_FILES = False
    setup(cellname, vdd, temp)
    tag = f"{cellname}_{int(vdd*1000)}_{temp}_{what}_{corner}".replace("-", "")
    try:
        if what == "caps":
            r = meas_caps(cellname, vdd, tag)
        elif what == "iread":
            r = meas_iread(cellname, corner, vdd, tag)
        elif what == "bleak":
            r = meas_bleak(cellname, corner, vdd, tag)
        elif what == "cleak":
            r = meas_cleak(cellname, corner, vdd, tag)
        elif what == "nbl":
            r = meas_nbl(cellname, corner, vdd, tag)
        elif what == "wtime":
            r = meas_wtime(cellname, vdd, tag)
        elif what == "fo4":
            r = meas_fo4(corner, vdd, tag)
        elif what == "ioff":
            r = meas_ioff(corner, vdd, tag)
        elif what == "ion":
            r = meas_ion(corner, vdd, POINTS[vdd]["nbl"] / 1e3, tag)
        else:
            raise ValueError(what)
    except Exception as e:
        r = dict(error=str(e))
    return spec, r


def build_specs(quick):
    vdds = [0.45, 1.00] if quick else list(POINTS)
    temps = [27] if quick else TEMPS
    corners = ["tt", "ff"] if quick else CORNERS
    specs = []
    for v in vdds:
        for T in temps:
            for cname in CELLS:
                if T == 27:
                    specs.append((cname, v, T, "caps", "tt"))
                for c in corners:
                    specs += [(cname, v, T, "iread", c), (cname, v, T, "bleak", c), (cname, v, T, "cleak", c)]
                if cname == "8T-RW" and POINTS[v]["nbl"] > 0:
                    specs += [(cname, v, T, "nbl", c) for c in ("tt", "ff")]
                specs.append((cname, v, T, "wtime", "sf"))
            for c in ("tt", "ss"):
                specs.append(("6T", v, T, "fo4", c))
            for c in ("tt", "ff"):
                specs.append(("6T", v, T, "ioff", c))
            specs.append(("6T", v, T, "ion", "ss"))
    return specs


def key(spec):
    cellname, vdd, temp, what, corner = spec
    if what in ("fo4", "ioff", "ion"):
        cellname = "-"
    return f"{cellname}|{vdd:.2f}|{temp}|{what}|{corner}"


def print_tables(R):
    def g(c, v, T, w, k, sub=None):
        x = R.get(f"{c}|{v:.2f}|{T}|{w}|{k}")
        if x is None or (isinstance(x, dict) and "error" in x):
            return float("nan")
        return x if sub is None else x.get(sub, float("nan"))
    vdds = sorted({float(k.split("|")[1]) for k in R})
    temps = sorted({int(k.split("|")[2]) for k in R})
    print("\n=== per-cell capacitances [fF] (TT, 27 C) ===")
    print(" cell    VDD   C_bl   C_wl   C_rbl  C_rwl")
    for c in CELLS:
        for v in vdds:
            x = R.get(f"{c}|{v:.2f}|27|caps|tt", {})
            print(f" {c:6s} {v:.2f} " + " ".join(f"{x.get(k, float('nan'))*1e15:6.3f}" for k in ("c_bl", "c_wl", "c_rbl", "c_rwl")))
    for T in temps:
        print(f"\n=== read current (nominal / weak {Z_TAIL} sigma) [uA] and bitline leakage per unselected cell [nA], {T} C ===")
        print(" cell    VDD  corner  Iread_nom  Iread_weak  leak_worst  leak_best  leak_worst_mean(mm)  ratio weak/leak_mean")
        for c in CELLS:
            for v in vdds:
                for k in CORNERS:
                    a = g(c, v, T, "iread", k, "nom"); b = g(c, v, T, "iread", k, "weak")
                    lw = g(c, v, T, "bleak", k, "worst"); lb = g(c, v, T, "bleak", k, "best"); lm = g(c, v, T, "bleak", k, "worst_mean_mm")
                    if math.isnan(a):
                        continue
                    print(f" {c:6s} {v:.2f}  {k:4s} {a*1e6:10.4f} {b*1e6:11.5f} {lw*1e9:11.4f} {lb*1e9:10.4f} {lm*1e9:15.4f} {b/lm if lm else float('nan'):16.1f}")
        print(f"\n=== cell standby leakage [nW/cell] and write time [ns], {T} C ===")
        for c in CELLS:
            for v in vdds:
                lk = " ".join(f"{k}:{g(c, v, T, 'cleak', k, 'p_avg')*1e9:8.3f}" for k in CORNERS)
                wt = g(c, v, T, "wtime", "sf", "t")
                print(f" {c:6s} {v:.2f}  {lk}   t_write(SF) {wt*1e9:7.3f}")
        print(f"\n=== NBL column disturb per unselected cell [nA], {T} C ===")
        for v in vdds:
            print(f" 8T-RW {v:.2f}  " + "  ".join(f"{k}: {g('8T-RW', v, T, 'nbl', k, 'leak')*1e9:7.3f} (droop {g('8T-RW', v, T, 'nbl', k, 'droop')*1e3:5.2f} mV)" for k in ("tt", "ff")))
        print(f"\n=== devices, {T} C: FO4 [ps], Ioff [nA/um], Ion [uA/um] ===")
        for v in vdds:
            print(f" {v:.2f}  FO4 tt {g('-', v, T, 'fo4', 'tt')*1e12:8.2f}  ss {g('-', v, T, 'fo4', 'ss')*1e12:8.2f}   "
                  f"Ioff tt n/p {g('-', v, T, 'ioff', 'tt', 'n')*1e9:7.3f}/{g('-', v, T, 'ioff', 'tt', 'p')*1e9:7.3f}  "
                  f"ff n/p {g('-', v, T, 'ioff', 'ff', 'n')*1e9:7.3f}/{g('-', v, T, 'ioff', 'ff', 'p')*1e9:7.3f}   "
                  f"Ion(ss) wd {g('-', v, T, 'ion', 'ss', 'wd_n')*1e6:8.2f} pre {g('-', v, T, 'ion', 'ss', 'pre_p')*1e6:8.2f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--out", default="array_char.json")
    ap.add_argument("--print-only", action="store_true", help="print tables from an existing json, run nothing")
    a = ap.parse_args()
    if a.print_only:
        print_tables(json.load(open(a.out))["results"]); return
    if not os.path.isdir(sc.PDK_DIR):
        sys.exit(f"PDK_DIR not found: {sc.PDK_DIR}")
    missing = [n for n in ("DVT", "KEEP_FILES", "SIZE_SETS", "measure_nbl_leak") if not hasattr(sc, n)]
    if missing:
        sys.exit(f"sram_char.py is too old (missing {missing}); use the version from the hand-off package")
    specs = build_specs(a.quick)
    print(f"{len(specs)} tasks, {a.jobs} job(s), PDK = {sc.PDK_DIR}", flush=True)
    t0 = time.time()
    R = {}
    if a.jobs > 1:
        with mp.Pool(a.jobs) as pool:
            for n, (spec, r) in enumerate(pool.imap_unordered(task, specs), 1):
                R[key(spec)] = r
                if n % 20 == 0:
                    print(f"  {n}/{len(specs)}  {time.time()-t0:.0f} s", flush=True)
    else:
        for n, spec in enumerate(specs, 1):
            spec, r = task(spec)
            R[key(spec)] = r
            if n % 20 == 0:
                print(f"  {n}/{len(specs)}  {time.time()-t0:.0f} s", flush=True)
    errs = {k: v for k, v in R.items() if isinstance(v, dict) and "error" in v}
    meta = dict(avt_mV_um=AVT * 1e9, z_tail=Z_TAIL, points=POINTS, temps=sorted({s[2] for s in specs}),
                cells={k: {kk: vv * 1e9 for kk, vv in v[1].items()} for k, v in CELLS.items()},
                quick=a.quick, pdk=sc.PDK_DIR, vt=sc.VT, seconds=time.time() - t0)
    json.dump(dict(meta=meta, results=R), open(a.out, "w"), indent=1)
    print_tables(R)
    print(f"\n-> {a.out}   ({time.time()-t0:.0f} s, {len(errs)} errors)")
    for k, v in list(errs.items())[:10]:
        print("  ERROR", k, v["error"])


if __name__ == "__main__":
    main()
