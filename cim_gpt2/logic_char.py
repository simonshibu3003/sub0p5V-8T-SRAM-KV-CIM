#!/usr/bin/env python3
"""
Step 6: transistor-level characterisation of the CIM periphery logic on FreePDK3D45 VTG (ngspice), as the
professor's slide suggests for digital CIM (custom logic next to the bitcells, not synthesised standard cells).
Needs sram_char.py alongside (header / corners / PDK path / run_ngspice).

    python3 logic_char.py --quick               # 0.45 V, TT, 27 C only: checks every cell works (about 1 min)
    python3 logic_char.py --jobs 4              # full sweep: VDD 0.40/0.45/0.50/1.00, 5 corners, 27 and 85 C
    python3 logic_char.py --print-only          # tables from an existing logic_char.json

CELLS (static CMOS, L = 50 nm, VTG; base inverter Wn/Wp = 90/180 nm)
  INV, NAND2, AND2, XOR2 (4-NAND), HA (XOR2 + AND2), FA (28-T mirror adder), DFF (18-T static transmission-gate
  master-slave, positive edge), RWLDRV (read-wordline driver into one 128-cell read wordline, C from array_char.py:
  2 VDD inverters -> cross-coupled level shifter on the VDD + RB rail -> x4 -> x16 on VDD + RB; ACTIVE-LOW input =
  the NAND2 of row select and p bit, the input gating of the in-memory AND - so one RWL pulse = NAND2 + RWLDRV),
  TREE8 (8-input adder tree of the slide: 7 HA + 4 FA, 8 one-bit inputs -> 4-bit count),
  ACC18 (18-bit accumulate adder: 4-bit tree output + 18-bit value; bits 0-3 HA/FA, bits 4-17 HA carry chain).
MEASURED per cell, VDD, corner, temperature
  functional  every applied vector gives the right outputs (after settling)
  delay       worst input-to-last-output-crossing (VDD/2) over the applied vectors (DFF: clock-to-Q)
  energy      dynamic energy per operation = supply charge x VDD per vector period, minus leakage x period
              (random / exhaustive input vectors, outputs loaded by two inverters)
  leakage     static supply power from a DC operating point per input state, averaged over up to 8 states
The vector period is long enough to settle (checked: a cell whose delay exceeds 40 % of the period is flagged).
"""
import os, sys, math, json, argparse, time, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
import multiprocessing as mp
import numpy as np
import sram_char as sc

VDDS = [0.40, 0.45, 0.50, 1.00]
CORNERS = ["tt", "ss", "ff", "sf", "fs"]
TEMPS = [27, 85]
PERIOD = {0.40: 150e-9, 0.45: 100e-9, 0.50: 60e-9, 1.00: 10e-9}    # vector period per VDD (long enough for ACC18)
RB = 0.100                                                          # read-wordline boost (V)
C_RWL = 128 * (0.184e-15 + 0.258e-15 * 1.205)                       # 128 cells x (RDA gate + wire), array_char.py @0.45 V
WN, WP = 90e-9, 180e-9


def M(name, d, g, s, b, kind, w):
    return sc.mos(name, d, g, s, b, kind, w)


# ------------------------------------------------------------------------------------------------ subcircuits
SUBCKTS = None


def subckts():
    L = []

    def inv(n, k=1):
        return [f".subckt {n} a y vdd", M("p", "y", "a", "vdd", "vdd", "p", WP * k), M("n", "y", "a", "0", "0", "n", WN * k), ".ends"]
    L += inv("INV") + inv("INV4", 4) + inv("INV16", 16)
    L += [".subckt NAND2 a b y vdd", M("pa", "y", "a", "vdd", "vdd", "p", WP), M("pb", "y", "b", "vdd", "vdd", "p", WP),
          M("na", "y", "a", "x", "0", "n", 2 * WN), M("nb", "x", "b", "0", "0", "n", 2 * WN), ".ends"]
    L += [".subckt AND2 a b y vdd", "X1 a b yb vdd NAND2", "X2 yb y vdd INV", ".ends"]
    L += [".subckt XOR2 a b y vdd", "X1 a b n1 vdd NAND2", "X2 a n1 n2 vdd NAND2", "X3 b n1 n3 vdd NAND2",
          "X4 n2 n3 y vdd NAND2", ".ends"]
    L += [".subckt HA a b s c vdd", "X1 a b s vdd XOR2", "X2 a b c vdd AND2", ".ends"]
    wn, wp = 2 * WN, 2 * WP
    L += [".subckt FA a b ci s co vdd",
          # carry: cob = NOT(ab + ci(a+b))
          M("p1", "x1", "a", "vdd", "vdd", "p", wp), M("p2", "x1", "b", "vdd", "vdd", "p", wp), M("p3", "cob", "ci", "x1", "vdd", "p", wp),
          M("p4", "x2", "a", "vdd", "vdd", "p", wp), M("p5", "cob", "b", "x2", "vdd", "p", wp),
          M("n1", "cob", "ci", "y1", "0", "n", wn), M("n2", "y1", "a", "0", "0", "n", wn), M("n3", "y1", "b", "0", "0", "n", wn),
          M("n4", "cob", "a", "y2", "0", "n", wn), M("n5", "y2", "b", "0", "0", "n", wn),
          # sum: sb = NOT(abc + cob(a+b+ci))
          M("p6", "x3", "a", "vdd", "vdd", "p", wp), M("p7", "x3", "b", "vdd", "vdd", "p", wp), M("p8", "x3", "ci", "vdd", "vdd", "p", wp),
          M("p9", "sb", "cob", "x3", "vdd", "p", wp),
          M("p10", "x4", "a", "vdd", "vdd", "p", wp * 1.5), M("p11", "x5", "b", "x4", "vdd", "p", wp * 1.5), M("p12", "sb", "ci", "x5", "vdd", "p", wp * 1.5),
          M("n6", "sb", "cob", "y3", "0", "n", wn), M("n7", "y3", "a", "0", "0", "n", wn), M("n8", "y3", "b", "0", "0", "n", wn),
          M("n9", "y3", "ci", "0", "0", "n", wn),
          M("n10", "sb", "a", "y4", "0", "n", wn * 1.5), M("n11", "y4", "b", "y5", "0", "n", wn * 1.5), M("n12", "y5", "ci", "0", "0", "n", wn * 1.5),
          "Xo1 cob co vdd INV", "Xo2 sb s vdd INV", ".ends"]
    # static TG master-slave DFF, positive edge
    def tg(n, a, b, gn, gp):
        return [M(n + "n", b, gn, a, "0", "n", WN), M(n + "p", b, gp, a, "vdd", "p", WP)]
    L += [".subckt DFF d clk q vdd", "Xc clk clkb vdd INV"] + tg("t1", "d", "m", "clkb", "clk") + \
         ["Xm1 m mb vdd INV", "Xm2 mb mf vdd INV"] + tg("t2", "mf", "m", "clk", "clkb") + tg("t3", "mb", "sl", "clk", "clkb") + \
         ["Xs1 sl q vdd INV", "Xs2 q sf vdd INV"] + tg("t4", "sf", "sl", "clkb", "clk") + [".ends"]
    # read-wordline driver with level shifter: active-low enable a (VDD domain) -> two VDD inverters -> cross-coupled
    # PMOS level shifter on the VDD+RB rail -> x4 -> x16 inverters on VDD+RB. Every PMOS on the boost rail now has its
    # gate swinging to VDD+RB, so it switches fully off (the old x1/x4/x16 driver left the x16 PMOS at Vgs = -RB).
    L += [".subckt RWLDRV a y vdd vddb", "X1 a n1 vdd INV", "X2 n1 n1b vdd INV",
          M("lsn1", "ls1", "n1", "0", "0", "n", 4 * WN), M("lsn2", "ls2", "n1b", "0", "0", "n", 4 * WN),
          M("lsp1", "ls1", "ls2", "vddb", "vddb", "p", WN), M("lsp2", "ls2", "ls1", "vddb", "vddb", "p", WN),
          "X3 ls2 n3 vddb INV4", "X4 n3 y vddb INV16", ".ends"]
    # 8-input adder tree (slide): L1 4 HA, L2 two 2-bit adders, L3 one 3-bit adder -> 4-bit count
    T = [".subckt TREE8 x0 x1 x2 x3 x4 x5 x6 x7 o0 o1 o2 o3 vdd"]
    for k in range(4):
        T.append(f"Xh{k} x{2*k} x{2*k+1} a{k}0 a{k}1 vdd HA")            # a_k = x_2k + x_2k+1 (2 bits)
    for j in range(2):                                                  # b_j = a_2j + a_2j+1 (3 bits)
        T += [f"Xl2h{j} a{2*j}0 a{2*j+1}0 b{j}0 c{j} vdd HA", f"Xl2f{j} a{2*j}1 a{2*j+1}1 c{j} b{j}1 b{j}2 vdd FA"]
    T += ["Xl3h b00 b10 o0 d0 vdd HA", "Xl3f1 b01 b11 d0 o1 d1 vdd FA", "Xl3f2 b02 b12 d1 o2 o3 vdd FA", ".ends"]
    L += T
    # 18-bit accumulate adder: s = A + B, B = 4-bit tree output
    A = [".subckt ACC18 " + " ".join(f"a{i}" for i in range(18)) + " " + " ".join(f"b{i}" for i in range(4)) + " " +
         " ".join(f"s{i}" for i in range(18)) + " cout vdd", "Xb0 a0 b0 s0 k0 vdd HA"]
    for i in range(1, 4):
        A.append(f"Xb{i} a{i} b{i} k{i-1} s{i} k{i} vdd FA")
    for i in range(4, 18):
        A.append(f"Xb{i} a{i} k{i-1} s{i} {'cout' if i == 17 else 'k%d' % i} vdd HA")
    A.append(".ends")
    L += A
    return "\n".join(L)


CELLS = {
    # name: (inputs, outputs, instance template, reference function(list of input bits) -> list of output bits, transistors)
    "INV":   (["a"], ["y"], "Xdut a y vdd INV", lambda x: [1 - x[0]], 2),
    "NAND2": (["a", "b"], ["y"], "Xdut a b y vdd NAND2", lambda x: [1 - (x[0] & x[1])], 4),
    "AND2":  (["a", "b"], ["y"], "Xdut a b y vdd AND2", lambda x: [x[0] & x[1]], 6),
    "XOR2":  (["a", "b"], ["y"], "Xdut a b y vdd XOR2", lambda x: [x[0] ^ x[1]], 16),
    "HA":    (["a", "b"], ["s", "c"], "Xdut a b s c vdd HA", lambda x: [x[0] ^ x[1], x[0] & x[1]], 22),
    "FA":    (["a", "b", "ci"], ["s", "co"], "Xdut a b ci s co vdd FA",
              lambda x: [x[0] ^ x[1] ^ x[2], int(x[0] + x[1] + x[2] >= 2)], 28),
    "TREE8": ([f"x{i}" for i in range(8)], [f"o{i}" for i in range(4)],
              "Xdut " + " ".join(f"x{i}" for i in range(8)) + " o0 o1 o2 o3 vdd TREE8",
              lambda x: [(sum(x) >> i) & 1 for i in range(4)], 7 * 22 + 4 * 28),
    "ACC18": ([f"a{i}" for i in range(18)] + [f"b{i}" for i in range(4)], [f"s{i}" for i in range(18)] + ["cout"],
              "Xdut " + " ".join(f"a{i}" for i in range(18)) + " " + " ".join(f"b{i}" for i in range(4)) + " " +
              " ".join(f"s{i}" for i in range(18)) + " cout vdd ACC18",
              lambda x: [((sum(x[i] << i for i in range(18)) + sum(x[18 + i] << i for i in range(4))) >> i) & 1 for i in range(19)],
              15 * 22 + 3 * 28),
}


def vectors(cell, rng):
    ins = CELLS[cell][0]
    n = len(ins)
    if n <= 3:
        # every ordered pair of states once (covers every transition), starting from 0
        states = list(itertools.product([0, 1], repeat=n))
        seq = [states[0]]
        for a in states:
            for b in states:
                if a != b:
                    seq += [a, b]
        return [list(s) for s in seq]
    vecs = [[0] * n]
    if cell == "ACC18":
        vecs += [[1] * 18 + [1, 0, 0, 0], [0] * 18 + [0, 0, 0, 0], [1] * 18 + [1, 1, 1, 1]]   # full carry ripple both ways
    for _ in range(22):
        vecs.append([int(b) for b in rng.integers(0, 2, size=n)])
    return vecs


def pwl(vals, vdd, T, edge):
    pts = [f"0 {vals[0]*vdd:.4g}"]
    for k in range(1, len(vals)):
        t = k * T
        pts.append(f"{t:.6g} {vals[k-1]*vdd:.4g}")
        pts.append(f"{t+edge:.6g} {vals[k]*vdd:.4g}")
    return "PWL(" + " ".join(pts) + ")"


def dc_leak(cell, vdd, corner, state, tag):
    """Static supply power with the inputs held at one state (DC operating point)."""
    ins, outs, inst, ref, ntr = CELLS[cell]
    b = [sc.header(corner), SUBCKTS, f"Vdd vdd 0 {vdd}"]
    for j, name in enumerate(ins):
        b.append(f"Vin_{name} {name} 0 {state[j] * vdd}")
    b.append(inst)
    for o in outs:
        b += [f"Xl1_{o} {o} ld1_{o} vdd INV", f"Xl2_{o} {o} ld2_{o} vdd INV"]
    _, (idd,) = sc.run_ngspice(tag, "\n".join(b), f"dc Vdd {vdd} {vdd} 1", ["i(Vdd)"])
    return -float(idd[0]) * vdd


def run_logic(cell, vdd, corner, temp, tag, rng):
    ins, outs, inst, ref, ntr = CELLS[cell]
    T = PERIOD[vdd]
    edge = T / 100
    vecs = vectors(cell, rng)
    n = len(vecs)
    b = [sc.header(corner), SUBCKTS, f"Vdd vdd 0 {vdd}"]
    for j, name in enumerate(ins):
        b.append(f"Vin_{name} {name} 0 {pwl([v[j] for v in vecs], vdd, T, edge)}")
    b.append(inst)
    for o in outs:                                                     # load: two inverters on every output
        b += [f"Xl1_{o} {o} ld1_{o} vdd INV", f"Xl2_{o} {o} ld2_{o} vdd INV"]
    tstop = n * T
    vec = [f"v({o})" for o in outs] + ["i(Vdd)"]
    t, cols = sc.run_ngspice(tag, "\n".join(b), f"tran {T/400:.4g} {tstop:.4g} 0 {T/400:.4g}", vec)
    vo, idd = cols[:-1], cols[-1]
    func_ok, worst_delay, energies, leaks = True, 0.0, [], []
    states = sorted({tuple(v) for v in vecs})[:8]                    # DC leakage per input state (up to 8 states)
    P = {st: dc_leak(cell, vdd, corner, st, f"{tag}_lk{i}") for i, st in enumerate(states)}
    p_mean = float(np.mean(list(P.values())))
    for k in range(n):
        t0, t1 = k * T, (k + 1) * T
        m = (t >= t0) & (t < t1)
        tk = t[m]
        if len(tk) < 5:
            continue
        expect = ref(vecs[k])
        for o, e in zip(vo, expect):
            vk = o[m]
            if (vk[-1] > vdd / 2) != bool(e):
                func_ok = False
            if k > 0:
                s = np.sign(vk - vdd / 2)
                cr = np.where(s[:-1] * s[1:] < 0)[0]
                if len(cr):
                    worst_delay = max(worst_delay, float(tk[cr[-1] + 1] - (t0 + edge / 2)))
        ik = -idd[m]
        q = np.trapezoid(ik, tk) if hasattr(np, "trapezoid") else np.trapz(ik, tk)
        p_st = P.get(tuple(vecs[k]), p_mean)
        if k > 0:
            energies.append(float(q * vdd - p_st * (tk[-1] - tk[0])))
    return dict(functional=func_ok, delay=worst_delay, energy=float(np.mean(energies)) if energies else float("nan"),
                leakage=p_mean, vectors=n, period=T, transistors=ntr,
                settle_flag=bool(worst_delay > 0.4 * T))


def run_dff(vdd, corner, temp, tag, rng):
    T = PERIOD[vdd]
    edge = T / 100
    ncyc = 18
    d = [int(x) for x in rng.integers(0, 2, size=ncyc)]
    # clock: low for the first half of each period, rising edge at the middle; data changes at the period start
    clk_pts = ["0 0"]
    for k in range(ncyc):
        t = k * T
        clk_pts += [f"{t + T/2:.6g} 0", f"{t + T/2 + edge:.6g} {vdd}", f"{t + 0.85*T:.6g} {vdd}", f"{t + 0.85*T + edge:.6g} 0"]
    b = [sc.header(corner), SUBCKTS, f"Vdd vdd 0 {vdd}", f"Vclk clk 0 PWL({' '.join(clk_pts)})",
         f"Vd d 0 {pwl(d, vdd, T, edge)}", "Xdut d clk q vdd DFF", "Xl1 q l1 vdd INV", "Xl2 q l2 vdd INV"]
    t, (vq, idd) = sc.run_ngspice(tag, "\n".join(b), f"tran {T/400:.4g} {ncyc*T:.4g} 0 {T/400:.4g}", ["v(q)", "i(Vdd)"])
    ok, dmax, en, lk = True, 0.0, [], []
    for k in range(ncyc):
        t0, t1 = k * T, (k + 1) * T
        m = (t >= t0) & (t < t1)
        tk, qk = t[m], vq[m]
        tm = t0 + T / 2 + edge / 2
        after = tk >= tm
        if (qk[-1] > vdd / 2) != bool(d[k]):
            ok = False
        if k > 0 and d[k] != d[k - 1]:
            s = np.sign(qk[after] - vdd / 2)
            cr = np.where(s[:-1] * s[1:] < 0)[0]
            if len(cr):
                dmax = max(dmax, float(tk[after][cr[-1] + 1] - tm))
        ik = -idd[m]
        q = np.trapezoid(ik, tk) if hasattr(np, "trapezoid") else np.trapz(ik, tk)
        quiet = (tk > t0 + 0.40 * T) & (tk < t0 + 0.48 * T)               # clock low, data settled
        i_q = float(np.mean(ik[quiet])) if quiet.any() else float(np.mean(ik[-5:]))
        lk.append(i_q * vdd)
        if k > 0:
            en.append(float(q * vdd - i_q * vdd * (tk[-1] - tk[0])))
    return dict(functional=ok, delay=dmax, energy=float(np.mean(en)), leakage=float(np.mean(lk)), vectors=ncyc,
                period=T, transistors=18, settle_flag=bool(dmax > 0.4 * T), note="delay = clock-to-Q; energy per clock cycle")


def rwl_dc(vdd, corner, a_val, tag):
    b = [sc.header(corner), SUBCKTS, f"Vdd vdd 0 {vdd}", f"Vddb vddb 0 {vdd + RB}", f"Vin a 0 {a_val}",
         "Xdut a y vdd vddb RWLDRV", f"Cl y 0 {C_RWL:.4g}"]
    _, (i1, i2, vy) = sc.run_ngspice(tag, "\n".join(b), f"dc Vdd {vdd} {vdd} 1", ["i(Vdd)", "i(Vddb)", "v(y)"])
    return -float(i1[0]) * vdd - float(i2[0]) * (vdd + RB), float(vy[0])


def run_rwl(vdd, corner, temp, tag):
    """One read-wordline pulse: enable (active low) falls at T, rises at 2T."""
    T = PERIOD[vdd]
    edge = T / 100
    p_idle, y_idle = rwl_dc(vdd, corner, vdd, tag + "_idle")      # enable high: wordline low
    p_act, y_act = rwl_dc(vdd, corner, 0.0, tag + "_act")         # enable low: wordline at VDD+RB
    b = [sc.header(corner), SUBCKTS, f"Vdd vdd 0 {vdd}", f"Vddb vddb 0 {vdd + RB}",
         f"Vin a 0 PWL(0 {vdd} {T:.6g} {vdd} {T+edge:.6g} 0 {2*T:.6g} 0 {2*T+edge:.6g} {vdd})",
         "Xdut a y vdd vddb RWLDRV", f"Cl y 0 {C_RWL:.4g}"]
    t, (vy, i1, i2) = sc.run_ngspice(tag, "\n".join(b), f"tran {T/400:.4g} {3*T:.4g} 0 {T/400:.4g}", ["v(y)", "i(Vdd)", "i(Vddb)"])
    lvl = (vdd + RB) / 2
    s_ = np.sign(vy - lvl)
    cr = np.where(s_[:-1] * s_[1:] < 0)[0]
    dl = [float(t[c + 1] - (T + edge / 2)) for c in cr if T < t[c + 1] < 2 * T]
    dt = [float(t[c + 1] - (2 * T + edge / 2)) for c in cr if t[c + 1] > 2 * T]
    trap = getattr(np, "trapezoid", None) or np.trapz
    m = (t >= T) & (t < 3 * T)
    e_tot = float(-trap(i1[m], t[m]) * vdd - trap(i2[m], t[m]) * (vdd + RB))
    e = e_tot - p_act * T - p_idle * T                              # window: T active + T idle
    hi = float(vy[np.argmin(np.abs(t - (2 * T - edge)))])
    ok = bool(hi > 0.95 * (vdd + RB) and y_act > 0.95 * (vdd + RB) and y_idle < 0.05 * (vdd + RB))
    return dict(functional=ok, delay=max(dl + dt) if (dl or dt) else float("nan"), energy=e, leakage=p_idle,
                leakage_active=p_act, vectors=2, period=T, transistors=12, settle_flag=False, c_load=C_RWL,
                wl_high=hi, note="energy per pulse incl. charging the 128-cell read wordline to VDD+RB; "
                                 "leakage = idle (wordline low), DC operating point")


def task(spec):
    cell, vdd, corner, temp = spec
    sc.WORKDIR = os.path.join("runs_logic", f"w{os.getpid()}")
    sc.KEEP_FILES = False
    sc.TEMP = temp
    sc.DVT.clear()
    global SUBCKTS
    SUBCKTS = subckts()
    rng = np.random.default_rng(abs(hash((cell, 7))) % (2 ** 32))
    tag = f"{cell}_{int(vdd*1000)}_{corner}_{temp}"
    try:
        if cell == "DFF":
            r = run_dff(vdd, corner, temp, tag, np.random.default_rng(11))
        elif cell == "RWLDRV":
            r = run_rwl(vdd, corner, temp, tag)
        else:
            r = run_logic(cell, vdd, corner, temp, tag, np.random.default_rng(5))
    except Exception as e:
        r = dict(error=str(e))
    return spec, r


ALL = list(CELLS) + ["DFF", "RWLDRV"]


def print_tables(R):
    def g(c, v, k, T, f):
        x = R.get(f"{c}|{v:.2f}|{k}|{T}")
        return float("nan") if (x is None or "error" in x) else x.get(f, float("nan"))
    vdds = sorted({float(k.split("|")[1]) for k in R}); temps = sorted({int(k.split("|")[3]) for k in R})
    corners = sorted({k.split("|")[2] for k in R}, key=lambda c: CORNERS.index(c))
    for v in vdds:
        print(f"\n=== VDD {v:.2f} V: energy/op at TT 27 C, worst delay over corners and temperatures, leakage at FF (worst T) ===")
        print(" cell     trans  energy[fJ]  delay[ns] (where)   leakage[nW]  functional at every corner/temp")
        for c in ALL:
            e = g(c, v, "tt", 27, "energy")
            dl = [(g(c, v, k, T, "delay"), k, T) for k in corners for T in temps]
            dl = [x for x in dl if not math.isnan(x[0])]
            dmax = max(dl) if dl else (float("nan"), "", "")
            lkc = "ff" if "ff" in corners else corners[0]
            lk = max([g(c, v, lkc, T, "leakage") for T in temps] or [float("nan")])
            fn = all(R.get(f"{c}|{v:.2f}|{k}|{T}", {}).get("functional", False) for k in corners for T in temps)
            fl = any(R.get(f"{c}|{v:.2f}|{k}|{T}", {}).get("settle_flag", False) for k in corners for T in temps)
            tr = next((x.get("transistors") for k2, x in R.items() if k2.startswith(c + "|") and "transistors" in x), 0)
            print(f" {c:7s} {tr:5d}  {e*1e15:10.3f}  {dmax[0]*1e9:9.3f} ({dmax[1]} {dmax[2]}C)  {lk*1e9:11.4f}   "
                  f"{'yes' if fn else 'NO'}{'  (period too short - increase PERIOD)' if fl else ''}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="0.45 V, TT, 27 C only")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--cells", nargs="+", default=ALL, choices=ALL)
    ap.add_argument("--out", default="logic_char.json")
    ap.add_argument("--print-only", action="store_true")
    ap.add_argument("--merge", action="store_true", help="update the cells run now inside an existing --out file")
    a = ap.parse_args()
    if a.print_only:
        print_tables(json.load(open(a.out))["results"]); return
    if not os.path.isdir(sc.PDK_DIR):
        sys.exit(f"PDK_DIR not found: {sc.PDK_DIR}")
    vdds, corners, temps = ([0.45], ["tt"], [27]) if a.quick else (VDDS, CORNERS, TEMPS)
    specs = [(c, v, k, T) for c in a.cells for v in vdds for k in corners for T in temps]
    print(f"{len(specs)} runs, jobs={a.jobs}, PDK = {sc.PDK_DIR}", flush=True)
    t0 = time.time()
    R = {}
    it = mp.Pool(a.jobs).imap_unordered(task, specs) if a.jobs > 1 else map(task, specs)
    for n, (spec, r) in enumerate(it, 1):
        R[f"{spec[0]}|{spec[1]:.2f}|{spec[2]}|{spec[3]}"] = r
        if "error" in r:
            print("  ERROR", spec, r["error"][:200], flush=True)
        if n % 20 == 0:
            print(f"  {n}/{len(specs)}  {time.time()-t0:.0f} s", flush=True)
    if a.merge and os.path.exists(a.out):
        old = json.load(open(a.out))
        old["results"].update(R)
        R = old["results"]
        print(f"  merged into the existing {a.out}")
    json.dump(dict(meta=dict(vdds=vdds, corners=corners, temps=temps, period=PERIOD, rb=RB, c_rwl=C_RWL, wn=WN, wp=WP,
                             pdk=sc.PDK_DIR, quick=a.quick, seconds=time.time() - t0), results=R), open(a.out, "w"), indent=1)
    print_tables(R)
    print(f"\n-> {a.out}  ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
