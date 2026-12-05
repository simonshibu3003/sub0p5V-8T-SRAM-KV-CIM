#!/usr/bin/env python3
"""
SNM vs energy-per-bit trade-off of the 8T row-wide cell against a standard 6T at ISO-AREA (project deliverable).
Needs, in this folder (step7_array): sram_char.py, mc_sram.py, array_char.py, macro_model.py, run_cacti.py,
cell_area.py, cacti_base.cfg, cacti_results.json.

    python3 pareto_iso_area.py --quick                                  # smoke test: 0.45 V, few samples (a few minutes)
    caffeinate -i nice -n 19 python3 pareto_iso_area.py --jobs 4 --cacti-dir /Users/simonshibu/Documents/IIITH/cacti
    python3 pareto_iso_area.py --summary-only                           # tables + plots from finished work
Resumable: finished points are kept in pareto_out/ and skipped on a rerun.

DECISIONS (2 Dec 2026)
  Iso-area     the 8T-RW cell is 0.446 um2 (370 x 1205 nm, rule-based). Two 6T cells fill exactly that area:
                 6T-iso-up    the 90/120/180 6T scaled up with the same ratios: 133/178/267 nm (n-strip + p-strip = 400 nm)
                 6T-iso-best  the highest worst-corner read SNM that fits (grid search, see ISO-BEST below)
               plus the plain 6T 90/120/180 (0.350 um2) as the 'standard 6T' reference.
  Assists      each iso-area 6T also with wordline underdrive + negative bitline ('+A'); 8T-RW with its NBL and RB.
  VDD          0.40 0.45 0.50 0.60 0.70 0.80 0.90 1.00 V
  SNM (y)      nominal: worst corner (FS) read SNM (6T: WL = VDD - UD, BL = BLB = VDD; 8T: hold SNM = read SNM)
               statistical: the SNM level s that the weakest cell of a 99 %-yield 128 KB macro still keeps, i.e.
                 P(SNM <= s) = 9.585e-9 per cell (two lobes -> 4.79e-9 per lobe, beta 5.73), A_VT = 2.4 mV*um.
                 Found by FORM: beta(s) from the HL-RF most-probable failure point for the event 'SNM lobe <= s',
                 secant on s; the result is then checked with importance sampling (N_IS samples). s = 0 means the cell
                 misses the yield target even for 'SNM > 0' (the sigma of that case is reported).
  Energy (x)   read and write energy per bit (per 128-bit access / 128), TT 27 C, 128 KB, 128 x 128 subarrays,
               same formulas and constants as macro_model.py: CACTI periphery (decoder, H-tree, sub-array driver)
               scaled by VDD^2 + SPICE line capacitances (array_char.meas_caps) for bitlines and wordlines.
               The iso-area 6T gets its own CACTI run (6T ports, 0.37 x 1.205 um cell) if --cacti-dir works.
ASSUMPTIONS (constants below; all printed)
  6T assist rule per VDD: UD in 0..UD_CAP (10 mV steps) maximising min(read SNM, WM0 + NBL_CAP) (the balanced point of
    the assisted ratio sweep), then NBL = clip(read SNM - WM0, 0, NBL_CAP). UD is applied to the shared read/write
    wordline; the underdriven wordline is assumed to come from a regulator on VDD: E_WL = C_WL (VDD - UD) VDD.
  8T-RW: NBL 90 / 110 / 80 mV at 0.40 / 0.45 / 0.50 V (step-7 points, 0.45 V = final design), 0 mV from 0.60 V;
    RB = 100 mV at every VDD. NBL and RB do not change the 8T's SNM.
  ISO-BEST: PU in {90,110,130}, AX and PD 90..310 nm in 20 nm steps, max(AX,PD) + PU <= 400 nm (fits 0.446 um2);
    objective = FS read SNM at 0.45 V; constraint = unassisted SF write margin >= 0 at 0.40 V (a standard 6T must write).
  Column-disturb energy (< 0.3 % of a write) and the sense-amp offset are not included.
"""
import os, sys, math, json, csv, time, argparse
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
import multiprocessing as mp
from statistics import NormalDist
import numpy as np
import sram_char as sc
import mc_sram as mm
import array_char as ac
import macro_model as mmod

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = "pareto_out"
VDDS = [0.40, 0.45, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]
AVT = 2.4                                   # mV*um
BITS = 1048576
P_CELL = 1 - 0.99 ** (1 / BITS)             # 9.585e-9
P_LOBE = P_CELL / 2
BETA_T = -NormalDist().inv_cdf(P_LOBE)      # 5.73
N_IS = 300
SEED = 20261202
UD_CAP, NBL_CAP, UD_STEP = 100, 150, 10     # mV
NBL_8T = {0.40: 90, 0.45: 110, 0.50: 80}
RB_8T = 100
ROWS = 128
ISO_UP = dict(pu=133, ax=178, pd=267)
BASE6 = dict(pu=90, ax=120, pd=180)
CELL8 = dict(pu=90, ax=180, pd=90, rda=180, rdb=180)
SEARCH_VDD, SEARCH_WM_VDD, WN_WP_MAX = 0.45, 0.40, 400

DESIGNS = ["8T-RW", "6T 90/120/180", "6T-iso-up", "6T-iso-best", "6T-iso-up+A", "6T-iso-best+A"]
ND = NormalDist()


# ===================================================================================== helpers
def design_cfg(name, best):
    """(cell kind, sizes in nm, assisted?, cacti key)."""
    if name == "8T-RW":
        return "8T", dict(CELL8), False, "8T-RW_phys_128r"
    if name == "6T 90/120/180":
        return "6T", dict(BASE6), False, "6T_phys_128r"
    sz = dict(ISO_UP) if name.startswith("6T-iso-up") else dict(best)
    return "6T", sz, name.endswith("+A"), "6T-iso_phys_128r"


def prep(kind, sz, vdd, ud=0.0, nbl=0.0, rb=0.0, temp=27):
    sc.WORKDIR = os.path.join("runs_pareto", f"w{os.getpid()}")
    sc.KEEP_FILES = False
    sc.TEMP = temp
    sc.SIZES[kind] = {k: v * 1e-9 for k, v in sz.items()}
    sc.ASSIST.update(wl_ud_read=(ud / 1e3 if kind == "6T" else 0.0), wl_ud_write=ud / 1e3, nbl=nbl / 1e3,
                     rwl_boost=(rb / 1e3 if kind == "8T" else 0.0))
    sc.DVT.clear()


def ensure_sign():
    ok, cur = mm.check_delvto_sign()
    if not ok:
        sc.PSIGN = -sc.PSIGN
        ok, cur = mm.check_delvto_sign()
        if not ok:
            raise RuntimeError(f"delvto sign check failed (currents {cur})")


def read_snm(kind, vdd, ud, tag):
    wl = (vdd - ud / 1e3) if kind == "6T" else 0.0
    x, oa, ob = sc.run_vtc(kind, "fs", vdd, False, tag, wl_v=wl)
    return sc.snm_from_vtc(x, oa, ob)


def wm_sf(kind, vdd, tag):
    sc.VTC_DIV = 400
    w, note = sc.measure_write_margin(kind, "sf", vdd, tag)
    return w


# ===================================================================================== iso-best search
def search_task(sz):
    try:
        prep("6T", sz, SEARCH_VDD)
        snm = read_snm("6T", SEARCH_VDD, 0, "s_snm")
        prep("6T", sz, SEARCH_WM_VDD)
        wm = wm_sf("6T", SEARCH_WM_VDD, "s_wm")
        return sz, dict(snm=snm, wm=wm)
    except Exception as e:
        return sz, dict(error=repr(e))


def iso_best(jobs, quick):
    p = os.path.join(OUT, "iso_best.json")
    if os.path.exists(p):
        return json.load(open(p))
    grid = []
    pus = [90] if quick else [90, 110, 130]
    step = 55 if quick else 20
    for pu in pus:
        for axw in range(90, 311, step):
            for pdw in range(90, 311, step):
                if max(axw, pdw) + pu <= WN_WP_MAX:
                    grid.append(dict(pu=pu, ax=axw, pd=pdw))
    print(f"iso-best search: {len(grid)} sizings (read SNM FS at {SEARCH_VDD} V, write margin SF at {SEARCH_WM_VDD} V)", flush=True)
    res = run_pool(search_task, grid, jobs)
    ok = [(sz, r) for sz, r in res if "error" not in r and r["wm"] == r["wm"] and r["wm"] >= 0]
    if not ok:
        sys.exit("iso-best search: no writable 6T sizing found")
    sz, r = max(ok, key=lambda t: (round(t[1]["snm"] * 1e4), t[1]["wm"]))
    out = dict(sizes=sz, snm_mV=r["snm"] * 1e3, wm_mV=r["wm"] * 1e3, n_grid=len(grid),
               top5=[dict(sizes=s, snm_mV=q["snm"] * 1e3, wm_mV=q["wm"] * 1e3)
                     for s, q in sorted(ok, key=lambda t: -t[1]["snm"])[:5]])
    json.dump(out, open(p, "w"), indent=1)
    return out


# ===================================================================================== nominal + energy
def cacti_cases(cacti_dir):
    C = {r["case"]: r for r in json.load(open("cacti_results.json")) if r.get("ok")}
    p = os.path.join(OUT, "cacti_6T-iso.json")
    if os.path.exists(p):
        C["6T-iso_phys_128r"] = json.load(open(p))
        return C, "own CACTI run"
    note = "8T-RW geometry (same 0.37 x 1.205 um cell; CACTI not run - estimate)"
    if cacti_dir and os.path.exists(os.path.join(cacti_dir, "cacti")):
        import run_cacti as rc
        rc.DESIGNS["6T-iso"] = (dict(ISO_UP), (1, 0, 0, 0))
        r = rc.run_case(cacti_dir, open("cacti_base.cfg").read(), "6T-iso_phys_128r", "6T-iso", 131072, 4, 128, 300,
                        (2, 8, 2, 1, 4, 1))
        if r.get("ok"):
            json.dump(r, open(p, "w"), indent=1)
            C["6T-iso_phys_128r"] = r
            return C, "own CACTI run"
        note = "8T-RW geometry (CACTI run failed - estimate)"
    C["6T-iso_phys_128r"] = dict(C["8T-RW_phys_128r"], case="6T-iso_phys_128r (from 8T-RW)")
    return C, note


def energies(kind, v, ud, nbl, rb, caps, cac):
    """Read / write energy per 128-bit access (J), macro_model.py formulas (TT caps)."""
    k_e = (v / mmod.VDD_CACTI) ** 2
    h, w = cac["cell_h_um"], cac["cell_w_um"]
    c_bl = ROWS * (caps["c_bl"] + mmod.C_WIRE * h) + mmod.C_COL_EXTRA
    c_wl = mmod.N_COLS * (caps["c_wl"] + mmod.C_WIRE * w)
    e_peri = (cac["E_dec_nJ"] + cac["E_htree_nJ"] + cac["E_subarr_drv_nJ"]) * 1e-9 * k_e
    e_sa = mmod.N_COLS * mmod.E_SA_1V * k_e
    if kind == "8T":
        c_rbl = ROWS * (caps["c_rbl"] + mmod.C_WIRE * h) + mmod.C_COL_EXTRA
        c_rwl = mmod.N_COLS * (caps["c_rwl"] + mmod.C_WIRE * w)
        e_bl_rd = mmod.N_COLS * mmod.ACT_FRAC * c_rbl * v * v
        e_wl_rd = c_rwl * (v + rb) ** 2
        e_wl_wr = c_wl * v * v
    else:
        e_bl_rd = mmod.N_COLS * c_bl * (mmod.SWING_6T * v) * v
        e_wl_rd = c_wl * (v - ud) * v
        e_wl_wr = c_wl * (v - ud) * v
    c_boost = c_bl * nbl / (v - nbl) if nbl > 0 else 0.0
    e_wr = (cac["E_dec_nJ"] + cac["E_htree_nJ"]) * 1e-9 * k_e + mmod.N_COLS * c_bl * (v + nbl) * v \
        + mmod.N_COLS * c_boost * v * v + e_wl_wr
    e_rd = e_peri + e_sa + e_bl_rd + e_wl_rd
    return e_rd, e_wr, dict(periph=e_peri, sense=e_sa, bl_rd=e_bl_rd, wl_rd=e_wl_rd, c_bl_fF=c_bl * 1e15, c_wl_fF=c_wl * 1e15)


def nominal_task(spec):
    name, v, best, cac = spec["design"], spec["vdd"], spec["best"], spec["cac"]
    kind, sz, assisted, _ = design_cfg(name, best)
    t0 = time.time()
    try:
        sc.VTC_DIV = 400
        ud = nbl = 0.0
        rb = RB_8T if kind == "8T" else 0.0
        scan = []
        if kind == "8T":
            nbl = NBL_8T.get(round(v, 2), 0)
        elif assisted:
            for u in range(0, UD_CAP + 1, UD_STEP):
                prep(kind, sz, v, ud=u)
                s = read_snm(kind, v, u, "n_ud")
                w0 = wm_sf(kind, v, "n_wm0")
                scan.append((u, s, w0))
            ok = [t for t in scan if t[2] == t[2]]
            u, s, w0 = max(ok, key=lambda t: min(t[1], t[2] + NBL_CAP / 1e3))
            ud, nbl = u, max(0.0, min(NBL_CAP, (s - w0) * 1e3))
            nbl = math.ceil(nbl)
        prep(kind, sz, v, ud=ud, nbl=nbl, rb=rb)
        snm = read_snm(kind, v, ud, "n_snm")
        x, oa, ob = sc.run_vtc(kind, "fs", v, False, "n_hold", wl_v=0.0)
        hold = sc.snm_from_vtc(x, oa, ob)
        wm = wm_sf(kind, v, "n_wm")
        _, _, iread, flip = sc.measure_read_op(kind, "ss", v, "n_ird")
        # line capacitances of this cell (array_char.meas_caps), TT
        ac.CELLS[name] = (kind, {k: x * 1e-9 for k, x in sz.items()})
        caps = ac.meas_caps(name, v, "n_cap")
        e_rd, e_wr, parts = energies(kind, v, ud / 1e3, nbl / 1e3, rb / 1e3, caps, cac)
        return (name, v), dict(design=name, vdd=v, sizes=sz, ud_mV=ud, nbl_mV=nbl, rb_mV=rb, snm_mV=snm * 1e3,
                               hold_mV=hold * 1e3, wm_mV=wm * 1e3 if wm == wm else None, iread_ss_uA=iread * 1e6,
                               read_flip=bool(flip), E_read_fJ_bit=e_rd / mmod.N_COLS * 1e15,
                               E_write_fJ_bit=e_wr / mmod.N_COLS * 1e15, parts=parts,
                               ud_scan=[dict(ud=u, snm_mV=s * 1e3, wm0_mV=w * 1e3) for u, s, w in scan],
                               seconds=time.time() - t0)
    except Exception as e:
        return (name, v), dict(design=name, vdd=v, error=repr(e))


# ===================================================================================== statistical SNM
def beta_at(ev, s, sig):
    mm.FAIL_EPS = max(s, 0.5e-3)
    z, g0, it, note = mm.hlrf(ev, sig)
    if g0 is None:
        return float("nan"), note
    if g0 <= mm.FAIL_EPS:
        return 0.0, note
    return float(np.linalg.norm(z)), note


def stat_task(spec):
    name, v, best, n_is = spec["design"], spec["vdd"], spec["best"], spec["n_is"]
    nom = spec["nominal"]
    kind, sz, _, _ = design_cfg(name, best)
    t0 = time.time()
    try:
        prep(kind, sz, v, ud=nom["ud_mV"], nbl=nom["nbl_mV"], rb=nom["rb_mV"])
        sc.VTC_DIV = mm.VTC_DIV_MC
        ensure_sign()
        mm.CTX.update(cell=kind, vdd=v, has_stab=(kind == "6T"))
        ev = "stab" if kind == "6T" else "hold"
        wmap = {"pu1": "pu", "pu2": "pu", "pd1": "pd", "pd2": "pd", "ax1": "ax", "ax2": "ax"}
        sig = {d: AVT * 1e-3 / math.sqrt((sz[wmap[d]] * 1e-3) * (sc.L * 1e6)) for d in mm.CORE}
        snm0 = nom["snm_mV"] / 1e3
        hist = []
        b0, note0 = beta_at(ev, 0.5e-3, sig)
        hist.append((0.5e-3, b0))
        if not (b0 == b0):
            raise RuntimeError(f"HL-RF failed at s=0: {note0}")
        if b0 <= BETA_T:                                  # misses the target even for 'SNM > 0'
            s_star, b_star = 0.0, b0
        else:
            s1 = 0.5 * snm0
            b1, _ = beta_at(ev, s1, sig)
            hist.append((s1, b1))
            sa, ba, sb, bb = 0.5e-3, b0, s1, b1
            s_star, b_star = s1, b1
            for _ in range(spec["iters"]):
                if abs(b_star - BETA_T) < 0.03:
                    break
                if ba == bb:
                    break
                s_new = sa + (BETA_T - ba) * (sb - sa) / (bb - ba)
                s_new = min(max(s_new, 0.5e-3), 0.97 * snm0)
                b_new, _ = beta_at(ev, s_new, sig)
                hist.append((s_new, b_new))
                sa, ba, sb, bb = sb, bb, s_new, b_new
                s_star, b_star = s_new, b_new
        # importance-sampling check at s_star
        mm.FAIL_EPS = max(s_star, 0.5e-3)
        z, g0, it, note = mm.hlrf(ev, sig)
        eps = np.random.default_rng([SEED, DESIGNS.index(name), int(round(v * 100))]).standard_normal((n_is, len(mm.CORE)))
        p, se, ess, hits, errs = mm.is_estimate(ev, z, eps, sig)
        pc = min(1.0, 2 * p)
        return (name, v), dict(design=name, vdd=v, snm_stat_mV=s_star * 1e3, beta_form=b_star, beta_target=BETA_T,
                               P_cell_IS=pc, sigma_IS=(-ND.inv_cdf(pc) if 0 < pc < 1 else (99.0 if pc == 0 else -99.0)),
                               ess=ess, hits=hits, sim_errors=errs, n_is=n_is, beta_at_0=b0,
                               history=[dict(s_mV=s * 1e3, beta=b) for s, b in hist], note=note,
                               sigma_vth_mV={d: x * 1e3 for d, x in sig.items()}, seconds=time.time() - t0)
    except Exception as e:
        return (name, v), dict(design=name, vdd=v, error=repr(e))


# ===================================================================================== driver
def run_pool(fn, specs, jobs):
    if jobs > 1:
        with mp.Pool(jobs) as pool:
            return list(pool.imap_unordered(fn, specs))
    return [fn(s) for s in specs]


def key(name, v):
    return f"{name}|{v:.2f}"


def pareto_front(pts):
    """Indices of non-dominated points (lower energy, higher SNM)."""
    out = []
    for i, (e, s) in enumerate(pts):
        if not any((e2 <= e and s2 >= s and (e2 < e or s2 > s)) for j, (e2, s2) in enumerate(pts) if j != i):
            out.append(i)
    return out


def summarize(nom, stat, best, cacti_note):
    lines = []
    lines.append(f"\n=== SNM vs ENERGY/BIT, ISO-AREA (8T-RW cell 0.446 um2); 128 KB, 128 x 128 subarrays, TT 27 C energy ===")
    lines.append(f"6T-iso-best sizing = {best['sizes']} (read SNM FS @ {SEARCH_VDD} V {best['snm_mV']:.1f} mV, "
                 f"WM SF @ {SEARCH_WM_VDD} V {best['wm_mV']:.1f} mV, {best['n_grid']} sizings searched)")
    lines.append(f"6T-iso CACTI periphery: {cacti_note}")
    lines.append(f"statistical SNM: level kept by all but P = {P_CELL:.3e} of cells (beta {BETA_T:.2f} per lobe), A_VT {AVT} mV*um")
    lines.append(" design          VDD   UD  NBL   SNM nom  hold   WM(SF)  IREAD SS   E_rd   E_wr  | SNM stat  FORM beta  IS sigma  ESS")
    lines.append("                  V    mV   mV    mV      mV     mV       uA     fJ/b   fJ/b  |   mV                       ")
    rows = []
    for name in DESIGNS:
        for v in sorted({r["vdd"] for r in nom.values()}):
            n = nom.get(key(name, v))
            if not n:
                continue
            s = stat.get(key(name, v), {})
            if "error" in n:
                lines.append(f" {name:14s} {v:.2f}  ERROR {n['error'][:120]}")
                continue
            st = (f"| {s['snm_stat_mV']:7.1f}   {s['beta_form']:7.2f}   {s['sigma_IS']:7.2f}  {s['ess']:4.0f}"
                  if s and "error" not in s else ("| ERROR " + s["error"][:60] if s else "| (not run)"))
            wm = n["wm_mV"] if n["wm_mV"] is not None else float("nan")
            lines.append(f" {name:14s} {v:.2f}  {n['ud_mV']:4.0f} {n['nbl_mV']:4.0f}  {n['snm_mV']:7.1f} {n['hold_mV']:6.1f} {wm:7.1f}"
                         f"  {n['iread_ss_uA']:8.3f}  {n['E_read_fJ_bit']:6.1f} {n['E_write_fJ_bit']:6.1f}  {st}")
            rows.append(dict(n, **{k: s.get(k) for k in ("snm_stat_mV", "beta_form", "sigma_IS", "P_cell_IS", "ess", "beta_at_0")}))
    for metric, lab in (("snm_mV", "nominal"), ("snm_stat_mV", "statistical")):
        for ek, el in (("E_read_fJ_bit", "read"), ("E_write_fJ_bit", "write")):
            pts = [(r[ek], r[metric]) for r in rows if r.get(metric) is not None]
            idx = pareto_front(pts)
            rr = [r for r in rows if r.get(metric) is not None]
            front = sorted([rr[i] for i in idx], key=lambda r: r[ek])
            lines.append(f"Pareto front ({lab} SNM vs {el} energy): " +
                         ", ".join(f"{r['design']}@{r['vdd']:.2f}V ({r[ek]:.0f} fJ/b, {r[metric]:.0f} mV)" for r in front))
    lines.append("\nNote: the SNM axis is stability only. The 8T's yield is limited by write / column disturb (see the Monte Carlo),"
                 " and the assisted 6T pays for its SNM with read current (IREAD column).")
    txt = "\n".join(lines)
    print(txt)
    open(os.path.join(OUT, "summary.txt"), "w").write(txt + "\n")
    keys = ["design", "vdd", "sizes", "ud_mV", "nbl_mV", "rb_mV", "snm_mV", "hold_mV", "wm_mV", "iread_ss_uA",
            "E_read_fJ_bit", "E_write_fJ_bit", "snm_stat_mV", "beta_form", "sigma_IS", "P_cell_IS", "ess", "beta_at_0"]
    with open(os.path.join(OUT, "pareto.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(dict(r, sizes="/".join(str(r["sizes"][k]) for k in ("pu", "ax", "pd"))))
    print(f"-> {OUT}/summary.txt, {OUT}/pareto.csv")
    plot(rows)


def plot(rows):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        print("(matplotlib not available: plots skipped - pareto.csv has everything)")
        return
    col = {"8T-RW": "#257de0", "6T 90/120/180": "#666666", "6T-iso-up": "#f47230", "6T-iso-best": "#00b894",
           "6T-iso-up+A": "#f2a600", "6T-iso-best+A": "#6a4ce2"}
    fig, axs = plt.subplots(2, 2, figsize=(11, 8))
    for i, (metric, lab) in enumerate((("snm_mV", "nominal worst-corner SNM (mV)"), ("snm_stat_mV", "statistical SNM at 5.62σ (mV)"))):
        for j, (ek, el) in enumerate((("E_read_fJ_bit", "read energy (fJ/bit)"), ("E_write_fJ_bit", "write energy (fJ/bit)"))):
            ax = axs[i][j]
            for name in DESIGNS:
                rr = sorted([r for r in rows if r["design"] == name and r.get(metric) is not None], key=lambda r: r["vdd"])
                if not rr:
                    continue
                ax.plot([r[ek] for r in rr], [r[metric] for r in rr], "-o", ms=3.5, lw=1.6, color=col[name], label=name)
                if name in ("8T-RW", "6T-iso-up"):
                    for r in rr:
                        ax.annotate(f"{r['vdd']:.2f}", (r[ek], r[metric]), fontsize=6.5, color="#555555",
                                    xytext=(3, -8 if name == "6T-iso-up" else 3), textcoords="offset points")
            ax.set_xlabel(el); ax.set_ylabel(lab); ax.grid(color="#e3e3e3", lw=0.6)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
    axs[0][0].legend(fontsize=7.5, frameon=False)
    fig.suptitle("SNM vs energy per bit at iso-area (8T-RW cell 0.446 µm²), VDD 0.40-1.0 V, labels = VDD", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "pareto.png"), dpi=180)
    print(f"-> {OUT}/pareto.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--vdd", nargs="+", type=float, default=None)
    ap.add_argument("--cacti-dir", default=None, help="CACTI folder: runs CACTI once for the iso-area 6T geometry")
    ap.add_argument("--n-is", type=int, default=N_IS)
    ap.add_argument("--skip-stat", action="store_true", help="nominal SNM and energy only")
    ap.add_argument("--summary-only", action="store_true")
    a = ap.parse_args()
    global OUT
    if a.quick:
        OUT = "pareto_quick"
    os.makedirs(OUT, exist_ok=True)
    if not os.path.isdir(sc.PDK_DIR):
        sys.exit(f"PDK_DIR not found: {sc.PDK_DIR}")
    vdds = a.vdd or ([0.45] if a.quick else VDDS)
    t0 = time.time()
    prep("6T", BASE6, 0.45)
    ensure_sign()
    print(f"PDK = {sc.PDK_DIR}, jobs = {a.jobs}, VDD = {vdds}", flush=True)
    best = iso_best(a.jobs, a.quick)
    C, cacti_note = cacti_cases(a.cacti_dir)
    pn, ps = os.path.join(OUT, "nominal.json"), os.path.join(OUT, "stat.json")
    nom = json.load(open(pn)) if os.path.exists(pn) else {}
    stat = json.load(open(ps)) if os.path.exists(ps) else {}
    if not a.summary_only:
        specs = []
        for name in DESIGNS:
            cac = C[design_cfg(name, best["sizes"])[3]]
            for v in vdds:
                k = key(name, v)
                if k in nom and "error" not in nom[k]:
                    continue
                specs.append(dict(design=name, vdd=v, best=best["sizes"], cac=cac))
        print(f"nominal SNM + energy: {len(specs)} points", flush=True)
        for (name, v), r in run_pool(nominal_task, specs, a.jobs):
            nom[key(name, v)] = r
            print(f"  {name:14s} {v:.2f} V  " + (f"SNM {r['snm_mV']:.1f} mV  E_rd {r['E_read_fJ_bit']:.1f} fJ/b"
                                                 if "error" not in r else "ERROR " + r["error"][:150]), flush=True)
        json.dump(nom, open(pn, "w"), indent=1)
        if not a.skip_stat:
            specs = [dict(design=nom[k]["design"], vdd=nom[k]["vdd"], best=best["sizes"], nominal=nom[k],
                          n_is=(40 if a.quick else a.n_is), iters=(2 if a.quick else 5))
                     for k in nom if "error" not in nom[k] and (k not in stat or "error" in stat[k])
                     and nom[k]["vdd"] in vdds]
            print(f"statistical SNM: {len(specs)} points (FORM secant + IS check, N_IS {specs[0]['n_is'] if specs else 0})", flush=True)
            if a.jobs > 1:
                with mp.Pool(a.jobs) as pool:
                    it = pool.imap_unordered(stat_task, specs)
                    for n_done, ((name, v), r) in enumerate(it, 1):
                        stat[key(name, v)] = r
                        json.dump(stat, open(ps, "w"), indent=1)
                        print(f"  [{n_done}/{len(specs)}] {name:14s} {v:.2f} V  " +
                              (f"SNM_stat {r['snm_stat_mV']:.1f} mV  IS sigma {r['sigma_IS']:.2f}  {r['seconds']:.0f} s"
                               if "error" not in r else "ERROR " + r["error"][:150]), flush=True)
            else:
                for n_done, sp in enumerate(specs, 1):
                    (name, v), r = stat_task(sp)
                    stat[key(name, v)] = r
                    json.dump(stat, open(ps, "w"), indent=1)
                    print(f"  [{n_done}/{len(specs)}] {name:14s} {v:.2f} V  " +
                          (f"SNM_stat {r['snm_stat_mV']:.1f} mV  IS sigma {r['sigma_IS']:.2f}  {r['seconds']:.0f} s"
                           if "error" not in r else "ERROR " + r["error"][:150]), flush=True)
    # consistency check against macro_model.py (8T-RW at 0.45 V, 6T at 0.45 V)
    try:
        M = {(r["design"], r["rows"], r["vdd"], r["temp_C"]): r for r in csv.DictReader(open("macro_results.csv"))}
        for d, mk in (("8T-RW", ("8T-RW final", "128", "0.45", "27")), ("6T 90/120/180", ("6T", "128", "0.45", "27"))):
            n = nom.get(key(d, 0.45))
            if n and "error" not in n and mk in M:
                print(f"check vs macro_model.py at 0.45 V, {d}: read {n['E_read_fJ_bit']:.1f} vs {float(M[mk]['E_read_fJ_per_bit']):.1f} fJ/b,"
                      f" write {n['E_write_fJ_bit']:.1f} vs {float(M[mk]['E_write_fJ_per_bit']):.1f} fJ/b")
    except Exception as e:
        print(f"(macro check skipped: {e})")
    summarize(nom, stat, best, cacti_note)
    print(f"({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
