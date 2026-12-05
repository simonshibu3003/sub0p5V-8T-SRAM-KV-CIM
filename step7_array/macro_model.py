#!/usr/bin/env python3
"""
CACTI-style macro model of the 128 KB KV-cache SRAM at 0.40 / 0.45 / 0.50 V (+ 1.0 V anchor)  -  recipe step 7.

    python3 macro_model.py                      # needs cacti_results.json (run_cacti.py) and array_char.json (array_char.py)
    python3 macro_model.py --rows 128           # organisation to report in the headline table (64 / 128 / 256)

Writes macro_results.csv (every design x rows x VDD x temperature) and macro_summary.txt (the printed tables).

ORGANISATION  128 KB = 4 banks x 32 KB, 128-bit word.  Subarray = R rows x 128 columns; an access activates ONE row of
              ONE subarray and reads or writes all 128 cells of it (row-wide: no column mux, so no half-selected cells).
WHAT COMES FROM WHERE
  CACTI 7 at 1.0 V, 45 nm itrs-hp periphery, our rule-based cell (run_cacti.py, "phys_<R>r" runs):
      macro area and efficiency; decoder, H-tree and sub-array output-driver energy; H-tree in/out, decoder+wordline
      and sense-amp delays; periphery leakage (CACTI total minus CACTI's own cell-leakage formula).
  ngspice, FreePDK3D45 VTG (array_char.py):
      per-cell line capacitances, nominal and 5.6-sigma-weak read current, bitline leakage of unselected cells,
      cell standby leakage, NBL column-disturb current, cell write time, FO4 and Ioff/Ion of VTG devices.
  Scaling of the CACTI parts to low VDD:
      energy x (VDD / 1.0 V)^2;  delay x FO4_VTG(VDD, SS, T) / FO4_CACTI (9.063 ps);
      leakage x [Ioff_VTG(VDD, T) * VDD] / [Ioff_CACTI (2.8e-7 A/um) * 1.0 V]   (n and p averaged).
  Rebuilt from SPICE + CACTI wire (0.258 fF/um, local wire): bitlines, wordlines, sense amps, write drivers, NBL.
ASSUMPTIONS (change them below; all are flagged in the output)
  8T read: single-ended RBL precharged to VDD, sensed at VDD/2, half of the columns discharge, full swing (pessimistic).
  8T write: one of BL/BLB per column driven to -NBL by a capacitively boosted driver; boost cap C_b = C_BL*NBL/(VDD-NBL).
  RWL driven from an ideal VDD+RB rail (charge-pump efficiency not included).  Write pulse = BL swing + 2 x cell write time;
  the BL sits at -NBL only for the last 2 x cell write time (column disturb and NBL decay are computed over that window).
  Write driver NMOS and precharge PMOS: W_DRV / W_PRE (below).  Column periphery load C_COL_EXTRA per bitline.
  6T baseline (reference only, it fails the yield target below ~0.6 V): differential BL, sense swing 10 % of VDD, no assists.
"""
import os, sys, json, csv, math, argparse

# ---------------------------------------------------------------- constants -----------------------------------------
FO4_CACTI = 9.063e-12        # s, CACTI 45 nm itrs-hp at 1.0 V (print_g_tp)
IOFF_CACTI = 2.8e-7          # A/um, CACTI 45 nm itrs-hp, 300 K, n = p
VDD_CACTI = 1.0
STACK_F = 0.43               # CACTI UNI_LEAK_STACK_FACTOR
C_WIRE = 0.258e-15           # F/um, CACTI local wire (wire_capacitance printout)
E_SA_1V = 2.7e-15            # J per sense amplifier at 1.0 V (CACTI sense_dy_power)
N_COLS = 128                 # columns written/read per access (= word)
BANKS, BANK_BITS = 4, 262144
N_BITS = BANKS * BANK_BITS
W_DRV = 0.5                  # um, write-driver NMOS width (assumption)
W_PRE = 0.5                  # um, precharge PMOS width (assumption)
C_COL_EXTRA = 1.5e-15        # F per bitline: sense-amp input + precharge + driver drains (assumption)
ACT_FRAC = 0.5               # fraction of read bitlines that discharge (random data)
SENSE_FRAC_8T = 0.5          # 8T RBL sensed after a VDD/2 drop
SWING_6T = 0.10              # 6T differential sense swing as a fraction of VDD
LEAK_MARGIN = 2.0            # read check: I_read(weak) >= LEAK_MARGIN * (R-1) * I_leak(mean, worst data)
DROOP_FRAC = 0.05            # supply-droop budget: 5 % of VDD
# per-design yield status from the Monte Carlo (A_VT 2.4, mc_assist.py; 6T from mc_sram.py: unassisted 90/120/180 is
# 2.64 sigma at A_VT 2 and 0.50 V, best assisted 6T anywhere 4.41 sigma) - the 6T fails at every sub-0.5 V point
YIELD = {"8T-RW": {0.40: ("FAIL", 3.63, 0.000), 0.45: ("NEAR-MISS", 5.17, 0.884), 0.50: ("PASS", 5.93, 0.998),
                   1.00: ("not run", None, None)},
         "6T":    {0.40: ("FAIL", None, 0.0), 0.45: ("FAIL", None, 0.0), 0.50: ("FAIL", None, 0.0),
                   1.00: ("not run", None, None)}}
CORNERS = ["tt", "ss", "ff", "sf", "fs"]


def cacti_cell_leak_per_cell(design, a_w_um, n_w_um, p_w_um):
    """CACTI's own SRAM-cell subthreshold leakage (mat.cc) per cell at 1.0 V, 300 K, A."""
    icell = (n_w_um + p_w_um) * IOFF_CACTI                    # two inverters, each half the time n or p off
    iport = a_w_um * IOFF_CACTI / 2
    iport_erp = a_w_um * IOFF_CACTI * (2 + STACK_F) / 4
    if design == "8T-RW":      # rw 0, exclusive write 1, exclusive read 1
        return icell + iport * 1 + iport_erp * 1
    return icell + iport * 1   # 6T: one rw port


def load(path):
    if not os.path.exists(path):
        sys.exit(f"missing {path}")
    return json.load(open(path))


class AC:
    """Accessor for array_char.json results."""
    def __init__(self, d):
        self.R, self.meta = d["results"], d["meta"]

    def get(self, cell, v, T, what, corner, sub=None):
        x = self.R.get(f"{cell}|{v:.2f}|{T}|{what}|{corner}")
        if x is None or (isinstance(x, dict) and "error" in x):
            return float("nan")
        if sub is None:
            return x
        val = x.get(sub)
        return float("nan") if val is None else val


NBL_SCALE_PER_50MV = 5.0     # column-disturb current growth per extra 50 mV of NBL (handoff rule of thumb) - used only when
                             # array_char.json has no measurement at the requested NBL


def model_point(design, rows, v, T, cac, ac, ovr=None):
    """ovr (8T-RW only): dict(nbl=mV, t0=ps, tnbl=ps) - final design point with the write pulse from mc_disturb_tr.py."""
    kind_cell = design
    ovr = ovr if (ovr and design == "8T-RW") else None
    nbl_meas = ac.meta["points"][f"{v}"]["nbl"] / 1e3 if design == "8T-RW" else 0.0
    nbl = ovr["nbl"] / 1e3 if ovr else nbl_meas
    rb = ac.meta["points"][f"{v}"]["rb"] / 1e3 if design == "8T-RW" else 0.0
    sz = ac.meta["cells"][design]                                   # nm
    cell_h, cell_w = cac["cell_h_um"], cac["cell_w_um"]
    out = dict(design=design + (" final" if ovr else ""), rows=rows, vdd=v, temp_C=T, nbl_mV=nbl * 1e3, rb_mV=rb * 1e3,
               yield_status=(ovr["yield"] if ovr else YIELD[design][v][0]),
               sigma_eq=(ovr.get("sigma") if ovr else YIELD[design][v][1]), Y128=(ovr.get("y128") if ovr else YIELD[design][v][2]))
    # ---------------- area (CACTI) ----------------
    out.update(area_mm2=cac["area_mm2"], efficiency_pct=cac["efficiency_pct"], cell_area_um2=cac["cell_area_um2"],
               macro_h_mm=cac["height_mm"], macro_w_mm=cac["width_mm"])
    # ---------------- capacitances ----------------
    caps = ac.get(kind_cell, v, 27, "caps", "tt")
    c_bl = rows * (caps["c_bl"] + C_WIRE * cell_h) + C_COL_EXTRA
    c_wl = N_COLS * (caps["c_wl"] + C_WIRE * cell_w)
    if design == "8T-RW":
        c_rbl = rows * (caps["c_rbl"] + C_WIRE * cell_h) + C_COL_EXTRA
        c_rwl = N_COLS * (caps["c_rwl"] + C_WIRE * cell_w)
    out.update(C_BL_fF=c_bl * 1e15, C_WWL_fF=c_wl * 1e15)
    if design == "8T-RW":
        out.update(C_RBL_fF=c_rbl * 1e15, C_RWL_fF=c_rwl * 1e15)
    # ---------------- device scaling factors ----------------
    fo4_ss = max(ac.get("-", v, Tx, "fo4", "ss") for Tx in ac.meta["temps"])     # slowest temperature
    k_d = fo4_ss / FO4_CACTI
    k_e = (v / VDD_CACTI) ** 2
    out.update(FO4_ss_ps=fo4_ss * 1e12, k_delay=k_d)
    # ---------------- dynamic energy per 128-bit access (TT caps) ----------------
    e_peri = (cac["E_dec_nJ"] + cac["E_htree_nJ"] + cac["E_subarr_drv_nJ"]) * 1e-9 * k_e
    e_sa = N_COLS * E_SA_1V * k_e
    if design == "8T-RW":
        e_bl_rd = N_COLS * ACT_FRAC * c_rbl * v * v
        e_wl_rd = c_rwl * (v + rb) ** 2
    else:
        e_bl_rd = N_COLS * c_bl * (SWING_6T * v) * v
        e_wl_rd = c_wl * v * v
    e_rd = e_peri + e_sa + e_bl_rd + e_wl_rd
    c_boost = c_bl * nbl / (v - nbl) if nbl > 0 else 0.0
    e_bl_wr = N_COLS * c_bl * (v + nbl) * v
    e_nbl_gen = N_COLS * c_boost * v * v
    e_wl_wr = c_wl * v * v
    e_peri_wr = (cac["E_dec_nJ"] + cac["E_htree_nJ"]) * 1e-9 * k_e
    # ---------------- timing (SS, slower temperature) ----------------
    t_peri_rd = (cac["t_htree_in_ns"] + cac["t_dec_wl_ns"] + cac["t_sa_ns"] + cac["t_htree_out_ns"]) * 1e-9 * k_d
    t_peri_wr = (cac["t_htree_in_ns"] + cac["t_dec_wl_ns"]) * 1e-9 * k_d
    i_weak = min(ac.get(kind_cell, v, Tx, "iread", "ss", "weak") for Tx in ac.meta["temps"])
    i_nom = min(ac.get(kind_cell, v, Tx, "iread", "ss", "nom") for Tx in ac.meta["temps"])
    i_wd = min(ac.get("-", v, Tx, "ion", "ss", "wd_n") for Tx in ac.meta["temps"]) * W_DRV
    i_pre = min(ac.get("-", v, Tx, "ion", "ss", "pre_p") for Tx in ac.meta["temps"]) * W_PRE
    t_cell_wr = max(ac.get(kind_cell, v, Tx, "wtime", "sf", "t") for Tx in ac.meta["temps"])
    if design == "8T-RW":
        t_bl_rd = c_rbl * SENSE_FRAC_8T * v / i_weak
        t_pre_rd = c_rbl * v / i_pre
    else:
        t_bl_rd = c_bl * SWING_6T * v / i_weak
        t_pre_rd = c_bl * SWING_6T * v / i_pre
    t_bl_wr = c_bl * (v + nbl) / i_wd
    t_neg = 2 * t_cell_wr                  # BL is at -NBL only after it has reached 0 V and the boost has fired
    t_pulse = t_bl_wr + t_neg
    if ovr:                                # pulse verified by mc_disturb_tr.py: T0 at 0 V, then T_NBL at -NBL
        t_neg = ovr["tnbl"] * 1e-12
        t_pulse = t_bl_wr + ovr["t0"] * 1e-12 + t_neg
    t_pre_wr = c_bl * (v + nbl) / i_pre
    t_access = t_peri_rd + t_bl_rd
    t_cyc_rd = t_access + t_pre_rd
    t_cyc_wr = t_peri_wr + t_pulse + t_pre_wr
    t_cyc = max(t_cyc_rd, t_cyc_wr)
    out.update(I_read_nom_ss_uA=i_nom * 1e6, I_read_weak_ss_uA=i_weak * 1e6, t_cell_write_sf_ns=t_cell_wr * 1e9,
               t_periph_read_ns=t_peri_rd * 1e9, t_bitline_read_ns=t_bl_rd * 1e9, t_access_ns=t_access * 1e9,
               t_write_pulse_ns=t_pulse * 1e9, t_cycle_read_ns=t_cyc_rd * 1e9, t_cycle_write_ns=t_cyc_wr * 1e9,
               t_cycle_ns=t_cyc * 1e9, f_max_MHz=1e3 / (t_cyc * 1e9))
    # ---------------- column disturb (8T, NBL): energy and decay of a floating NBL level ----------------
    e_dist = 0.0
    if nbl > 0:
        i_dist_tt = ac.get(kind_cell, v, T, "nbl", "tt", "leak")
        i_dist_ff = ac.get(kind_cell, v, T, "nbl", "ff", "leak")
        if abs(nbl - nbl_meas) > 1e-6:     # not measured at this NBL: scale (estimate, flagged)
            f = NBL_SCALE_PER_50MV ** ((nbl - nbl_meas) / 0.05)
            i_dist_tt, i_dist_ff = i_dist_tt * f, i_dist_ff * f
            out["dist_current_note"] = f"scaled x{f:.2f} from the {nbl_meas*1e3:.0f} mV measurement (estimate)"
        i_col_ff = (rows - 1) * i_dist_ff
        e_dist = N_COLS * (rows - 1) * i_dist_tt * t_neg * (v + nbl)
        rate = i_col_ff / (c_bl + c_boost)                       # V/s: the boosted (floating) BL charges up
        dv_nbl = rate * t_neg
        out.update(I_dist_cell_ff_nA=i_dist_ff * 1e9, I_dist_col_ff_uA=i_col_ff * 1e6, C_boost_fF=c_boost * 1e15,
                   NBL_decay_mV=dv_nbl * 1e3, NBL_decay_frac=dv_nbl / nbl, NBL_decay_mV_per_ns=rate * 1e-6,
                   NBL_hold_max_ns_10pct=0.1 * nbl / rate * 1e9)
    e_wr = e_peri_wr + e_bl_wr + e_nbl_gen + e_wl_wr + e_dist
    out.update(E_read_pJ=e_rd * 1e12, E_read_fJ_per_bit=e_rd / N_COLS * 1e15,
               E_rd_periph_pJ=e_peri * 1e12, E_rd_bitline_pJ=e_bl_rd * 1e12, E_rd_wordline_pJ=e_wl_rd * 1e12,
               E_rd_sense_pJ=e_sa * 1e12,
               E_write_pJ=e_wr * 1e12, E_write_fJ_per_bit=e_wr / N_COLS * 1e15,
               E_wr_periph_pJ=e_peri_wr * 1e12, E_wr_bitline_pJ=e_bl_wr * 1e12, E_wr_nbl_gen_pJ=e_nbl_gen * 1e12,
               E_wr_wordline_pJ=e_wl_wr * 1e12, E_wr_col_disturb_pJ=e_dist * 1e12)
    # ---------------- leakage ----------------
    a_w, n_w, p_w = sz["ax"] / 1e3, sz["pd"] / 1e3, sz["pu"] / 1e3
    p_cells_cacti = BANK_BITS * VDD_CACTI * cacti_cell_leak_per_cell(design, a_w, n_w, p_w)
    p_peri_cacti = cac["leak_bank_mW"] * 1e-3 - p_cells_cacti          # per bank, W
    for corner in ("tt", "ff"):
        ion = ac.get("-", v, T, "ioff", corner)
        scale = ((ion["n"] + ion["p"]) / 2 * v) / (IOFF_CACTI * VDD_CACTI)
        p_peri = BANKS * p_peri_cacti * scale
        p_cell = ac.get(kind_cell, v, T, "cleak", corner, "p_avg")
        out[f"P_leak_cells_{corner}_uW"] = N_BITS * p_cell * 1e6
        out[f"P_leak_periph_{corner}_uW"] = p_peri * 1e6
        out[f"P_leak_total_{corner}_uW"] = (N_BITS * p_cell + p_peri) * 1e6
    out["P_periph_cacti_1V_mW_per_bank"] = p_peri_cacti * 1e3
    # ---------------- array checks ----------------
    worst_ratio, worst_where, nmax_min = float("inf"), "", float("inf")
    for corner in CORNERS:
        iw = ac.get(kind_cell, v, T, "iread", corner, "weak")
        il = ac.get(kind_cell, v, T, "bleak", corner, "worst_mean_mm")
        if math.isnan(iw) or math.isnan(il) or il <= 0:
            continue
        ratio = iw / ((rows - 1) * il)
        nmax = 1 + iw / (LEAK_MARGIN * il)
        if ratio < worst_ratio:
            worst_ratio, worst_where = ratio, corner
        nmax_min = min(nmax_min, nmax)
    out.update(read_vs_leak_ratio=worst_ratio, read_vs_leak_corner=worst_where, rows_max_leak=nmax_min,
               read_leak_ok=bool(worst_ratio >= LEAK_MARGIN))
    i_restore = N_COLS * c_bl * (v + nbl) / t_pre_wr          # average supply current while a written row is restored
    out.update(I_restore_mA=i_restore * 1e3, R_grid_max_ohm=(DROOP_FRAC * v) / i_restore,
               half_select="none (row-wide)" if design == "8T-RW" else "n/a (same organisation)")
    return out


def fmt(x, f="{:.3g}"):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "n/a"
    return f.format(x)


def table(rows_out, cols, title):
    lines = [f"\n=== {title} ==="]
    w = [max(len(c[0]), 9) for c in cols]
    lines.append("  ".join(c[0].rjust(wi) for c, wi in zip(cols, w)))
    for r in rows_out:
        lines.append("  ".join(fmt(r.get(c[1]), c[2] if len(c) > 2 else "{:.3g}").rjust(wi) if not isinstance(r.get(c[1]), str)
                               else r.get(c[1]).rjust(wi) for c, wi in zip(cols, w)))
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cacti", default="cacti_results.json")
    ap.add_argument("--array", default="array_char.json")
    ap.add_argument("--rows", type=int, default=128)
    ap.add_argument("--final", nargs=4, type=float, metavar=("VDD", "NBL_mV", "T0_ps", "TNBL_ps"), default=[0.45, 110, 50, 200],
                    help="8T-RW final design point from mc_disturb_tr.py (adds '8T-RW final' rows)")
    a = ap.parse_args()
    C = {r["case"]: r for r in load(a.cacti) if r.get("ok")}
    ac = AC(load(a.array))
    vdds = sorted(float(v) for v in ac.meta["points"])
    temps = ac.meta["temps"]
    res = []
    for design in ("8T-RW", "6T"):
        for rows in (64, 128, 256):
            cac = C.get(f"{design}_phys_{rows}r")
            if cac is None:
                continue
            for v in vdds:
                for T in temps:
                    try:
                        res.append(model_point(design, rows, v, T, cac, ac))
                    except Exception as e:
                        res.append(dict(design=design, rows=rows, vdd=v, temp_C=T, error=str(e)))
    fv, fn, ft0, ftn = a.final
    ovr = {"nbl": fn, "t0": ft0, "tnbl": ftn, "yield": "PASS 27C / FAIL 85C", "sigma": 6.14, "y128": 1.000}
    for rows in (64, 128, 256):
        cac = C.get(f"8T-RW_phys_{rows}r")
        for T in temps:
            try:
                res.append(model_point("8T-RW", rows, fv, T, cac, ac, ovr))
            except Exception as e:
                res.append(dict(design="8T-RW final", rows=rows, vdd=fv, temp_C=T, error=str(e)))
    keys = []
    for r in res:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open("macro_results.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=keys); wr.writeheader(); wr.writerows(res)
    txt = []
    if ac.meta.get("quick"):
        txt.append("WARNING: array_char.json is from a --quick run (not all corners / temperatures).")
    if "standin" in ac.meta.get("pdk", "").lower() or ac.meta.get("pdk", "").startswith("/tmp"):
        txt.append("WARNING: array_char.json was made with a STAND-IN PDK - these numbers are NOT FreePDK3D45 results.")
    hd = [r for r in res if r.get("rows") == a.rows and "error" not in r]
    T0 = temps[0]
    head = [r for r in hd if r["temp_C"] == T0]
    txt.append(table(head, [("design", "design", "{}"), ("VDD", "vdd", "{:.2f}"), ("NBL", "nbl_mV", "{:.0f}"),
                            ("yield", "yield_status", "{}"), ("area mm2", "area_mm2", "{:.3f}"), ("eff %", "efficiency_pct", "{:.1f}"),
                            ("E_rd pJ", "E_read_pJ", "{:.2f}"), ("fJ/b rd", "E_read_fJ_per_bit", "{:.1f}"),
                            ("E_wr pJ", "E_write_pJ", "{:.2f}"), ("fJ/b wr", "E_write_fJ_per_bit", "{:.1f}"),
                            ("t_acc ns", "t_access_ns", "{:.2f}"), ("t_cyc ns", "t_cycle_ns", "{:.2f}"), ("fmax MHz", "f_max_MHz", "{:.0f}"),
                            ("Pleak tt uW", "P_leak_total_tt_uW", "{:.1f}"), ("Pleak ff uW", "P_leak_total_ff_uW", "{:.1f}")],
                      f"MACRO 128 KB, {a.rows} rows x 128 cols, TT energy, SS timing, leakage at {T0} C"))
    for T in temps[1:]:
        txt.append(table([r for r in hd if r["temp_C"] == T],
                         [("design", "design", "{}"), ("VDD", "vdd", "{:.2f}"), ("Pleak tt uW", "P_leak_total_tt_uW", "{:.1f}"),
                          ("Pleak ff uW", "P_leak_total_ff_uW", "{:.1f}"), ("cells ff uW", "P_leak_cells_ff_uW", "{:.1f}"),
                          ("periph ff uW", "P_leak_periph_ff_uW", "{:.1f}"), ("E_wr pJ", "E_write_pJ", "{:.2f}")],
                         f"leakage at {T} C"))
    txt.append(table(head, [("design", "design", "{}"), ("VDD", "vdd", "{:.2f}"),
                            ("rd periph", "E_rd_periph_pJ", "{:.2f}"), ("rd BL", "E_rd_bitline_pJ", "{:.2f}"),
                            ("rd WL", "E_rd_wordline_pJ", "{:.2f}"), ("rd SA", "E_rd_sense_pJ", "{:.2f}"),
                            ("wr periph", "E_wr_periph_pJ", "{:.2f}"), ("wr BL", "E_wr_bitline_pJ", "{:.2f}"),
                            ("wr NBLgen", "E_wr_nbl_gen_pJ", "{:.3f}"), ("wr WL", "E_wr_wordline_pJ", "{:.2f}"),
                            ("wr disturb", "E_wr_col_disturb_pJ", "{:.4f}")], f"energy breakdown [pJ per 128-bit access], {a.rows} rows"))
    txt.append(table(head, [("design", "design", "{}"), ("VDD", "vdd", "{:.2f}"), ("C_RBL fF", "C_RBL_fF", "{:.1f}"),
                            ("C_BL fF", "C_BL_fF", "{:.1f}"), ("Ird nom uA", "I_read_nom_ss_uA", "{:.3f}"),
                            ("Ird weak uA", "I_read_weak_ss_uA", "{:.4f}"), ("t_BL ns", "t_bitline_read_ns", "{:.2f}"),
                            ("t_peri ns", "t_periph_read_ns", "{:.2f}"), ("t_wcell ns", "t_cell_write_sf_ns", "{:.3f}"),
                            ("t_pulse ns", "t_write_pulse_ns", "{:.2f}"), ("rd cyc", "t_cycle_read_ns", "{:.2f}"),
                            ("wr cyc", "t_cycle_write_ns", "{:.2f}")], f"timing [SS corner], {a.rows} rows"))
    for T in temps:
        txt.append(table([r for r in res if r.get("design") == "8T-RW" and r.get("temp_C") == T and "error" not in r],
                         [("rows", "rows", "{:.0f}"), ("VDD", "vdd", "{:.2f}"), ("Iw/(R-1)Il", "read_vs_leak_ratio", "{:.2f}"),
                          ("at", "read_vs_leak_corner", "{}"), ("R_max", "rows_max_leak", "{:.0f}"),
                          ("read ok", "read_leak_ok", "{}"), ("Idist col uA", "I_dist_col_ff_uA", "{:.3f}"),
                          ("NBL decay mV", "NBL_decay_mV", "{:.2f}"), ("mV/ns", "NBL_decay_mV_per_ns", "{:.0f}"),
                          ("hold<10% ns", "NBL_hold_max_ns_10pct", "{:.3f}"), ("I_restore mA", "I_restore_mA", "{:.2f}"),
                          ("R_grid max", "R_grid_max_ohm", "{:.1f}"), ("area mm2", "area_mm2", "{:.3f}"),
                          ("E_rd pJ", "E_read_pJ", "{:.2f}"), ("t_acc ns", "t_access_ns", "{:.2f}")],
                         f"8T-RW array checks vs rows per bitline, {T} C (leakage: worst corner; R_max from LEAK_MARGIN = {LEAK_MARGIN})"))
    errs = [r for r in res if "error" in r]
    if errs:
        txt.append(f"\n{len(errs)} points failed: " + "; ".join(f"{e['design']} {e['rows']} {e['vdd']} {e['temp_C']}: {e['error']}" for e in errs[:5]))
    s = "\n".join(txt)
    print(s)
    open("macro_summary.txt", "w").write(s + "\n")
    print("\n-> macro_results.csv, macro_summary.txt")


if __name__ == "__main__":
    main()
