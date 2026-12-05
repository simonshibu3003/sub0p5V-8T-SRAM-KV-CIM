#!/usr/bin/env python3
"""
Add the step-7 sheets to SRAM_specs_6T_8T.xlsx:  "Monte Carlo", "CACTI array", "8T final spec".
Run AFTER build_workbook.py (which rebuilds the four step 1-4 sheets and would drop these).

    python3 add_step7_sheets.py --wb ../workbook/SRAM_specs_6T_8T.xlsx
(from the step7_array folder; reads cell_areas.json, cacti_results.json, array_char.json, macro_results.csv and
 disturb_tr_out/*.json, and needs mc_disturb_tr.py alongside for its p_of()).
Conventions as in build_workbook.py: blue = hard-coded simulation / tool results, black = formulas,
green = links to the step 1-4 sheets, yellow fill = key inputs.
"""
import os, sys, json, csv, math, argparse
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter as CL
from openpyxl.worksheet.properties import PageSetupProperties
from openpyxl.formatting.rule import FormulaRule

FN = "Arial"
f_norm = Font(name=FN, size=10)
f_bold = Font(name=FN, size=10, bold=True)
f_in = Font(name=FN, size=10, color="0000FF")
f_link = Font(name=FN, size=10, color="008000")
f_hdr = Font(name=FN, size=10, bold=True, color="FFFFFF")
f_title = Font(name=FN, size=14, bold=True)
f_sec = Font(name=FN, size=12, bold=True)
f_grey = Font(name=FN, size=10, color="808080")
fill_hdr = PatternFill("solid", fgColor="1F3864")
fill_sec = PatternFill("solid", fgColor="D9E1F2")
fill_key = PatternFill("solid", fgColor="FFFF00")
fill_pass = PatternFill("solid", fgColor="C6EFCE")
fill_fail = PatternFill("solid", fgColor="FFC7CE")
thin = Side(style="thin", color="999999")
box = Border(left=thin, right=thin, top=thin, bottom=thin)
ctr = Alignment(horizontal="center", vertical="center", wrap_text=True)
LEFT = Alignment(horizontal="left", vertical="center", wrap_text=False)
LEFTW = Alignment(horizontal="left", vertical="center", wrap_text=True)


def put(ws, r, c, v, font=f_norm, fmt=None, fill=None, al=None, border=True):
    cell = ws.cell(row=r, column=c, value=v)
    cell.font = font
    if fmt:
        cell.number_format = fmt
    if fill:
        cell.fill = fill
    cell.alignment = al or Alignment(horizontal="center", vertical="center")
    if border:
        cell.border = box
    return cell


def text(ws, r, c, v, font=f_norm):
    return put(ws, r, c, v, font, al=LEFT, border=False)


def header(ws, r, c0, labels, height=42):
    for i, h in enumerate(labels):
        put(ws, r, c0 + i, h, f_hdr, fill=fill_hdr, al=ctr)
    ws.row_dimensions[r].height = height


def section(ws, r, title, ncols=14):
    for c in range(1, ncols + 1):
        ws.cell(row=r, column=c).fill = fill_sec
    text(ws, r, 1, title, f_sec)
    return r + 1


def finish(ws, widths):
    for c, w in widths.items():
        ws.column_dimensions[c].width = w
    ws.sheet_view.showGridLines = False
    ws.page_setup.orientation = "landscape"
    ws.sheet_properties.pageSetUpPr = PageSetupProperties(fitToPage=True)
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0


def ref(ws, r, c, absolute=True, sheet=True):
    a = f"${CL(c)}${r}" if absolute else f"{CL(c)}{r}"
    return f"'{ws.title}'!{a}" if sheet else a


SIG = "-NORMSINV({p})"                         # sigma-equivalent of a probability
YLD = "(1-{p})^{bits}"


# ===================================================================================== data
def load(args):
    D = {}
    D["areas"] = json.load(open(os.path.join(args.dir, "cell_areas.json")))
    D["cacti"] = {r["case"]: r for r in json.load(open(os.path.join(args.dir, "cacti_results.json"))) if r.get("ok")}
    D["ac"] = json.load(open(os.path.join(args.dir, "array_char.json")))
    D["macro"] = list(csv.DictReader(open(os.path.join(args.dir, "macro_results.csv"))))
    sys.path.insert(0, args.dir)
    import mc_disturb_tr as dtr
    D["dtr_mod"] = dtr
    out = os.path.join(args.dir, "disturb_tr_out")
    D["dtr"] = {fn[:-5]: json.load(open(os.path.join(out, fn))) for fn in os.listdir(out) if fn.endswith(".json")}
    return D


# Monte Carlo results transcribed from the hand-off RESULTS_TABLES.md (your mc_sram.py / mc_assist.py runs)
MC_SRAM = {   # design: {A_VT: [sigma @ 0.35, 0.40, 0.45, 0.50]}
    "6T 90/120/180, no assist":          {1: [2.53, 3.26, 4.28, 5.56], 2: [0.94, 1.40, 1.97, 2.64], 3: [0.18, 0.59, 1.09, 1.57], 4: [-0.33, 0.07, 0.50, 0.93]},
    "6T-A 90/90/180, UD + NBL (sec. D)": {1: [4.68, 4.84, 4.68, 4.87], 2: [2.19, 2.35, 2.17, 2.27], 3: [1.30, 1.33, 1.26, 1.33], 4: [0.74, 0.75, 0.69, 0.76]},
    "8T 90/180/90, no assist, half-select": {1: [2.65, 3.58, 4.40, 5.08], 2: [1.08, 1.55, 1.99, 2.36], 3: [0.40, 0.74, 1.10, 1.39], 4: [-0.11, 0.22, 0.55, 0.84]},
    "8T 90/180/90, no assist, row-wide":    {1: [5.03, 6.04, 7.50, 9.34], 2: [2.39, 2.89, 3.65, 4.59], 3: [1.46, 1.80, 2.32, 2.97], 4: [0.96, 1.25, 1.64, 2.14]},
    "8T-HS-A 90/90/180, UD+NBL+RB":       {1: [4.67, 4.83, 4.68, 4.87], 2: [2.17, 2.27, 2.17, 2.27], 3: [1.28, 1.34, 1.26, 1.32], 4: [0.73, 0.76, 0.69, 0.77]},
    "8T-RW-A 90/180/90, RB only":         {1: [5.01, 6.04, 7.52, 9.36], 2: [2.35, 2.90, 3.66, 4.61], 3: [1.43, 1.82, 2.35, 3.01], 4: [0.94, 1.25, 1.67, 2.18]},
}
MC_ASSIST = [  # circuit, VDD, UD, NBL, screen sigma (not quotable), IS sigma
    ("8T row-wide 90/180/90", 0.35, 0, 70, 3.51, 3.16), ("8T row-wide 90/180/90", 0.40, 0, 90, 4.36, 3.63),
    ("8T row-wide 90/180/90", 0.45, 0, 70, 4.65, 5.17), ("8T row-wide 90/180/90", 0.45, 0, 100, 5.48, 4.30),
    ("8T row-wide 90/180/90", 0.50, 0, 80, 5.71, 5.93), ("8T row-wide 90/180/90", 0.50, 0, 110, 6.55, 5.04),
    ("6T 90/90/180 row-wide", 0.45, 175, 140, 4.36, 3.38), ("6T 90/90/180 row-wide", 0.50, 75, 130, 4.60, 4.41),
    ("6T 90/90/180 row-wide", 0.50, 175, 160, 5.24, 3.67), ("6T 90/120/180 row-wide", 0.40, 175, 110, 3.90, 3.11),
    ("6T 90/120/180 row-wide", 0.45, 100, 120, 4.60, 3.85), ("6T 90/120/180 row-wide", 0.50, 125, 140, 5.64, 4.23),
    ("6T 90/120/180 shared-WL", 0.45, 50, 140, 3.64, 3.22), ("6T 90/120/180 shared-WL", 0.50, 75, 160, 4.47, 3.63),
    ("6T 90/90/180 shared-WL", 0.50, 50, 170, 4.22, 3.42), ("8T half-select 90/90/180", 0.50, 50, 170, 4.22, 3.42),
]

FINAL = dict(vdd=0.45, nbl=110, t0=50, tnbl=200, temp=27)


# ===================================================================================== Monte Carlo sheet
def sheet_mc(wb, D, A):
    ws = wb.create_sheet("Monte Carlo")
    text(ws, 1, 1, "Monte Carlo with mismatch (recipe step 5) and the time-limited column-disturb check", f_title)
    text(ws, 2, 1, "Pelgrom mismatch, independent Vth shift per transistor; mean-shift importance sampling around the most probable failure point (HL-RF); FreePDK3D45 VTG, ngspice")
    text(ws, 4, 1, "Bits in the macro", f_bold); put(ws, 4, 2, 1048576, f_in, "#,##0", fill_key)
    text(ws, 4, 3, "128 KB = 1,048,576 cells (no repair assumed)")
    text(ws, 5, 1, "Yield target", f_bold); put(ws, 5, 2, 0.99, f_in, "0.0%", fill_key)
    text(ws, 5, 3, "your criterion: 128 KB macro yield >= 99 %")
    text(ws, 6, 1, "Required P_cell", f_bold); put(ws, 6, 2, "=1-$B$5^(1/$B$4)", f_norm, "0.00E+00")
    text(ws, 6, 3, "largest per-cell failure probability that still meets the target")
    text(ws, 7, 1, "Required sigma", f_bold); put(ws, 7, 2, "=-NORMSINV($B$6)", f_norm, "0.00")
    text(ws, 7, 3, "sigma-equivalent of the required P_cell (cells >= this are shaded green below)")
    A["req_sigma"] = "'Monte Carlo'!$B$7"
    A["bits"] = "'Monte Carlo'!$B$4"; A["target"] = "'Monte Carlo'!$B$5"
    notes = ["NOTES",
             "Sigma-equivalent = -NORMSINV(P_cell); Y128 = (1 - P_cell)^bits. P_cell = sum of the failure events of one cell (each counted for its symmetric copies).",
             "Events: hold (SNM lobe, FS), read/half-select stability (FS; none for the row-wide 8T), write (SF), column disturb (unselected cell in a written column, FS).",
             "Section A/B: transcribed from your mc_sram.py and mc_assist.py runs (RESULTS_TABLES.md, sections E and F). N_MC = N_IS = 1000 (mc_sram), N_IS = 500 (mc_assist).",
             "Section C: mc_disturb_tr.py (1 Dec 2026), N_IS = 500 per event, seed 20261201. Probabilities for every NBL level come from ONE importance-sampling run per event",
             "   (proposal centred on the most probable failure point at NBL 70 mV), re-weighted per level; ESS = effective sample size of that estimate (< 30 = less reliable).",
             "A_VT = 2.4 mV*um (45 nm line of your lecture slide) is an extrapolation: results move strongly with it (section A shows A_VT = 1 to 4)."]
    r = 9
    for i, n in enumerate(notes):
        text(ws, r + i, 1, n, f_bold if i == 0 else f_norm)
    r += len(notes) + 1

    # ---- A
    r = section(ws, r, "A.  mc_sram.py - sigma-equivalent of P_cell vs A_VT and VDD (assists sized for an 80 mV margin, sec. D)")
    header(ws, r, 1, ["Design", "A_VT\n(mV*um)", "0.35 V", "0.40 V", "0.45 V", "0.50 V", "Y128 @\n0.50 V"]); r += 1
    first = r
    for dsg, tab in MC_SRAM.items():
        for avt, vals in tab.items():
            put(ws, r, 1, dsg, f_norm, al=LEFT); put(ws, r, 2, avt, f_in, "0")
            for j, v in enumerate(vals):
                c = put(ws, r, 3 + j, v, f_in, "0.00")
            put(ws, r, 7, f"=IF(NORMSDIST(-F{r})*$B$4>700,0,(1-NORMSDIST(-F{r}))^$B$4)", f_norm, "0.000")
            r += 1
    ws.conditional_formatting.add(f"C{first}:F{r-1}", FormulaRule(formula=[f"C{first}>=$B$7"], fill=fill_pass))
    text(ws, r, 1, "6T-A, A_VT 2, 0.40 V: 100-sample quick value, to be recomputed (python3 mc_sram.py --design 6T-A --vdd 0.40 --avt 2 --redo).", f_grey)
    r += 2

    # ---- B
    r = section(ws, r, "B.  mc_assist.py - assist sweep with mismatch, A_VT = 2.4 mV*um, importance-sampling-verified points (static disturb test)")
    header(ws, r, 1, ["Circuit", "VDD (V)", "UD (mV)", "NBL (mV)", "Screen sigma\n(not quotable)", "IS sigma", "P_cell", "Y128", "Pass"]); r += 1
    first = r
    for circ, v, ud, nbl, scr, isg in MC_ASSIST:
        put(ws, r, 1, circ, f_norm, al=LEFT); put(ws, r, 2, v, f_in, "0.00"); put(ws, r, 3, ud, f_in, "0"); put(ws, r, 4, nbl, f_in, "0")
        put(ws, r, 5, scr, f_grey, "0.00"); put(ws, r, 6, isg, f_in, "0.00")
        put(ws, r, 7, f"=NORMSDIST(-F{r})", f_norm, "0.00E+00")
        put(ws, r, 8, f"=IF(G{r}*$B$4>700,0,(1-G{r})^$B$4)", f_norm, "0.000")
        put(ws, r, 9, f'=IF(H{r}>=$B$5,"PASS","")', f_norm)
        if (circ, v, nbl) == ("8T row-wide 90/180/90", 0.45, 70):
            A["static_045"] = f"'Monte Carlo'!$F${r}"
        r += 1
    ws.conditional_formatting.add(f"I{first}:I{r-1}", FormulaRule(formula=[f'I{first}="PASS"'], fill=fill_pass))
    text(ws, r, 1, "Limiting event in every verified row: column disturb. Static test = BL held at -NBL indefinitely (pessimistic for a short write pulse) - see section C.", f_grey)
    r += 2

    # ---- C
    r = section(ws, r, "C.  mc_disturb_tr.py - 8T row-wide 90/180/90 at VDD = 0.45 V: transient write + column disturb with a finite NBL pulse")
    text(ws, r, 1, "BL waveform: VDD -> 0 V (30 ps) -> held T0 = 50 ps -> -NBL (20 ps) -> held T_NBL -> back to VDD; selected cell: WL on for the whole low phase (SF); unselected cell: WL = 0 (FS).")
    r += 1
    text(ws, r, 1, "P_cell = 2 x P_hold + 2 x P_write + P_dist. STATIC rows reproduce mc_assist.py (5.17 sigma at NBL 70 mV, 27 C) - the validation of the new script.")
    r += 2
    dtr, mod = D["dtr"], D["dtr_mod"]
    for T in (27, 85):
        hk = f"v450_T{T}_hold_n500"
        if hk not in dtr:
            continue
        text(ws, r, 1, f"{T} C", f_sec)
        text(ws, r, 3, "P_hold per lobe:", f_bold)
        put(ws, r, 5, dtr[hk]["p"], f_in, "0.00E+00")
        hold_cell = f"$E${r}"
        text(ws, r, 6, f"(MPP beta {dtr[hk]['beta']:.2f})")
        r += 1
        variants = [("STATIC (mc_assist-style)", f"v450_T{T}_write_dc_n500", f"v450_T{T}_dist_dc_n500", None)]
        for tn in (50, 100, 200):
            variants.append((f"TRANSIENT, T_NBL {tn} ps", f"v450_T{T}_write_tr_t{tn}_z50_n500", f"v450_T{T}_dist_tr_t{tn}_z50_n500", tn))
        for name, wk, dk, tn in variants:
            if wk not in dtr or dk not in dtr:
                continue
            rw, rd = dtr[wk], dtr[dk]
            header(ws, r, 1, [name, "NBL (mV)", "P_write", "ESS\nwrite", "P_dist", "ESS\ndist", "P_cell", "Sigma", "Y128", "Pass"], 30)
            put(ws, r, 12, f"nominal: write needs NBL >= {rw['q_nominal']*1e3:.1f} mV; disturb flips at >= {rd['q_nominal']*1e3:.1f} mV; MPP beta write {rw['beta']:.2f}, dist {rd['beta']:.2f}",
                f_grey, al=LEFT, border=False)
            r += 1
            first = r
            for n_mv in mod.SCAN[0.45]:
                pw, ew, _ = mod.p_of(rw, n_mv / 1e3)
                pd, ed, _ = mod.p_of(rd, n_mv / 1e3)
                put(ws, r, 1, "", f_norm)
                put(ws, r, 2, n_mv, f_in, "0")
                put(ws, r, 3, pw, f_in, "0.00E+00"); put(ws, r, 4, ew, f_in, "0")
                put(ws, r, 5, pd, f_in, "0.00E+00"); put(ws, r, 6, ed, f_in, "0")
                put(ws, r, 7, f"=MIN(1,2*{hold_cell}+2*C{r}+E{r})", f_norm, "0.00E+00")
                put(ws, r, 8, f"=-NORMSINV(G{r})", f_norm, "0.00")
                put(ws, r, 9, f"=IF(G{r}*$B$4>700,0,(1-G{r})^$B$4)", f_norm, "0.000")
                put(ws, r, 10, f'=IF(I{r}>=$B$5,"PASS","")', f_norm)
                if tn == FINAL["tnbl"] and n_mv == FINAL["nbl"]:
                    A[f"mc_{T}"] = dict(hold=f"'Monte Carlo'!{hold_cell}", write=f"'Monte Carlo'!$C${r}", dist=f"'Monte Carlo'!$E${r}",
                                        pcell=f"'Monte Carlo'!$G${r}", sigma=f"'Monte Carlo'!$H${r}", y=f"'Monte Carlo'!$I${r}",
                                        ess=f"'Monte Carlo'!$D${r}")
                    for c in range(2, 11):
                        ws.cell(row=r, column=c).fill = fill_key
                r += 1
            ws.conditional_formatting.add(f"J{first}:J{r-1}", FormulaRule(formula=[f'J{first}="PASS"'], fill=fill_pass))
            r += 1
        r += 1
    text(ws, r, 1, "Yellow rows = the chosen design point (NBL 110 mV, T_NBL 200 ps). It passes at 27 C and misses at 85 C.", f_bold)
    r += 1
    text(ws, r, 1, "NBL here is an ideal source; a capacitively boosted, floating BL decays during the pulse (see 'CACTI array', section F) - design the boost for >= 120 mV.", f_grey)
    finish(ws, {"A": 34, "B": 10, "C": 12, "D": 10, "E": 12, "F": 10, "G": 12, "H": 10, "I": 10, "J": 9, "K": 4, "L": 12})
    ws.freeze_panes = "A8"
    return ws


# ===================================================================================== CACTI sheet
def sheet_cacti(wb, D, A):
    ws = wb.create_sheet("CACTI array")
    text(ws, 1, 1, "Array organisation and CACTI-style macro model (recipe step 7): 128 KB KV-cache tile", f_title)
    text(ws, 2, 1, "CACTI 7.0.3 (45 nm itrs-hp periphery, 1.0 V, 300 K) with the rule-based cell geometry + ngspice array effects on FreePDK3D45 VTG (array_char.py) -> macro_model.py")
    notes = ["NOTES",
             "Organisation: 128 KB = 4 banks x 32 KB, 128-bit word; subarray 128 columns x R rows; an access activates ONE row of ONE subarray and reads/writes all 128 cells (row-wide: no half-select).",
             "CACTI's own optimum (512 rows, 4:1 sense-amp mux) is not row-wide; its mux-free 128-bit option has 32-column subarrays (22 % efficiency). So the 'phys' runs (128-column subarrays) give",
             "   geometry, area and periphery (decoder, H-tree, output driver); bitline / wordline / sense energy and timing of the one accessed row are rebuilt from SPICE in macro_model.py.",
             "Scaling to low VDD: CACTI energy x (VDD/1 V)^2; delay x FO4_VTG(VDD, SS, worse temperature) / 9.063 ps (CACTI FO4); periphery leakage x Ioff_VTG*VDD / (2.8e-7 A/um * 1 V).",
             "Periphery on the same supply as the array (single rail, your choice). Timing at the SS corner, energy with TT capacitances, leakage at TT and FF.",
             "CACTI quirks handled: '-single ended read ports' is never parsed (written as '-single ended:read:ports 1'); wire signalling 'fullswing' asserts, 'default' used.",
             "Assumptions (macro_model.py): write driver and precharge 0.5 um; 1.5 fF extra per bitline; 8T RBL sensed at VDD/2 with full-swing recharge of half the columns; RWL boost rail ideal."]
    r = 4
    for i, n in enumerate(notes):
        text(ws, r + i, 1, n, f_bold if i == 0 else f_norm)
    r += len(notes) + 1

    # ---- A: cell area from rules (formulas)
    r = section(ws, r, "A.  Bitcell area from FreePDK45 rules (techfile/spacing.txt), thin-cell topology - estimate, no drawn layout")
    header(ws, r, 1, ["Rule", "Value (nm)", "Rule name"]); r += 1
    rules = [("Poly width", 50, "POLY1.WIDTH"), ("Poly to contact", 35, "POLY1.SPACING.CONTACT"), ("Contact width", 65, "CONTACT.WIDTH"),
             ("Active spacing", 80, "DIFF.SPACING"), ("Field poly to active", 50, "DIFF.SPACING.POLY1"),
             ("Gate endcap", 55, "POLY1.ENCLOSURE.DIFF"), ("Well enclosure of active", 55, "NWELL/PWELL.ENCLOSURE.DIFF")]
    R = {}
    for name, v, rn in rules:
        put(ws, r, 1, name, f_norm, al=LEFT); put(ws, r, 2, v, f_in, "0"); put(ws, r, 3, rn, f_grey, al=LEFT)
        R[name] = f"$B${r}"; r += 1
    put(ws, r, 1, "Contacted poly pitch", f_bold, al=LEFT)
    put(ws, r, 2, f"={R['Poly width']}+2*{R['Poly to contact']}+{R['Contact width']}", f_norm, "0")
    cpp = f"$B${r}"; r += 2
    header(ws, r, 1, ["Cell", "PU (nm)", "AX (nm)", "PD (nm)", "Read stack\n(nm)", "Height\n(nm)", "Width\n(nm)", "Area\n(um^2)", "Area\n(F^2, F=45 nm)", "vs 6T"]); r += 1
    w_f = (f"={R['Active spacing']}+2*MAX(C{{r}},D{{r}})+4*{R['Well enclosure of active']}+2*B{{r}}"
           f"+MAX({R['Active spacing']},{R['Gate endcap']}+{R['Field poly to active']})+IF(E{{r}}>0,{R['Active spacing']}+E{{r}},0)")
    rows_cell = {}
    for name, link, (pu, ax, pd, rd) in (("8T-RW (chosen)", True, (90, 180, 90, 180)), ("6T 90/120/180 (baseline)", False, (90, 120, 180, 0))):
        put(ws, r, 1, name, f_bold if link else f_norm, al=LEFT)
        if link:
            for j, col in enumerate(("A", "B", "C", "D")):
                put(ws, r, 2 + j, f"='8T with assist'!{col}82", f_link, "0")
        else:
            for j, v in enumerate((pu, ax, pd, rd)):
                put(ws, r, 2 + j, v, f_in, "0")
        put(ws, r, 6, f"=2*{cpp}", f_norm, "0")
        put(ws, r, 7, w_f.format(r=r), f_norm, "0")
        put(ws, r, 8, f"=F{r}*G{r}/1E6", f_norm, "0.000")
        put(ws, r, 9, f"=H{r}/0.045^2", f_norm, "0")
        rows_cell[name] = r
        r += 1
    r8, r6 = rows_cell["8T-RW (chosen)"], rows_cell["6T 90/120/180 (baseline)"]
    put(ws, r8, 10, f"=H{r8}/H{r6}", f_norm, "0.00"); put(ws, r6, 10, 1, f_norm, "0.00")
    A["cell_h"], A["cell_w"], A["cell_a"], A["cell_ratio"] = (f"'CACTI array'!$F${r8}", f"'CACTI array'!$G${r8}",
                                                             f"'CACTI array'!$H${r8}", f"'CACTI array'!$J${r8}")
    text(ws, r, 1, "Height = 2 contacted poly pitches (two gate rows; BL/GND contacts shared with the mirrored neighbour). Width = n-strip | well gap | p-strip | gap | p-strip | well gap | n-strip (+ read-stack strip).", f_grey)
    r += 1
    text(ws, r, 1, "Logic rules, not SRAM pushed rules: a foundry cell would be smaller. Same values are in cell_areas.json and were patched into CACTI's tech_params/45nm.dat.", f_grey)
    r += 2

    # ---- B: CACTI organisations
    r = section(ws, r, "B.  CACTI 7 results at 1.0 V, 300 K (real CACTI output, 128 KB, 4 banks, 128-bit word)")
    header(ws, r, 1, ["Run", "Cell", "Rows per\nbitline", "Columns per\nsubarray", "Area\n(mm^2)", "Array\nefficiency", "Height\n(mm)", "Width\n(mm)",
                      "Access\n(ns)", "Cycle\n(ns)", "Read E\n(pJ)", "Write E\n(pJ)", "Leakage\n(mW/bank)", "Row-wide?"]); r += 1
    C = D["cacti"]
    order = [("phys_64r", "128 cols x 64 rows"), ("phys_128r", "128 cols x 128 rows (CHOSEN)"), ("phys_256r", "128 cols x 256 rows"),
             ("cacti_rw_128r", "CACTI mux-free (32 cols)"), ("opt", "CACTI optimum (4:1 mux)")]
    for design in ("8T-RW", "6T"):
        for key, label in order:
            c = C.get(f"{design}_{key}")
            if not c:
                continue
            chosen = design == "8T-RW" and key == "phys_128r"
            put(ws, r, 1, label if (design == "8T-RW" or "CHOSEN" not in label) else label.replace(" (CHOSEN)", ""),
                f_bold if chosen else f_norm, al=LEFT)
            put(ws, r, 2, design, f_norm)
            vals = [(c["rows_per_bitline"], "0"), (c["cols_per_subarray"], "0"), (c["area_mm2"], "0.000"), (c["efficiency_pct"] / 100, "0.0%"),
                    (c["height_mm"], "0.000"), (c["width_mm"], "0.000"), (c["access_ns"], "0.000"), (c["cycle_ns"], "0.000"),
                    (c["E_read_nJ"] * 1e3, "0.0"), (c["E_write_nJ"] * 1e3, "0.0"), (c["leak_bank_mW"], "0.0")]
            for j, (v, fmt) in enumerate(vals):
                put(ws, r, 3 + j, v, f_in, fmt, fill_key if chosen else None)
            put(ws, r, 14, "no (mux)" if key == "opt" else "yes", f_norm)
            if chosen:
                A["area"], A["eff"], A["mh"], A["mw"] = (f"'CACTI array'!$E${r}", f"'CACTI array'!$F${r}", f"'CACTI array'!$G${r}", f"'CACTI array'!$H${r}")
            r += 1
    text(ws, r, 1, "1.0 V timing/energy here are CACTI's own (itrs-hp devices); the low-VDD numbers in section D use the measured VTG devices instead.", f_grey)
    r += 2
    c = C["8T-RW_phys_128r"]
    r = section(ws, r, "C.  CACTI components of the chosen organisation (8T-RW, 128 x 128), 1.0 V - the parts macro_model.py keeps and scales")
    header(ws, r, 1, ["Component", "Value", "Unit", "Used as"]); r += 1
    comps = [("Decoder energy", c["E_dec_nJ"] * 1e3, "pJ", "x VDD^2"), ("H-tree energy (address + data, 4 banks)", c["E_htree_nJ"] * 1e3, "pJ", "x VDD^2"),
             ("Sub-array output driver energy", c["E_subarr_drv_nJ"] * 1e3, "pJ", "x VDD^2 (read)"),
             ("H-tree input delay", c["t_htree_in_ns"], "ns", "x FO4 ratio"), ("Decoder + wordline delay", c["t_dec_wl_ns"], "ns", "x FO4 ratio"),
             ("Sense-amp delay", c["t_sa_ns"], "ns", "x FO4 ratio"), ("H-tree output delay", c["t_htree_out_ns"], "ns", "x FO4 ratio"),
             ("Bank leakage (cells + periphery)", c["leak_bank_mW"], "mW", "periphery part x Ioff ratio"),
             ("CACTI FO4 (itrs-hp, 1.0 V)", 9.063, "ps", "delay reference"), ("CACTI Ioff (n = p, 300 K)", 0.28, "uA/um", "leakage reference")]
    for name, v, u, used in comps:
        put(ws, r, 1, name, f_norm, al=LEFT); put(ws, r, 2, v, f_in, "0.000"); put(ws, r, 3, u, f_norm); put(ws, r, 4, used, f_grey, al=LEFT); r += 1
    r += 1

    # ---- D: low-VDD macro
    r = section(ws, r, "D.  Macro model at low VDD (macro_model.py, 128 rows): area, energy per 128-bit access, timing (SS), leakage")
    header(ws, r, 1, ["Design", "VDD (V)", "Temp (C)", "NBL (mV)", "Yield\n(MC)", "Read E\n(pJ)", "Read\n(fJ/bit)", "Write E\n(pJ)", "Write\n(fJ/bit)",
                      "Access\n(ns)", "Cycle\n(ns)", "f_max\n(MHz)", "Leakage TT\n(uW)", "Leakage FF\n(uW)", "Read E + leak\nper cycle (pJ)"], 44); r += 1
    first = r
    def mrow(m):
        return [(m["design"], None), (float(m["vdd"]), "0.00"), (int(float(m["temp_C"])), "0"), (float(m["nbl_mV"]), "0"), (m["yield_status"], None),
                (float(m["E_read_pJ"]), "0.00"), (float(m["E_read_fJ_per_bit"]), "0.0"), (float(m["E_write_pJ"]), "0.00"), (float(m["E_write_fJ_per_bit"]), "0.0"),
                (float(m["t_access_ns"]), "0.00"), (float(m["t_cycle_ns"]), "0.00"), (float(m["f_max_MHz"]), "0.0"),
                (float(m["P_leak_total_tt_uW"]), "#,##0"), (float(m["P_leak_total_ff_uW"]), "#,##0")]
    sel = [m for m in D["macro"] if m.get("rows") == "128" and m.get("E_read_pJ")]
    sel.sort(key=lambda m: (0 if m["design"] == "8T-RW final" else 1 if m["design"] == "8T-RW" else 2, float(m["vdd"]), float(m["temp_C"])))
    for m in sel:
        fin = m["design"] == "8T-RW final"
        for j, (v, fmt) in enumerate(mrow(m)):
            put(ws, r, 1 + j, v, f_in if j > 0 else (f_bold if fin else f_norm), fmt, fill_key if fin else None,
                al=LEFT if j == 0 else None)
        put(ws, r, 15, f"=F{r}+M{r}*K{r}/1000", f_norm, "0.0")
        if fin:
            T = int(float(m["temp_C"]))
            A[f"macro_{T}"] = {k: f"'CACTI array'!${col}${r}" for k, col in
                               dict(erd="F", erdb="G", ewr="H", ewrb="I", tacc="J", tcyc="K", fmax="L", ltt="M", lff="N", etot="O").items()}
        r += 1
    ws.conditional_formatting.add(f"E{first}:E{r-1}", FormulaRule(formula=[f'LEFT(E{first},4)="PASS"'], fill=fill_pass))
    ws.conditional_formatting.add(f"E{first}:E{r-1}", FormulaRule(formula=[f'LEFT(E{first},4)="FAIL"'], fill=fill_fail))
    text(ws, r, 1, "'8T-RW final' = 0.45 V, NBL 110 mV, write pulse 50 ps at 0 V + 200 ps at -NBL (the Monte Carlo design point). 'Read E + leak per cycle' = read energy + TT leakage x cycle time.", f_grey)
    r += 1
    text(ws, r, 1, "6T rows: reference only - same organisation, unassisted; the 6T fails the yield target at every sub-0.5 V point. 'not run' = no Monte Carlo at 1.0 V.", f_grey)
    r += 2

    # ---- E: breakdowns
    r = section(ws, r, "E.  Energy and timing breakdown, 128 rows (TT energy, SS timing)")
    header(ws, r, 1, ["Design", "VDD (V)", "Rd periph\n(pJ)", "Rd bitline\n(pJ)", "Rd WL\n(pJ)", "Rd sense\n(pJ)", "Wr periph\n(pJ)", "Wr bitline\n(pJ)",
                      "Wr NBL gen\n(pJ)", "Wr WL\n(pJ)", "Wr disturb\n(pJ)", "Periph share\nof read", "t periph\n(ns)", "t bitline\n(ns)", "Write pulse\n(ns)"], 44); r += 1
    for m in sel:
        if int(float(m["temp_C"])) != 27:
            continue
        vals = [(m["design"], None), (float(m["vdd"]), "0.00")] + [(float(m[k]), "0.00") for k in
                ("E_rd_periph_pJ", "E_rd_bitline_pJ", "E_rd_wordline_pJ", "E_rd_sense_pJ", "E_wr_periph_pJ", "E_wr_bitline_pJ", "E_wr_nbl_gen_pJ", "E_wr_wordline_pJ")]
        vals += [(float(m["E_wr_col_disturb_pJ"]), "0.000")]
        for j, (v, fmt) in enumerate(vals):
            put(ws, r, 1 + j, v, f_norm if j == 0 else f_in, fmt, al=LEFT if j == 0 else None)
        put(ws, r, 12, f"=C{r}/(C{r}+D{r}+E{r}+F{r})", f_norm, "0.0%")
        for j, k in enumerate(("t_periph_read_ns", "t_bitline_read_ns", "t_write_pulse_ns")):
            put(ws, r, 13 + j, float(m[k]), f_in, "0.00")
        r += 1
    r += 1

    # ---- F: array checks
    r = section(ws, r, "F.  8T-RW array checks vs rows per bitline (recipe step 7: bitline leakage, NBL column disturb, supply droop; half-select: none, row-wide)")
    header(ws, r, 1, ["Design", "Rows", "VDD (V)", "Temp (C)", "Iread weak /\n(R-1) x Ileak", "Worst\ncorner", "Rows max\n(2x margin)", "Read OK",
                      "Disturb current\nper column (uA)", "NBL decay\nduring pulse (mV)", "Decay rate\n(mV/ns)", "Boost cap\n(fF/column)", "Restore\ncurrent (mA)",
                      "Grid R max\n(ohm, 5 % droop)", "Area\n(mm^2)"], 44); r += 1
    first = r
    chk = [m for m in D["macro"] if m["design"].startswith("8T-RW") and m.get("read_vs_leak_ratio")]
    chk.sort(key=lambda m: (0 if m["design"].endswith("final") else 1, int(m["rows"]), float(m["vdd"]), float(m["temp_C"])))
    for m in chk:
        fin = m["design"].endswith("final")
        def fl(k):
            try:
                return float(m[k])
            except (KeyError, ValueError):
                return None
        vals = [(m["design"], None), (int(m["rows"]), "0"), (float(m["vdd"]), "0.00"), (int(float(m["temp_C"])), "0"),
                (fl("read_vs_leak_ratio"), "0.00"), (m["read_vs_leak_corner"], None), (fl("rows_max_leak"), "0"), (None, None),
                (fl("I_dist_col_ff_uA"), "0.00"), (fl("NBL_decay_mV"), "0.0"), (fl("NBL_decay_mV_per_ns"), "0"), (fl("C_boost_fF"), "0.0"),
                (fl("I_restore_mA"), "0.00"), (fl("R_grid_max_ohm"), "0.0"), (fl("area_mm2"), "0.000")]
        for j, (v, fmt) in enumerate(vals):
            if j == 7:
                put(ws, r, 8, f'=IF(E{r}>=2,"yes","NO")', f_norm)
                continue
            put(ws, r, 1 + j, v if v is not None else "n/a", f_norm if j in (0, 5) else f_in, fmt, fill_key if (fin and m["rows"] == "128") else None,
                al=LEFT if j == 0 else None)
        if fin and m["rows"] == "128":
            T = int(float(m["temp_C"]))
            A[f"chk_{T}"] = dict(ratio=f"'CACTI array'!$E${r}", rmax=f"'CACTI array'!$G${r}", dist=f"'CACTI array'!$I${r}",
                                 decay=f"'CACTI array'!$J${r}", rate=f"'CACTI array'!$K${r}", cb=f"'CACTI array'!$L${r}",
                                 irest=f"'CACTI array'!$M${r}", rgrid=f"'CACTI array'!$N${r}")
        r += 1
    ws.conditional_formatting.add(f"H{first}:H{r-1}", FormulaRule(formula=[f'H{first}="NO"'], fill=fill_fail))
    notes2 = ["Read check: the 5.6-sigma weak cell (SS) must out-pull 2 x the mismatch-averaged leakage of the R-1 unselected cells (worst data pattern) at the same corner.",
              "NBL decay: column-disturb current (FF corner) charging the floating, boosted BL (C_BL + boost cap). For the 'final' rows the disturb current at 110 mV is SCALED from the",
              "   70 mV measurement (x3.62, 5x per 50 mV rule of thumb) and the BL is held 200 ps - an estimate; the write fails at SF, where leakage is several times lower than at FF.",
              "Restore current: 128 precharge devices recharging the written row's bitlines at once; Grid R max = the VDD-grid resistance that keeps that droop under 5 % of VDD."]
    for n in notes2:
        text(ws, r, 1, n, f_grey); r += 1
    r += 1

    # ---- G: SPICE per-cell data
    r = section(ws, r, "G.  Per-cell SPICE data used by the model (array_char.py, 8T-RW, FreePDK3D45 VTG)")
    header(ws, r, 1, ["VDD (V)", "Temp (C)", "C_BL\n(fF/cell)", "C_RBL\n(fF/cell)", "C_WWL\n(fF/cell)", "C_RWL\n(fF/cell)", "Iread nom\nSS (uA)",
                      "Iread weak\n5.6 sig SS (uA)", "BL leak/cell\nFF mean (nA)", "Cell leakage\nTT (nW)", "Cell leakage\nFF (nW)", "Disturb/cell\nFF (nA)",
                      "FO4 SS\n(ps)", "Write time\nSF (ps)"], 44); r += 1
    R_ = D["ac"]["results"]
    def g(c, v, T, w, k, sub=None):
        x = R_.get(f"{c}|{v:.2f}|{T}|{w}|{k}")
        if x is None or (isinstance(x, dict) and "error" in x):
            return None
        return x if sub is None else x.get(sub)
    for v in (0.40, 0.45, 0.50, 1.00):
        for T in (27, 85):
            caps = g("8T-RW", v, 27, "caps", "tt") or {}
            vals = [(v, "0.00"), (T, "0"), (caps.get("c_bl", 0) * 1e15, "0.000"), (caps.get("c_rbl", 0) * 1e15, "0.000"),
                    (caps.get("c_wl", 0) * 1e15, "0.000"), (caps.get("c_rwl", 0) * 1e15, "0.000"),
                    ((g("8T-RW", v, T, "iread", "ss", "nom") or 0) * 1e6, "0.000"), ((g("8T-RW", v, T, "iread", "ss", "weak") or 0) * 1e6, "0.0000"),
                    ((g("8T-RW", v, T, "bleak", "ff", "worst_mean_mm") or 0) * 1e9, "0.000"),
                    ((g("8T-RW", v, T, "cleak", "tt", "p_avg") or 0) * 1e9, "0.000"), ((g("8T-RW", v, T, "cleak", "ff", "p_avg") or 0) * 1e9, "0.000"),
                    (((g("8T-RW", v, T, "nbl", "ff", "leak") or 0) * 1e9) if v < 1 else "n/a", "0.00"),
                    ((g("-", v, T, "fo4", "ss") or 0) * 1e12, "0.0"), ((g("8T-RW", v, T, "wtime", "sf", "t") or 0) * 1e12, "0.0")]
            for j, (val, fmt) in enumerate(vals):
                put(ws, r, 1 + j, val, f_in, fmt)
            if abs(v - 0.45) < 1e-6:
                A.setdefault("spice", {})[T] = dict(iweak=f"'CACTI array'!$H${r}", inom=f"'CACTI array'!$G${r}", fo4=f"'CACTI array'!$M${r}",
                                                    cl_tt=f"'CACTI array'!$J${r}")
            r += 1
    text(ws, r, 1, "Capacitances at TT, 27 C, with shared-contact drain areas (AD = W x 67.5 nm). Disturb and write time measured at the NBL of mc_assist.py's best point (0.40: 90, 0.45: 70, 0.50: 80 mV).", f_grey)
    finish(ws, {"A": 36, **{CL(c): 12 for c in range(2, 16)}})
    ws.freeze_panes = "A4"
    return ws


# ===================================================================================== final spec sheet
def sheet_final(wb, D, A):
    ws = wb.create_sheet("8T final spec")
    text(ws, 1, 1, "Chosen design: 8T row-wide SRAM bitcell and 128 KB KV-cache array at VDD = 0.45 V", f_title)
    text(ws, 2, 1, "Everything about the chosen cell and array in one place. Green = linked from the step 1-4 sheets, black = linked/computed from 'Monte Carlo' and 'CACTI array', blue = typed here.")
    header(ws, 4, 1, ["Parameter", "Value", "Unit", "Condition / corner", "Source"], 30)
    r = 5
    S = "'8T with assist'!"

    def row(name, val, unit="", cond="", src="", fmt="0.00", font=None, key=False):
        nonlocal r
        if font is None:
            font = f_link if isinstance(val, str) and val.startswith("='8T") else (f_norm if isinstance(val, str) and val.startswith("=") else f_in)
        put(ws, r, 1, name, f_norm, al=LEFT)
        put(ws, r, 2, val, font, fmt if not isinstance(val, str) or val.startswith("=") else None, fill_key if key else None)
        put(ws, r, 3, unit, f_norm)
        put(ws, r, 4, cond, f_norm, al=LEFTW)
        put(ws, r, 5, src, f_grey, al=LEFTW)
        r += 1
        return f"$B${r-1}"

    def sec(title):
        nonlocal r
        for c in range(1, 6):
            ws.cell(row=r, column=c).fill = fill_sec
        text(ws, r, 1, title, f_sec)
        r += 1

    sec("1. Bitcell")
    row("Topology", "8T, decoupled read stack", "", "row-wide writes (no half-selected cells)", "design choice", font=f_in)
    row("Pull-up PU width", f"={S}A82", "nm", "L = 50 nm, VTG", "'8T with assist' row 82", "0")
    row("Access AX width", f"={S}B82", "nm", "", "'8T with assist' row 82", "0")
    row("Pull-down PD width", f"={S}C82", "nm", "", "'8T with assist' row 82", "0")
    row("Read stack RDA / RDB width", f"={S}D82", "nm", "both 180 nm", "'8T with assist' row 82", "0")
    row("Channel length", f"={S}F82", "nm", "minimum (POLY1.WIDTH)", "'8T with assist' row 82", "0")
    row("beta = PD/AX", f"={S}G82", "", "write-optimised core", "'8T with assist' row 82", "0.00")
    row("gamma = PU/AX", f"={S}H82", "", "", "'8T with assist' row 82", "0.00")
    row("Cell height x width", f'=TEXT({A["cell_h"]},"0")&" x "&TEXT({A["cell_w"]},"0")', "nm", "thin cell, rule-based estimate", "'CACTI array' A", None, f_norm)
    row("Cell area", f"={A['cell_a']}", "um^2", "rule-based estimate", "'CACTI array' A", "0.000", key=True)
    row("Area vs 6T 90/120/180", f"={A['cell_ratio']}", "x", "", "'CACTI array' A", "0.00")

    sec("2. Operating point")
    row("VDD (array and periphery)", FINAL["vdd"], "V", "single rail", "your decision", "0.00", key=True)
    nbl_c = row("Negative bitline NBL", FINAL["nbl"], "mV", "ideal level; boosted design >= 120 mV to absorb decay", "mc_disturb_tr.py", "0", key=True)
    row("Write pulse: BL at 0 V (T0)", FINAL["t0"], "ps", "before the boost", "mc_disturb_tr.py", "0")
    row("Write pulse: BL at -NBL (T_NBL)", FINAL["tnbl"], "ps", "write WL on for T0 + T_NBL", "mc_disturb_tr.py", "0")
    row("Read-wordline boost RB", f"={S}E102", "mV", "RWL = VDD + RB", "'8T with assist' row 102", "0")
    row("Wordline underdrive UD", f"={S}C102", "mV", "none needed", "'8T with assist' row 102", "0")

    sec("3. Static margins at 0.45 V, worst corner, 27 C (one cell, recipe steps 2-4)")
    row("Hold SNM", f"={S}F102", "mV", "FS", "'8T with assist' row 102", "0.0")
    row("Read SNM (= hold, decoupled read)", f"={S}G102", "mV", "FS", "'8T with assist' row 102", "0.0")
    row("Half-select SNM", f"={S}H102", "mV", "FS - does NOT apply (row-wide writes)", "'8T with assist' row 102", "0.0")
    row("VREAD", f"={S}I102", "mV", "worst", "'8T with assist' row 102", "0.00")
    row("Vtrip read / write", f"=TEXT('8T'!G43,\"0\")&\" / \"&TEXT('8T'!H43,\"0\")", "mV", "same core, unassisted run", "'8T' row 43", None, f_link)
    row("IREAD nominal (RB 100 mV)", f"={S}J102", "uA", "SS", "'8T with assist' row 102", "0.000")
    row("IREAD weak cell, 5.6 sigma", f"=MIN({A['spice'][27]['iweak']},{A['spice'][85]['iweak']})", "uA", "SS, worse of 27 / 85 C (27 C here)", "'CACTI array' G", "0.000")
    wm0 = row("Write margin without NBL", f"={S}K102", "mV", "SF", "'8T with assist' row 102", "0.0")
    row("Write margin with NBL", f"={wm0}+{nbl_c}", "mV", "SF; = margin + NBL by definition (static)", "computed", "0.0")
    row("Write time (cell, ideal driver)", f"={S}L102*1000", "ps", "SF, no NBL", "'8T with assist' row 102", "0")
    row("Data-retention voltage DRV", f"={S}G108", "mV", "worst (FS)", "'8T with assist' row 108", "0")

    sec("4. Monte Carlo yield at the design point (A_VT = 2.4 mV*um, importance sampling, N_IS = 500 per event)")
    m27, m85 = A["mc_27"], A["mc_85"]
    row("P_hold (per lobe)", f"={m27['hold']}", "", "27 C, FS, static", "'Monte Carlo' C", "0.00E+00")
    row("P_write (transient)", f"={m27['write']}", "", "27 C, SF, 250 ps pulse - limiting event", "'Monte Carlo' C", "0.00E+00")
    row("ESS of P_write", f"={m27['ess']}", "", "effective samples (>= 30 preferred)", "'Monte Carlo' C", "0")
    row("P_dist (transient column disturb)", f"={m27['dist']}", "", "27 C, FS", "'Monte Carlo' C", "0.00E+00")
    row("P_cell", f"={m27['pcell']}", "", "27 C; = 2 P_hold + 2 P_write + P_dist", "'Monte Carlo' C", "0.00E+00")
    row("Required P_cell", "='Monte Carlo'!$B$6", "", "99 % yield of 1,048,576 cells", "'Monte Carlo' header", "0.00E+00")
    row("Sigma-equivalent", f"={m27['sigma']}", "sigma", "27 C (required: 5.62)", "'Monte Carlo' C", "0.00", key=True)
    row("128 KB yield", f"={m27['y']}", "", "27 C", "'Monte Carlo' C", "0.00%", key=True)
    row("Yield verdict at 27 C", f'=IF({m27["y"]}>={A["target"]},"PASS","FAIL")', "", "", "computed", None, f_norm, key=True)
    row("Sigma-equivalent at 85 C", f"={m85['sigma']}", "sigma", "same design point", "'Monte Carlo' C", "0.00")
    row("128 KB yield at 85 C", f"={m85['y']}", "", "", "'Monte Carlo' C", "0.00%")
    row("Yield verdict at 85 C", f'=IF({m85["y"]}>={A["target"]},"PASS","FAIL")', "", "best at 85 C: 5.49 sigma (NBL 100 mV, 200 ps)", "computed", None, f_norm)
    row("Static-test result (old method)", f"={A['static_045']}", "sigma", "NBL 70 mV, 27 C - superseded by the transient test", "'Monte Carlo' B", "0.00")

    sec("5. Array organisation")
    row("Capacity", 128, "KB", "1,048,576 bits", "project target 32-128 KB", "0")
    row("Banks x bank size", "4 x 32 KB", "", "", "CACTI UCA", font=f_in)
    row("Word (read and write width)", 128, "bits", "one full row per access", "", "0")
    row("Subarray", "128 rows x 128 columns", "", "rows per bitline = 128", "", font=f_in)
    row("Column multiplexing", "none", "", "row-wide reads and writes", "", font=f_in)
    row("Macro area", f"={A['area']}", "mm^2", "incl. periphery and H-tree", "'CACTI array' B", "0.000", key=True)
    row("Array efficiency", f"={A['eff']}", "", "cell area / total", "'CACTI array' B", "0.0%")
    row("Macro height x width", f'=TEXT({A["mh"]},"0.000")&" x "&TEXT({A["mw"]},"0.000")', "mm", "", "'CACTI array' B", None, f_norm)

    sec("6. Array performance at 0.45 V (macro_model.py, NBL 110 mV, 250 ps write pulse)")
    k27, k85 = A["macro_27"], A["macro_85"]
    row("Read energy", f"={k27['erd']}", "pJ/access", "TT", "'CACTI array' D", "0.00", key=True)
    row("Read energy per bit", f"={k27['erdb']}", "fJ/bit", "TT", "'CACTI array' D", "0.0")
    row("Write energy", f"={k27['ewr']}", "pJ/access", "TT, incl. NBL boost", "'CACTI array' D", "0.00", key=True)
    row("Write energy per bit", f"={k27['ewrb']}", "fJ/bit", "TT", "'CACTI array' D", "0.0")
    row("Access time", f"={k27['tacc']}", "ns", "SS, worse temperature", "'CACTI array' D", "0.00")
    row("Cycle time", f"={k27['tcyc']}", "ns", "SS, read-limited", "'CACTI array' D", "0.00")
    row("Maximum frequency", f"={k27['fmax']}", "MHz", "SS", "'CACTI array' D", "0.0", key=True)
    row("Leakage, 27 C", f'=TEXT({k27["ltt"]}/1000,"0.00")&" / "&TEXT({k27["lff"]}/1000,"0.00")', "mW", "TT / FF", "'CACTI array' D", None, f_norm)
    row("Leakage, 85 C", f'=TEXT({k85["ltt"]}/1000,"0.00")&" / "&TEXT({k85["lff"]}/1000,"0.00")', "mW", "TT / FF", "'CACTI array' D", None, f_norm)
    row("Read energy + leakage per cycle", f"={k27['etot']}", "pJ", "27 C TT, one access per cycle", "'CACTI array' D", "0.0")

    sec("7. Array checks (recipe step 7)")
    c27, c85 = A["chk_27"], A["chk_85"]
    row("Half-selected cells", "none", "", "row-wide writes", "organisation", font=f_in)
    row("Weak read vs bitline leakage, 27 C", f"={c27['ratio']}", "x", "needs >= 2; worst corner", "'CACTI array' F", "0.00")
    row("Weak read vs bitline leakage, 85 C", f"={c85['ratio']}", "x", "at the 2x limit", "'CACTI array' F", "0.00")
    row("Max rows per bitline, 85 C", f"={c85['rmax']}", "rows", "2x margin", "'CACTI array' F", "0")
    row("Column-disturb current per column", f"={c27['dist']}", "uA", "FF, 27 C, estimate at 110 mV", "'CACTI array' F", "0.00")
    row("NBL boost capacitor", f"={c27['cb']}", "fF/column", "C_BL x NBL / (VDD - NBL)", "'CACTI array' F", "0.0")
    row("NBL decay over 200 ps, 27 / 85 C", f'=TEXT({c27["decay"]},"0")&" / "&TEXT({c85["decay"]},"0")', "mV", "FF corner, estimate (lower at SF)", "'CACTI array' F", None, f_norm)
    row("Restore current of a written row", f"={c27['irest']}", "mA", "128 bitlines", "'CACTI array' F", "0.00")
    row("VDD grid resistance limit", f"={c27['rgrid']}", "ohm", "droop < 5 % of VDD", "'CACTI array' F", "0.0")

    sec("8. Not covered yet / caveats")
    for t in ["Yield is met at 27 C only; at 85 C the best point is 5.49 sigma (Y128 0.979).",
              "A_VT = 2.4 mV*um is an extrapolation from the lecture slide; at A_VT = 1 the same cell passes with large margin.",
              "NBL modelled as an ideal source in the Monte Carlo; boost decay (section 7) and the column-disturb current at 110 mV are estimates (column-disturb current not yet measured at 110 mV).",
              "Cell area is a rule-based estimate (no layout); CACTI periphery is itrs-hp scaled to VTG by FO4 / Ioff ratios; sense-amp offset not modelled.",
              "Assist generation (RWL boost rail, NBL boost driver) area not included; RWL boost rail energy ideal.",
              "Iso-area comparison with a 6T baseline and the SNM vs energy/bit Pareto curve: not yet done."]:
        put(ws, r, 1, "- " + t, f_norm, al=LEFT, border=False)
        r += 1
    finish(ws, {"A": 38, "B": 26, "C": 11, "D": 46, "E": 26})
    ws.freeze_panes = "A5"
    return ws


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wb", default="../workbook/SRAM_specs_6T_8T.xlsx")
    ap.add_argument("--out", default=None, help="output path (default: overwrite --wb)")
    ap.add_argument("--dir", default=".", help="folder with the step-7 result files")
    a = ap.parse_args()
    D = load(a)
    wb = openpyxl.load_workbook(a.wb)
    for name in ("Monte Carlo", "CACTI array", "8T final spec"):
        if name in wb.sheetnames:
            del wb[name]
    A = {}
    sheet_mc(wb, D, A)
    sheet_cacti(wb, D, A)
    sheet_final(wb, D, A)
    out = a.out or a.wb
    wb.save(out)
    print("->", out, wb.sheetnames)


if __name__ == "__main__":
    main()
