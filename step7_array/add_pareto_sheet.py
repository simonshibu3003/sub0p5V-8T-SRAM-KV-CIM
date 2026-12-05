#!/usr/bin/env python3
"""
Add the sheet "Iso-area Pareto" (SNM vs energy/bit, 8T row-wide vs 6T at iso-area) to SRAM_specs_6T_8T.xlsx and a
section 10 to "8T final spec". Reads pareto_out/pareto.csv, iso_best.json, cacti_6T-iso.json (pareto_iso_area.py).
Run after add_step7_sheets.py and ../cim_gpt2/add_cim_sheets.py. Safe to rerun.

    python3 add_pareto_sheet.py --wb ../workbook/SRAM_specs_6T_8T.xlsx
Conventions: blue = typed from the runs, black = formulas, green = links to other sheets.
"""
import os, csv, json, argparse
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter as CL
from openpyxl.worksheet.properties import PageSetupProperties
from openpyxl.formatting.rule import FormulaRule
from openpyxl.chart import ScatterChart, Reference, Series
from openpyxl.chart.marker import Marker

FN = "Arial"
f_norm, f_bold = Font(name=FN, size=10), Font(name=FN, size=10, bold=True)
f_in, f_link = Font(name=FN, size=10, color="0000FF"), Font(name=FN, size=10, color="008000")
f_hdr = Font(name=FN, size=10, bold=True, color="FFFFFF")
f_title, f_sec, f_grey = Font(name=FN, size=14, bold=True), Font(name=FN, size=12, bold=True), Font(name=FN, size=10, color="808080")
fill_hdr, fill_sec = PatternFill("solid", fgColor="1F3864"), PatternFill("solid", fgColor="D9E1F2")
fill_pass, fill_fail = PatternFill("solid", fgColor="C6EFCE"), PatternFill("solid", fgColor="FFC7CE")
thin = Side(style="thin", color="999999")
box = Border(left=thin, right=thin, top=thin, bottom=thin)
ctr = Alignment(horizontal="center", vertical="center", wrap_text=True)
LEFT = Alignment(horizontal="left", vertical="center")
SHEET = "Iso-area Pareto"
MARK = "10. SNM vs energy/bit against a 6T at iso-area"
DESIGNS = [("8T-RW", "8T row-wide (ours)", "257DE0"), ("6T 90/120/180", "6T 90/120/180 (0.350 um2, reference)", "888888"),
           ("6T-iso-up", "6T iso-area, upsized", "F47230"), ("6T-iso-best", "6T iso-area, best SNM", "00B894"),
           ("6T-iso-up+A", "6T iso-area upsized + UD/NBL", "F2A600"), ("6T-iso-best+A", "6T iso-area best + UD/NBL", "6A4CE2")]
HERE = os.path.dirname(os.path.abspath(__file__))


def put(ws, r, c, v, font=f_norm, fmt=None, fill=None, al=None, border=True):
    x = ws.cell(row=r, column=c, value=v)
    x.font = font
    if fmt:
        x.number_format = fmt
    if fill:
        x.fill = fill
    x.alignment = al or Alignment(horizontal="center", vertical="center")
    if border:
        x.border = box
    return x


def text(ws, r, c, v, font=f_norm):
    return put(ws, r, c, v, font, al=LEFT, border=False)


def header(ws, r, labels, height=42):
    for i, h in enumerate(labels):
        put(ws, r, 1 + i, h, f_hdr, fill=fill_hdr, al=ctr)
    ws.row_dimensions[r].height = height


def section(ws, r, title, n=18):
    for c in range(1, n + 1):
        ws.cell(row=r, column=c).fill = fill_sec
    text(ws, r, 1, title, f_sec)
    return r + 1


def chart(ws, title, xcol, ycol, xlab, ylab, blocks, anchor):
    ch = ScatterChart()
    ch.title, ch.style, ch.height, ch.width = title, 13, 9.5, 16
    ch.x_axis.title, ch.y_axis.title = xlab, ylab
    ch.x_axis.delete = False
    ch.y_axis.delete = False
    ch.roundedCorners = False
    for name, label, color, r0, r1 in blocks:
        xs = Reference(ws, min_col=xcol, min_row=r0, max_row=r1)
        ys = Reference(ws, min_col=ycol, min_row=r0, max_row=r1)
        s = Series(ys, xs, title=label)
        s.marker = Marker(symbol="circle", size=5)
        s.graphicalProperties.line.solidFill = color
        s.graphicalProperties.line.width = 22000 if name == "8T-RW" else 14000
        s.marker.graphicalProperties.solidFill = color
        s.marker.graphicalProperties.line.solidFill = color
        s.smooth = False
        ch.series.append(s)
    ch.legend.position = "b"
    ch.legend.overlay = False
    ch.title.overlay = False
    ws.add_chart(ch, anchor)


def build(wb, d):
    rows = list(csv.DictReader(open(os.path.join(d, "pareto.csv"))))
    best = json.load(open(os.path.join(d, "iso_best.json")))
    cac = json.load(open(os.path.join(d, "cacti_6T-iso.json"))) if os.path.exists(os.path.join(d, "cacti_6T-iso.json")) else None
    if SHEET in wb.sheetnames:
        del wb[SHEET]
    ws = wb.create_sheet(SHEET)
    text(ws, 1, 1, "SNM vs energy per bit: 8T row-wide against a standard 6T at iso-area (project deliverable)", f_title)
    text(ws, 2, 1, "pareto_iso_area.py, ngspice FreePDK3D45 VTG, A_VT 2.4 mV*um; energy per bit from the step-7 macro model "
                   "(128 KB, 128 x 128 subarrays, TT 27 C). Blue = typed from the run, black = formulas.", f_grey)
    put(ws, 4, 1, "Required P_cell (99 % yield of 128 KB)", al=LEFT)
    put(ws, 4, 2, "='Monte Carlo'!$B$6", f_link, "0.000E+00")
    put(ws, 5, 1, "Iso-area cell (8T-RW)", al=LEFT)
    put(ws, 5, 2, "='CACTI array'!$H$25", f_link, "0.000")
    put(ws, 5, 3, "um2", al=LEFT, border=False)

    r = section(ws, 7, "A. Designs compared")
    header(ws, r, ["Design", "PU/AX/PD (nm)", "Cell area (um2)", "Assists", "", "", "Note"], 30)
    ws.merge_cells(start_row=r, start_column=4, end_row=r, end_column=6)
    bsz = best["sizes"]
    info = [("8T row-wide (ours)", "90/180/90 + 180/180", 0.44585, "NBL 90/110/80 mV at 0.40/0.45/0.50 V, none above; RB 100 mV", "chosen design"),
            ("6T 90/120/180", "90/120/180", 0.34965, "none", "standard 6T, smaller cell (reference)"),
            ("6T iso-area, upsized", "133/178/267", 0.44585, "none / '+A': UD + NBL", "same ratios as 90/120/180, fills 0.446 um2"),
            ("6T iso-area, best SNM", f"{bsz['pu']}/{bsz['ax']}/{bsz['pd']}", 0.44585, "none / '+A': UD + NBL",
             f"highest FS read SNM at 0.45 V that still writes at 0.40 V ({best['n_grid']} sizings searched)")]
    for i, (a, b, c, e, n) in enumerate(info):
        rr = r + 1 + i
        put(ws, rr, 1, a, f_bold, al=LEFT); put(ws, rr, 2, b, f_in); put(ws, rr, 3, c, f_in, "0.000")
        ws.merge_cells(start_row=rr, start_column=4, end_row=rr, end_column=6)
        put(ws, rr, 4, e, al=LEFT); put(ws, rr, 7, n, al=LEFT)
    r += 6
    text(ws, r, 1, "'+A' rule: at each VDD the underdrive UD (<= 100 mV) that maximises min(read SNM, write margin + 150 mV); "
                   "NBL = what balances the two (<= 150 mV).", f_grey)
    if cac:
        text(ws, r + 1, 1, f"Iso-area 6T macro (own CACTI run): {cac['area_mm2']:.3f} mm2, {cac['efficiency_pct']:.1f} % efficiency "
                           "(the 8T macro is 1.333 mm2: same cells, but a second (read) port in the periphery).", f_grey)
    r += 3

    r = section(ws, r, "B. Results (one row per design and VDD)")
    head = ["Design", "VDD (V)", "UD (mV)", "NBL (mV)", "Nominal SNM, FS (mV)", "Hold SNM, FS (mV)", "Write margin, SF (mV)",
            "IREAD, SS (uA)", "Read energy (fJ/bit)", "Write energy (fJ/bit)", "Statistical SNM at 5.62 sigma (mV)",
            "FORM beta (per lobe)", "P_cell (IS check)", "Sigma (IS check)", "ESS", "Meets stability yield?"]
    header(ws, r, head)
    blocks = []
    rr = r + 1
    order = {n: i for i, (n, _, _) in enumerate(DESIGNS)}
    rows.sort(key=lambda x: (order[x["design"]], float(x["vdd"])))
    first = rr
    for name, label, color in DESIGNS:
        r0 = rr
        for x in [x for x in rows if x["design"] == name]:
            vals = [name, float(x["vdd"]), float(x["ud_mV"]), float(x["nbl_mV"]), float(x["snm_mV"]), float(x["hold_mV"]),
                    float(x["wm_mV"]) if x["wm_mV"] else None, float(x["iread_ss_uA"]), float(x["E_read_fJ_bit"]),
                    float(x["E_write_fJ_bit"]), float(x["snm_stat_mV"]), float(x["beta_form"]), float(x["P_cell_IS"])]
            fm = [None, "0.00", "0", "0", "0.0", "0.0", "0.0", "0.000", "0.0", "0.0", "0.0", "0.00", "0.00E+00"]
            for c, (v, f) in enumerate(zip(vals, fm), 1):
                put(ws, rr, c, v, f_in, f, al=LEFT if c == 1 else None)
            put(ws, rr, 14, f"=-NORMSINV(M{rr})", fmt="0.00")
            put(ws, rr, 15, float(x["ess"]), f_in, "0")
            put(ws, rr, 16, f'=IF(K{rr}>0,"yes","no")')
            rr += 1
        blocks.append((name, label, color, r0, rr - 1))
    last = rr - 1
    ws.conditional_formatting.add(f"P{first}:P{last}", FormulaRule(formula=[f'P{first}="yes"'], fill=fill_pass))
    ws.conditional_formatting.add(f"P{first}:P{last}", FormulaRule(formula=[f'P{first}="no"'], fill=fill_fail))
    text(ws, rr, 1, "Statistical SNM: the SNM the weakest cell of a 99 %-yield 128 KB macro still keeps (P(SNM <= s) = required P_cell, "
                    "two lobes). 0 = the design misses the target even for SNM > 0; its FORM beta shows how far.", f_grey)
    r = rr + 2

    r = section(ws, r, "C. Summary per design")
    header(ws, r, ["Design", "Nominal SNM at 0.45 V (mV)", "Read energy at 0.45 V (fJ/bit)", "Lowest VDD meeting stability yield (V)",
                   "Read energy there (fJ/bit)", "Nominal SNM there (mV)", "IREAD there (uA)", "Read energy vs 8T at its own lowest VDD"], 58)
    A, B_, E_, H_, I_, K_ = (f"$A${first}:$A${last}", f"$B${first}:$B${last}", f"$E${first}:$E${last}", f"$H${first}:$H${last}",
                             f"$I${first}:$I${last}", f"$K${first}:$K${last}")
    s0 = r + 1
    for i, (name, label, color) in enumerate(DESIGNS):
        q = s0 + i
        put(ws, q, 1, name, f_bold, al=LEFT)
        put(ws, q, 2, f'=SUMIFS({E_},{A},$A{q},{B_},0.45)', fmt="0.0")
        put(ws, q, 3, f'=SUMIFS({I_},{A},$A{q},{B_},0.45)', fmt="0.0")
        put(ws, q, 4, f'=_xlfn.MINIFS({B_},{A},$A{q},{K_},">0")', fmt="0.00")
        put(ws, q, 5, f'=SUMIFS({I_},{A},$A{q},{B_},$D{q})', fmt="0.0")
        put(ws, q, 6, f'=SUMIFS({E_},{A},$A{q},{B_},$D{q})', fmt="0.0")
        put(ws, q, 7, f'=SUMIFS({H_},{A},$A{q},{B_},$D{q})', fmt="0.000")
        put(ws, q, 8, f"=E{q}/$E${s0}", fmt='0.00"x"')
    r = s0 + len(DESIGNS) + 1
    notes = ["- Nominal SNM: the 8T has about twice the SNM of any iso-area 6T at the same VDD; to match its 162 mV at 0.45 V a 6T needs "
             "0.65-0.70 V and ~2x the energy per bit.",
             "- Upsizing alone (6T iso-up) does not change the nominal SNM (it depends on ratios) - it only lowers mismatch, so its "
             "lowest yield-meeting VDD drops from 0.80 to 0.70 V.",
             "- Stability yield (statistical SNM > 0) is reached by the 8T at 0.40 V (110 fJ/bit read, marginal: 4.6 mV); the best "
             "iso-area 6T needs UD + NBL and 0.45-0.50 V, and pays with 3.5-4.3x lower read current.",
             "- The importance-sampling check comes out ~0.1 sigma below the FORM target (5.53-5.64 vs 5.74 per lobe), so the "
             "statistical SNM values are slightly optimistic (a few mV); points within ~5 mV of 0 are marginal.",
             "- SNM is stability only: the 8T's real Vmin is set by write / column disturb (0.45 V passes at 27 C, 0.40 V does not), "
             "and the assisted 6Ts' write and NBL-disturb events are not part of this metric (mc_assist.py: no 6T passed at <= 0.50 V).",
             "- At equal VDD the iso-area 6T reads ~19 % cheaper than the 8T (small-swing differential read vs full-swing read bitline)."]
    for i, t in enumerate(notes):
        text(ws, r + i, 1, t)
    r += len(notes) + 2
    r = section(ws, r, "D. Charts (lines join the VDD points of one design, 0.40 V at the low-energy end)")
    chart(ws, "Nominal SNM vs read energy", 9, 5, "Read energy (fJ/bit)", "Nominal worst-corner SNM (mV)", blocks, f"A{r+1}")
    chart(ws, "Nominal SNM vs write energy", 10, 5, "Write energy (fJ/bit)", "Nominal worst-corner SNM (mV)", blocks, f"I{r+1}")
    chart(ws, "Statistical SNM vs read energy", 9, 11, "Read energy (fJ/bit)", "Statistical SNM at 5.62 sigma (mV)", blocks, f"A{r+21}")
    chart(ws, "Statistical SNM vs write energy", 10, 11, "Write energy (fJ/bit)", "Statistical SNM at 5.62 sigma (mV)", blocks, f"I{r+21}")
    for c, w in {"A": 30, "B": 14, "C": 14, "D": 14, "E": 14, "F": 13, "G": 30, "H": 13, "I": 13, "J": 13, "K": 15,
                 "L": 11, "M": 12, "N": 11, "O": 8, "P": 12}.items():
        ws.column_dimensions[c].width = w
    ws.sheet_view.showGridLines = False
    ws.page_setup.orientation = "landscape"
    ws.sheet_properties.pageSetUpPr = PageSetupProperties(fitToPage=True)
    ws.page_setup.fitToWidth, ws.page_setup.fitToHeight = 1, 0
    ws.freeze_panes = "A4"
    return s0


def extend_spec(wb, s0):
    ws = wb["8T final spec"]
    start = None
    for row in ws.iter_rows(min_col=1, max_col=1):
        if row[0].value == MARK:
            start = row[0].row
    if start:
        ws.delete_rows(start, ws.max_row - start + 1)
    r = ws.max_row + 2
    for c in range(1, 6):
        ws.cell(row=r, column=c).fill = fill_sec
    text(ws, r, 1, MARK, f_sec)
    S = f"'{SHEET}'"
    lines = [("Nominal SNM at 0.45 V: 8T / 6T iso-area best + UD/NBL", f'=TEXT({S}!$B${s0},"0")&" / "&TEXT({S}!$B${s0+5},"0")', "mV", "FS corner"),
             ("Lowest VDD meeting stability yield: 8T", f"={S}!$D${s0}", "V", "statistical SNM > 0 at 5.62 sigma"),
             ("Lowest VDD meeting stability yield: standard 6T 90/120/180", f"={S}!$D${s0+1}", "V", ""),
             ("Lowest VDD meeting stability yield: 6T iso-area upsized + UD/NBL", f"={S}!$D${s0+4}", "V", "marginal (1.5 mV)"),
             ("Lowest VDD meeting stability yield: 6T iso-area best + UD/NBL", f"={S}!$D${s0+5}", "V", ""),
             ("Read energy there: 8T / standard 6T", f'=TEXT({S}!$E${s0},"0")&" / "&TEXT({S}!$E${s0+1},"0")', "fJ/bit", "TT 27 C")]
    for i, (q, v, u, n) in enumerate(lines):
        rr = r + 1 + i
        put(ws, rr, 1, q, al=LEFT)
        put(ws, rr, 2, v, f_link, "0.00" if u == "V" else None)
        put(ws, rr, 3, u)
        put(ws, rr, 4, n, al=LEFT)
        put(ws, rr, 5, f"{SHEET} C", al=LEFT)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wb", default=os.path.join(HERE, "..", "workbook", "SRAM_specs_6T_8T.xlsx"))
    ap.add_argument("--dir", default=os.path.join(HERE, "pareto_out"))
    a = ap.parse_args()
    wb = openpyxl.load_workbook(a.wb)
    s0 = build(wb, a.dir)
    extend_spec(wb, s0)
    wb.save(a.wb)
    print(f"-> {a.wb}: sheet '{SHEET}' + section 10 of '8T final spec'")


if __name__ == "__main__":
    main()
