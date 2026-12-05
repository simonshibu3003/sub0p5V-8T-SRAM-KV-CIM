#!/usr/bin/env python3
"""
Add the compute-in-memory / GPT-2 sheets (recipe steps 5-9 of the CIM plan) to SRAM_specs_6T_8T.xlsx:
  "CIM + GPT-2"      tile mapping, GPT-2 accuracy FP32 vs INT8 tile, bit-exactness check, tile counters, hardware count
  "CIM logic cells"  step-6 transistor-level logic cells at 0.45 V (delay, energy, leakage), cycle-time check
  "Step 8 energy"    energy / latency / throughput per generated token at the chosen 0.45 V design point
  "Voltage study"    0.45 vs 0.50 V, retention mode, 0.40 V - the study that confirmed 0.45 V at 27 C
and a section 9 at the end of "8T final spec" that links to them.
Run AFTER step7_array/add_step7_sheets.py (it needs the 'Monte Carlo' and '8T final spec' sheets). Safe to rerun.

    python3 add_cim_sheets.py --wb ../workbook/SRAM_specs_6T_8T.xlsx
(from the cim_gpt2 folder; reads gpt2_kv_cim_results.json, logic_char.json, step8_results.json,
 step8_results_vdd_study.json, ../step7_array/retention_char.json and ../step7_array/macro_results.csv)
Conventions as in build_workbook.py: blue = hard-coded simulation / tool results, black = formulas,
green = links to other sheets, yellow fill = key inputs.
"""
import os, json, csv, argparse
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
SHEETS = ["CIM + GPT-2", "CIM logic cells", "Step 8 energy", "Voltage study"]
MARK = "9. KV-cache compute-in-memory and GPT-2 inference (CIM steps 5-9)"
HERE = os.path.dirname(os.path.abspath(__file__))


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


def section(ws, r, title, ncols=12):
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


def a(c, r):
    return f"${CL(c)}${r}"


def passfail(ws, rng, formula_pass):
    ws.conditional_formatting.add(rng, FormulaRule(formula=[formula_pass], fill=fill_pass))


# ===================================================================================== data
# GPT-2 accuracy: transcribed from the user's run of gpt2_kv_cim.py (full test sets, 1 Dec 2026). The later
# --tile-only replay overwrote gpt2_kv_cim_results.json without these values, so they are typed here.
ACC = dict(ppl=(29.941, 29.958), lam_acc=(0.3256, 0.3252), lam_ppl=(40.06, 39.88), cos=(0.99937, 0.99994),
           windows=281, tokens=287644, items=5153)
# 0.50 V transient Monte Carlo (mc_disturb_tr.py --vdd 0.50, user's run 2 Dec 2026), best NBL per case
MC050 = [(27, "static (DC)", 70, 6.18, 3.15e-10), (27, "transient, T_NBL 100 ps", 110, 6.84, 3.90e-12),
         (27, "transient, T_NBL 200 ps", 100, 6.80, 5.37e-12), (85, "static (DC)", 60, 5.76, 4.20e-09),
         (85, "transient, T_NBL 100 ps", 120, 6.32, 1.27e-10), (85, "transient, T_NBL 200 ps", 100, 6.35, 1.05e-10)]
# 0.45 V transient Monte Carlo at the final design point (NBL 110 mV, T0 50 ps, T_NBL 200 ps) and the best 85 C point
MC045 = [(27, "design point NBL 110 mV, 200 ps", 110, 4.19e-10), (85, "design point NBL 110 mV, 200 ps", 110, 2.10e-08),
         (85, "best at 85 C: NBL 100 mV, 200 ps", 100, 2.05e-08)]


def load(args):
    D = {}
    D["g"] = json.load(open(os.path.join(args.dir, "gpt2_kv_cim_results.json")))
    D["logic"] = json.load(open(os.path.join(args.dir, "logic_char.json")))["results"]
    D["s8"] = json.load(open(os.path.join(args.dir, "step8_results.json")))
    vs = os.path.join(args.dir, "step8_results_vdd_study.json")
    D["vs"] = json.load(open(vs)) if os.path.exists(vs) else None
    D["ret"] = json.load(open(os.path.join(args.dir, "..", "step7_array", "retention_char.json")))["results"]
    D["macro"] = list(csv.DictReader(open(os.path.join(args.dir, "..", "step7_array", "macro_results.csv"))))
    return D


def macro_row(D, design, vdd, T):
    for r in D["macro"]:
        if r["design"] == design and r["rows"] == "128" and abs(float(r["vdd"]) - vdd) < 1e-6 and int(r["temp_C"]) == T:
            return r
    raise KeyError((design, vdd, T))


# ===================================================================================== sheet 1
def sheet_cim(wb, D):
    ws = wb.create_sheet("CIM + GPT-2")
    text(ws, 1, 1, "KV-cache compute-in-memory on the 0.45 V 8T tile, and GPT-2 small inference with it", f_title)
    text(ws, 2, 1, "Blue = typed from the runs (kv_tile.py, gpt2_kv_cim.py), black = formulas. One 128 KB tile per "
                   "attention head per layer.", f_grey)
    r = section(ws, 4, "A. Mapping of the KV cache onto the tile (decided 2 Dec 2026)")
    header(ws, r, 1, ["Item", "Choice", "", "", "", "Why"], 30)
    ws.merge_cells(start_row=r, start_column=2, end_row=r, end_column=5)
    rows = [("Model", "GPT-2 small: 12 layers x 12 heads, head dim 64, context 1,024", "small, open, standard benchmarks"),
            ("Tiles", "1 tile per head per layer = 144 tiles (18 MB)", "1,024 tokens x 64 x 8 bit x (K + V) = 128 KB"),
            ("Layout", "token t -> subarray t//128, row t%128; K in subarrays 0-7, V in 8-15", "one token = one row: row-wide writes"),
            ("Bank split", "bank b holds elements 16b..16b+15; element e bit j in column 8e+j", "4 banks work in parallel"),
            ("Polarity", "data stored inverted (Q = NOT d)", "un-pulsed read wordline reads 0: RWL x bit = AND"),
            ("Precision", "K, V, q INT8; softmax output p 8-bit unsigned", "accuracy first (user choice)"),
            ("Scales", "K per (layer, head, dim), static, folded into q; V per token, folded into p", "no scale logic in the tile"),
            ("q.K^T", "near-memory digital: 8 rows read per cycle, 32 INT8 MAC lanes", "8 scores per cycle"),
            ("Softmax", "near-memory, exact floating point (energy not modelled)", "easier method (user choice)"),
            ("p.V", "in-memory, bit-serial over p (MSB first): input-gated RWL, TREE8 + ACC18 per column", "slide option (b)"),
            ("Parallelism", "8-way: the 8 subarrays of a region read the same row index together", "8x throughput (user choice)"),
            ("Zero skipping", "a (p bit, group of 8 tokens) with no 1s costs no cycle", "attention weights are sparse")]
    for i, (k, v, w) in enumerate(rows):
        rr = r + 1 + i
        put(ws, rr, 1, k, f_bold, al=LEFT)
        ws.merge_cells(start_row=rr, start_column=2, end_row=rr, end_column=5)
        put(ws, rr, 2, v, al=LEFT)
        put(ws, rr, 6, w, al=LEFT)
    r = r + 1 + len(rows) + 1

    r = section(ws, r, "B. GPT-2 accuracy: FP32 attention vs attention through the INT8 tiles (full test sets)")
    header(ws, r, 1, ["Metric", "FP32", "INT8 tile", "Change", "Change %", "Data set"])
    acc_r = r + 1
    mets = [("WikiText-2 perplexity", ACC["ppl"], "0.000", f"281 windows of 1,024 tokens ({ACC['tokens']:,} tokens)"),
            ("LAMBADA last-word accuracy", ACC["lam_acc"], "0.00%", f"{ACC['items']:,} items (2 items = 0.04 points)"),
            ("LAMBADA last-word perplexity", ACC["lam_ppl"], "0.00", f"{ACC['items']:,} items")]
    for i, (m, (f, q), fmt, ds) in enumerate(mets):
        rr = acc_r + i
        put(ws, rr, 1, m, al=LEFT)
        put(ws, rr, 2, f, f_in, fmt)
        put(ws, rr, 3, q, f_in, fmt)
        put(ws, rr, 4, f"=C{rr}-B{rr}", fmt="+0.000;-0.000;0" if "%" not in fmt else "+0.00%;-0.00%;0")
        put(ws, rr, 5, f"=(C{rr}-B{rr})/B{rr}", fmt="+0.00%;-0.00%;0")
        put(ws, rr, 6, ds, al=LEFT)
    rr = acc_r + 3
    put(ws, rr, 1, "Attention-output cosine similarity, lowest / highest layer", al=LEFT)
    put(ws, rr, 2, "-")
    put(ws, rr, 3, ACC["cos"][0], f_in, "0.00000")
    put(ws, rr, 4, ACC["cos"][1], f_in, "0.00000")
    put(ws, rr, 5, "")
    put(ws, rr, 6, "INT8 vs FP32 on the same inputs, all 12 layers", al=LEFT)
    text(ws, rr + 1, 1, "Source: SUMMARY block of 'python gpt2_kv_cim.py' (user's run). FP32 LAMBADA 32.56 % / 40.06 is "
                        "the standard GPT-2 small result, so the evaluation pipeline is sound.", f_grey)
    D["acc_r"] = acc_r
    r = rr + 3

    r = section(ws, r, "C. Bit-exactness: KVTile8 replay of real GPT-2 heads, every decode step of a 1,024-token window")
    header(ws, r, 1, ["Layer", "Head", "Decode steps", "Bit-exact", "", ""], 30)
    for i, t in enumerate(D["g"]["tile_check"]):
        rr = r + 1 + i
        put(ws, rr, 1, t["layer"], f_in)
        put(ws, rr, 2, t["head"], f_in)
        put(ws, rr, 3, t["steps"], f_in, "#,##0")
        put(ws, rr, 4, "yes" if t["bit_exact"] else "NO", f_in)
    n = len(D["g"]["tile_check"])
    rr = r + 1 + n
    put(ws, rr, 1, "All bit-exact", f_bold, al=LEFT)
    put(ws, rr, 4, f'=IF(COUNTIF(D{r+1}:D{rr-1},"yes")={n},"PASS","FAIL")', f_bold)
    passfail(ws, f"D{rr}", f'$D${rr}="PASS"')
    text(ws, rr + 1, 1, "The tile model (storage layout, near-memory q.K^T, bit-serial in-memory p.V, recombination) gives "
                        "exactly the integers the accuracy run assumes.", f_grey)
    r = rr + 3

    r = section(ws, r, "D. Tile counters from the replay (same 6 heads): cost of one decode step")
    header(ws, r, 1, ["Layer", "Head", "q.K^T cycles at 1,024 tokens", "p.V cycles at 1,024 tokens (max 1,024)",
                      "RWL pulses at 1,024 tokens", "Skipped (bit, group) pairs", "Pulses per stored token",
                      "Mean p.V cycles over the window", "Skipped share at 1,024"])
    for i, h in enumerate(D["g"]["tile_stats"]):
        rr = r + 1 + i
        s = h["steps"]
        last = s[-1]
        put(ws, rr, 1, h["layer"], f_in)
        put(ws, rr, 2, h["head"], f_in)
        put(ws, rr, 3, last["cyc_qk"], f_in, "#,##0")
        put(ws, rr, 4, last["cyc_pv"], f_in, "#,##0")
        put(ws, rr, 5, last["rwl_pulses"], f_in, "#,##0")
        put(ws, rr, 6, last["groups_skipped"], f_in, "#,##0")
        put(ws, rr, 7, f"=E{rr}/1024", fmt="0.00")
        put(ws, rr, 8, round(sum(x["cyc_pv"] for x in s) / len(s), 1), f_in, "0.0")
        put(ws, rr, 9, f"=F{rr}/1024", fmt="0%")
    m = len(D["g"]["tile_stats"])
    rr = r + 1 + m
    put(ws, rr, 1, "Mean", f_bold, al=LEFT)
    for c in (3, 4, 5, 6, 7, 8, 9):
        put(ws, rr, c, f"=AVERAGE({CL(c)}{r+1}:{CL(c)}{rr-1})", f_bold,
            "0%" if c == 9 else ("0.00" if c == 7 else "#,##0"))
    text(ws, rr + 1, 1, "Out of 8 possible pulses per token (8-bit p), only ~0.2-7 are needed; early and late layers attend "
                        "more broadly than middle ones. These counters, for all 144 heads and every step, drive step 8.", f_grey)
    r = rr + 3

    r = section(ws, r, "E. Logic per tile (STEP5_architecture.md; transistor counts from the step-6 cells)")
    header(ws, r, 1, ["Block", "Count per tile", "Transistors per unit", "Transistors", "Share", "Role"])
    hw = [("TREE8 (8-input adder tree, 7 HA + 4 FA)", 512, 266, "p.V: adds the 8 sensed bits of one column"),
          ("ACC18 adder", 512, 414, "p.V: column accumulator (shift + add)"),
          ("Accumulator flip-flops (18 DFF)", 512, 18 * 18, "p.V: accumulator state"),
          ("INT8 multiplier (64 AND2 + 56 FA)", 512, 64 * 6 + 56 * 28, "q.K^T: 32 lanes x 16 multipliers"),
          ("Lane adder trees (255 FA-ops) x 32", 32, 255 * 28, "q.K^T: sums 16 products"),
          ("4-bank reduction (66 FA-ops) x 8", 8, 66 * 28, "q.K^T: adds the bank partial sums"),
          ("RWL input gating (NAND2)", 32, 4, "p.V: pulses a row only if the p bit is 1")]
    for i, (b, n_, t, role) in enumerate(hw):
        rr = r + 1 + i
        put(ws, rr, 1, b, al=LEFT)
        put(ws, rr, 2, n_, f_in, "#,##0")
        put(ws, rr, 3, t, f_in, "#,##0")
        put(ws, rr, 4, f"=B{rr}*C{rr}", fmt="#,##0")
        put(ws, rr, 5, f"=D{rr}/$D${r+1+len(hw)}", fmt="0%")
        put(ws, rr, 6, role, al=LEFT)
    rr = r + 1 + len(hw)
    put(ws, rr, 1, "Total logic (counted)", f_bold, al=LEFT)
    put(ws, rr, 4, f"=SUM(D{r+1}:D{rr-1})", f_bold, "#,##0")
    put(ws, rr, 5, f"=D{rr}/D{rr+1}", f_bold, "0%")
    put(ws, rr + 1, 1, "Array transistors (8 per cell x 1,048,576)", al=LEFT)
    put(ws, rr + 1, 4, "=8*1048576", fmt="#,##0")
    put(ws, rr + 1, 5, "")
    put(ws, rr + 1, 6, "share in the row above = logic / array", al=LEFT)
    text(ws, rr + 2, 1, "Not counted: p buffer (1 KB), softmax unit, recombination unit, sequencer. The q.K^T multipliers "
                        "dominate; a bit-serial q.K^T would cut them ~8x for 8x more q.K^T cycles.", f_grey)
    finish(ws, {"A": 40, "B": 14, "C": 16, "D": 18, "E": 16, "F": 46, "G": 14, "H": 16, "I": 14})
    ws.freeze_panes = "A4"


# ===================================================================================== sheet 2
def sheet_logic(wb, D):
    ws = wb.create_sheet("CIM logic cells")
    L = D["logic"]
    text(ws, 1, 1, "Step 6: transistor-level CIM logic cells at VDD = 0.45 V (logic_char.py, ngspice, FreePDK3D45 VTG)", f_title)
    text(ws, 2, 1, "Static CMOS, min L 50 nm, NMOS 90 nm / PMOS 180 nm. 5 corners x 27 / 85 C each; energy = per operation "
                   "with random inputs; leakage = DC operating points averaged over input states.", f_grey)
    r = section(ws, 4, "A. Cell results at 0.45 V")
    header(ws, r, 1, ["Cell", "Transistors", "Functional at all 10 corner/temperature points", "Delay TT 27 C (ns)",
                      "Worst delay (ns)", "Energy / op TT 27 C (fJ)", "Leakage TT 27 C (nW)", "Leakage FF 85 C (nW)",
                      "Leakage ratio FF85 / TT27", "What it is"])
    what = {"INV": "inverter", "NAND2": "2-input NAND (RWL gating)", "AND2": "2-input AND (multiplier partial product)",
            "XOR2": "2-input XOR", "HA": "half adder", "FA": "mirror full adder", "DFF": "master-slave D flip-flop",
            "TREE8": "8-input population count (7 HA + 4 FA), one per column",
            "ACC18": "18-bit ripple adder of the column accumulator",
            "RWLDRV": "read-wordline driver from the VDD+RB rail with level shifter, drives one 128-cell RWL"}
    order = ["INV", "NAND2", "AND2", "XOR2", "HA", "FA", "DFF", "TREE8", "ACC18", "RWLDRV"]
    D["logic_rows"] = {}
    for i, c in enumerate(order):
        rr = r + 1 + i
        ks = [k for k in L if k.startswith(f"{c}|0.45|")]
        tt = L[f"{c}|0.45|tt|27"]
        put(ws, rr, 1, c, f_bold)
        put(ws, rr, 2, tt["transistors"], f_in)
        put(ws, rr, 3, "yes" if all(L[k]["functional"] for k in ks) and len(ks) == 10 else "NO", f_in)
        put(ws, rr, 4, tt["delay"] * 1e9, f_in, "0.000")
        put(ws, rr, 5, max(L[k]["delay"] for k in ks) * 1e9, f_in, "0.000")
        put(ws, rr, 6, tt["energy"] * 1e15, f_in, "0.00")
        put(ws, rr, 7, tt["leakage"] * 1e9, f_in, "0.000")
        put(ws, rr, 8, L[f"{c}|0.45|ff|85"]["leakage"] * 1e9, f_in, "0.000")
        put(ws, rr, 9, f"=H{rr}/G{rr}", fmt="0.0")
        put(ws, rr, 10, what[c], al=LEFT)
        D["logic_rows"][c] = rr
    passfail(ws, f"C{r+1}:C{r+len(order)}", f'C{r+1}="yes"')
    lr = D["logic_rows"]
    r = r + len(order) + 2
    r = section(ws, r, "B. Does the logic fit in the array cycle? (p.V pipeline: sense -> TREE8 -> ACC18 -> DFF)")
    header(ws, r, 1, ["Quantity", "TT 27 C (ns)", "Worst corner (ns)", "", "", "", "", "", "", "Note"], 30)
    put(ws, r + 1, 1, "TREE8 + ACC18 + DFF", al=LEFT)
    put(ws, r + 1, 2, f"=D{lr['TREE8']}+D{lr['ACC18']}+D{lr['DFF']}", fmt="0.00")
    put(ws, r + 1, 3, f"=E{lr['TREE8']}+E{lr['ACC18']}+E{lr['DFF']}", fmt="0.00")
    put(ws, r + 1, 10, "logic path of one p.V cycle", al=LEFT)
    put(ws, r + 2, 1, "Array cycle at 0.45 V (read-limited, SS)", al=LEFT)
    put(ws, r + 2, 2, "='CACTI array'!$K$59", f_link, "0.00")
    put(ws, r + 2, 3, "='CACTI array'!$K$59", f_link, "0.00")
    put(ws, r + 2, 10, "step 7 macro model", al=LEFT)
    put(ws, r + 3, 1, "Slack (cycle - logic)", f_bold, al=LEFT)
    put(ws, r + 3, 2, f"=B{r+2}-B{r+1}", f_bold, "0.00")
    put(ws, r + 3, 3, f"=C{r+2}-C{r+1}", f_bold, "0.00")
    put(ws, r + 3, 10, "positive = the array read sets the clock, not the logic", al=LEFT)
    passfail(ws, f"B{r+3}:C{r+3}", f"B{r+3}>0")
    r += 5
    r = section(ws, r, "C. Energy per p.V cycle of one tile (all 512 columns active)")
    header(ws, r, 1, ["Block", "Count", "Energy / op TT 27 C (fJ)", "Energy per cycle (pJ)", "", "", "", "", "", "Note"], 30)
    blocks = [("TREE8", 512, "TREE8"), ("ACC18", 512, "ACC18"), ("DFF (18 per accumulator)", 512 * 18, "DFF")]
    for i, (b, n_, c) in enumerate(blocks):
        rr = r + 1 + i
        put(ws, rr, 1, b, al=LEFT)
        put(ws, rr, 2, n_, f_in, "#,##0")
        put(ws, rr, 3, f"=F{lr[c]}", fmt="0.00")
        put(ws, rr, 4, f"=B{rr}*C{rr}/1000", fmt="0.00")
    rr = r + 4
    put(ws, rr, 1, "Total per p.V cycle", f_bold, al=LEFT)
    put(ws, rr, 4, f"=SUM(D{r+1}:D{r+3})", f_bold, "0.00")
    put(ws, rr, 10, "step8_energy.py uses the same sum ('p.V cycle logic')", al=LEFT)
    text(ws, rr + 2, 1, "RWLDRV fix (2 Dec 2026): the driver's boost-rail PMOS leaked because its gate only reached VDD; "
                        "a level shifter turns it fully off. The 8T cell itself was not changed.", f_grey)
    finish(ws, {"A": 34, "B": 13, "C": 18, "D": 14, "E": 13, "F": 15, "G": 15, "H": 15, "I": 13, "J": 60})
    ws.freeze_panes = "A4"


# ===================================================================================== sheet 3
def sheet_step8(wb, D):
    ws = wb.create_sheet("Step 8 energy")
    s8 = D["s8"]["results"]["0.45"]
    text(ws, 1, 1, "Step 8: energy, latency and throughput of GPT-2 small decoding - KV cache in 144 CIM tiles at 0.45 V", f_title)
    text(ws, 2, 1, "step8_energy.py: exact tile counters for all 144 heads and every decode step of 4 WikiText-2 windows x "
                   "per-op energies (steps 6-7) + leakage x time. Scope: the attention-with-KV-cache part of each token.", f_grey)
    r = section(ws, 4, "A. Inputs: operating point and energy per operation")
    header(ws, r, 1, ["Quantity", "Value", "Unit", "", "", "Source / meaning"], 30)
    ins = [("VDD", 0.45, "V", "0.000", "chosen design (single rail)"),
           ("Cycle time", s8["cycle_ns"], "ns", "0.00", "array read at SS (logic is faster, see 'CIM logic cells')"),
           ("Number of tiles", 144, "", "0", "12 layers x 12 heads"),
           ("Total area (array + counted logic)", s8["area_mm2"], "mm2", "0.0", "144 x (1.333 mm2 macro + logic at 3x cell density)"),
           ("Row read, one bank (128 columns)", s8["per_op_J"]["row_read"] * 1e12, "pJ", "0.000", "bitline + sense + RWL pulse"),
           ("RWL pulse (driver + NAND2)", s8["per_op_J"]["rwl_pulse"] * 1e15, "fJ", "0.0", "step 6"),
           ("Row write, one bank", s8["per_op_J"]["row_write"] * 1e12, "pJ", "0.000", "bitline + NBL generator + wordline"),
           ("Score MAC (64 INT8 products + adder trees)", s8["per_op_J"]["score_mac"] * 1e12, "pJ", "0.00", "one q.k score"),
           ("p.V cycle logic (512 TREE8 + 512 ACC18 + 9,216 DFF)", s8["per_op_J"]["pv_cycle_logic"] * 1e12, "pJ", "0.00", "one p.V cycle"),
           ("Tile I/O access", s8["per_op_J"]["io_access"] * 1e12, "pJ", "0.00", "macro periphery read, 25 per token"),
           ("Conventional 128-bit macro read (with H-tree)", s8["per_op_J"]["conv_read"] * 1e12, "pJ", "0.00", "baseline"),
           ("Operations per generated token (2 per MAC)", s8["always-on|27C TT"]["ops"], "ops", "#,##0", "mean over the 1,024-token sequence")]
    ir = {}
    for i, (q, v, u, fmt, src) in enumerate(ins):
        rr = r + 1 + i
        put(ws, rr, 1, q, al=LEFT)
        put(ws, rr, 2, v, f_in, fmt)
        put(ws, rr, 3, u)
        put(ws, rr, 6, src, al=LEFT)
        ir[q] = rr
    r = r + len(ins) + 2

    r = section(ws, r, "B. Results per generated token (means over a 1,024-token sequence)")
    header(ws, r, 1, ["Quantity", "27 C, TT", "85 C, FF", "Unit", "", "Formula / note"], 30)
    keys = [("always-on|27C TT", 2), ("always-on|85C FF", 3)]
    res_r = r + 1
    lines = [("Dynamic energy", "E_dyn", 1e6, "0.000", "uJ", "typed (counters x per-op energies)"),
             ("Leakage energy", "E_leak", 1e6, "0.00", "uJ", "typed (leakage power x latency x 144 tiles)"),
             ("Total energy", None, None, "0.00", "uJ", "dynamic + leakage"),
             ("Leakage share", None, None, "0.0%", "", "leakage / total"),
             ("Latency", "lat", 1e3, "0.000", "ms", "sum over layers of the slowest head"),
             ("Tokens per second", None, None, "#,##0", "1/s", "1 / latency"),
             ("TOPS/W (total)", None, None, "0.000", "TOPS/W", "ops / total energy"),
             ("TOPS/W (dynamic only)", None, None, "0.00", "TOPS/W", "ops / dynamic energy"),
             ("TOPS/mm2", None, None, "0.00E+00", "TOPS/mm2", "ops / latency / area"),
             ("Total energy with a full 1,024-token cache", "E_full", 1e6, "0.00", "uJ", "last decode step"),
             ("Latency with a full cache", "lat_full", 1e3, "0.000", "ms", "last decode step"),
             ("Conventional reads: energy", "conv_E", 1e6, "0.00", "uJ", "same SRAM, K and V read row by row through the H-tree"),
             ("Conventional reads: latency", "conv_lat", 1e3, "0.000", "ms", "one 128-bit access per cycle"),
             ("CIM energy saving", None, None, "0.0\"x\"", "x", "conventional / CIM energy"),
             ("CIM speed-up", None, None, "0.0\"x\"", "x", "conventional / CIM latency")]
    rowof = {}
    for i, (q, key, sc, fmt, u, note) in enumerate(lines):
        rr = res_r + i
        rowof[q] = rr
        put(ws, rr, 1, q, f_bold if q in ("Total energy", "Tokens per second", "TOPS/W (dynamic only)", "CIM energy saving") else f_norm, al=LEFT)
        put(ws, rr, 4, u)
        put(ws, rr, 6, note, al=LEFT)
        for k, c in keys:
            R = s8[k]
            col = CL(c)
            if key:
                put(ws, rr, c, R[key] * sc, f_in, fmt)
    ops, area = a(2, ir["Operations per generated token (2 per MAC)"]), a(2, ir["Total area (array + counted logic)"])
    for k, c in keys:
        col = CL(c)
        f = lambda q: f"{col}{rowof[q]}"
        put(ws, rowof["Total energy"], c, f"={f('Dynamic energy')}+{f('Leakage energy')}", f_bold, "0.00")
        put(ws, rowof["Leakage share"], c, f"={f('Leakage energy')}/{f('Total energy')}", fmt="0.0%")
        put(ws, rowof["Tokens per second"], c, f"=1/({f('Latency')}/1000)", f_bold, "#,##0")
        put(ws, rowof["TOPS/W (total)"], c, f"={ops}/({f('Total energy')}*1E-6)/1E12", fmt="0.000")
        put(ws, rowof["TOPS/W (dynamic only)"], c, f"={ops}/({f('Dynamic energy')}*1E-6)/1E12", f_bold, "0.00")
        put(ws, rowof["TOPS/mm2"], c, f"={ops}/({f('Latency')}/1000)/{area}/1E12", fmt="0.00E+00")
        put(ws, rowof["CIM energy saving"], c, f"={f('Conventional reads: energy')}/{f('Total energy')}", f_bold, '0.0"x"')
        put(ws, rowof["CIM speed-up"], c, f"={f('Conventional reads: latency')}/{f('Latency')}", fmt='0.0"x"')
    D["s8_rows"] = rowof
    r = res_r + len(lines) + 1

    r = section(ws, r, "C. Where the dynamic energy goes (27 C, TT)")
    header(ws, r, 1, ["Part", "Energy per token (nJ)", "Share", "", "", "What it is"], 30)
    bd = s8["breakdown_J"]
    what = {"pv_logic": "p.V adder trees, accumulators, flip-flops", "qk_mac": "q.K^T multipliers and adder trees",
            "qk_reads": "q.K^T row reads (8 rows per cycle)", "pv_pulses": "p.V input-gated read pulses",
            "io": "tile input/output through the periphery", "write": "writing k_t and v_t (row-wide)",
            "recombine": "two's-complement recombination of the 64 outputs", "softmax": "softmax unit (not designed, 0)"}
    items = sorted(bd.items(), key=lambda kv: -kv[1])
    for i, (k, v) in enumerate(items):
        rr = r + 1 + i
        put(ws, rr, 1, k, al=LEFT)
        put(ws, rr, 2, v * 1e9, f_in, "0.0")
        put(ws, rr, 3, f"=B{rr}/$B${r+1+len(items)}", fmt="0%")
        put(ws, rr, 6, what.get(k, ""), al=LEFT)
    rr = r + 1 + len(items)
    put(ws, rr, 1, "Total dynamic", f_bold, al=LEFT)
    put(ws, rr, 2, f"=SUM(B{r+1}:B{rr-1})", f_bold, "0.0")
    put(ws, rr, 3, f"=B{rr}/1000/B{rowof['Dynamic energy']}", fmt="0%")
    put(ws, rr, 6, "check: = 100 % of the dynamic energy in section B", al=LEFT)
    r = rr + 2
    r = section(ws, r, "D. Reading the numbers")
    notes = ["- Leakage is ~98 % of the energy at 0.45 V: 144 tiles x ~1 mW leak for the whole 0.36 ms a token takes.",
             "- Compute itself is efficient: ~22 TOPS/W dynamic. The CIM tile is ~5.3x lower energy and 6.4x faster than reading the same SRAM conventionally.",
             "- At 85 C (FF) leakage rises ~6.6x; the design point is rated at 27 C (yield fails at 85 C, see '8T final spec').",
             "- Not included: softmax unit (+1 pJ per score would add ~74 nJ/token), projections / MLP / LM head of GPT-2 (run elsewhere), DRAM.",
             "- Leakage could be cut ~33 % with no yield cost by switching off the periphery and CIM logic of idle layers (see 'Voltage study')."]
    for i, t in enumerate(notes):
        text(ws, r + i, 1, t)
    finish(ws, {"A": 46, "B": 14, "C": 14, "D": 10, "E": 4, "F": 70})
    ws.freeze_panes = "A4"


# ===================================================================================== sheet 4
def sheet_vdd(wb, D):
    ws = wb.create_sheet("Voltage study")
    text(ws, 1, 1, "Is 0.45 V the right operating voltage? 0.45 vs 0.50 V, retention mode for idle tiles, and 0.40 V", f_title)
    text(ws, 2, 1, "Study of 2 Dec 2026 (retention_char.py, mc_disturb_tr.py --vdd 0.50, step8_energy.py --vdds 0.45 0.50 "
                   "--with-retention). Decision: keep 0.45 V, always on, rated at 27 C.", f_grey)
    put(ws, 4, 1, "Required P_cell (99 % yield of 128 KB)", al=LEFT)
    put(ws, 4, 2, "='Monte Carlo'!$B$6", f_link, "0.000E+00")
    put(ws, 5, 1, "Bits in the macro", al=LEFT)
    put(ws, 5, 2, "='Monte Carlo'!$B$4", f_link, "#,##0")
    P, B = "$B$4", "$B$5"
    r = section(ws, 7, "A. Decision table (step8_energy.py; energy per generated token, mean over 1,024 tokens)")
    header(ws, r, 1, ["VDD (V)", "Mode", "Corner", "Energy / token (uJ)", "Leakage (uJ)", "Latency (ms)", "Tokens/s",
                      "TOPS/W", "TOPS/W dynamic", "Conventional energy (uJ)", "P_cell", "Sigma", "Y128", "Yield"])
    vs = D["vs"]
    tr0 = r + 1
    if vs:
        for i, t in enumerate(vs["table"]):
            rr = r + 1 + i
            put(ws, rr, 1, t["vdd"], f_in, "0.00")
            put(ws, rr, 2, t["mode"], f_in)
            put(ws, rr, 3, t["corner"], f_in)
            put(ws, rr, 4, t["E_tot"] * 1e6, f_in, "0.00")
            put(ws, rr, 5, t["E_leak"] * 1e6, f_in, "0.00")
            put(ws, rr, 6, t["lat"] * 1e3, f_in, "0.000")
            put(ws, rr, 7, f"=1/(F{rr}/1000)", fmt="#,##0")
            put(ws, rr, 8, t["topsw"], f_in, "0.000")
            put(ws, rr, 9, t["topsw_dyn"], f_in, "0.00")
            put(ws, rr, 10, t["conv_E"] * 1e6, f_in, "0.00")
            put(ws, rr, 11, t.get("P_cell"), f_in, "0.00E+00")
            put(ws, rr, 12, f"=-NORMSINV(K{rr})", fmt="0.00")
            put(ws, rr, 13, f"=IF(K{rr}*{B}>700,0,(1-K{rr})^{B})", fmt="0.0%")
            put(ws, rr, 14, f'=IF(K{rr}<={P},"PASS","FAIL")')
        n = len(vs["table"])
        passfail(ws, f"N{tr0}:N{tr0+n-1}", f'N{tr0}="PASS"')
        ws.conditional_formatting.add(f"N{tr0}:N{tr0+n-1}", FormulaRule(formula=[f'N{tr0}="FAIL"'], fill=fill_fail))
        r = tr0 + n
        text(ws, r, 1, "Yield in this table: the Monte Carlo point that minimises the worse temperature (NBL 100 mV, 200 ps at "
                       "both VDDs); retention rows add the hold failures at VRET. The chosen 0.45 V design uses NBL 110 mV: "
                       "6.14 sigma at 27 C (section C).", f_grey)
        r += 2
    else:
        text(ws, r + 1, 1, "step8_results_vdd_study.json not found - rerun step8_energy.py --vdds 0.45 0.50 --with-retention "
                           "--out step8_results_vdd_study.json", f_grey)
        r += 3

    r = section(ws, r, "B. Retention of an idle tile at a lower array supply (retention_char.py, one 8T-RW cell, A_VT 2.4)")
    header(ws, r, 1, ["VRET (V)", "Temp (C)", "Cell leakage TT (nW)", "Cell leakage FF (nW)", "vs 0.45 V (TT)",
                      "Hold SNM nominal (mV)", "P_hold per lobe", "P_ret per cell", "Sigma", "Y128 (retention only)",
                      "Within 10 % of budget?"])
    R = D["ret"]
    ref_rows = {}
    rows = []
    for v in (0.20, 0.25, 0.30, 0.35, 0.45):
        for T in (27, 85):
            rows.append((v, T))
    rr0 = r + 1
    # reference rows first need their row numbers: place 0.45 rows at the end, look them up by temperature
    for i, (v, T) in enumerate(rows):
        if v == 0.45:
            ref_rows[T] = rr0 + i
    for i, (v, T) in enumerate(rows):
        rr = rr0 + i
        lt, lf = R[f"leak|{v:.2f}|{T}|tt"], R[f"leak|{v:.2f}|{T}|ff"]
        put(ws, rr, 1, v, f_in if v != 0.45 else f_bold, "0.00")
        put(ws, rr, 2, T, f_in)
        put(ws, rr, 3, lt["p_avg"] * 1e9, f_in, "0.000")
        put(ws, rr, 4, lf["p_avg"] * 1e9, f_in, "0.000")
        put(ws, rr, 5, f"=C{rr}/C{ref_rows[T]}", fmt="0.00")
        h = R.get(f"hold|{v:.2f}|{T}|fs")
        if h and "error" not in h:
            put(ws, rr, 6, h["hold_snm_nominal_mV"], f_in, "0.0")
            put(ws, rr, 7, h["p_lobe"], f_in, "0.00E+00")
            put(ws, rr, 8, f"=2*G{rr}", fmt="0.00E+00")
            put(ws, rr, 9, f"=-NORMSINV(H{rr})", fmt="0.00")
            put(ws, rr, 10, f"=IF(H{rr}*{B}>700,0,(1-H{rr})^{B})", fmt="0.0%")
            put(ws, rr, 11, f'=IF(H{rr}<=0.1*{P},"yes","NO")')
        else:
            for c in range(6, 12):
                put(ws, rr, c, "operating point" if c == 6 else "")
    re_ = rr0 + len(rows) - 1
    passfail(ws, f"K{rr0}:K{re_}", f'K{rr0}="yes"')
    ws.conditional_formatting.add(f"K{rr0}:K{re_}", FormulaRule(formula=[f'K{rr0}="NO"'], fill=fill_fail))
    r = re_ + 1
    text(ws, r, 1, "Even 0.35 V loses data 77x (27 C) to 640x (85 C) more often than the whole yield budget allows: "
                   "lowering the array supply of idle tiles is rejected.", f_grey)
    r += 2

    r = section(ws, r, "C. Monte Carlo yield (mc_disturb_tr.py, transient write + column disturb, A_VT 2.4, N_IS 500)")
    header(ws, r, 1, ["VDD (V)", "Temp (C)", "Case", "NBL (mV)", "P_cell", "Sigma", "Y128", "Yield"])
    i = 0
    for (T, case, nbl, p) in MC045:
        rr = r + 1 + i
        put(ws, rr, 1, 0.45, f_in, "0.00"); put(ws, rr, 2, T, f_in); put(ws, rr, 3, case, f_in, al=LEFT)
        put(ws, rr, 4, nbl, f_in); put(ws, rr, 5, p, f_in, "0.00E+00")
        put(ws, rr, 6, f"=-NORMSINV(E{rr})", fmt="0.00")
        put(ws, rr, 7, f"=IF(E{rr}*{B}>700,0,(1-E{rr})^{B})", fmt="0.0%")
        put(ws, rr, 8, f'=IF(E{rr}<={P},"PASS","FAIL")')
        i += 1
    for (T, case, nbl, s, p) in MC050:
        rr = r + 1 + i
        put(ws, rr, 1, 0.50, f_in, "0.00"); put(ws, rr, 2, T, f_in); put(ws, rr, 3, case + " (best NBL)", f_in, al=LEFT)
        put(ws, rr, 4, nbl, f_in); put(ws, rr, 5, p, f_in, "0.00E+00")
        put(ws, rr, 6, f"=-NORMSINV(E{rr})", fmt="0.00")
        put(ws, rr, 7, f"=IF(E{rr}*{B}>700,0,(1-E{rr})^{B})", fmt="0.0%")
        put(ws, rr, 8, f'=IF(E{rr}<={P},"PASS","FAIL")')
        i += 1
    re_ = r + i
    passfail(ws, f"H{r+1}:H{re_}", f'H{r+1}="PASS"')
    ws.conditional_formatting.add(f"H{r+1}:H{re_}", FormulaRule(formula=[f'H{r+1}="FAIL"'], fill=fill_fail))
    r = re_ + 1
    text(ws, r, 1, "0.50 V passes at both temperatures with one setting (NBL 100 mV, 200 ps: 6.80 / 6.35 sigma). "
                   "Several 0.50 V points carry a low effective-sample-size flag; 85 C at NBL 100 mV / 200 ps does not.", f_grey)
    r += 2

    r = section(ws, r, "D. Hand estimate: switch off only the periphery and CIM logic of idle layers (array stays at VDD)")
    header(ws, r, 1, ["VDD (V)", "Leakage always on (uJ)", "Latency (ms)", "Tile leakage power (uW)", "Cell-array leakage (uW)",
                      "Periphery (uW)", "CIM logic (uW)", "Idle power, 5 % residual (uW)", "Idle / active",
                      "Leakage, gated (uJ)", "Saving"])
    put(ws, r + 1 + 2, 1, "Active share of a token", al=LEFT)
    act = r + 3
    put(ws, act, 2, "=2/12", f_in, "0.000")
    put(ws, act, 3, "own layer + the one before (pre-wake)", al=LEFT, border=False)
    put(ws, act + 1, 1, "Gated residual", al=LEFT)
    put(ws, act + 1, 2, 0.05, f_in, "0%")
    gres = act + 1
    for i, v in enumerate((0.45, 0.50)):
        rr = r + 1 + i
        rowk = None
        if vs:
            for j, t in enumerate(vs["table"]):
                if abs(t["vdd"] - v) < 1e-6 and t["mode"] == "always-on" and t["corner"] == "27C TT":
                    rowk = tr0 + j
        m = macro_row(D, "8T-RW final" if v == 0.45 else "8T-RW", v, 27)
        put(ws, rr, 1, v, f_in, "0.00")
        put(ws, rr, 2, f"=E{rowk}" if rowk else None, fmt="0.00")
        put(ws, rr, 3, f"=F{rowk}" if rowk else None, fmt="0.000")
        put(ws, rr, 4, f"=B{rr}/(144*C{rr}/1000)", fmt="#,##0")
        put(ws, rr, 5, float(m["P_leak_cells_tt_uW"]), f_in, "#,##0")
        put(ws, rr, 6, float(m["P_leak_periph_tt_uW"]), f_in, "#,##0")
        put(ws, rr, 7, f"=D{rr}-E{rr}-F{rr}", fmt="#,##0")
        put(ws, rr, 8, f"=E{rr}+$B${gres}*(F{rr}+G{rr})", fmt="#,##0")
        put(ws, rr, 9, f"=H{rr}/D{rr}", fmt="0.000")
        put(ws, rr, 10, f"=B{rr}*($B${act}+(1-$B${act})*I{rr})", f_bold, "0.00")
        put(ws, rr, 11, f"=1-J{rr}/B{rr}", fmt="0%")
    r = gres + 2
    text(ws, r, 1, "Estimate only (not run through step8_energy.py). No yield cost: the array keeps its operating voltage.", f_grey)
    r += 2

    r = section(ws, r, "E. 0.40 V from the step-7 macro model (no transient Monte Carlo run)")
    header(ws, r, 1, ["VDD (V)", "Cycle (ns)", "Leakage TT 27 C (uW)", "Static MC sigma", "Cycle vs 0.45 V", "Leakage vs 0.45 V",
                      "Leakage energy per token vs 0.45 V"])
    r045 = r + 2
    for i, v in enumerate((0.40, 0.45)):
        rr = r + 1 + i
        m = macro_row(D, "8T-RW" if v == 0.40 else "8T-RW final", v, 27)
        put(ws, rr, 1, v, f_in, "0.00")
        put(ws, rr, 2, float(m["t_cycle_ns"]), f_in, "0.00")
        put(ws, rr, 3, float(m["P_leak_total_tt_uW"]), f_in, "#,##0")
        put(ws, rr, 4, float(m["sigma_eq"]) if v == 0.40 else 6.14, f_in, "0.00")
        put(ws, rr, 5, f"=B{rr}/$B${r045}", fmt="0.00")
        put(ws, rr, 6, f"=C{rr}/$C${r045}", fmt="0.00")
        put(ws, rr, 7, f"=E{rr}*F{rr}", f_bold, "0.00")
    r += 4
    r = section(ws, r, "F. Conclusion")
    concl = ["- 0.45 V meets the yield target at 27 C (6.14 sigma, NBL 110 mV, 200 ps) but not at 85 C (5.48 sigma, Y128 97.8 %).",
             "- 0.50 V passes at both temperatures and, because leakage dominates, costs ~36 % less energy per token and is 2x faster.",
             "- Retention at 0.20-0.35 V would halve the energy but fails yield badly (section B): rejected.",
             "- 0.40 V is 2.5x slower, ~2x the leakage energy per token, and its static Monte Carlo is 3.63 sigma: rejected.",
             "- Decision (user, 2 Dec 2026): keep the 0.45 V, always-on design, rated at 27 C (the project's sub-0.5 V target). "
             "0.50 V is reported as the comparison point."]
    for i, t in enumerate(concl):
        text(ws, r + i, 1, t)
    finish(ws, {"A": 12, "B": 16, "C": 30, "D": 15, "E": 15, "F": 15, "G": 15, "H": 15, "I": 14, "J": 16, "K": 15,
                "L": 10, "M": 10, "N": 10})
    ws.freeze_panes = "A4"


# ===================================================================================== 8T final spec, section 9
def extend_spec(wb, D):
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
    s, acc = D["s8_rows"], D["acc_r"]
    E = "'Step 8 energy'"
    G = "'CIM + GPT-2'"
    lines = [("Tiles for GPT-2 small", 144, "tiles", "1 per head per layer, 1,024 tokens of K + V each", "design"),
             ("WikiText-2 perplexity FP32 / INT8 tile", f'=TEXT({G}!$B${acc},"0.000")&" / "&TEXT({G}!$C${acc},"0.000")', "", "281 windows, context 1,024", "'CIM + GPT-2' B"),
             ("LAMBADA accuracy FP32 / INT8 tile", f'=TEXT({G}!$B${acc+1},"0.00%")&" / "&TEXT({G}!$C${acc+1},"0.00%")', "", "5,153 items", "'CIM + GPT-2' B"),
             ("Tile model bit-exact on real GPT-2 heads", f"={G}!$D${acc+4+1+6+1}", "", "6 heads x 1,024 decode steps", "'CIM + GPT-2' C"),
             ("Energy per generated token", f"={E}!$B${s['Total energy']}", "uJ", "27 C TT, attention + KV cache, mean over 1,024 tokens", "'Step 8 energy' B"),
             ("Leakage share of that energy", f"={E}!$B${s['Leakage share']}", "", "27 C TT", "'Step 8 energy' B"),
             ("Tokens per second", f"={E}!$B${s['Tokens per second']}", "1/s", "attention part only", "'Step 8 energy' B"),
             ("TOPS/W, dynamic only", f"={E}!$B${s['TOPS/W (dynamic only)']}", "TOPS/W", "27 C TT", "'Step 8 energy' B"),
             ("CIM energy saving vs conventional reads", f"={E}!$B${s['CIM energy saving']}", "x", "same SRAM read through the H-tree", "'Step 8 energy' B"),
             ("CIM speed-up vs conventional reads", f"={E}!$B${s['CIM speed-up']}", "x", "", "'Step 8 energy' B"),
             ("Operating-voltage check", "0.45 V kept", "", "0.50 V better in energy and passes 85 C; retention and 0.40 V rejected", "'Voltage study'")]
    for i, (q, v, u, cond, src) in enumerate(lines):
        rr = r + 1 + i
        put(ws, rr, 1, q, al=LEFT)
        isf = isinstance(v, str) and v.startswith("=")
        fmt = {"uJ": "0.00", "1/s": "#,##0", "TOPS/W": "0.00", "x": '0.0"x"'}.get(u)
        if q.startswith("Leakage share"):
            fmt = "0.0%"
        put(ws, rr, 2, v, f_link if isf else f_in, fmt)
        put(ws, rr, 3, u)
        put(ws, rr, 4, cond, al=LEFT)
        put(ws, rr, 5, src, al=LEFT)
    # fix the bit-exact link to the PASS cell
    return r


def fix_bitexact_link(wb, D):
    ws = wb["8T final spec"]
    g = wb["CIM + GPT-2"]
    target = None
    for row in g.iter_rows(min_col=1, max_col=1):
        if row[0].value == "All bit-exact":
            target = row[0].row
    for row in ws.iter_rows(min_col=1, max_col=2):
        if row[0].value == "Tile model bit-exact on real GPT-2 heads":
            row[1].value = f"='CIM + GPT-2'!$D${target}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wb", default=os.path.join(HERE, "..", "workbook", "SRAM_specs_6T_8T.xlsx"))
    ap.add_argument("--dir", default=HERE)
    ap.add_argument("--out", default=None, help="default: overwrite --wb")
    args = ap.parse_args()
    D = load(args)
    wb = openpyxl.load_workbook(args.wb)
    for n in SHEETS:
        if n in wb.sheetnames:
            del wb[n]
    sheet_cim(wb, D)
    sheet_logic(wb, D)
    sheet_step8(wb, D)
    sheet_vdd(wb, D)
    extend_spec(wb, D)
    fix_bitexact_link(wb, D)
    wb.save(args.out or args.wb)
    print(f"-> {args.out or args.wb}: sheets {', '.join(SHEETS)} + section 9 of '8T final spec'")


if __name__ == "__main__":
    main()
