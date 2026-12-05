import re
from openpyxl import Workbook
from openpyxl.worksheet.properties import PageSetupProperties
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter as CL

SRC = "../inputs/uploaded_docs/Step_2_results_baseline_8T_6T.txt"   # adjust if you move the file
OUT = "SRAM_specs_6T_8T.xlsx"
CORNERS = ["tt", "ss", "ff", "sf", "fs"]

# ======================================================================= unassisted data: parsed from the pasted run
def parse(path):
    sec, data, drv = None, {}, {}
    num = r"([\d.\-]+)"
    for line in open(path):
        m = re.match(r"=== (6T|8T)\s+corner=(\w+)", line)
        if m:
            sec = (m.group(1), m.group(2)); data.setdefault(sec, {}); continue
        m = re.match(r"\s*(\d\.\d\d)" + (r"\s+" + num) * 8, line)
        if m and sec:
            v = round(float(m.group(1)), 2)
            if v not in data[sec]:                    # keep the first (full) run, ignore the later 2-point rerun
                f = [float(x) for x in m.groups()[1:]]
                data[sec][v] = dict(hold=f[0], read=f[1], vread=f[2], vtrip_r=f[3], vtrip_w=f[4],
                                    iread=f[5], wm=f[6], tw=f[7])
        m = re.match(r"\s*DRV = (\d+) mV", line)
        if m and sec and sec not in drv:
            drv[sec] = float(m.group(1))
    return data, drv

pdata, pdrv = parse(SRC)
UVDD = [0.30, 0.35, 0.40, 0.45, 0.50]
HS8_FS = {0.30: 20.3, 0.35: 30.3, 0.40: 39.8, 0.45: 48.5, 0.50: 55.9}   # assist_sweep.py, 8T, UD = 0 row, FS

def unassisted(cell):
    d = {}
    for v in UVDD:
        d[v] = {}
        for c in CORNERS:
            r = dict(pdata[(cell, c)][v])
            r["hsnm"] = "EQ_READ" if cell == "6T" else (HS8_FS[v] if c == "fs" else None)
            d[v][c] = r
    return d, {c: pdrv[(cell, c)] for c in CORNERS}

# ======================================================================= assisted data: from assisted_corners.py output
AVDD = [0.35, 0.40, 0.45, 0.50]
A6 = {0.35: (93, 150, 0), 0.40: (54, 105, 0), 0.45: (21, 55, 0), 0.50: (0, 20, 0)}
AHS = {v: (a[0], a[1], 100) for v, a in A6.items()}
ARW = {v: (0, 0, 100) for v in AVDD}
# tuple order: hold, hsnm, vread, iread, wm, tw, leak, droop
RAW6 = {
 "tt": [(124.3, 97.4, 3.29, 0.1440, 122.9, 0.027, 38.811, 3.78), (146.4, 96.7, 10.05, 0.9211, 125.0, 0.024, 9.321, 0.42),
        (168.2, 95.9, 21.80, 3.3540, 120.2, 0.025, 1.751, 0.05), (189.7, 99.9, 33.66, 7.4825, 121.3, 0.023, 0.546, 0.02)],
 "ss": [(125.0, 98.4, 2.86, 0.0754, 121.1, 0.039, 19.482, 3.18), (147.5, 98.0, 8.64, 0.5231, 122.0, 0.032, 4.629, 0.32),
        (169.7, 97.3, 19.21, 2.1438, 115.7, 0.031, 0.872, 0.04), (191.7, 101.2, 30.45, 5.3238, 115.0, 0.028, 0.273, 0.01)],
 "ff": [(123.4, 96.6, 3.84, 0.2658, 123.8, 0.020, 75.718, 4.58), (145.2, 95.7, 11.69, 1.5291, 127.0, 0.019, 18.641, 0.57),
        (166.5, 95.0, 24.45, 4.9008, 124.8, 0.020, 3.538, 0.08), (187.5, 99.2, 36.71, 9.9070, 126.2, 0.020, 1.106, 0.03)],
 "sf": [(129.3, 111.1, 2.86, 0.0754, 80.9, 0.042, 19.557, 1.14), (151.5, 112.2, 8.64, 0.5231, 83.0, 0.036, 4.631, 0.14),
        (173.5, 111.8, 19.21, 2.1438, 79.8, 0.036, 0.872, 0.02), (195.1, 115.5, 30.45, 5.3238, 81.2, 0.032, 0.273, 0.01)],
 "fs": [(109.1, 79.9, 3.85, 0.2657, 163.1, 0.020, 74.288, 13.38), (131.0, 80.1, 11.70, 1.5289, 165.0, 0.019, 18.611, 1.27),
        (152.7, 80.1, 24.45, 4.9002, 160.8, 0.019, 3.538, 0.15), (174.1, 84.9, 36.72, 9.9063, 160.0, 0.019, 1.106, 0.05)],
}
RAWHS = {
 "tt": [(124.3, 97.4, 0.01, 1.5650, 122.9, 0.027, 38.811, 3.78), (146.4, 96.7, 0.00, 4.0391, 125.0, 0.024, 9.321, 0.42),
        (168.2, 95.9, 0.00, 8.7393, 120.2, 0.025, 1.751, 0.05), (189.7, 99.9, 0.00, 15.7151, 121.3, 0.023, 0.546, 0.02)],
 "ss": [(125.0, 98.4, 0.01, 0.8901, 121.1, 0.039, 19.482, 3.18), (147.5, 98.0, 0.00, 2.4410, 122.0, 0.032, 4.629, 0.32),
        (169.7, 97.3, 0.00, 5.7546, 115.7, 0.031, 0.872, 0.04), (191.7, 101.2, 0.00, 11.3318, 115.0, 0.029, 0.273, 0.01)],
 "ff": [(123.4, 96.6, 0.01, 2.6440, 123.8, 0.020, 75.718, 4.58), (145.2, 95.7, 0.01, 6.3113, 127.0, 0.019, 18.641, 0.57),
        (166.5, 95.0, 0.00, 12.4427, 124.8, 0.020, 3.538, 0.08), (187.5, 99.2, 0.00, 20.5759, 126.2, 0.020, 1.106, 0.03)],
 "sf": [(129.3, 111.1, 0.01, 0.8905, 80.9, 0.041, 19.557, 1.14), (151.5, 112.2, 0.01, 2.4414, 83.0, 0.036, 4.631, 0.14),
        (173.5, 111.8, 0.00, 5.7549, 79.8, 0.036, 0.872, 0.02), (195.1, 115.5, 0.00, 11.3320, 81.2, 0.033, 0.273, 0.01)],
 "fs": [(109.1, 79.9, 0.01, 2.6404, 163.1, 0.020, 74.288, 13.38), (131.0, 80.1, 0.00, 6.3086, 165.0, 0.019, 18.611, 1.27),
        (152.7, 80.1, 0.00, 12.4408, 160.8, 0.019, 3.538, 0.15), (174.1, 84.9, 0.00, 20.5747, 160.0, 0.019, 1.106, 0.05)],
}
# tuple order: hold, hsnm, vread, iread, wm, tw   (no negative bitline, so no leakage/droop)
RAWRW = {
 "tt": [(128.5, 46.8, 0.02, 1.5656, 122.5, 0.059), (150.7, 57.0, 0.01, 4.0397, 134.0, 0.029),
        (172.8, 66.6, 0.01, 8.7400, 147.4, 0.019), (194.4, 75.5, 0.01, 15.7157, 163.8, 0.014)],
 "ss": [(129.4, 47.9, 0.02, 0.8904, 120.8, 0.101), (152.0, 58.5, 0.01, 2.4414, 131.0, 0.045),
        (174.4, 68.8, 0.01, 5.7550, 142.9, 0.025), (196.6, 78.5, 0.00, 11.3321, 157.5, 0.017)],
 "ff": [(127.5, 45.7, 0.03, 2.6451, 125.1, 0.038), (149.4, 55.4, 0.02, 6.3125, 138.0, 0.021),
        (171.0, 64.4, 0.01, 12.4438, 153.0, 0.015), (192.1, 72.3, 0.01, 20.5769, 171.2, 0.012)],
 "sf": [(126.7, 62.8, 0.04, 0.8906, 82.2, 0.105), (148.8, 73.7, 0.02, 2.4415, 93.0, 0.046),
        (170.7, 84.1, 0.01, 5.7551, 106.9, 0.025), (192.3, 94.1, 0.01, 11.3322, 122.5, 0.017)],
 "fs": [(118.2, 30.3, 0.02, 2.6434, 163.6, 0.038), (140.4, 39.8, 0.01, 6.3112, 175.0, 0.021),
        (162.4, 48.5, 0.01, 12.4429, 189.0, 0.015), (184.1, 55.9, 0.01, 20.5763, 206.2, 0.012)],
}
DRV_HS = dict(tt=70, ss=70, ff=70, sf=55, fs=105)
DRV_RW = dict(tt=70, ss=70, ff=65, sf=65, fs=95)

def assisted(raw, kind):
    d = {}
    for i, v in enumerate(AVDD):
        d[v] = {}
        for c in CORNERS:
            t = raw[c][i]
            r = dict(hold=t[0], hsnm=t[1], vread=t[2], iread=t[3], wm=t[4], tw=t[5])
            r["read"] = t[1] if kind == "6T" else t[0]          # 6T read SNM = SNM at the read WL level; 8T read SNM = hold
            if kind != "RW":
                r["leak"], r["droop"] = t[6], t[7]
            d[v][c] = r
    return d

# ======================================================================= styling helpers
FN = "Arial"
f_norm = Font(name=FN, size=10)
f_bold = Font(name=FN, size=10, bold=True)
f_in = Font(name=FN, size=10, color="0000FF")
f_hdr = Font(name=FN, size=10, bold=True, color="FFFFFF")
f_title = Font(name=FN, size=14, bold=True)
f_sec = Font(name=FN, size=12, bold=True)
fill_hdr = PatternFill("solid", fgColor="1F3864")
fill_sec = PatternFill("solid", fgColor="D9E1F2")
fill_key = PatternFill("solid", fgColor="FFFF00")
thin = Side(style="thin", color="999999")
box = Border(left=thin, right=thin, top=thin, bottom=thin)
ctr = Alignment(horizontal="center", vertical="center", wrap_text=True)


def put(ws, r, c, v, font=f_norm, fmt=None, fill=None, al=None, border=True):
    cell = ws.cell(row=r, column=c, value=v)
    cell.font = font
    if fmt:
        cell.number_format = fmt
    if fill:
        cell.fill = fill
    cell.alignment = al or Alignment(horizontal="center")
    if border:
        cell.border = box
    return cell


def metric_cols(assisted_, has_leak):
    m = [("hold", "Hold SNM\n(mV)", "0.0", "min"), ("read", "Read SNM\n(mV)", "0.0", "min"),
         ("hsnm", "Half-select\nSNM (mV)", "0.0", "min"), ("vread", "VREAD\n(mV)", "0.00", "max")]
    if not assisted_:
        m += [("vtrip_r", "Vtrip read\n(mV)", "0.0", "min"), ("vtrip_w", "Vtrip write\n(mV)", "0.0", "min")]
    m += [("iread", "IREAD\n(uA)", "0.0000", "min"), ("wm", "Write margin\n(mV)", "0.0", "min"), ("tw", "Write time\n(ns)", "0.000", "max")]
    if assisted_ and has_leak:
        m += [("leak", "NBL leakage\n(nA/cell)", "0.000", "max"), ("droop", "NBL droop\n(mV)", "0.00", "max")]
    return m


def plan(r0, n, assisted_):
    p = {"title": r0, "dh": r0 + 1, "dv": r0 + 2}
    r = r0 + 4
    p["at"] = r
    if assisted_:
        p["ah"], p["ar"] = r + 1, r + 2
        r += 2 + n
    else:
        p["ar"] = r + 1
        r += 2
    r += 1
    p["tt_t"], p["tt_h"], p["tt_r"] = r, r + 1, r + 2
    r += 2 + n + 1
    p["w_t"], p["w_h"], p["w_r"] = r, r + 1, r + 2
    p["w_lab"] = r + 2 + n
    r += 3 + n + 1
    p["d_t"], p["d_h"], p["d_v"] = r, r + 1, r + 2
    r += 4
    p["pc_t"], p["pc_h"], p["pc_r"] = r, r + 1, r + 2
    p["end"] = r + 2 + 5 * n
    return p


def worst_labels(data, vdds, mcols):
    out = []
    names = {"hold": "hold SNM", "read": "read SNM", "hsnm": "half-select SNM", "vread": "VREAD", "iread": "IREAD",
             "wm": "write margin", "tw": "write time", "leak": "NBL leakage", "droop": "NBL droop"}
    for key, _, _, agg in mcols:
        if key not in names:
            continue
        sets = []
        for v in vdds:
            vals = {}
            for c in CORNERS:
                x = data[v][c].get(key)
                if x == "EQ_READ":
                    x = data[v][c]["read"]
                if x is not None:
                    vals[c] = x
            if not vals:
                continue
            ext = (min if agg == "min" else max)(vals.values())
            tol = max(abs(ext) * 0.005, 1e-9)
            sets.append({c.upper() for c, x in vals.items() if abs(x - ext) <= tol})
        if sets:
            common = set.intersection(*sets)
            out.append(f"{names[key]} {'/'.join(sorted(common)) if common else 'varies'}")
    return "Worst corner by metric (from the data): " + ", ".join(out)


def write_section(ws, r0, S, K, Tcell):
    vdds, data, assisted_ = S["vdds"], S["data"], S["assisted"]
    n = len(vdds)
    has_leak = S.get("has_leak", assisted_)
    mcols = metric_cols(assisted_, has_leak)
    base = 3 + (3 if assisted_ else 0)                       # first metric column
    cidx = {k: base + i for i, (k, *_r) in enumerate(mcols)}
    P = plan(r0, n, assisted_)
    last_col = base + len(mcols) + 5

    # ---- section title
    for c in range(1, last_col + 1):
        ws.cell(row=P["title"], column=c).fill = fill_sec
    put(ws, P["title"], 1, S["title"], f_sec, fill=fill_sec, al=Alignment(horizontal="left"), border=False)

    # ---- design block
    heads = ["PU (nm)", "AX (nm)", "PD (nm)", "Read stack\nRDA (nm)", "Read stack\nRDB (nm)", "L (nm)",
             "beta = PD/AX", "gamma = PU/AX", "Total gate\nwidth (nm)", "Device", "Temp (C)"]
    for i, h in enumerate(heads):
        put(ws, P["dh"], 1 + i, h, f_hdr, fill=fill_hdr, al=ctr)
    s = S["sizes"]
    dv = P["dv"]
    put(ws, dv, 1, s["pu"], f_in, "0"); put(ws, dv, 2, s["ax"], f_in, "0"); put(ws, dv, 3, s["pd"], f_in, "0")
    put(ws, dv, 4, s.get("rda"), f_in, "0"); put(ws, dv, 5, s.get("rdb"), f_in, "0"); put(ws, dv, 6, 50, f_in, "0")
    put(ws, dv, 7, f"=C{dv}/B{dv}", f_norm, "0.00"); put(ws, dv, 8, f"=A{dv}/B{dv}", f_norm, "0.00")
    put(ws, dv, 9, f"=2*(A{dv}+B{dv}+C{dv})+N(D{dv})+N(E{dv})", f_norm, "0")
    put(ws, dv, 10, "VTG", f_in); put(ws, dv, 11, 27, f_in, "0")

    # ---- assist block
    put(ws, P["at"], 1, "Assist applied", f_bold, al=Alignment(horizontal="left"), border=False)
    if assisted_:
        for i, h in enumerate(["VDD (V)", "UD (mV)", "NBL (mV)", "RB (mV)"]):
            put(ws, P["ah"], 1 + i, h, f_hdr, fill=fill_hdr, al=ctr)
        for i, v in enumerate(vdds):
            r = P["ar"] + i
            ud, nbl, rb = S["assist"][v]
            put(ws, r, 1, v, f_in, "0.00"); put(ws, r, 2, ud, f_in, "0"); put(ws, r, 3, nbl, f_in, "0"); put(ws, r, 4, rb, f_in, "0")
    else:
        put(ws, P["ar"], 1, "None: UD = NBL = RB = 0 (no wordline underdrive, no negative bitline, no read-wordline boost)",
            f_norm, al=Alignment(horizontal="left"), border=False)

    def header(r, first_two=("VDD (V)", "Corner")):
        put(ws, r, 1, first_two[0], f_hdr, fill=fill_hdr, al=ctr)
        put(ws, r, 2, first_two[1], f_hdr, fill=fill_hdr, al=ctr)
        if assisted_:
            for j, h in enumerate(["UD\n(mV)", "NBL\n(mV)", "RB\n(mV)"]):
                put(ws, r, 3 + j, h, f_hdr, fill=fill_hdr, al=ctr)
        for k, h, fmt, agg in mcols:
            put(ws, r, cidx[k], h, f_hdr, fill=fill_hdr, al=ctr)
        ws.row_dimensions[r].height = 30

    # ---- per-corner table (written first so formulas above can point at it)
    put(ws, P["pc_t"], 1, "Per-corner data (blue = simulation results; every table above is computed from these rows)",
        f_bold, al=Alignment(horizontal="left"), border=False)
    header(P["pc_h"])
    for i, v in enumerate(vdds):
        for j, c in enumerate(CORNERS):
            r = P["pc_r"] + 5 * i + j
            put(ws, r, 1, v, f_in, "0.00"); put(ws, r, 2, c.upper(), f_in)
            if assisted_:
                for q in range(3):
                    put(ws, r, 3 + q, S["assist"][v][q], f_in, "0")
            for k, h, fmt, agg in mcols:
                x = data[v][c].get(k)
                if x == "EQ_READ":
                    put(ws, r, cidx[k], f"={CL(cidx['read'])}{r}", f_norm, fmt)
                elif x is None:
                    put(ws, r, cidx[k], None, f_in, fmt)
                else:
                    put(ws, r, cidx[k], x, f_in, fmt)

    # ---- nominal (TT) table
    put(ws, P["tt_t"], 1, "Nominal (TT corner)", f_bold, al=Alignment(horizontal="left"), border=False)
    header(P["tt_h"], ("VDD (V)", "Corner"))
    for i, v in enumerate(vdds):
        r, src = P["tt_r"] + i, P["pc_r"] + 5 * i
        put(ws, r, 1, f"=A{src}", f_norm, "0.00"); put(ws, r, 2, "TT", f_norm)
        if assisted_:
            for q in range(3):
                put(ws, r, 3 + q, f"={CL(3 + q)}{src}", f_norm, "0")
        for k, h, fmt, agg in mcols:
            x = data[v]["tt"].get(k)
            put(ws, r, cidx[k], "n/a" if x is None else f"={CL(cidx[k])}{src}", f_norm, fmt)

    # ---- worst-corner table
    put(ws, P["w_t"], 1, "Worst corner over TT / SS / FF / SF / FS (MIN for margins and currents, MAX for VREAD, write time, leakage, droop)",
        f_bold, al=Alignment(horizontal="left"), border=False)
    header(P["w_h"], ("VDD (V)", "Corner"))
    mstart = base + len(mcols)
    app = S["applicable"]
    mh = []
    if app == "6T":
        mh = [("m", "Margin\n(mV)")]
    else:
        mh = [("m_hs", "Margin,\nhalf-select\npresent (mV)"), ("s_hs", "Sigma budget,\nhalf-select\n(mV)"),
              ("m_rw", "Margin,\nrow-wide\nwrites (mV)"), ("s_rw", "Sigma budget,\nrow-wide\n(mV)")]
    if app == "6T":
        mh += [("s", "Sigma budget\n(mV)")]
    if assisted_:
        mh += [("dt", "Applicable\nmargin - T (mV)")]
    mpos = {k: mstart + i for i, (k, _) in enumerate(mh)}
    for k, h in mh:
        put(ws, P["w_h"], mpos[k], h, f_hdr, fill=fill_hdr, al=ctr)
    ws.row_dimensions[P["w_h"]].height = 42
    for i, v in enumerate(vdds):
        r = P["w_r"] + i
        a, b = P["pc_r"] + 5 * i, P["pc_r"] + 5 * i + 4
        put(ws, r, 1, f"=A{a}", f_norm, "0.00"); put(ws, r, 2, "worst", f_norm)
        if assisted_:
            for q in range(3):
                put(ws, r, 3 + q, f"={CL(3 + q)}{a}", f_norm, "0")
        for k, h, fmt, agg in mcols:
            have = any(data[v][c].get(k) is not None for c in CORNERS)
            col = CL(cidx[k])
            if not have:
                put(ws, r, cidx[k], "n/a", f_norm, fmt)
            else:
                put(ws, r, cidx[k], f"={'MIN' if agg == 'min' else 'MAX'}({col}{a}:{col}{b})", f_norm, fmt)
        c = {k: f"{CL(cidx[k])}{r}" for k, *_x in mcols}
        if app == "6T":
            put(ws, r, mpos["m"], f"=MIN({c['read']},{c['hsnm']},{c['wm']})", f_bold, "0.0")
            put(ws, r, mpos["s"], f"={CL(mpos['m'])}{r}/{K}", f_bold, "0.0")
            applic = f"{CL(mpos['m'])}{r}"
        else:
            put(ws, r, mpos["m_hs"], f"=MIN({c['hsnm']},{c['wm']},{c['hold']})", f_bold, "0.0")
            put(ws, r, mpos["s_hs"], f"={CL(mpos['m_hs'])}{r}/{K}", f_bold, "0.0")
            put(ws, r, mpos["m_rw"], f"=MIN({c['hold']},{c['wm']})", f_bold, "0.0")
            put(ws, r, mpos["s_rw"], f"={CL(mpos['m_rw'])}{r}/{K}", f_bold, "0.0")
            applic = f"{CL(mpos['m_hs'] if app == 'HS' else mpos['m_rw'])}{r}"
        if assisted_:
            put(ws, r, mpos["dt"], f"={applic}-{Tcell}", f_norm, "+0.0;-0.0;0.0")
    put(ws, P["w_lab"], 1, worst_labels(data, vdds, mcols), f_norm, al=Alignment(horizontal="left"), border=False)

    # ---- DRV
    put(ws, P["d_t"], 1, "Data-retention voltage (hold, unassisted)", f_bold, al=Alignment(horizontal="left"), border=False)
    for j, h in enumerate(["Corner"] + [c.upper() for c in CORNERS] + ["Worst"]):
        put(ws, P["d_h"], 1 + j, h, f_hdr, fill=fill_hdr, al=ctr)
    put(ws, P["d_v"], 1, "DRV (mV)", f_norm)
    for j, c in enumerate(CORNERS):
        put(ws, P["d_v"], 2 + j, S["drv"][c], f_in, "0")
    put(ws, P["d_v"], 7, f"=MAX(B{P['d_v']}:F{P['d_v']})", f_bold, "0")
    return P["end"]


def sheet(wb, name, title, notes, sections, assisted_, first=False):
    ws = wb.active if first else wb.create_sheet()
    ws.title = name
    ws.sheet_properties.pageSetUpPr = PageSetupProperties(fitToPage=True)
    put(ws, 1, 1, title, f_title, al=Alignment(horizontal="left"), border=False)
    put(ws, 2, 1, "Specifications found so far (steps 1-4 of the sign-off recipe); FreePDK3D45, ngspice, 27 C, no Monte Carlo yet",
        f_norm, al=Alignment(horizontal="left"), border=False)
    put(ws, 4, 1, "Sigma count K", f_bold, al=Alignment(horizontal="left"), border=False)
    put(ws, 4, 2, 6.6, f_in, "0.0", fill_key)
    put(ws, 4, 3, "6.6 sigma for the 99% array-yield target you set; sigma budget = margin / K (edit B4 to change)",
        f_norm, al=Alignment(horizontal="left"), border=False)
    Tcell = None
    if assisted_:
        put(ws, 5, 1, "Target margin T (mV)", f_bold, al=Alignment(horizontal="left"), border=False)
        put(ws, 5, 2, 80, f_in, "0", fill_key)
        put(ws, 5, 3, "margin target the assist levels were sized for (= 12.1 mV sigma budget); used in the 'margin - T' column",
            f_norm, al=Alignment(horizontal="left"), border=False)
        Tcell = "$B$5"
    put(ws, 7, 1, "NOTES", f_bold, al=Alignment(horizontal="left"), border=False)
    r = 8
    for line in notes:
        put(ws, r, 1, line, f_bold if line.endswith(":") else f_norm, al=Alignment(horizontal="left"), border=False)
        r += 1
    r += 1
    for S in sections:
        r = write_section(ws, r, S, "$B$4", Tcell) + 2
    ws.column_dimensions["A"].width = 21
    for c in range(2, 22):
        ws.column_dimensions[CL(c)].width = 13
    ws.sheet_view.showGridLines = False
    ws.page_setup.orientation = "landscape"
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    return ws


# ======================================================================= notes
COMMON = [
    "Conditions and definitions:",
    "Source: ngspice-47 runs on FreePDK3D45 VTG devices (BSIM4 level 54, PTM-45 nm cards), L = 50 nm, 27 C, ideal bitline driver and ideal assist voltage sources.",
    "Blue = hard-coded simulation results copied from your runs; black = formulas. Worst-corner rows are MIN/MAX over the five corner rows of the per-corner table.",
    "Margins are static (DC) at the worst corner for ONE cell. Sigma budget = margin / K = the largest total sigma of that margin the cell could tolerate.",
    "SNM = largest square inscribed in the butterfly curves (loop broken). Half-select SNM: WL = VDD (minus any underdrive), BL = BLB = VDD (a cell on a written row, not itself written).",
    "VREAD = storage-node rise when reading a stored 0. Vtrip = switching threshold of the opposite inverter. IREAD = DC read current (worst case = slow corner SS).",
    "Write margin = highest bitline voltage that still flips the cell (BLB = VDD) + the negative-bitline level used. Write time = WL 50% to Q crossing Vtrip, ideal driver, 20 ps WL ramp.",
    "DRV = lowest VDD that keeps the state (|Q - QB| > 10% of VDD), hold with BL = BLB = VDD, no assist. Corners: FS (fast N / slow P), SF, SS, FF, TT = nominal.",
]
PENDING = "NOT YET MEASURED: Taccess, dBIT and the read-SNM tail (need the array / CACTI stage); Monte Carlo sigma (A_VT kept as a parameter, next step); temperature (27 C only); WL pulse width; assist generation energy."

N6 = COMMON + [
    "",
    "6T, no assist:",
    "Design from recipe step 3 (unassisted ratio sweep): PU/AX/PD = 90/120/180 nm, beta = 1.5, gamma = 0.75. Half-select SNM equals the read SNM for the 6T (same WL = VDD bias).",
    "Margin = MIN(read SNM, half-select SNM, write margin) at the worst corners (hold SNM is larger).",
    PENDING]
N8 = COMMON + [
    "",
    "8T, no assist:",
    "Design: PU/AX/PD = 90/180/90 nm + decoupled read stack 180/180 nm gated by QB (conducts when QB = 1, i.e. Q = 0 stored). No read-wordline boost, so IREAD is lower than in the assisted sheet.",
    "Read SNM = hold SNM (the read path never touches the storage nodes). Half-select SNM is available at FS only (from assist_sweep.py, UD = 0 row); other corners are blank.",
    "Two margins: 'half-select present' = MIN(half-select SNM, write margin, hold SNM); 'row-wide writes' = MIN(hold SNM, write margin) (no cell is ever half-selected).",
    PENDING]
NA6 = COMMON + [
    "",
    "ASSISTS USED (6T, ideal voltage sources; generation energy and area not included):",
    "Wordline underdrive UD on the read AND write wordline: WL = VDD - UD.   Negative bitline NBL during write: BL driven to -NBL (BLB = VDD).   No read boost (RB = 0).",
    "UD / NBL (mV) by VDD:  0.35 V: 93 / 150;   0.40 V: 54 / 105;   0.45 V: 21 / 55;   0.50 V: 0 / 20.",
    "Sized by assist_ratio_sweep.py as the smallest assist reaching a margin target T = 80 mV at FS/SF (sigma budget 12.1 mV); UD rounded to 1 mV, NBL rounded up to 5 mV; search caps UD <= 100, NBL <= 150 mV.",
    "Design: PU/AX/PD = 90/90/180 nm (beta = 2, gamma = 1), picked by the assisted ratio sweep. Write margin includes the NBL level. Hold SNM and DRV are not affected by the assists.",
    "0.35 V sits at both caps: IREAD 0.075 uA (SS) and NBL leakage 75.7 nA per unselected cell (FF). Vtrip is not in the assisted runs.",
    PENDING]
NA8 = COMMON + [
    "",
    "ASSISTS USED (8T, ideal voltage sources; generation energy and area not included):",
    "Read-wordline boost RB = 100 mV on the read stack at every VDD: RWL = VDD + 100 mV (read assist; does not touch the storage nodes).",
    "Variant 'half-select present' (8T-HS): wordline underdrive UD on the WRITE wordline (protects half-selected cells) and negative bitline NBL during write, same levels as the 6T:",
    "UD / NBL (mV) by VDD:  0.35 V: 93 / 150;   0.40 V: 54 / 105;   0.45 V: 21 / 55;   0.50 V: 0 / 20.   Core PU/AX/PD = 90/90/180 nm (same as the assisted 6T core), read stack 180/180 nm.",
    "Variant 'row-wide writes' (8T-RW): NO underdrive and NO negative bitline were needed to meet T = 80 mV; only RB = 100 mV. Core PU/AX/PD = 90/180/90 nm, read stack 180/180 nm.",
    "8T-RW is valid only if no cell is ever half-selected (its half-select SNM, 30-94 mV, is shown but does not apply). The 8T-HS core is the same cell as the assisted 6T, plus the read stack.",
    "Levels sized by assist_ratio_sweep.py for a margin target T = 80 mV at FS/SF (sigma budget 12.1 mV); UD rounded to 1 mV, NBL rounded up to 5 mV; caps UD <= 100, NBL <= 150 mV. Vtrip is not in the assisted runs.",
    PENDING]

# ======================================================================= build
wb = Workbook()
d6, drv6 = unassisted("6T")
d8, drv8 = unassisted("8T")
sheet(wb, "6T", "6T SRAM cell - no assist", N6, [dict(
    title="6T, PU/AX/PD = 90/120/180 nm, no assist", assisted=False, vdds=UVDD, data=d6, drv=drv6,
    sizes=dict(pu=90, ax=120, pd=180), applicable="6T")], False, first=True)
sheet(wb, "8T", "8T SRAM cell - no assist", N8, [dict(
    title="8T, PU/AX/PD = 90/180/90 nm + 180 nm read stack, no assist", assisted=False, vdds=UVDD, data=d8, drv=drv8,
    sizes=dict(pu=90, ax=180, pd=90, rda=180, rdb=180), applicable="HS")], False)
sheet(wb, "6T with assist", "6T SRAM cell - with wordline underdrive + negative bitline", NA6, [dict(
    title="6T, PU/AX/PD = 90/90/180 nm; UD + NBL assist (levels in the table below)", assisted=True, vdds=AVDD,
    data=assisted(RAW6, "6T"), drv=DRV_HS, sizes=dict(pu=90, ax=90, pd=180), assist=A6, applicable="6T")], True)
sheet(wb, "8T with assist", "8T SRAM cell - with read-wordline boost (+ UD and NBL where half-select exists)", NA8, [
    dict(title="8T-HS (half-select present): PU/AX/PD = 90/90/180 nm + 180 nm read stack; UD + NBL + RB", assisted=True,
         vdds=AVDD, data=assisted(RAWHS, "HS"), drv=DRV_HS, sizes=dict(pu=90, ax=90, pd=180, rda=180, rdb=180),
         assist=AHS, applicable="HS"),
    dict(title="8T-RW (row-wide writes, no half-select): PU/AX/PD = 90/180/90 nm + 180 nm read stack; RB only", assisted=True,
         vdds=AVDD, data=assisted(RAWRW, "RW"), drv=DRV_RW, sizes=dict(pu=90, ax=180, pd=90, rda=180, rdb=180),
         assist=ARW, applicable="RW", has_leak=False)], True)
wb.save(OUT)
print("saved", OUT)
