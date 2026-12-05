#!/usr/bin/env python3
"""
CACTI 7 runs for the AMCAS KV-cache macro (recipe step 7), nominal 1.0 V, 45 nm itrs-hp periphery.
Every cell gets its own copy of tech_params/45nm.dat with the SRAM cell geometry replaced by the
rule-based estimate from cell_area.py, so CACTI's area / wire lengths / decoder loads use our cell.

Usage (from the folder holding this script, cell_area.py and cacti_base.cfg):
    python3 run_cacti.py --cacti-dir /Users/simonshibu/Documents/IIITH/cacti
Outputs: cacti_runs/<case>/<case>.cfg/.out and cacti_results.csv / cacti_results.json

Notes
 * CACTI 7.0.3 never parses "-single ended read ports" (sscanf bug in io.cc); the line is written as
   "-single ended:read:ports N", which the same sscanf does parse. Check "Single ended read ports : 1" in the .out.
 * In CACTI's mat model one access activates all 4 subarrays of a mat. A 128-bit access with no column
   multiplexing (required for row-wide writes) therefore means 4 subarrays x 32 columns, each with its
   activated row written in full:  Ndwl=4, Nspd=1, Ndcm=1, Ndsam1=Ndsam2=1.  Rows per bitline = 2048/Ndbl.
CACTI constants used later by macro_model.py (45 nm itrs-hp, 300 K; read from tech_params/45nm.dat and, for FO4, from
CACTI's own print_g_tp() in a debug build):  FO4 = 9.063 ps, I_off_n = I_off_p = 2.8e-7 A/um, Vdd = 1.0 V.
"""
import os, re, sys, csv, json, shutil, argparse, subprocess
from cell_area import cell as cell_geom, CELLS

F = 0.045                 # CACTI feature size at -technology 0.045 (um)
WIRE_LOCAL_PITCH = 2.5 * F  # CACTI wire_local pitch (2.5 F, 45nm.dat) - port tracks are added in these units

DESIGNS = {
    # name: (cell sizes, ports (rw, rd, wr, se))
    "8T-RW": (CELLS["8T-RW 90/180/90 + 180/180 stack"], (0, 1, 1, 1)),
    "6T":    (CELLS["6T 90/120/180 (unassisted pick)"],   (1, 0, 0, 0)),
}

def setp(txt, key, val):
    pat = re.compile(r'^' + re.escape(key) + r'.*$', re.M)
    if not pat.search(txt):
        raise KeyError(key)
    return pat.sub(lambda m: key + ' ' + val, txt, count=1)

def make_cfg(base, size, banks, bus, ports, temp_k, force=None, obj="0:0:0:0:100",
             dev="20:100000:100000:100000:100000"):
    rw, rd, wr, se = ports
    t = base.replace("-single ended read ports", "-single ended:read:ports")
    P = [("-size (bytes)", str(size)), ("-block size (bytes)", str(bus // 8)), ("-associativity", "1"),
         ("-read-write port", str(rw)), ("-exclusive read port", str(rd)), ("-exclusive write port", str(wr)),
         ("-single ended:read:ports", str(se)), ("-UCA bank count", str(banks)),
         ("-Data array cell type -", '"itrs-hp"'), ("-Data array peripheral type -", '"itrs-hp"'),
         ("-Tag array cell type -", '"itrs-hp"'), ("-Tag array peripheral type -", '"itrs-hp"'),
         ("-output/input bus width", str(bus)), ("-operating temperature (K)", str(temp_k)),
         ("-cache type", '"ram"'),
         ("-design objective (weight delay, dynamic power, leakage power, cycle time, area)", obj),
         ("-deviate (delay, dynamic power, leakage power, cycle time, area)", dev),
         ("-Optimize ED or ED^2 (ED, ED^2, NONE):", '"NONE"'),
         ("-Wire signaling (fullswing, lowswing, default) -", '"default"'),   # "fullswing" trips an assert in wire.cc
         ("-Add ECC -", '"false"'), ("-Print input parameters -", '"true"'),
         ("-Force cache config -", '"true"' if force else '"false"')]
    for k, v in P:
        t = setp(t, k, v)
    if force:
        for k, v in zip(["-Ndwl", "-Ndbl", "-Nspd", "-Ndcm", "-Ndsam1", "-Ndsam2"], force):
            t = setp(t, k, str(v))
    return t

def tech_for_cell(src_tech, dst_tech, sizes, ports, tiny_cell=False):
    """Write a 45nm.dat whose SRAM (mem type 0) itrs-hp entries describe our cell.
       CACTI adds port tracks: h += 2p*(wr+rw-1+rd), w += 2p*(rw-1+(rd-se)+wr) + p*se, so subtract them here."""
    rw, rd, wr, se = ports
    g = cell_geom(**sizes)
    p = WIRE_LOCAL_PITCH
    add_h = 2 * p * (wr + rw - 1 + rd)
    add_w = 2 * p * (rw - 1 + (rd - se) + wr) + p * se
    bh, bw = g["h_um"] - add_h, g["w_um"] - add_w
    assert bh > 0 and bw > 0
    vals = {"-area_cell": bh * bw / F**2, "-asp_ratio_cell": bh / bw,
            "-Wmemcella": sizes["ax"] / 1000 / F, "-Wmemcellpmos": sizes["pu"] / 1000 / F,
            "-Wmemcellnmos": sizes["pd"] / 1000 / F}
    if tiny_cell:   # periphery-leakage run: cell inverters shrunk to ~0. The access width is kept so that wordline load,
                    # bitline cap and hence every periphery device size stay identical; the result still contains the
                    # access-device leakage, so it is an upper bound on the periphery leakage.
        vals.update({"-Wmemcellpmos": 1e-3, "-Wmemcellnmos": 1e-3})
    lines = open(src_tech).read().split("\n")
    out = []
    for ln in lines:
        k = ln.split(" ")[0]
        tok = ln.split()
        # SRAM rows are the ones whose first number (memory type) is 0; replace the itrs-hp column (first value)
        if k in vals and len(tok) >= 8 and tok[2] == "0":
            tok[3] = f"{vals[k]:.6g}"
            ln = " ".join(tok)
        out.append(ln)
    open(dst_tech, "w").write("\n".join(out))
    return dict(cell_h_um=g["h_um"], cell_w_um=g["w_um"], cell_area_um2=g["area_um2"],
                cacti_base_h_um=bh, cacti_base_w_um=bw)

NUM = r"([-+0-9.eE]+|inf|nan)"
FIELDS = {
    "access_ns": r"Access time \(ns\): " + NUM,
    "cycle_ns": r"Cycle time \(ns\):\s+" + NUM,
    "E_read_nJ": r"Total dynamic read energy per access \(nJ\): " + NUM,
    "E_write_nJ": r"Total dynamic write energy per access \(nJ\): " + NUM,
    "leak_bank_mW": r"Total leakage power of a bank \(mW\): " + NUM,
    "gleak_bank_mW": r"Total gate leakage power of a bank \(mW\): " + NUM,
    "Ndwl": r"Best Ndwl : " + NUM, "Ndbl": r"Best Ndbl : " + NUM, "Nspd": r"Best Nspd : " + NUM,
    "Ndcm": r"Best Ndcm : " + NUM, "Ndsam1": r"Best Ndsam L1 : " + NUM, "Ndsam2": r"Best Ndsam L2 : " + NUM,
    "t_htree_in_ns": r"H-tree input delay \(ns\): " + NUM,
    "t_dec_wl_ns": r"Decoder \+ wordline delay \(ns\): " + NUM,
    "t_bitline_ns": r"Bitline delay \(ns\): " + NUM,
    "t_sa_ns": r"Sense Amplifier delay \(ns\): " + NUM,
    "t_htree_out_ns": r"H-tree output delay \(ns\): " + NUM,
    "E_htree_nJ": r"Total energy in H-tree \(that includes both address and data transfer\) \(nJ\): " + NUM,
    "E_htree_bank_out_nJ": r"Output Htree inside bank Energy \(nJ\): " + NUM,
    "E_dec_nJ": r"Decoder \(nJ\): " + NUM,
    "E_wl_nJ": r"Wordline \(nJ\): " + NUM,
    "E_blmux_nJ": r"Bitline mux & associated drivers \(nJ\): " + NUM,
    "E_samux_nJ": r"Sense amp mux & associated drivers \(nJ\): " + NUM,
    "E_pre_nJ": r"Bitlines precharge and equalization circuit \(nJ\): " + NUM,
    "E_bl_nJ": r"Bitlines \(nJ\): " + NUM,
    "E_sa_nJ": r"Sense amplifier energy \(nJ\): " + NUM,
    "E_subarr_drv_nJ": r"Sub-array output driver \(nJ\): " + NUM,
    "leak_htree_mW": r"Total leakage power in H-tree \(that includes both address and data network\) \(\(mW\)\): " + NUM,
    "area_mm2": r"Data array: Area \(mm2\): " + NUM,
    "height_mm": r"Data array: Area \(mm2\): [^\n]*\n\s*Height \(mm\): " + NUM,
    "width_mm": r"Data array: Area \(mm2\): [^\n]*\n\s*Height \(mm\): [^\n]*\n\s*Width \(mm\): " + NUM,
    "efficiency_pct": r"Area efficiency \(Memory cell area/Total area\) - " + NUM,
    "mat_h_mm": r"MAT Height \(mm\): " + NUM, "mat_w_mm": r"MAT Length \(mm\): " + NUM,
    "sub_h_mm": r"Subarray Height \(mm\): " + NUM, "sub_w_mm": r"Subarray Length \(mm\): " + NUM,
    "se_ports_parsed": r"Single ended read ports\s*: " + NUM,
    "FO4_s": r"FO4\s*=\s*" + NUM,
    "htree_wire": r"Data array, H-tree wire type: ([^\n]+)",
}

def parse(o):
    r = {}
    for k, p in FIELDS.items():
        m = re.search(p, o)
        if k == "htree_wire":
            r[k] = m.group(1).strip() if m else None
        else:
            r[k] = float(m.group(1)) if m else None
    return r

def run_case(cacti_dir, base, name, design, size, banks, bus, temp_k, force, tiny_cell=False):
    sizes, ports = DESIGNS[design]
    d = os.path.abspath(os.path.join("cacti_runs", name))
    os.makedirs(os.path.join(d, "tech_params"), exist_ok=True)
    geo = tech_for_cell(os.path.join(cacti_dir, "tech_params", "45nm.dat"),
                        os.path.join(d, "tech_params", "45nm.dat"), sizes, ports, tiny_cell)
    for fn in os.listdir(os.path.join(cacti_dir, "tech_params")):
        if fn != "45nm.dat":
            shutil.copy(os.path.join(cacti_dir, "tech_params", fn), os.path.join(d, "tech_params", fn))
    if os.path.exists(os.path.join(cacti_dir, "contention.dat")):
        shutil.copy(os.path.join(cacti_dir, "contention.dat"), d)
    cfgp = os.path.join(d, name + ".cfg")
    open(cfgp, "w").write(make_cfg(base, size, banks, bus, ports, temp_k, force))
    rr = subprocess.run([os.path.join(cacti_dir, "cacti"), "-infile", cfgp], cwd=d,
                        capture_output=True, text=True, timeout=600)
    o = rr.stdout + rr.stderr
    open(os.path.join(d, name + ".out"), "w").write(o)
    res = dict(case=name, design=design, size_B=size, banks=banks, bus_bits=bus, temp_K=temp_k,
               forced=str(force) if force else "cacti-optimised", ok="Access time" in o)
    res.update(geo)
    res.update(parse(o))
    if res["ok"] and res["Ndbl"]:
        sets = size / banks / (bus / 8)
        res["rows_per_bitline"] = sets / (res["Ndbl"] * res["Nspd"])
        res["cols_per_subarray"] = bus * res["Nspd"] / res["Ndwl"]
    if not res["ok"]:
        print(f"  {name}: CACTI found no valid organisation (see {name}.out)")
    return res

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cacti-dir", default="/Users/simonshibu/Documents/IIITH/cacti")
    ap.add_argument("--temp-k", type=int, default=300, help="CACTI temperature (300-400 K, steps of 10)")
    a = ap.parse_args()
    base = open("cacti_base.cfg").read()
    SIZE, BANKS, BUS = 131072, 4, 128          # 128 KB = 4 banks x 32 KB, 128-bit word
    # Three organisation families per cell:
    #  phys_<R>r : 128-column subarrays, R rows (Ndwl=2, Nspd=2, Ndsam1=4).  This is the PHYSICAL geometry we want
    #              (one 128-cell row per access, written in full).  CACTI itself models it as 4 active subarrays
    #              with a 4:1 sense-amp mux, so from these runs we use the geometry/area and the periphery
    #              (decoder, H-tree, output driver) only; bitline/wordline/sense energy is rebuilt in macro_model.py.
    #  cacti_rw_<R>r : CACTI-native mux-free 128-bit access = 4 subarrays x 32 columns (Ndwl=4, Nspd=1, no mux).
    #              Pure CACTI, row-wide by CACTI's own rules, but 32-column subarrays -> poor area efficiency.
    #  opt       : CACTI's own choice (area objective, 20 % delay slack) - column-muxed, i.e. a standard 6T-style macro.
    cases = []
    for design in ("8T-RW", "6T"):
        for ndbl, nrows in ((16, 64), (8, 128), (4, 256)):
            cases.append((f"{design}_phys_{nrows}r", design, (2, ndbl, 2, 1, 4, 1), False))
        for ndbl, nrows in ((32, 64), (16, 128), (8, 256)):
            cases.append((f"{design}_cacti_rw_{nrows}r", design, (4, ndbl, 1, 1, 1, 1), False))
        cases.append((f"{design}_opt", design, None, False))
    rows = []
    for name, design, force, tiny in cases:
        r = run_case(a.cacti_dir, base, name, design, SIZE, BANKS, BUS, a.temp_k, force, tiny)
        r["tiny_cell"] = tiny
        rows.append(r)
        if r["ok"]:
            print(f"{name:16s} rows={r.get('rows_per_bitline',0):4.0f} cols={r.get('cols_per_subarray',0):4.0f} "
                  f"area={r['area_mm2']:.4f} mm2 eff={r['efficiency_pct']:.1f}% t_acc={r['access_ns']:.3f} ns "
                  f"t_cyc={r['cycle_ns']:.3f} ns E_rd={r['E_read_nJ']*1e3:.2f} pJ E_wr={r['E_write_nJ']*1e3:.2f} pJ "
                  f"se_parsed={r['se_ports_parsed']:.0f}")
    keys = list(rows[0].keys())
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with open("cacti_results.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    json.dump(rows, open("cacti_results.json", "w"), indent=1)
    print("-> cacti_results.csv, cacti_results.json")

if __name__ == "__main__":
    main()
