#!/usr/bin/env python3
"""
Build a STAND-IN PDK for smoke-testing the scripts without FreePDK3D45.
Splits the PTM 45nm HP card (inputs/project_files/45nm_HP.pm) into NMOS_VTG.inc / PMOS_VTG.inc under
<out>/models/hspice/tran_models/models_{nom,ss,ff}/ (all three corners get the same card).
Numbers from this stand-in are NOT results for the real PDK.  Use:  PDK_DIR=<out> python3 sram_char.py --quick ...
usage: python3 make_standin_pdk.py inputs/project_files/45nm_HP.pm /tmp/pdk
"""
import os, sys
src, out = sys.argv[1], sys.argv[2]
t = open(src).read()
i = t.lower().index(".model  pmos")
n = t[:i].replace(".model  nmos  nmos", ".model NMOS_VTG nmos")
p = t[i:].replace(".model  pmos  pmos", ".model PMOS_VTG pmos")
for c in ("nom", "ss", "ff"):
    d = os.path.join(out, "models", "hspice", "tran_models", f"models_{c}")
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "NMOS_VTG.inc"), "w").write(n)
    open(os.path.join(d, "PMOS_VTG.inc"), "w").write(p)
print("stand-in PDK written to", out)
