#!/usr/bin/env python3
"""
Rule-based bitcell area estimate (FreePDK45 / FreePDK3D45 logic rules, techfile/spacing.txt).
Thin-cell topology: poly runs along the wordline, active along the bitline.
  height (bitline direction) = 2 contacted poly pitches   (two gate rows per cell; BL and GND contacts shared with the mirrored neighbour)
  width  (wordline direction) = n-strip | n-to-p well gap | p-strip | p-to-p gap | p-strip | p-to-n well gap | n-strip (+ read-stack strip for 8T)
This is an ESTIMATE (no drawn/DRC-clean layout). Real SRAM uses pushed rules, so a foundry cell would be smaller.
"""
import json, sys

R = {  # um, from spacing.txt (rule names in comments)
    "poly_w": 0.050,        # POLY1.WIDTH
    "poly_sp": 0.075,       # POLY1.SPACING
    "ct_w": 0.065,          # CONTACT.WIDTH
    "ct_sp": 0.075,         # CONTACT.SPACING
    "poly_ct": 0.035,       # POLY1.SPACING.CONTACT
    "act_w": 0.090,         # DIFF.WIDTH
    "act_sp": 0.080,        # DIFF.SPACING
    "act_poly": 0.050,      # DIFF.SPACING.POLY1  (field poly to active)
    "poly_endcap": 0.055,   # POLY1.ENCLOSURE.DIFF (gate extension beyond active)
    "well_enc": 0.055,      # NWELL.ENCLOSURE.DIFF / PWELL.ENCLOSURE.DIFF
    "m2_pitch": 0.140,      # METAL2 width 0.070 + spacing 0.070
}

def cpp(r=R):
    # contacted poly pitch: gate + 2 x gate-to-contact + contact
    return r["poly_w"] + 2 * r["poly_ct"] + r["ct_w"]

def cell(pu, ax, pd, rd=None, r=R):
    """widths in nm. Returns dict with height/width (um) and area (um^2)."""
    wn = max(ax, pd) / 1000.0           # PD and AX share one n-strip (jogged if unequal)
    wp = pu / 1000.0
    h = 2 * cpp(r)
    n_to_p = 2 * r["well_enc"]                          # n-active to p-active across the well edge
    p_to_p = max(r["act_sp"], r["poly_endcap"] + r["act_poly"])   # PU gate endcap must clear the other PU's active
    edge = r["act_sp"] / 2                              # half spacing to the mirrored neighbour's n-strip
    w = 2 * edge + 2 * wn + 2 * n_to_p + 2 * wp + p_to_p
    parts = dict(edge=2 * edge, n_strips=2 * wn, well_gaps=2 * n_to_p, p_strips=2 * wp, p_to_p=p_to_p)
    if rd:
        w += r["act_sp"] + rd / 1000.0                  # extra n-strip for the 2-high read stack (same 2 gate rows)
        parts["read_stack"] = r["act_sp"] + rd / 1000.0
    m2_tracks = int(w / r["m2_pitch"] + 1e-9)
    need = 5 if rd else 4                               # BL, BLB, VDD, GND (+ RBL)
    return dict(h_um=h, w_um=w, area_um2=h * w, m2_tracks_fit=m2_tracks, m2_tracks_needed=need, parts=parts)

CELLS = {
    "8T-RW 90/180/90 + 180/180 stack": dict(pu=90, ax=180, pd=90, rd=180),
    "6T 90/120/180 (unassisted pick)": dict(pu=90, ax=120, pd=180),
    "6T 90/90/180 (assisted pick)":    dict(pu=90, ax=90, pd=180),
}

if __name__ == "__main__":
    out = {}
    print(f"contacted poly pitch = {cpp()*1e3:.0f} nm  ->  cell height = {2*cpp()*1e3:.0f} nm")
    for name, s in CELLS.items():
        c = cell(**s)
        out[name] = c
        print(f"{name:36s} H x W = {c['h_um']*1e3:.0f} x {c['w_um']*1e3:.0f} nm = {c['area_um2']:.4f} um^2"
              f"  ({c['area_um2']/0.045**2:.0f} F^2 at F=45 nm)  M2 tracks fit {c['m2_tracks_fit']} (need {c['m2_tracks_needed']})")
    a8 = out["8T-RW 90/180/90 + 180/180 stack"]["area_um2"]
    a6 = out["6T 90/120/180 (unassisted pick)"]["area_um2"]
    print(f"8T/6T area ratio = {a8/a6:.3f}")
    json.dump(out, open("cell_areas.json", "w"), indent=1)
