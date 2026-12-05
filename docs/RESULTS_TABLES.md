# RESULTS_TABLES — key numbers found so far (transcribed from the user's runs on FreePDK3D45, ngspice, VTG, L = 50 nm, 27 C)

Notation: widths PU/AX/PD in nm. "worst" = worst corner (FS stability, SF write, SS IREAD). mV unless stated. Raw per-corner data for steps 1-4 is in `workbook/SRAM_specs_6T_8T.xlsx` (hard-coded blue cells + formulas); raw MC data lives in the user's `mc_results/` and `mc_assist_out/` folders (not in this package).

## A. Unassisted cells, worst-corner (step 2/4)
6T 90/120/180 (beta 1.5, gamma 0.75)
| VDD | 0.30 | 0.35 | 0.40 | 0.45 | 0.50 |
|---|---|---|---|---|---|
| Hold SNM FS | 87.0 | 109.1 | 131.0 | 152.7 | 174.1 |
| Read SNM FS (= half-select) | 31.0 | 42.6 | 54.0 | 65.3 | 76.6 |
| Write margin SF | 38.3 | 45.5 | 55.0 | 66.4 | 82.5 |
| IREAD SS [uA] | 0.151 | 0.479 | 1.341 | 3.192 | 6.372 |
| Write time SF [ns] | 0.744 | 0.260 | 0.104 | 0.051 | 0.031 |
| DRV worst | 105 mV (FS) |

8T-A 90/180/90 + 180 nm read stack, no read boost
| VDD | 0.30 | 0.35 | 0.40 | 0.45 | 0.50 |
|---|---|---|---|---|---|
| Hold SNM FS (= read SNM) | 95.6 | 118.2 | 140.4 | 162.4 | 184.1 |
| Half-select SNM FS | 20.3 | 30.3 | 39.8 | 48.5 | 55.9 |
| Write margin SF | 73.5 | 82.2 | 93.0 | 106.9 | 122.5 |
| IREAD SS [uA] | 0.185 | 0.586 | 1.633 | 3.893 | 7.801 |
| DRV worst | 95 mV (FS) |

Sigma budget = worst margin / 6.6 (old convention): 6T at 0.40 V: 8.2 mV; 8T write (row-wide) 14.1 mV; 8T half-select 6.0 mV.

## B. Step 3 findings (unassisted ratio sweep, 6T)
Margins depend on ratios only (equal-width triplets 90/90/90, 135/135/135, 180/180/180 give identical margins). Ridge where read SNM ~ write margin:
| PU/AX/PD | beta, gamma | RSNM/WM @0.40 | RSNM/WM @0.50 | IREAD SS @0.40 [uA] | gate width |
|---|---|---|---|---|---|
| 90/90/90 | 1, 1 | 54/52 | 75/78 | 1.28 | 540 |
| 100/135/200 | 1.48, 0.74 | 54/55 | 76/82 | 2.51 | 870 |
| 135/180/270 | 1.5, 0.75 | 54/54 | 77/81 | 3.42 | 1170 |
Best FS read SNM anywhere in the swept ratio space at 0.4 V: 72 mV (hold SNM 131) -> ratios cannot fix sub-0.5 V 6T. Picked 6T 90/120/180 (min width at PU; 780 nm). 8T read stack: 180 nm gives IREAD ~ 114 % of the old 6T baseline.

## C. Assist sweeps with ideal sources (nominal-sigma-free), 6T 90/120/180 at the worst corners
UD effect, 0.40 V: UD 0/25/50/75/100/150 mV -> read SNM 54.0/63.7/73.2/82.3/91.0/106.3; IREAD SS 1.341/1.009/0.710/0.470/0.294/0.100 uA; write margin (NBL=0) 55/26/-2/-28/-53/-101.
UD effect, 0.50 V: read SNM 76.6/86.1/95.6/105.0/114.3/131.8; IREAD 6.372/5.231/4.133/3.128/2.258/1.013; write margin 82.5/55.0/27.5/1.2/-23.8/-72.5.
Rules of thumb: UD adds ~0.35-0.38 mV read SNM per mV and costs ~1.0-1.1 mV write margin per mV (when it acts on the write WL too); NBL adds 1:1 to write margin (by definition) and its leakage rises ~5x per extra 50 mV.
NBL cost per unselected cell (FF, 27 C), 6T 90/120/180, 0.40 V: NBL 50/100/150/200 -> leak 3.6/21.5/116/534 nA, droop 0.13/0.65/3.48/17.3 mV. 0.35 V: NBL 200 mV droop 36.5 mV (6T), 70.9 (8T); at 0.30 V NBL 200 flips the state.
8T read-wordline boost (SS): RB 50/100/150 mV -> IREAD x1.3/x1.5/x1.6 (0.40 V: 1.633 -> 2.156/2.441/2.635 uA); gain flattens beyond 100 mV.
Balanced 6T points (NBL 100, read SNM = write margin): UD ~70 at 0.35 V (68 mV, 10.4 sigma-budget), 68 at 0.40 (80 mV), 69 at 0.45 (92), 72 at 0.50 (104).
8T-RW without half-select: only NBL ~36/47/56/62 mV is needed to reach the hold-SNM ceiling at 0.35/0.40/0.45/0.50 V.

## D. Assisted step 3 + 4 (margin target T = 80 mV, caps UD<=100, NBL<=150)
Picks: 6T 90/90/180 (beta 2, gamma 1, 720 nm); 8T-HS 90/90/180 + stack (1080 nm); 8T-RW 90/180/90 + stack (1080 nm). Assist (UD/NBL mV): 0.35: 93/150; 0.40: 54/105; 0.45: 21/55; 0.50: 0/20; RB 100 (8T).
Worst-corner after rerun (UD not rounded up):
| VDD | 0.35 | 0.40 | 0.45 | 0.50 |
|---|---|---|---|---|
| 6T/8T-HS margin (min of half-select SNM FS, write SF) | 79.9 | 80.1 | 79.8 | 81.2 |
| 6T IREAD SS [uA] | 0.075 | 0.523 | 2.144 | 5.324 |
| 8T-HS IREAD SS [uA] (RB 100) | 0.890 | 2.441 | 5.755 | 11.332 |
| NBL leak FF [nA/cell] | 75.7 | 18.6 | 3.5 | 1.1 |
| NBL droop FS [mV] | 13.38 | 1.27 | 0.15 | 0.05 |
| 8T-RW margin (hold FS, write SF), no UD/NBL | 82.2 | 93.0 | 106.9 | 122.5 |
DRV worst: 105 mV (6T, 8T-HS), 95 mV (8T-RW). Half-select SNM of 8T-RW (not applicable): 30.3/39.8/48.5/55.9 at FS.

## E. Monte Carlo with mismatch (mc_sram.py): sigma-equivalent of per-cell failure (P_cell in brackets), N_MC = N_IS = 1000, seed 20261128
Pass needs ~5.6 sigma (Y128 >= 99 %). "Y128" yield of 128 KB. Failure events: hold, read/half-select SNM, write (x2 each).
6T 90/120/180 (no assist)
| A_VT | 0.35 | 0.40 | 0.45 | 0.50 |
|---|---|---|---|---|
| 1 | 2.53 (5.7e-3) | 3.26 (5.6e-4) | 4.28 (9.2e-6) | 5.56 (1.35e-8) Y128 0.986 |
| 2 | 0.94 (1.75e-1) | 1.40 (8.1e-2) | 1.97 (2.5e-2) | 2.64 (4.2e-3) |
| 3 | 0.18 (4.3e-1) | 0.59 (2.8e-1) | 1.09 (1.4e-1) | 1.57 (5.8e-2) |
| 4 | -0.33 (6.3e-1) | 0.07 (4.7e-1) | 0.50 (3.1e-1) | 0.93 (1.8e-1) |
6T-A 90/90/180, assist per Sec. D (limiting event: write)
| A_VT | 0.35 | 0.40 | 0.45 | 0.50 |
|---|---|---|---|---|
| 1 | 4.68 (1.5e-6) | 4.84 (6.6e-7) | 4.68 (1.4e-6) | 4.87 (5.6e-7) |
| 2 | 2.19 (1.4e-2) | 2.35* (9.5e-3) *100-sample quick value, recompute | 2.17 (1.5e-2) | 2.27 (1.2e-2) |
| 3 | 1.30 (9.8e-2) | 1.33 (9.2e-2) | 1.26 (1.0e-1) | 1.33 (9.2e-2) |
| 4 | 0.74 (2.3e-1) | 0.75 (2.3e-1) | 0.69 (2.5e-1) | 0.76 (2.2e-1) |
8T 90/180/90, no assist, half-select present [HS] (limiting: stab)
| A_VT | 0.35 | 0.40 | 0.45 | 0.50 |
|---|---|---|---|---|
| 1 | 2.65 (4.1e-3) | 3.58 (1.7e-4) | 4.40 (5.4e-6) | 5.08 (1.9e-7) |
| 2 | 1.08 (1.4e-1) | 1.55 (6.0e-2) | 1.99 (2.3e-2) | 2.36 (9.2e-3) |
| 3 | 0.40 (3.5e-1) | 0.74 (2.3e-1) | 1.10 (1.4e-1) | 1.39 (8.2e-2) |
| 4 | -0.11 (5.4e-1) | 0.22 (4.1e-1) | 0.55 (2.9e-1) | 0.84 (2.0e-1) |
8T 90/180/90, no assist, row-wide writes [RW] (limiting: write)
| A_VT | 0.35 | 0.40 | 0.45 | 0.50 |
|---|---|---|---|---|
| 1 | 5.03 (2.5e-7) | **6.04 (7.9e-10) PASS** | **7.50 (3.1e-14) PASS** | **9.34 (5.0e-21) PASS** |
| 2 | 2.39 (8.5e-3) | 2.89 (2.0e-3) | 3.65 (1.3e-4) | 4.59 (2.3e-6) Y128 0.09 |
| 3 | 1.46 (7.2e-2) | 1.80 (3.6e-2) | 2.32 (1.0e-2) | 2.97 (1.5e-3) |
| 4 | 0.96 (1.7e-1) | 1.25 (1.1e-1) | 1.64 (5.0e-2) | 2.14 (1.6e-2) |
8T-HS-A (90/90/180 + stack, assist Sec. D, RB 100): same as 6T-A within noise (1.51e-6 .. 2.3e-1); e.g. A_VT 1: 4.67/4.83/4.68/4.87; A_VT 2: 2.17/2.27/2.17/2.27; A_VT 3: 1.28/1.34/1.26/1.32; A_VT 4: 0.73/0.76/0.69/0.77.
8T-RW-A (90/180/90 + stack, RB 100 only): A_VT 1: 5.01/**6.04**/**7.52**/**9.36**; A_VT 2: 2.35/2.90/3.66/4.61; A_VT 3: 1.43/1.82/2.35/3.01; A_VT 4: 0.94/1.25/1.67/2.18 (pass at A_VT 1, 0.40-0.50 V; 6.6 sigma from 0.45 V).
Observations: failure probability scales roughly with sigma_margin ~ linear in A_VT (6T-A write: effective sigma ~17/33/49/67 mV at A_VT 1-4 at 0.40 V). Naive Gaussian extrapolation from the plain-MC body is badly off in deep tails (8T-RW A_VT 1: x12 at 0.40 V, x160 at 0.45 V, x3800 at 0.50 V, pessimistic). A_VT=1 results: assisted 6T is flat ~4.7-4.9 sigma over VDD (assists sized to a constant 80 mV margin) and is WORSE than the unassisted 6T at 0.50 V (5.56).
Runtime (user's M2, 8 jobs): ~5.5 min/case; total 53 min.

## F. Assist sweep with mismatch (mc_assist.py), A_VT = 2.4, N_IS = 500, pass = Y128 >= 99 %
Importance-sampling-verified points (UD/NBL in mV; * = beyond the old caps UD<=100/NBL<=150). sigma = IS sigma-equivalent, limiting event in every row: column disturb ("dist").
| Circuit | VDD | UD/NBL | screen sigma | IS sigma | Y128 |
|---|---|---|---|---|---|
| 8T row-wide 90/180/90 | 0.35 | 0/70 | 3.51 | 3.16 | 0.000 |
| | 0.40 | 0/90 | 4.36 | 3.63 | 0.000 |
| | 0.45 | 0/70 | 4.65 | **5.17** | 0.884 |
| | 0.45 | 0/100 | 5.48 | 4.30 | 0.000 |
| | 0.50 | 0/80 | 5.71 | **5.93** | **0.998 PASS** |
| | 0.50 | 0/110 | 6.55 | 5.04 | 0.784 |
| 6T 90/90/180 row-wide | 0.45 | 175/140* | 4.36 | 3.38 | 0 |
| | 0.50 | 75/130 | 4.60 | 4.41 | 0.005 |
| | 0.50 | 175/160* | 5.24 | 3.67 | 0 |
| 6T 90/120/180 row-wide | 0.40 | 175/110* | 3.90 | 3.11 | 0 |
| | 0.45 | 100/120 | 4.60 | 3.85 | 0 |
| | 0.50 | 125/140* | 5.64 | 4.23 | 0 |
| 6T 90/120/180 shared-WL | 0.45 | 50/140 | 3.64 | 3.22 | 0 |
| | 0.50 | 75/160* | 4.47 | 3.63 | 0 |
| 6T 90/90/180 shared-WL | 0.50 | 50/170* | 4.22 | 3.42 | 0 |
| 8T half-select 90/90/180 | 0.50 | 50/170* | 4.22 | 3.42 | 0 |
Best sigma-equivalent per circuit (IS where verified; "hopeless" cells = screen only, best screen sigma < 3.5):
| VDD | 6T 120 shared | 6T 120 row-wide | 6T 90 shared | 6T 90 row-wide | 8T half-select | 8T row-wide |
|---|---|---|---|---|---|---|
| 0.30 | 1.32 | 2.24 | 1.34 | 2.04 | 1.34 | 2.73 |
| 0.35 | 2.09 | 3.16 | 2.01 | 2.79 | 2.01 | 3.16 |
| 0.40 | 2.84 | 3.11 | 2.71 | 3.46 | 2.71 | 3.63 |
| 0.45 | 3.22 | 3.86 | 3.42 | 3.38 | 3.42 | 5.17 |
| 0.50 | 3.63 | 4.23 | 3.42 | 4.41 | 3.42 | **5.93 PASS** |
Costs at the 0.50 V pass point (8T row-wide, NBL 80, RB 100): nominal NBL leakage 20.5 nA per unselected cell (FF) = 2.63 uA per 128-cell column; IREAD SS ~11.3 uA. At 0.45 V NBL 70: 12.8 nA/cell, 1.64 uA/column; 0.40 V NBL 90: 23.3 nA/cell, 2.98 uA/column. 6T row-wide needs UD up to 175 mV -> IREAD 0.02-0.1x of baseline.
Conclusion: only the 8T with ROW-WIDE writes reaches the yield target (0.50 V); the screen's ranking of NBL levels is wrong (IS shows an optimum, too much NBL hurts through the column-disturb event). Not yet checked: temperature (leakage-driven disturb), finer NBL scan, A_VT anchoring.

## G. Friend's report (45 nm HP PTM, 6T 1:1:2 = 65/65/130 nm, L 45 nm), numbers as stated there
0.50 V: RSNM 60.8 mV (FS), WSNM 356.9 mV (SF) with WLUD 100 mV (VWL 0.40 V) + NBL -0.20 V; unassisted iso-area baseline (75/95/170) needs 0.65 V (RSNM 59.1, WSNM 194.9). CACTI 7 (256 KB, 4 banks, 128-bit I/O, itrs-hp 45 nm, 1.0 V): area 0.944 mm2 (73.88 % array efficiency), read 57.46 pJ, write 69.18 pJ, 304.51 mW leakage at 350 K; iso-area tile 1.057 mm2; claims 33.6 % read-energy and 30.6 % write-energy reduction and 4.3x live leakage reduction vs the 0.65 V baseline. CIM: CSNR 28.48 dB at VWL 0.34 V, 16 rows. No mismatch analysis (see HANDOFF_CONTEXT.md section 10).
