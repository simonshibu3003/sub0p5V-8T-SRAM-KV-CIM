# Recipe step 7: array organisation + CACTI-style model (8T row-wide, 128 KB)

Decisions (all defaults, confirmed 1 Dec 2026): VDD 0.40 / 0.45 / 0.50 V + 1.0 V CACTI anchor (NBL 90 / 70 / 80 mV, RB 100 mV);
128 KB = 4 banks x 32 KB, 128-bit word = one full 128-cell row (row-wide, no half-select); cell area from FreePDK45 rules;
leakage at 27 C and 85 C; no frequency target (max frequency is reported).

## Run on the Mac (from this folder; sram_char.py here is the same file as in ../scripts)
```
cd /Users/simonshibu/Documents/IIITH/AMCAS_final/AMCAS_handoff/step7_array
python3 array_char.py --quick
python3 array_char.py --jobs 2
python3 macro_model.py
```
Optional, to reproduce the CACTI numbers with your own CACTI binary (takes seconds):
```
python3 run_cacti.py --cacti-dir /Users/simonshibu/Documents/IIITH/cacti
```
`array_char.py` does about 1,800 short ngspice runs (about 40 s single-threaded in the sandbox on the stand-in PDK).
Paste back the tables `array_char.py` prints, plus `macro_summary.txt`.

## Files
| file | what |
|---|---|
| cell_area.py / cell_areas.json | rule-based thin-cell area (spacing.txt rules): 8T-RW 370 x 1205 nm = 0.446 um2; 6T 90/120/180 370 x 945 nm = 0.350 um2 (ratio 1.27) |
| run_cacti.py, cacti_base.cfg | CACTI 7 runs with the cell geometry patched into a per-run copy of tech_params/45nm.dat |
| cacti_results.csv / .json | CACTI results (real CACTI output, 1.0 V, 300 K, itrs-hp periphery) |
| array_char.py | ngspice array effects: line caps, nominal + 5.6-sigma-weak read current, bitline leakage, cell leakage, NBL column disturb, write time, FO4, Ioff/Ion; 27/85 C, 5 corners |
| macro_model.py | combines both into area, energy/bit, leakage, access/cycle time, fmax, array checks at each VDD |

## CACTI findings (1.0 V, real CACTI output)
* CACTI's `-single ended read ports` line is never parsed (scanf bug in io.cc). The script writes it as `-single ended:read:ports 1`; check `Single ended read ports : 1` in the .out.
* `Wire signaling "fullswing"` crashes CACTI 7.0.3 (assert in wire.cc); "default" is used (it picks full-swing repeated wires).
* CACTI activates all 4 subarrays of a mat per access. Its own choice for 128 KB is 512 rows x 128 columns with a 4:1 sense-amp mux. That layout is NOT row-wide, so it would bring back half-select. Its mux-free 128-bit option is 32-column subarrays, at 22 % array efficiency.
* So the model uses the physical organisation: 128-column subarrays (CACTI "phys" runs) for the geometry, area and periphery. Bitline, wordline and sense energy for ONE fully-accessed 128-cell row is rebuilt from SPICE.

| organisation (128 KB, 4 banks) | 8T-RW area mm2 / eff | 6T area mm2 / eff |
|---|---|---|
| 128 cols x 64 rows | 1.876 / 24.9 % | 1.119 / 32.8 % |
| 128 cols x 128 rows (default) | 1.333 / 35.1 % | 0.861 / 42.6 % |
| 128 cols x 256 rows | 1.026 / 45.6 % | 0.701 / 52.3 % |
| CACTI mux-free (32 cols x 128 rows) | 2.135 / 21.9 % | 1.365 / 26.9 % |
| CACTI optimum (512 rows, 4:1 mux, not row-wide) | 0.806 / 58.0 % | 0.558 / 65.6 % |

## Assumptions to know about (all in macro_model.py constants)
CACTI energies scaled by VDD^2, delays by FO4_VTG(VDD, SS) / 9.063 ps, periphery leakage by Ioff_VTG*VDD / (2.8e-7 A/um * 1 V).
Periphery runs at the array VDD (single rail).
8T read: RBL sensed at VDD/2, full-swing recharge of half the columns.
NBL from a boost capacitor C_b = C_BL*NBL/(VDD-NBL); the RWL boost rail is ideal.
Write driver and precharge device 0.5 um; 1.5 fF extra per bitline.
Weak-cell read current = minimum over 7 directions on a 5.6-sigma circle of the two read-path devices; flipped cells are excluded (they are stability failures, already in the MC).
Not covered: recipe step 6 (real WL pulse), sense-amp offset, assist-generator area.

## Time-limited column disturb + NBL refinement (mc_disturb_tr.py)
Needs sram_char.py, mc_sram.py, mc_assist.py in this folder (identical copies of ../scripts).
```
python3 mc_disturb_tr.py --quick
caffeinate -i nice -n 19 python3 mc_disturb_tr.py --jobs 4 --pause 5
python3 mc_disturb_tr.py --summary-only
```
Default: VDD 0.45 V, 27 and 85 C, NBL scanned 40-110 mV in 10 mV steps, T_NBL 50 / 100 / 200 ps, T0 50 ps, N_IS 500.
It is resumable: rerun the same command after an interruption. Results go to disturb_tr_out/ (summary.txt).
The static rows at 27 C should come out close to mc_assist.py's 5.17 sigma at NBL 70 mV; that is the validation.
Expect roughly 30-40 min at --jobs 4 (about 2 h single-threaded).

## Retention mode and 0.45 vs 0.50 V (retention_char.py, mc_disturb_tr.py at 0.50 V)
```
python3 retention_char.py --quick
caffeinate -i nice -n 19 python3 retention_char.py --jobs 4
caffeinate -i nice -n 19 python3 mc_disturb_tr.py --vdd 0.50 --t-nbl 100 200 --jobs 4 --pause 5
```
retention_char.py: leakage of one 8T-RW cell and its hold-failure probability (A_VT 2.4, importance sampling) at
retention VDDs 0.20-0.35 V, 27 and 85 C -> retention_char.json (read by ../cim_gpt2/step8_energy.py).
mc_disturb_tr.py --vdd 0.50: the transient Monte Carlo at 0.50 V and both temperatures (the 0.50 V yield had only
been computed at 27 C with the static test, 5.93 sigma). About 15 min at --jobs 4.

## SNM vs energy/bit at iso-area against a standard 6T (pareto_iso_area.py)
```
python3 pareto_iso_area.py --quick
caffeinate -i nice -n 19 python3 pareto_iso_area.py --jobs 4 --cacti-dir /Users/simonshibu/Documents/IIITH/cacti
```
Designs: 8T-RW (0.446 um2), the standard 6T 90/120/180 (0.350 um2), and two 6T cells that fill the 8T's area:
6T-iso-up (133/178/267, same ratios) and 6T-iso-best (best FS read SNM that fits, found by a grid search), each also
with wordline underdrive + NBL ('+A'). VDD 0.40-1.00 V. Nominal worst-corner SNM and a statistical SNM (the SNM
level kept at the 99 %-yield tail of 128 KB, A_VT 2.4, FORM + importance-sampling check) against read and write energy
per bit (macro_model.py formulas; one extra CACTI run for the iso-area 6T geometry). Resumable; results in pareto_out/
(summary.txt, pareto.csv, pareto.png if matplotlib is installed).
Workbook sheet: `python3 add_pareto_sheet.py --wb ../workbook/SRAM_specs_6T_8T.xlsx` (sheet 'Iso-area Pareto' + section 10
of '8T final spec'). pareto_out/pareto.png was drawn from pareto.csv (matplotlib is not in the system python3).

## 8T vs 8T + AWAC (awac_char.py)
Adaptive Write-Assist Circuit of Qiu et al., IEEE TCAS-I 73(5), 2026 (Fig. 5), built at transistor level on one
128-row column of the 0.45 V 8T-RW tile (one AWAC per column per subarray), against the chosen 'NBL always' column.
```
python3 awac_char.py --quick
caffeinate -i nice -n 19 python3 awac_char.py --jobs 4
```
Needs the VTL model files of the PDK (the fail detector uses low-Vt devices, as in the paper). Measures write time,
write energy (assist fired / not fired), detection delay, false triggering at FF 85 C, periphery leakage, transistor
count, and by importance sampling P_write (both columns), the share of writes that fire AWAC and the resulting
column-disturb exposure; then the tile area, leakage and GPT-2 energy per token. Resumable; results in awac_out/.

v2 (after the first full run): the first run's 'NBL always' column was not the chosen design - its boost time used the
TT bitline fall time and C0 came from the ideal coupling formula, so at SF the bitline reached only -80 mV and even a
typical cell failed (P_cell 1e-3 instead of 4e-10), and the importance sampling had ESS 1-4. v2 times the boost from the
SF fall, sizes C0 (with the boost inverter) by simulation for -110 mV at SF, adds a control column 'NBL, same window'
(the 200 ps NBL pulse at the end of a window as long as AWAC's), uses two-stage importance sampling with a defensive
zero component (N = 1200 per event), and runs mc_disturb_tr.py's disturb task at 0.5-4 ns NBL exposure, because AWAC
keeps NBL on from detection to the end of the window. Old results are moved to awac_out/state_v1_old.json automatically.

## Real write path (write_path.py) - run BEFORE awac_char.py
The 0.45 V yield of mc_disturb_tr.py used an IDEAL bitline source. In the real column (awac_char v2 run) the 0.5 um
driver brought the bitline to only -19 mV while NVSS was at -96 mV, and even a 4 um driver with C0 = 27 fF needed a ~1 ns
NBL pulse for the 6.3-sigma cell. write_path.py sizes the real write path: driver 1/2/4 um x NBL pulse 300/600/1000 ps;
for each point it scans the boost capacitor C0 and gets P_write (SF) and P_disturb (FS, an unselected cell on the same
bitlines) from the ACTUAL bitline waveform (threshold importance sampling, 500 samples, as mc_disturb_tr.py).
```
python3 write_path.py --quick
caffeinate -i nice -n 19 python3 write_path.py --jobs 4
caffeinate -i nice -n 19 python3 write_path.py --vdd 0.50 --jobs 4
```
Output: write_path_out/summary_v450.txt (and _v500), chosen_v450.json = smallest-area point that passes at 27 C (or the
best one). awac_char.py v3 uses chosen_v450.json as the 'NBL always' baseline for all three columns.

## Row power gating of the array (power_gating.py)
One high-Vt footer per 128-cell row (one row = one KV token): ACTIVE (footer on, gate from the +100 mV read-wordline
boost rail), RETENTION (footer off, a low-Vt diode clamp holds the row's virtual ground VVSS at a raised level, data
kept), OFF (footer and clamp off: rows with no token yet). The read stack keeps its own ungated ground. Measures cell
leakage and FS hold yield (importance sampling) at ideal VVSS 0-250 mV, picks the highest level within the 27 C P_cell
budget, sizes the footer (VVSS excursion <= 5 % of VDD during a row-wide write) and the clamp, then reports per-cell
leakage per state, wake time/energy, break-even idle time, area, tile leakage and GPT-2 energy per token vs idle time.
```
python3 power_gating.py --quick
caffeinate -i nice -n 19 python3 power_gating.py --jobs 4
```
Output: power_gating_out/summary.txt. Needs the PDK's NMOS_VTH / NMOS_VTL models.
