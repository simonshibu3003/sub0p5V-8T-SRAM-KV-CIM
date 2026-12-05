# Results of steps 1–4 (cell characterisation, assists, Monte Carlo)

These are the outputs of the scripts in [`../scripts/`](../scripts), copied from the working folder in which they were run. The scripts write them into their own working directory; they are collected here so that the numbers quoted in the write-ups can be traced. Raw per-simulation netlists and logs are not included.

| Path | Produced by | Contents |
|---|---|---|
| `Step_2_results_baseline_8T_6T.txt` | `sram_char.py` | console output of the first baseline run (6T and 8T, TT, 0.30–1.10 V) |
| `runs/results_<cell>_<corner>.csv` | `sram_char.py` | unassisted cell metrics per supply at one corner: hold / read / half-select SNM, write margin and time, read current, trip points |
| `runs/results_<cell>_<corner>_sched_T80.csv` | `assisted_corners.py` | the same metrics with the assist schedule of the 80 mV design target (UD/NBL per supply; the 8T adds a 100 mV read-wordline boost). `8T_rw` = 8T with row-wide writes |
| `runs/results_6T_tt_ur75_uw75_nbl100.csv`, `runs/results_8T_tt_uw75_nbl100_rb100.csv` | `sram_char.py` with assist options | single assisted runs at TT (UD read / UD write / NBL / boost in mV) |
| `sweeps/sweep_6T.csv`, `sweeps/sweep_8T.csv`, `sweeps/sweep_8T_readstack.csv` | `ratio_sweep.py` | unassisted sizing sweeps (step 3) |
| `assist/assist_6T.csv`, `assist/assist_8T.csv` | `assist_sweep.py` | ideal-offset assist exchange rates (UD, NBL, read boost) |
| `assist/assist_ratio_6T.csv`, `assist/assist_ratio_8T.csv` | `assist_ratio_sweep.py` | assisted sizing sweeps: UD and NBL needed for a target margin |
| `mc_results/cases/*.json` | `mc_sram.py` | importance-sampling Monte Carlo per design × supply × A<sub>VT</sub> (1–4 mV·µm) |
| `mc_results/mc_cells.csv`, `mc_events.csv`, `mc_vmin.csv` | `mc_sram.py --summary-only` | per-cell failure probability, per-event breakdown, lowest passing supply |
| `mc_assist_out/core/`, `mc_assist_out/is/` | `mc_assist.py` | static Monte Carlo with assist strength: first-order screen points and importance-sampling verifications (adds column disturb) |
| `mc_assist_out/assist_screen.csv`, `assist_verified.csv` | `mc_assist.py --summary-only` | screen of the whole UD × NBL grid and the verified points (the static screen in the write-ups) |

Results of steps 4–11 sit next to their scripts in [`../step7_array/`](../step7_array) and [`../cim_gpt2/`](../cim_gpt2). The key numbers from all steps are collected in [`../docs/RESULTS_TABLES.md`](../docs/RESULTS_TABLES.md).
