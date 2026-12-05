# A sub-0.5 V 8T SRAM KV-cache tile with compute-in-memory for GPT-2 inference

AMCAS course project, IIIT Hyderabad · Simon Shibu, Nandish P

This repository holds the complete design flow of a **128 KB SRAM tile that stores the key–value (KV) cache of a transformer at 0.45 V** and **computes attention inside the same array**. It runs from bitcell characterisation, through statistical yield sign-off and a CACTI + SPICE macro model, to GPT-2 small running with its whole KV cache in 144 such tiles.

All circuit results come from simulation: ngspice with the FreePDK3D45 (45 nm) models, CACTI 7.0.3, and PyTorch with Hugging Face Transformers.

<p align="center"><img src="docs/figures/cim_datapath.png" width="900" alt="In-memory p·V datapath: one lane at transistor level and one column with adder tree, shift-accumulator and recombination"></p>

## Headline results

| | Result |
|---|---|
| Cell | 8T with a decoupled read stack and **row-wide writes** (no half-selected cells): 90/180/90 nm core + 180/180 nm read stack, L = 50 nm, 0.446 µm² |
| Operating point | V<sub>DD</sub> 0.45 V; negative-bitline (NBL) write assist 110 mV applied as a 50 ps + 200 ps pulse; read-wordline boost 100 mV |
| Yield (A<sub>VT</sub> 2.4 mV·µm, importance sampling) | **6.14σ** at 27 °C (128 KB macro yield 99.96 %, target 5.62σ); 5.48σ at 85 °C. Ideal bitline source; the real write driver is still being sized |
| vs a 6T of equal area | about 2× the SNM; the stability target is reached at 0.40 V vs 0.70 V |
| 128 KB macro | 1.333 mm², 17.8 pJ read / 16.9 pJ write per 128-bit row, 45.9 ns cycle, 0.84 mW leakage at 27 °C |
| Adaptive write assist (AWAC, Qiu et al. 2026) | built and measured on the same column; **rejected**: 4× the periphery transistors and 2× the leakage, for a 6 % write-energy saving (+1.8 % energy per token) |
| Compute-in-memory | q·Kᵀ near-memory (8 rows per cycle); p·V in-memory, bit-serial, with the 8T read port used as an AND gate and zero skipping |
| GPT-2 small, KV cache in 144 tiles | WikiText-2 perplexity 29.941 → 29.958 (+0.06 %); LAMBADA 32.56 % → 32.52 %; tile model bit-exact |
| Energy per generated token | 54.1 µJ (98 % leakage); 22.1 TOPS/W dynamic; 2,782 tokens/s; 5.3× less energy and 6.4× faster than reading the same SRAM conventionally |

Full numbers: [`docs/RESULTS_TABLES.md`](docs/RESULTS_TABLES.md). The raw outputs of steps 1–3 are in [`results_steps1-4/`](results_steps1-4), described in its own README. Write-ups: [term paper](docs/term_paper.pdf) (IEEE format), [detailed report](docs/report.pdf), [slides](docs/slides.pptx).

## The design flow

| Step | What | Where |
|---|---|---|
| 1 | Characterise 6T and 8T cells: hold/read/half-select SNM, write margin, read current, DRV, leakage at 5 corners, 0.30–1.10 V | `scripts/sram_char.py`, `scripts/corner_summary.py` |
| 2 | Size the cells and characterise assists (wordline underdrive, NBL, read-wordline boost) | `scripts/ratio_sweep.py`, `scripts/assist_sweep.py`, `scripts/assist_ratio_sweep.py`, `scripts/assisted_corners.py` |
| 3 | Monte Carlo yield down to 10⁻⁹ with importance sampling; static screen of all candidates | `scripts/mc_sram.py`, `scripts/mc_assist.py` |
| 4 | SNM vs energy per bit at iso-area against 6T cells | `step7_array/pareto_iso_area.py` |
| 5 | 128 KB macro: cell area, CACTI periphery, SPICE array effects | `step7_array/cell_area.py`, `run_cacti.py`, `array_char.py`, `macro_model.py` |
| 6 | Transient yield sign-off with the NBL as a short pulse | `step7_array/mc_disturb_tr.py` |
| 7 | Adaptive write assist (AWAC) at transistor level; real write path; power gating; retention | `step7_array/awac_char.py`, `write_path.py`, `power_gating.py`, `retention_char.py` |
| 8 | Bit-exact model of the CIM tile | `cim_gpt2/kv_tile.py` |
| 9 | CIM logic cells at transistor level (NAND2, full adder, flip-flop, TREE8, ACC18, wordline driver) | `cim_gpt2/logic_char.py` |
| 10 | GPT-2 small accuracy with the KV cache in INT8 tiles; decode-step replay | `cim_gpt2/gpt2_kv_cim.py` |
| 11 | Energy, latency and throughput per token | `cim_gpt2/step8_energy.py` |

The detailed notes for steps 4–7 are in [`step7_array/README_step7.md`](step7_array/README_step7.md), and for steps 8–11 in [`cim_gpt2/README_cim.md`](cim_gpt2/README_cim.md) and [`cim_gpt2/STEP5_architecture.md`](cim_gpt2/STEP5_architecture.md).

## Repository layout

```
.
├── README.md
├── requirements.txt
├── docs/
│   ├── term_paper.pdf          IEEE-format term paper
│   ├── report.pdf              detailed report, in the order of the slides
│   ├── slides.pptx             presentation
│   ├── RESULTS_TABLES.md       every key number, transcribed from the runs
│   └── figures/                figures used in the README and the write-ups
├── paper/                      LaTeX source of the term paper (IEEEtran) + figure script
├── scripts/                    steps 1–3: cell characterisation, assists, Monte Carlo
├── results_steps1-4/           outputs of steps 1–3: per-corner sweeps (runs/), Monte Carlo cases (mc_results/, mc_assist_out/), sizing and assist CSVs
├── step7_array/                steps 4–7: iso-area study, macro model, transient yield, AWAC, write path, power gating
│   ├── pareto_out/  disturb_tr_out/  awac_out/  power_gating_out/  cacti_runs/   run outputs
│   └── *.json, *.csv, macro_summary.txt                                       run outputs
├── cim_gpt2/                   steps 8–11: CIM tile model, logic cells, GPT-2 accuracy, energy
├── workbook/                   SRAM_specs_6T_8T.xlsx (all characterisation data) and its builder
└── tools/make_standin_pdk.py   builds a stand-in PDK for smoke tests only
```

Each step folder contains its own copy of `sram_char.py` (the shared ngspice driver), so every folder runs on its own. The outputs committed here are the ones the write-ups quote; raw per-run netlists (`runs_*/`) and smoke-test folders (`*_quick/`) are not tracked.

## Requirements

| Tool | Notes |
|---|---|
| ngspice | any recent version on the `PATH` (`brew install ngspice` on macOS) |
| FreePDK3D45 (NCSU) | the `ncsu_basekit` folder with the BSIM4 model cards; **not included here** |
| CACTI 7.0.3 | built from source; only needed for `run_cacti.py` and `pareto_iso_area.py` |
| Python 3.10+ | packages in `requirements.txt` |

```
python3 -m venv ~/venvs/amcas
source ~/venvs/amcas/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

Point the scripts at your PDK and CACTI copies:

```
export PDK_DIR=/path/to/FreePDK3D45/ncsu_basekit
```

and pass `--cacti-dir /path/to/cacti` to `run_cacti.py` and `pareto_iso_area.py`. Without the real PDK, `tools/make_standin_pdk.py` builds a stand-in from a PTM 45 nm card so that the scripts can be smoke-tested; numbers from the stand-in are **not** results.

## Reproducing the results

Every long script has a `--quick` smoke test (run it first), a `--jobs N` option, is resumable, and has a `--summary-only` mode that rebuilds the tables from finished work. Run times below are for an Apple M2.

```
cd scripts
python3 sram_char.py --corner tt ss ff sf fs
python3 mc_sram.py --quick
python3 mc_sram.py --jobs 8
python3 mc_assist.py --screen-only --jobs 4
python3 mc_assist.py --jobs 4
```

```
cd step7_array
python3 cell_area.py
python3 run_cacti.py --cacti-dir /path/to/cacti
python3 array_char.py
python3 macro_model.py
caffeinate -i nice -n 19 python3 pareto_iso_area.py --jobs 4 --cacti-dir /path/to/cacti
caffeinate -i nice -n 19 python3 mc_disturb_tr.py --jobs 4
caffeinate -i nice -n 19 python3 mc_disturb_tr.py --vdd 0.50 --jobs 4
caffeinate -i nice -n 19 python3 awac_char.py --jobs 4
caffeinate -i nice -n 19 python3 power_gating.py --jobs 4
```

```
cd cim_gpt2
python kv_tile.py
python gpt2_kv_cim.py --smoke
python gpt2_kv_cim.py
python gpt2_kv_cim.py --tile-only --tile-check 1024 --tile-heads 0:0 0:11 6:0 6:11 11:0 11:11
python3 logic_char.py --jobs 4
python step8_energy.py
```

`caffeinate` (macOS) keeps the machine awake; drop it on Linux. The first GPT-2 run downloads the model (about 500 MB) and the WikiText-2 and LAMBADA datasets. Measured run times: `mc_sram.py` about 5.5 min per case per core (79 cases in about 53 min at 8 jobs); `mc_disturb_tr.py` 20–30 min per supply at 4 jobs; `logic_char.py` 10–15 min at 4 jobs; the GPT-2 tile replay about 15 s per head.

To rebuild the term paper: `cd paper`, `python paper_figs.py` (needs the run outputs), then `pdflatex paper.tex` twice.

## Selected figures

| | |
|---|---|
| ![Yield vs NBL](docs/figures/nbl_yield.png) | ![Static screen](docs/figures/static_screen.png) |
| Yield vs NBL level: the 200 ps pulse passes, the static test does not | Static Monte Carlo screen of all candidate cells |
| ![Pareto](docs/figures/pareto.png) | ![Zero skipping](docs/figures/zero_skipping.png) |
| SNM vs energy per bit at iso-area | p·V cycles per decode step on real GPT-2 heads |

## Limitations

- The 6.14σ sign-off drives the bitline with an ideal source. With a real write driver the bitline ramps; `step7_array/write_path.py` sizes the driver and re-checks 0.45 V and 0.50 V. If 0.45 V does not pass, 0.50 V (6.80σ / 6.35σ at 27 / 85 °C) becomes the operating point.
- At 85 °C the design reaches 5.48σ (97.8 % macro yield), short of the target.
- Only attention runs on the tiles. The softmax unit and the sequencer are modelled but not designed, and no bit-error injection test has been run.
- A<sub>VT</sub> = 2.4 mV·µm comes from course material; the yield results move strongly with it. The cell area is a rule-based estimate; no layout was drawn.

## Not included

Third-party material used during the project is not redistributed: the FreePDK3D45 kit, the PTM model cards, CACTI, the Qiu et al. AWAC paper (IEEE TCAS-I, vol. 73, no. 5, 2026), and course lecture material. Obtain them from their original sources.

## Authors and license

Simon Shibu and Nandish P, International Institute of Information Technology, Hyderabad.

© 2026 the authors. All rights reserved. No license is granted to copy, modify or redistribute this work; you may view it and cite it.
