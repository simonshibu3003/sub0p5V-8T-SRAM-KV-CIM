# GPT-2 inference with the 0.45 V 8T KV-cache tiles: accuracy (steps 8 functional + 9)

## Decisions this code implements (fixed 2 Dec 2026)
| Item | Choice |
|---|---|
| Model | GPT-2 small (12 layers x 12 heads, head dim 64, context 1,024). Llama-3.2-1B later, same tile |
| Tiles | one 128 KB tile per head per layer = 1,024 tokens of K + V in INT8; 144 tiles (18 MB) |
| Layout | K and V both one token per row (row-wide writes, no half-select); a 64-element vector is split over the 4 banks (bank b = elements 16b..16b+15, element e bit j in column 8e+j); K in subarrays 0-7, V in 8-15 |
| Precision | K, V, q INT8; p 8-bit unsigned |
| Scaling | K: one scale per (layer, head, dimension), calibrated once on WikiText-2 train and folded into q. V: one scale per token, folded into p before p is cut to 8 bits |
| q.K^T | near-memory digital (row read + adder tree beside each bank) |
| Softmax | near-memory, exact floating point |
| p.V | in-memory digital, bit-serial over p: input-gated read wordline (one row per cycle per subarray), column accumulators, two's-complement recombination |

## Files
| file | what |
|---|---|
| kv_tile.py | bit-exact model of one tile: storage layout, near-memory q.K^T, bit-serial in-memory p.V, counters (row writes, reads, RWL activations, skipped zero p bits, MACs, cycles). `python3 kv_tile.py` runs its self-test |
| gpt2_kv_cim.py | GPT-2 small, FP32 vs INT8-tile attention: WikiText-2 perplexity, LAMBADA accuracy, attention-output cosine similarity per layer; `--tile-check` replays decode steps through kv_tile.py and requires bit-exact agreement |

## Run on the Mac
Homebrew Python refuses system-wide pip installs (PEP 668), so use a virtual environment. Once:
```
python3 -m venv ~/venvs/amcas
source ~/venvs/amcas/bin/activate
python -m pip install --upgrade pip
python -m pip install numpy torch transformers datasets
```
Every new terminal: `source ~/venvs/amcas/bin/activate` (the prompt shows `(amcas)`), then from this folder:
```
python kv_tile.py
python gpt2_kv_cim.py --smoke
python gpt2_kv_cim.py --quick
caffeinate -i nice -n 19 python gpt2_kv_cim.py --tile-check 64
```
If pip finds no torch build for your Python version: `brew install python@3.12`, then `python3.12 -m venv ~/venvs/amcas` and repeat.
The SPICE scripts (sram_char.py etc.) keep using the system python3; they do not need the venv.
The first real run downloads GPT-2 (about 500 MB) and the WikiText-2 and LAMBADA datasets.
Paste back the SUMMARY block at the end of each run (the full results are in gpt2_kv_cim_results.json).

## Steps 5 and 6 (8-way architecture, transistor-level logic)
`STEP5_architecture.md` describes the tile periphery. `kv_tile.KVTile8` is its bit-exact model; `logic_char.py`
characterises its logic cells in ngspice (needs sram_char.py here, a copy of ../scripts/sram_char.py, and the PDK path
set inside it as before; runs with the system python3 or the venv).
```
python kv_tile.py
python gpt2_kv_cim.py --tile-only --tile-check 1024 --tile-heads 0:0 0:11 6:0 6:11 11:0 11:11
python3 logic_char.py --quick
caffeinate -i nice -n 19 python3 logic_char.py --jobs 4
```
The tile replay runs every decode step of the first 1,024-token WikiText-2 window through the 8-way tile for 6 heads
(about 15 s per head) and prints the cycles per decode step: the input for step 8. logic_char.py --jobs 4 is
400 short transients, roughly 10-15 minutes. Paste back both tables.

## Driver fix and step 8 (energy, latency, throughput)
The read-wordline driver now has a level shifter (its boost-rail PMOS turns fully off) and its leakage comes from DC
operating points. Rerun only that cell; `--merge` keeps the other cells' results in logic_char.json:
```
python logic_char.py --cells RWLDRV --merge --jobs 4
python step8_energy.py
```
step8_energy.py reruns GPT-2 in INT8-tile mode over 4 WikiText-2 windows, derives the exact KVTile8 counters for all
144 heads and every decode step (cross-checked against the replay in gpt2_kv_cim_results.json), and combines them with
logic_char.json and ../step7_array/macro_results.csv into energy per token, latency, tokens/s, TOPS/W, TOPS/mm2 and a
comparison with conventional (H-tree) reads of the same SRAM. Results: step8_results.json.

## Operating voltage (decided 2 Dec 2026: 0.45 V, always on, rated at 27 C)
`python step8_energy.py` now evaluates only the chosen design (0.45 V, always on) and reports the yield of its own
Monte Carlo point (NBL 110 mV, 200 ps: 6.14 sigma at 27 C, 5.48 sigma at 85 C). The study that led to the decision
(0.45 vs 0.50 V, idle-tile retention; needs retention_char.py and mc_disturb_tr.py --vdd 0.50 in ../step7_array):
```
python step8_energy.py --vdds 0.45 0.50 --with-retention --out step8_results_vdd_study.json
```
Retention at 0.20-0.35 V failed yield; 0.50 V is cheaper per token and passes 85 C but is not sub-0.5 V.

## Workbook sheets
```
python add_cim_sheets.py --wb ../workbook/SRAM_specs_6T_8T.xlsx
```
Adds 'CIM + GPT-2', 'CIM logic cells', 'Step 8 energy', 'Voltage study' and section 9 of '8T final spec'.
Run after ../step7_array/add_step7_sheets.py. The report is ../AMCAS_project_report.pdf.

## Notes
* The INT8 mode computes the integer parts in float64 on the CPU, which is exact for these magnitudes, so it equals the tile bit for bit; the tile check proves it on real GPT-2 tensors.
* Perplexity uses non-overlapping 1,024-token windows (a fresh KV cache per window), so the context never exceeds one tile.
* Not yet included: energy, latency, area (steps 5-8 give them; the counters printed by the tile check are their input).
