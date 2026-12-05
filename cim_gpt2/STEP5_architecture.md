# Step 5: CIM periphery architecture of one KV-cache tile (decided 2 Dec 2026)

One tile = one GPT-2 attention head of one layer, 1,024 tokens, INT8. 144 tiles for GPT-2 small. VDD 0.45 V, single rail.
Functional model: `kv_tile.KVTile8` (bit-exact, self-tested incl. a full tile; replayed on real GPT-2 heads by
`gpt2_kv_cim.py --tile-check`).

## Array (unchanged from step 7)
4 banks x 16 subarrays of 128 x 128 cells; K = subarrays 0-7, V = subarrays 8-15 of every bank. Token t ->
subarray t // 128, row t % 128, same address in all 4 banks; bank b holds vector elements 16b..16b+15; element e
bit j in column 8e + j. Writes stay row-wide (one token = one full row per bank): no half-select.
Storage polarity: data stored inverted (Q = NOT d), so a read bitline discharges exactly when d = 1 and a read
wordline that is not pulsed reads as 0. This is what makes the input-gated read wordline an AND gate.

## 8-way parallelism
In each bank the 8 subarrays of a region work in the same cycle on the same row index r (one decoder address
broadcast to all 8): the group r = tokens r, 128+r, ..., 896+r. Each subarray still reads ONE row, so every read is
the single-row read verified in steps 2-7 (no new cell-level margin).

## Dataflow of one decode step
| phase | what happens | cycles (1,024 tokens) |
|---|---|---|
| 1 write | k_t, v_t: one row-wide write per bank in the K and the V region | 1-2 |
| 2 q.K^T (near-memory) | per cycle: row r of the 8 K subarrays of every bank is read; each subarray has a 16-lane INT8 MAC (16 multipliers + 16-input adder tree); 4-bank partial sums added -> 8 scores per cycle | 128 |
| 3 softmax (near-memory) | 1,024 scores -> p; the V scale of each token is multiplied into p_t; p cut to 8 bits; held in a 1 KB p buffer | (unit not modelled yet) |
| 4 p.V (in-memory) | for bit i = 7..0 of p: for every group r: the read wordline of row r in subarray s is pulsed only if bit i of that token's p is 1 (NAND2 of row select and p bit -> active-low RWL driver); per column an 8-input adder tree (TREE8) adds the 8 sensed bits; column accumulator: acc = 2 x acc once per bit, + tree every cycle; groups whose 8 p bits are all 0 are skipped | up to 1,024 (8 x 128) minus skipped groups |
| 5 recombine | per element: sum_j w_j x acc[8e+j] (w_j = 2^j, sign bit -2^7), x p scale -> 64 outputs | 64 element ops (shared unit) |

## Hardware per tile (counts from the architecture; transistor counts from the step-6 cells)
| block | count per tile | per unit | transistors |
|---|---|---|---|
| TREE8 (8-input adder tree, 7 HA + 4 FA), p.V | 512 (one per column per bank) | 266 T | 136 k |
| column accumulator (ACC18 adder + 18 DFF), p.V | 512 | 414 + 324 T | 378 k |
| RWL input gating (NAND2 on each V subarray's driver enable) | 32 | 4 T | negligible |
| INT8 multipliers (8 x 8, approx. 64 AND + 56 FA), q.K^T | 512 (32 lanes x 16) | about 1,700 T | 1.0 M |
| lane adder trees (16 products) + 4-bank reduction, q.K^T | 32 lanes + 8 reductions | | 0.27 M |
| p buffer (1,024 x 8 bit), recombine unit, softmax unit, sequencer | 1 each | | not counted yet |
| **total logic (counted)** | | | **about 1.77 M, about 21 % of the array's 8.4 M transistors** |

The q.K^T multipliers are 70 % of the logic: the cost of reading 8 tokens per cycle near-memory. If step 8 shows the
area is too high, the cheaper variant is bit-serial over q (AND + adder tree, like p.V): about 8x less q.K^T logic for
8x more q.K^T cycles (1,024 instead of 128).

## Timing
Cycle = the longest of: array read at 0.45 V (macro model: ~45.9 ns read-limited at SS), TREE8, the accumulator add.
The read and the tree/accumulator are pipelined (registered sense outputs). If the 18-bit ripple add (step 6, ACC18)
is longer than the cycle, the accumulator is kept in carry-save form and resolved once per decode step.

## What step 6 measures for this architecture (logic_char.py)
INV, NAND2, AND2, XOR2, HA, FA, DFF, RWLDRV (driving one 128-cell read wordline from the VDD+RB rail), TREE8 and
ACC18: delay, energy per operation, leakage, functional check, at 0.40 / 0.45 / 0.50 / 1.00 V, 5 corners, 27 / 85 C.
Step 8 = counters from `kv_tile.KVTile8` (cycles, RWL pulses, tree ops, accumulator adds, MACs, reads, writes)
x these energies + array read energies (step 7) + leakage x time.
