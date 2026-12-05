#!/usr/bin/env python3
"""
Bit-exact functional model of ONE KV-cache tile (128 KB, 8T row-wide SRAM) for one attention head (head dim 64, INT8).

ORGANISATION (from recipe step 7):  4 banks x 32 KB;  each bank = 16 subarrays of 128 rows x 128 columns.
  K region = subarrays 0-7 of every bank, V region = subarrays 8-15  ->  1,024 rows = 1,024 tokens per region.
  A 64-element INT8 vector (512 bits) is split across the 4 banks: bank b holds elements 16b .. 16b+15.
  Inside a 128-bit row: element e (0..15) bit j (0 = LSB .. 7 = sign bit, two's complement) sits in column 8e + j.
  Token t -> subarray t // 128, row t % 128 in every bank (same address in all 4 banks = one 512-bit access).
  Storage polarity (needed for the in-memory AND): data bit d is stored INVERTED in the core (Q = NOT d, QB = d), so
  the 8T read stack (gated by QB) discharges the read bitline exactly when d = 1. A read wordline that is NOT pulsed
  leaves its bitline precharged, which senses as d = 0 - so gating the read wordline with an input bit computes
  (input bit AND d) for free. At this functional level a read simply returns d.

OPERATIONS (decided 2 Dec 2026)
  write_token(k, v)  append: 4 row-wide writes for k + 4 for v (one per bank, all 128 cells of each row written).
  scores(q)          q.K^T  NEAR-MEMORY digital: each K row is read (one read per bank, one row per cycle per bank)
                     and dotted with q in an INT8 adder tree beside the bank.  Returns int32 scores for every token.
  pv(p)              p.V    IN-MEMORY digital, bit-serial over p: for every token t and every bit i of p_t (8-bit
                     unsigned) that is 1, the read wordline of row t is turned on (input-gated RWL, ONE row per cycle
                     per subarray); each column's sense output (= stored bit) is added, shifted by i, into that column's
                     accumulator.  The column accumulators are then combined per element with two's-complement bit
                     weights (+2^j, and -2^7 for the sign bit).  Bit-exact equal to sum_t p_t * V[t, :].
  Softmax runs outside (near-memory unit), see gpt2_kv_cim.py.
COUNTERS (for the energy / latency model later): row writes, K row reads, V row activations (RWL pulses),
  skipped p bits (zero bits need no activation), adder-tree MACs, column-accumulator additions, cycles.
"""
import numpy as np

D = 64                 # head dimension
BANKS = 4
ELEMS_PER_ROW = 16     # 16 INT8 elements = 128 bits per row
ROWS = 128
SUBARRAYS_PER_REGION = 8
CAPACITY = ROWS * SUBARRAYS_PER_REGION   # 1,024 tokens
BITS = 8


def to_bits(x_int8):
    """int array (..., 16) in [-128, 127] -> (..., 128) bits, column 8e + j = bit j of element e (two's complement)."""
    u = (np.asarray(x_int8, dtype=np.int64) & 0xFF).astype(np.uint8)
    bits = np.unpackbits(u[..., None], axis=-1, bitorder="little")      # (..., 16, 8), bit j at index j
    return bits.reshape(*u.shape[:-1], ELEMS_PER_ROW * BITS)


def from_bits(bits):
    b = bits.reshape(*bits.shape[:-1], ELEMS_PER_ROW, BITS).astype(np.uint8)
    u = np.packbits(b, axis=-1, bitorder="little")[..., 0].astype(np.int64)
    return np.where(u >= 128, u - 256, u)


BIT_WEIGHT = np.array([1, 2, 4, 8, 16, 32, 64, -128], dtype=np.int64)    # two's complement column weights


class KVTile:
    def __init__(self):
        # [region][bank][subarray][row][column] bits
        self.mem = {r: np.zeros((BANKS, SUBARRAYS_PER_REGION, ROWS, ELEMS_PER_ROW * BITS), dtype=np.uint8) for r in ("K", "V")}
        self.n = 0
        self.c = dict(row_writes=0, k_row_reads=0, v_row_activations=0, p_bits_skipped=0, adder_tree_macs=0,
                      column_adds=0, cycles_write=0, cycles_scores=0, cycles_pv=0)

    @staticmethod
    def addr(t):
        return t // ROWS, t % ROWS

    def write_token(self, k_int, v_int):
        k_int, v_int = np.asarray(k_int), np.asarray(v_int)
        assert k_int.shape == (D,) and v_int.shape == (D,)
        assert k_int.min() >= -128 and k_int.max() <= 127 and v_int.min() >= -128 and v_int.max() <= 127
        if self.n >= CAPACITY:
            raise RuntimeError(f"tile full ({CAPACITY} tokens)")
        s, r = self.addr(self.n)
        for region, vec in (("K", k_int), ("V", v_int)):
            for b in range(BANKS):                                   # one row-wide write per bank
                self.mem[region][b, s, r, :] = to_bits(vec[ELEMS_PER_ROW * b: ELEMS_PER_ROW * (b + 1)])
                self.c["row_writes"] += 1
        self.c["cycles_write"] += 2                                  # K and V rows written in parallel across banks
        self.n += 1

    def read_row(self, region, t):
        s, r = self.addr(t)
        return np.concatenate([from_bits(self.mem[region][b, s, r, :]) for b in range(BANKS)])

    def scores(self, q_int):
        """near-memory q.K^T: one K row per cycle per bank (the 4 banks work on the same token in parallel)."""
        q_int = np.asarray(q_int, dtype=np.int64)
        assert q_int.shape == (D,) and q_int.min() >= -128 and q_int.max() <= 127
        out = np.zeros(self.n, dtype=np.int64)
        for t in range(self.n):
            k = self.read_row("K", t)
            self.c["k_row_reads"] += BANKS
            # adder tree beside each bank: 16 products + reduction, then the 4 bank partial sums are added
            out[t] = int(np.dot(q_int, k))
            self.c["adder_tree_macs"] += D
        self.c["cycles_scores"] += self.n
        return out

    def pv(self, p_int):
        """in-memory bit-serial p.V: input-gated RWL, one row per cycle per subarray, column accumulators."""
        p_int = np.asarray(p_int, dtype=np.int64)
        assert p_int.shape == (self.n,) and p_int.min() >= 0 and p_int.max() <= 255
        acc = np.zeros((BANKS, ELEMS_PER_ROW * BITS), dtype=np.int64)     # one accumulator per column per bank
        act_per_sub = np.zeros(SUBARRAYS_PER_REGION, dtype=np.int64)
        for t in range(self.n):
            s, r = self.addr(t)
            for i in range(BITS):
                if not (p_int[t] >> i) & 1:
                    self.c["p_bits_skipped"] += 1
                    continue
                for b in range(BANKS):                                    # RWL pulse on row r of subarray s, all banks
                    sensed = self.mem["V"][b, s, r, :].astype(np.int64)   # each column's sense output = stored bit
                    acc[b] += sensed << i
                    self.c["column_adds"] += ELEMS_PER_ROW * BITS
                self.c["v_row_activations"] += BANKS
                act_per_sub[s] += 1
        # subarrays work in parallel: cycles = the busiest subarray
        self.c["cycles_pv"] += int(act_per_sub.max()) if self.n else 0
        out = np.zeros(D, dtype=np.int64)
        for b in range(BANKS):
            per_elem = acc[b].reshape(ELEMS_PER_ROW, BITS)                # columns 8e+j -> [e, j]
            out[ELEMS_PER_ROW * b: ELEMS_PER_ROW * (b + 1)] = per_elem @ BIT_WEIGHT
        return out


class KVTile8(KVTile):
    """Step-5 architecture: 8-WAY parallel. In every bank the 8 subarrays of a region work in the same cycle on the same
    row index r, i.e. on tokens r, 128+r, ..., 896+r ("group" r; one decoder address broadcast to all 8 subarrays).
      scores(q): near-memory - each of the 8 subarrays per bank has its own 16-lane INT8 MAC (16 multipliers + adder
                 tree); the 4 bank partial sums are added. 8 scores per cycle -> min(n, 128) cycles.
      pv(p):     in-memory, as in the professor's digital-CIM slide: for each p bit i (MSB first) and each group r, the
                 read wordline of row r in subarray s is pulsed only if bit i of p_(128s+r) is 1 (input-gated RWL, the
                 AND); per column an 8-input adder tree sums the 8 sensed bits (0..8, 4 bits) and the column
                 accumulator does acc = 2*acc (once per bit, the 'x2 per input bit') + tree.  A group whose 8 p bits are
                 all 0 is skipped (no pulse, no add).  Final recombination per element: sum_j w_j * acc[8e+j].
    Column accumulator width: 1,024 tokens x 255 < 2^18 -> 18 bits (checked)."""

    ACC_BITS = 18

    def write_token(self, k_int, v_int):
        super().write_token(k_int, v_int)
        self.c["cycles_write"] -= 1                          # K and V rows are in different subarrays: one cycle

    def scores(self, q_int):
        q_int = np.asarray(q_int, dtype=np.int64)
        assert q_int.shape == (D,) and q_int.min() >= -128 and q_int.max() <= 127
        out = np.zeros(self.n, dtype=np.int64)
        groups = min(self.n, ROWS)
        for r in range(groups):
            toks = [s * ROWS + r for s in range(SUBARRAYS_PER_REGION) if s * ROWS + r < self.n]
            for t in toks:                                   # the 8 subarray MAC lanes of each bank work in parallel
                out[t] = int(np.dot(q_int, self.read_row("K", t)))
            self.c["k_row_reads"] += BANKS * len(toks)
            self.c["adder_tree_macs"] += D * len(toks)
            self.c["cycles_scores"] += 1
        return out

    def pv(self, p_int):
        p_int = np.asarray(p_int, dtype=np.int64)
        assert p_int.shape == (self.n,) and p_int.min() >= 0 and p_int.max() <= 255
        groups = min(self.n, ROWS)
        # p bits of every token laid out as [subarray s, row r]; tokens beyond n are 0 (never pulsed)
        pg = np.zeros((SUBARRAYS_PER_REGION, ROWS), dtype=np.int64)
        tt = np.arange(self.n)
        pg[tt // ROWS, tt % ROWS] = p_int
        V = self.mem["V"].astype(np.int64)                   # [bank, subarray, row, column]
        acc = np.zeros((BANKS, ELEMS_PER_ROW * BITS), dtype=np.int64)
        for i in range(BITS - 1, -1, -1):                    # MSB first
            acc *= 2                                         # 'x2 per input bit'
            for r in range(groups):
                gate = (pg[:, r] >> i) & 1                   # input bits gating the 8 read wordlines of row r
                k = int(gate.sum())
                if k == 0:
                    self.c["groups_skipped"] = self.c.get("groups_skipped", 0) + 1
                    continue
                sensed = V[:, :, r, :] * gate[None, :, None] # gated-off subarrays sense 0 (precharged bitline)
                tree = sensed.sum(axis=1)                    # 8-input adder tree per column, values 0..8
                acc += tree
                self.c["v_row_activations"] += BANKS * k     # RWL pulses (per bank)
                self.c["tree_ops"] = self.c.get("tree_ops", 0) + BANKS * ELEMS_PER_ROW * BITS
                self.c["column_adds"] += BANKS * ELEMS_PER_ROW * BITS
                self.c["cycles_pv"] += 1
        assert acc.max() < 2 ** self.ACC_BITS, "column accumulator overflow"
        out = np.zeros(D, dtype=np.int64)
        for b in range(BANKS):
            out[ELEMS_PER_ROW * b: ELEMS_PER_ROW * (b + 1)] = acc[b].reshape(ELEMS_PER_ROW, BITS) @ BIT_WEIGHT
        self.c["recombine_ops"] = self.c.get("recombine_ops", 0) + D
        return out


def self_test(seed=1, n=300):
    rng = np.random.default_rng(seed)
    tile = KVTile()
    K = rng.integers(-128, 128, size=(n, D))
    V = rng.integers(-128, 128, size=(n, D))
    for t in range(n):
        tile.write_token(K[t], V[t])
    assert np.array_equal(np.stack([tile.read_row("K", t) for t in range(n)]), K), "K storage mismatch"
    q = rng.integers(-128, 128, size=D)
    p = rng.integers(0, 256, size=n)
    assert np.array_equal(tile.scores(q), K @ q), "scores mismatch"
    assert np.array_equal(tile.pv(p), p @ V), "p.V mismatch"
    # edge values
    t2 = KVTile()
    t2.write_token(np.full(D, -128), np.full(D, -128)); t2.write_token(np.full(D, 127), np.full(D, 127))
    assert np.array_equal(t2.pv(np.array([255, 255])), np.full(D, 255 * -128 + 255 * 127))
    # 8-way architecture: same results, fewer cycles; full tile at the extremes (accumulator width check)
    for n8 in (1, 129, 1024):
        t8 = KVTile8()
        K8 = rng.integers(-128, 128, size=(n8, D)); V8 = rng.integers(-128, 128, size=(n8, D))
        for t in range(n8):
            t8.write_token(K8[t], V8[t])
        q8 = rng.integers(-128, 128, size=D); p8 = rng.integers(0, 256, size=n8)
        assert np.array_equal(t8.scores(q8), K8 @ q8), "8-way scores mismatch"
        assert np.array_equal(t8.pv(p8), p8 @ V8), "8-way p.V mismatch"
    tmax = KVTile8()
    for t in range(CAPACITY):
        tmax.write_token(np.full(D, -128), np.full(D, -128))
    assert np.array_equal(tmax.pv(np.full(CAPACITY, 255)), np.full(D, CAPACITY * 255 * -128)), "8-way full-scale mismatch"
    return tile.c, t8.c


if __name__ == "__main__":
    c1, c8 = self_test()
    print("kv_tile self-test passed: storage, near-memory q.K^T and bit-serial in-memory p.V are bit-exact,")
    print("for the row-serial model (KVTile) and the 8-way step-5 architecture (KVTile8, incl. a full 1,024-token tile)")
    print("row-serial, 300 random tokens:", c1)
    print("8-way, 1,024 random tokens:   ", c8)
