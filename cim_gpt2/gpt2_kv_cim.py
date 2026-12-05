#!/usr/bin/env python3
"""
GPT-2 small with its KV cache held in the 0.45 V 8T KV-cache tiles - ACCURACY (step 9, first part).

    python3 gpt2_kv_cim.py --smoke                  # tiny random GPT-2, no downloads: checks the code (about 1 min)
    python3 gpt2_kv_cim.py --quick                  # real GPT-2, 8 WikiText-2 windows + 200 LAMBADA items (a few min)
    python3 gpt2_kv_cim.py                          # full WikiText-2 test + full LAMBADA, FP32 and INT8-tile modes
    python3 gpt2_kv_cim.py --tile-check 64          # also replay decode steps through kv_tile.py and require bit-exact

Needs: numpy, torch, transformers, datasets in a virtual environment (see README_cim.md), and kv_tile.py alongside.
The first real run downloads GPT-2 (about 500 MB) and the two datasets from Hugging Face.

WHAT IS MODELLED (decisions of 2 Dec 2026)
  Model     GPT-2 small: 12 layers x 12 heads, head dim 64, context 1,024 tokens = one tile per head per layer (144 tiles).
  Storage   K and V in INT8, one token per row (kv_tile.py).  K: one scale per (layer, head, dimension), calibrated once on
            WikiText-2 TRAIN windows and folded into q.  V: one scale per token (absmax of that token's v), set at write time.
  q.K^T     near-memory digital: q' = q * s_K, quantised to INT8 per decode step (absmax), integer dot products.
  Softmax   near-memory, exact floating point (your choice), on the integer scores times their scale / sqrt(64).
  p.V       in-memory digital, bit-serial over p: the per-token V scale is multiplied into p_t first, then p is quantised
            to 8-bit unsigned per decode step (absmax / 255); integer sum_t p_t * V_int[t, :] times the p scale.
  Everything else (embeddings, Q/K/V/output projections, MLP, layer norms, LM head) stays FP32 - not the tile's job.
  The integer parts are computed in float64 on the CPU, which is exact for these magnitudes (all sums < 2^53), so the
  INT8 mode is bit-exact to the tile; --tile-check proves it by replaying decode steps through kv_tile.KVTile.
EQUIVALENCE TO DECODING  Each window is run with causal attention over all its positions: query position i sees keys
  0..i, exactly what token-by-token decoding with the KV cache sees (the K scales are static, the V scale of a token is
  fixed when it is written, q and p scales are per query), so the perplexity equals that of decoding with the tiles.
METRICS   WikiText-2 (raw) test perplexity, non-overlapping 1,024-token windows (a fresh KV cache per window);
          LAMBADA (OpenAI version) last-word accuracy and perplexity of the last word; per-layer cosine similarity of
          the attention output (INT8 vs FP32 on the same inputs).
"""
import os, sys, math, json, time, argparse

try:
    import numpy as np
    import torch
except ImportError as e:
    sys.exit(f"missing package ({e}). Use a virtual environment (Homebrew Python blocks system-wide pip):\n"
             "  python3 -m venv ~/venvs/amcas\n  source ~/venvs/amcas/bin/activate\n"
             "  python -m pip install numpy torch transformers datasets\nthen run this script with 'python', not 'python3'.")
import kv_tile

D = 64
SQRT_D = 8.0


# ===================================================================================== quantised attention
class Int8KVAttention:
    """INT8 KV-cache attention, bit-exact to the tile. Static per-(layer, head, dim) K scales."""

    def __init__(self, k_scale):
        self.k_scale = k_scale.double()                     # (layers, heads, 64)
        self.capture = None                                  # set to dict(layer=..., head=...) to keep integer tensors
        self.captured = {}
        self.on_p = None                                     # optional callback(layer, p_int) - step-8 counters

    def __call__(self, L, q, k, v):
        # q, k, v: (H, T, 64) float32
        H, T, _ = q.shape
        q, k, v = q.double(), k.double(), v.double()
        sK = self.k_scale[L][:, None, :]                                     # (H, 1, 64)
        K_int = torch.clamp(torch.round(k / sK), -127, 127)                  # stored keys
        qf = q * sK                                                          # K scales folded into q
        s_q = qf.abs().amax(dim=-1, keepdim=True) / 127.0
        s_q = torch.where(s_q > 0, s_q, torch.ones_like(s_q))
        q_int = torch.clamp(torch.round(qf / s_q), -127, 127)
        S_int = q_int @ K_int.transpose(1, 2)                                # (H, T, T) exact integers
        S = S_int * s_q / SQRT_D
        mask = torch.ones(T, T, dtype=torch.bool).triu(1)
        S = S.masked_fill(mask, float("-inf"))
        p = torch.softmax(S, dim=-1)                                         # exact floating-point softmax
        s_v = v.abs().amax(dim=-1, keepdim=True) / 127.0                     # (H, T, 1) per token
        s_v = torch.where(s_v > 0, s_v, torch.ones_like(s_v))
        V_int = torch.clamp(torch.round(v / s_v), -127, 127)
        pp = p * s_v.transpose(1, 2)                                         # V scale of key token t folded into p_t
        s_p = pp.amax(dim=-1, keepdim=True) / 255.0
        s_p = torch.where(s_p > 0, s_p, torch.ones_like(s_p))
        p_int = torch.clamp(torch.round(pp / s_p), 0, 255)
        if self.on_p is not None:
            self.on_p(L, p_int)
        O_int = p_int @ V_int                                                # exact integers
        O = O_int * s_p
        if self.capture is not None and self.capture.get("layer") == L:
            h = self.capture["head"]
            self.captured = dict(K=K_int[h].long().numpy(), V=V_int[h].long().numpy(), q=q_int[h].long().numpy(),
                                 S=S_int[h].long().numpy(), p=p_int[h].long().numpy(), O=O_int[h].long().numpy())
        return O.float()


def fp32_attention(L, q, k, v):
    T = q.shape[1]
    S = q @ k.transpose(1, 2) / SQRT_D
    S = S.masked_fill(torch.ones(T, T, dtype=torch.bool).triu(1), float("-inf"))
    return torch.softmax(S, dim=-1) @ v


# ===================================================================================== GPT-2 forward with a pluggable attention
def forward(model, ids, attn_fn, collect=None, compare=None):
    """ids: (T,) long. attn_fn(L, q, k, v) -> (H, T, 64). collect: dict to store per-layer max|K|.
       compare: dict to accumulate cosine similarity of attn_fn's output vs FP32 on the same inputs."""
    tr = model.transformer
    cfg = model.config
    H, E = cfg.n_head, cfg.n_embd
    T = ids.shape[0]
    h = tr.wte(ids[None]) + tr.wpe(torch.arange(T)[None])
    for L, blk in enumerate(tr.h):
        a = blk.ln_1(h)
        qkv = blk.attn.c_attn(a)[0]                                  # (T, 3E)
        q, k, v = qkv.split(E, dim=1)
        q, k, v = (x.view(T, H, E // H).transpose(0, 1) for x in (q, k, v))   # (H, T, 64)
        if collect is not None:
            m = k.abs().amax(dim=1)                                  # (H, 64)
            collect[L] = torch.maximum(collect[L], m) if L in collect else m
        o = attn_fn(L, q, k, v)
        if compare is not None:
            ref = fp32_attention(L, q, k, v)
            cs = torch.nn.functional.cosine_similarity(o.reshape(-1, E // H), ref.reshape(-1, E // H), dim=-1)
            compare.setdefault(L, []).append(float(cs.mean()))
        o = o.transpose(0, 1).reshape(1, T, E)
        h = h + blk.attn.c_proj(o)
        h = h + blk.mlp(blk.ln_2(h))
    return model.lm_head(tr.ln_f(h))[0]                              # (T, vocab)


# ===================================================================================== data
def wikitext_ids(tok, split):
    from datasets import load_dataset
    try:
        ds = load_dataset("Salesforce/wikitext", "wikitext-2-raw-v1", split=split)
    except Exception:
        ds = load_dataset("wikitext", "wikitext-2-raw-v1", split=split)
    return torch.tensor(tok("\n\n".join(ds["text"]))["input_ids"], dtype=torch.long)


def windows(ids, n_ctx, max_windows=None):
    out = [ids[i:i + n_ctx] for i in range(0, len(ids) - 1, n_ctx)]
    out = [w for w in out if len(w) > 1]
    return out[:max_windows] if max_windows else out


def lambada_items(tok, n=None):
    from datasets import load_dataset
    ds = load_dataset("EleutherAI/lambada_openai", "default", split="test")
    items = []
    for i, ex in enumerate(ds):
        if n and i >= n:
            break
        text = ex["text"]
        ctx, last = text.rsplit(" ", 1)
        c_ids = tok(ctx)["input_ids"]
        t_ids = tok(" " + last)["input_ids"]
        items.append((torch.tensor(c_ids + t_ids, dtype=torch.long), len(t_ids)))
    return items


# ===================================================================================== evaluation
@torch.no_grad()
def eval_ppl(model, wins, attn_fn, compare=None, label=""):
    nll, cnt, t0 = 0.0, 0, time.time()
    for k, w in enumerate(wins):
        logits = forward(model, w, attn_fn, compare=compare)
        lp = torch.log_softmax(logits[:-1].double(), dim=-1)
        nll -= float(lp.gather(1, w[1:, None]).sum())
        cnt += len(w) - 1
        if (k + 1) % 20 == 0 or k + 1 == len(wins):
            print(f"    {label} WikiText-2 window {k+1}/{len(wins)}  ppl so far {math.exp(nll/cnt):.3f}  ({time.time()-t0:.0f} s)", flush=True)
    return math.exp(nll / cnt), cnt


@torch.no_grad()
def eval_lambada(model, items, attn_fn, label=""):
    ok, nll, n, t0 = 0, 0.0, 0, time.time()
    for k, (ids, nt) in enumerate(items):
        logits = forward(model, ids, attn_fn)
        pred = logits[-nt - 1:-1].argmax(-1)
        tgt = ids[-nt:]
        ok += int(torch.equal(pred, tgt))
        lp = torch.log_softmax(logits[-nt - 1:-1].double(), dim=-1)
        nll -= float(lp.gather(1, tgt[:, None]).sum())
        n += 1
        if (k + 1) % 500 == 0 or k + 1 == len(items):
            print(f"    {label} LAMBADA {k+1}/{len(items)}  acc so far {ok/n:.4f}  ({time.time()-t0:.0f} s)", flush=True)
    return ok / n, math.exp(nll / n)


@torch.no_grad()
def calibrate(model, wins):
    collect = {}
    for w in wins:
        forward(model, w, fp32_attention, collect=collect)
    L = len(collect)
    m = torch.stack([collect[i] for i in range(L)])                       # (layers, heads, 64)
    return torch.clamp(m / 127.0, min=1e-8)


@torch.no_grad()
def tile_check(model, attn, win, pairs, steps):
    """Replay `steps` decode steps of the chosen (layer, head) pairs through kv_tile.KVTile8 (the 8-way step-5
       architecture) and require bit-exact scores and outputs. Records the cycles of every decode step."""
    res, stats = [], []
    for L, h in pairs:
        attn.capture = dict(layer=L, head=h)
        forward(model, win, attn)
        C = attn.captured
        attn.capture = None
        tile = kv_tile.KVTile8()
        n = min(steps, len(win))
        ok, per_step = True, []
        for i in range(n):                             # decode step i: write token i, then attend with query i
            before = dict(tile.c)
            tile.write_token(C["K"][i], C["V"][i])
            s = tile.scores(C["q"][i])
            if not np.array_equal(s, C["S"][i, :i + 1]):
                ok = False; break
            o = tile.pv(C["p"][i, :i + 1])
            if not np.array_equal(o, C["O"][i]):
                ok = False; break
            d = {k: tile.c.get(k, 0) - before.get(k, 0) for k in tile.c}
            per_step.append(dict(tokens=i + 1, cyc_qk=d.get("cycles_scores", 0), cyc_pv=d.get("cycles_pv", 0),
                                 rwl_pulses=d.get("v_row_activations", 0), groups_skipped=d.get("groups_skipped", 0)))
        res.append((L, h, n, ok))
        stats.append(dict(layer=L, head=h, steps=per_step, totals=dict(tile.c)))
    return res, stats


# ===================================================================================== main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="tiny random GPT-2 and random tokens, no downloads")
    ap.add_argument("--quick", action="store_true", help="8 WikiText-2 windows and 200 LAMBADA items")
    ap.add_argument("--modes", nargs="+", default=["fp32", "int8"], choices=["fp32", "int8"])
    ap.add_argument("--max-windows", type=int, default=None)
    ap.add_argument("--lambada-n", type=int, default=None)
    ap.add_argument("--no-lambada", action="store_true")
    ap.add_argument("--calib-windows", type=int, default=8, help="WikiText-2 TRAIN windows used for the K scales")
    ap.add_argument("--tile-check", type=int, default=0, help="decode steps replayed through kv_tile.KVTile8 per checked head")
    ap.add_argument("--tile-heads", nargs="+", default=None, help="layer:head pairs to replay (default: 3 layers x 2 heads)")
    ap.add_argument("--tile-only", action="store_true", help="skip the perplexity / LAMBADA evaluation, only replay")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out", default="gpt2_kv_cim_results.json")
    a = ap.parse_args()
    torch.set_num_threads(a.threads)
    torch.manual_seed(0)
    if a.quick:
        a.max_windows = a.max_windows or 8
        a.lambada_n = a.lambada_n or 200
        a.tile_check = a.tile_check or 32

    from transformers import GPT2LMHeadModel, GPT2Config
    if a.smoke:
        cfg = GPT2Config(n_layer=2, n_head=2, n_embd=128, n_positions=1024, vocab_size=1000)
        model = GPT2LMHeadModel(cfg).eval()
        g = torch.Generator().manual_seed(1)
        test_w = [torch.randint(0, 1000, (1024,), generator=g) for _ in range(2)]
        calib_w = [torch.randint(0, 1000, (1024,), generator=g) for _ in range(2)]
        lam = None
        a.tile_check = a.tile_check or 48
        print("SMOKE TEST: random 2-layer GPT-2 (head dim 64) and random tokens - numbers are meaningless")
    else:
        from transformers import GPT2TokenizerFast
        tok = GPT2TokenizerFast.from_pretrained("gpt2")
        model = GPT2LMHeadModel.from_pretrained("gpt2").eval()
        test_w = windows(wikitext_ids(tok, "test"), model.config.n_positions, a.max_windows)
        calib_w = windows(wikitext_ids(tok, "train"), model.config.n_positions, a.calib_windows)
        lam = None if a.no_lambada else lambada_items(tok, a.lambada_n)
    cfg = model.config
    assert cfg.n_embd // cfg.n_head == D, "head dim must be 64 for the tile"
    assert cfg.n_positions <= kv_tile.CAPACITY, "context larger than one tile"

    # sanity: the hand-written forward must reproduce Hugging Face's own forward in FP32
    with torch.no_grad():
        w = test_w[0][:256]
        ref = model(w[None]).logits[0]
        diff = float((forward(model, w, fp32_attention) - ref).abs().max())
        rel = diff / float(ref.abs().max())
    print(f"forward check vs Hugging Face (FP32, 256 tokens): max |logit diff| = {diff:.2e} (relative {rel:.1e})")
    if rel > 1e-4:
        sys.exit("hand-written forward disagrees with Hugging Face - stopping")

    t0 = time.time()
    k_scale = calibrate(model, calib_w)
    print(f"K scales calibrated on {len(calib_w)} train windows ({time.time()-t0:.0f} s)")
    int8 = Int8KVAttention(k_scale)
    results = dict(config=dict(model="random-smoke" if a.smoke else "gpt2", layers=cfg.n_layer, heads=cfg.n_head,
                               head_dim=D, context=cfg.n_positions, test_windows=len(test_w), calib_windows=len(calib_w),
                               lambada_items=(len(lam) if lam else 0), k_scale="per (layer, head, dim), static",
                               v_scale="per token", softmax="exact float", p_bits=8, kv_bits=8, q_bits=8))
    for mode in ([] if a.tile_only else a.modes):
        fn = fp32_attention if mode == "fp32" else int8
        compare = {} if mode == "int8" else None
        print(f"\n== {mode.upper()} ==", flush=True)
        ppl, ntok = eval_ppl(model, test_w, fn, compare=compare, label=mode)
        r = dict(wikitext2_ppl=ppl, wikitext2_tokens=ntok)
        if lam:
            acc, lppl = eval_lambada(model, lam, fn, label=mode)
            r.update(lambada_acc=acc, lambada_ppl=lppl)
        if compare:
            r["attn_cos_by_layer"] = {L: float(np.mean(v)) for L, v in compare.items()}
        results[mode] = r
    if a.tile_check:
        if a.tile_heads:
            pairs = [tuple(int(x) for x in ph.split(":")) for ph in a.tile_heads]
        else:
            pairs = [(L, h) for L in sorted({0, cfg.n_layer // 2, cfg.n_layer - 1}) for h in sorted({0, cfg.n_head - 1})]
        print(f"\n== tile check: {a.tile_check} decode steps through kv_tile.KVTile8 (8-way), (layer, head) {pairs} ==", flush=True)
        t0 = time.time()
        res, stats = tile_check(model, int8, test_w[0], pairs, a.tile_check)
        results["tile_check"] = [dict(layer=L, head=h, steps=n, bit_exact=ok) for L, h, n, ok in res]
        results["tile_stats"] = stats
        print(f"  ({time.time()-t0:.0f} s)   cycles per decode step = q.K^T cycles + p.V cycles (one tile, 8-way)")
        print("  layer head steps  result     mean qK  mean pV  pV at last step  RWL pulses/token  groups skipped")
        for (L, h, n, ok), st in zip(res, stats):
            S = st["steps"]
            if not S:
                continue
            mqk = np.mean([x["cyc_qk"] for x in S]); mpv = np.mean([x["cyc_pv"] for x in S])
            pulses = sum(x["rwl_pulses"] for x in S) / 4 / max(1, sum(x["tokens"] for x in S))
            skipped = sum(x["groups_skipped"] for x in S) / max(1, sum(min(x["tokens"], 128) * 8 for x in S))
            print(f"  {L:5d} {h:4d} {n:5d}  {'BIT-EXACT' if ok else 'MISMATCH '}  {mqk:7.1f}  {mpv:7.1f}  {S[-1]['cyc_pv']:15d}"
                  f"  {pulses:16.2f}  {100*skipped:13.1f} %")
    # ---- summary
    print("\n=========== SUMMARY ===========")
    print(f"model {results['config']['model']}, context {cfg.n_positions}, WikiText-2 test windows {len(test_w)}")
    print(" mode   WikiText-2 ppl   LAMBADA acc   LAMBADA ppl")
    for mode in [m for m in a.modes if m in results]:
        r = results[mode]
        print(f" {mode:5s}  {r['wikitext2_ppl']:13.3f}   " + (f"{r['lambada_acc']:10.4f}   {r['lambada_ppl']:10.3f}" if "lambada_acc" in r else "      n/a"))
    if "fp32" in results and "int8" in results:
        d = results["int8"]["wikitext2_ppl"] - results["fp32"]["wikitext2_ppl"]
        print(f" INT8 tile vs FP32: perplexity {d:+.3f} ({100*d/results['fp32']['wikitext2_ppl']:+.2f} %)"
              + (f", LAMBADA accuracy {100*(results['int8']['lambada_acc']-results['fp32']['lambada_acc']):+.2f} points" if lam else ""))
    if "int8" in results and "attn_cos_by_layer" in results["int8"]:
        cs = results["int8"]["attn_cos_by_layer"]
        print(" attention-output cosine similarity INT8 vs FP32 by layer: " + " ".join(f"{L}:{v:.5f}" for L, v in cs.items()))
    if "tile_check" in results:
        print(" tile check: " + ("ALL BIT-EXACT" if all(x["bit_exact"] for x in results["tile_check"]) else "MISMATCH - do not trust INT8 numbers"))
    json.dump(results, open(a.out, "w"), indent=1, default=float)
    print(f"-> {a.out}")


if __name__ == "__main__":
    main()
