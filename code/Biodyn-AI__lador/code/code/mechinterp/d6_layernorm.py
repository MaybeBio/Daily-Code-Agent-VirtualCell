"""D6 -- is LayerNorm what destroys the bilinear closed form?

D5 refuted the composition story. Degree-2 cosine is 0.203 at DEPTH 1, before any layers compose,
while degree 1 reaches 0.927. So the second-order term is not failing because 24 blocks compound to
degree 2^24 -- it is already failing inside a single block.

The pre-registered alternative was the normalisers. Our block is

    h   = norm1(x + attn(x))
    out = norm2(h + ffn(h))          ffn(h) = W2[(W1a h) * (W1b h)]

`ffn` is EXACTLY quadratic in h -- a degree-2 Taylor expansion of it must be exact to floating
point, by construction, with zero remainder. LayerNorm is the only non-polynomial element in the
whole architecture: it divides by a root-mean-square, which is not a polynomial and whose Taylor
series has every order nonzero.

So this isolates the pieces and measures degree-2 accuracy for each:

    ffn alone            must be 1.000. If it is not, the machinery is broken and D5 means nothing.
    ffn + norm2          adds one LayerNorm on top of an exactly-quadratic map
    attn alone           the squared-score attention path, degree-0 homogeneous rational
    full block           what D5 measured, for reference

Whatever the drop between "ffn alone" and "ffn + norm2" is, that is the cost the normaliser imposes
on closed-form readability -- stated as a number rather than as a suspicion.
"""
import json, sys, time
import numpy as np
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def taylor_cos(fn, x, d, eps=0.05):
    """Degree-1 and degree-2 Taylor accuracy for an arbitrary map, along direction d."""
    g0 = fn(x)
    gp, gm = fn(x + eps * d), fn(x - eps * d)
    gf = fn(x + d)
    d1 = (gp - gm) / (2 * eps)
    d2 = (gp - 2 * g0 + gm) / (eps ** 2)
    full = (gf - g0).float()
    p1 = d1.float()
    p2 = (d1 + d2 / 2).float()
    c1 = torch.nn.functional.cosine_similarity(full, p1, dim=-1)
    c2 = torch.nn.functional.cosine_similarity(full, p2, dim=-1)
    return float(c1.mean()), float(c2.mean())


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 92)
    log("D6 -- isolating which component destroys the degree-2 closed form")
    log("=" * 92)
    X, y, b, var = load("/workspace/data/immune.h5ad", 500)
    M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "d6", layer=-1)
    cols, ids = M.map_genes(var)
    rng = np.random.default_rng(0)
    G, V, NN = M.tokenize(X[:64], cols, ids, rng)
    g, v, pad = M._pack(G, V, NN)
    net = M.net

    # a realistic hidden state and a realistic perturbation direction, taken at block 5
    h = (net.gene_emb(g) + net.val_emb(v))
    for blk in list(net.blocks)[:5]:
        h = blk(h, pad)
    h = h[~pad].float()                                   # (n_pos, d)
    idx = torch.randperm(h.shape[0], device=DEV)[:4096]
    h = h[idx]
    # direction: the difference between two real hidden states, so the scale is realistic
    d = h[torch.randperm(h.shape[0], device=DEV)] - h

    blk = net.blocks[5]
    parts = {
        "ffn alone (exactly quadratic)": lambda z: blk.ffn(z),
        "ffn + norm2": lambda z: blk.norm2(z + blk.ffn(z)),
        "norm2 alone": lambda z: blk.norm2(z),
        "norm1 alone": lambda z: blk.norm1(z),
    }
    log("\n  %-34s %10s %10s" % ("component", "degree 1", "degree 2"))
    log("  " + "-" * 56)
    out = {}
    for nm, fn in parts.items():
        c1, c2 = taylor_cos(fn, h, d)
        out[nm] = {"deg1": c1, "deg2": c2}
        log("  %-34s %10.4f %10.4f" % (nm, c1, c2))

    # attention needs the sequence shape, so it is measured separately on full rows
    hseq = (net.gene_emb(g) + net.val_emb(v))
    for b_ in list(net.blocks)[:5]:
        hseq = b_(hseq, pad)
    hseq = hseq.float()
    dseq = hseq[torch.randperm(hseq.shape[0], device=DEV)] - hseq
    def attn_fn(z):
        return blk.attn(z, pad)
    c1, c2 = taylor_cos(attn_fn, hseq, dseq)
    out["attn alone"] = {"deg1": c1, "deg2": c2}
    log("  %-34s %10.4f %10.4f" % ("attn alone (sqnorm)", c1, c2))
    def block_fn(z):
        return blk(z, pad)
    c1, c2 = taylor_cos(block_fn, hseq, dseq)
    out["full block"] = {"deg1": c1, "deg2": c2}
    log("  %-34s %10.4f %10.4f" % ("full block", c1, c2))

    f = out["ffn alone (exactly quadratic)"]["deg2"]
    fn2 = out["ffn + norm2"]["deg2"]
    log("\n  ffn alone degree-2 = %.4f  (must be ~1.000 by construction; if not, machinery is broken)"
        % f)
    log("  adding one LayerNorm on top: %.4f  -> the normaliser costs %.4f of degree-2 accuracy"
        % (fn2, f - fn2))
    json.dump(out, open("/workspace/out/d6_layernorm.json", "w"), indent=1)
    log("\nwrote /workspace/out/d6_layernorm.json  (%.1f min)" % ((time.time() - t0) / 60))
