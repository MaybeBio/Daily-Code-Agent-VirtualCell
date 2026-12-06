"""D5 -- how many layers does the exact degree-2 closed form survive?

D4 found that a degree-2 Taylor expansion of the WHOLE 24-layer network is worse than degree 1
(-0.043 vs +0.295): the series diverges at the full masking step. The proposed explanation was
composition -- each block is degree 2, so 24 blocks compound to roughly 2^24, and no low-degree
expansion can track that.

That explanation makes a sharp, falsifiable prediction, and this is the test. The
bilinear-interpretability literature analyses a SINGLE bilinear layer, where the exact third-order
tensor IS the whole computation. If composition is the problem, then:

    degree-2 accuracy should be near-perfect at depth 1 and decay monotonically with depth.

If instead degree 2 is already poor at depth 1, then composition is NOT the explanation and
something else is wrong -- most likely the LayerNorms, which are non-polynomial and sit between
every block.

THE MEASUREMENT. Perturb one gene's value token (the same masking step used throughout), then read
the response at the output of block k, for every k from 1 to 24. At each depth, predict that
response with degree-1 and degree-2 Taylor expansions built from central differences along the same
direction:

    g_k(t) = hidden state at block k of f(x + t*d)
    d1     = [g_k(e) - g_k(-e)] / 2e
    d2     = [g_k(e) - 2 g_k(0) + g_k(-e)] / e^2
    predict g_k(1) - g_k(0)  as  d1  (degree 1)  or  d1 + d2/2  (degree 2)

The response is a vector per position, so the metric is cosine similarity between predicted and
actual change, averaged over target positions -- well defined and comparable at every depth, which
a scalar readout would not be.

WHAT THE CURVE MEANS. The depth at which degree-2 cosine crosses below some threshold is the
practical answer to "how deep can closed-form analysis go in this architecture". That number is the
paper's contribution if it is greater than 1, and its epitaph if it is 1.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def depth_curve(M, X, var, n_cells=100, n_src=50, eps=0.05, bs=16):
    cols, ids = M.map_genes(var)
    rng = np.random.default_rng(0)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, rng)
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    nL = len(net.blocks)

    def run_all(xe, pd):
        """Return the hidden state after every block."""
        hs = []
        h = xe
        for blk in net.blocks:
            h = blk(h, pd)
            hs.append(h)
        return hs

    base_emb = net.gene_emb(g) + net.val_emb(v)
    maskvec = net.val_emb.weight[M.MASK_BIN]

    # pick source positions: the most-present genes, one position per cell
    freq = {}
    for i in range(G.shape[0]):
        for t in range(int(NN[i])):
            freq[int(G[i, t])] = freq.get(int(G[i, t]), 0) + 1
    top = sorted(freq, key=lambda k: -freq[k])[:n_src]
    topset = set(top)
    occ = []
    for i in range(G.shape[0]):
        for t in range(int(NN[i])):
            if int(G[i, t]) in topset:
                occ.append((i, t))
    rng.shuffle(occ)
    occ = occ[:1500]
    log("  %d perturbation sites over %d cells, %d layers" % (len(occ), G.shape[0], nL))

    num = {k: np.zeros(nL) for k in ("d1", "d2")}
    cnt = np.zeros(nL)
    for a0 in range(0, len(occ), bs):
        chunk = occ[a0:a0 + bs]
        r = np.array([c[0] for c in chunk]); c_ = np.array([c[1] for c in chunk])
        ar = torch.arange(len(r), device=DEV); ct = torch.as_tensor(c_, device=DEV)
        xe = base_emb[r]
        d = maskvec[None, :] - net.val_emb(v[r][ar, ct])
        pd = pad[r]

        def at(t):
            z = xe.clone(); z[ar, ct] = xe[ar, ct] + t * d
            return run_all(z, pd)

        h0 = run_all(xe, pd)
        hp, hm, hf = at(eps), at(-eps), at(1.0)
        real = ~pd
        real = real.clone(); real[ar, ct] = False          # exclude the perturbed position itself
        for k in range(nL):
            full = (hf[k] - h0[k]).float()
            d1 = ((hp[k] - hm[k]).float()) / (2 * eps)
            d2 = ((hp[k] - 2 * h0[k] + hm[k]).float()) / (eps ** 2)
            p1, p2 = d1, d1 + d2 / 2
            m = real
            f = full[m]; a1 = p1[m]; a2 = p2[m]
            cs1 = torch.nn.functional.cosine_similarity(f, a1, dim=-1)
            cs2 = torch.nn.functional.cosine_similarity(f, a2, dim=-1)
            num["d1"][k] += float(cs1.sum()); num["d2"][k] += float(cs2.sum())
            cnt[k] += int(m.sum())
    return {k: (num[k] / np.maximum(cnt, 1)).tolist() for k in num}


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 96)
    log("D5 -- how many layers does the exact degree-2 closed form survive?")
    log("  prediction: if composition is the problem, degree 2 is near-perfect at depth 1")
    log("  and decays monotonically. If it is poor at depth 1, LayerNorm is the culprit instead.")
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 2000)
    M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "d5", layer=-1)
    cur = depth_curve(M, X, var)
    log("\n  cosine(predicted change, actual change), averaged over target positions")
    log("  depth :" + "".join("%7d" % (k + 1) for k in range(len(cur["d1"]))))
    log("  deg 1 :" + "".join("%7.3f" % x for x in cur["d1"]))
    log("  deg 2 :" + "".join("%7.3f" % x for x in cur["d2"]))
    d2 = np.array(cur["d2"])
    below = np.where(d2 < 0.5)[0]
    log("\n  degree-2 cosine at depth 1: %.4f" % d2[0])
    log("  first depth where degree-2 falls below 0.5: %s"
        % (int(below[0] + 1) if len(below) else "never"))
    gain = np.array(cur["d2"]) - np.array(cur["d1"])
    log("  degree 2 beats degree 1 at depths: %s"
        % ([int(i + 1) for i in np.where(gain > 0.01)[0]][:12] or "none"))
    json.dump(cur, open("/workspace/out/d5_depth_closure.json", "w"), indent=1)
    log("\nwrote /workspace/out/d5_depth_closure.json  (%.1f min)" % ((time.time() - t0) / 60))
