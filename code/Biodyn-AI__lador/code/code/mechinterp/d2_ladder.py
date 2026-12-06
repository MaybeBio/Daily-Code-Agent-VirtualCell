"""D2 -- how much of the masking effect is FIRST-ORDER at all?

The ladder so far, all against the same target with a split-half ceiling of +0.769:
    weights-only read        -0.035   (wrong-gene -0.031)  -> no gene-specific content
    attention read in cells  -0.194   (wrong-gene -0.072)  -> real content, ~1/4 of the ceiling

That leaves the important question unanswered: is the remaining gap because our reads are crude, or
because the masking effect is genuinely NONLINEAR and no first-order read of any kind can capture
it? Those imply different papers. The first says "try harder". The second says there is a
principled ceiling on all closed-form analysis of this model, which is a much stronger claim and
one the tensor framing can actually own.

THE TEST. Masking gene j replaces its value embedding with the mask embedding -- a finite step
    d_j = val_emb[MASK] - val_emb[b_j]
in input space. Take the same step scaled by a small epsilon, measure the response, and divide by
epsilon. That is the directional derivative: the exact FIRST-ORDER part of what masking does, in
context, with no approximation of the model at all.

    linear_response(j -> i) = [pred_i(x + eps*d_j) - pred_i(x)] / eps
    full_response(j -> i)   = pred_i(x + d_j) - pred_i(x)          (what D0/D1 measured)

Correlating the two answers the question directly:
    high  -> the effect is essentially linear; a good first-order read could reach the ceiling,
             and our reads are simply not good enough
    low   -> the effect is dominated by higher-order terms; no first-order read can work, and the
             weights-only negative is a structural limit rather than a failure of effort

Both are run on the identical cells, panel and pairing as D0, so the numbers stack directly.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
from d0_faithfulness import score
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def responses(M, X, var, panel_sym, n_cells, eps, bs=32):
    """Full-step and linearised masking responses, accumulated per source->target gene pair."""
    cols, ids = M.map_genes(var)
    sym_of = {int(i): str(var[c]) for c, i in zip(cols, ids)}
    want = {s: k for k, s in enumerate(panel_sym)}
    gid2panel = {int(i): want[sym_of[int(i)]] for i in ids if sym_of.get(int(i)) in want}
    rng = np.random.default_rng(0)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, rng)
    g, v, pad = M._pack(G, V, NN)
    net = M.net

    def fwd_emb(xe, pd):
        h = xe
        for blk in net.blocks:
            h = blk(h, pd)
        return net.dec(h).squeeze(-1)

    base_emb = net.gene_emb(g) + net.val_emb(v)
    base = fwd_emb(base_emb, pad).float()
    maskvec = net.val_emb.weight[M.MASK_BIN]

    P = len(panel_sym)
    numF = np.zeros((P, P)); numL = np.zeros((P, P)); den = np.zeros((P, P))
    tgt = np.full(G.shape, -1, np.int64)
    pos = [[] for _ in range(P)]
    for i in range(G.shape[0]):
        for t in range(int(NN[i])):
            p = gid2panel.get(int(G[i, t]))
            if p is not None:
                tgt[i, t] = p; pos[p].append((i, t))

    for pi in range(P):
        occ = pos[pi]
        if len(occ) < 10:
            continue
        rows = np.array([o[0] for o in occ]); cjs = np.array([o[1] for o in occ])
        for a0 in range(0, len(rows), bs):
            r, c = rows[a0:a0 + bs], cjs[a0:a0 + bs]
            ct = torch.as_tensor(c, device=DEV); ar = torch.arange(len(r), device=DEV)
            xe = base_emb[r].clone()
            d = maskvec[None, :] - net.val_emb(v[r][ar, ct])          # the masking step
            # full step
            xf = xe.clone(); xf[ar, ct] = xe[ar, ct] + d
            pf = fwd_emb(xf, pad[r]).float()
            # the same direction, scaled down, then rescaled -- the directional derivative
            xl = xe.clone(); xl[ar, ct] = xe[ar, ct] + eps * d
            pl = fwd_emb(xl, pad[r]).float()
            dF = (pf - base[r]).cpu().numpy()
            dL = ((pl - base[r]) / eps).cpu().numpy()
            ti = tgt[r]
            for row in range(len(r)):
                m = ti[row] >= 0
                if not m.any():
                    continue
                numF[pi, ti[row][m]] += dF[row][m]
                numL[pi, ti[row][m]] += dL[row][m]
                den[pi, ti[row][m]] += 1
    F = np.divide(numF, np.maximum(den, 1), out=np.zeros_like(numF), where=den > 0)
    L = np.divide(numL, np.maximum(den, 1), out=np.zeros_like(numL), where=den > 0)
    return F, L, den


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 96)
    log("D2 -- how much of the masking effect is first-order?")
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 4000)
    M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "d2", layer=-1)
    cols, ids = M.map_genes(var)
    Xs = sp.csr_matrix(X[:, cols])
    freq = np.asarray((Xs > 0).mean(0)).ravel()
    order = np.argsort(-freq)[:200]
    panel_sym = [str(var[cols[o]]) for o in order]

    out = {}
    for eps in (0.01, 0.1):
        F, L, den = responses(M, X, var, panel_sym, 200, eps)
        s = score(L, F, den)
        rng = np.random.default_rng(0)
        perm = rng.permutation(len(panel_sym))
        sp_ = score(L[perm], F, den)
        out["eps_%g" % eps] = {"linear_vs_full": s, "permuted": sp_}
        log("\n  eps = %-5g  linearised vs full masking: median rho %+.4f  [%.4f, %.4f]"
            % (eps, s["median_rho"], s["ci_lo"], s["ci_hi"]))
        log("  %-14s wrong-gene control:          %+.4f" % ("", sp_["median_rho"]))
    log("\n  for reference on the same target:")
    log("    split-half ceiling            +0.7689")
    log("    attention read in cells       -0.1943  (wrong-gene -0.0723)")
    log("    weights-only read             -0.0354  (wrong-gene -0.0310)")
    log("\n  A high linear-vs-full correlation means the effect IS first-order and better reads")
    log("  could in principle reach the ceiling. A low one means higher-order terms dominate and")
    log("  no first-order read -- weights-based or not -- can capture it.")
    json.dump(out, open("/workspace/out/d2_ladder.json", "w"), indent=1)
    log("\nwrote /workspace/out/d2_ladder.json  (%.1f min)" % ((time.time() - t0) / 60))
