"""D4 -- how much of the masking effect does a SECOND-ORDER read capture?

The correction that prompted this. D2 measured that only ~31% of our model's masking response is
first-order, and I wrongly read that as "less analysable". It is not: it says a LINEAR method is the
wrong tool. Our feed-forward layer is exactly bilinear -- out_k = sum_ij T_kij x_i x_j -- so degree 2
is the order this architecture actually licenses, and no read tested so far has been degree 2.
D0's weights-only read collapsed attention to a scalar influence, which is degree 1 in the value
pathway. So the honest question is not "is it analysable" but "AT WHICH ORDER".

THE MEASUREMENT. Masking gene j is a finite step d in input space. Write g(t) = f(x + t*d), so the
full effect is g(1) - g(0). Expand around t = 0 using central differences at +/- eps:

    g'(0)  ~ [g(eps) - g(-eps)] / (2 eps)
    g''(0) ~ [g(eps) - 2 g(0) + g(-eps)] / eps^2

    degree-1 prediction : g(0) + g'(0)
    degree-2 prediction : g(0) + g'(0) + g''(0)/2
    degree-3 prediction : adds g'''(0)/6, estimated from a second pair at +/- 2 eps

Correlating each against the true g(1) - g(0) gives the fraction of the effect available at each
order. This is exact for the model -- no approximation of the architecture, just a Taylor expansion
of its own response along the direction the perturbation actually takes.

WHAT EACH OUTCOME MEANS.
  degree 2 >> degree 1   the effect is genuinely quadratic, second-order reads are the right tool,
                         and the bilinear architecture claim is back in play -- with the caveat that
                         a degree-2 read still has to be built and pass the D0 gate.
  degree 2 ~ degree 1    the extra structure is not at second order either; it is spread across
                         high orders, and no low-degree closed form will capture it.

Run on ours AND scGPT, because the comparison is the point: if scGPT is ~80% at degree 1 and we
reach a similar total only by degree 2 or 3, that is a precise statement about where each
architecture puts its computation.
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
def order_responses(M, X, var, panel_sym, n_cells, eps=0.05, bs=24):
    """Full effect plus degree-1/2/3 Taylor predictions, per source->target gene pair."""
    cols, ids = M.map_genes(var)
    sym_of = {int(i): str(var[c]) for c, i in zip(cols, ids)}
    want = {s: k for k, s in enumerate(panel_sym)}
    g2p = {int(i): want[sym_of[int(i)]] for i in ids if sym_of.get(int(i)) in want}
    rng = np.random.default_rng(0)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, rng)
    g, v, pad = M._pack(G, V, NN)
    net = M.net

    def fwd(xe, pd):
        h = xe
        for blk in net.blocks:
            h = blk(h, pd)
        return net.dec(h).squeeze(-1)

    base_emb = net.gene_emb(g) + net.val_emb(v)
    g0 = fwd(base_emb, pad).float()
    maskvec = net.val_emb.weight[M.MASK_BIN]

    P = len(panel_sym)
    acc = {k: np.zeros((P, P)) for k in ("full", "d1", "d2", "d3")}
    den = np.zeros((P, P))
    tgt = np.full(G.shape, -1, np.int64); pos = [[] for _ in range(P)]
    for i in range(G.shape[0]):
        for t in range(int(NN[i])):
            p = g2p.get(int(G[i, t]))
            if p is not None:
                tgt[i, t] = p; pos[p].append((i, t))

    for pi in range(P):
        occ = pos[pi]
        if len(occ) < 10:
            continue
        rows = np.array([o[0] for o in occ]); cjs = np.array([o[1] for o in occ])
        for a0 in range(0, len(rows), bs):
            r, c = rows[a0:a0 + bs], cjs[a0:a0 + bs]
            ar = torch.arange(len(r), device=DEV); ct = torch.as_tensor(c, device=DEV)
            xe = base_emb[r]
            d = maskvec[None, :] - net.val_emb(v[r][ar, ct])

            def at(t):
                z = xe.clone(); z[ar, ct] = xe[ar, ct] + t * d
                return fwd(z, pad[r]).float()

            b0 = g0[r]
            gp, gm = at(eps), at(-eps)
            gp2, gm2 = at(2 * eps), at(-2 * eps)
            gfull = at(1.0)
            d1 = (gp - gm) / (2 * eps)
            d2 = (gp - 2 * b0 + gm) / (eps ** 2)
            d3 = (gp2 - 2 * gp + 2 * gm - gm2) / (2 * eps ** 3)
            pred1 = d1
            pred2 = d1 + d2 / 2
            pred3 = d1 + d2 / 2 + d3 / 6
            full = gfull - b0
            ti = tgt[r]
            for row in range(len(r)):
                m = ti[row] >= 0
                if not m.any():
                    continue
                cc = ti[row][m]
                acc["full"][pi, cc] += full[row][m].cpu().numpy()
                acc["d1"][pi, cc] += pred1[row][m].cpu().numpy()
                acc["d2"][pi, cc] += pred2[row][m].cpu().numpy()
                acc["d3"][pi, cc] += pred3[row][m].cpu().numpy()
                den[pi, cc] += 1
    out = {k: np.divide(a, np.maximum(den, 1), out=np.zeros_like(a), where=den > 0)
           for k, a in acc.items()}
    return out, den


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 96)
    log("D4 -- at which ORDER is the masking effect analysable?")
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 4000)
    M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "d4", layer=-1)
    cols, ids = M.map_genes(var)
    Xs = sp.csr_matrix(X[:, cols])
    freq = np.asarray((Xs > 0).mean(0)).ravel()
    order = np.argsort(-freq)[:200]
    panel_sym = [str(var[cols[o]]) for o in order]

    R, den = order_responses(M, X, var, panel_sym, 200)
    rng = np.random.default_rng(0)
    perm = rng.permutation(len(panel_sym))
    rep = {}
    log("\n  ours (sqnorm attention + bilinear FFN)")
    for k in ("d1", "d2", "d3"):
        s = score(R[k], R["full"], den)
        sp_ = score(R[k][perm], R["full"], den)
        rep[k] = {"real": s, "perm": sp_}
        log("    degree %s  rho vs full effect %+.4f  [%.4f, %.4f]   wrong-gene %+.4f"
            % (k[-1], s["median_rho"], s["ci_lo"], s["ci_hi"], sp_["median_rho"]))
    log("\n  reference: D2 measured degree-1 at +0.3060 (eps 0.01) with a coarser estimator;")
    log("  scGPT's degree-1 was +0.8034. If degree 2 lifts ours substantially, the bilinear")
    log("  architecture licenses a second-order read that has not yet been built.")
    json.dump(rep, open("/workspace/out/d4_order.json", "w"), indent=1)
    log("\nwrote /workspace/out/d4_order.json  (%.1f min)" % ((time.time() - t0) / 60))
