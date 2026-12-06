"""D3 -- WHY is scGPT's weights-only read 65x more faithful than ours?

C1 found scGPT's weights-only gene-gene read separates from its wrong-gene control by 0.2844 while
ours separates by 0.0044. D2 found our masking effect is mostly higher-order: an exact directional
derivative correlates only 0.31 with the full masking step.

Those two facts suggest a mechanism. If scGPT's masking response is much more LINEAR than ours,
then a first-order read -- which is what any weights-only construction is -- has far more of the
effect available to capture, and its advantage is explained without appealing to weight structure
at all. That would turn a bare comparative negative into an account of the cause.

The prediction, registered before running: scGPT's linear-vs-full correlation is substantially
HIGHER than our 0.3060. If instead it is similar or lower, the linearity story is wrong and
scGPT's advantage must come from somewhere else -- which is also worth knowing.

Identical construction to D2, adapted only where the architecture forces it: scGPT's value slot is
a continuous scalar and its own pretraining mask value is -1 (args.json), so the masking step is
d = (-1 - v_j) on that scalar rather than a swap between two embedding rows.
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
def scgpt_responses(S, X, var, panel_sym, n_cells, eps, bs=16):
    cols, ids = S.map_genes(var)
    sym_of = {int(i): str(var[c]) for c, i in zip(cols, ids)}
    want = {s: k for k, s in enumerate(panel_sym)}
    gid2panel = {int(i): want[sym_of[int(i)]] for i in ids if sym_of.get(int(i)) in want}
    rng = np.random.default_rng(0)
    G, V, Mk = S.tokenize(X[:n_cells], cols, ids, rng)
    g = torch.from_numpy(G).to(DEV); v = torch.from_numpy(V).to(DEV)
    m = torch.from_numpy(Mk).to(DEV)
    base = S.dec(S._fwd(g, v, m)).squeeze(-1).float()

    P = len(panel_sym)
    numF = np.zeros((P, P)); numL = np.zeros((P, P)); den = np.zeros((P, P))
    tgt = np.full(G.shape, -1, np.int64)
    pos = [[] for _ in range(P)]
    for i in range(G.shape[0]):
        for t in range(G.shape[1]):
            if not Mk[i, t]:
                continue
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
            ar = torch.arange(len(r), device=DEV); ct = torch.as_tensor(c, device=DEV)
            d = float(S.mask_value) - v[r][ar, ct]
            vf = v[r].clone(); vf[ar, ct] = v[r][ar, ct] + d
            vl = v[r].clone(); vl[ar, ct] = v[r][ar, ct] + eps * d
            pf = S.dec(S._fwd(g[r], vf, m[r])).squeeze(-1).float()
            pl = S.dec(S._fwd(g[r], vl, m[r])).squeeze(-1).float()
            dF = (pf - base[r]).cpu().numpy()
            dL = ((pl - base[r]) / eps).cpu().numpy()
            ti = tgt[r]
            for row in range(len(r)):
                mm = ti[row] >= 0
                if not mm.any():
                    continue
                numF[pi, ti[row][mm]] += dF[row][mm]
                numL[pi, ti[row][mm]] += dL[row][mm]
                den[pi, ti[row][mm]] += 1
    F = np.divide(numF, np.maximum(den, 1), out=np.zeros_like(numF), where=den > 0)
    L = np.divide(numL, np.maximum(den, 1), out=np.zeros_like(numL), where=den > 0)
    return F, L, den


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 96)
    log("D3 -- is scGPT's masking response more LINEAR than ours? (the mechanism behind C1)")
    log("   registered prediction: scGPT's linear-vs-full rho is well above our 0.3060")
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 4000)
    S = E.ScGPT(layer=6)
    cols, ids = S.map_genes(var)
    Xs = sp.csr_matrix(X[:, cols])
    freq = np.asarray((Xs > 0).mean(0)).ravel()
    order = np.argsort(-freq)[:200]
    panel_sym = [str(var[cols[o]]) for o in order]

    out = {}
    for eps in (0.01, 0.1):
        F, L, den = scgpt_responses(S, X, var, panel_sym, 200, eps)
        s = score(L, F, den)
        rng = np.random.default_rng(0)
        perm = rng.permutation(len(panel_sym))
        sp_ = score(L[perm], F, den)
        out["eps_%g" % eps] = {"linear_vs_full": s, "permuted": sp_}
        log("\n  scGPT  eps = %-5g  linearised vs full: median rho %+.4f  [%.4f, %.4f]"
            % (eps, s["median_rho"], s["ci_lo"], s["ci_hi"]))
        log("  %-21s wrong-gene control:     %+.4f" % ("", sp_["median_rho"]))
    log("\n  ours, same construction:  eps 0.01 -> +0.3060 | eps 0.1 -> +0.1962")
    log("\n  If scGPT is clearly more linear, that explains its 65x better weights-only read")
    log("  without any appeal to weight structure -- more of the effect is first-order, so more")
    log("  of it is available to a first-order method.")
    json.dump(out, open("/workspace/out/d3_scgpt_linearity.json", "w"), indent=1)
    log("\nwrote /workspace/out/d3_scgpt_linearity.json  (%.1f min)" % ((time.time() - t0) / 60))
