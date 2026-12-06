"""MD -- manifold discovery, with the four gates the pipeline demands.

`pipelines/manifold-discovery-extraction-compactification.md` looks for a biological manifold inside
a model. Its value is entirely in its gates, which are unusually strict and include one that has to
FAIL for the result to count:

  1. trustworthiness >= 0.80     does the low-dimensional embedding preserve local neighbourhoods,
                                 or has the projection invented structure that was not there?
  2. ruler correlation           do distances along the manifold track a biological quantity, not
                                 just any quantity?
  3. blocked-permutation null    shuffle labels within batch, so nothing can come from batch
                                 composition
  4. a MATCHED null that MUST FAIL  the same pipeline on something that should not have the
                                 structure. If the matched null passes too, the "manifold" is an
                                 artefact of the method rather than a property of the model.

Gate 4 is the one that makes this worth running. Here it is instantiated twice: the same pipeline on
the RANDOM-WEIGHTS twin, and on a plain PCA of the expression matrix. If a manifold shows up equally
in a model that learned nothing, or is fully explained by ordinary PCA, then there is no
model-specific manifold to report.

The candidate manifold: cell representations at layer 10, reduced by diffusion-style spectral
embedding. The biological ruler: the expression-space distance between cell types, computed from the
raw counts and never from the model.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


def manifold(Z, n_comp=10, seed=0):
    from sklearn.decomposition import PCA
    from sklearn.manifold import SpectralEmbedding
    P = PCA(n_components=min(50, Z.shape[1], Z.shape[0] - 1), random_state=seed).fit_transform(Z)
    try:
        return SpectralEmbedding(n_components=n_comp, random_state=seed,
                                 n_neighbors=15).fit_transform(P)
    except Exception:
        return P[:, :n_comp]


def trust(Z, Y, k=15, n=2500, seed=0):
    from sklearn.manifold import trustworthiness
    rng = np.random.default_rng(seed)
    i = rng.choice(len(Z), min(n, len(Z)), replace=False)
    return float(trustworthiness(Z[i], Y[i], n_neighbors=k))


def ruler_corr(Y, lab, ruler, seed=0):
    """Do manifold distances between cell types track expression-space distances between them?"""
    from scipy.stats import spearmanr
    u = sorted(set(lab) & set(ruler))
    if len(u) < 4:
        return 0.0
    cent = {c: Y[np.asarray(lab) == c].mean(0) for c in u}
    a, b_ = [], []
    for i in range(len(u)):
        for j in range(i + 1, len(u)):
            a.append(np.linalg.norm(cent[u[i]] - cent[u[j]]))
            b_.append(ruler[u[i]][u[j]])
    return float(spearmanr(a, b_).correlation)


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 96)
    log("MD -- manifold discovery with four gates, including one that must FAIL")
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 6000)

    # the biological ruler, built from raw counts and never from any model
    Xs = sp.csr_matrix(X).astype(np.float32)
    t = np.asarray(Xs.sum(1)).ravel(); t[t == 0] = 1
    Zx = sp.diags(1e4 / t) @ Xs; Zx.data = np.log1p(Zx.data)
    Xd = np.asarray(Zx.todense())
    types = sorted(set(y))
    cent = {c: Xd[y == c].mean(0) for c in types}
    ruler = {c: {d: float(np.linalg.norm(cent[c] - cent[d])) for d in types} for c in types}
    log("  ruler: expression-space distances between %d cell types (model never sees this)" % len(types))

    cands = {}
    for tag, rand in (("ours_L10", False), ("random_weights", True)):
        M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", tag, layer=10, random_init=rand)
        cands[tag] = M.embed(X, var, log=lambda *a: None)
        del M; torch.cuda.empty_cache()
    from sklearn.decomposition import PCA
    cands["expression_PCA"] = PCA(n_components=50, random_state=0).fit_transform(Xd)

    rng = np.random.default_rng(0)
    rep = {}
    log("\n  %-16s %8s %10s %12s %10s" % ("candidate", "trust", "ruler rho", "perm null z", "verdict"))
    for tag, Z in cands.items():
        Y = manifold(Z)
        tw = trust(Z, Y)
        rc = ruler_corr(Y, y, ruler)
        # blocked permutation: shuffle cell-type labels within batch
        null = []
        for _ in range(100):
            yp = np.array(y, dtype=object).copy()
            for ub in np.unique(b):
                m = b == ub
                v = yp[m]; rng.shuffle(v); yp[m] = v
            null.append(ruler_corr(Y, yp, ruler))
        z = (rc - np.mean(null)) / (np.std(null) + 1e-9)
        passes = bool(tw >= 0.80 and rc > 0 and z > 2)
        rep[tag] = {"trustworthiness": tw, "ruler_rho": rc, "perm_z": float(z), "passes": passes}
        log("  %-16s %8.4f %10.4f %12.2f %10s"
            % (tag, tw, rc, z, "PASS" if passes else "fail"))

    log("\n  GATE 4 -- the matched nulls that must FAIL:")
    ok = rep["ours_L10"]["passes"]
    rw = rep["random_weights"]["passes"]
    pc = rep["expression_PCA"]["passes"]
    if ok and not rw and not pc:
        log("    ours passes and both matched nulls fail -> a model-specific manifold.")
    elif ok and (rw or pc):
        log("    ours passes BUT so does %s -> not model-specific; the manifold is an artefact"
            % ("the random-weights twin" if rw else "plain expression PCA"))
    else:
        log("    ours does not pass its own gates -> no manifold to report.")
    json.dump(rep, open("/workspace/out/md_manifold.json", "w"), indent=1)
    log("\nwrote /workspace/out/md_manifold.json  (%.1f min)" % ((time.time() - t0) / 60))
