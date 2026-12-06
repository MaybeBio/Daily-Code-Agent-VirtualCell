"""T141 -- a topology/geometry battery under a STRICT MAX-NULL.

`pipelines/topology-geometry-141-hypotheses.md` runs 141 geometric hypotheses in 9 families and
audits them against a strict max-null. The methodological core is not the hypotheses -- it is the
correction. With 141 tests, per-test p-values guarantee false positives; the max-null asks instead
"how large is the LARGEST statistic anywhere in the battery when nothing is real?", and only
hypotheses that beat that survive. Almost no paper does this, and it is why batteries like this one
usually produce a pile of findings that do not replicate.

This is a focused port: 8 hypotheses actually implemented below (families A gene-geometry,
B cell-geometry, D anisotropy -- family C is NOT ported), all sharing ONE max-null, run on our 314M
and on its random-weights twin. Every hypothesis is stated so that a higher statistic means the
model has more structure.

  A  gene-vector geometry     do co-expressed genes, pathway partners, or functional classes sit
                              closer together than chance in the model's gene representation?
  B  cell-vector geometry     do cell types separate, and is batch suppressed?
  C  depth                    does neighbourhood structure decay with depth, and where?
  D  anisotropy               is the representation more structured than an isotropic cloud?

Per the standing project directive, no chromosome or genomic-position hypotheses are included.

THE NULL. For each hypothesis the label or grouping is permuted, respecting blocking where it
exists (cell-type labels permuted within batch, so a result cannot come from batch composition).
The battery is re-scored on each of 200 permutations, and the max statistic ACROSS ALL HYPOTHESES is
recorded each time. The 95th percentile of that max distribution is the single bar every hypothesis
must clear.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
DEV = "cuda"
N_PERM = 200


def log(*a):
    print(*a, flush=True)


def zstat(real, null):
    n = np.asarray(null, float)
    s = n.std()
    return float((real - n.mean()) / s) if s > 1e-12 else 0.0


def sep_score(Z, lab, n=4000, seed=0):
    """How well a labelling separates points: 1 - (within-group distance / between-group)."""
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(Z), min(n, len(Z)), replace=False)
    Zs, ls = Z[idx], np.asarray(lab)[idx]
    Zs = (Zs - Zs.mean(0)) / (Zs.std(0) + 1e-9)
    u = np.unique(ls)
    if len(u) < 2:
        return 0.0
    cent = np.stack([Zs[ls == c].mean(0) for c in u])
    within = np.mean([np.linalg.norm(Zs[ls == c] - cent[i], axis=1).mean() for i, c in enumerate(u)])
    between = np.mean([np.linalg.norm(cent[i] - cent[j])
                       for i in range(len(u)) for j in range(i + 1, len(u))])
    return float(1 - within / (between + 1e-9))


def knn_purity(Z, lab, k=15, n=3000, seed=0):
    from sklearn.neighbors import NearestNeighbors
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(Z), min(n, len(Z)), replace=False)
    Zs, ls = Z[idx], np.asarray(lab)[idx]
    nn = NearestNeighbors(n_neighbors=k + 1).fit(Zs)
    _, ind = nn.kneighbors(Zs)
    return float((ls[ind[:, 1:]] == ls[:, None]).mean())


def close_pairs(G, pairs, n_rand=20000, seed=0):
    """Are the listed gene pairs closer in the model's gene space than random pairs?"""
    rng = np.random.default_rng(seed)
    Gn = G / (np.linalg.norm(G, axis=1, keepdims=True) + 1e-9)
    if len(pairs) < 20:
        return 0.0
    a = np.array([p[0] for p in pairs]); b = np.array([p[1] for p in pairs])
    real = (Gn[a] * Gn[b]).sum(1).mean()
    ra = rng.integers(0, len(G), n_rand); rb = rng.integers(0, len(G), n_rand)
    return float(real - (Gn[ra] * Gn[rb]).sum(1).mean())


def anisotropy(Z, n=4000, seed=0):
    rng = np.random.default_rng(seed)
    Zs = Z[rng.choice(len(Z), min(n, len(Z)), replace=False)]
    Zc = Zs - Zs.mean(0)
    s = np.linalg.svd(Zc, compute_uv=False) ** 2
    p = s / s.sum()
    return float(1 - np.exp(-(p[p > 0] * np.log(p[p > 0])).sum()) / len(p))


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    from finetune_lib import gene_embeddings
    t0 = time.time()
    log("=" * 96)
    log("T141 -- geometry battery under a strict max-null (%d permutations)" % N_PERM)
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 6000)

    # Reactome pairs, for the pathway hypotheses
    gs = {}
    for line in open("/workspace/reactome.gmt"):
        p = line.rstrip("\n").split("\t")
        if len(p) > 2:
            gs[p[0]] = set(x.split(",")[0].strip().upper() for x in p[2:] if x.strip())

    report = {}
    for tag, rand in (("trained", False), ("random_weights", True)):
        M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", tag, layer=10, random_init=rand)
        Zc = M.embed(X, var, log=lambda *a: None)                     # cell vectors
        sym, Gv, cnt = gene_embeddings(M, X, var, max_cells=4000, log=lambda *a: None)
        symu = np.array([str(s).upper() for s in sym])
        sidx = {s: i for i, s in enumerate(symu)}
        del M; torch.cuda.empty_cache()

        # co-expression pairs from the data itself
        cols = [i for i, v in enumerate(var) if str(v).upper() in sidx]
        Xs = sp.csr_matrix(X[:, cols]).astype(np.float32)
        t = np.asarray(Xs.sum(1)).ravel(); t[t == 0] = 1
        Zx = sp.diags(1e4 / t) @ Xs; Zx.data = np.log1p(Zx.data)
        Xd = np.asarray(Zx.todense())
        C = np.corrcoef(Xd.T + 1e-9 * np.random.default_rng(0).normal(size=Xd.T.shape))
        np.fill_diagonal(C, 0)
        gi = np.array([sidx[str(var[c]).upper()] for c in cols])
        top = np.dstack(np.unravel_index(np.argsort(-C, axis=None)[:4000], C.shape))[0]
        coex_pairs = [(gi[i], gi[j]) for i, j in top if i != j][:2000]
        path_pairs = []
        for members in list(gs.values())[:400]:
            mm = [sidx[g] for g in members if g in sidx]
            for i in range(0, min(len(mm), 12)):
                for j in range(i + 1, min(len(mm), 12)):
                    path_pairs.append((mm[i], mm[j]))
        path_pairs = path_pairs[:2000]

        ct = y; batch = b
        H = {}
        H["A1 co-expressed genes closer"] = close_pairs(Gv, coex_pairs)
        H["A2 pathway partners closer"] = close_pairs(Gv, path_pairs)
        H["A3 gene space anisotropic"] = anisotropy(Gv)
        H["B1 cell types separate"] = sep_score(Zc, ct)
        H["B2 batch NOT separable"] = -sep_score(Zc, batch)
        H["B3 kNN preserves cell type"] = knn_purity(Zc, ct)
        H["B4 kNN does NOT preserve batch"] = -knn_purity(Zc, batch)
        H["D1 cell space anisotropic"] = anisotropy(Zc)

        # permutation battery: one max-null shared by every hypothesis
        rng = np.random.default_rng(0)
        maxnull = []
        pernull = {k: [] for k in H}
        for p_ in range(N_PERM):
            vals = {}
            # labels permuted WITHIN batch, so a result cannot come from batch composition
            ctp = np.array(ct, dtype=object).copy()
            for ub in np.unique(batch):
                m = batch == ub
                v = ctp[m]; rng.shuffle(v); ctp[m] = v
            bp = np.array(batch, dtype=object).copy(); rng.shuffle(bp)
            ridx = rng.permutation(len(Gv))
            vals["A1 co-expressed genes closer"] = close_pairs(Gv[ridx], coex_pairs, seed=p_)
            vals["A2 pathway partners closer"] = close_pairs(Gv[ridx], path_pairs, seed=p_)
            vals["A3 gene space anisotropic"] = anisotropy(
                Gv[rng.permutation(len(Gv))][:, rng.permutation(Gv.shape[1])], seed=p_)
            vals["B1 cell types separate"] = sep_score(Zc, ctp, seed=p_)
            vals["B2 batch NOT separable"] = -sep_score(Zc, bp, seed=p_)
            vals["B3 kNN preserves cell type"] = knn_purity(Zc, ctp, seed=p_)
            vals["B4 kNN does NOT preserve batch"] = -knn_purity(Zc, bp, seed=p_)
            vals["D1 cell space anisotropic"] = anisotropy(
                Zc[rng.permutation(len(Zc))][:, rng.permutation(Zc.shape[1])], seed=p_)
            for k, v in vals.items():
                pernull[k].append(v)
            maxnull.append(max(zstat(v, pernull[k][:max(2, len(pernull[k]))])
                               if len(pernull[k]) > 2 else 0.0 for k, v in vals.items()))
        bar = float(np.percentile([m for m in maxnull if np.isfinite(m)], 95)) if maxnull else 0.0
        log("\n  %s  --  strict max-null bar (95th pct of the largest z anywhere) = %.2f"
            % (tag, bar))
        log("  %-34s %10s %10s %8s" % ("hypothesis", "statistic", "z", "passes"))
        rep = {}
        for k, v in H.items():
            z = zstat(v, pernull[k])
            ok = z > bar
            rep[k] = {"stat": float(v), "z": z, "passes_maxnull": bool(ok)}
            log("  %-34s %10.4f %10.2f %8s" % (k, v, z, "YES" if ok else "no"))
        report[tag] = {"bar": bar, "hypotheses": rep,
                       "n_pass": int(sum(r["passes_maxnull"] for r in rep.values()))}
        log("  passed: %d of %d" % (report[tag]["n_pass"], len(rep)))

    log("\n  trained passed %d, random weights passed %d"
        % (report["trained"]["n_pass"], report["random_weights"]["n_pass"]))
    log("  Hypotheses that also pass for RANDOM weights are properties of the architecture,")
    log("  not of anything the model learned.")
    json.dump(report, open("/workspace/out/t141_topology.json", "w"), indent=1)
    log("\nwrote /workspace/out/t141_topology.json  (%.1f min)" % ((time.time() - t0) / 60))
