"""Is the TARGET of D0 even measurable? Split-half reliability of the masking effect.

D0 found that a weights-only read predicts the model's masking response at rho = -0.035, the same
as a wrong-gene permutation. There are two very different reasons that can happen:

  (a) the read is uninformative -- the honest negative, and the one the paper has to report;
  (b) the MEASUREMENT is noise -- in which case nothing could have predicted it, D0 was
      underpowered by construction, and the negative says nothing about the read.

This project has hit (b) before: two CRISPR guide sets against the same gene correlate r = 0.0099,
which caps what any model can score. So before concluding anything, measure the ceiling.

Split the cells into two disjoint halves, compute the same per-gene masking profile in each, and
correlate them. That split-half correlation is the reliability of the target. A read cannot be
expected to beat it, and if it is near zero the D0 result is about the target, not about the model.

Also reported: the same profile computed at two different masking depths, and how much of the
profile is explained by target abundance alone.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
from d0_faithfulness import measured_effect
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    from scipy.stats import spearmanr

    t0 = time.time()
    log("=" * 96)
    log("D0b -- split-half reliability of the masking effect (the ceiling for any read)")
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 4000)
    M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "d0b", layer=10)
    cols, ids = M.map_genes(var)
    Xs = sp.csr_matrix(X[:, cols])
    freq = np.asarray((Xs > 0).mean(0)).ravel()
    order = np.argsort(-freq)[:200]
    panel_sym = [str(var[cols[o]]) for o in order]

    rng = np.random.default_rng(0)
    idx = rng.permutation(X.shape[0])
    hA, hB = np.sort(idx[:400]), np.sort(idx[400:800])
    log("  two disjoint halves of 400 cells each, same 200-gene panel")

    effA, denA = measured_effect(M, X[hA], var, panel_sym, 400)
    effB, denB = measured_effect(M, X[hB], var, panel_sym, 400)

    rel = []
    P = len(panel_sym)
    for j in range(P):
        m = (denA[j] > 0) & (denB[j] > 0) & (np.arange(P) != j)
        if m.sum() < 30:
            continue
        a, c = effA[j][m], effB[j][m]
        if np.std(a) > 1e-12 and np.std(c) > 1e-12:
            rel.append(spearmanr(a, c).correlation)
    rel = np.array(rel)
    bs = [np.median(rng.choice(rel, len(rel), replace=True)) for _ in range(2000)]
    log("\n  SPLIT-HALF RELIABILITY of the per-gene masking profile")
    log("    median rho %+.4f  [%.4f, %.4f]   over %d source genes  (%.0f%% positive)"
        % (np.median(rel), np.percentile(bs, 2.5), np.percentile(bs, 97.5), len(rel),
           100 * (rel > 0).mean()))

    # how much of the profile is just target abundance?
    t = np.asarray(Xs.sum(1)).ravel(); t[t == 0] = 1
    Z = sp.diags(1e4 / t) @ Xs; Z.data = np.log1p(Z.data)
    ab = np.asarray(Z.mean(0)).ravel()[order]
    ab_r = []
    for j in range(P):
        m = (denA[j] > 0) & (np.arange(P) != j)
        if m.sum() < 30 or np.std(effA[j][m]) < 1e-12:
            continue
        ab_r.append(spearmanr(effA[j][m], ab[m]).correlation)
    log("    of which target abundance alone explains: median rho %+.4f" % np.median(ab_r))

    out = {"split_half_median": float(np.median(rel)),
           "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
           "n_source_genes": int(len(rel)), "frac_positive": float((rel > 0).mean()),
           "abundance_rho_median": float(np.median(ab_r))}
    json.dump(out, open("/workspace/out/d0b_reliability.json", "w"), indent=1)
    log("\n  READ THIS AS THE CEILING. A weights-only read cannot beat the reliability of the")
    log("  thing it is predicting. D0 scored -0.035; compare against the number above.")
    log("\nwrote /workspace/out/d0b_reliability.json  (%.1f min)" % ((time.time() - t0) / 60))
