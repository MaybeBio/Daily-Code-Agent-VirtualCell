"""T3 -- does the weights-only read carry LEARNED content, or just parameter statistics?

Why this is the next thing to run. The project's existing gauge result is the paper's claim 2: the
read does not change when you alter the model's normalisers (eigenvector subspace overlap 0.994 for
the LayerNorm scale, >=0.9998 for the attention row sum, while the attention output itself moves
82%). Invariance sounds like a virtue. But 25_attn_gauge_robustness.json also shows overlap with
the weights-only reference is 0.8330 for the TRUE gauge and 0.8332 for a SHUFFLED one -- a
meaningless gauge gives the same answer. Invariance is only evidence if the read is also SENSITIVE
to things it should be sensitive to.

So: compare the read across models that differ in what they learned.

  trained vs trained      three checkpoints (314M, 52M@1M, 52M@3M) trained on different amounts of
                          data. If the read is a property of the learned function they should agree.
  trained vs random       the same architectures with random weights. This is the number that
                          decides everything: if a trained read agrees with a random read as much
                          as two trained reads agree with each other, the read carries no learned
                          content and the invariance results are vacuous.
  random vs random        two different random seeds -- the floor for "agreement by architecture
                          alone".

COMPARING ACROSS WIDTHS. The checkpoints are width 1024 and 512, so their weight matrices are not
comparable directly. The gene-by-gene influence matrix IS comparable, because it is indexed by
genes rather than by hidden dimensions. Every model is read on the same gene panel, and the
matrices are compared in gene space.

No forward passes anywhere in this script. That is the point.
"""
import itertools, json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
from d0_faithfulness import weights_only_influence
DEV = "cuda"
G1 = "/workspace/gen1"


def log(*a):
    print(*a, flush=True)


def compare(A, B, k=20):
    """Two gene-by-gene reads: rank agreement over pairs, and top-eigenvector subspace overlap."""
    from scipy.stats import spearmanr
    iu = np.triu_indices(A.shape[0], 1)
    rho = spearmanr(A[iu], B[iu]).correlation
    # symmetric parts, so the eigenvectors are well defined and live in gene space
    As, Bs = (A + A.T) / 2, (B + B.T) / 2
    ea = np.linalg.eigh(As)[1][:, -k:]
    eb = np.linalg.eigh(Bs)[1][:, -k:]
    # mean squared canonical correlation = normalised subspace overlap
    ov = float((np.linalg.svd(ea.T @ eb, compute_uv=False) ** 2).sum() / k)
    return float(rho), ov


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 98)
    log("T3 -- is the weights-only read a property of the LEARNED function?")
    log("=" * 98)
    X, y, b, var = load("/workspace/data/immune.h5ad", 3000)

    CKPTS = [("314M", G1 + "/scratch_bilinear_314M.pt"),
             ("52M@1M", G1 + "/scratch_bilinear_1M.pt"),
             ("52M@3M", G1 + "/scratch_bilinear_3M.pt")]

    # one shared gene panel, chosen once, used for every model
    M0 = E.Scratch(CKPTS[0][1], "tmp", layer=10)
    cols, ids = M0.map_genes(var)
    Xs = sp.csr_matrix(X[:, cols])
    freq = np.asarray((Xs > 0).mean(0)).ravel()
    order = np.argsort(-freq)[:200]
    panel_sym = [str(var[cols[o]]) for o in order]
    del M0
    torch.cuda.empty_cache()
    log("  shared panel of %d genes, read from weights only (no forward passes)" % len(panel_sym))

    reads = {}
    for nm, ck in CKPTS:
        for rand, suffix in ((False, ""), (True, "_RANDOM")):
            M = E.Scratch(ck, nm + suffix, layer=10, random_init=rand)
            c2, i2 = M.map_genes(var)
            s2v = {str(var[c]): int(i) for c, i in zip(c2, i2)}
            pid = [s2v[s] for s in panel_sym if s in s2v]
            reads[nm + suffix] = weights_only_influence(M, pid, int(round(M.N_BINS / 2)))
            del M
            torch.cuda.empty_cache()
    # a second random seed of the largest model, for the random-vs-random floor
    torch.manual_seed(1234)
    M = E.Scratch(CKPTS[0][1], "314M_RANDOM2", layer=10, random_init=True)
    c2, i2 = M.map_genes(var)
    s2v = {str(var[c]): int(i) for c, i in zip(c2, i2)}
    reads["314M_RANDOM2"] = weights_only_influence(M, [s2v[s] for s in panel_sym if s in s2v],
                                                   int(round(M.N_BINS / 2)))
    del M
    torch.cuda.empty_cache()

    log("\n  %-34s %12s %14s" % ("pair", "rank rho", "subspace ov"))
    log("  " + "-" * 62)
    out = {}
    groups = {"trained vs trained": [], "trained vs random": [], "random vs random": []}
    for a, b_ in itertools.combinations(sorted(reads), 2):
        ra, rb = "RANDOM" in a, "RANDOM" in b_
        g = "random vs random" if (ra and rb) else ("trained vs trained" if not (ra or rb)
                                                    else "trained vs random")
        rho, ov = compare(reads[a], reads[b_])
        out["%s|%s" % (a, b_)] = {"rho": rho, "overlap": ov, "group": g}
        groups[g].append((rho, ov))
        log("  %-34s %12.4f %14.4f" % ("%s  vs  %s" % (a, b_), rho, ov))

    log("\n  GROUP MEDIANS")
    summ = {}
    for g, vals in groups.items():
        if not vals:
            continue
        r = np.median([v[0] for v in vals]); o = np.median([v[1] for v in vals])
        summ[g] = {"rho": float(r), "overlap": float(o), "n": len(vals)}
        log("    %-22s rank rho %+.4f   subspace overlap %.4f   (%d pairs)" % (g, r, o, len(vals)))

    tt = summ.get("trained vs trained", {}); tr = summ.get("trained vs random", {})
    if tt and tr:
        log("\n  VERDICT")
        if tt["overlap"] > tr["overlap"] + 0.05:
            log("    trained checkpoints agree with each other MORE than with random weights")
            log("    (%.4f vs %.4f) -- the read carries learned content." % (tt["overlap"], tr["overlap"]))
        else:
            log("    trained-trained (%.4f) is NOT clearly above trained-random (%.4f)."
                % (tt["overlap"], tr["overlap"]))
            log("    The read is dominated by architecture, not by what was learned.")
            log("    That makes the existing gauge-invariance results vacuous as evidence.")
    json.dump({"pairs": out, "summary": summ}, open("/workspace/out/t3_gauge.json", "w"), indent=1)
    log("\nwrote /workspace/out/t3_gauge.json  (%.1f min)" % ((time.time() - t0) / 60))
