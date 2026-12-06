"""D7 -- have we been missing a NON-MONOTONE relationship all along?

Every conclusion so far rests on Spearman correlation. Spearman only detects MONOTONE relationships:
if the weights-only read relates to the model's behaviour in a curved, U-shaped, or otherwise
non-monotone way, Spearman returns ~0 and we would have wrongly called it "no information".

That is a real hole, because the whole point of the objection is that a nonlinear thing needs a
nonlinear measure. So this re-scores the SAME data with measures that catch ANY dependence:

  distance correlation   zero if and only if the two variables are independent. Catches curved,
                         periodic, and non-monotone relationships that Spearman misses entirely.
  mutual information     estimated by binning; same property, different estimator, as a cross-check.
  nonlinear fit          gradient-boosted trees from the read to the measured effect, scored by
                         out-of-fold R^2. If a flexible learner can map one to the other, the
                         information is there whatever its shape.

All three are run against the SAME wrong-gene permutation control as before, because every one of
them is biased upward on finite samples -- distance correlation especially. The control is what
makes the number mean something.

If any of these clears its control by a clear margin while Spearman did not, then D0's conclusion is
wrong and the read does carry information in a shape we were not looking for.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
from d0_faithfulness import measured_effect, weights_only_influence
from d1_context import measured_attention_influence
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


def dcor(x, y):
    """Distance correlation. 0 iff independent -- catches any dependence, not just monotone."""
    n = len(x)
    if n < 10:
        return float("nan")
    a = np.abs(x[:, None] - x[None, :])
    b = np.abs(y[:, None] - y[None, :])
    A = a - a.mean(0) - a.mean(1)[:, None] + a.mean()
    B = b - b.mean(0) - b.mean(1)[:, None] + b.mean()
    dcov2 = (A * B).mean()
    dvx = (A * A).mean(); dvy = (B * B).mean()
    if dvx <= 0 or dvy <= 0:
        return 0.0
    return float(np.sqrt(max(dcov2, 0) / np.sqrt(dvx * dvy)))


def mutual_info(x, y, bins=12):
    from sklearn.metrics import mutual_info_score
    xb = np.digitize(x, np.quantile(x, np.linspace(0, 1, bins + 1)[1:-1]))
    yb = np.digitize(y, np.quantile(y, np.linspace(0, 1, bins + 1)[1:-1]))
    return float(mutual_info_score(xb, yb))


def nonlinear_fit(x, y, seed=0):
    """Out-of-fold R^2 from a flexible learner. Negative means worse than predicting the mean."""
    from sklearn.ensemble import HistGradientBoostingRegressor
    from sklearn.model_selection import cross_val_score
    X = x.reshape(-1, 1)
    try:
        s = cross_val_score(HistGradientBoostingRegressor(max_iter=120, random_state=seed),
                            X, y, cv=4, scoring="r2")
        return float(np.mean(s))
    except Exception:
        return float("nan")


def score_all(pred, meas, den, min_t=30):
    """Per source gene, four dependence measures between predicted and measured profiles."""
    from scipy.stats import spearmanr
    P = pred.shape[0]
    out = {k: [] for k in ("spearman", "dcor", "mi", "gbr_r2")}
    for j in range(P):
        m = (den[j] > 0) & (np.arange(P) != j)
        if m.sum() < min_t:
            continue
        a, b = pred[j][m], meas[j][m]
        if np.std(a) < 1e-12 or np.std(b) < 1e-12:
            continue
        out["spearman"].append(spearmanr(a, b).correlation)
        out["dcor"].append(dcor(a, b))
        out["mi"].append(mutual_info(a, b))
        out["gbr_r2"].append(nonlinear_fit(a, b))
    return {k: (float(np.median(v)) if v else float("nan")) for k, v in out.items()}


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 96)
    log("D7 -- re-scoring D0/D1 with measures that catch NON-MONOTONE dependence")
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 4000)
    M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "d7", layer=10)
    cols, ids = M.map_genes(var)
    Xs = sp.csr_matrix(X[:, cols])
    freq = np.asarray((Xs > 0).mean(0)).ravel()
    order = np.argsort(-freq)[:200]
    panel_sym = [str(var[cols[o]]) for o in order]
    panel_ids = [int(ids[o]) for o in order]

    meas, den = measured_effect(M, X, var, panel_sym, 200)
    reads = {"weights_only": weights_only_influence(M, panel_ids, int(round(M.N_BINS / 2)))}
    A, Aw = measured_attention_influence(M, X, var, panel_sym, 200)
    reads["attn_measured"] = A

    rng = np.random.default_rng(0)
    perm = rng.permutation(len(panel_sym))
    rep = {}
    log("\n  %-16s %-10s %10s %10s %10s %10s"
        % ("read", "", "spearman", "dist corr", "mut info", "GBR R2"))
    for nm, R in reads.items():
        real = score_all(R, meas, den)
        ctrl = score_all(R[perm], meas, den)
        rep[nm] = {"real": real, "wrong_gene": ctrl}
        log("  %-16s %-10s %10.4f %10.4f %10.4f %10.4f"
            % (nm, "real", real["spearman"], real["dcor"], real["mi"], real["gbr_r2"]))
        log("  %-16s %-10s %10.4f %10.4f %10.4f %10.4f"
            % ("", "wrong-gene", ctrl["spearman"], ctrl["dcor"], ctrl["mi"], ctrl["gbr_r2"]))
        log("  %-16s %-10s %10.4f %10.4f %10.4f %10.4f"
            % ("", "SEPARATION", real["spearman"] - ctrl["spearman"], real["dcor"] - ctrl["dcor"],
               real["mi"] - ctrl["mi"], real["gbr_r2"] - ctrl["gbr_r2"]))
    log("\n  Every one of these is biased upward on finite samples, distance correlation most of")
    log("  all -- so only the SEPARATION row means anything. If distance correlation or the")
    log("  nonlinear fit separates where Spearman did not, D0's conclusion was wrong.")
    json.dump(rep, open("/workspace/out/d7_nonlinear.json", "w"), indent=1)
    log("\nwrote /workspace/out/d7_nonlinear.json  (%.1f min)" % ((time.time() - t0) / 60))
