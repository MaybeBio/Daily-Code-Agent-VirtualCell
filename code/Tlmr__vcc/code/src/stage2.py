"""
Stage 2 — closed-form baseline.

X = heat-kernel diffusion embedding (Stage 1) of the knocked-down gene.
Y = pseudobulk logFC (Stage 0) across expressed readout genes.
Fit src/rrr_perturb.py's weighted reduced-rank ridge, as-is.

Train/test is split by *unique target gene*, not by row: ~8% of K562
perturbations have two guide rows (P1, P2) plus a combined-guide row
(P1P2) for the same target. X is derived purely from target-gene identity,
so a row-level random split would leak the same gene's response across
train/test through its other guide -- exactly the kind of inflated,
non-zero-shot validation the plan is trying to avoid.

Run: python -m src.stage2
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from features import network_diffusion
from rrr_perturb import (WeightedRRR, col_weights, de_overlap,
                          delta_pearson, perturbation_discrimination,
                          rank_spectrum, report, row_weights, sweep_lambda)

PROC = Path("data/proc")
REPORTS = Path("reports")
SEED = 0
TEST_FRAC = 0.2


def load_k562():
    d = np.load(PROC / "K562_replogle2022.npz", allow_pickle=True)
    expressed = d["expressed_mask"]
    Y = d["Y_pert"][:, expressed]
    ntc_var = d["ntc_var"][expressed]
    return {
        "Y": Y,
        "target_gene": d["pert_target_gene"],
        "n_cells": d["n_cells"],
        "kd_efficiency": d["kd_efficiency"],
        "ntc_var": ntc_var,
        "gene_ids": d["gene_ids"][expressed],
    }


def grouped_split(target_gene: np.ndarray, test_frac: float, seed: int):
    genes = np.unique(target_gene)
    rng = np.random.default_rng(seed)
    rng.shuffle(genes)
    n_test_genes = int(round(len(genes) * test_frac))
    test_genes = set(genes[:n_test_genes])
    is_test = np.array([g in test_genes for g in target_gene])
    return ~is_test, is_test


def main():
    data = load_k562()
    tr_mask, te_mask = grouped_split(data["target_gene"], TEST_FRAC, SEED)
    print(f"perturbations: {tr_mask.sum()} train / {te_mask.sum()} test "
          f"({len(np.unique(data['target_gene'][tr_mask]))} / "
          f"{len(np.unique(data['target_gene'][te_mask]))} unique genes)")

    X_all, feat_cols = network_diffusion.build(list(data["target_gene"]))
    X_tr, X_te = X_all[tr_mask], X_all[te_mask]
    Y_tr, Y_te = data["Y"][tr_mask], data["Y"][te_mask]

    # rows with an all-zero X (target gene absent from the graph / giant
    # component) carry no signal for this feature block -- drop them from
    # fitting and scoring rather than let them silently dilute both.
    tr_nonzero = X_tr.any(axis=1)
    te_nonzero = X_te.any(axis=1)
    print(f"  dropping {(~tr_nonzero).sum()} train / {(~te_nonzero).sum()} test rows "
          f"with zero-filled X (target gene missing from diffusion graph)")
    X_tr, Y_tr = X_tr[tr_nonzero], Y_tr[tr_nonzero]
    X_te, Y_te = X_te[te_nonzero], Y_te[te_nonzero]

    w_tr = row_weights(data["n_cells"][tr_mask][tr_nonzero],
                        data["kd_efficiency"][tr_mask][tr_nonzero])
    g = col_weights(data["ntc_var"])

    # --- 1. LOO-optimal lambda ------------------------------------------
    lams, errs, lam = sweep_lambda(X_tr, Y_tr, w=w_tr)
    print(f"\nLOO-optimal lambda = {lam:.4g}  (LOO MSE {errs.min():.4f})")

    # --- 2. rank spectrum / how many response programs ------------------
    s = rank_spectrum(X_tr, Y_tr, w=w_tr, lam=lam)
    frac = np.cumsum(s ** 2) / (s ** 2).sum()
    rank90 = int(np.searchsorted(frac, 0.90)) + 1
    print(f"operator spectrum, first 20 (normalised): {(s[:20] / s[0]).round(3)}")
    print(f"rank reaching 90% of fitted energy: {rank90}")

    # --- 3. score held-out perturbations vs context-mean baseline -------
    print("\nheld-out K562 perturbations (grouped by target gene, unseen at train time):")
    lines = []

    def log(tag, P, Y):
        pdisc = perturbation_discrimination(P, Y)
        de = de_overlap(P, Y)
        r = delta_pearson(P, Y)
        print(f"  {tag:<28} pdisc={pdisc:.4f}  DE@100={de:.3f}  r={r:.3f}")
        lines.append((tag, pdisc, de, r))
        return pdisc

    log("context mean", np.tile(Y_tr.mean(0), (len(Y_te), 1)), Y_te)
    m_unw = WeightedRRR(lam, None).fit(X_tr, Y_tr)
    log("ridge, unweighted", m_unw.predict(X_te), Y_te)
    m_row = WeightedRRR(lam, None).fit(X_tr, Y_tr, w=w_tr)
    P_primary = m_row.predict(X_te)
    pdisc_primary = log("ridge, row-weighted", P_primary, Y_te)
    for K in (5, rank90, 60):
        m = WeightedRRR(lam, K).fit(X_tr, Y_tr, w=w_tr, g=g)
        log(f"WRRR K={K} (+col weights)", m.predict(X_te), Y_te)

    # "clearly below 0.5" is a judgment call at a single point estimate --
    # subsample (80% of test rows, without replacement so no row is ever
    # trivially matched to a duplicate of itself) 300 times to get a
    # confidence interval instead of trusting one number.
    rng = np.random.default_rng(SEED)
    n_te = P_primary.shape[0]
    m_sub = int(0.8 * n_te)
    boot = np.array([
        perturbation_discrimination(P_primary[idx], Y_te[idx])
        for idx in (rng.choice(n_te, m_sub, replace=False) for _ in range(300))
    ])
    lo, hi = np.percentile(boot, [2.5, 97.5])
    print(f"\nridge row-weighted pdisc 95% CI (300x subsampled 80% of test rows): "
          f"[{lo:.4f}, {hi:.4f}], mean {boot.mean():.4f}")

    gate2_pass = hi < 0.49
    gate_entry = (
        f"| Stage 2 | K562 | held-out perturbation discrimination clearly < 0.5 "
        f"(context mean is always exactly 0.5 by construction, not a target) | "
        f"ridge row-weighted pdisc={pdisc_primary:.4f}, 95% CI [{lo:.4f},{hi:.4f}], rank90={rank90} | "
        f"{'PASS' if gate2_pass else 'FAIL'} | "
        + (f"CI entirely below 0.49; estimator beats chance; proceed to Stage 3"
           if gate2_pass else
           "STOP -- CI upper bound not clearly below 0.5; the diffusion features (X, Stage 1), "
           "not the ridge estimator, are the suspect -- do not add complexity, revisit Stage 1")
        + " |\n"
    )
    REPORTS.mkdir(parents=True, exist_ok=True)
    with (REPORTS / "gates.md").open("a") as f:
        f.write(gate_entry)
    print("\n" + gate_entry)


if __name__ == "__main__":
    main()
