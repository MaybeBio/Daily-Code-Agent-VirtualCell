"""
Stage 1 diagnostics -- is the failure in J, or in the formulation?

The Stage 1 fit scores at chance on held-out perturbations (reports/gates.md).
Three things could produce that, and they have different consequences:

  A. the estimator is wrong        -> in-sample recovery would also be poor
  B. held-out perturbations are not predictable from other perturbations at all
     at this signal level          -> an ORACLE neighbour would also fail, and
                                      no method of this shape can work
  C. the estimator is right and the problem is learnable, but J is the wrong
     model for it                  -> oracle works, in-sample works, held-out
                                      does not

Measured here, on the same matrix Stage 1 uses:
  - in-sample fit quality for both estimators (all columns used for fitting)
  - the oracle neighbour ceiling: predict a held-out profile with the mean of
    its true nearest neighbours in the measured space, chosen with knowledge of
    the answer. Nothing that predicts by analogy can beat this.
  - how much of every profile is one shared component (correlation with the
    global mean profile), which is what the mean-profile baseline exploits.

Run: python -m src.stage1j_diag --line K562_essential
"""
import argparse
import json

import numpy as np
import pandas as pd

from src.stage1j import (CURATED_ALL, CURATED_SIGNED, LAM_GRID, REPORTS, SCREEN_K,
                         STRATUM_KEY, col_corr, load_R, load_support, mra_dense,
                         mra_support, pdisc, predict_R, screen_support, stabilise)


def oracle_knn(R: np.ndarray, cols: np.ndarray, k: int) -> np.ndarray:
    """Predict column c with the mean of its k most-correlated OTHER columns.

    The neighbours are chosen using the true held-out profile, so this is an
    upper bound, not a method.
    """
    Z = R - R.mean(0, keepdims=True)
    Z /= (np.linalg.norm(Z, axis=0, keepdims=True) + 1e-12)
    C = Z.T @ Z
    np.fill_diagonal(C, -np.inf)
    out = np.zeros_like(R)
    for c in cols:
        nb = np.argpartition(-C[c], k)[:k]
        out[:, c] = R[:, nb].mean(1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="K562_essential")
    ap.add_argument("--stratum", default="unstratified", choices=list(STRATUM_KEY))
    ap.add_argument("--gene-scale", default="floor", choices=["floor", "none"])
    args = ap.parse_args()

    R, target, w, s_gene, genes, meta = load_R(args.line, args.stratum, args.gene_scale)
    n, m = R.shape
    cols = np.arange(m)
    Rs = R / s_gene[:, None]
    print(f"[{args.line}/{args.stratum}] {n} genes x {m} perturbations, "
          f"gene scaling: {args.gene_scale}")

    rows = []

    # --- B: is the problem learnable by analogy at all? ---------------------
    mean_prof = np.repeat(R.mean(1)[:, None], n, axis=1)
    rows.append({"what": "mean profile (baseline)", "col_corr": col_corr(mean_prof, R, cols, target),
                 "pdisc": pdisc(mean_prof, R, cols, target)})
    for k in (1, 5, 20):
        P = oracle_knn(R, cols, k)
        rows.append({"what": f"ORACLE {k}-NN ceiling", "col_corr": col_corr(P, R, cols, target),
                     "pdisc": pdisc(P, R, cols, target)})

    # how much of a profile is the one shared component
    z = R - R.mean(0, keepdims=True)
    z /= (np.linalg.norm(z, axis=0, keepdims=True) + 1e-12)
    g = R.mean(1) - R.mean()
    g /= np.linalg.norm(g) + 1e-12
    shared = z.T @ g
    u, sv, _ = np.linalg.svd(R - R.mean(1, keepdims=True), full_matrices=False)
    var = sv ** 2 / (sv ** 2).sum()

    # --- A: does the estimator work in sample? ------------------------------
    supports = {"curated signed": load_support(genes, CURATED_SIGNED)[0],
                "curated + complexes": load_support(genes, CURATED_ALL)[0],
                f"screened k={SCREEN_K}": screen_support(Rs, SCREEN_K)}
    for lam in (1e-2, 1.0):
        fits = [("dense", mra_dense(Rs, target, w, lam))]
        fits += [(f"{nm}", mra_support(Rs, target, w, lam, S)) for nm, S in supports.items()]
        for nm, J in fits:
            J, lam_max, shift = stabilise(J)
            R_hat = s_gene[:, None] * predict_R(J)
            rows.append({"what": f"IN-SAMPLE {nm} (lam={lam})",
                         "col_corr": col_corr(R_hat, R, cols, target),
                         "pdisc": pdisc(R_hat, R, cols, target),
                         "eig_max": lam_max, "shift": shift})

    df = pd.DataFrame(rows)
    print(df.to_string(index=False))
    print(f"\nprofile overlap with the single shared component: median r = {np.median(shared):.3f}, "
          f"IQR [{np.quantile(shared, .25):.3f}, {np.quantile(shared, .75):.3f}]")
    print(f"first singular direction carries {var[0]:.1%} of the variance, "
          f"top 10 carry {var[:10].sum():.1%}, top 50 {var[:50].sum():.1%}")

    out = {"line": args.line, "stratum": args.stratum, "gene_scale": args.gene_scale,
           "n_genes": n, "n_perturbations": m, "rows": df.to_dict("records"),
           "shared_component_median_r": float(np.median(shared)),
           "variance_first_component": float(var[0]),
           "variance_top10": float(var[:10].sum()), "variance_top50": float(var[:50].sum())}
    tag = f"{args.line}_{args.stratum.replace('/', '-').replace(' ', '')}_{args.gene_scale}"
    df.to_csv(REPORTS / f"stage1j_diag_{tag}.csv", index=False, float_format="%.4f")
    with open(REPORTS / f"stage1j_diag_{tag}.json", "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    print(f"wrote reports/stage1j_diag_{tag}.csv/json")


if __name__ == "__main__":
    main()
