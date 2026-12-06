"""
Stage 14 -- the within-line numbers with the basis held out too.

Every within-line Stage 5/9 number was produced with the NMF basis H fitted on
ALL perturbations of the line, and only the ridge cross-validated. The held-out
perturbation's own profile therefore helped shape the basis it was later
expanded with. That cannot touch the cross-line numbers (RPE1 was never in the
basis) or the submissions, but it can flatter the within-line ones, and they
were quoted against STATE. This refits H inside each fold and reports the gap.

Run: python -m src.stage14_honest_cv --k 100
"""
import argparse
import json
from pathlib import Path

import numpy as np

from src.features.essentiality import gene_features as depmap_features
from src.rrr_perturb import row_weights
from src.stage1c import coefficients, fit_basis
from src.stage5 import line_features, line_setup, ridge_loo_fit, shared_blocks
from src.stage7_geometry import pdisc_geom

PROC = Path("data/proc")
REPORTS = Path("reports")
LINE = "K562_essential"
SEED = 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=100)
    ap.add_argument("--folds", type=int, default=5)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    s = line_setup(LINE, args.k)                 # Y, perts, expr, n_cells (H here is ignored)
    Y, perts = s["Y"], s["perts"]
    X_big, _, _ = shared_blocks(perts, "curated")
    gene_pos = {g: i for i, g in enumerate(perts)}
    X = line_features(X_big, gene_pos, perts, s["expr"], s["n_cells"])
    w = row_weights(s["n_cells"])
    folds = np.array_split(rng.permutation(len(perts)), args.folds)
    P_honest = np.zeros_like(Y)
    for f_i, te in enumerate(folds):
        tr = np.setdiff1d(np.arange(len(perts)), te)
        H, _ = fit_basis(Y[tr], args.k, "nmf")               # basis never sees the test rows
        W_tr = coefficients(Y[tr], H)
        predict, lam = ridge_loo_fit(X[tr], W_tr, w[tr])
        P_honest[te] = predict(X[te]) @ H
        print(f"  fold {f_i + 1}/{args.folds}: lambda {lam:.3g}", flush=True)
    honest = pdisc_geom(P_honest, Y, "z-cosine")["pdisc"]
    z = np.load(PROC / f"{LINE}_stage5_pred_k{args.k}_all.npz", allow_pickle=True)
    leaky = pdisc_geom((z["W_pred"] @ z["H"]).astype(np.float64), z["Y"].astype(np.float64),
                       "z-cosine")["pdisc"]
    out = {"k": args.k, "pdisc_zcosine_basis_on_all": round(float(leaky), 4),
           "pdisc_zcosine_basis_per_fold": round(float(honest), 4)}
    print(json.dumps(out, indent=1))
    with open(REPORTS / f"stage14_honest_cv_k{args.k}.json", "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
