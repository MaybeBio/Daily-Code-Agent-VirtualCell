"""
Stage 8 -- what is left after direction: magnitude, and per-gene calibration.

Stage 7 showed the scored metric (L1) charges for magnitude, that ridge
shrinkage leaves predicted profiles at a third of the true norm, and that
predicting log||Y|| as an extra ridge target recovers about two thirds of what
that costs. Two questions follow, both cheap and both answerable with what is
already on disk:

  1. WHAT predicts the norm? The coefficient ablation said gene-set membership
     carries everything and the scalars nothing -- but that was for direction.
     Magnitude is a different target and "how essential is this gene" is
     exactly the kind of thing the scalars (control expression, cells
     recovered) might carry. Same feature blocks, norm as the target.

  2. Is one global scale enough? The ridge does not shrink every gene equally,
     so a single multiplier per profile leaves a per-gene bias. A one-parameter
     rescaling per gene, estimated leave-one-out over perturbations so it
     cannot see the profile it corrects, tests that.

Run: python -m src.stage8_magnitude
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.rrr_perturb import WeightedRRR, row_weights
from src.stage5 import LAMS, line_features, line_setup, shared_blocks
from src.stage7_geometry import pdisc_geom

PROC = Path("data/proc")
REPORTS = Path("reports")
SEED = 0
LINES = ["K562_essential", "RPE1"]
BLOCKS = ("all", "curated", "scalar", "network", "depmap", "scalar+depmap")


def loo_gene_scale(P: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """Per-gene multiplier a_j fitted on every perturbation but the one it is
    applied to. Closed form: a_j = (S_j - p_ij y_ij) / (Q_j - p_ij^2)."""
    S = (P * Y).sum(0)
    Q = (P * P).sum(0)
    num = S[None, :] - P * Y
    den = Q[None, :] - P * P
    a = np.where(den > 1e-12, num / np.maximum(den, 1e-12), 1.0)
    return np.clip(a, 0.0, 20.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=10)
    ap.add_argument("--folds", type=int, default=5)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    rows, cal_rows = [], []

    setups = {ln: line_setup(ln, args.k) for ln in LINES}
    union = np.array(sorted(set().union(*[set(setups[l]["perts"]) for l in LINES])))

    # ---- 1. what predicts the norm? ---------------------------------------
    for only in BLOCKS:
        shared_X, names, deg = shared_blocks(union, only)
        gene_pos = {g: i for i, g in enumerate(union)}
        X = {ln: line_features(shared_X, gene_pos, setups[ln]["perts"],
                               setups[ln]["expr"], setups[ln]["n_cells"]) for ln in LINES}
        for ln in LINES:
            s = setups[ln]
            y = np.log(np.linalg.norm(s["Y"], axis=1) + 1e-12)
            w = row_weights(s["n_cells"])
            pred = np.zeros_like(y)
            for f in np.array_split(rng.permutation(len(y)), args.folds):
                tr = np.setdiff1d(np.arange(len(y)), f)
                m = WeightedRRR(lam=LAMS[0]).fit(X[ln][tr], y[tr, None], w=w[tr])
                lam = LAMS[int(np.argmin([m.loo_mse(l) for l in LAMS]))]
                d = m.s_ / (m.s_ ** 2 + lam)
                m.W_ = (m.Vt_.T * d) @ (m.U_.T @ m.Yw_)
                pred[f] = m.predict(X[ln][f]).ravel()
            r = float(np.corrcoef(pred, y)[0, 1])
            rows.append({"features": only, "line": ln, "setting": "within-line",
                         "log_norm_r": round(r, 4), "n_features": int(X[ln].shape[1])})
            print(f"  norm | {only:8s} {ln:15s} within-line r = {r:.3f}")
        # cross-line, genes never trained on
        a, b = LINES
        shared = np.array(sorted(set(setups[a]["perts"]) & set(setups[b]["perts"])))
        ia = np.array([list(setups[a]["perts"]).index(p) for p in shared])
        ib = np.array([list(setups[b]["perts"]).index(p) for p in shared])
        ya = np.log(np.linalg.norm(setups[a]["Y"], axis=1) + 1e-12)
        yb = np.log(np.linalg.norm(setups[b]["Y"][ib], axis=1) + 1e-12)
        tr = np.setdiff1d(np.arange(len(ya)), ia)
        w = row_weights(setups[a]["n_cells"])
        m = WeightedRRR(lam=LAMS[0]).fit(X[a][tr], ya[tr, None], w=w[tr])
        lam = LAMS[int(np.argmin([m.loo_mse(l) for l in LAMS]))]
        d = m.s_ / (m.s_ ** 2 + lam)
        m.W_ = (m.Vt_.T * d) @ (m.U_.T @ m.Yw_)
        r = float(np.corrcoef(m.predict(X[b][ib]).ravel(), yb)[0, 1])
        rows.append({"features": only, "line": f"{a} -> {b}", "setting": "cross-line",
                     "log_norm_r": round(r, 4), "n_features": int(X[a].shape[1])})
        print(f"  norm | {only:8s} cross-line      r = {r:.3f}")

    # ---- 2. does a per-gene rescaling help on top? ------------------------
    for tag, f in [("K562 within-line", "K562_essential_stage5_pred_k{k}_all.npz"),
                   ("RPE1 within-line", "RPE1_stage5_pred_k{k}_all.npz"),
                   ("cross-line", "crossline_stage5_pred_k{k}_all.npz")]:
        path = PROC / f.format(k=args.k)
        if not path.exists():
            continue
        z = np.load(path, allow_pickle=True)
        P0 = (z["W_pred"] @ z["H"]).astype(np.float64)
        Y = z["Y"].astype(np.float64)
        nP = np.linalg.norm(P0, axis=1, keepdims=True)
        npred = np.exp(z["norm_pred"].astype(np.float64))[:, None]
        variants = {
            "as predicted": P0,
            "profile magnitude": P0 / nP * npred,
            "per-gene scale (LOO)": P0 * loo_gene_scale(P0, Y),
            "per-gene scale + profile magnitude":
                (P0 * loo_gene_scale(P0, Y)) / np.linalg.norm(
                    P0 * loo_gene_scale(P0, Y), axis=1, keepdims=True) * npred,
        }
        for name, M in variants.items():
            r = {"case": tag, "scaling": name}
            for g in ("l1", "l2", "z-cosine"):
                r[g] = round(pdisc_geom(M, Y, g)["pdisc"], 4)
            cal_rows.append(r)
            print(f"  cal | {tag:17s} {name:35s} "
                  + "  ".join(f"{g}={r[g]:.4f}" for g in ("l1", "l2", "z-cosine")))

    df, cal = pd.DataFrame(rows), pd.DataFrame(cal_rows)
    print("\n" + df.pivot_table(index=["line", "setting"], columns="features",
                                values="log_norm_r").round(3).to_string())
    print("\n" + cal.to_string(index=False))
    df.to_csv(REPORTS / "stage8_norm_features.csv", index=False)
    cal.to_csv(REPORTS / "stage8_calibration.csv", index=False)
    with open(REPORTS / "stage8_magnitude.json", "w") as fh:
        json.dump({"norm_features": rows, "calibration": cal_rows}, fh, indent=1, default=str)
    print("wrote reports/stage8_norm_features.csv, stage8_calibration.csv, stage8_magnitude.json")


if __name__ == "__main__":
    main()
