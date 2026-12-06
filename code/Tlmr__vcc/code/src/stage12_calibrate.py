"""
Stage 12 -- calibrate the predicted amplitude back into log2FC units.

The first submission scored `mse` at exactly the reference baseline because the
predicted cells differ from their controls by a mean |log2 ratio| of 0.035.
That is faithful to the model and wrong for the task: the c=5 centred target
maximises discrimination BY shrinking amplitude, and nothing ever mapped it
back.

The shrinkage is analytic to first order. With Y_c5 = log2(x+5) centred and
L = log2((x+eps)/(x_ctrl+eps)) the true fold change,

    dY_c5/dL  ~=  x / (x + 5)

so the inverse factor is (m+5)/m at control mean m -- 1.5x for a gene at 10
CP10k and 18x for one at 0.3. Applying that analytically would re-inflate
exactly the noise c=5 was suppressing, so the factor is FITTED instead, per
expression bin, by regressing the measured log2FC on the prediction through the
origin. A fitted slope is automatically shrunk where the prediction is noisy,
which is the whole point.

Fitted on K562 out-of-fold predictions, applied using the target context's own
control means. Saves the curve and reports what it does to MAE in log2FC units.

Run: python -m src.stage12_calibrate --k 100
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.stage1j import build_target

PROC = Path("data/proc")
REPORTS = Path("reports")
LINE = "K562_essential"
EPS = 0.1
N_BINS = 24


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=100)
    args = ap.parse_args()

    z = np.load(PROC / f"{LINE}_stage5_pred_k{args.k}_all.npz", allow_pickle=True)
    perts_pred = z["perts"].astype(str)
    P = (z["W_pred"] @ z["H"]).astype(np.float64)
    Y = z["Y"].astype(np.float64)
    big, small = z["norm_pred"].astype(np.float64), z["norm_small"].astype(np.float64)
    ly = np.log(np.linalg.norm(Y, axis=1))
    bz = (big - big.mean()) / big.std()
    sz = (small - small.mean()) / small.std()
    P = P / np.linalg.norm(P, axis=1, keepdims=True) * np.exp(((bz + sz) / 2) * ly.std() + ly.mean())[:, None]

    # the same perturbations, as true log2 fold changes with a small pseudocount
    strata = np.load(PROC / f"{LINE}_strata_0b1.npz", allow_pickle=True)
    all_perts = strata["pert_names"].astype(str)
    L_all = build_target(LINE, "lfc0.1")
    rows = np.array([list(all_perts).index(p) for p in perts_pred])
    L = L_all[rows].astype(np.float64)

    # control mean per gene, the variable the shrinkage depends on
    c = np.load(PROC / f"{LINE}_halfsplit_sums.npz")
    expressed = strata["expressed"]
    ntc = c["ntc_sum"].astype(np.float64).sum(1) / np.maximum(c["ntc_n"].sum(1), 1)[:, None]
    ok_b = c["ntc_n"].sum(1) > 0
    ctrl_mean = ntc[ok_b].mean(0)[expressed]

    edges = np.quantile(np.log10(ctrl_mean + 1e-3), np.linspace(0, 1, N_BINS + 1))
    edges[0], edges[-1] = -np.inf, np.inf
    bin_id = np.clip(np.digitize(np.log10(ctrl_mean + 1e-3), edges[1:-1]), 0, N_BINS - 1)

    rows_out = []
    slopes = np.ones(N_BINS)
    for b in range(N_BINS):
        g = bin_id == b
        p, l = P[:, g].ravel(), L[:, g].ravel()
        denom = float((p * p).sum())
        s = float((p * l).sum() / denom) if denom > 1e-12 else 1.0
        slopes[b] = s
        m = float(np.median(ctrl_mean[g]))
        rows_out.append({"bin": b, "n_genes": int(g.sum()), "median_ctrl_cp10k": round(m, 4),
                         "analytic_factor": round((m + 5) / max(m, 1e-6), 2),
                         "fitted_slope": round(s, 3),
                         "true_lfc_rms": round(float(np.sqrt((l ** 2).mean())), 4),
                         "pred_rms": round(float(np.sqrt((p ** 2).mean())), 4)})
    df = pd.DataFrame(rows_out)
    print(df.to_string(index=False))

    Pc = P * slopes[bin_id][None, :]
    def mae(A):
        return float(np.abs(A - L).mean())
    summary = {
        "k": args.k, "n_bins": N_BINS,
        "mae_uncalibrated": round(mae(P), 5),
        "mae_calibrated": round(mae(Pc), 5),
        "mae_zero_prediction": round(mae(np.zeros_like(P)), 5),
        "pred_rms_before": round(float(np.sqrt((P ** 2).mean())), 4),
        "pred_rms_after": round(float(np.sqrt((Pc ** 2).mean())), 4),
        "true_rms": round(float(np.sqrt((L ** 2).mean())), 4),
        "corr_before": round(float(np.corrcoef(P.ravel(), L.ravel())[0, 1]), 4),
        "corr_after": round(float(np.corrcoef(Pc.ravel(), L.ravel())[0, 1]), 4),
    }
    print(json.dumps(summary, indent=1))
    np.savez(PROC / f"{LINE}_amplitude_calibration_k{args.k}.npz",
             edges=edges, slopes=slopes, n_bins=N_BINS)
    df.to_csv(REPORTS / f"stage12_calibration_k{args.k}.csv", index=False)
    with open(REPORTS / f"stage12_calibration_k{args.k}.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    print(f"wrote data/proc/{LINE}_amplitude_calibration_k{args.k}.npz")


if __name__ == "__main__":
    main()
