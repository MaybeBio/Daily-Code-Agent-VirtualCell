"""Summarize three-seed ablations with a genuine ~2% rare expression state."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
METRICS = ["ARI_broad", "NMI_broad", "rare_recall", "rare_isolated_f1", "rare_ASW",
           "rare_AUROC", "rare_average_precision", "shared_sample_probe", "shared_cancer_probe",
           "cancer_cancer_probe", "sample_sample_probe", "cancer_sample_probe", "sample_cancer_probe",
           "logfc_pearson", "logfc_rmse", "iLISI", "Overall_score"]


def finite(value):
    return float(value) if np.isfinite(value) else None


def main():
    frames = []
    for seed in [7, 11, 23]:
        path = BASE / "results" / f"final_true_rare_ablation_seed_{seed}" / "metrics.csv"
        frame = pd.read_csv(path)
        frame["seed"] = seed
        a = ad.read_h5ad(path.parent / "simulated.h5ad", backed="r")
        rare = a.obs["State"].astype(str) == "Rare"
        frame["rare_n"] = int(rare.sum())
        frame["rare_prevalence"] = float(rare.mean())
        frames.append(frame)
    raw = pd.concat(frames, ignore_index=True)
    raw.to_csv(BASE / "results" / "final_true_rare_ablation_raw.csv", index=False)
    mean = raw.groupby("variant")[METRICS].mean().add_suffix("_mean")
    sd = raw.groupby("variant")[METRICS].std().add_suffix("_SD")
    summary = pd.concat([mean, sd], axis=1)
    summary.to_csv(BASE / "results" / "final_true_rare_ablation_summary.csv")
    full = raw[raw["variant"] == "full"].set_index("seed")
    deltas = []
    for variant in sorted(raw["variant"].unique()):
        if variant in ["full", "matched_scVI"]:
            continue
        other = raw[raw["variant"] == variant].set_index("seed")
        row = {"variant": variant}
        for metric in METRICS:
            row[f"delta_{metric}"] = float((other[metric] - full[metric]).mean())
        deltas.append(row)
    pd.DataFrame(deltas).to_csv(BASE / "results" / "final_true_rare_ablation_paired_deltas.csv", index=False)
    full_mean = full[METRICS].mean()
    scvi_mean = raw[raw["variant"] == "matched_scVI"].set_index("seed")[METRICS].mean()
    findings = {
        "n_seeds": 3, "seeds": [7, 11, 23], "inferential_tests": "none; three paired descriptive seeds",
        "full_vs_matched_scVI_mean_difference": {m: finite(full_mean[m] - scvi_mean[m]) for m in METRICS},
        "full_mean": {m: finite(full_mean[m]) for m in METRICS},
        "matched_scVI_mean": {m: finite(scvi_mean[m]) for m in METRICS},
        "shuffle_mean": {m: finite(v) for m, v in raw[raw["variant"] == "shuffle"][METRICS].mean().items()},
        "caution": "Rare-state and leakage outcomes must be reported even when unfavorable; no comprehensive-superiority claim is authorized by this table.",
    }
    (BASE / "results" / "final_true_rare_ablation_findings.json").write_text(json.dumps(findings, indent=2, default=float))
    print(json.dumps(findings, indent=2, default=float))


if __name__ == "__main__":
    main()
