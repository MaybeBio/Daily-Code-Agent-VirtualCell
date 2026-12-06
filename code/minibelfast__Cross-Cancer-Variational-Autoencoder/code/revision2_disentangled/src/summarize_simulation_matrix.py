"""Aggregate confounding/regime/empirical simulation outputs with explicit identifiability labels."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
METRICS = ["ARI_broad", "NMI_broad", "rare_recall", "rare_isolated_f1", "rare_AUROC",
           "rare_average_precision", "shared_sample_probe", "shared_cancer_probe",
           "cancer_cancer_probe", "sample_sample_probe", "sample_cancer_probe",
           "logfc_pearson", "logfc_rmse", "iLISI", "Overall_score"]


def main():
    frames = []
    for phase in ["confound", "regime", "empirical"]:
        manifest = BASE / "results" / f"{phase}_job_manifest.json"
        if not manifest.exists():
            continue
        for job in json.loads(manifest.read_text()):
            path = BASE / "results" / job["run_name"] / "metrics.csv"
            if not path.exists():
                continue
            frame = pd.read_csv(path)
            frame["job_name"] = job["run_name"]
            frame["phase"] = phase
            frames.append(frame)
    if not frames:
        raise RuntimeError("No completed simulation-matrix outputs")
    raw = pd.concat(frames, ignore_index=True)
    rare_info = []
    for job_name in raw["job_name"].unique():
        a = ad.read_h5ad(BASE / "results" / job_name / "simulated.h5ad", backed="r")
        rare = a.obs["State"].astype(str) == "Rare"
        rare_info.append({"job_name": job_name, "rare_n": int(rare.sum()),
                          "rare_prevalence": float(rare.mean())})
    raw = raw.merge(pd.DataFrame(rare_info), on="job_name", how="left")
    raw["batch_biology_identifiable"] = raw["confound"] < 1.0
    raw.to_csv(BASE / "results" / "simulation_matrix_raw.csv", index=False)
    group = ["phase", "simulator", "regime", "confound", "variant"]
    mean = raw.groupby(group)[METRICS].mean().add_suffix("_mean")
    sd = raw.groupby(group)[METRICS].std().add_suffix("_SD")
    pd.concat([mean, sd], axis=1).to_csv(BASE / "results" / "simulation_matrix_summary.csv")
    caution = {
        "complete_confounding": "At confound=1, batch and cancer are not identifiable; no disentanglement claim is made.",
        "rare_state": "Rare state is an independently programmed approximately 2% subset; isolated F1, AUROC, and AP are all reported.",
        "empirical": "Empirical NB simulations use real expression margins and gene-set programs rather than the latent-linear generator.",
        "selection": "No model is declared comprehensively superior when rare, leakage, mixing, or logFC metrics disagree.",
    }
    (BASE / "results" / "simulation_matrix_interpretation.json").write_text(json.dumps(caution, indent=2))
    print(f"Rows: {len(raw)}; jobs: {raw['job_name'].nunique()}")


if __name__ == "__main__":
    main()
