"""Build analysis-derived tables and JSON for revision-2 documents."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
TABLES = BASE / "tables"
TABLES.mkdir(exist_ok=True)
METRICS = ["bio_primary", "ARI", "NMI", "donor_transfer_balanced_accuracy", "rare_recall",
           "iLISI", "shared_sample_probe", "shared_cancer_probe", "cancer_cancer_probe",
           "sample_sample_probe", "within_sample_logfc_pearson", "Overall_score"]


def add_primary(frame):
    out = frame.copy()
    out["bio_primary"] = (out["ARI"] + out["NMI"]) / 2
    return out


def mean_sd(frame, group="method"):
    metrics = [x for x in METRICS if x in frame]
    mean = frame.groupby(group)[metrics].mean().add_suffix("_mean")
    sd = frame.groupby(group)[metrics].std().add_suffix("_SD")
    return pd.concat([mean, sd], axis=1).reset_index()


def joint_frame(cohort, mode):
    rows = []
    for seed in range(5):
        root = BASE / "real" / cohort / f"{mode}_locked" / f"seed_{seed}"
        frame = pd.read_csv(root / f"metrics_{mode}_shared_cancer.csv")
        frame["seed"] = seed
        rows.append(frame)
    return add_primary(pd.concat(rows, ignore_index=True))


def finite_record(series):
    return {k: (None if not np.isfinite(v) else float(v)) for k, v in series.items()}


def main():
    output = {"locked_models": json.loads((BASE / "real" / "validation" / "development" /
                                            "locked_models.json").read_text()),
              "count_integrity": json.loads((BASE / "real" / "count_integrity.json").read_text()),
              "real": {}, "simulation": {}, "spatial": {}}
    real_tables = []
    for cohort in ["validation", "discovery"]:
        output["real"][cohort] = {}
        for mode in ["grouped", "transductive"]:
            shared = add_primary(pd.concat([
                pd.read_csv(BASE / "real" / cohort / f"final_hd_{mode}_raw.csv"),
                pd.read_csv(BASE / "real" / cohort / f"final_scvi_{mode}_raw.csv")],
                ignore_index=True).drop_duplicates(["method", "seed"], keep="last"))
            joint = joint_frame(cohort, mode)
            joint.to_csv(BASE / "real" / cohort / f"final_hd_{mode}_shared_cancer_raw.csv", index=False)
            shared_summary = mean_sd(shared)
            joint_summary = mean_sd(joint)
            shared_summary.insert(0, "embedding", "shared_only" if cohort else "")
            shared_summary["embedding"] = np.where(shared_summary["method"] == "hd", "shared_only", "not_applicable")
            joint_summary.insert(0, "embedding", "shared_plus_cancer")
            combined = pd.concat([shared_summary, joint_summary], ignore_index=True)
            combined.insert(0, "mode", mode); combined.insert(0, "cohort", cohort)
            real_tables.append(combined)
            output["real"][cohort][mode] = {
                "shared": {r["method"]: finite_record(r.drop("method")) for _, r in mean_sd(shared).iterrows()},
                "joint": {r["method"]: finite_record(r.drop("method")) for _, r in mean_sd(joint).iterrows()},
            }
    pd.concat(real_tables, ignore_index=True).to_csv(TABLES / "real_five_seed_summary.csv", index=False)

    sim = pd.read_csv(BASE / "results" / "final_true_rare_ablation_raw.csv")
    sim_metrics = ["ARI_broad", "NMI_broad", "rare_recall", "rare_isolated_f1", "rare_AUROC",
                   "rare_average_precision", "shared_sample_probe", "shared_cancer_probe",
                   "cancer_cancer_probe", "sample_sample_probe", "sample_cancer_probe",
                   "logfc_pearson", "iLISI", "Overall_score"]
    sim_summary = pd.concat([sim.groupby("variant")[sim_metrics].mean().add_suffix("_mean"),
                             sim.groupby("variant")[sim_metrics].std().add_suffix("_SD")], axis=1).reset_index()
    sim_summary.to_csv(TABLES / "simulation_true_rare_ablation_summary.csv", index=False)
    output["simulation"]["ablation"] = {
        r["variant"]: finite_record(r.drop("variant")) for _, r in sim_summary.iterrows()}
    matrix = pd.read_csv(BASE / "results" / "simulation_matrix_raw.csv")
    output["simulation"]["matrix_jobs"] = int(matrix["job_name"].nunique())
    output["simulation"]["matrix_rows"] = len(matrix)

    for family in ["hd", "scvi"]:
        frame = pd.read_csv(BASE / "spatial" / "leave_one_out" / family / "metrics_leave_one_out.csv")
        output["spatial"][family] = finite_record(frame[[
            "cross_slide_balanced_accuracy", "target_ASW_label", "spatial_coherence",
            "macro_class_recall"]].mean())
    moran = pd.read_csv(BASE / "spatial" / "leave_one_out" / "hd" / "corrected_morans_i.csv")
    output["spatial"]["moran"] = {"rows": len(moran), "programs": sorted(moran["program"].unique()),
                                  "BH_significant": int((moran["corrected_BH_q"] < 0.05).sum()),
                                  "raw_mean": float(moran["raw_Morans_I"].mean()),
                                  "corrected_mean": float(moran["corrected_Morans_I"].mean())}

    for cohort in ["validation", "discovery"]:
        base = pd.read_csv(BASE / "real" / cohort / "baselines" / "metrics_transductive.csv")
        base.to_csv(TABLES / f"{cohort}_eight_method_baselines.csv", index=False)
    (BASE / "results_summary.json").write_text(json.dumps(output, indent=2, allow_nan=False))
    print(f"WROTE {BASE / 'results_summary.json'}")


if __name__ == "__main__":
    main()
