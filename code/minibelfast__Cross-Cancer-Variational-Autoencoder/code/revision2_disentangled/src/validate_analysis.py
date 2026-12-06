"""Validate completeness of all revision-2 computational deliverables."""
import json
from pathlib import Path

import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
VARIANTS = {"full", "no_adv", "no_cross_adv", "no_cancer_adv", "no_retention", "no_struct",
            "no_orth", "no_hierarchy", "no_residual", "split_only", "shuffle", "matched_scVI"}


def require(condition, message, errors):
    if not condition:
        errors.append(message)


def main():
    errors = []
    for path in [BASE / "tests" / "unit_tests.json", BASE / "tests" / "real_metrics_tests.json"]:
        require(path.exists(), f"Missing test file {path}", errors)
        if path.exists():
            report = json.loads(path.read_text())
            require(all(v == "pass" for k, v in report.items() if k.endswith("pass") or
                        isinstance(v, str) and k not in ["latent_shapes"]), f"Non-pass test in {path}", errors)
    for seed in [7, 11, 23]:
        path = BASE / "results" / f"final_true_rare_ablation_seed_{seed}" / "metrics.csv"
        require(path.exists(), f"Missing final ablation seed {seed}", errors)
        if path.exists():
            require(set(pd.read_csv(path)["variant"]) == VARIANTS, f"Variant mismatch seed {seed}", errors)
    matrix = BASE / "results" / "simulation_matrix_raw.csv"
    require(matrix.exists(), "Missing simulation matrix", errors)
    if matrix.exists():
        frame = pd.read_csv(matrix)
        require(frame["job_name"].nunique() == 24, "Expected 24 matrix jobs", errors)
        require(len(frame) == 66, "Expected 66 matrix rows", errors)
    original_grid = BASE / "original_figure2_ablation4" / "all_metrics.csv"
    require(original_grid.exists(), "Missing original-style Figure 2 grid", errors)
    if original_grid.exists():
        frame = pd.read_csv(original_grid)
        require(len(frame) == 495, f"Expected 495 original-grid rows, found {len(frame)}", errors)
        require(frame["variant"].nunique() == 11, "Original grid lacks a variant", errors)
        require("scib_kBET" in frame, "Original grid lacks scIB metrics", errors)
        scib_metrics = ["scib_kBET", "scib_iLISI", "scib_cLISI", "scib_GraphConn",
                        "scib_ASW_batch", "scib_ASW_label", "scib_Overall_bio",
                        "scib_Overall_batch", "scib_Overall_score"]
        require(all(metric in frame and frame[metric].notna().all() for metric in scib_metrics),
                "Original grid has missing scIB values", errors)
        require(set(frame["variant"]) == {"full", "no_adv", "no_hierarchy", "no_residual", "no_struct",
                                           "scvi_default", "scgpt", "geneformer", "seurat_v5", "scANVI", "scPoli"},
                "Original-grid variant set mismatch", errors)
        require(set(frame["organs"]) == {2, 3, 4}, "Original grid must contain 2, 3, and 4 organs", errors)
        require(frame.groupby(["variant", "organs", "fc"]).size().eq(3).all(),
                "Each original-grid variant/organ/FC condition must have three replicates", errors)
    combined_grid = BASE / "original_figure2_all_models" / "all_metrics.csv"
    require(combined_grid.exists(), "Missing combined 15-method scIB grid", errors)
    if combined_grid.exists():
        frame = pd.read_csv(combined_grid)
        require(len(frame) == 675 and frame["variant"].nunique() == 15,
                "Combined scIB grid must contain 675 rows and 15 methods", errors)
        require(frame.groupby(["variant", "organs", "fc"]).size().eq(3).all(),
                "Combined scIB grid requires three replicates per condition", errors)
        require({"Uncorrected", "Harmony", "BBKNN"}.issubset(set(frame["variant"])),
                "Combined scIB grid lacks Uncorrected/Harmony/BBKNN", errors)
    baseline_grid = BASE / "original_figure2_baseline" / "all_metrics.csv"
    require(baseline_grid.exists(), "Missing original baseline grid", errors)
    if baseline_grid.exists():
        frame = pd.read_csv(baseline_grid)
        require(len(frame) == 225, f"Expected 225 original-baseline rows, found {len(frame)}", errors)
        require(frame["variant"].nunique() == 5, "Original baseline lacks a method", errors)
        require(set(frame["variant"]) == {"original_ccvae", "scvi_default", "Uncorrected", "Harmony", "BBKNN"},
                "Original-baseline variant set mismatch", errors)
        require(set(frame["organs"]) == {2, 3, 4}, "Original baseline must contain 2, 3, and 4 organs", errors)
        require(frame.groupby(["variant", "organs", "fc"]).size().eq(3).all(),
                "Each baseline variant/organ/FC condition must have three replicates", errors)
    for cohort in ["validation", "discovery"]:
        for mode in ["grouped", "transductive"]:
            for family in ["hd", "scvi"]:
                path = BASE / "real" / cohort / f"final_{family}_{mode}_raw.csv"
                require(path.exists(), f"Missing {cohort} {mode} {family}", errors)
                if path.exists():
                    frame = pd.read_csv(path)
                    require(frame["seed"].nunique() == 5, f"Expected five seeds: {path}", errors)
            joint = BASE / "real" / cohort / f"final_hd_{mode}_shared_cancer_raw.csv"
            require(joint.exists(), f"Missing joint biological evaluation: {cohort} {mode}", errors)
        ablation = BASE / "real" / cohort / "real_ablation_seed_0.csv"
        require(ablation.exists(), f"Missing real ablation: {cohort}", errors)
        if ablation.exists():
            require(len(pd.read_csv(ablation)) == 11, f"Expected 11 real ablation variants: {cohort}", errors)
    for family in ["hd", "scvi"]:
        path = BASE / "spatial" / "leave_one_out" / family / "metrics_leave_one_out.csv"
        require(path.exists(), f"Missing spatial {family}", errors)
        if path.exists():
            require(len(pd.read_csv(path)) == 8, f"Expected eight spatial targets: {family}", errors)
    all_spatial = BASE / "spatial" / "all_models_transductive" / "all_model_target_metrics.csv"
    require(all_spatial.exists(), "Missing all-model spatial metrics", errors)
    if all_spatial.exists():
        frame = pd.read_csv(all_spatial)
        require(len(frame) == 144 and frame["method"].nunique() == 18,
                "Expected 18 models and 144 spatial target rows", errors)
        require(frame.groupby("method").size().eq(8).all(), "Each spatial model must have eight targets", errors)
    all_moran = BASE / "spatial" / "all_models_transductive" / "all_model_morans_i.csv"
    require(all_moran.exists(), "Missing all-model spatial Moran table", errors)
    if all_moran.exists():
        frame = pd.read_csv(all_moran)
        require(len(frame) == 144 and int(frame["corrected_applicable"].sum()) == 80,
                "Expected 80 applicable and 64 not-applicable spatial Moran rows", errors)
    domain_metrics = BASE / "spatial" / "domain_maps" / "domain_metrics.csv"
    require(domain_metrics.exists(), "Missing spatial-domain metrics", errors)
    if domain_metrics.exists():
        frame = pd.read_csv(domain_metrics)
        require(len(frame) == 144 and frame["method"].nunique() == 18 and frame["target"].nunique() == 8,
                "Expected 144 spatial-domain rows from 18 models and eight targets", errors)
    domain_validation = BASE / "spatial" / "domain_maps" / "validation.json"
    require(domain_validation.exists(), "Missing spatial-domain map validation", errors)
    if domain_validation.exists():
        report = json.loads(domain_validation.read_text())
        require(report.get("status") == "pass" and report.get("model_spot_label_rows") == 426402
                and report.get("figure_pages") == 16 and report.get("colour_key_rows") == 1996,
                "Spatial-domain label/colour-key validation failed", errors)
    resolution = BASE / "resolution_stability" / "resolution_stability_raw.csv"
    require(resolution.exists(), "Missing Leiden-resolution stability analysis", errors)
    if resolution.exists():
        frame = pd.read_csv(resolution)
        require(len(frame) == 128 and frame["method"].nunique() == 4 and frame["condition"].nunique() == 4,
                "Expected 128 resolution-stability rows from four methods and four conditions", errors)
        require(frame.groupby(["condition", "method"]).size().eq(8).all(),
                "Each condition/method must have eight resolution evaluations", errors)
    integrity = json.loads((BASE / "real" / "count_integrity.json").read_text())
    require(integrity["validation_noninteger_counts"] == 0, "Validation counts invalid", errors)
    require(integrity["discovery_noninteger_counts"] == 0, "Discovery counts invalid", errors)
    report = {"status": "pass" if not errors else "fail", "errors": errors}
    (BASE / "analysis_completeness.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
