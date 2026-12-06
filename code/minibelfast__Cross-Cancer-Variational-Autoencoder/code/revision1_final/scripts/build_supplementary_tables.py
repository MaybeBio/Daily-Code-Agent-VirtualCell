"""Build supplementary Excel workbooks directly from final analysis outputs."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
ROOT = BASE / "revision1_final"
OUT = ROOT / "supplementary_tables"
OUT.mkdir(exist_ok=True)


def read(path, **kwargs):
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path, **kwargs)


def workbook(name, sheets):
    path = OUT / name
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        for sheet, df in sheets.items():
            safe = sheet[:31]
            df.to_excel(writer, sheet_name=safe, index=False)
            ws = writer.sheets[safe]
            ws.freeze_panes = "A2"
            ws.auto_filter.ref = ws.dimensions
            for col in ws.columns:
                values = [str(c.value) if c.value is not None else "" for c in col[:200]]
                width = min(60, max(10, max((len(v) for v in values), default=10) + 2))
                ws.column_dimensions[col[0].column_letter].width = width
    print("wrote", path, flush=True)


def runtime_rows(folder):
    rows = []
    for path in sorted(Path(folder).glob("runtime_*.json")):
        rec = json.loads(path.read_text())
        params = rec.pop("parameters", {})
        rec["parameters_json"] = json.dumps(params)
        rows.append(rec)
    return pd.DataFrame(rows)


def real_tables(cohort, number):
    root = ROOT / f"real50k/{cohort}"
    summary = json.loads((root / "prepare_summary.json").read_text())
    sheets = {
        "metrics": read(root / "metrics.csv"),
        "stratified_batch": read(root / "stratified_batch_metrics.csv"),
        "runtime": runtime_rows(root / "runs"),
        "prepare_summary": pd.DataFrame([summary]),
        "reference_confusion": read(root / "reference_vs_curated_confusion.csv"),
    }
    seurat_runtime = root / "seurat_input/seurat_rpca_runtime.csv"
    if seurat_runtime.exists():
        sheets["seurat_runtime"] = read(seurat_runtime, header=None, names=["field", "value"])
    workbook(f"TableS{number}_{cohort}_real_benchmark.xlsx", sheets)


def simulation_tables():
    sheets = {
        "ablation_metrics": read(ROOT / "simulations/ablation_metrics.csv"),
        "ablation_paired_stats": read(ROOT / "simulations/ablation_paired_stats.csv"),
        "confounded_metrics": read(ROOT / "simulations/confounded_metrics.csv"),
        "latentdim_simulation": read(ROOT / "simulations/latentdim_simulation.csv"),
    }
    workbook("TableS1_simulation_and_confounding.xlsx", sheets)


def stability_tables():
    source = BASE / "results_new_cross_cancer_ccvae"
    a = ad.read_h5ad(source / "integrated_adata_annotated_ccvae.h5ad", backed="r")
    obs = a.obs[["leiden_ccvae", "CellType_Broad"]].copy()
    markers = read(source / "02_All_Cells_Cluster_Markers_CCVAE.csv")
    rows = []
    for cluster, group in obs.groupby("leiden_ccvae", observed=True):
        c = str(cluster)
        top = markers[c].dropna().astype(str).head(5).tolist() if c in markers.columns else []
        rows.append({
            "cluster": c, "annotation": group["CellType_Broad"].mode().iloc[0],
            "n_cells": len(group), "top5_markers": ", ".join(top),
            "knn_k": 30, "leiden_resolution": 0.8, "random_seed": 0,
            "note": "Original CC-VAE-derived biological annotation; not independent benchmark truth",
        })
    nomenclature = pd.DataFrame(rows).sort_values("cluster", key=lambda x: x.astype(int))
    sheets = {
        "cluster_nomenclature": nomenclature,
        "fixed_embedding_stability": read(BASE / "revision1/stability/stability_metrics.csv"),
        "latentdim_real": read(ROOT / "stability/latentdim_real.csv"),
        "retrained_seed_stability": read(ROOT / "stability/retrained_seed_stability.csv"),
    }
    workbook("TableS2_cluster_and_stability.xlsx", sheets)


def biology_tables():
    root = ROOT / "biology_stats"
    sheets = {
        "triad_per_sample": read(root / "triad_per_sample.csv"),
        "triad_stats": read(root / "triad_stats.csv"),
        "triad_per_patient": read(root / "triad_per_patient.csv"),
        "triad_patient_stats": read(root / "triad_patient_stats.csv"),
        "coabundance_proportions": read(root / "coabundance_per_sample_proportions.csv"),
        "coabundance_stats": read(root / "coabundance_stats.csv"),
    }
    workbook("TableS6_biology_statistics.xlsx", sheets)


def spatial_tables():
    root = ROOT / "spatial"
    sheets = {
        "spatial_metrics": read(root / "spatial_metrics.csv"),
        "coherence_per_slide": read(root / "spatial_coherence_per_slide.csv"),
        "cross_slide_transfer": read(root / "spatial_cross_slide_transfer.csv"),
        "stratified_batch": read(root / "spatial_stratified_batch_metrics.csv"),
        "program_morans_i": read(root / "spatial_program_morans_i.csv"),
        "sample_manifest": read(root / "spatial_manifest.csv"),
        "runtime": runtime_rows(root / "runs"),
    }
    workbook("TableS7_spatial_analysis.xlsx", sheets)


def scalability_tables():
    sheets = {"scalability": read(ROOT / "scalability/scalability_metrics.csv")}
    workbook("TableS8_scalability.xlsx", sheets)


def environment_tables():
    env = ROOT / "environment"
    sheets = {
        "pip_freeze": read(env / "pip_freeze.txt", header=None, names=["package_version"]),
        "R_sessionInfo": pd.DataFrame({"session_info": (env / "R_sessionInfo.txt").read_text().splitlines()}),
        "script_sha256": read(env / "script_checksums.sha256", sep=r"\s+", header=None,
                              names=["sha256", "path"], engine="python"),
        "gpu": pd.DataFrame({"nvidia_smi": (env / "nvidia_smi.txt").read_text().splitlines()}),
    }
    workbook("TableS9_environment_and_checksums.xlsx", sheets)


def main(part="all"):
    if part in ("all", "real"):
        real_tables("validation", 3)
        real_tables("discovery", 4)
    if part in ("all", "simulation"):
        simulation_tables()
        stability_tables()
        biology_tables()
        environment_tables()
    if part in ("all", "spatial"):
        spatial_tables()
    if part in ("all", "scalability"):
        scalability_tables()


if __name__ == "__main__":
    import sys
    main(sys.argv[1] if len(sys.argv) > 1 else "all")
