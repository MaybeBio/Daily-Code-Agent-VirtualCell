"""Prepare eight HEST Visium slides already present under SCbatch/HEST_spatial."""
import sys
import json
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sp
from scipy.io import mmwrite

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
RAW = BASE / "HEST_spatial"
OUT = BASE / "revision1_final/spatial"
OUT.mkdir(parents=True, exist_ok=True)
SLIDES = {
    "INT21": "RCC", "INT23": "RCC", "NCBI642": "HCC", "NCBI643": "HCC",
    "NCBI600": "BLCA", "NCBI601": "BLCA", "TENX39": "BRCA", "TENX53": "BRCA",
}
COMPARTMENTS = {
    "Tumor_Epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "MUC1", "MKI67", "TOP2A", "ERBB2"],
    "Immune": ["PTPRC", "CD3D", "CD3E", "MS4A1", "LYZ", "CD68", "CD14", "FCGR3A", "CD8A"],
    "Fibroblast_Stroma": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FAP", "ACTA2", "TAGLN", "PDGFRB"],
    "Endothelial": ["PECAM1", "VWF", "KDR", "CLDN5", "CDH5"],
}
PROGRAMS = {
    "SPP1_TAM": ["SPP1", "TREM2", "VEGFA", "IL10", "CD68", "CD14"],
    "C1QC_TAM": ["C1QA", "C1QB", "C1QC", "CD74", "HLA-DRA", "HLA-DRB1"],
    "CAF_Remodeling": ["COL1A1", "FN1", "MMP2", "ACTA2", "LOXL2", "FAP"],
    "T_Cell_Exhaustion": ["PDCD1", "HAVCR2", "CTLA4", "LAG3", "TOX", "ENTPD1"],
}


def main():
    slides, manifest = [], []
    metadata = pd.read_csv("/data2/hest_data/HEST_v1_3_0.csv")
    for name, cancer in SLIDES.items():
        a = ad.read_h5ad(RAW / f"{name}.h5ad")
        X = a.X
        probe = X[:200].toarray() if sp.issparse(X[:200]) else np.asarray(X[:200])
        if not np.allclose(probe, np.round(probe)):
            raise ValueError(f"{name}: X is not raw integer counts")
        del probe, X
        a.var["mt"] = a.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
        if "in_tissue" in a.obs:
            tissue = a.obs["in_tissue"].astype(str).isin(["1", "1.0", "True", "true"]).values
        else:
            tissue = np.ones(a.n_obs, bool)
        keep = tissue & (a.obs["n_genes_by_counts"].values >= 200) & (a.obs["pct_counts_mt"].values < 50)
        before = int(a.n_obs)
        a = a[keep].copy()
        a.obs["Batch"] = name
        a.obs["slide"] = name
        a.obs["Cancer_Type"] = cancer
        a.obs_names = [f"{name}_{i}" for i in range(a.n_obs)]
        a.obsm["spatial_raw"] = np.asarray(a.obsm["spatial"], float).copy()
        slides.append(a)
        row = metadata.loc[metadata["id"] == name].iloc[0]
        manifest.append({
            "slide": name, "cancer_type": cancer, "spots_before_qc": before,
            "spots_after_qc": int(a.n_obs), "organ": row["organ"],
            "oncotree_code": row["oncotree_code"],
            "preservation_method": "Not specified" if pd.isna(row["preservation_method"]) else row["preservation_method"],
            "technology": row["st_technology"], "dataset_title": row["dataset_title"],
            "license": "Not specified" if pd.isna(row["license"]) else row["license"],
            "study_link": "" if pd.isna(row["study_link"]) else row["study_link"],
        })
        print(name, cancer, before, "->", a.n_obs, flush=True)
        del a

    data = ad.concat(slides, join="inner", merge="same")
    data.layers["counts"] = data.X.copy()
    sc.pp.normalize_total(data, target_sum=1e4)
    sc.pp.log1p(data)
    for name, genes in {**COMPARTMENTS, **PROGRAMS}.items():
        valid = [g for g in genes if g in data.var_names]
        sc.tl.score_genes(data, valid, score_name=name, ctrl_size=50, random_state=0)
    score = data.obs[list(COMPARTMENTS)].copy()
    z = (score - score.mean()) / score.std().replace(0, np.nan)
    data.obs["Marker_Compartment"] = z.idxmax(axis=1).fillna("Immune")
    sc.pp.highly_variable_genes(data, n_top_genes=2000, flavor="cell_ranger", layer="counts")
    data = data[:, data.var["highly_variable"]].copy()
    data.write_h5ad(OUT / "spatial_adata.h5ad", compression="gzip")
    data.obs.to_csv(OUT / "spatial_obs.csv")
    pd.DataFrame(manifest).to_csv(OUT / "spatial_manifest.csv", index=False)

    seurat_dir = OUT / "seurat_input"
    seurat_dir.mkdir(exist_ok=True)
    counts = data.layers["counts"]
    counts = counts.tocsr() if sp.issparse(counts) else sp.csr_matrix(counts)
    mmwrite(seurat_dir / "matrix.mtx", counts.T)
    (seurat_dir / "features.tsv").write_text("\n".join(data.var_names) + "\n")
    (seurat_dir / "barcodes.tsv").write_text("\n".join(data.obs_names) + "\n")
    data.obs[["Batch", "Cancer_Type", "Marker_Compartment"]].to_csv(seurat_dir / "meta.csv")
    print(json.dumps({"spots": data.n_obs, "genes": data.n_vars,
                      "compartments": data.obs["Marker_Compartment"].value_counts().to_dict()}, indent=2), flush=True)


if __name__ == "__main__":
    main()
