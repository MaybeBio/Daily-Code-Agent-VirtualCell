#!/usr/bin/env python3
"""Spatial niche colocalization and local k=6 microenvironmental MHC-II gating across 9 primary human osteosarcoma 10x Visium sections (GSE293065, 9,660 in-tissue spots)."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "4"

import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import DATA_ROOT, OUTPUT_ROOT
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import spearmanr, wilcoxon, rankdata

OUT_DIR = OUTPUT_ROOT / "spatial_and_clinical/spatial_visium"
OUT_DIR.mkdir(parents=True, exist_ok=True)

A15 = [
    "CSTB", "CTSD", "CD63", "CTSB", "BRI3", "LGALS1", "GAPDH", "ASAH1",
    "S100A11", "TMSB10", "CTSS", "IFITM3", "CD68", "PLD3", "FCGR3A",
]
B5 = ["APOC1", "APOE", "SPP1", "GPNMB", "LGALS3"]
MHCII6 = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"]

NICHE_GENESETS = {
    "A15": A15,
    "B5": B5,
    "MHCII6": MHCII6,
    "C1Q3": ["C1QA", "C1QB", "C1QC"],
    "Mac_Core": ["C1QA", "C1QB", "C1QC", "CSF1R", "CD163", "MRC1", "MSR1"],
    "OC_Resorption": ["CTSK", "ACP5", "MMP9", "ATP6V0D2", "SIGLEC15", "TCIRG1", "CA2"],
    "Hypoxia_Glycolysis": ["VEGFA", "SLC2A1", "LDHA", "PGK1", "NDRG1", "ADM", "CA9", "ERO1A", "BNIP3"],
    "Osteoblastic_Tumor": ["COL1A1", "IBSP", "BGLAP", "ALPL", "RUNX2", "SPARC"],
    "IFNG_T_Immune": ["CD3D", "CD3E", "CD8A", "NKG7", "GZMA", "GZMB", "PRF1", "IFNG", "CXCL9", "CXCL10", "GBP1", "STAT1", "IRF1"],
    "TGFB_CAF_Fibrotic": ["TGFB1", "FAP", "POSTN", "COL3A1", "ACTA2", "CTHRC1", "FN1"],
    "Lyso_NonA15": ["ATP6V0D2", "ATP6V1B2", "LAMP1", "LAMP2", "LIPA", "NPC1", "NPC2"],
    "Lipid_NonB5": ["TREM2", "TYROBP", "CD36", "ABCA1", "LPL", "FABP5", "PLIN2"],
}


def load_10x_h5_and_positions(h5_path: Path, pos_path: Path):
    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = grp["shape"][:]
        barcodes = [b.decode("utf-8") if isinstance(b, (bytes, bytearray)) else str(b) for b in grp["barcodes"][:]]
        feat_names = [g.decode("utf-8") if isinstance(g, (bytes, bytearray)) else str(g) for g in grp["features"]["name"][:]]

    csc = sp.csc_matrix((data, indices, indptr), shape=(int(shape[0]), int(shape[1])))
    csr = csc.T.tocsr()

    pos = pd.read_csv(pos_path, header=None)
    if str(pos.iloc[0, 0]).lower() in ("barcode", "barcodes"):
        pos = pd.read_csv(pos_path)
    pos.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"] + list(pos.columns[6:])

    pos_map = pos.set_index("barcode")
    aligned = pos_map.reindex(barcodes).reset_index()
    in_tissue = aligned["in_tissue"].fillna(0).astype(int).to_numpy() == 1
    csr = csr[in_tissue, :]
    aligned = aligned.loc[in_tissue].reset_index(drop=True)
    return csr, feat_names, aligned


def partial_spearman_multi(x: np.ndarray, y: np.ndarray, covs: list) -> float:
    rx = rankdata(x).astype(np.float64)
    ry = rankdata(y).astype(np.float64)
    Z = np.column_stack([np.ones(len(rx))] + [rankdata(c).astype(np.float64) for c in covs])
    bx, *_ = np.linalg.lstsq(Z, rx, rcond=None)
    by, *_ = np.linalg.lstsq(Z, ry, rcond=None)
    ex = rx - Z @ bx
    ey = ry - Z @ by
    denom = np.sqrt(np.sum(ex * ex) * np.sum(ey * ey))
    return float(np.sum(ex * ey) / denom) if denom > 1e-12 else np.nan


def main():
    visium_dir = DATA_ROOT / "spatial_visium/GSE293065"
    pairs = {}
    for p in sorted(visium_dir.glob("*")):
        name = p.name
        if name.endswith("_filtered_feature_bc_matrix.h5"):
            sample = name.replace("_filtered_feature_bc_matrix.h5", "")
            pairs.setdefault(sample, {})["h5"] = p
        elif name.endswith("_tissue_positions.csv.gz"):
            sample = name.replace("_tissue_positions.csv.gz", "")
            pairs.setdefault(sample, {})["pos"] = p
    if not pairs:
        raise FileNotFoundError(f"No GSE293065 10x Visium .h5/positions files found in {visium_dir}")

    sec_rows = []
    gate_rows = []
    all_spots_for_rep = []

    for sample in sorted(pairs.keys(), key=lambda s: int(s.split("_PT")[1])):
        pt_id = "PT" + sample.split("_PT")[1]
        csr, feat_names, meta = load_10x_h5_and_positions(pairs[sample]["h5"], pairs[sample]["pos"])
        totals = np.asarray(csr.sum(axis=1)).ravel().astype(np.float64)
        totals_safe = np.maximum(totals, 1.0)
        log_totals = np.log1p(totals)

        sym_idxs = {}
        for j, fn in enumerate(feat_names):
            u = str(fn).strip().upper()
            sym_idxs.setdefault(u, []).append(j)

        union_genes = sorted({g for gl in NICHE_GENESETS.values() for g in gl})
        gene_expr = {}
        for g in union_genes:
            idxs = sym_idxs.get(g, [])
            if idxs:
                raw = np.asarray(csr[:, idxs].sum(axis=1)).ravel().astype(np.float64)
                gene_expr[g] = np.log1p(raw * (10000.0 / totals_safe))

        spot_df = pd.DataFrame({
            "sample": sample,
            "section": pt_id,
            "barcode": meta["barcode"],
            "array_row": meta["array_row"].astype(float),
            "array_col": meta["array_col"].astype(float),
            "pxl_row": meta["pxl_row"].astype(float),
            "pxl_col": meta["pxl_col"].astype(float),
            "total_counts": totals,
            "log_counts": log_totals,
        })

        for gset, glist in NICHE_GENESETS.items():
            cols = [gene_expr[g] for g in glist if g in gene_expr]
            spot_df[gset] = np.mean(cols, axis=0) if cols else np.nan

        spot_df["z_B5"] = (spot_df["B5"] - spot_df["B5"].mean()) / max(spot_df["B5"].std(ddof=1), 1e-8)
        spot_df["z_MHCII6"] = (spot_df["MHCII6"] - spot_df["MHCII6"].mean()) / max(spot_df["MHCII6"].std(ddof=1), 1e-8)
        spot_df["spot_MHCII_minus_B5"] = spot_df["z_MHCII6"] - spot_df["z_B5"]

        coords = np.column_stack([spot_df["array_row"].to_numpy() * np.sqrt(3.0), spot_df["array_col"].to_numpy()])
        tree = cKDTree(coords)
        dists, nbr_idxs = tree.query(coords, k=7)
        nbr_only = nbr_idxs[:, 1:]
        valid_mask = dists[:, 1:] <= 3.5

        for niche_col in ["IFNG_T_Immune", "Hypoxia_Glycolysis", "OC_Resorption", "TGFB_CAF_Fibrotic", "Osteoblastic_Tumor", "B5", "MHCII6", "C1Q3"]:
            vals = spot_df[niche_col].to_numpy()
            nbr_vals = vals[nbr_only]
            nbr_vals_masked = np.where(valid_mask, nbr_vals, np.nan)
            spot_df[f"nbr_{niche_col}"] = np.nanmean(nbr_vals_masked, axis=1)

        rho_a15_b5_raw = float(spearmanr(spot_df["A15"], spot_df["B5"]).statistic)
        rho_a15_b5_adj = partial_spearman_multi(spot_df["A15"].to_numpy(), spot_df["B5"].to_numpy(), [spot_df["log_counts"].to_numpy(), spot_df["C1Q3"].to_numpy()])
        rho_b5_mhcii_raw = float(spearmanr(spot_df["B5"], spot_df["MHCII6"]).statistic)
        rho_b5_mhcii_adj = partial_spearman_multi(spot_df["B5"].to_numpy(), spot_df["MHCII6"].to_numpy(), [spot_df["log_counts"].to_numpy(), spot_df["C1Q3"].to_numpy()])

        rho_b5_oc_adj = partial_spearman_multi(spot_df["B5"].to_numpy(), spot_df["OC_Resorption"].to_numpy(), [spot_df["log_counts"].to_numpy(), spot_df["C1Q3"].to_numpy()])
        rho_b5_hyp_adj = partial_spearman_multi(spot_df["B5"].to_numpy(), spot_df["Hypoxia_Glycolysis"].to_numpy(), [spot_df["log_counts"].to_numpy(), spot_df["C1Q3"].to_numpy()])
        rho_b5_tgfb_adj = partial_spearman_multi(spot_df["B5"].to_numpy(), spot_df["TGFB_CAF_Fibrotic"].to_numpy(), [spot_df["log_counts"].to_numpy(), spot_df["C1Q3"].to_numpy()])
        rho_b5_osteo_adj = partial_spearman_multi(spot_df["B5"].to_numpy(), spot_df["Osteoblastic_Tumor"].to_numpy(), [spot_df["log_counts"].to_numpy(), spot_df["C1Q3"].to_numpy()])
        rho_b5_nbr_hyp_adj = partial_spearman_multi(spot_df["B5"].to_numpy(), spot_df["nbr_Hypoxia_Glycolysis"].to_numpy(), [spot_df["log_counts"].to_numpy(), spot_df["C1Q3"].to_numpy()])
        rho_b5_nbr_oc_adj = partial_spearman_multi(spot_df["B5"].to_numpy(), spot_df["nbr_OC_Resorption"].to_numpy(), [spot_df["log_counts"].to_numpy(), spot_df["C1Q3"].to_numpy()])

        sec_rows.append({
            "section": pt_id,
            "sample": sample,
            "n_spots": int(len(spot_df)),
            "median_counts": float(spot_df["total_counts"].median()),
            "rho_A15_B5_raw": rho_a15_b5_raw,
            "rho_A15_B5_adj_UMI_C1Q": rho_a15_b5_adj,
            "rho_B5_MHCII6_raw": rho_b5_mhcii_raw,
            "rho_B5_MHCII6_adj_UMI_C1Q": rho_b5_mhcii_adj,
            "rho_B5_vs_LysoNonA15_adj": partial_spearman_multi(spot_df["B5"].to_numpy(), spot_df["Lyso_NonA15"].to_numpy(), [spot_df["log_counts"].to_numpy(), spot_df["C1Q3"].to_numpy()]),
            "rho_B5_vs_OC_Resorption_adj": rho_b5_oc_adj,
            "rho_B5_vs_Hypoxia_adj": rho_b5_hyp_adj,
            "rho_B5_vs_TGFB_CAF_adj": rho_b5_tgfb_adj,
            "rho_B5_vs_Osteoblastic_adj": rho_b5_osteo_adj,
            "rho_B5_vs_nbrHypoxia_adj": rho_b5_nbr_hyp_adj,
            "rho_B5_vs_nbrOC_adj": rho_b5_nbr_oc_adj,
        })

        q70 = spot_df["B5"].quantile(0.70)
        b5hi = spot_df[spot_df["B5"] >= q70].dropna(subset=["nbr_IFNG_T_Immune", "nbr_Hypoxia_Glycolysis", "nbr_OC_Resorption", "nbr_TGFB_CAF_Fibrotic"]).copy()
        covs_hi = [b5hi["B5"].to_numpy(), b5hi["C1Q3"].to_numpy(), b5hi["log_counts"].to_numpy()]

        ifng_hi = b5hi[b5hi["nbr_IFNG_T_Immune"] >= b5hi["nbr_IFNG_T_Immune"].quantile(2/3)]["MHCII6"]
        ifng_lo = b5hi[b5hi["nbr_IFNG_T_Immune"] <= b5hi["nbr_IFNG_T_Immune"].quantile(1/3)]["MHCII6"]
        hyp_hi = b5hi[b5hi["nbr_Hypoxia_Glycolysis"] >= b5hi["nbr_Hypoxia_Glycolysis"].quantile(2/3)]["MHCII6"]
        hyp_lo = b5hi[b5hi["nbr_Hypoxia_Glycolysis"] <= b5hi["nbr_Hypoxia_Glycolysis"].quantile(1/3)]["MHCII6"]

        all_valid = spot_df.dropna(subset=["nbr_IFNG_T_Immune", "nbr_Hypoxia_Glycolysis"]).copy()
        niche_ifng_hi = all_valid[all_valid["nbr_IFNG_T_Immune"] >= all_valid["nbr_IFNG_T_Immune"].median()]
        niche_ifng_lo = all_valid[all_valid["nbr_IFNG_T_Immune"] < all_valid["nbr_IFNG_T_Immune"].median()]
        niche_hyp_hi = all_valid[all_valid["nbr_Hypoxia_Glycolysis"] >= all_valid["nbr_Hypoxia_Glycolysis"].median()]
        niche_hyp_lo = all_valid[all_valid["nbr_Hypoxia_Glycolysis"] < all_valid["nbr_Hypoxia_Glycolysis"].median()]

        gate_rows.append({
            "section": pt_id,
            "n_b5hi_spots": int(len(b5hi)),
            "prho_MHCII6_vs_nbrIFNG_in_B5hi": partial_spearman_multi(b5hi["MHCII6"].to_numpy(), b5hi["nbr_IFNG_T_Immune"].to_numpy(), covs_hi),
            "prho_MHCII6_vs_nbrHypoxia_in_B5hi": partial_spearman_multi(b5hi["MHCII6"].to_numpy(), b5hi["nbr_Hypoxia_Glycolysis"].to_numpy(), covs_hi),
            "prho_MHCII6_vs_spotHypoxia_in_B5hi": partial_spearman_multi(b5hi["MHCII6"].to_numpy(), b5hi["Hypoxia_Glycolysis"].to_numpy(), covs_hi),
            "prho_MHCII6_vs_nbrOC_in_B5hi": partial_spearman_multi(b5hi["MHCII6"].to_numpy(), b5hi["nbr_OC_Resorption"].to_numpy(), covs_hi),
            "prho_MHCII6_vs_nbrTGFB_in_B5hi": partial_spearman_multi(b5hi["MHCII6"].to_numpy(), b5hi["nbr_TGFB_CAF_Fibrotic"].to_numpy(), covs_hi),
            "delta_MHCII6_nbrIFNG_T3_vs_T1_in_B5hi": float(ifng_hi.mean() - ifng_lo.mean()),
            "delta_MHCII6_nbrHyp_T3_vs_T1_in_B5hi": float(hyp_hi.mean() - hyp_lo.mean()),
            "coupling_B5_MHCII_adj_in_nbrIFNG_high": partial_spearman_multi(niche_ifng_hi["B5"].to_numpy(), niche_ifng_hi["MHCII6"].to_numpy(), [niche_ifng_hi["log_counts"].to_numpy(), niche_ifng_hi["C1Q3"].to_numpy()]),
            "coupling_B5_MHCII_adj_in_nbrIFNG_low": partial_spearman_multi(niche_ifng_lo["B5"].to_numpy(), niche_ifng_lo["MHCII6"].to_numpy(), [niche_ifng_lo["log_counts"].to_numpy(), niche_ifng_lo["C1Q3"].to_numpy()]),
            "coupling_B5_MHCII_adj_in_nbrHyp_high": partial_spearman_multi(niche_hyp_hi["B5"].to_numpy(), niche_hyp_hi["MHCII6"].to_numpy(), [niche_hyp_hi["log_counts"].to_numpy(), niche_hyp_hi["C1Q3"].to_numpy()]),
            "coupling_B5_MHCII_adj_in_nbrHyp_low": partial_spearman_multi(niche_hyp_lo["B5"].to_numpy(), niche_hyp_lo["MHCII6"].to_numpy(), [niche_hyp_lo["log_counts"].to_numpy(), niche_hyp_lo["C1Q3"].to_numpy()]),
        })

        all_spots_for_rep.append(spot_df)

    df_sec = pd.DataFrame(sec_rows)
    df_gate = pd.DataFrame(gate_rows)
    df_all_spots = pd.concat(all_spots_for_rep, ignore_index=True)

    df_sec.to_csv(OUT_DIR / "probe3_section_level_metrics.tsv", sep="\t", index=False)
    df_gate.to_csv(OUT_DIR / "probe3_b5high_neighborhood_gating.tsv", sep="\t", index=False)
    df_all_spots.to_csv(OUT_DIR / "probe3_all_sections_spots.tsv", sep="\t", index=False)

    def sec_test(arr):
        a = np.asarray(arr, dtype=float)
        a = a[np.isfinite(a)]
        p = float(wilcoxon(a).pvalue) if len(a) >= 6 else np.nan
        return dict(median=float(np.median(a)), n_pos=int(np.sum(a > 0)), n=len(a), wilcoxon_p=p)

    summary = {
        "n_sections": len(df_sec),
        "total_spots": int(df_sec["n_spots"].sum()),
        "spatial_A15_B5_raw": sec_test(df_sec["rho_A15_B5_raw"]),
        "spatial_A15_B5_adj_UMI_C1Q": sec_test(df_sec["rho_A15_B5_adj_UMI_C1Q"]),
        "spatial_B5_MHCII6_raw": sec_test(df_sec["rho_B5_MHCII6_raw"]),
        "spatial_B5_MHCII6_adj_UMI_C1Q": sec_test(df_sec["rho_B5_MHCII6_adj_UMI_C1Q"]),
        "niche_B5_vs_OC_Resorption_adj": sec_test(df_sec["rho_B5_vs_OC_Resorption_adj"]),
        "niche_B5_vs_Hypoxia_adj": sec_test(df_sec["rho_B5_vs_Hypoxia_adj"]),
        "niche_B5_vs_TGFB_CAF_adj": sec_test(df_sec["rho_B5_vs_TGFB_CAF_adj"]),
        "niche_B5_vs_Osteoblastic_adj": sec_test(df_sec["rho_B5_vs_Osteoblastic_adj"]),
        "gating_MHCII6_vs_nbrIFNG_in_B5hi": sec_test(df_gate["prho_MHCII6_vs_nbrIFNG_in_B5hi"]),
        "gating_MHCII6_vs_nbrHypoxia_in_B5hi": sec_test(df_gate["prho_MHCII6_vs_nbrHypoxia_in_B5hi"]),
        "gating_MHCII6_vs_spotHypoxia_in_B5hi": sec_test(df_gate["prho_MHCII6_vs_spotHypoxia_in_B5hi"]),
        "gating_MHCII6_vs_nbrOC_in_B5hi": sec_test(df_gate["prho_MHCII6_vs_nbrOC_in_B5hi"]),
        "gating_MHCII6_vs_nbrTGFB_in_B5hi": sec_test(df_gate["prho_MHCII6_vs_nbrTGFB_in_B5hi"]),
        "diff_coupling_nbrIFNG_high_minus_low": sec_test(df_gate["coupling_B5_MHCII_adj_in_nbrIFNG_high"] - df_gate["coupling_B5_MHCII_adj_in_nbrIFNG_low"]),
        "diff_coupling_nbrHyp_high_minus_low": sec_test(df_gate["coupling_B5_MHCII_adj_in_nbrHyp_high"] - df_gate["coupling_B5_MHCII_adj_in_nbrHyp_low"]),
    }
    (OUT_DIR / "probe3_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(f"Spatial Visium modeling complete. Total spots across 9 sections: {df_sec['n_spots'].sum()}")


if __name__ == "__main__":
    main()
