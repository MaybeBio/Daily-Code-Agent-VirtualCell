"""Prepare real human microglia cohorts (Olah et al. 2020 & Galatro et al. 2017) for CellGemma."""

from __future__ import annotations

import gzip
import json
import re
from pathlib import Path
from typing import Dict, List, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "raw"
ASSETS_DIR = ROOT / "data" / "cellgemma_assets"
PROC_DIR = ROOT / "data" / "processed"

DECODER_SCALES = {
    "tahoe": 1543.0,   # verified from controls_sample.json expm1 sum
    "k562": 12142.0,   # verified from controls_sample.json expm1 sum
    "parse": 10000.0,  # standard 10x log1p(CP10k)
}

# Curated 6 biological modules for mechanistic pathway auditing
BIOLOGICAL_MODULES: Dict[str, Dict[str, List[str]]] = {
    "Homeostatic": {
        "genes": [
            "P2RY12", "TMEM119", "CX3CR1", "SALL1", "CSF1R", "GPR34", "OLFML3",
            "HEXB", "SELPLG", "TGFBR1", "TGFBR2", "P2RY13", "BIN1", "MEF2A", "MERTK",
        ],
        "expected_rejuv_sign": 1,
    },
    "Inflammaging": {
        "genes": [
            "IL1B", "TNF", "IL6", "CCL3", "CCL4", "CCL2", "CXCL8", "NFKBIA",
            "NFKB1", "NLRP3", "PTGS2", "ICAM1", "TNFAIP3", "JUNB", "FOS",
        ],
        "expected_rejuv_sign": -1,
    },
    "DAM_MHCII": {
        "genes": [
            "APOE", "TREM2", "TYROBP", "SPP1", "GPNMB", "LPL", "CST7", "CTSD",
            "CTSB", "CD9", "CD74", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "FTL", "FTH1", "B2M",
        ],
        "expected_rejuv_sign": -1,
    },
    "Interferon": {
        "genes": [
            "IFI44L", "ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "OAS1",
            "OAS3", "RSAD2", "STAT1", "IRF7", "IFI6", "BST2", "CXCL10",
        ],
        "expected_rejuv_sign": -1,
    },
    "Senescence_SASP": {
        "genes": [
            "CDKN1A", "CDKN2A", "TP53", "SERPINE1", "MMP9", "MMP12", "IGFBP3",
            "IGFBP7", "GDF15", "CXCL1", "VEGFA", "PLAUR", "GLB1", "LMNB1",
        ],
        "expected_rejuv_sign": -1,
    },
    "Cancer_CellCycle": {
        "genes": [
            "MKI67", "TOP2A", "CDK1", "CCNB1", "CCNA2", "BIRC5", "AURKA", "AURKB",
            "PCNA", "MCM2", "UBE2C", "PLK1", "CDC20", "TPX2", "BUB1",
        ],
        "expected_rejuv_sign": 0,  # Audit for oncology/cell-cycle training leakage
    },
}


def load_decoder_genes() -> Dict[str, List[str]]:
    """Load exact ordered gene lists from each CellGemma decoder's mean_delta_global.json."""
    out = {}
    controls_path = ASSETS_DIR / "controls_sample.json"
    with open(controls_path, encoding="utf-8") as f:
        controls = json.load(f)
    for dec in DECODER_SCALES:
        if dec in controls:
            out[dec] = [g.upper() for g in controls[dec]["genes"]]
        else:
            with open(ASSETS_DIR / "decoders" / dec / "mean_delta_global.json", encoding="utf-8") as f:
                md = json.load(f)
            out[dec] = [g.upper() for g in md.keys()]
    return out


def normalize_pseudobulk(raw_counts: pd.Series, target_genes: List[str], target_sum: float) -> np.ndarray:
    """Library-size normalize raw pseudobulk counts to target_sum and apply log1p."""
    vec = raw_counts.reindex(target_genes, fill_value=0.0).to_numpy(dtype=np.float64)
    total = vec.sum()
    if total <= 0:
        raise ValueError("Zero total counts in pseudobulk")
    norm = np.log1p(vec / total * target_sum)
    return norm.astype(np.float32)


def process_olah(decoder_genes: Dict[str, List[str]]) -> Tuple[dict, dict, dict]:
    """Process Olah et al. 2020 live human microglia H5AD into pseudobulks and activation signature."""
    h5ad_path = RAW_DIR / "olah2020_microglia.h5ad"
    adata = ad.read_h5ad(h5ad_path)
    raw = adata.raw.to_adata()
    mg_mask = adata.obs["cell_type"] == "microglial cell"
    mg = raw[mg_mask].copy()
    mg.obs = adata.obs.loc[mg.obs_names].copy()

    # Subset to protein-coding genes with clean uppercase HGNC symbols
    pc_mask = raw.var["feature_type"] == "protein_coding"
    ens_to_sym = raw.var.loc[pc_mask, "feature_name"].astype(str).str.upper().to_dict()
    pc_cols = np.where(pc_mask.to_numpy())[0]
    pc_syms = raw.var.loc[pc_mask, "feature_name"].astype(str).str.upper().tolist()

    X_pc = mg.X[:, pc_cols]
    if hasattr(X_pc, "toarray"):
        X_pc = X_pc.toarray()
    X_pc = X_pc.astype(np.float64)

    # Deduplicate HGNC symbols by summing raw counts if duplicate symbols exist
    df_sum_helper = pd.DataFrame({"sym": pc_syms, "col": np.arange(len(pc_syms))})
    dup_groups = df_sum_helper.groupby("sym")["col"].apply(list)
    unique_syms = list(dup_groups.index)
    if len(unique_syms) != len(pc_syms):
        X_merged = np.zeros((X_pc.shape[0], len(unique_syms)), dtype=np.float64)
        for j, cols in enumerate(dup_groups):
            X_merged[:, j] = X_pc[:, cols].sum(axis=1)
        X_pc = X_merged

    clusters = mg.obs["author_cell_type"].astype(str)
    state_defs = {
        "Inflammatory_Microglia": ["Microglia cluster 5"],
        "DAM_MHCII_Microglia": ["Microglia cluster 7", "Microglia cluster 8"],
        "Interferon_Microglia": ["Microglia cluster 4"],
        "Homeostatic_Microglia": ["Microglia cluster 1", "Microglia cluster 2"],
    }

    pseudobulks: Dict[str, Dict[str, np.ndarray]] = {}
    state_meta: Dict[str, dict] = {}
    raw_pb_dict: Dict[str, pd.Series] = {}

    for state_name, cl_list in state_defs.items():
        idx = np.where(clusters.isin(cl_list).to_numpy())[0]
        counts_sum = pd.Series(X_pc[idx].sum(axis=0), index=unique_syms)
        raw_pb_dict[state_name] = counts_sum
        pseudobulks[state_name] = {}
        for dec, d_genes in decoder_genes.items():
            pseudobulks[state_name][dec] = normalize_pseudobulk(
                counts_sum, d_genes, DECODER_SCALES[dec]
            )
        sub_obs = mg.obs.iloc[idx]
        state_meta[state_name] = {
            "clusters": cl_list,
            "n_cells": int(len(idx)),
            "n_donors": int(sub_obs["donor_id"].nunique()),
            "disease_counts": {str(k): int(v) for k, v in sub_obs["disease"].value_counts().items()},
            "total_raw_umis": float(counts_sum.sum()),
        }
        print(f"[olah] {state_name}: {len(idx)} cells, {sub_obs['donor_id'].nunique()} donors, {int(counts_sum.sum()):,} UMIs")

    # Compute Activated (Clusters 4, 5, 7, 8) vs Homeostatic (Clusters 1, 2) signature
    # Use donor-level pseudobulk replicates for robust differential expression
    act_clusters = ["Microglia cluster 4", "Microglia cluster 5", "Microglia cluster 7", "Microglia cluster 8"]
    hom_clusters = ["Microglia cluster 1", "Microglia cluster 2"]

    def donor_log2_cpm(cl_list: List[str], min_cells: int = 15) -> np.ndarray:
        vecs = []
        sub_mask = clusters.isin(cl_list)
        for donor, grp in mg.obs[sub_mask].groupby("donor_id", observed=True):
            if len(grp) < min_cells:
                continue
            cidx = mg.obs_names.get_indexer(grp.index)
            s = X_pc[cidx].sum(axis=0)
            cpm = s / max(s.sum(), 1.0) * 1e6
            vecs.append(np.log2(cpm + 1.0))
        return np.vstack(vecs)

    act_mat = donor_log2_cpm(act_clusters, min_cells=15)
    hom_mat = donor_log2_cpm(hom_clusters, min_cells=30)
    mean_expr = 0.5 * (act_mat.mean(axis=0) + hom_mat.mean(axis=0))
    keep = mean_expr >= 3.0  # reliably expressed genes (>= ~7 CPM)

    lfc = act_mat.mean(axis=0) - hom_mat.mean(axis=0)
    t_stat, p_val = stats.ttest_ind(act_mat, hom_mat, axis=0, equal_var=False)
    sig_df = pd.DataFrame({
        "gene": unique_syms,
        "log2fc_act_vs_hom": lfc,
        "t_stat": np.nan_to_num(t_stat, nan=0.0),
        "p_val": np.nan_to_num(p_val, nan=1.0),
        "mean_log2cpm": mean_expr,
    })
    sig_df = sig_df[keep].copy()

    # Rank by signed t-statistic / log2FC composite for balanced magnitude + donor consistency
    up_act = sig_df.sort_values(["log2fc_act_vs_hom", "t_stat"], ascending=False).head(150)
    dn_act = sig_df.sort_values(["log2fc_act_vs_hom", "t_stat"], ascending=True).head(150)

    olah_sig = {
        "description": "Olah et al. (2020) Activated (Clusters 4,5,7,8) vs Homeostatic (Clusters 1,2) donor-level DEGs",
        "n_activated_donor_pbs": int(act_mat.shape[0]),
        "n_homeostatic_donor_pbs": int(hom_mat.shape[0]),
        "up_in_aged_or_activated": up_act["gene"].tolist(),
        "down_in_aged_or_activated": dn_act["gene"].tolist(),
        "weights_up": {r["gene"]: round(float(r["log2fc_act_vs_hom"]), 4) for _, r in up_act.iterrows()},
        "weights_down": {r["gene"]: round(float(abs(r["log2fc_act_vs_hom"])), 4) for _, r in dn_act.iterrows()},
    }
    print(f"[olah] Activation signature: top5 up={olah_sig['up_in_aged_or_activated'][:8]}, top5 down={olah_sig['down_in_aged_or_activated'][:8]}")

    return pseudobulks, state_meta, {"ens_to_sym": ens_to_sym, "olah_sig": olah_sig, "raw_pb_dict": raw_pb_dict}


def process_galatro(ens_to_sym: Dict[str, str]) -> dict:
    """Process Galatro et al. 2017 (GSE99074) purified human cortical microglia aging signature."""
    txt = (RAW_DIR / "GSE99074_gsm_meta.txt").read_text(encoding="utf-8", errors="ignore")
    blocks = txt.split("^SAMPLE = ")[1:]
    age_by_title: Dict[str, float] = {}
    for b in blocks:
        if "tissue: microglia" not in b:
            continue
        t_m = re.search(r"!Sample_title\s*=\s*(.+)", b)
        a_m = re.search(r"!Sample_characteristics_ch1\s*=\s*age:\s*([0-9.]+)", b)
        if t_m and a_m:
            age_by_title[t_m.group(1).strip()] = float(a_m.group(1).strip())

    with gzip.open(RAW_DIR / "GSE99074_HumanMicrogliaBrainCounts.txt.gz", "rt") as f:
        df = pd.read_csv(f, sep="\t", index_col=0)

    matched_cols = [c for c in df.columns if c in age_by_title]
    ages = np.array([age_by_title[c] for c in matched_cols], dtype=float)
    sub = df[matched_cols].copy()

    # Map Ensembl IDs to protein-coding HGNC symbols from Olah annotation
    sub["gene"] = [ens_to_sym.get(eid, None) for eid in sub.index]
    sub = sub.dropna(subset=["gene"])
    sub = sub.groupby("gene")[matched_cols].sum()

    # CPM + log2(CPM + 1)
    mat = sub.to_numpy(dtype=np.float64)
    cpm = mat / np.maximum(mat.sum(axis=0, keepdims=True), 1.0) * 1e6
    log2cpm = np.log2(cpm + 1.0)

    # Filter expressed genes (mean log2CPM >= 2.5 and expressed in >= 50% samples)
    keep = (log2cpm.mean(axis=1) >= 2.5) & ((mat > 0).mean(axis=1) >= 0.5)
    genes = sub.index[keep].to_numpy()
    log2cpm = log2cpm[keep]

    rhos = np.zeros(len(genes))
    pvals = np.ones(len(genes))
    for i in range(len(genes)):
        r, p = stats.spearmanr(ages, log2cpm[i])
        rhos[i] = 0.0 if np.isnan(r) else r
        pvals[i] = 1.0 if np.isnan(p) else p

    old_mask = ages >= 75.0
    young_mask = ages <= 60.0
    lfc_old_young = log2cpm[:, old_mask].mean(axis=1) - log2cpm[:, young_mask].mean(axis=1)

    gdf = pd.DataFrame({
        "gene": genes,
        "spearman_rho": rhos,
        "p_val": pvals,
        "log2fc_old_vs_young": lfc_old_young,
    })

    # Require directional concordance between Spearman age rho and Old>=75 vs Young<=60 contrast
    up_age = gdf[(gdf["spearman_rho"] > 0) & (gdf["log2fc_old_vs_young"] > 0)].sort_values(
        "spearman_rho", ascending=False
    ).head(150)
    dn_age = gdf[(gdf["spearman_rho"] < 0) & (gdf["log2fc_old_vs_young"] < 0)].sort_values(
        "spearman_rho", ascending=True
    ).head(150)

    galatro_sig = {
        "description": "Galatro et al. (2017, GSE99074) purified human cortical microglia chronological aging signature",
        "n_microglia_samples": int(len(matched_cols)),
        "age_min": float(ages.min()),
        "age_median": float(np.median(ages)),
        "age_max": float(ages.max()),
        "n_old_ge75": int(old_mask.sum()),
        "n_young_le60": int(young_mask.sum()),
        "up_in_aged_or_activated": up_age["gene"].tolist(),
        "down_in_aged_or_activated": dn_age["gene"].tolist(),
        "weights_up": {r["gene"]: round(float(r["spearman_rho"]), 4) for _, r in up_age.iterrows()},
        "weights_down": {r["gene"]: round(float(abs(r["spearman_rho"])), 4) for _, r in dn_age.iterrows()},
    }
    print(
        f"[galatro] {len(matched_cols)} microglia samples (ages {int(ages.min())}-{int(ages.max())}, "
        f"n_old={old_mask.sum()}, n_young={young_mask.sum()}), "
        f"top5 up={galatro_sig['up_in_aged_or_activated'][:8]}, top5 down={galatro_sig['down_in_aged_or_activated'][:8]}"
    )
    return galatro_sig


def find_unexpressed_olfactory_gene(raw_pb_dict: Dict[str, pd.Series], decoder_genes: Dict[str, List[str]]) -> str:
    """Pick an olfactory receptor present in kg_sentences.json and k562 decoder with 0 counts in microglia."""
    with open(ASSETS_DIR / "kg_sentences.json", encoding="utf-8") as f:
        kg = json.load(f)
    k562_set = set(decoder_genes["k562"])
    candidates = sorted([g for g in kg.keys() if g.startswith("OR") and g in k562_set])
    for cand in ["OR1A1", "OR2B11", "OR5P3", "OR10H1"] + candidates:
        if cand in kg and cand in k562_set:
            tot = sum(float(pb.get(cand, 0.0)) for pb in raw_pb_dict.values())
            if tot == 0.0:
                print(f"[control] Selected microglia-unexpressed CRISPRi negative control: {cand}")
                return cand
    raise RuntimeError("Could not find unexpressed OR gene in kg_sentences and k562")


def main() -> None:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    decoder_genes = load_decoder_genes()
    pseudobulks, state_meta, extra = process_olah(decoder_genes)
    galatro_sig = process_galatro(extra["ens_to_sym"])
    unexpressed_ctrl = find_unexpressed_olfactory_gene(extra["raw_pb_dict"], decoder_genes)

    # Save pseudobulks as flat npz
    npz_payload = {}
    for state_name, dec_map in pseudobulks.items():
        for dec, vec in dec_map.items():
            npz_payload[f"{state_name}__{dec}"] = vec
    np.savez_compressed(PROC_DIR / "microglia_pseudobulks.npz", **npz_payload)

    # Save zero-expression gene mask per state/decoder for FM2 leakage audit
    zero_expr_genes = {}
    for state_name, raw_s in extra["raw_pb_dict"].items():
        expressed = set(raw_s[raw_s > 0].index)
        zero_expr_genes[state_name] = {
            "n_expressed_protein_coding": len(expressed),
            "expressed_genes_sample": sorted(list(expressed))[:20],
        }
    # Save full expressed gene list per state so 04_analyze_and_plot.py can check exact 0-expression rate
    expressed_by_state = {
        state_name: sorted(list(raw_s[raw_s > 0].index))
        for state_name, raw_s in extra["raw_pb_dict"].items()
    }

    with open(PROC_DIR / "microglia_metadata.json", "w", encoding="utf-8") as f:
        json.dump(
            {
                "states": state_meta,
                "decoder_scales": DECODER_SCALES,
                "unexpressed_crispri_control": unexpressed_ctrl,
                "expressed_counts_summary": zero_expr_genes,
            },
            f,
            indent=2,
        )

    with open(PROC_DIR / "expressed_genes_by_state.json", "w", encoding="utf-8") as f:
        json.dump(expressed_by_state, f)

    with open(PROC_DIR / "signatures.json", "w", encoding="utf-8") as f:
        json.dump(
            {
                "olah_activation": extra["olah_sig"],
                "galatro_aging": galatro_sig,
                "modules": BIOLOGICAL_MODULES,
            },
            f,
            indent=2,
        )

    print(f"[done] Saved processed microglia pseudobulks and signatures to {PROC_DIR}")


if __name__ == "__main__":
    main()
