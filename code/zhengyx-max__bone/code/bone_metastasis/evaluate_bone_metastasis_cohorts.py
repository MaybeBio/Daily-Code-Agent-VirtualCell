#!/usr/bin/env python3
"""Evaluate parameter-frozen dual-axis orthogonal gating across surgical adult solid-tumor bone metastases (GSE266330 breast, lung, renal, esophageal + healthy bone marrow controls; GSE202813 renal bone metastases) and bone-niche benchmarks."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "4"

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import DATA_ROOT, OUTPUT_ROOT, resolve_data_path
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr, wilcoxon, mannwhitneyu, rankdata

ROOT = DATA_ROOT
OUT = OUTPUT_ROOT / "bone_metastasis"
OUT.mkdir(parents=True, exist_ok=True)

A15 = [
    "CSTB", "CTSD", "CD63", "CTSB", "BRI3", "LGALS1", "GAPDH", "ASAH1",
    "S100A11", "TMSB10", "CTSS", "IFITM3", "CD68", "PLD3", "FCGR3A",
]
B5 = ["APOC1", "APOE", "SPP1", "GPNMB", "LGALS3"]
MHCII6 = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CIITA"]
PROGRAM_EXCLUDE = set(A15 + B5 + MHCII6)

MODULES = {
    "A15": A15,
    "B5": B5,
    "MHCII6": MHCII6,
    "Lyso_vATPase_NonA15": [
        "ATP6V0D2", "ATP6V1A", "ATP6V1B2", "ATP6V0C", "ATP6V1F", "ATP6V0A1",
        "LAMP1", "LAMP2", "LIPA", "NPC1", "NPC2", "HEXA", "GLA", "MCOLN1", "GBA", "SCARB2",
    ],
    "Lipid_Efflux_NonB5": [
        "ABCA1", "ABCG1", "CD36", "SCARB1", "TREM2", "TYROBP", "MSR1",
        "OLR1", "LPL", "FABP5", "PLIN2", "NR1H3",
    ],
    "OC_Machinery": ["CTSK", "ACP5", "MMP9", "CA2", "DCSTAMP", "TCIRG1"],
    "IFNG_Response_NonMHCII": [
        "GBP1", "GBP2", "CXCL9", "CXCL10", "STAT1", "IRF1", "TAP1", "TAP2", "PSMB8", "PSMB9", "B2M",
    ],
    "Hypoxia_Glycolysis_NonGAPDH": [
        "SLC2A1", "HK2", "PFKFB3", "LDHA", "PGK1", "ENO1", "VEGFA", "ADM", "ERO1A", "NDRG1", "BNIP3",
    ],
    "UPR_ER_Stress": ["HSPA5", "HSP90B1", "CALR", "PDIA4", "ATF4", "DDIT3", "XBP1"],
}


def partial_spearman_two_cov(x, y, c1, c2):
    rx = rankdata(x).astype(np.float64)
    ry = rankdata(y).astype(np.float64)
    z1 = rankdata(c1).astype(np.float64)
    z2 = rankdata(c2).astype(np.float64)
    Z = np.column_stack([np.ones(len(rx)), z1, z2])
    bx, *_ = np.linalg.lstsq(Z, rx, rcond=None)
    by, *_ = np.linalg.lstsq(Z, ry, rcond=None)
    ex = rx - Z @ bx
    ey = ry - Z @ by
    d = np.sqrt(np.sum(ex * ex) * np.sum(ey * ey))
    return float(np.sum(ex * ey) / d) if d > 1e-12 else np.nan


def get_symbol_lookup(adata):
    var = adata.var.copy()
    sym_col = None
    for cand in ["recorded_symbol_upper", "gene_symbols", "gene_symbol", "feature_name", "symbol", "gene"]:
        if cand in var.columns:
            sym_col = cand
            break
    if sym_col is not None:
        syms = var[sym_col].astype(str).str.strip().str.upper().to_numpy()
    else:
        syms = pd.Index(adata.var_names).astype(str).str.strip().str.upper().to_numpy()

    if "feature_types" in var.columns:
        is_rna = var["feature_types"].astype(str).str.contains("Gene Expression|RNA", case=False, na=True).to_numpy()
    elif "is_recorded_RNA" in var.columns:
        is_rna = var["is_recorded_RNA"].astype(str).str.lower().eq("true").to_numpy()
    else:
        is_rna = np.ones(len(syms), dtype=bool)

    counts = pd.Series(syms[is_rna]).value_counts()
    uniq = set(counts[counts == 1].index)
    g2i = {syms[j]: j for j in np.where(is_rna)[0] if syms[j] in uniq}
    mt_idx = [j for j in np.where(is_rna)[0] if syms[j].startswith("MT-")]
    rna_idx = np.where(is_rna)[0]
    return g2i, rna_idx, mt_idx


def extract_logcp10k_subset(adata, cell_mask_or_idx):
    g2i_orig, rna_idx, mt_idx = get_symbol_lookup(adata)
    X_sub = adata.X[cell_mask_or_idx, :]
    X_sub = X_sub.tocsr() if sp.issparse(X_sub) else sp.csr_matrix(X_sub)
    tot = np.asarray(X_sub[:, rna_idx].sum(axis=1)).ravel().astype(np.float64)
    mt_sum = np.asarray(X_sub[:, mt_idx].sum(axis=1)).ravel().astype(np.float64) if mt_idx else np.zeros(X_sub.shape[0])
    mt_pct = np.where(tot > 0, 100.0 * mt_sum / tot, 0.0)

    genes_sorted = sorted(g2i_orig.keys())
    col_idx = [g2i_orig[g] for g in genes_sorted]
    X_u = X_sub[:, col_idx].tocsr().astype(np.float64)
    inv_tot = np.where(tot > 0, 10000.0 / tot, 0.0)
    X_norm = sp.diags(inv_tot) @ X_u
    X_norm.data = np.log1p(X_norm.data)
    g2u = {g: i for i, g in enumerate(genes_sorted)}
    return X_norm, genes_sorted, g2u, tot, mt_pct, X_u


def run_caliper_null_a15_b5(X_norm, genes_sorted, g2u, tot, mt_pct, n_draws=1000, seed=42):
    rng = np.random.default_rng(seed)
    a_idx = [g2u[g] for g in A15 if g in g2u]
    b_idx = [g2u[g] for g in B5 if g in g2u]
    if len(a_idx) < 12 or len(b_idx) < 4:
        return None
    a_score = np.asarray(X_norm[:, a_idx].mean(axis=1)).ravel()
    b_score = np.asarray(X_norm[:, b_idx].mean(axis=1)).ravel()
    log_u = np.log1p(tot)
    obs_raw = float(spearmanr(a_score, b_score).statistic)
    obs_adj = partial_spearman_two_cov(a_score, b_score, log_u, mt_pct)

    mean_expr = np.asarray(X_norm.mean(axis=0)).ravel()
    det_frac = np.asarray((X_norm > 0).mean(axis=0)).ravel()
    elig_mask = np.array([(g not in PROGRAM_EXCLUDE) and (det_frac[i] > 0.01) for i, g in enumerate(genes_sorted)])
    elig_idx = np.where(elig_mask)[0]

    mu_s = (mean_expr - mean_expr[elig_idx].mean()) / max(mean_expr[elig_idx].std(), 1e-8)
    df_s = (det_frac - det_frac[elig_idx].mean()) / max(det_frac[elig_idx].std(), 1e-8)
    pools = []
    for j in a_idx:
        d2 = (mu_s[elig_idx] - mu_s[j]) ** 2 + (df_s[elig_idx] - df_s[j]) ** 2
        nn = elig_idx[np.argsort(d2)[:45]]
        pools.append(nn)

    union_genes = sorted(set(np.concatenate(pools).tolist()))
    u_map = {orig_j: k for k, orig_j in enumerate(union_genes)}
    X_pool = X_norm[:, union_genes].toarray()
    mapped_pools = [np.array([u_map[j] for j in p], dtype=int) for p in pools]

    rb = rankdata(b_score).astype(np.float64)
    z1 = rankdata(log_u).astype(np.float64)
    z2 = rankdata(mt_pct).astype(np.float64)
    Z = np.column_stack([np.ones(len(rb)), z1, z2])
    Qt, _ = np.linalg.qr(Z)
    eb = rb - Qt @ (Qt.T @ rb)
    eb_norm = np.linalg.norm(eb)
    rb_c = rb - rb.mean()
    rb_c_norm = np.linalg.norm(rb_c)

    null_raw = np.empty(n_draws, dtype=np.float64)
    null_adj = np.empty(n_draws, dtype=np.float64)
    for d in range(n_draws):
        chosen = [int(rng.choice(mp)) for mp in mapped_pools]
        sc = X_pool[:, chosen].mean(axis=1)
        rsc = rankdata(sc).astype(np.float64)
        rsc_c = rsc - rsc.mean()
        null_raw[d] = float((rsc_c @ rb_c) / max(np.linalg.norm(rsc_c) * rb_c_norm, 1e-12))
        esc = rsc - Qt @ (Qt.T @ rsc)
        null_adj[d] = float((esc @ eb) / max(np.linalg.norm(esc) * eb_norm, 1e-12))

    return {
        "obs_raw": obs_raw,
        "obs_adj": obs_adj,
        "null_raw_med": float(np.median(null_raw)),
        "null_raw_q95": float(np.quantile(null_raw, 0.95)),
        "null_adj_med": float(np.median(null_adj)),
        "null_adj_q05": float(np.quantile(null_adj, 0.05)),
        "null_adj_q95": float(np.quantile(null_adj, 0.95)),
        "emp_p_adj": float((1 + np.sum(null_adj >= obs_adj)) / (n_draws + 1)),
        "exceeds_null_med_adj": bool(obs_adj > np.median(null_adj)),
        "exceeds_null_q95_adj": bool(obs_adj > np.quantile(null_adj, 0.95)),
    }


def eval_gse266330():
    print("\n================ 1. GSE266330 Multi-Cancer Bone Metastasis ================")
    rev = pd.read_csv(ROOT / "bone_metastasis/manifests/strict_myeloid_subset.tsv.gz", sep="\t", low_memory=False)
    rev = rev[rev["dataset_id"] == "GSE266330"].copy()
    pt_meta = pd.read_csv(ROOT / "bone_metastasis/manifests/bone_metastasis_patient_table.tsv", sep="\t")
    pt_meta["patient_id"] = "GSE266330:" + pt_meta["patient.id"].astype(str)
    pt_dedup = pt_meta.drop_duplicates("patient_id")[["patient_id", "cancer.id", "cancer", "cancer subtype", "Anatomy", "Lesion", "tissue.origin"]]
    rev = rev.merge(pt_dedup, on="patient_id", how="left")

    cell_records = []
    for sample_id, grp in rev.groupby("sample_id", sort=False):
        h5_path = resolve_data_path(grp["input_counts_path"].iloc[0])
        ad_s = ad.read_h5ad(h5_path)
        obs_names = pd.Index(ad_s.obs_names).astype(str)
        barcodes = grp["cell_id"].str.split(":", n=1).str[1].to_numpy()
        idx = obs_names.get_indexer(grp["cell_id"].to_numpy()) if obs_names[0].startswith("GSM") else obs_names.get_indexer(barcodes)
        assert (idx >= 0).all(), f"Unmatched barcodes in {sample_id}"
        X_norm, genes_sorted, g2u, tot, mt_pct, _ = extract_logcp10k_subset(ad_s, idx)
        sub_df = grp[[
            "cell_id", "sample_id", "patient_id", "clinical_eligibility_review",
            "cancer.id", "cancer", "Anatomy", "Lesion", "tissue.origin",
            "low_label", "high_label", "marrow_label",
            "macrophage_like_marker_support", "monocyte_like_marker_support",
            "osteoclast_like_cluster_supported_candidate"
        ]].copy().reset_index(drop=True)
        sub_df["total_counts"] = tot
        sub_df["mt_pct"] = mt_pct
        for mname, gl in MODULES.items():
            gi = [g2u[g] for g in gl if g in g2u]
            sub_df[mname] = np.asarray(X_norm[:, gi].mean(axis=1)).ravel() if gi else np.nan
        cell_records.append((sub_df, X_norm, genes_sorted, g2u))

    all_cells = pd.concat([t[0] for t in cell_records], ignore_index=True)
    all_cells.to_csv(OUT / "gse266330_strict_myeloid_scored_cells.tsv.gz", sep="\t", index=False)

    common_genes = sorted(set.intersection(*[set(t[2]) for t in cell_records]))
    X_blocks = [X_n[:, [g2u[g] for g in common_genes]] for _, X_n, _, g2u in cell_records]
    X_all = sp.vstack(X_blocks, format="csr")
    g2u_all = {g: i for i, g in enumerate(common_genes)}

    mac_mask = all_cells["macrophage_like_marker_support"].astype(str).eq("True").to_numpy()

    pt_rows = []
    for pid, grp in all_cells[mac_mask].groupby("patient_id", sort=False):
        elig = grp["clinical_eligibility_review"].iloc[0]
        cancer = grp["cancer"].iloc[0]
        if len(grp) < 25:
            continue
        r_idx = grp.index.to_numpy()
        null_res = run_caliper_null_a15_b5(
            X_all[r_idx], common_genes, g2u_all,
            grp["total_counts"].to_numpy(), grp["mt_pct"].to_numpy(),
            n_draws=1000, seed=100 + len(pt_rows)
        )
        log_u = np.log1p(grp["total_counts"].to_numpy())
        mt_p = grp["mt_pct"].to_numpy()
        b5_mh_raw = float(spearmanr(grp["B5"], grp["MHCII6"]).statistic)
        b5_mh_adj = partial_spearman_two_cov(grp["B5"].to_numpy(), grp["MHCII6"].to_numpy(), log_u, mt_p)

        b5_hi = grp[grp["B5"] >= grp["B5"].median()]
        lu_hi = np.log1p(b5_hi["total_counts"].to_numpy())
        mt_hi = b5_hi["mt_pct"].to_numpy()
        mh_hi = b5_hi["MHCII6"].to_numpy()
        hyp_r = partial_spearman_two_cov(b5_hi["Hypoxia_Glycolysis_NonGAPDH"].to_numpy(), mh_hi, lu_hi, mt_hi) if len(b5_hi) >= 15 else np.nan
        er_r = partial_spearman_two_cov(b5_hi["UPR_ER_Stress"].to_numpy(), mh_hi, lu_hi, mt_hi) if len(b5_hi) >= 15 else np.nan
        ifn_r = partial_spearman_two_cov(b5_hi["IFNG_Response_NonMHCII"].to_numpy(), mh_hi, lu_hi, mt_hi) if len(b5_hi) >= 15 else np.nan
        lyso_r = partial_spearman_two_cov(b5_hi["Lyso_vATPase_NonA15"].to_numpy(), mh_hi, lu_hi, mt_hi) if len(b5_hi) >= 15 else np.nan
        lip_r = partial_spearman_two_cov(b5_hi["Lipid_Efflux_NonB5"].to_numpy(), mh_hi, lu_hi, mt_hi) if len(b5_hi) >= 15 else np.nan

        pt_rows.append({
            "patient_id": pid,
            "cancer_id": grp["cancer.id"].iloc[0],
            "cancer": cancer,
            "anatomy": grp["Anatomy"].iloc[0],
            "lesion": grp["Lesion"].iloc[0],
            "tissue_origin": grp["tissue.origin"].iloc[0],
            "eligibility": elig,
            "n_mac": len(grp),
            **(null_res or {}),
            "b5_mhcii_raw": b5_mh_raw,
            "b5_mhcii_adj": b5_mh_adj,
            "b5hi_hypoxia_vs_mhcii_adj": hyp_r,
            "b5hi_erstress_vs_mhcii_adj": er_r,
            "b5hi_ifng_vs_mhcii_adj": ifn_r,
            "b5hi_lyso_vs_mhcii_adj": lyso_r,
            "b5hi_lipid_vs_mhcii_adj": lip_r,
            "mean_A15": float(grp["A15"].mean()),
            "mean_B5": float(grp["B5"].mean()),
            "mean_MHCII6": float(grp["MHCII6"].mean()),
        })
    df_pt = pd.DataFrame(pt_rows)
    df_pt.to_csv(OUT / "gse266330_patient_dual_axis_metrics.tsv", sep="\t", index=False)

    pair_rows = []
    for pid, grp in all_cells[all_cells["clinical_eligibility_review"] == "bone_site_recorded_provisional"].groupby("patient_id"):
        g_mac = grp[grp["macrophage_like_marker_support"].astype(str) == "True"]
        g_mon = grp[(grp["monocyte_like_marker_support"].astype(str) == "True") & (grp["macrophage_like_marker_support"].astype(str) != "True")]
        if len(g_mac) >= 30 and len(g_mon) >= 20:
            r_mac = float(spearmanr(g_mac["A15"], g_mac["B5"]).statistic)
            r_mon = float(spearmanr(g_mon["A15"], g_mon["B5"]).statistic)
            pair_rows.append({
                "patient_id": pid, "cancer": grp["cancer"].iloc[0],
                "n_mon": len(g_mon), "n_mac": len(g_mac),
                "rho_mon": r_mon, "rho_mac": r_mac, "delta_rho": r_mac - r_mon,
                "B5_mon": float(g_mon["B5"].mean()), "B5_mac": float(g_mac["B5"].mean()),
                "A15_mon": float(g_mon["A15"].mean()), "A15_mac": float(g_mac["A15"].mean()),
            })
    pd.DataFrame(pair_rows).to_csv(OUT / "gse266330_paired_mono_to_tam.tsv", sep="\t", index=False)


def eval_gse143791():
    print("\n================ 2. GSE143791 Prostate Cancer Bone Metastasis ================")
    comp_path = ROOT / "bone_metastasis/readiness/author_cell_comparison.tsv.gz"
    if not comp_path.exists():
        return
    comp = pd.read_csv(comp_path, sep="\t", low_memory=False)
    myeloid_labels = {"Mono1", "Mono2", "Mono3", "TIM", "TAM", "Osteoclasts"}
    sub = comp[comp["author_label"].isin(myeloid_labels)].copy()

    prefix = sub["source_cell_id"].str.split("_", n=1).str[0]
    sub["donor"] = prefix.str.split("-", n=1).str[0]
    sub["site"] = prefix.str.split("-", n=1).str[1]

    recs = []
    for sample_id, grp in sub.groupby("sample_id", sort=False):
        h5_p = ROOT / "bone_metastasis/annotated_cohorts" / sample_id / "review_counts.h5ad"
        if not h5_p.exists():
            continue
        ad_s = ad.read_h5ad(h5_p)
        obs_n = pd.Index(ad_s.obs_names).astype(str)
        idx = obs_n.get_indexer(grp["cell_id"].to_numpy()) if obs_n[0].startswith("GSM") else obs_n.get_indexer(grp["source_cell_id"].to_numpy())
        valid = idx >= 0
        grp_v = grp.iloc[valid].copy().reset_index(drop=True)
        X_norm, _, g2u, tot, mt_pct, _ = extract_logcp10k_subset(ad_s, idx[valid])
        grp_v["total_counts"] = tot
        grp_v["mt_pct"] = mt_pct
        for mname, gl in MODULES.items():
            gi = [g2u[g] for g in gl if g in g2u]
            grp_v[mname] = np.asarray(X_norm[:, gi].mean(axis=1)).ravel() if gi else np.nan
        recs.append(grp_v)
    if not recs:
        return
    df14 = pd.concat(recs, ignore_index=True)
    df14.to_csv(OUT / "gse143791_author_myeloid_scored.tsv.gz", sep="\t", index=False)

    grad_rows = []
    for donor, g in df14[df14["donor"].str.startswith("BMET")].groupby("donor"):
        row = {"donor": donor}
        for site in ["Distal", "Involved", "Tumor"]:
            gs = g[g["site"] == site]
            row[f"n_{site}"] = len(gs)
            if len(gs) >= 20:
                row[f"rho_AB_{site}"] = float(spearmanr(gs["A15"], gs["B5"]).statistic)
                row[f"rho_AB_adj_{site}"] = partial_spearman_two_cov(gs["A15"].to_numpy(), gs["B5"].to_numpy(), np.log1p(gs["total_counts"].to_numpy()), gs["mt_pct"].to_numpy())
                row[f"B5_{site}"] = float(gs["B5"].mean())
                row[f"A15_{site}"] = float(gs["A15"].mean())
        g_dist_mono = g[(g["site"] == "Distal") & (g["author_label"].isin(["Mono1", "Mono2", "Mono3"]))]
        g_tum_tam = g[(g["site"] == "Tumor") & (g["author_label"].isin(["TAM", "TIM"]))]
        if len(g_dist_mono) >= 20 and len(g_tum_tam) >= 20:
            row["rho_Distal_Mono"] = float(spearmanr(g_dist_mono["A15"], g_dist_mono["B5"]).statistic)
            row["rho_Tumor_TAM_TIM"] = float(spearmanr(g_tum_tam["A15"], g_tum_tam["B5"]).statistic)
            row["delta_rho_DistMono_to_TumTAM"] = row["rho_Tumor_TAM_TIM"] - row["rho_Distal_Mono"]
            row["B5_Distal_Mono"] = float(g_dist_mono["B5"].mean())
            row["B5_Tumor_TAM_TIM"] = float(g_tum_tam["B5"].mean())
        grad_rows.append(row)
    pd.DataFrame(grad_rows).to_csv(OUT / "gse143791_paired_spatial_gradient.tsv", sep="\t", index=False)


def eval_gse202813_and_gctb():
    print("\n================ 3. GSE202813 (RCC Bone Met) & GSE149201 (Giant Cell Tumor of Bone) ================")
    exp = pd.read_csv(ROOT / "scfoundation_inputs/bone_metastasis_embeddings/cell_axis.tsv.gz", sep="\t", low_memory=False)
    exp = exp[exp["resource_id"].isin(["GSE202813", "GSE149201"])].copy()

    recs = []
    for h5_str, grp in exp.groupby("native_unique_counts_path", sort=False):
        ad_s = ad.read_h5ad(resolve_data_path(h5_str))
        rows = grp["native_unique_h5ad_row"].to_numpy(dtype=int)
        X_norm, _, g2u, _, _, _ = extract_logcp10k_subset(ad_s, rows)
        g_sub = grp[[
            "embedding_row", "cell_id", "resource_id", "library_id", "patient_key",
            "tissue_site", "observed_supported_myeloid_subtype", "native_total_RNA_counts", "native_recorded_MT_percent"
        ]].copy().reset_index(drop=True)
        for mname, gl in MODULES.items():
            gi = [g2u[g] for g in gl if g in g2u]
            g_sub[mname] = np.asarray(X_norm[:, gi].mean(axis=1)).ravel() if gi else np.nan
        recs.append(g_sub)
    df_e = pd.concat(recs, ignore_index=True)
    df_e.to_csv(OUT / "gse202813_gse149201_scored.tsv.gz", sep="\t", index=False)


if __name__ == "__main__":
    eval_gse266330()
    eval_gse143791()
    eval_gse202813_and_gctb()
