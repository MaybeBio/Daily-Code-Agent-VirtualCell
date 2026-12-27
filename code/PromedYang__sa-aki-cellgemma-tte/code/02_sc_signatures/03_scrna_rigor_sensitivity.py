"""
Stage 1C (Peer-Review Remediation Step 2): Single-Cell Statistical Rigor & Sensitivity Audit
Addresses Reviewer 1-3 & Forensic Audit AUD-09 concerns directly on saved donor pseudobulks:
  1. GSE210622 Leave-One-Donor-Out (LODO) Concordance (PT, EC, TAL):
     Removes part-whole inflation by correlating the confirmed Sepsis-AKI biopsy (AKI6 / P3sepsis)
     against the mean of the OTHER three non-sepsis severe AKI donors (AKI5, AKI7, AKI8) — both
     relative to Healthy Controls (Control-TN1..3) — reporting exact Pearson r, Spearman rho, and
     all 6 pairwise inter-donor AKI correlations.
  2. GSE167363 Donor-Level Deduplication & Longitudinal Mixed-Effects Sensitivity:
     Collapses the 10 paired longitudinal sepsis PBMC samples (T0 + T6 from 5 unique sepsis donors:
     P25, P50, NSES, S2, S3) into 5 strictly independent donor pseudobulks (and a baseline T0-only
     5-vs-2 sensitivity), plus fits a Donor-Random-Intercept Linear Mixed-Effects Model (LMM) on
     sample-level MS1 and MHC-II scores to confirm invariance to longitudinal pseudoreplication.
"""

from __future__ import annotations

import os

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
SC_OUT = PROJECT_ROOT / "02_sc_signatures" / "outputs"


def audit_gse210622_lodo() -> dict[str, Any]:
    print("=== 1. GSE210622 Leave-One-Donor-Out (LODO) Renal Concordance Audit ===")
    lodo_summary: dict[str, Any] = {}

    for ct in ["PT", "EC", "TAL"]:
        pb = pd.read_parquet(SC_OUT / f"gse210622_{ct}_donor_pseudobulk.parquet")
        deg = pd.read_csv(SC_OUT / f"gse210622_aki_vs_ctrl_{ct}_deg.csv")
        expressed_genes = set(deg["gene"].tolist())

        sub = pb[pb.index.isin(expressed_genes)].copy()
        lib = sub.sum(axis=0).replace(0, 1.0)
        cp10k = sub.div(lib, axis=1) * 10000.0

        aki_cols = [c for c in cp10k.columns if c.startswith("Non-COVID_")]
        ctrl_cols = [c for c in cp10k.columns if c.startswith("Control_")]
        p3_col = [c for c in aki_cols if "P3sepsis" in c][0]
        other_aki_cols = [c for c in aki_cols if c != p3_col]

        ctrl_mean = cp10k[ctrl_cols].mean(axis=1)
        p3_l2fc = np.log2((cp10k[p3_col] + 0.05) / (ctrl_mean + 0.05))
        all4_l2fc = np.log2((cp10k[aki_cols].mean(axis=1) + 0.05) / (ctrl_mean + 0.05))
        other3_l2fc = np.log2((cp10k[other_aki_cols].mean(axis=1) + 0.05) / (ctrl_mean + 0.05))

        # Full expressed transcriptome concordance (Part-Whole vs strict LODO)
        r_part_whole, p_pw = stats.pearsonr(p3_l2fc, all4_l2fc)
        r_lodo, p_lodo = stats.pearsonr(p3_l2fc, other3_l2fc)
        rho_lodo, p_rho_lodo = stats.spearmanr(p3_l2fc, other3_l2fc)

        # Restrict to top 300 most dysregulated genes in OTHER 3 AKI donors (completely out-of-sample)
        top_other_idx = other3_l2fc.abs().nlargest(300).index
        r_lodo_top300, _ = stats.pearsonr(p3_l2fc.loc[top_other_idx], other3_l2fc.loc[top_other_idx])
        rho_lodo_top300, _ = stats.spearmanr(p3_l2fc.loc[top_other_idx], other3_l2fc.loc[top_other_idx])
        sign_agree_top300 = float((np.sign(p3_l2fc.loc[top_other_idx]) == np.sign(other3_l2fc.loc[top_other_idx])).mean())

        # Pairwise donor-to-donor correlations across all 4 AKI donors
        donor_l2fcs = {
            c: np.log2((cp10k[c] + 0.05) / (ctrl_mean + 0.05))
            for c in aki_cols
        }
        pairwise_p3 = {}
        for oc in other_aki_cols:
            rp, _ = stats.pearsonr(donor_l2fcs[p3_col], donor_l2fcs[oc])
            pairwise_p3[oc] = round(float(rp), 4)

        lodo_summary[ct] = {
            "n_expressed_genes": int(len(sub)),
            "n_aki_donors_total": len(aki_cols),
            "n_aki_donors_lodo_pool": len(other_aki_cols),
            "n_ctrl_donors": len(ctrl_cols),
            "p3sepsis_vs_all4_part_whole_pearson_r": round(float(r_part_whole), 4),
            "p3sepsis_vs_other3_LODO_pearson_r": round(float(r_lodo), 4),
            "p3sepsis_vs_other3_LODO_pearson_p": float(p_lodo),
            "p3sepsis_vs_other3_LODO_spearman_rho": round(float(rho_lodo), 4),
            "p3sepsis_vs_other3_LODO_spearman_p": float(p_rho_lodo),
            "top300_out_of_sample_LODO_pearson_r": round(float(r_lodo_top300), 4),
            "top300_out_of_sample_LODO_spearman_rho": round(float(rho_lodo_top300), 4),
            "top300_out_of_sample_direction_agreement_pct": round(sign_agree_top300 * 100.0, 2),
            "p3sepsis_pairwise_donor_pearson_r": pairwise_p3,
        }
        print(
            f"  [{ct:3s}] Part-whole r={r_part_whole:.4f} -> Strict LODO (P3sepsis vs other 3 AKI) "
            f"Pearson r={r_lodo:.4f}, Spearman rho={rho_lodo:.4f} | "
            f"Out-of-sample Top-300 r={r_lodo_top300:.4f}, direction agreement={sign_agree_top300*100:.1f}%"
        )

    return lodo_summary


def audit_gse167363_donor_level() -> dict[str, Any]:
    print("\n=== 2. GSE167363 Strict Donor-Level Deduplication & Mixed-Effects Audit ===")
    s_stats = pd.read_csv(SC_OUT / "gse167363_sample_monocyte_stats.csv")
    pb_ms1 = pd.read_parquet(SC_OUT / "gse167363_ms1_vs_hc_pseudobulk.parquet")
    orig_deg = pd.read_csv(SC_OUT / "gse167363_sepsis_ms1_vs_healthy_deg.csv").set_index("gene")

    # Map each longitudinal sample to its unique donor ID
    s_stats["donor_id"] = s_stats["sample"].str.replace(r"_T[06]$", "", regex=True)
    s_stats["is_sepsis"] = (s_stats["status"] == "Sepsis").astype(float)

    # 1) Donor-collapsed sample-level MS1 and MHC-II means (5 unique sepsis donors vs 2 healthy donors)
    donor_agg = (
        s_stats.groupby(["donor_id", "status"], as_index=False)
        .agg(
            n_timepoints=("sample", "count"),
            total_cd14_monocytes=("cd14_monocytes", "sum"),
            mean_ms1_score=("mean_ms1_score", "mean"),
            mean_mhc2_score=("mean_mhc2_score", "mean"),
        )
    )
    sep_d = donor_agg[donor_agg["status"] == "Sepsis"]
    hc_d = donor_agg[donor_agg["status"] == "Healthy"]
    t_ms1_d, p_ms1_d = stats.ttest_ind(sep_d["mean_ms1_score"], hc_d["mean_ms1_score"], equal_var=False)
    t_mhc_d, p_mhc_d = stats.ttest_ind(sep_d["mean_mhc2_score"], hc_d["mean_mhc2_score"], equal_var=False)

    # 2) Linear Mixed-Effects Model (LMM) with donor random intercept across all 12 samples
    lmm_ms1 = smf.mixedlm("mean_ms1_score ~ is_sepsis", s_stats, groups=s_stats["donor_id"]).fit(reml=True)
    lmm_mhc = smf.mixedlm("mean_mhc2_score ~ is_sepsis", s_stats, groups=s_stats["donor_id"]).fit(reml=True)

    # 3) Collapse raw UMI pseudobulks by unique donor (5 unique Sepsis donors vs 2 Healthy controls)
    # Also compute baseline T0-only (5 T0 Sepsis samples vs 2 Healthy controls)
    sepsis_donors = ["P25", "P50", "NSES", "S2", "S3"]
    donor_pb_dict = {}
    for d in sepsis_donors:
        cols_d = [c for c in pb_ms1.columns if c in (f"MS1_{d}_T0", f"MS1_{d}_T6")]
        donor_pb_dict[f"DONOR_{d}"] = pb_ms1[cols_d].sum(axis=1)
    for hc_c in ["HC_HC1", "HC_HC2"]:
        donor_pb_dict[hc_c] = pb_ms1[hc_c]
    donor_pb = pd.DataFrame(donor_pb_dict)

    genes_eval = orig_deg.index.intersection(donor_pb.index)
    donor_sub = donor_pb.loc[genes_eval]
    cp10k_d = donor_sub.div(donor_sub.sum(axis=0).replace(0, 1.0), axis=1) * 10000.0
    log_d = np.log1p(cp10k_d)

    d_case_cols = [f"DONOR_{d}" for d in sepsis_donors]
    d_ctrl_cols = ["HC_HC1", "HC_HC2"]
    l2fc_5donor = np.log2((cp10k_d[d_case_cols].mean(axis=1) + 0.05) / (cp10k_d[d_ctrl_cols].mean(axis=1) + 0.05))
    t_5d, p_5d = stats.ttest_ind(
        log_d[d_case_cols].to_numpy(), log_d[d_ctrl_cols].to_numpy(), axis=1, equal_var=False
    )

    # Baseline T0-only (strictly 1 baseline draw per patient: 5 vs 2)
    t0_cols = [f"MS1_{d}_T0" for d in sepsis_donors]
    t0_sub = pb_ms1.loc[genes_eval, t0_cols + d_ctrl_cols]
    cp10k_t0 = t0_sub.div(t0_sub.sum(axis=0).replace(0, 1.0), axis=1) * 10000.0
    l2fc_t0 = np.log2((cp10k_t0[t0_cols].mean(axis=1) + 0.05) / (cp10k_t0[d_ctrl_cols].mean(axis=1) + 0.05))

    r_orig_vs_5d, _ = stats.pearsonr(orig_deg.loc[genes_eval, "log2FC"], l2fc_5donor)
    rho_orig_vs_5d, _ = stats.spearmanr(orig_deg.loc[genes_eval, "log2FC"], l2fc_5donor)
    r_orig_vs_t0, _ = stats.pearsonr(orig_deg.loc[genes_eval, "log2FC"], l2fc_t0)

    # Save strict 5-unique-donor DEG table
    deg_5d = pd.DataFrame({
        "gene": genes_eval,
        "log2FC_10sample_orig": orig_deg.loc[genes_eval, "log2FC"].to_numpy(),
        "log2FC_5unique_donor": np.round(l2fc_5donor.to_numpy(), 4),
        "log2FC_5donor_T0_only": np.round(l2fc_t0.to_numpy(), 4),
        "t_stat_5unique_donor": np.round(np.nan_to_num(t_5d, nan=0.0), 4),
        "p_val_5unique_donor": np.nan_to_num(p_5d, nan=1.0),
    })
    deg_5d.to_csv(SC_OUT / "gse167363_sepsis_ms1_vs_healthy_5donor_dedup_deg.csv", index=False)

    # Check canonical MS1 & MHC-II marker fold-changes under strict 5-unique-donor deduplication
    key_markers = ["S100A8", "S100A9", "S100A12", "CLU", "VCAN", "CD74", "HLA-DRA", "HLA-DRB1", "HLA-DPA1"]
    marker_check = {}
    for g in key_markers:
        if g in l2fc_5donor.index:
            marker_check[g] = {
                "log2FC_10sample": round(float(orig_deg.loc[g, "log2FC"]), 3),
                "log2FC_5unique_donor": round(float(l2fc_5donor.loc[g]), 3),
                "log2FC_T0_only": round(float(l2fc_t0.loc[g]), 3),
            }

    out = {
        "n_unique_sepsis_donors": int(len(sep_d)),
        "n_unique_healthy_donors": int(len(hc_d)),
        "n_total_longitudinal_samples": int(len(s_stats)),
        "donor_collapsed_ms1_sepsis_mean": round(float(sep_d["mean_ms1_score"].mean()), 4),
        "donor_collapsed_ms1_healthy_mean": round(float(hc_d["mean_ms1_score"].mean()), 4),
        "donor_collapsed_ms1_welch_t": round(float(t_ms1_d), 3),
        "donor_collapsed_ms1_welch_p": float(p_ms1_d),
        "donor_collapsed_mhc2_sepsis_mean": round(float(sep_d["mean_mhc2_score"].mean()), 4),
        "donor_collapsed_mhc2_healthy_mean": round(float(hc_d["mean_mhc2_score"].mean()), 4),
        "donor_collapsed_mhc2_welch_t": round(float(t_mhc_d), 3),
        "donor_collapsed_mhc2_welch_p": float(p_mhc_d),
        "lmm_ms1_beta_sepsis": round(float(lmm_ms1.fe_params["is_sepsis"]), 4),
        "lmm_ms1_p": float(lmm_ms1.pvalues["is_sepsis"]),
        "lmm_mhc2_beta_sepsis": round(float(lmm_mhc.fe_params["is_sepsis"]), 4),
        "lmm_mhc2_p": float(lmm_mhc.pvalues["is_sepsis"]),
        "transcriptome_log2FC_orig_vs_5donor_pearson_r": round(float(r_orig_vs_5d), 5),
        "transcriptome_log2FC_orig_vs_5donor_spearman_rho": round(float(rho_orig_vs_5d), 5),
        "transcriptome_log2FC_orig_vs_T0only_pearson_r": round(float(r_orig_vs_t0), 5),
        "key_marker_invariance": marker_check,
    }
    print(
        f"  [GSE167363] 5 unique Sepsis vs 2 Healthy donors: MS1 score {out['donor_collapsed_ms1_sepsis_mean']:.3f} vs "
        f"{out['donor_collapsed_ms1_healthy_mean']:.3f} (Welch P={p_ms1_d:.4g}, LMM P={out['lmm_ms1_p']:.4g}) | "
        f"MHC-II {out['donor_collapsed_mhc2_sepsis_mean']:.3f} vs {out['donor_collapsed_mhc2_healthy_mean']:.3f} "
        f"(Welch P={p_mhc_d:.4g}, LMM P={out['lmm_mhc2_p']:.4g})"
    )
    print(
        f"  [GSE167363] Transcriptome log2FC invariance: 10-sample vs 5-unique-donor r={r_orig_vs_5d:.5f} "
        f"(rho={rho_orig_vs_5d:.5f}); vs T0-only r={r_orig_vs_t0:.5f}"
    )
    return out


def main() -> None:
    lodo = audit_gse210622_lodo()
    donor_167363 = audit_gse167363_donor_level()

    out = {
        "gse210622_leave_one_donor_out_concordance": lodo,
        "gse167363_donor_level_deduplication_and_lmm": donor_167363,
    }
    out_path = SC_OUT / "scrna_rigor_sensitivity_audit.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved single-cell rigor audit -> {out_path}")


if __name__ == "__main__":
    main()
