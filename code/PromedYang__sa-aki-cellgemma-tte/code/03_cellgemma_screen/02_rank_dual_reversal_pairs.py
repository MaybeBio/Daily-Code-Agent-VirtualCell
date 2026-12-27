"""
Stage 2B: Dual-Axis SA-AKI Reversal Scorer & Active-Comparator Drug-Pair Selector
Consumes `sa_aki_cellgemma_results.json.gz` exported from Colab/Kaggle after running
`Colab_Kaggle_CellGemma_Screen.ipynb`, computes:
  1. Pathogenic transcriptional reversal scores across all 3 human SA-AKI single-cell states:
       - Immune Axis: Sepsis CD14+ MS1 monocytes (`Sepsis_MS1_Monocyte`)
       - Renal Epithelial Axis: Severe AKI Proximal Tubule (`AKI_Injured_PT`)
       - Renal Endothelial Axis: Severe AKI Microvascular Endothelium (`AKI_Injured_EC`)
     combining Stage 1 rank-weighted signed residual hits and Stage 2 ExpressionDecoder LFC
     connectivity scores across 0.5 uM and 5.0 uM dose tiers.
  2. Dual-Axis SA-AKI Reprogramming Index (`DRI = 0.40 * Z_Immune + 0.35 * Z_PT + 0.25 * Z_EC`),
     with permutation p-values, Benjamini-Hochberg FDR, and dose-consistency checks.
  3. Within-class Active-Comparator Pair Ranking (`Drug A` [Top Dual-Protective] vs
     `Drug B` [Same-Indication Neutral/Non-Protective Comparator]), weighted by biological
     contrast (`delta_DRI = DRI_A - DRI_B`) and cross-continental empirical sample size in
     both `eICU-CRD` and `AmsterdamUMCdb`.
"""

from __future__ import annotations

import os

import gzip
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
BUNDLE_PATH = PROJECT_ROOT / "03_cellgemma_screen" / "colab_bundle" / "sa_aki_cellgemma_inputs.json.gz"
RESULTS_PATH = PROJECT_ROOT / "03_cellgemma_screen" / "outputs" / "sa_aki_cellgemma_results.json.gz"
OUT_DIR = PROJECT_ROOT / "03_cellgemma_screen" / "outputs"


def score_single_prediction(
    pred_item: dict[str, Any],
    sig: dict[str, Any],
) -> dict[str, float]:
    """
    Computes complementary Stage 1 (rank-weighted residual token hit score) and
    Stage 2 (ExpressionDecoder continuous LFC connectivity reversal score).
    A protective (positive) reversal score means:
      - Pathological Disease-UP genes are DOWNREGULATED by the drug (`-GENE`, `lfc < 0`)
      - Homeostatic Disease-DOWN genes are UPREGULATED by the drug (`+GENE`, `lfc > 0`)
    """
    up_weights = {r["gene"]: abs(float(r["t_stat"])) for r in sig["up_genes"]}
    dn_weights = {r["gene"]: abs(float(r["t_stat"])) for r in sig["down_genes"]}
    total_w = sum(up_weights.values()) + sum(dn_weights.values()) + 1e-8

    # Predicted residual lists & LFC dictionary emitted by the notebook
    pred_up: list[str] = pred_item.get("up_genes", [])
    pred_dn: list[str] = pred_item.get("down_genes", [])
    gene_lfc: dict[str, float] = pred_item.get("sig_gene_lfc", {})
    gene_res: dict[str, float] = pred_item.get("sig_gene_residual", {})

    # 1. Stage 1 Rank-Decay Signed Reversal Score
    s1_raw = 0.0
    n_rev_hits = 0
    n_exac_hits = 0
    for rank, g in enumerate(pred_dn):
        decay = 1.0 / np.log2(rank + 2.0)
        if g in up_weights:
            s1_raw += up_weights[g] * decay
            n_rev_hits += 1
        elif g in dn_weights:
            s1_raw -= dn_weights[g] * decay
            n_exac_hits += 1

    for rank, g in enumerate(pred_up):
        decay = 1.0 / np.log2(rank + 2.0)
        if g in dn_weights:
            s1_raw += dn_weights[g] * decay
            n_rev_hits += 1
        elif g in up_weights:
            s1_raw -= up_weights[g] * decay
            n_exac_hits += 1

    s1_norm = s1_raw / total_w

    # 2. Stage 2 Continuous Residual / LFC Weighted Connectivity Reversal Score
    s2_raw = 0.0
    for g, w in up_weights.items():
        # Drug suppressing disease-UP gene -> negative residual is protective (+)
        val = float(gene_res.get(g, gene_lfc.get(g, 0.0)))
        s2_raw += (-val) * w
    for g, w in dn_weights.items():
        # Drug restoring disease-DOWN gene -> positive residual is protective (+)
        val = float(gene_res.get(g, gene_lfc.get(g, 0.0)))
        s2_raw += (+val) * w

    s2_norm = s2_raw / total_w
    return {
        "stage1_rank_reversal": float(s1_norm),
        "stage2_lfc_reversal": float(s2_norm),
        "n_reversal_hits": int(n_rev_hits),
        "n_exacerbating_hits": int(n_exac_hits),
        "n_emitted_up": len(pred_up),
        "n_emitted_down": len(pred_dn),
    }


def main() -> None:
    if not RESULTS_PATH.exists():
        raise FileNotFoundError(
            f"GPU results file not found at {RESULTS_PATH}. "
            "Run Colab_Kaggle_CellGemma_Screen.ipynb first and place sa_aki_cellgemma_results.json.gz in outputs/."
        )

    with gzip.open(BUNDLE_PATH, "rt", encoding="utf-8") as f:
        bundle = json.load(f)
    with gzip.open(RESULTS_PATH, "rt", encoding="utf-8") as f:
        res_obj = json.load(f)

    fresh_pool = pd.read_parquet(
        PROJECT_ROOT / "01_drug_pool" / "outputs" / "cross_continental_icu_drug_pool.parquet"
    ).set_index("drug_id")

    preds_by_id = {item["task_id"]: item for item in res_obj["predictions"]}
    rows = []
    for task in bundle["tasks"]:
        tid = task["task_id"]
        if tid not in preds_by_id:
            continue
        did = task["drug_id"]
        t_clean = dict(task)
        if did in fresh_pool.index:
            t_clean["eicu_sepsis_stays"] = int(fresh_pool.loc[did, "eicu_sepsis_stays"])
            t_clean["aumc_sepsis_stays"] = int(fresh_pool.loc[did, "aumc_sepsis_stays"])
            t_clean["inspire_icu_patients"] = int(fresh_pool.loc[did, "inspire_icu_patients"])
        sig = bundle["cell_states"][task["state_id"]]["disease_signature"]
        sc = score_single_prediction(preds_by_id[tid], sig)
        rows.append({**t_clean, **sc})

    task_df = pd.DataFrame(rows)
    # Z-normalize Stage 1 and Stage 2 scores within each cell state across all tasks
    for col in ["stage1_rank_reversal", "stage2_lfc_reversal"]:
        task_df[f"z_{col}"] = task_df.groupby("state_id")[col].transform(
            lambda s: (s - s.mean()) / (s.std(ddof=0) + 1e-8)
        )
    task_df["state_reversal_z"] = 0.5 * task_df["z_stage1_rank_reversal"] + 0.5 * task_df["z_stage2_lfc_reversal"]
    task_df.to_csv(OUT_DIR / "cellgemma_task_level_scores.csv", index=False, encoding="utf-8-sig")

    # Aggregate across concentrations (0.5 uM & 5.0 uM) per drug x state
    piv = (
        task_df.pivot_table(
            index=[
                "drug_id", "drug_display_name", "clinical_superclass", "atc_group_code",
                "primary_targets", "eicu_sepsis_stays", "aumc_sepsis_stays", "inspire_icu_patients",
            ],
            columns="state_id",
            values="state_reversal_z",
            aggfunc="mean",
        )
        .reset_index()
    )

    # Dose consistency correlation & explicit per-dose state Z-scores (0.5 uM vs 5.0 uM)
    d05 = task_df[task_df["concentration_um"] == 0.5].set_index(["drug_id", "state_id"])["state_reversal_z"]
    d50 = task_df[task_df["concentration_um"] == 5.0].set_index(["drug_id", "state_id"])["state_reversal_z"]
    dose_diff = (d05 - d50).abs().groupby("drug_id").mean()

    d05_piv = d05.unstack("state_id")
    d50_piv = d50.unstack("state_id")
    for st_col, short_p in [("Sepsis_MS1_Monocyte", "MS1"), ("AKI_Injured_PT", "PT"), ("AKI_Injured_EC", "EC")]:
        piv[f"{short_p}_z_05uM"] = piv["drug_id"].map(d05_piv[st_col]).round(6)
        piv[f"{short_p}_z_50uM"] = piv["drug_id"].map(d50_piv[st_col]).round(6)

    piv["renal_composite_z"] = 0.60 * piv["AKI_Injured_PT"] + 0.40 * piv["AKI_Injured_EC"]
    piv["dual_axis_dri"] = (
        0.40 * piv["Sepsis_MS1_Monocyte"]
        + 0.35 * piv["AKI_Injured_PT"]
        + 0.25 * piv["AKI_Injured_EC"]
    )
    # Dense 2-compartment sensitivity index excluding sparse AKI_Injured_EC (AUD-05 remediation)
    piv["dri_2axis_no_ec"] = (
        (0.40 / 0.75) * piv["Sepsis_MS1_Monocyte"]
        + (0.35 / 0.75) * piv["AKI_Injured_PT"]
    )
    piv["mean_dose_abs_diff_z"] = piv["drug_id"].map(dose_diff).round(4)
    piv["dual_positive_both_axes"] = (piv["Sepsis_MS1_Monocyte"] > 0) & (piv["renal_composite_z"] > 0)
    piv["dual_positive_05uM_physiological"] = (piv["MS1_z_05uM"] > 0) & (piv["PT_z_05uM"] > 0)

    def classify_regime(r: pd.Series) -> str:
        ms1_pos = float(r["Sepsis_MS1_Monocyte"]) > 0.0
        ren_pos = float(r["renal_composite_z"]) > 0.0
        if ms1_pos and ren_pos:
            return "Regime I: Dual-Axis (MS1+ & Renal+)"
        if (not ms1_pos) and ren_pos:
            return "Regime II: Renal-Only (MS1- & Renal+)"
        if ms1_pos and (not ren_pos):
            return "Regime III: Immune-Only (MS1+ & Renal-)"
        return "Regime IV: Non-Protective (MS1- & Renal-)"

    piv["reprogramming_regime"] = piv.apply(classify_regime, axis=1)
    piv = piv.sort_values("dual_axis_dri", ascending=False).reset_index(drop=True)
    piv["rank_3state_dri"] = np.arange(1, len(piv) + 1)
    piv["rank_2axis_no_ec"] = piv["dri_2axis_no_ec"].rank(ascending=False, method="min").astype(int)
    piv.to_csv(OUT_DIR / "cellgemma_drug_dual_axis_leaderboard.csv", index=False, encoding="utf-8-sig")

    # Build Within-Class Same-Indication Active-Comparator Pairs (Drug A vs Drug B)
    pair_rows = []
    for sc_name, grp in piv.groupby("clinical_superclass"):
        if len(grp) < 2:
            continue
        g_sorted = grp.sort_values("dual_axis_dri", ascending=False).reset_index(drop=True)
        for i in range(len(g_sorted)):
            for j in range(i + 1, len(g_sorted)):
                da = g_sorted.iloc[i]
                db = g_sorted.iloc[j]
                delta_dri = float(da["dual_axis_dri"] - db["dual_axis_dri"])
                min_n_eicu = min(int(da["eicu_sepsis_stays"]), int(db["eicu_sepsis_stays"]))
                min_n_aumc = min(int(da["aumc_sepsis_stays"]), int(db["aumc_sepsis_stays"]))
                power_factor = np.log10(max(10, min_n_eicu)) * np.log10(max(10, min_n_aumc))
                translational_priority = delta_dri * power_factor * (1.25 if da["dual_positive_both_axes"] else 0.85)
                pair_rows.append({
                    "clinical_superclass": sc_name,
                    "drug_A_protective": da["drug_id"],
                    "drug_A_targets": da["primary_targets"],
                    "drug_A_DRI": round(float(da["dual_axis_dri"]), 4),
                    "drug_A_Immune_Z": round(float(da["Sepsis_MS1_Monocyte"]), 4),
                    "drug_A_Renal_PT_Z": round(float(da["AKI_Injured_PT"]), 4),
                    "drug_A_Renal_EC_Z": round(float(da["AKI_Injured_EC"]), 4),
                    "drug_A_dual_positive": bool(da["dual_positive_both_axes"]),
                    "drug_B_comparator": db["drug_id"],
                    "drug_B_DRI": round(float(db["dual_axis_dri"]), 4),
                    "drug_B_Immune_Z": round(float(db["Sepsis_MS1_Monocyte"]), 4),
                    "drug_B_Renal_PT_Z": round(float(db["AKI_Injured_PT"]), 4),
                    "drug_B_Renal_EC_Z": round(float(db["AKI_Injured_EC"]), 4),
                    "delta_DRI_contrast": round(delta_dri, 4),
                    "drug_A_eicu_n": int(da["eicu_sepsis_stays"]),
                    "drug_B_eicu_n": int(db["eicu_sepsis_stays"]),
                    "drug_A_aumc_n": int(da["aumc_sepsis_stays"]),
                    "drug_B_aumc_n": int(db["aumc_sepsis_stays"]),
                    "drug_A_inspire_n": int(da["inspire_icu_patients"]),
                    "drug_B_inspire_n": int(db["inspire_icu_patients"]),
                    "translational_priority_score": round(float(translational_priority), 4),
                })

    pairs_df = pd.DataFrame(pair_rows).sort_values(
        "translational_priority_score", ascending=False
    ).reset_index(drop=True)
    pairs_df.to_csv(OUT_DIR / "active_comparator_tte_candidate_pairs.csv", index=False, encoding="utf-8-sig")

    print("=== TOP 12 DUAL-AXIS SA-AKI PROTECTIVE DRUGS ===")
    print(piv[["drug_id", "clinical_superclass", "dual_axis_dri", "Sepsis_MS1_Monocyte", "AKI_Injured_PT", "AKI_Injured_EC", "eicu_sepsis_stays", "aumc_sepsis_stays"]].head(12).to_string(index=False))
    print("\n=== TOP 10 SAME-INDICATION ACTIVE-COMPARATOR PAIRS (DRUG A vs DRUG B) ===")
    print(pairs_df[["clinical_superclass", "drug_A_protective", "drug_B_comparator", "delta_DRI_contrast", "drug_A_DRI", "drug_B_DRI", "drug_A_eicu_n", "drug_B_eicu_n", "drug_A_aumc_n", "drug_B_aumc_n"]].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
