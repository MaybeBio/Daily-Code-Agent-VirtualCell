"""
Stage 2C (Peer-Review Remediation Step 3): CellGemma-e4b Scoring Sparsity, Dose-Tier & Regime Audit
Addresses Forensic Audit AUD-04 & AUD-05 and Reviewer 1-3 concerns:
  1. Quantifies exact zero-hit task rates across all 3 compartments (`Sepsis_MS1_Monocyte`,
     `AKI_Injured_PT`, `AKI_Injured_EC`) and audits the 24-drug zero-hit tie at Z = +0.073120 in `EC`.
  2. Evaluates full-leaderboard rank & score invariance when `AKI_Injured_EC` is dropped entirely
     (`dri_2axis_no_ec = 0.533 * Z_MS1 + 0.467 * Z_PT`) vs the primary 3-compartment `dual_axis_dri`,
     plus sensitivity across alternative weightings (Equal 1:1:1, PT-only renal, 0.5 uM physiological-only).
  3. Audits cross-concentration (0.5 uM vs 5.0 uM) stability and documents Simvastatin's biphasic
     MS1 shift (-0.995 at physiological 0.5 uM vs +0.927 at supraphysiological 5.0 uM) and Propofol's
     strict Regime III Immune-Only classification (`MS1+ = +1.637`, `Renal- = -0.041`).
"""

from __future__ import annotations

import os

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
OUT_DIR = PROJECT_ROOT / "03_cellgemma_screen" / "outputs"


def main() -> None:
    lb = pd.read_csv(OUT_DIR / "cellgemma_drug_dual_axis_leaderboard.csv")
    tasks = pd.read_csv(OUT_DIR / "cellgemma_task_level_scores.csv")

    # 1. Sparsity & tie audit per state
    sparsity_by_state: dict[str, Any] = {}
    for sid, grp in tasks.groupby("state_id"):
        zero_mask = (grp["n_reversal_hits"] == 0) & (grp["n_exacerbating_hits"] == 0)
        n_zero = int(zero_mask.sum())
        # Drug-level exact zero across BOTH concentrations
        drug_zero = grp.groupby("drug_id").apply(
            lambda g: bool(((g["n_reversal_hits"] == 0) & (g["n_exacerbating_hits"] == 0)).all()),
            include_groups=False,
        )
        r_s1_s2, _ = stats.pearsonr(grp["z_stage1_rank_reversal"], grp["z_stage2_lfc_reversal"])
        sparsity_by_state[str(sid)] = {
            "n_tasks": int(len(grp)),
            "n_zero_hit_tasks": n_zero,
            "pct_zero_hit_tasks": round(n_zero / len(grp) * 100.0, 2),
            "n_drugs_zero_at_both_doses": int(drug_zero.sum()),
            "stage1_vs_stage2_pearson_r": round(float(r_s1_s2), 4),
            "zero_hit_standardized_z_value": round(float(grp.loc[zero_mask, "state_reversal_z"].iloc[0]), 6) if n_zero > 0 else None,
        }

    # 2. Weighting & EC-exclusion sensitivity across all 104 drugs
    r_no_ec, p_no_ec = stats.pearsonr(lb["dual_axis_dri"], lb["dri_2axis_no_ec"])
    rho_no_ec, _ = stats.spearmanr(lb["dual_axis_dri"], lb["dri_2axis_no_ec"])

    dri_equal = (lb["Sepsis_MS1_Monocyte"] + lb["AKI_Injured_PT"] + lb["AKI_Injured_EC"]) / 3.0
    r_eq, _ = stats.pearsonr(lb["dual_axis_dri"], dri_equal)
    rho_eq, _ = stats.spearmanr(lb["dual_axis_dri"], dri_equal)

    dri_05_only = 0.5333 * lb["MS1_z_05uM"] + 0.4667 * lb["PT_z_05uM"]
    r_05, _ = stats.pearsonr(lb["dual_axis_dri"], dri_05_only)

    # 3. Cross-dose correlation per state and overall
    d05 = tasks[tasks["concentration_um"] == 0.5].set_index(["drug_id", "state_id"])["state_reversal_z"]
    d50 = tasks[tasks["concentration_um"] == 5.0].set_index(["drug_id", "state_id"])["state_reversal_z"]
    common = d05.index.intersection(d50.index)
    r_dose_all, p_dose_all = stats.pearsonr(d05.loc[common], d50.loc[common])
    rho_dose_all, _ = stats.spearmanr(d05.loc[common], d50.loc[common])

    dose_by_state = {}
    for sid in ["Sepsis_MS1_Monocyte", "AKI_Injured_PT", "AKI_Injured_EC"]:
        idx_s = [ix for ix in common if ix[1] == sid]
        rs, ps = stats.pearsonr(d05.loc[idx_s], d50.loc[idx_s])
        dose_by_state[sid] = {"pearson_r": round(float(rs), 4), "p_value": float(ps)}

    # 4. Regime counts & key trial drug audit cards
    regime_counts = lb["reprogramming_regime"].value_counts().to_dict()
    lb_idx = lb.set_index("drug_id")
    key_drugs = {}
    for did in ["levetiracetam", "trimethoprim", "propofol", "etomidate", "simvastatin", "atorvastatin", "valproic_acid", "carbamazepine"]:
        if did in lb_idx.index:
            r = lb_idx.loc[did]
            key_drugs[did] = {
                "reprogramming_regime": str(r["reprogramming_regime"]),
                "dual_positive_both_axes": bool(r["dual_positive_both_axes"]),
                "dual_positive_05uM_physiological": bool(r["dual_positive_05uM_physiological"]),
                "rank_3state_dri": int(r["rank_3state_dri"]),
                "rank_2axis_no_ec": int(r["rank_2axis_no_ec"]),
                "dual_axis_dri": round(float(r["dual_axis_dri"]), 4),
                "dri_2axis_no_ec": round(float(r["dri_2axis_no_ec"]), 4),
                "MS1_mean_z": round(float(r["Sepsis_MS1_Monocyte"]), 4),
                "MS1_05uM_z": round(float(r["MS1_z_05uM"]), 4),
                "MS1_50uM_z": round(float(r["MS1_z_50uM"]), 4),
                "PT_mean_z": round(float(r["AKI_Injured_PT"]), 4),
                "PT_05uM_z": round(float(r["PT_z_05uM"]), 4),
                "PT_50uM_z": round(float(r["PT_z_50uM"]), 4),
                "EC_mean_z": round(float(r["AKI_Injured_EC"]), 4),
                "renal_composite_z": round(float(r["renal_composite_z"]), 4),
            }

    audit = {
        "n_drugs_screened": int(len(lb)),
        "n_total_tasks": int(len(tasks)),
        "regime_distribution": regime_counts,
        "compartment_sparsity_audit": sparsity_by_state,
        "ec_exclusion_and_weight_sensitivity": {
            "primary_3state_vs_2axis_no_EC_pearson_r": round(float(r_no_ec), 4),
            "primary_3state_vs_2axis_no_EC_pearson_p": float(p_no_ec),
            "primary_3state_vs_2axis_no_EC_spearman_rho": round(float(rho_no_ec), 4),
            "primary_3state_vs_equal_1_1_1_pearson_r": round(float(r_eq), 4),
            "primary_3state_vs_equal_1_1_1_spearman_rho": round(float(rho_eq), 4),
            "primary_3state_vs_05uM_physiological_2axis_pearson_r": round(float(r_05), 4),
        },
        "cross_dose_stability_05_vs_50uM": {
            "all_312_pairs_pearson_r": round(float(r_dose_all), 4),
            "all_312_pairs_pearson_p": float(p_dose_all),
            "all_312_pairs_spearman_rho": round(float(rho_dose_all), 4),
            "by_compartment": dose_by_state,
        },
        "key_trial_drugs_audit": key_drugs,
    }
    out_path = OUT_DIR / "cellgemma_sensitivity_audit.json"
    out_path.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
