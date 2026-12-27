"""
Stage 1C: CellGemma-e4b Dual-Axis Input & Prompt Bundle Builder
Strictly follows Google DeepMind's `google/cellgemma-e4b` training & inference specification:
  1. Subset raw pseudobulk counts of each primary human pathogenic SA-AKI cell state:
       - Axis 1 (Immune): Human Sepsis circulating pathogenic CD14+ MS1 monocytes (GSE167363)
       - Axis 2A (Renal Epithelium): Human Non-COVID Severe Stage 2-3 AKI Proximal Tubule (GSE210622 PT)
       - Axis 2B (Renal Endothelium): Human Non-COVID Severe Stage 2-3 AKI Microvascular Endothelium (GSE210622 EC)
     to the exact 19,720 human protein-coding HGNC gene universe of `controls_sample.json["tahoe"]`.
  2. Calibrate library-size normalization to `target_sum = 1543.0` followed by natural `log1p`,
     matching `controls_sample.json["tahoe"]` (`sum(expm1(x)) == 1543.0`) and `decoders/tahoe`.
  3. Compute `Mean Global prediction:` via `max(0, ctrl_expr + mean_delta_global)` using
     official `decoders/tahoe/mean_delta_global.json`, ranking top 1,000 expressed genes.
  4. Package all cross-continental ICU active-comparator small-molecule drugs across two
     pharmacologically relevant concentrations (0.5 uM and 5.0 uM) into a compact,
     self-contained `.json.gz` bundle (<500 KB) for 1-click Colab / Kaggle GPU execution.
"""

from __future__ import annotations

import os

import gzip
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from huggingface_hub import hf_hub_download

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
DRUG_POOL_PATH = PROJECT_ROOT / "01_drug_pool" / "outputs" / "cross_continental_icu_drug_pool.parquet"
SC_OUT_DIR = PROJECT_ROOT / "02_sc_signatures" / "outputs"
BUNDLE_DIR = PROJECT_ROOT / "03_cellgemma_screen" / "colab_bundle"
BUNDLE_DIR.mkdir(parents=True, exist_ok=True)

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

# Broader clinical active-comparator superclasses merging closely related ICU same-indication groups
CLINICAL_COMPARATOR_SUPERCLASS = {
    "C10AA": "Statins (HMG-CoA Reductase Inhibitors)",
    "A02BC": "Stress Ulcer Prophylaxis (PPIs & H2RAs)",
    "A02BA": "Stress Ulcer Prophylaxis (PPIs & H2RAs)",
    "N01AX_SED": "ICU Continuous Sedatives & Anesthetics",
    "N05CD_SED": "ICU Continuous Sedatives & Anesthetics",
    "N05BA_SED": "ICU Continuous Sedatives & Anesthetics",
    "C02AC_SED": "ICU Continuous Sedatives & Anesthetics",
    "N05CM_SED": "ICU Continuous Sedatives & Anesthetics",
    "H02AB": "Systemic Corticosteroids",
    "C07A": "Beta-Adrenergic Blockers",
    "C08CA": "Calcium Channel Blockers",
    "C08DA": "Calcium Channel Blockers",
    "C08DB": "Calcium Channel Blockers",
    "C09A_C09C": "Renin-Angiotensin System Inhibitors (ACEi / ARB)",
    "B01AC": "Antiplatelet Agents",
    "C03": "ICU Diuretics",
    "C01CA": "Vasopressors & Inotropes",
    "C01DA": "Organic Nitrate Vasodilators",
    "C01A": "Antiarrhythmics & Rate-Control Agents",
    "C01B": "Antiarrhythmics & Rate-Control Agents",
    "N02A": "ICU Opioid Analgesics",
    "N02BE_M01A": "Non-Opioid Analgesics & Antipyretics",
    "N05A": "ICU Delirium Antipsychotics",
    "N03A": "Antiepileptics & Gabapentinoids",
    "N06A": "Antidepressants",
    "A03F_A04A": "Antiemetics & GI Prokinetics",
    "R03_R05": "Bronchodilators & Mucolytics",
    "A10_MET": "Metabolic & Redox Modulators",
    "A11_VIT": "ICU Micronutrients & Redox Cofactors",
    "J01DB_DD": "Cephalosporin Beta-Lactam Antibiotics",
    "J01CA_CR": "Penicillin Beta-Lactam Antibiotics",
    "J01DH": "Carbapenem Beta-Lactam Antibiotics",
    "J01MA": "Fluoroquinolone Antibiotics",
    "J01FA": "Macrolide Antibiotics / Motilin Agonists",
    "J01XD": "Anaerobic & Folate-Pathway Antibacterials",
    "L04A": "Calcineurin & Purine Immunomodulators",
}

TAHOE_TARGET_SUM = 1543.0


def top_k_genes_str(vec: np.ndarray, genes: list[str], k: int = 1000) -> str:
    order = np.argsort(vec)[::-1]
    ranked = [genes[i] for i in order if vec[i] > 0][:k]
    return " ".join(ranked)


def normalize_to_tahoe_manifold(raw_counts_series: pd.Series, tahoe_genes: list[str]) -> np.ndarray:
    """Aligns raw UMI pseudobulk vector to Tahoe's 19,720 genes and normalizes to sum(expm1)=1543.0."""
    aligned = raw_counts_series.reindex(tahoe_genes).fillna(0.0).to_numpy(dtype=np.float64)
    aligned = np.maximum(0.0, aligned)
    total = aligned.sum()
    if total <= 0:
        raise ValueError("Empty raw count vector!")
    scaled = aligned / total * TAHOE_TARGET_SUM
    return np.log1p(scaled).astype(np.float32)


def extract_disease_signature_dict(deg_csv: Path, top_n: int = 150) -> dict[str, Any]:
    """Extracts top upregulated pathogenic genes and top downregulated homeostatic genes for reversal scoring."""
    df = pd.read_csv(deg_csv)
    # Require meaningful effect size and rank by donor-level t-statistic
    up_df = df[(df["log2FC"] > 0.35) & (df["t_stat"] > 0)].sort_values("t_stat", ascending=False).head(top_n)
    dn_df = df[(df["log2FC"] < -0.35) & (df["t_stat"] < 0)].sort_values("t_stat", ascending=True).head(top_n)
    return {
        "up_genes": up_df[["gene", "log2FC", "delta_log1p", "t_stat", "p_value", "fdr"]].to_dict(orient="records"),
        "down_genes": dn_df[["gene", "log2FC", "delta_log1p", "t_stat", "p_value", "fdr"]].to_dict(orient="records"),
    }


def main() -> None:
    p_ctrl = hf_hub_download("google/cellgemma-e4b", "controls_sample.json")
    p_md = hf_hub_download("google/cellgemma-e4b", "decoders/tahoe/mean_delta_global.json")

    ctrl_obj = json.loads(Path(p_ctrl).read_text(encoding="utf-8"))
    tahoe_genes = [g.upper() for g in ctrl_obj["tahoe"]["genes"]]
    raw_deltas = json.loads(Path(p_md).read_text(encoding="utf-8"))
    mean_vec = np.array([float(raw_deltas.get(g, 0.0)) for g in tahoe_genes], dtype=np.float32)

    # 1. Build the 3 primary human SA-AKI pathogenic cell-state baselines
    ms1_pb = pd.read_parquet(SC_OUT_DIR / "gse167363_ms1_vs_hc_pseudobulk.parquet")
    ms1_case_raw = ms1_pb[[c for c in ms1_pb.columns if c.startswith("MS1_")]].sum(axis=1)

    pt_pb = pd.read_parquet(SC_OUT_DIR / "gse210622_PT_donor_pseudobulk.parquet")
    pt_case_raw = pt_pb[[c for c in pt_pb.columns if c.startswith("Non-COVID_")]].sum(axis=1)

    ec_pb = pd.read_parquet(SC_OUT_DIR / "gse210622_EC_donor_pseudobulk.parquet")
    ec_case_raw = ec_pb[[c for c in ec_pb.columns if c.startswith("Non-COVID_")]].sum(axis=1)

    cell_states_raw = {
        "Sepsis_MS1_Monocyte": (
            "Human Sepsis Circulating Pathogenic CD14+ MS1 Monocytes (GSE167363 / SCP548 signature)",
            ms1_case_raw,
            SC_OUT_DIR / "gse167363_sepsis_ms1_vs_healthy_deg.csv",
        ),
        "AKI_Injured_PT": (
            "Human Stage 2-3 Severe AKI Injured Proximal Tubule Epithelium (GSE210622 Non-COVID incl. Sepsis-AKI)",
            pt_case_raw,
            SC_OUT_DIR / "gse210622_aki_vs_ctrl_PT_deg.csv",
        ),
        "AKI_Injured_EC": (
            "Human Stage 2-3 Severe AKI Injured Renal Microvascular Endothelium (GSE210622 Non-COVID incl. Sepsis-AKI)",
            ec_case_raw,
            SC_OUT_DIR / "gse210622_aki_vs_ctrl_EC_deg.csv",
        ),
    }

    cell_states_payload: dict[str, Any] = {}
    for state_id, (desc, raw_s, deg_path) in cell_states_raw.items():
        ctrl_expr = normalize_to_tahoe_manifold(raw_s, tahoe_genes)
        baseline = np.maximum(0.0, ctrl_expr + mean_vec)
        source_top1000 = top_k_genes_str(ctrl_expr, tahoe_genes, k=1000)
        mean_global_top1000 = top_k_genes_str(baseline, tahoe_genes, k=1000)
        sig = extract_disease_signature_dict(deg_path, top_n=150)

        cell_states_payload[state_id] = {
            "description": desc,
            "ctrl_expr": np.round(ctrl_expr, 5).tolist(),
            "baseline_expr": np.round(baseline, 5).tolist(),
            "source_top1000": source_top1000,
            "mean_global_top1000": mean_global_top1000,
            "disease_signature": sig,
        }
        print(
            f"Prepared [{state_id:20s}] | sum_expm1={np.expm1(ctrl_expr).sum():.1f} | "
            f"Top 8 Source genes: {' '.join(source_top1000.split()[:8])}"
        )

    # 2. Filter candidate drug pool to cross-continentally represented ICU drugs
    drugs_df = pd.read_parquet(DRUG_POOL_PATH).copy()
    drugs_df["clinical_superclass"] = drugs_df["atc_group_code"].map(CLINICAL_COMPARATOR_SUPERCLASS).fillna(
        drugs_df["atc_group_name"]
    )
    # Keep drugs present in BOTH eICU (>=15 stays) and AmsterdamUMCdb (>=15 stays)
    screen_df = drugs_df[
        (drugs_df["eicu_sepsis_stays"] >= 15) & (drugs_df["aumc_sepsis_stays"] >= 15)
    ].copy()
    # Keep superclasses that have at least 2 comparator drugs so every screened drug has an active comparator!
    sc_counts = screen_df["clinical_superclass"].value_counts()
    valid_sc = sc_counts[sc_counts >= 2].index
    screen_df = screen_df[screen_df["clinical_superclass"].isin(valid_sc)].sort_values(
        ["clinical_superclass", "total_cross_cohort_stays"], ascending=[True, False]
    ).reset_index(drop=True)

    screen_df.to_csv(BUNDLE_DIR / "screened_cross_continental_drugs.csv", index=False, encoding="utf-8-sig")

    # 3. Build screening tasks across 2 pharmacologically relevant concentrations (0.5 uM & 5.0 uM)
    concentrations_um = [0.5, 5.0]
    tasks: list[dict[str, Any]] = []
    for _, row in screen_df.iterrows():
        for conc in concentrations_um:
            pert_text = (
                f"Drug name: {row['drug_display_name']}\n"
                f"Drug SMILES: {row['canonical_smiles']}\n"
                f"Concentration: {conc} uM"
            )
            for state_id in cell_states_payload:
                tasks.append({
                    "task_id": f"{row['drug_id']}__{conc}uM__{state_id}",
                    "drug_id": row["drug_id"],
                    "drug_display_name": row["drug_display_name"],
                    "clinical_superclass": row["clinical_superclass"],
                    "atc_group_code": row["atc_group_code"],
                    "primary_targets": row["primary_targets"],
                    "canonical_smiles": row["canonical_smiles"],
                    "concentration_um": conc,
                    "state_id": state_id,
                    "perturbation_text": pert_text,
                    "eicu_sepsis_stays": int(row["eicu_sepsis_stays"]),
                    "aumc_sepsis_stays": int(row["aumc_sepsis_stays"]),
                    "inspire_icu_patients": int(row["inspire_icu_patients"]),
                })

    bundle = {
        "metadata": {
            "project_id": "4.1.1",
            "model_id": "google/cellgemma-e4b",
            "decoder_dataset": "tahoe",
            "tahoe_target_sum": TAHOE_TARGET_SUM,
            "preamble": PREAMBLE,
            "n_genes": len(tahoe_genes),
            "n_drugs": len(screen_df),
            "n_superclasses": int(screen_df["clinical_superclass"].nunique()),
            "concentrations_um": concentrations_um,
            "n_cell_states": len(cell_states_payload),
            "total_inference_tasks": len(tasks),
        },
        "tahoe_genes": tahoe_genes,
        "cell_states": cell_states_payload,
        "tasks": tasks,
    }

    bundle_gz = BUNDLE_DIR / "sa_aki_cellgemma_inputs.json.gz"
    with gzip.open(bundle_gz, "wt", encoding="utf-8", compresslevel=6) as f:
        json.dump(bundle, f)

    size_kb = bundle_gz.stat().st_size / 1024.0
    print(
        f"\nSaved CellGemma bundle: {bundle_gz} ({size_kb:.1f} KB)\n"
        f"  Drugs: {len(screen_df)} across {screen_df['clinical_superclass'].nunique()} active-comparator classes\n"
        f"  Cell states: {list(cell_states_payload.keys())}\n"
        f"  Concentrations: {concentrations_um} uM -> Total forward tasks: {len(tasks)}"
    )


if __name__ == "__main__":
    main()
