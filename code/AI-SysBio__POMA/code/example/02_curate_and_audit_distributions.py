#!/usr/bin/env python3
"""Step 2: Curate all POMA small-molecule and antibody datasets, enforce zero-leakage
splits/decontamination, and generate the empirical Gaussianity & covariance audit report."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import PROCESSED_DATA_DIR, RESULTS_DIR, load_config
from poma.data.admet import curate_tdc_admet
from poma.data.antibodies import curate_all_antibodies


def compute_empirical_correlation_highlights(df: pd.DataFrame, cols: list[str], top_n: int = 8) -> list[dict]:
    """Extract strongest positive and antagonistic pairwise Spearman correlations across properties."""
    valid_cols = [c for c in cols if c in df.columns and df[c].notna().sum() >= 25]
    sub = df[valid_cols]
    corr = sub.corr(method="spearman", min_periods=25)
    pairs: list[dict] = []
    for i in range(len(valid_cols)):
        for j in range(i + 1, len(valid_cols)):
            val = corr.iloc[i, j]
            if pd.notna(val):
                n_shared = int((sub[valid_cols[i]].notna() & sub[valid_cols[j]].notna()).sum())
                pairs.append(
                    {
                        "prop_a": valid_cols[i],
                        "prop_b": valid_cols[j],
                        "spearman_r": float(val),
                        "abs_r": abs(float(val)),
                        "n_shared": n_shared,
                    }
                )
    pairs.sort(key=lambda x: x["abs_r"], reverse=True)
    return pairs[:top_n]


def main() -> None:
    parser = argparse.ArgumentParser(description="Curate POMA datasets and run empirical distribution audit.")
    parser.add_argument(
        "--native-sample-size",
        type=int,
        default=100_000,
        help="Stratified sample size drawn from the >2M Bashour native antibody repertoire.",
    )
    args = parser.parse_args()

    cfg = load_config()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    print("[1/3] Curating 22 TDC ADMET datasets, building 5-seed scaffold splits & SELFIES...")
    admet_report = curate_tdc_admet(cfg=cfg)

    print("[2/3] Curating GDPa1, Jain 2017, and decontaminating (<85% identity) Bashour+Humanness corpus...")
    ab_report = curate_all_antibodies(native_sample_size=args.native_sample_size, cfg=cfg)

    print("[3/3] Auditing inter-property covariance structure across compounds and clinical antibodies...")
    multi_mol_df = pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / "admet_multiproperty_matrix.csv")
    gdpa1_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    jain_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "jain2017_curated.csv")

    mol_cont_cols = [
        k for k, v in cfg["tdc_admet"]["endpoints"].items() if v["task_type"] == "regression"
    ] + ["physchem_clogp", "physchem_tpsa", "physchem_qed", "physchem_mw"]

    mol_corrs = compute_empirical_correlation_highlights(multi_mol_df, mol_cont_cols, top_n=10)
    gdpa1_corrs = compute_empirical_correlation_highlights(gdpa1_df, ab_report["gdpa1_assays"], top_n=10)
    jain_corrs = compute_empirical_correlation_highlights(jain_df, ab_report["jain2017_assays"], top_n=10)

    full_audit = {
        "tdc_admet": admet_report,
        "antibodies": ab_report,
        "coupled_correlations": {
            "compounds": mol_corrs,
            "gdpa1_antibodies": gdpa1_corrs,
            "jain2017_antibodies": jain_corrs,
        },
    }

    json_path = RESULTS_DIR / "data_and_distribution_audit.json"
    with json_path.open("w", encoding="utf-8") as fh:
        json.dump(full_audit, fh, indent=2)

    # Write concise Markdown report
    lines = [
        "# POMA Empirical Dataset Curation, Zero-Leakage & Gaussianity Audit",
        "",
        "## 1. Small-Molecule Property Prediction (`TDC ADMET`, 22 Endpoints)",
        f"- **Unique canonicalized molecules across ADMET**: `{admet_report['n_unique_molecules']:,}`",
        f"- **Molecules measured on >=2 ADMET endpoints**: `{admet_report['n_molecules_2plus_admet']:,}` "
        f"(`>=3 endpoints`: `{admet_report['n_molecules_3plus_admet']:,}`)",
        "",
        "| Endpoint | Category | Type | Metric | Curated N | Train/Val/Test | Raw Skew | Raw Kurt | Selected Transform | Trans. Skew | Trans. Kurt | Heavy/Multi Flag |",
        "|---|---|---|---|---:|---|---:|---:|---|---:|---:|---|",
    ]
    for r in admet_report["summary"]:
        tvt = f"{r['n_train_seed1']}/{r['n_val_seed1']}/{r['n_test']}"
        if r["task_type"] == "regression":
            lines.append(
                f"| `{r['endpoint_id']}` | {r['category']} | {r['task_type']} | {r['metric']} | "
                f"{r['n_curated']:,} | {tvt} | {r['raw_skewness']:.2f} | {r['raw_excess_kurtosis']:.2f} | "
                f"`{r['selected_transform']}` | {r['transformed_skewness']:.2f} | "
                f"{r['transformed_excess_kurtosis']:.2f} | {'Yes' if r['heavy_tail_or_multimodal'] else 'No'} |"
            )
        else:
            lines.append(
                f"| `{r['endpoint_id']}` | {r['category']} | binary (pos={r['pos_rate_train']:.2f}) | "
                f"{r['metric']} | {r['n_curated']:,} | {tvt} | -- | -- | `bernoulli` | -- | -- | No |"
            )

    ps = ab_report["pretrain_stats"]
    lines.extend(
        [
            "",
            "## 2. Antibody Pretraining & Clinical Few-Shot Panels (`Bashour 2024`, `GDPa1`, `Jain 2017`)",
            f"- **Bashour 2024 full native repertoire archive**: `{ps['n_bashour_native_full_archive']:,}` chains",
            f"- **Curated pretraining set after `<85%` identity decontamination against `GDPa1` + `Jain 2017`**: "
            f"`{ps['n_pretrain_curated_decontaminated']:,}` sequences (`{ps['n_removed_clinical_homologs_85pct']:,}` homologs removed)",
            f"- **Total computed pretraining properties**: `{ps['n_total_pretrain_properties']}` "
            f"(`{ps['n_seq_dp_properties']}` sequence DPs + `{ps['n_struc_dp_properties']}` 3D structure DPs + "
            f"`{ps['n_liability_and_biophysical_properties']}` liability/biophysical + `{ps['n_humanness_properties']}` humanness)",
            f"- **Measured therapeutic panels**: `GDPa1` (`{ab_report['gdpa1_n_antibodies']}` clinical mAbs x `{len(ab_report['gdpa1_assays'])}` assays) "
            f"and `Jain 2017` (`{ab_report['jain2017_n_antibodies']}` clinical mAbs x `{len(ab_report['jain2017_assays'])}` assays)",
            "",
            "### Clinical Antibody Assay Gaussianity Audit",
            "| Dataset | Assay | Valid N | Raw Skew | Raw Kurt | Best Transform | Trans. Skew | Trans. Kurt | Heavy/Multi Flag |",
            "|---|---|---:|---:|---:|---|---:|---:|---|",
        ]
    )
    for r in ab_report["clinical_assay_audits"]:
        lines.append(
            f"| {r['dataset']} | `{r['assay']}` | {r['n_valid']} | {r['raw_skewness']:.2f} | "
            f"{r['raw_excess_kurtosis']:.2f} | `{r['best_transform']}` | {r['transformed_skewness']:.2f} | "
            f"{r['transformed_excess_kurtosis']:.2f} | {'Yes' if r['recommend_heavy_tail_or_mixture'] else 'No'} |"
        )

    lines.extend(
        [
            "",
            "## 3. Empirical Multi-Property Covariance Highlights (Motivating Coupled MVN Head)",
            "### Clinical Antibody Inter-Assay Spearman Correlations (`GDPa1`)",
        ]
    )
    for p in gdpa1_corrs[:6]:
        lines.append(
            f"- `{p['prop_a']}` vs `{p['prop_b']}`: Spearman rho = `{p['spearman_r']:+.3f}` (`N={p['n_shared']}`)"
        )
    lines.append("\n### Small-Molecule Inter-Property Spearman Correlations (`TDC ADMET`)")
    for p in mol_corrs[:6]:
        lines.append(
            f"- `{p['prop_a']}` vs `{p['prop_b']}`: Spearman rho = `{p['spearman_r']:+.3f}` (`N={p['n_shared']}`)"
        )

    md_path = RESULTS_DIR / "DATA_AND_DISTRIBUTION_AUDIT.md"
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nSaved audit summary to:\n  - {md_path}\n  - {json_path}")


if __name__ == "__main__":
    main()
