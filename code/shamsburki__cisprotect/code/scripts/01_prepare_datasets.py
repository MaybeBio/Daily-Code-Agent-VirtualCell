#!/usr/bin/env python3
"""Step 1 (Local Mac): Download open organoid benchmarks, ChEMBL FDA drugs & CellGemma tumor controls."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from cisprotect.config import load_config, resolve_path
from cisprotect.data.cellgemma_controls import extract_tumor_control_profiles, load_mean_deltas
from cisprotect.data.chembl_drugs import fetch_chembl_approved_small_molecules
from cisprotect.data.geo_organoids import (
    download_gse164648_gupta_excel,
    load_gse145085_organoid_benchmark,
)
from cisprotect.data.kpmp_census import pseudobulk_from_local_h5ad


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare public datasets for CisProtect Blueprint 2.")
    parser.add_argument("--config", type=str, default=None, help="Path to study_config.yaml")
    parser.add_argument("--drug-limit", type=int, default=150, help="Number of ChEMBL Phase-4 small molecules to fetch")
    parser.add_argument("--skip-hf-controls", action="store_true", help="Skip downloading 65MB HF controls_sample.json")
    parser.add_argument("--kpmp-h5ad", type=str, default=None, help="Optional local KPMP/CELLxGENE .h5ad to pseudobulk")
    parser.add_argument("--force-refresh", action="store_true", help="Force re-download of cached datasets")
    args = parser.parse_args()

    cfg = load_config(args.config)
    raw_dir = resolve_path(cfg, "data_raw")
    proc_dir = resolve_path(cfg, "data_processed")

    print("[1/4] Downloading & processing GSE145085 human cisplatin kidney organoid benchmark...")
    org_cfg = cfg["datasets"]["geo_cisplatin_organoid_rnaseq"]
    gse145 = load_gse145085_organoid_benchmark(
        raw_dir=raw_dir,
        processed_dir=proc_dir,
        url=org_cfg["url"],
        filename=org_cfg["filename"],
        control_cols=org_cfg["control_cols"],
        cisplatin_cols=org_cfg["cisplatin_cols"],
    )
    organoid_profiles = []
    for sample_name, expr_vec in gse145["control_samples"].items():
        organoid_profiles.append(
            {
                "profile_id": f"gse145085_{sample_name}",
                "compartment": "kidney_organoid",
                "source_dataset": "GSE145085",
                "sample_name": sample_name,
                "genes": gse145["genes"],
                "expression": expr_vec.tolist(),
            }
        )
    organoid_profiles.append(
        {
            "profile_id": "gse145085_pooled_control",
            "compartment": "kidney_organoid",
            "source_dataset": "GSE145085",
            "sample_name": "pooled_control",
            "genes": gse145["genes"],
            "expression": gse145["control_pooled_log1p"].tolist(),
        }
    )
    with (proc_dir / "organoid_profiles.json").open("w", encoding="utf-8") as fh:
        json.dump(organoid_profiles, fh)
    deg = gse145["deg_table"]
    n_sig = int((deg["fdr"] < 0.05).sum())
    print(f"    -> GSE145085 ready: {len(gse145['genes'])} genes, {len(organoid_profiles)} profiles, {n_sig} DEGs (FDR<0.05).")

    print("[2/4] Downloading GSE164648 (Gupta et al., Sci Transl Med 2022) processed cisplatin organoid Excel...")
    gupta_cfg = cfg["datasets"]["geo_gupta_organoid_bulk"]
    gupta_path = download_gse164648_gupta_excel(raw_dir, gupta_cfg["url"], gupta_cfg["filename"])
    print(f"    -> Saved to {gupta_path}")

    print(f"[3/4] Fetching up to {args.drug_limit} Phase-4 FDA-approved small molecules + SMILES from ChEMBL...")
    chembl_cfg = cfg["datasets"]["chembl"]
    drugs_df = fetch_chembl_approved_small_molecules(
        output_csv=proc_dir / "fda_drugs.csv",
        api_base=chembl_cfg["api_base"],
        max_records=args.drug_limit,
        exclude_substrings=chembl_cfg["exclude_substrings"],
        force_refresh=args.force_refresh,
    )
    print(f"    -> Curated {len(drugs_df)} approved small-molecule drugs with canonical SMILES.")

    if not args.skip_hf_controls:
        print("[4/4] Fetching CellGemma reference tumor controls & tahoe mean_delta_global from Hugging Face...")
        model_id = cfg["project"]["model_id"]
        tc_cfg = cfg["datasets"]["cellgemma_tumor_controls"]
        tumor_profiles = extract_tumor_control_profiles(
            model_id=model_id,
            datasets=tc_cfg["datasets"],
            max_cells_per_dataset=tc_cfg["max_cells_per_dataset"],
        )
        # Store compact JSON (expression as list)
        serializable = []
        for p in tumor_profiles:
            serializable.append(
                {
                    "profile_id": p["profile_id"],
                    "compartment": p["compartment"],
                    "source_dataset": p["source_dataset"],
                    "cell_idx": p["cell_idx"],
                    "metadata": p["metadata"],
                    "genes": p["genes"],
                    "expression": p["expression"].tolist(),
                }
            )
        with (proc_dir / "tumor_profiles.json").open("w", encoding="utf-8") as fh:
            json.dump(serializable, fh)

        mean_deltas = load_mean_deltas(
            model_id=model_id,
            decoder_name=cfg["cellgemma_inference"]["default_decoder_for_mean_shift"],
        )
        with (proc_dir / "tahoe_mean_deltas.json").open("w", encoding="utf-8") as fh:
            json.dump(mean_deltas, fh)
        print(f"    -> Saved {len(serializable)} tumor profiles and {len(mean_deltas)} tahoe mean_delta entries.")
    else:
        print("[4/4] Skipped HF controls download (--skip-hf-controls).")

    if args.kpmp_h5ad:
        print(f"[Bonus] Pseudobulking local KPMP .h5ad: {args.kpmp_h5ad}")
        kpmp_profiles = pseudobulk_from_local_h5ad(
            h5ad_path=Path(args.kpmp_h5ad),
            output_json=proc_dir / "kpmp_profiles.json",
            target_cell_types=cfg["datasets"]["kpmp_census"]["target_cell_types"],
        )
        print(f"    -> Extracted {len(kpmp_profiles)} KPMP human kidney pseudobulk profiles.")

    print("Dataset preparation complete.")


if __name__ == "__main__":
    main()
