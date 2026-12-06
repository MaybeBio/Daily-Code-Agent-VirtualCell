#!/usr/bin/env python3
"""Step 7: Pull real adult human KPMP single-cell pseudobulks from CZ CELLxGENE Census & build 2x2 ablation.

Queries CZ CELLxGENE Census (`cellxgene_census`) for adult human Kidney Precision Medicine Project
(KPMP) single-cell/single-nucleus profiles across:
  1. KPMP Healthy Reference Proximal Tubule (`kpmp_healthy_pt`)
  2. KPMP AKI Proximal Tubule (`kpmp_aki_pt`)
  3. KPMP Renal Endothelial Cell (`kpmp_healthy_ec`)
paired with `gse145085_pooled_control` (bulk human kidney organoid), across 6 perturbations:
  - Inorganic drug: Cisplatin (10 uM)
  - In-distribution organic drugs: Panobinostat (0.5 uM, official README benchmark), Dexamethasone (1.0 uM)
  - In-distribution cytokines (official kg_sentences.json + parse mean_delta_global): IFNG, TNF, TGFB1
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import cellxgene_census
import numpy as np
import pandas as pd
import scipy.sparse as sp

from cisprotect.config import load_config, resolve_path
from cisprotect.data.geo_organoids import load_hgnc_ensembl_to_protein_coding
from cisprotect.prompts.cellgemma_prompt import (
    DrugSpec,
    build_cellgemma_prompt,
    compute_mean_shift_baseline,
    normalize_pseudobulk,
)


def fetch_kpmp_pseudobulks(
    raw_dir: Path,
    proc_dir: Path,
    max_cells_per_group: int = 1500,
) -> list[dict[str, Any]]:
    """Query CZ CELLxGENE Census for adult human KPMP proximal tubule (healthy & AKI) + endothelial cells."""
    ens_to_hgnc = load_hgnc_ensembl_to_protein_coding(raw_dir)
    valid_pc_symbols = set(ens_to_hgnc.values())

    with cellxgene_census.open_soma(census_version="2025-11-08") as census:
        # KPMP Version 1.5 Adult Human Kidney scRNA-seq (Lake et al., 225,177 cells)
        kpmp_ids = ["dea717d4-7bc0-4e46-950f-fd7e1cc8df7d"]
        print("Using KPMP v1.5 Adult Human Kidney scRNA-seq:", kpmp_ids[0])

        # Inspect available cell_types and diseases inside KPMP datasets
        id_clause = " or ".join(f'dataset_id == "{did}"' for did in kpmp_ids)
        obs_df = (
            census["census_data"]["homo_sapiens"]
            .obs.read(
                value_filter=f"is_primary_data == True and ({id_clause})",
                column_names=["soma_joinid", "dataset_id", "donor_id", "cell_type", "disease", "assay"],
            )
            .concat()
            .to_pandas()
        )
        print(f"Total primary KPMP cells indexed: {len(obs_df):,}")
        print("Diseases in KPMP:", obs_df["disease"].value_counts().head(8).to_dict())
        print("Top cell types in KPMP:", obs_df["cell_type"].value_counts().head(10).to_dict())

        # Select 3 clean target groups
        groups_spec = [
            (
                "kpmp_healthy_pt",
                "kidney_pt_healthy",
                obs_df["cell_type"].str.contains("proximal", case=False, na=False)
                & (obs_df["disease"].str.lower() == "normal"),
            ),
            (
                "kpmp_aki_pt",
                "kidney_pt_aki",
                obs_df["cell_type"].str.contains("proximal", case=False, na=False)
                & obs_df["disease"].str.contains("acute kidney", case=False, na=False),
            ),
            (
                "kpmp_healthy_ec",
                "kidney_ec_healthy",
                obs_df["cell_type"].str.contains("endothelial", case=False, na=False)
                & (obs_df["disease"].str.lower() == "normal"),
            ),
        ]

        # Read var table once to map protein-coding symbols
        var_df = (
            census["census_data"]["homo_sapiens"]
            .ms["RNA"]
            .var.read(column_names=["soma_joinid", "feature_id", "feature_name"])
            .concat()
            .to_pandas()
        )
        var_df["hgnc"] = (
            var_df["feature_id"].astype(str).str.split(".").str[0].str.upper().map(ens_to_hgnc)
        )
        # Fallback to uppercase feature_name if in valid protein-coding set
        missing = var_df["hgnc"].isna()
        cand_sym = var_df.loc[missing, "feature_name"].astype(str).str.upper()
        var_df.loc[missing, "hgnc"] = cand_sym.where(cand_sym.isin(valid_pc_symbols), np.nan)
        pc_var = var_df.dropna(subset=["hgnc"]).drop_duplicates(subset=["hgnc"]).reset_index(drop=True)
        pc_var_joinids = pc_var["soma_joinid"].to_numpy(dtype=np.int64)
        genes = pc_var["hgnc"].tolist()
        print(f"Mapped {len(genes):,} protein-coding genes in CELLxGENE Census.")

        rng = np.random.default_rng(42)
        profiles: list[dict[str, Any]] = []

        for pid, comp, mask in groups_spec:
            sub_obs = obs_df.loc[mask]
            if sub_obs.empty:
                print(f"  [WARN] No cells matched {pid}; skipping.")
                continue
            if len(sub_obs) > max_cells_per_group:
                chosen_idx = rng.choice(len(sub_obs), size=max_cells_per_group, replace=False)
                sub_obs = sub_obs.iloc[np.sort(chosen_idx)]

            obs_joinids = sub_obs["soma_joinid"].to_numpy(dtype=np.int64)
            adata = cellxgene_census.get_anndata(
                census,
                organism="Homo sapiens",
                obs_coords=obs_joinids.tolist(),
                var_coords=pc_var_joinids.tolist(),
            )
            X = adata.X
            if sp.issparse(X):
                summed = np.asarray(X.sum(axis=0)).ravel().astype(np.float32)
            else:
                summed = np.asarray(X.sum(axis=0), dtype=np.float32).ravel()

            expr_log1p = normalize_pseudobulk(summed, target_sum=1e4)
            # Lineage sanity check print
            g2v = dict(zip(genes, expr_log1p.tolist()))
            check_markers = {
                m: round(g2v.get(m, 0.0), 2)
                for m in ["LRP2", "CUBN", "SLC5A2", "HNF4A", "HAVCR1", "VCAM1", "SPP1", "PECAM1", "KDR", "EMCN"]
            }
            print(
                f"  [OK] {pid:<18} | cells={len(sub_obs):4d} | donors={sub_obs['donor_id'].nunique():2d} "
                f"| markers={check_markers}"
            )
            profiles.append(
                {
                    "profile_id": pid,
                    "compartment": comp,
                    "source_dataset": "KPMP_CELLxGENE_Census",
                    "n_cells": int(len(sub_obs)),
                    "n_donors": int(sub_obs["donor_id"].nunique()),
                    "genes": genes,
                    "expression": expr_log1p.tolist(),
                }
            )

    out_path = proc_dir / "kpmp_census_ablation_profiles.json"
    out_path.write_text(json.dumps(profiles), encoding="utf-8")
    print(f"Saved {len(profiles)} adult KPMP pseudobulk profiles -> {out_path}")
    return profiles


def main() -> None:
    cfg = load_config()
    raw_dir = resolve_path(cfg, "data_raw")
    proc_dir = resolve_path(cfg, "data_processed")
    prompts_dir = resolve_path(cfg, "prompts_dir")
    model_dir = Path(cfg["_project_root"]) / "models" / "cellgemma-e4b"

    kpmp_profiles = fetch_kpmp_pseudobulks(raw_dir, proc_dir, max_cells_per_group=1500)

    organoid_all = json.loads((proc_dir / "organoid_profiles.json").read_text(encoding="utf-8"))
    organoid_pooled = next(p for p in organoid_all if p["profile_id"] == "gse145085_pooled_control")
    all_profiles = kpmp_profiles + [organoid_pooled]

    tahoe_md = json.loads((proc_dir / "tahoe_mean_deltas.json").read_text(encoding="utf-8"))
    parse_md = json.loads((model_dir / "decoders_parse_mean_delta_global.json").read_text(encoding="utf-8"))
    kg = json.loads((model_dir / "kg_sentences.json").read_text(encoding="utf-8"))

    # Six controlled perturbations spanning Inorganic Drug, Organic ID Drugs, and ID Cytokines
    perturbations: list[dict[str, Any]] = [
        {
            "pert_id": "cisplatin_10uM",
            "pert_modality": "drug_inorganic",
            "pert_name": "Cisplatin",
            "mean_deltas": tahoe_md,
            "text": DrugSpec("Cisplatin", "N.N.[Cl-].[Cl-].[Pt+2]", 10.0).to_block(),
        },
        {
            "pert_id": "panobinostat_0.5uM",
            "pert_modality": "drug_organic_id",
            "pert_name": "Panobinostat",
            "mean_deltas": tahoe_md,
            "text": DrugSpec(
                "Panobinostat",
                "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
                0.5,
            ).to_block(),
        },
        {
            "pert_id": "dexamethasone_1uM",
            "pert_modality": "drug_organic_id",
            "pert_name": "Dexamethasone",
            "mean_deltas": tahoe_md,
            "text": DrugSpec(
                "Dexamethasone",
                "C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@]2(C)[C@@]1(O)C(=O)CO",
                1.0,
            ).to_block(),
        },
        {
            "pert_id": "cytokine_IFNG",
            "pert_modality": "cytokine_id",
            "pert_name": "IFNG",
            "mean_deltas": parse_md,
            "text": kg["IFNG"].strip(),
        },
        {
            "pert_id": "cytokine_TNF",
            "pert_modality": "cytokine_id",
            "pert_name": "TNF",
            "mean_deltas": parse_md,
            "text": kg["TNF"].strip(),
        },
        {
            "pert_id": "cytokine_TGFB1",
            "pert_modality": "cytokine_id",
            "pert_name": "TGFB1",
            "mean_deltas": parse_md,
            "text": kg["TGFB1"].strip(),
        },
    ]

    records: list[dict[str, Any]] = []
    for prof in all_profiles:
        genes = prof["genes"]
        ctrl = np.asarray(prof["expression"], dtype=np.float32)
        for pert in perturbations:
            base = compute_mean_shift_baseline(ctrl, genes, pert["mean_deltas"])
            prompt = build_cellgemma_prompt(
                perturbation_text=pert["text"],
                genes=genes,
                ctrl_expr=ctrl,
                baseline_expr=base,
                top_k=1000,
            )
            records.append(
                {
                    "prompt_id": f"abl_{prof['profile_id']}__{pert['pert_id']}",
                    "phase": "ablation_2x2",
                    "profile_id": prof["profile_id"],
                    "compartment": prof["compartment"],
                    "pert_id": pert["pert_id"],
                    "pert_modality": pert["pert_modality"],
                    "pert_name": pert["pert_name"],
                    "prompt": prompt,
                }
            )

    out_jsonl = prompts_dir / "ablation_kpmp_vs_organoid_2x2.jsonl"
    with out_jsonl.open("w", encoding="utf-8") as fh:
        for r in records:
            fh.write(json.dumps(r) + "\n")
    print(f"Wrote {len(records)} 2x2 ablation prompts -> {out_jsonl}")


if __name__ == "__main__":
    main()
