#!/usr/bin/env python3
"""Step 2 (Local Mac): Build verbatim CellGemma JSONL prompts for Phase 1 OOD benchmark & Phase 2 Pareto screen."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from cisprotect.config import load_config, resolve_path
from cisprotect.prompts.cellgemma_prompt import (
    DrugSpec,
    build_cellgemma_prompt,
    compute_mean_shift_baseline,
    format_combinatorial_drugs,
)


def write_jsonl(records: list[dict[str, Any]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for rec in records:
            fh.write(json.dumps(rec) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Build verbatim CellGemma Stage 1 prompt JSONL manifests.")
    parser.add_argument("--config", type=str, default=None, help="Path to study_config.yaml")
    parser.add_argument("--mode", choices=["pilot", "full"], default="pilot", help="Pilot (50 drugs) vs full library")
    parser.add_argument("--max-drugs", type=int, default=None, help="Override exact number of FDA drugs to screen")
    parser.add_argument("--n-replicates", type=int, default=None, help="Override sampling replicates per prompt")
    args = parser.parse_args()

    cfg = load_config(args.config)
    proc_dir = resolve_path(cfg, "data_processed")
    prompts_dir = resolve_path(cfg, "prompts_dir")

    top_k = int(cfg["cellgemma_inference"]["top_k_genes"])
    n_reps = int(args.n_replicates or cfg["cellgemma_inference"]["n_replicates"])
    cisp_cfg = cfg["cisplatin"]

    with (proc_dir / "organoid_profiles.json").open("r", encoding="utf-8") as fh:
        organoid_profiles = json.load(fh)

    mean_deltas_path = proc_dir / "tahoe_mean_deltas.json"
    mean_deltas = json.loads(mean_deltas_path.read_text(encoding="utf-8")) if mean_deltas_path.exists() else None

    # ------------------------------------------------------------------
    # PHASE 1: OOD Human Kidney Cisplatin Benchmark (Go/No-Go Gate)
    # ------------------------------------------------------------------
    phase1_records: list[dict[str, Any]] = []
    for prof in organoid_profiles:
        genes = prof["genes"]
        ctrl_expr = np.asarray(prof["expression"], dtype=np.float32)
        baseline_expr = compute_mean_shift_baseline(ctrl_expr, genes, mean_deltas)

        for conc_um in (float(cisp_cfg["benchmark_concentration_um"]), float(cisp_cfg["screen_concentration_um"])):
            cisp_spec = DrugSpec(
                name=cisp_cfg["drug_name"],
                smiles=cisp_cfg["smiles"],
                concentration_um=conc_um,
            )
            prompt = build_cellgemma_prompt(
                perturbation_text=cisp_spec.to_block(),
                genes=genes,
                ctrl_expr=ctrl_expr,
                baseline_expr=baseline_expr,
                top_k=top_k,
            )
            for rep in range(n_reps):
                phase1_records.append(
                    {
                        "prompt_id": f"p1_{prof['profile_id']}_cisp{conc_um:g}uM_rep{rep}",
                        "phase": "phase1_ood_benchmark",
                        "compartment": prof["compartment"],
                        "profile_id": prof["profile_id"],
                        "condition": "cisplatin_alone",
                        "candidate_drug": "CISPLATIN",
                        "concentration_um": conc_um,
                        "replicate": rep,
                        "prompt": prompt,
                    }
                )

    p1_path = prompts_dir / "phase1_ood_benchmark.jsonl"
    write_jsonl(phase1_records, p1_path)
    print(f"[Phase 1] Wrote {len(phase1_records)} OOD benchmark prompts -> {p1_path}")

    # ------------------------------------------------------------------
    # PHASE 2: Dual-Compartment Pareto Screen (Kidney + Tumor)
    # ------------------------------------------------------------------
    drugs_df = pd.read_csv(proc_dir / "fda_drugs.csv")
    drug_cap = args.max_drugs if args.max_drugs is not None else (50 if args.mode == "pilot" else len(drugs_df))
    drugs_sub = drugs_df.head(drug_cap).copy()

    # Kidney profiles: prefer KPMP if generated + GSE145085 pooled control
    kidney_profiles = [p for p in organoid_profiles if p["profile_id"] == "gse145085_pooled_control"]
    kpmp_path = proc_dir / "kpmp_profiles.json"
    if kpmp_path.exists():
        kpmp_profiles = json.loads(kpmp_path.read_text(encoding="utf-8"))
        kidney_profiles.extend(kpmp_profiles[:6])

    tumor_path = proc_dir / "tumor_profiles.json"
    tumor_profiles = json.loads(tumor_path.read_text(encoding="utf-8")) if tumor_path.exists() else []
    if args.mode == "pilot":
        # Keep 3 diverse tumor profiles for rapid Colab pilot screening
        tumor_profiles = tumor_profiles[:3]

    screen_profiles = kidney_profiles + tumor_profiles
    cisp_screen = DrugSpec(
        name=cisp_cfg["drug_name"],
        smiles=cisp_cfg["smiles"],
        concentration_um=float(cisp_cfg["screen_concentration_um"]),
    )
    cand_conc = float(cisp_cfg["candidate_concentration_um"])

    phase2_records: list[dict[str, Any]] = []
    # 2A. Paired cisplatin-alone anchors for every screening profile
    for prof in screen_profiles:
        genes = prof["genes"]
        ctrl_expr = np.asarray(prof["expression"], dtype=np.float32)
        baseline_expr = compute_mean_shift_baseline(ctrl_expr, genes, mean_deltas)
        anchor_prompt = build_cellgemma_prompt(
            perturbation_text=cisp_screen.to_block(),
            genes=genes,
            ctrl_expr=ctrl_expr,
            baseline_expr=baseline_expr,
            top_k=top_k,
        )
        for rep in range(n_reps):
            phase2_records.append(
                {
                    "prompt_id": f"p2_anchor_{prof['profile_id']}_rep{rep}",
                    "phase": "phase2_pareto",
                    "compartment": prof["compartment"],
                    "profile_id": prof["profile_id"],
                    "condition": "cisplatin_alone",
                    "candidate_drug": "CISPLATIN_ANCHOR",
                    "replicate": rep,
                    "prompt": anchor_prompt,
                }
            )

        # 2B. Combinatorial Cisplatin + Candidate FDA Drug X
        for row in drugs_sub.itertuples(index=False):
            cand_spec = DrugSpec(
                name=str(row.drug_name),
                smiles=str(row.smiles),
                concentration_um=cand_conc,
            )
            combo_text = format_combinatorial_drugs([cisp_screen, cand_spec])
            combo_prompt = build_cellgemma_prompt(
                perturbation_text=combo_text,
                genes=genes,
                ctrl_expr=ctrl_expr,
                baseline_expr=baseline_expr,
                top_k=top_k,
            )
            rep_count = 1 if args.mode == "pilot" else min(n_reps, 2)
            for rep in range(rep_count):
                safe_name = str(row.drug_name_upper).replace(" ", "_").replace("/", "_")
                phase2_records.append(
                    {
                        "prompt_id": f"p2_{prof['profile_id']}_{safe_name}_rep{rep}",
                        "phase": "phase2_pareto",
                        "compartment": prof["compartment"],
                        "profile_id": prof["profile_id"],
                        "condition": "cisplatin_plus_drug",
                        "candidate_drug": str(row.drug_name_upper),
                        "chembl_id": str(row.chembl_id),
                        "smiles": str(row.smiles),
                        "replicate": rep,
                        "prompt": combo_prompt,
                    }
                )

    p2_path = prompts_dir / f"phase2_dual_compartment_{args.mode}.jsonl"
    write_jsonl(phase2_records, p2_path)
    print(
        f"[Phase 2 - {args.mode}] Wrote {len(phase2_records)} dual-compartment prompts "
        f"({len(kidney_profiles)} kidney + {len(tumor_profiles)} tumor profiles x {len(drugs_sub)} drugs) -> {p2_path}"
    )


if __name__ == "__main__":
    main()
