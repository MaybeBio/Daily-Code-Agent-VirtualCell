#!/usr/bin/env python3
"""Step 10: Build Exp B2 (8 drugs x 10 individual KPMP AKI donors = 80 prompts) + Exp B3 (3 new hits x 2 Tahoe tumors = 6 prompts) & query FAERS."""

from __future__ import annotations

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
from cisprotect.validation.faers import OpenFdaFaersClient

VERIFY_8_DRUGS = [
    "FENOFIBRATE",
    "BARICITINIB",
    "ILOPROST",
    "VORINOSTAT",
    "GUANABENZ",
    "TELMISARTAN",
    "BICALUTAMIDE",
    "PANTOPRAZOLE",  # #60/60 dead-last negative nephrotoxin control!
]

NEW_TUMOR_DRUGS = ["ILOPROST", "GUANABENZ", "BICALUTAMIDE"]

NEW_FAERS_DRUGS = [
    "ILOPROST",
    "GUANABENZ",
    "BICALUTAMIDE",
    "LANSOPRAZOLE",
    "ISOSORBIDE DINITRATE",
    "ADENOSINE",
    "APOMORPHINE",
    "BETAXOLOL",
    "GLYBURIDE",
]


def main() -> None:
    cfg = load_config()
    proc_dir = resolve_path(cfg, "data_processed")
    prompts_dir = resolve_path(cfg, "prompts_dir")
    res_dir = resolve_path(cfg, "results_dir")

    panel_60 = pd.read_csv(proc_dir / "organic_fda_60_rescue_panel.csv").set_index("drug_name_upper")
    donor_profs = json.loads((proc_dir / "kpmp_20donor_pt_profiles.json").read_text(encoding="utf-8"))
    aki_donors = [p for p in donor_profs if p["group"] == "aki"]
    tahoe_md = json.loads((proc_dir / "tahoe_mean_deltas.json").read_text(encoding="utf-8"))
    tumor_profs = json.loads((proc_dir / "tumor_profiles.json").read_text(encoding="utf-8"))[:2]

    records: list[dict[str, Any]] = []

    # 1. 8 drugs x 10 individual adult human KPMP AKI donors = 80 prompts
    for drug_u in VERIFY_8_DRUGS:
        row = panel_60.loc[drug_u]
        spec = DrugSpec(name=str(row["drug_name"]), smiles=str(row["smiles"]), concentration_um=1.0)
        pert_txt = spec.to_block()
        for prof in aki_donors:
            genes = prof["genes"]
            ctrl = np.asarray(prof["expression"], dtype=np.float32)
            base = compute_mean_shift_baseline(ctrl, genes, tahoe_md)
            prompt = build_cellgemma_prompt(pert_txt, genes, ctrl, base, top_k=1000)
            records.append(
                {
                    "prompt_id": f"expB2_{prof['profile_id']}__{drug_u}",
                    "phase": "expB2_10donor_aki_verification",
                    "compartment": "kidney_aki_donor",
                    "profile_id": prof["profile_id"],
                    "donor_id": prof["donor_id"],
                    "candidate_drug": drug_u,
                    "mechanism_class": str(row["mechanism_class"]),
                    "prompt": prompt,
                }
            )

    # 2. Combinatorial Cisplatin + 3 new blind ChEMBL hits on 2 Tahoe solid tumors = 6 prompts
    cisp_cfg = cfg["cisplatin"]
    cisp_spec = DrugSpec(cisp_cfg["drug_name"], cisp_cfg["smiles"], float(cisp_cfg["screen_concentration_um"]))
    for drug_u in NEW_TUMOR_DRUGS:
        row = panel_60.loc[drug_u]
        cand_spec = DrugSpec(name=str(row["drug_name"]), smiles=str(row["smiles"]), concentration_um=1.0)
        combo_txt = format_combinatorial_drugs([cisp_spec, cand_spec])
        for tp in tumor_profs:
            genes = tp["genes"]
            ctrl = np.asarray(tp["expression"], dtype=np.float32)
            base = compute_mean_shift_baseline(ctrl, genes, tahoe_md)
            prompt = build_cellgemma_prompt(combo_txt, genes, ctrl, base, top_k=1000)
            records.append(
                {
                    "prompt_id": f"expB3_{tp['profile_id']}__{drug_u}",
                    "phase": "expB3_tumor_safety",
                    "compartment": "tumor",
                    "profile_id": tp["profile_id"],
                    "condition": "cisplatin_plus_drug",
                    "candidate_drug": drug_u,
                    "mechanism_class": str(row["mechanism_class"]),
                    "prompt": prompt,
                }
            )

    out_jsonl = prompts_dir / "expB2_B3_10donor_and_tumor_verification.jsonl"
    with out_jsonl.open("w", encoding="utf-8") as fh:
        for r in records:
            fh.write(json.dumps(r) + "\n")
    print(f"Wrote {len(records)} verification prompts (80 10-donor AKI + 6 tumor safety) -> {out_jsonl}")

    # 3. Live OpenFDA FAERS query on new blind ChEMBL drugs in the 79,026-patient cisplatin cohort
    print("Querying OpenFDA FAERS (cisplatin cohort) for new blind ChEMBL discoveries...")
    client = OpenFdaFaersClient(
        api_url=cfg["faers"]["api_url"],
        index_drug=cfg["faers"]["index_drug"],
        aki_smq_terms=cfg["faers"]["aki_smq_terms"],
    )
    role_map = {d: str(panel_60.loc[d, "mechanism_class"]) if d in panel_60.index else "chembl_hit" for d in NEW_FAERS_DRUGS}
    new_faers = client.evaluate_candidate_drugs(NEW_FAERS_DRUGS, role_map=role_map, min_coexposure=30)
    new_faers.to_csv(res_dir / "faers_new_chembl_hits.csv", index=False)
    cols = ["drug_name", "coexposure_total", "aki_with_drug_a", "aki_rate_with_drug", "ror", "ror_ci_low", "ror_ci_high", "fdr_bh", "signal_class"]
    print(new_faers[[c for c in cols if c in new_faers.columns]].to_string(index=False))


if __name__ == "__main__":
    main()
