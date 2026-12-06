#!/usr/bin/env python3
"""Curate a mechanistically diverse 27-drug FDA onconephrology panel with canonical SMILES.

Covers:
- Clinical nephroprotectants / comparators: Amifostine, Cilastatin, Mesna, Dexrazoxane
- Metabolic / PPAR / SGLT2i PT identity preservers: Empagliflozin, Dapagliflozin, Fenofibrate, Pioglitazone, Metformin
- Ferroptosis / antioxidant / mitochondrial protectors: Acetylcysteine, Edaravone, Allopurinol, Atorvastatin, Disulfiram
- Anti-inflammatory / JAK / endothelial / vasodilator agents: Dexamethasone, Baricitinib, Ruxolitinib, Colchicine, Pentoxifylline, Sildenafil, Telmisartan, Losartan
- OCT2 / epigenetic / repurposing candidates: Cimetidine, Vorinostat
- Negative / nephrotoxic controls: Ondansetron (MATE1 inhibitor), Pantoprazole (PPI), Ibuprofen (NSAID)
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests

from cisprotect.config import load_config, resolve_path
from cisprotect.prompts.cellgemma_prompt import (
    DrugSpec,
    build_cellgemma_prompt,
    compute_mean_shift_baseline,
    format_combinatorial_drugs,
)

CURATED_PANEL: list[tuple[str, str]] = [
    ("AMIFOSTINE", "clinical_protectant_benchmark"),
    ("CILASTATIN", "megalin_dpep1_blocker"),
    ("MESNA", "uroprotectant_thiol"),
    ("DEXRAZOXANE", "iron_chelator_cytoprotectant"),
    ("EMPAGLIFLOZIN", "sglt2_inhibitor"),
    ("DAPAGLIFLOZIN", "sglt2_inhibitor"),
    ("FENOFIBRATE", "ppara_fao_activator"),
    ("PIOGLITAZONE", "pparg_metabolic_modulator"),
    ("METFORMIN", "ampk_metabolic_modulator"),
    ("ACETYLCYSTEINE", "glutathione_antioxidant"),
    ("EDARAVONE", "ferroptosis_ros_scavenger"),
    ("ALLOPURINOL", "xanthine_oxidase_inhibitor"),
    ("ATORVASTATIN", "statin_pleiotropic"),
    ("DISULFIRAM", "aldh_gasdermin_inhibitor"),
    ("DEXAMETHASONE", "corticosteroid_faers_protective"),
    ("BARICITINIB", "jak1_jak2_inhibitor"),
    ("RUXOLITINIB", "jak1_jak2_inhibitor"),
    ("COLCHICINE", "nlrp3_microtubule_antiinflammatory"),
    ("PENTOXIFYLLINE", "pde_tnf_antiinflammatory"),
    ("SILDENAFIL", "pde5_cgmp_protector"),
    ("TELMISARTAN", "arb_pparg_agonist"),
    ("LOSARTAN", "arb_comparator"),
    ("CIMETIDINE", "oct2_uptake_blocker"),
    ("VORINOSTAT", "hdac_epigenetic_modulator"),
    ("ONDANSETRON", "negative_control_mate1_blocker"),
    ("PANTOPRAZOLE", "negative_control_ppi"),
    ("IBUPROFEN", "negative_control_nsaid"),
]


def lookup_smiles_pubchem_or_chembl(drug_name: str, session: requests.Session) -> tuple[str | None, str | None]:
    """Fetch canonical/isomeric SMILES from ChEMBL exact pref_name, falling back to PubChem."""
    # 1. Try ChEMBL exact match
    try:
        r = session.get(
            "https://www.ebi.ac.uk/chembl/api/data/molecule.json",
            params={"pref_name__iexact": drug_name, "limit": 1},
            timeout=20,
        )
        if r.status_code == 200:
            mols = r.json().get("molecules") or []
            if mols:
                smiles = (mols[0].get("molecule_structures") or {}).get("canonical_smiles")
                cid = mols[0].get("molecule_chembl_id")
                if smiles:
                    return smiles, cid
    except requests.RequestException:
        pass

    # 2. Fallback to PubChem PUG REST
    try:
        r = session.get(
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{drug_name}/property/CanonicalSMILES,ConnectivitySMILES/JSON",
            timeout=20,
        )
        if r.status_code == 200:
            props = (r.json().get("PropertyTable") or {}).get("Properties") or []
            if props:
                smiles = props[0].get("CanonicalSMILES") or props[0].get("ConnectivitySMILES")
                cid = f"PUBCHEM:{props[0].get('CID')}"
                if smiles:
                    return smiles, cid
    except requests.RequestException:
        pass
    return None, None


def main() -> None:
    cfg = load_config()
    proc_dir = resolve_path(cfg, "data_processed")
    prompts_dir = resolve_path(cfg, "prompts_dir")

    session = requests.Session()
    session.headers.update({"Accept": "application/json"})

    rows: list[dict[str, Any]] = []
    for drug_name, mech_class in CURATED_PANEL:
        smiles, source_id = lookup_smiles_pubchem_or_chembl(drug_name, session)
        time.sleep(0.15)
        if smiles:
            rows.append(
                {
                    "drug_name": drug_name.title(),
                    "drug_name_upper": drug_name,
                    "mechanism_class": mech_class,
                    "source_id": source_id,
                    "smiles": smiles,
                }
            )
            print(f"  [OK] {drug_name:<16} ({mech_class}) -> {smiles[:48]}")
        else:
            print(f"  [MISS] {drug_name}")

    panel_df = pd.DataFrame(rows)
    panel_csv = proc_dir / "curated_onconephrology_panel.csv"
    panel_df.to_csv(panel_csv, index=False)
    print(f"Saved {len(panel_df)} curated FDA drugs -> {panel_csv}")

    # Build Phase 2 Dual-Compartment Pareto prompt manifest for all curated drugs
    with (proc_dir / "organoid_profiles.json").open("r", encoding="utf-8") as fh:
        organoid_profiles = json.load(fh)
    with (proc_dir / "tumor_profiles.json").open("r", encoding="utf-8") as fh:
        tumor_profiles = json.load(fh)
    mean_deltas = json.loads((proc_dir / "tahoe_mean_deltas.json").read_text(encoding="utf-8"))

    # Use 1 pooled human kidney organoid + 2 diverse Tahoe solid tumor profiles -> 84 total prompts!
    kidney_profiles = [p for p in organoid_profiles if p["profile_id"] == "gse145085_pooled_control"]
    selected_tumors = tumor_profiles[:2]
    screen_profiles = kidney_profiles + selected_tumors

    cisp_cfg = cfg["cisplatin"]
    cisp_spec = DrugSpec(
        name=cisp_cfg["drug_name"],
        smiles=cisp_cfg["smiles"],
        concentration_um=float(cisp_cfg["screen_concentration_um"]),
    )
    cand_conc = float(cisp_cfg["candidate_concentration_um"])
    top_k = int(cfg["cellgemma_inference"]["top_k_genes"])

    records: list[dict[str, Any]] = []
    for prof in screen_profiles:
        genes = prof["genes"]
        ctrl_expr = np.asarray(prof["expression"], dtype=np.float32)
        baseline_expr = compute_mean_shift_baseline(ctrl_expr, genes, mean_deltas)

        # Anchor: Cisplatin alone (2 replicates for stability)
        anchor_prompt = build_cellgemma_prompt(
            perturbation_text=cisp_spec.to_block(),
            genes=genes,
            ctrl_expr=ctrl_expr,
            baseline_expr=baseline_expr,
            top_k=top_k,
        )
        for rep in range(2):
            records.append(
                {
                    "prompt_id": f"curated_anchor_{prof['profile_id']}_rep{rep}",
                    "phase": "phase2_curated_pareto",
                    "compartment": prof["compartment"],
                    "profile_id": prof["profile_id"],
                    "condition": "cisplatin_alone",
                    "candidate_drug": "CISPLATIN_ANCHOR",
                    "mechanism_class": "anchor",
                    "replicate": rep,
                    "prompt": anchor_prompt,
                }
            )

        # Combinatorial Cisplatin + Curated Drug X
        for row in panel_df.itertuples(index=False):
            cand_spec = DrugSpec(
                name=str(row.drug_name),
                smiles=str(row.smiles),
                concentration_um=cand_conc,
            )
            combo_prompt = build_cellgemma_prompt(
                perturbation_text=format_combinatorial_drugs([cisp_spec, cand_spec]),
                genes=genes,
                ctrl_expr=ctrl_expr,
                baseline_expr=baseline_expr,
                top_k=top_k,
            )
            records.append(
                {
                    "prompt_id": f"curated_{prof['profile_id']}_{row.drug_name_upper}",
                    "phase": "phase2_curated_pareto",
                    "compartment": prof["compartment"],
                    "profile_id": prof["profile_id"],
                    "condition": "cisplatin_plus_drug",
                    "candidate_drug": str(row.drug_name_upper),
                    "mechanism_class": str(row.mechanism_class),
                    "smiles": str(row.smiles),
                    "replicate": 0,
                    "prompt": combo_prompt,
                }
            )

    out_jsonl = prompts_dir / "phase2_curated_onconephrology.jsonl"
    with out_jsonl.open("w", encoding="utf-8") as fh:
        for r in records:
            fh.write(json.dumps(r) + "\n")
    print(f"Wrote {len(records)} curated Dual-Compartment Pareto prompts -> {out_jsonl}")


if __name__ == "__main__":
    main()
