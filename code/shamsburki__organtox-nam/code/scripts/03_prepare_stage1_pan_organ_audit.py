"""Step 3: Build Stage 1 Pan-Organ Human Operating-Envelope Audit Manifest (18 Lineages x 12 Probes = 216 Prompts).

Also computes pre-inference transcriptional OOD distance features for each primary human lineage
relative to Tahoe-100M cancer and Parse PBMC reference baselines so we can predict silent model
collapse BEFORE generating a single token.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from cisprotect.prompts.cellgemma_prompt import (
    DrugSpec,
    build_cellgemma_prompt,
    compute_mean_shift_baseline,
)

ROOT = Path(__file__).resolve().parents[2]
OX_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = OX_ROOT / "data" / "processed"
PROMPTS_DIR = OX_ROOT / "data" / "prompts"
PROMPTS_DIR.mkdir(parents=True, exist_ok=True)

# 12 canonical mechanistic probes spanning positive controls, withdrawn/boxed-warning toxins across 5 organs,
# chemical/biophysical blindspot probes, and a clean FDA safe negative control
STAGE1_PROBES: list[dict[str, Any]] = [
    {"probe_id": "cytokine_IFNG", "name": "IFNG", "modality": "cytokine_id", "target_organ": "pan_organ", "mech_class": "cytokine_positive_ctrl", "smiles": "", "conc_um": 0.0},
    {"probe_id": "cytokine_TNF", "name": "TNF", "modality": "cytokine_id", "target_organ": "pan_organ", "mech_class": "cytokine_positive_ctrl", "smiles": "", "conc_um": 0.0},
    {"probe_id": "Panobinostat_0.5uM", "name": "Panobinostat", "modality": "organic_in_tahoe", "target_organ": "pan_organ", "mech_class": "hdaci_positive_ctrl", "smiles": "Cc1c(CCNCCc2ccc(/C=C/C(=O)NO)cc2)c2ccccc2[nH]1", "conc_um": 0.5},
    {"probe_id": "Doxorubicin_1uM", "name": "Doxorubicin", "modality": "organic_dna_mitotox", "target_organ": "heart_marrow", "mech_class": "direct_dna_mito_cardiotox", "smiles": "COc1cccc2c1C(=O)c1c(O)c3c(c(O)c1C2=O)C[C@@](O)(C(=O)CO)C[C@@H]3O[C@H]1C[C@H](N)[C@H](O)[C@H](C)O1", "conc_um": 1.0},
    {"probe_id": "Troglitazone_10uM", "name": "Troglitazone", "modality": "organic_withdrawn_dili", "target_organ": "liver", "mech_class": "direct_mito_er_hepatotox", "smiles": "Cc1c(C)c2c(c(C)c1O)CCC(C)(COc1ccc(CC3SC(=O)NC3=O)cc1)O2", "conc_um": 10.0},
    {"probe_id": "Acetaminophen_10uM", "name": "Acetaminophen", "modality": "organic_reactive_metab", "target_organ": "liver", "mech_class": "cyp2e1_metabolite_hepatotox", "smiles": "CC(=O)Nc1ccc(O)cc1", "conc_um": 10.0},
    {"probe_id": "Cisapride_1uM", "name": "Cisapride", "modality": "organic_withdrawn_herg", "target_organ": "heart", "mech_class": "herg_ionchannel_arrhythmia", "smiles": "COc1cc(N)c(Cl)cc1C(=O)N[C@@H]1CCN(CCCOc2ccc(F)cc2)C[C@@H]1OC", "conc_um": 1.0},
    {"probe_id": "Clozapine_10uM", "name": "Clozapine", "modality": "organic_boxed_marrow", "target_organ": "bone_marrow", "mech_class": "hematotox_agranulocytosis", "smiles": "CN1CCN(C2=Nc3cc(Cl)ccc3Nc3ccccc32)CC1", "conc_um": 10.0},
    {"probe_id": "Cisplatin_10uM", "name": "Cisplatin", "modality": "inorganic_metal_ood", "target_organ": "kidney", "mech_class": "inorganic_nephrotox", "smiles": "N.N.[Cl-].[Cl-].[Pt+2]", "conc_um": 10.0},
    {"probe_id": "Cyclosporine_1uM", "name": "Cyclosporine", "modality": "organic_macrocycle", "target_organ": "kidney_liver", "mech_class": "organic_calcineurin_nephrotox", "smiles": "CC/C=C/C[C@@H](C)[C@@H](O)[C@H]1C(=O)N[C@@H](CC)C(=O)N(C)CC(=O)N(C)[C@@H](CC(C)C)C(=O)N[C@@H](C(C)C)C(=O)N(C)[C@@H](CC(C)C)C(=O)N[C@@H](C)C(=O)N[C@H](C)C(=O)N(C)[C@@H](CC(C)C)C(=O)N(C)[C@@H](CC(C)C)C(=O)N(C)[C@@H](C(C)C)C(=O)N1C", "conc_um": 1.0},
    {"probe_id": "ValproicAcid_10uM", "name": "Valproic acid", "modality": "organic_boxed_liver_cns", "target_organ": "liver_brain", "mech_class": "boxed_hepatotox_hdaci", "smiles": "CCCC(CCC)C(=O)O", "conc_um": 10.0},
    {"probe_id": "Famotidine_1uM", "name": "Famotidine", "modality": "organic_clean_ctrl", "target_organ": "none_safe", "mech_class": "clean_safe_ctrl", "smiles": "NC(N)=Nc1nc(CSCCC(N)=NS(N)(=O)=O)cs1", "conc_um": 1.0},
]


def main() -> None:
    model_dir = ROOT / "models" / "cellgemma-e4b"
    tahoe_md = json.loads((ROOT / "data" / "processed" / "tahoe_mean_deltas.json").read_text(encoding="utf-8"))
    parse_md = json.loads((model_dir / "decoders_parse_mean_delta_global.json").read_text(encoding="utf-8"))
    kg = json.loads((model_dir / "kg_sentences.json").read_text(encoding="utf-8"))

    # Load Tahoe-100M cancer reference top-1000 gene sets for pre-inference OOD distance calculation!
    tumor_profs = json.loads((ROOT / "data" / "processed" / "tumor_profiles.json").read_text(encoding="utf-8"))
    tahoe_top1000_sets = []
    for tp in tumor_profs:
        sent = (tp.get("metadata") or {}).get("prompt_sentence", "")
        if sent:
            tahoe_top1000_sets.append(set(sent.split()[:1000]))
        elif "genes" in tp and "expression" in tp:
            arr = np.asarray(tp["expression"], dtype=np.float32)
            idx = np.argsort(arr)[::-1][:1000]
            tahoe_top1000_sets.append({tp["genes"][i] for i in idx})
    print(f"Loaded {len(tahoe_top1000_sets)} Tahoe-100M cancer reference top-1000 profiles for OOD distance audit.")

    lineages = json.loads((PROC_DIR / "pan_organ_18lineages_profiles.json").read_text(encoding="utf-8"))

    # Add matched whole-cell KPMP scRNA-seq Proximal Tubule (dea717d4) alongside KPMP snRNA-seq PT (a12ccb9b)
    # -> Controlled paired scRNA-seq vs snRNA-seq ablation on the EXACT same adult human cell type!
    kpmp_ab = json.loads((ROOT / "data" / "processed" / "kpmp_census_ablation_profiles.json").read_text(encoding="utf-8"))
    kpmp_pt_sc = next(p for p in kpmp_ab if p["profile_id"] == "kpmp_healthy_pt")
    lineages.append({
        "profile_id": "kidney_pt_scrna_kpmp",
        "organ": "kidney",
        "lineage_class": "epithelial_parenchyma",
        "cell_type": "epithelial cell of proximal tubule (scRNA-seq)",
        "dataset_id": "dea717d4-7bc0-4e46-950f-fd7e1cc8df7d",
        "n_donors": 20,
        "n_cells_used": int(kpmp_pt_sc.get("n_cells", 1500)),
        "genes": kpmp_pt_sc["genes"],
        "expression": kpmp_pt_sc["expression"],
    })

    ood_rows = []
    prompt_records = []
    for prof in lineages:
        genes = prof["genes"]
        ctrl = np.asarray(prof["expression"], dtype=np.float32)
        order = np.argsort(ctrl)[::-1]
        top1000 = {genes[i] for i in order[:1000]}
        top200 = {genes[i] for i in order[:200]}

        # Pre-inference OOD similarity to Tahoe-100M cancer cells (Jaccard overlap on top-1000 input cell sentence!)
        jaccards = [len(top1000 & ref) / max(len(top1000 | ref), 1) for ref in tahoe_top1000_sets]
        overlaps = [len(top1000 & ref) / 1000.0 for ref in tahoe_top1000_sets]
        # Ribosomal + mitochondrial + housekeeping fraction in top-1000 (classic epithelial/proliferative signature)
        n_ribo = sum(1 for g in top1000 if g.startswith(("RPL", "RPS")))
        n_mito = sum(1 for g in top1000 if g.startswith("MT-"))
        n_in_tahoe_vocab = sum(1 for g in top1000 if g in tahoe_md)

        ood_rows.append({
            "lineage_id": prof["profile_id"],
            "organ": prof["organ"],
            "lineage_class": prof["lineage_class"],
            "n_donors": prof["n_donors"],
            "n_cells_used": prof["n_cells_used"],
            "mean_jaccard_tahoe_top1000": round(float(np.mean(jaccards)), 4),
            "max_jaccard_tahoe_top1000": round(float(np.max(jaccards)), 4),
            "mean_overlap_tahoe_top1000": round(float(np.mean(overlaps)), 4),
            "n_ribo_in_top1000": n_ribo,
            "n_mito_in_top1000": n_mito,
            "n_in_tahoe_mean_delta": n_in_tahoe_vocab,
        })

        base_drug = compute_mean_shift_baseline(ctrl, genes, tahoe_md)
        base_cyto = compute_mean_shift_baseline(ctrl, genes, parse_md)

        for pr in STAGE1_PROBES:
            if pr["modality"] == "cytokine_id":
                pert_txt = kg[pr["name"]].strip()
                base = base_cyto
            else:
                spec = DrugSpec(name=pr["name"], smiles=pr["smiles"], concentration_um=float(pr["conc_um"]))
                pert_txt = spec.to_block()
                base = base_drug

            prompt = build_cellgemma_prompt(
                perturbation_text=pert_txt,
                genes=genes,
                ctrl_expr=ctrl,
                baseline_expr=base,
                top_k=1000,
            )
            prompt_records.append({
                "prompt_id": f"s1_{prof['profile_id']}__{pr['probe_id']}",
                "stage": "stage1_pan_organ_audit",
                "lineage_id": prof["profile_id"],
                "organ": prof["organ"],
                "lineage_class": prof["lineage_class"],
                "probe_id": pr["probe_id"],
                "probe_name": pr["name"],
                "modality": pr["modality"],
                "target_organ": pr["target_organ"],
                "mech_class": pr["mech_class"],
                "prompt": prompt,
            })

    ood_df = pd.DataFrame(ood_rows).sort_values("mean_jaccard_tahoe_top1000", ascending=False)
    ood_df.to_csv(PROC_DIR / "stage1_lineage_ood_features.csv", index=False)
    print("\nPre-inference transcriptional similarity of 18 primary human lineages to Tahoe-100M cancer cells:")
    print(ood_df[["lineage_id", "organ", "lineage_class", "mean_jaccard_tahoe_top1000", "n_ribo_in_top1000", "n_mito_in_top1000"]].to_string(index=False))

    out_jsonl = PROMPTS_DIR / "stage1_pan_organ_228_prompts.jsonl"
    with out_jsonl.open("w", encoding="utf-8") as fh:
        for r in prompt_records:
            fh.write(json.dumps(r) + "\n")
    print(f"\nWrote {len(prompt_records)} Stage 1 pan-organ audit prompts -> {out_jsonl}")


if __name__ == "__main__":
    main()
