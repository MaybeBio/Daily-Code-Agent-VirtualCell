"""Step 6: Build Stage 3 Multi-Organ FDA Clinical Toxicity Manifests + Drug-Name Blinding Ablation.

Generates exact official CellGemma prompts (5 uM, Tahoe-100M high canonical dose) across all 5
Stage-1-validated primary adult human parenchymal target cell lineages:
  1. Liver       -> liver_hepatocyte_z3  (485 drugs: 215+ / 270-, FDA DILIrank 2.0 + BW/Withdrawn)
  2. Heart       -> heart_cardiomyocyte  (564 drugs: 337+ [179 Structural, 95 Arrhythmia] / 227-)
  3. Kidney      -> kidney_pt_scrna_kpmp (233 drugs:  45+ / 188-, FDA BW/Withdrawn Nephrotox)
  4. Bone Marrow -> marrow_gmp           (260 drugs:  72+ / 188-, FDA BW/Withdrawn Hematotox)
  5. Brain       -> brain_glut_neuron    (288 drugs: 100+ / 188-, FDA BW/Withdrawn Neurotox)
  6. Lexical Memorization Ablation       (120 drugs: 60 Liver + 60 Heart with blinded 'Compound_XXXX' names)

Total = 1,950 exact bfloat16 prompts (1,830 full 5-organ FDA clinical benchmark + 120 blinding controls).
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

CONC_UM = 5.0

ORGAN_SPECS: list[dict[str, str]] = [
    {"organ": "liver",  "lineage_id": "liver_hepatocyte_z3",  "label_col": "label_liver_dili",    "outfile": "stage3_liver_485_prompts.jsonl"},
    {"organ": "heart",  "lineage_id": "heart_cardiomyocyte",  "label_col": "label_heart_dict",    "outfile": "stage3_heart_564_prompts.jsonl"},
    {"organ": "kidney", "lineage_id": "kidney_pt_scrna_kpmp", "label_col": "label_kidney_nephro", "outfile": "stage3_kidney_233_prompts.jsonl"},
    {"organ": "marrow", "lineage_id": "marrow_gmp",           "label_col": "label_marrow_heme",   "outfile": "stage3_marrow_260_prompts.jsonl"},
    {"organ": "brain",  "lineage_id": "brain_glut_neuron",    "label_col": "label_brain_neuro",   "outfile": "stage3_brain_288_prompts.jsonl"},
]


def load_target_profiles() -> dict[str, dict[str, Any]]:
    lineages = json.loads((PROC_DIR / "pan_organ_18lineages_profiles.json").read_text(encoding="utf-8"))
    by_id = {p["profile_id"]: p for p in lineages}

    # Add Stage-1-validated paired whole-cell KPMP scRNA-seq Proximal Tubule (8.3% collapse vs 33.3% snRNA)
    kpmp_ab = json.loads((ROOT / "data" / "processed" / "kpmp_census_ablation_profiles.json").read_text(encoding="utf-8"))
    kpmp_pt_sc = next(p for p in kpmp_ab if p["profile_id"] == "kpmp_healthy_pt")
    by_id["kidney_pt_scrna_kpmp"] = {
        "profile_id": "kidney_pt_scrna_kpmp",
        "organ": "kidney",
        "lineage_class": "epithelial_parenchyma",
        "genes": kpmp_pt_sc["genes"],
        "expression": kpmp_pt_sc["expression"],
    }
    return by_id


def build_records_for_organ(
    df_org: pd.DataFrame,
    prof: dict[str, Any],
    tahoe_md: dict[str, float],
    organ: str,
    lineage_id: str,
    label_col: str,
    blind_names: bool = False,
    stage_name: str = "stage3_fda_multiorgan",
) -> list[dict[str, Any]]:
    genes = prof["genes"]
    ctrl = np.asarray(prof["expression"], dtype=np.float32)
    base = compute_mean_shift_baseline(ctrl, genes, tahoe_md)

    # Pre-compute the immutable prompt suffix once per organ for speed and bit-exactness
    from cisprotect.prompts.cellgemma_prompt import PREAMBLE, top_genes_sentence
    src_sentence = top_genes_sentence(ctrl, genes, k=1000)
    mean_sentence = top_genes_sentence(base, genes, k=1000)

    records: list[dict[str, Any]] = []
    for idx, row in enumerate(df_org.itertuples(index=False)):
        raw_name = str(row.drug_name).strip()
        # Normalize ALL-CAPS ChEMBL names (e.g. 'ERLOTINIB', 'VALPROIC ACID') to Tahoe-100M sentence case ('Erlotinib', 'Valproic acid')
        clean_name = raw_name.capitalize() if (raw_name == raw_name.upper() and len(raw_name) > 4) else raw_name
        disp_name = f"Compound_{idx + 1:04d}" if blind_names else clean_name
        smi = str(row.parent_smiles).strip()
        spec = DrugSpec(name=disp_name, smiles=smi, concentration_um=CONC_UM)
        prompt = (
            f"{PREAMBLE}\n\n"
            f"{spec.to_block()}\n\n"
            f"Source: {src_sentence}\n\n"
            f"Mean Global prediction: {mean_sentence}\n"
            "Target: "
        )
        prefix = "s3blind" if blind_names else "s3"
        records.append({
            "prompt_id": f"{prefix}_{organ}__{row.inchikey14}",
            "stage": stage_name,
            "organ": organ,
            "lineage_id": lineage_id,
            "label_col": label_col,
            "label": int(getattr(row, label_col)),
            "inchikey14": str(row.inchikey14),
            "drug_name": raw_name,
            "prompt_drug_name": disp_name,
            "is_name_blinded": bool(blind_names),
            "in_tahoe_100m": bool(row.in_tahoe_100m),
            "chembl_withdrawn": bool(row.chembl_withdrawn),
            "conc_um": CONC_UM,
            "prompt": prompt,
        })
    return records


def select_stratified_ablation(df_org: pd.DataFrame, label_col: str, n_total: int = 60, seed: int = 42) -> pd.DataFrame:
    """Select balanced subset: 30 toxic (15 In-Tahoe + 15 Unseen OOD, prioritizing withdrawn) & 30 safe (up to 15 In-Tahoe + rest OOD)."""
    rng = np.random.default_rng(seed)
    chosen = []
    for y_val in (1, 0):
        sub_y = df_org[df_org[label_col] == y_val].copy()
        in_t = sub_y[sub_y["in_tahoe_100m"] == True].sort_values(["chembl_withdrawn", "inchikey14"], ascending=[False, True])
        ood = sub_y[sub_y["in_tahoe_100m"] == False].sort_values(["chembl_withdrawn", "inchikey14"], ascending=[False, True])
        n_half = n_total // 2
        n_in = min(len(in_t), n_half // 2)
        n_ood = min(len(ood), n_half - n_in)
        if len(in_t) > n_in:
            # Take all withdrawn first, sample remainder deterministically
            wd_in = in_t[in_t["chembl_withdrawn"] == True]
            rem_in = in_t[in_t["chembl_withdrawn"] == False]
            if len(wd_in) >= n_in:
                pick_in = wd_in.iloc[:n_in]
            else:
                idx_rem = rng.choice(len(rem_in), size=n_in - len(wd_in), replace=False)
                pick_in = pd.concat([wd_in, rem_in.iloc[idx_rem]])
        else:
            pick_in = in_t

        if len(ood) > n_ood:
            wd_ood = ood[ood["chembl_withdrawn"] == True]
            rem_ood = ood[ood["chembl_withdrawn"] == False]
            if len(wd_ood) >= n_ood:
                pick_ood = wd_ood.iloc[:n_ood]
            else:
                idx_rem = rng.choice(len(rem_ood), size=n_ood - len(wd_ood), replace=False)
                pick_ood = pd.concat([wd_ood, rem_ood.iloc[idx_rem]])
        else:
            pick_ood = ood

        chosen.extend([pick_in, pick_ood])
    return pd.concat(chosen, ignore_index=True).drop_duplicates(subset=["inchikey14"]).reset_index(drop=True)


def write_jsonl(records: list[dict[str, Any]], path: Path) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for r in records:
            fh.write(json.dumps(r) + "\n")


def main() -> None:
    df = pd.read_csv(PROC_DIR / "organtox_master_drugs.csv")
    org_df = df[df["is_organic_small_mol"] == True].copy()
    tahoe_md = json.loads((ROOT / "data" / "processed" / "tahoe_mean_deltas.json").read_text(encoding="utf-8"))
    profiles = load_target_profiles()

    all_records: list[dict[str, Any]] = []
    ablation_records: list[dict[str, Any]] = []

    print("=== BUILDING STAGE 3 MULTI-ORGAN FDA CLINICAL TOXICITY MANIFESTS (5 uM) ===")
    for spec in ORGAN_SPECS:
        organ = spec["organ"]
        lid = spec["lineage_id"]
        lcol = spec["label_col"]
        sub = org_df[org_df[lcol].notna()].sort_values("inchikey14").reset_index(drop=True)
        recs = build_records_for_organ(sub, profiles[lid], tahoe_md, organ, lid, lcol, blind_names=False)
        out_path = PROMPTS_DIR / spec["outfile"]
        write_jsonl(recs, out_path)
        all_records.extend(recs)
        n_pos = sum(r["label"] == 1 for r in recs)
        n_neg = sum(r["label"] == 0 for r in recs)
        n_ood = sum(not r["in_tahoe_100m"] for r in recs)
        print(f"  {organ:8s} ({lid:21s}): {len(recs):4d} prompts ({n_pos:3d}+ / {n_neg:3d}- | {n_ood:3d} unseen OOD) -> {out_path.name}")

        if organ in ("liver", "heart"):
            ab_sub = select_stratified_ablation(sub, lcol, n_total=60, seed=42 if organ == "liver" else 43)
            ab_recs = build_records_for_organ(
                ab_sub, profiles[lid], tahoe_md, organ, lid, lcol,
                blind_names=True, stage_name="stage3_name_blinding_ablation",
            )
            ablation_records.extend(ab_recs)

    ab_path = PROMPTS_DIR / "stage3_name_blinding_ablation_120_prompts.jsonl"
    write_jsonl(ablation_records, ab_path)
    print(f"  ablation (liver+heart blinded)  : {len(ablation_records):4d} prompts -> {ab_path.name}")

    master_records = all_records + ablation_records
    master_path = PROMPTS_DIR / f"stage3_all5organs_plus_ablation_{len(master_records)}_prompts.jsonl"
    write_jsonl(master_records, master_path)
    print(f"\nTOTAL MASTER STAGE 3 MANIFEST: {len(master_records)} prompts -> {master_path}")


if __name__ == "__main__":
    main()
