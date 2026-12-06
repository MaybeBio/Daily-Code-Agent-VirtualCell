#!/usr/bin/env python3
"""Step 3: Extract and cache all BioFM (`SELFormer`, `ChemBERTa`, `ESM2-35M`, `ESM2-150M`,
`AntiBERTy`), 2D Morgan/RDKit, and LLM/Text (`Qwen3-0.6B`, `RoBERTa`) embeddings locally."""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski, QED, rdMolDescriptors

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import (
    EMBEDDINGS_DIR,
    PROCESSED_DATA_DIR,
    RESULTS_DIR,
    PropertyPromptSpec,
    build_property_prompt,
    load_config,
)
from poma.models.encoders import extract_llm_prompt_embeddings, extract_masked_lm_embeddings

RDLogger.DisableLog("rdApp.*")


def compute_rdkit_morgan_and_2d(smiles_list: list[str], n_bits: int = 1024) -> np.ndarray:
    """Fast 1024-bit Morgan ECFP4 + 8 physicochemical RDKit features for strong fingerprint baselines."""
    feats = np.zeros((len(smiles_list), n_bits + 8), dtype=np.float32)
    for i, smi in enumerate(smiles_list):
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None:
            continue
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=n_bits)
        DataStructs.ConvertToNumpyArray(fp, feats[i, :n_bits])
        feats[i, n_bits + 0] = float(Descriptors.MolWt(mol)) / 500.0
        feats[i, n_bits + 1] = float(Crippen.MolLogP(mol)) / 5.0
        feats[i, n_bits + 2] = float(rdMolDescriptors.CalcTPSA(mol)) / 150.0
        feats[i, n_bits + 3] = float(QED.qed(mol))
        feats[i, n_bits + 4] = float(rdMolDescriptors.CalcFractionCSP3(mol))
        feats[i, n_bits + 5] = float(Lipinski.NumHDonors(mol)) / 5.0
        feats[i, n_bits + 6] = float(Lipinski.NumHAcceptors(mol)) / 10.0
        feats[i, n_bits + 7] = float(Lipinski.NumRotatableBonds(mol)) / 10.0
    return feats


_ANTIBODY_ASSAY_LEXICON: dict[str, tuple[str, str, str, str, str]] = {
    # GDPa1 & Jain2017 clinical developability assays -> (display_name, category, units, direction, biophysical_description)
    "Titer": (
        "Mammalian CHO Expression Titer",
        "Expression_Solubility_Humanness",
        "mg/L",
        "higher_favorable",
        "Recombinant IgG transient mammalian expression yield measuring secretory folding efficiency, aqueous solubility, and germline framework compatibility.",
    ),
    "jain_HEK": (
        "HEK293 Recombinant IgG Expression Titer",
        "Expression_Solubility_Humanness",
        "mg/L",
        "higher_favorable",
        "Transient HEK293 mammalian cell-culture IgG expression yield measuring secretory folding efficiency, aqueous solubility, and germline framework compatibility.",
    ),
    "Purity": (
        "Chromatographic IgG Purity",
        "Expression_Solubility_Humanness",
        "%",
        "higher_favorable",
        "Intact purified IgG fraction free of clipped or misfolded species, governed by quaternary VH/VL stability and absence of proteolytic cleavage liabilities.",
    ),
    "SEC %Monomer": (
        "Size-Exclusion Chromatography Monomer Fraction",
        "Expression_Solubility_Humanness",
        "% monomer",
        "higher_favorable",
        "Monomeric native IgG percentage on SEC-HPLC measuring resistance to soluble high-molecular-weight aggregation, hydrophobic patch clustering, and disulfide scrambling.",
    ),
    "HIC": (
        "Hydrophobic Interaction Chromatography Retention Time",
        "Hydrophobicity_Surface_Aggregation",
        "minutes",
        "lower_favorable",
        "Ammonium-sulfate gradient HIC elution retention time directly measuring exposed antibody surface hydrophobicity, CDR aromatic/nonpolar patches, and spatial aggregation propensity.",
    ),
    "jain_HICRT": (
        "Hydrophobic Interaction Chromatography Retention Time",
        "Hydrophobicity_Surface_Aggregation",
        "minutes",
        "lower_favorable",
        "Ammonium-sulfate gradient HIC elution retention time directly measuring exposed antibody surface hydrophobicity, CDR aromatic/nonpolar patches, and spatial aggregation propensity.",
    ),
    "HAC": (
        "Hydrophobic Adsorption Chromatography Retention",
        "Hydrophobicity_Surface_Aggregation",
        "minutes",
        "lower_favorable",
        "Hydrophobic matrix adsorption retention time measuring solvent-exposed nonpolar and aromatic CDR/framework side-chain patches.",
    ),
    "SMAC": (
        "Stand-Up Monolayer Adsorption Chromatography Retention",
        "Hydrophobicity_Surface_Aggregation",
        "minutes",
        "lower_favorable",
        "Stand-up monolayer adsorption chromatography retention time quantifying colloidal membrane/monolayer stickiness driven by exposed hydrophobic and aromatic surface patches.",
    ),
    "jain_SMACRT": (
        "Stand-Up Monolayer Adsorption Chromatography Retention",
        "Hydrophobicity_Surface_Aggregation",
        "minutes",
        "lower_favorable",
        "Stand-up monolayer adsorption chromatography retention time quantifying colloidal membrane/monolayer stickiness driven by exposed hydrophobic and aromatic surface patches.",
    ),
    "AC-SINS_pH6.0": (
        "AC-SINS Self-Interaction Plasmon Shift (pH 6.0)",
        "Electrostatics_SelfInteraction_Polyreactivity",
        "nm shift",
        "lower_favorable",
        "Affinity-capture self-interaction nanoparticle spectroscopy wavelength red-shift at formulation pH 6.0 measuring reversible antibody-antibody self-association, charge dipole attraction, and viscosity risk.",
    ),
    "AC-SINS_pH7.4": (
        "AC-SINS Self-Interaction Plasmon Shift (pH 7.4)",
        "Electrostatics_SelfInteraction_Polyreactivity",
        "nm shift",
        "lower_favorable",
        "Affinity-capture self-interaction nanoparticle spectroscopy wavelength red-shift at physiological pH 7.4 measuring colloidal antibody self-association, electrostatic patch attraction, and aggregation risk.",
    ),
    "jain_ACSINS": (
        "AC-SINS Self-Interaction Plasmon Shift",
        "Electrostatics_SelfInteraction_Polyreactivity",
        "nm shift",
        "lower_favorable",
        "Affinity-capture self-interaction nanoparticle spectroscopy wavelength red-shift at physiological pH measuring colloidal antibody self-association, electrostatic patch attraction, and aggregation risk.",
    ),
    "jain_SGACSINS": (
        "Salt-Gradient AC-SINS Colloidal Self-Interaction",
        "Electrostatics_SelfInteraction_Polyreactivity",
        "mM ammonium sulfate",
        "lower_favorable",
        "Salt-gradient affinity-capture self-interaction nanoparticle spectroscopy measuring electrostatic and hydrophobic antibody-antibody self-association propensity.",
    ),
    "jain_CSIBLI": (
        "Clone Self-Interaction Bio-Layer Interferometry",
        "Electrostatics_SelfInteraction_Polyreactivity",
        "nm BLI response",
        "lower_favorable",
        "Bio-layer interferometry homotypic clone self-interaction signal quantifying reversible Fab-Fab colloidal self-association driven by surface charge asymmetry and hydrophobic patches.",
    ),
    "jain_SAS": (
        "Accelerated Stability Loss Rate",
        "Thermostability_Conformational_Stability",
        "slope",
        "lower_favorable",
        "Long-term thermal stress monomer loss slope measuring conformational unfolding susceptibility and colloidal aggregation under elevated temperature storage.",
    ),
    "PR_CHO": (
        "CHO Membrane Polyspecificity Reagent Binding",
        "Electrostatics_SelfInteraction_Polyreactivity",
        "flow cytometry score",
        "lower_favorable",
        "Solubilized CHO membrane protein polyspecificity reagent binding measuring non-specific off-target polyreactivity driven by positively charged and aromatic CDR patches.",
    ),
    "PR_Ova": (
        "Ovalbumin Non-Specific Polyreactivity Binding",
        "Electrostatics_SelfInteraction_Polyreactivity",
        "ELISA/FACS score",
        "lower_favorable",
        "Non-specific ovalbumin cross-reactivity binding measuring promiscuous electrostatic and hydrophobic paratope stickiness associated with rapid clearance.",
    ),
    "jain_PSR": (
        "Polyspecificity Reagent Membrane Binding",
        "Electrostatics_SelfInteraction_Polyreactivity",
        "FACS binding score",
        "lower_favorable",
        "Solubilized mammalian membrane protein polyspecificity reagent binding measuring non-specific off-target polyreactivity driven by positively charged and aromatic CDR patches.",
    ),
    "jain_BVPELISA": (
        "Baculovirus Particle Polyreactivity ELISA",
        "Electrostatics_SelfInteraction_Polyreactivity",
        "fold over background",
        "lower_favorable",
        "Baculovirus particle (BVP) lipid/protein ELISA measuring non-specific membrane/viral stickiness and fast pharmacokinetic clearance risk from excess positive CDR charge and hydrophobicity.",
    ),
    "jain_ELISA": (
        "Multi-Antigen Polyreactivity Panel ELISA",
        "Electrostatics_SelfInteraction_Polyreactivity",
        "fold over background",
        "lower_favorable",
        "Multi-reagent non-specific ELISA (ssDNA, dsDNA, insulin, LPS, KLH, cardiolipin) measuring off-target electrostatic and hydrophobic polyreactivity.",
    ),
    "jain_CICRT": (
        "Cross-Interaction Chromatography Retention Time",
        "Electrostatics_SelfInteraction_Polyreactivity",
        "minutes",
        "lower_favorable",
        "Polyclonal human IgG column cross-interaction chromatography retention time measuring heterotypic immunoglobulin stickiness and colloidal non-specificity.",
    ),
    "Tonset": (
        "Thermal Unfolding Onset Temperature (Tonset)",
        "Thermostability_Conformational_Stability",
        "deg C",
        "higher_favorable",
        "Differential scanning fluorimetry onset temperature of conformational unfolding governed by Fv beta-sandwich packing, hydrogen-bond network, and disulfide core stability.",
    ),
    "Tm1": (
        "First Fab/CH2 Melting Transition Temperature (Tm1)",
        "Thermostability_Conformational_Stability",
        "deg C",
        "higher_favorable",
        "Primary differential scanning fluorimetry thermal melting midpoint temperature measuring Fv/Fab conformational folding free energy, aliphatic core packing, and thermal stability.",
    ),
    "Tm2": (
        "Second Fab Melting Transition Temperature (Tm2)",
        "Thermostability_Conformational_Stability",
        "deg C",
        "higher_favorable",
        "Secondary high-temperature Fab unfolding transition midpoint measuring cooperative VH-VL domain stability and resistance to irreversible thermal denaturation.",
    ),
    "jain_Tm": (
        "Fab Thermal Melting Temperature (Tm)",
        "Thermostability_Conformational_Stability",
        "deg C",
        "higher_favorable",
        "Fab differential scanning fluorimetry thermal melting midpoint temperature measuring Fv/Fab conformational folding stability, core packing, and resistance to thermal denaturation.",
    ),
}


def build_antibody_property_prompt_spec(prop_name: str, domain_source: str = "") -> PropertyPromptSpec:
    """Create dataset-agnostic, biophysically grounded natural-language prompt specifications
    that bridge sequence/3D pretraining descriptors and clinical developability assays."""
    del domain_source  # Intentionally unused so dataset source tags never leak into prompts
    if prop_name in _ANTIBODY_ASSAY_LEXICON:
        title, cat, units, direction, desc = _ANTIBODY_ASSAY_LEXICON[prop_name]
        return PropertyPromptSpec(
            endpoint_id=prop_name,
            display_name=title,
            domain="antibody",
            category=cat,
            task_type="regression",
            units=units,
            normalization="Yeo-Johnson z-score",
            direction=direction,
            description=desc,
        )

    p_low = prop_name.lower()
    clean_title = (
        prop_name.replace("AbChain_", "Fv Sequence ")
        .replace("AbStruc_", "Fv 3D Structure ")
        .replace("seq_", "Sequence ")
        .replace("_", " ")
    )

    if any(k in p_low for k in ("hydrophob", "gravy", "lauer_sap", "lauer_di", "hmom", "aromatic", "nonpolar", "sasa")):
        cat = "Hydrophobicity_Surface_Aggregation"
        direction = "lower_favorable"
        desc = (
            f"Antibody surface hydrophobicity, solvent-accessible nonpolar/aromatic patch exposure, "
            f"and spatial aggregation propensity descriptor ({clean_title}), governing HIC, SMAC, and colloidal aggregation."
        )
    elif any(k in p_low for k in ("charge", "pi", "basic", "acidic", "ibonds", "cation_pi", "hetrgen")):
        cat = "Electrostatics_SelfInteraction_Polyreactivity"
        direction = "higher_or_window_favorable"
        desc = (
            f"Antibody pH-dependent electrostatic net charge, isoelectric point, and surface charge patch asymmetry "
            f"descriptor ({clean_title}), governing AC-SINS self-interaction, CIC, and PSR/BVP polyreactivity."
        )
    elif any(k in p_low for k in ("solubility", "humanness", "immunopeptide", "min_rank", "binders", "average_rank", "polar")):
        cat = "Expression_Solubility_Humanness"
        direction = "higher_favorable" if ("solubility" in p_low or "humanness" in p_low or "polar" in p_low) else "lower_favorable"
        desc = (
            f"Antibody aqueous solubility, human germline repertoire humanness, and MHC-II immunogenicity profile "
            f"descriptor ({clean_title}), governing CHO/HEK expression titer and monomer recovery."
        )
    elif any(k in p_low for k in ("liability", "free_cys", "unpaired", "deamid", "isom", "glyco", "cleav", "clash")):
        cat = "Chemical_Disulfide_Liability"
        direction = "lower_favorable"
        desc = (
            f"Antibody chemical degradation motif, unpaired reactive cysteine, or steric clash burden "
            f"({clean_title}), governing chemical stability, disulfide integrity, and purity."
        )
    else:
        cat = "Thermostability_Conformational_Stability"
        direction = "lower_favorable" if ("instaindex" in p_low or "folding_energy" in p_low) else "higher_favorable"
        desc = (
            f"Antibody 3D immunoglobulin fold packing, intramolecular hydrogen/disulfide bonding, and conformational "
            f"folding stability descriptor ({clean_title}), governing Fab melting temperatures Tonset, Tm1, and Tm2."
        )

    return PropertyPromptSpec(
        endpoint_id=prop_name,
        display_name=clean_title,
        domain="antibody",
        category=cat,
        task_type="regression",
        units="standardized biophysical readout",
        normalization="Yeo-Johnson z-score",
        direction=direction,
        description=desc,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract and cache all POMA embeddings in parallel.")
    parser.add_argument("--num-workers", type=int, default=8)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()

    cfg = load_config()
    EMBEDDINGS_DIR.mkdir(parents=True, exist_ok=True)
    llm_name = cfg["models"]["llm_contextualizer"]

    # 1. ADMET Prompts (Qwen3-0.6B across 5 modes + RoBERTa non-LLM ablation)
    admet_prm_path = EMBEDDINGS_DIR / "admet_prompt_embeddings_full.npz"
    if not admet_prm_path.exists():
        t0 = time.time()
        print("[1/6] Extracting Qwen3-0.6B + RoBERTa ADMET prompts across all modes...")
        specs = [
            PropertyPromptSpec(
                endpoint_id=ep_id,
                display_name=m["display_name"],
                domain="small_molecule",
                category=m["category"],
                task_type=m["task_type"],
                units=m["units"],
                normalization=m.get("preferred_transform", "z-score"),
                direction=m["direction"],
                description=m["description"],
            )
            for ep_id, m in cfg["tdc_admet"]["endpoints"].items()
        ]
        modes = ["standard", "paraphrased", "templated_minimal", "unit_rescaled", "direction_flipped"]
        payload: dict[str, np.ndarray] = {"endpoint_ids": np.array([s.endpoint_id for s in specs])}
        for mode in modes:
            texts = [build_property_prompt(sp, mode=mode) for sp in specs]
            payload[mode] = extract_llm_prompt_embeddings(texts, model_name=llm_name, device=args.device)
        payload["roberta_standard"] = extract_llm_prompt_embeddings(
            [build_property_prompt(sp, mode="standard") for sp in specs],
            model_name="roberta-base",
            device=args.device,
        )
        np.savez_compressed(admet_prm_path, **payload)
        print(f"  -> Saved {admet_prm_path.name} in {time.time() - t0:.1f}s")

    # 2. ADMET Molecule Embeddings (SELFormer + ChemBERTa-77M-MTR + Morgan/RDKit)
    mol_df = pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / "admet_multiproperty_matrix.csv")
    valid_mol = mol_df[mol_df["selfies"].notna()].reset_index(drop=True)

    sf_path = EMBEDDINGS_DIR / "admet_selformer_embeddings.npz"
    if not sf_path.exists():
        t0 = time.time()
        print(f"[2/6] Extracting SELFormer + Morgan/RDKit for {len(valid_mol):,} ADMET molecules...")
        sf_emb = extract_masked_lm_embeddings(
            valid_mol["selfies"].tolist(),
            model_name="HUBioDataLab/SELFormer",
            batch_size=args.batch_size,
            max_length=256,
            device=args.device,
            num_workers=args.num_workers,
        )
        morgan_2d = compute_rdkit_morgan_and_2d(valid_mol["canonical_smiles"].tolist(), n_bits=1024)
        np.savez_compressed(
            sf_path,
            canonical_smiles=valid_mol["canonical_smiles"].to_numpy(),
            embeddings=sf_emb,
            morgan_2d=morgan_2d,
        )
        print(f"  -> Saved {sf_path.name} ({sf_emb.shape}) in {time.time() - t0:.1f}s")

    cb_path = EMBEDDINGS_DIR / "admet_chemberta_embeddings.npz"
    if not cb_path.exists():
        t0 = time.time()
        print(f"[3/6] Extracting ChemBERTa-77M-MTR embeddings for {len(valid_mol):,} ADMET molecules...")
        cb_emb = extract_masked_lm_embeddings(
            valid_mol["canonical_smiles"].tolist(),
            model_name="DeepChem/ChemBERTa-77M-MTR",
            batch_size=args.batch_size * 2,
            max_length=256,
            device=args.device,
            num_workers=args.num_workers,
        )
        np.savez_compressed(
            cb_path,
            canonical_smiles=valid_mol["canonical_smiles"].to_numpy(),
            embeddings=cb_emb,
        )
        print(f"  -> Saved {cb_path.name} ({cb_emb.shape}) in {time.time() - t0:.1f}s")

    # 3. Antibody Property Prompts (95 pretraining DPs + 13 GDPa1 + 12 Jain2017)
    ab_prm_path = EMBEDDINGS_DIR / "antibody_prompt_embeddings.npz"
    pt_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "antibody_pretrain_curated.csv")
    pretrain_prop_cols = [
        c
        for c in pt_df.columns
        if c != "seq_clean"
        and c.startswith(("AbChain_", "AbStruc_", "seq_", "liability_", "humanness_"))
        and pd.api.types.is_numeric_dtype(pt_df[c])
    ]
    audit_json = json.loads((RESULTS_DIR / "data_and_distribution_audit.json").read_text(encoding="utf-8"))
    gdpa1_assays: list[str] = audit_json["antibodies"]["gdpa1_assays"]
    jain_assays: list[str] = audit_json["antibodies"]["jain2017_assays"]

    if not ab_prm_path.exists():
        t0 = time.time()
        print(
            f"[4/6] Extracting Qwen3-0.6B + RoBERTa prompts for {len(pretrain_prop_cols)} pretrain + "
            f"{len(gdpa1_assays) + len(jain_assays)} clinical antibody properties..."
        )
        pt_specs = [build_antibody_property_prompt_spec(c, "Computed_Pretraining") for c in pretrain_prop_cols]
        gd_specs = [build_antibody_property_prompt_spec(c, "GDPa1_Clinical") for c in gdpa1_assays]
        jn_specs = [build_antibody_property_prompt_spec(c, "Jain2017_Clinical") for c in jain_assays]

        np.savez_compressed(
            ab_prm_path,
            pretrain_props=np.array(pretrain_prop_cols),
            gdpa1_props=np.array(gdpa1_assays),
            jain2017_props=np.array(jain_assays),
            pretrain_qwen=extract_llm_prompt_embeddings([build_property_prompt(s) for s in pt_specs], llm_name, device=args.device),
            gdpa1_qwen=extract_llm_prompt_embeddings([build_property_prompt(s) for s in gd_specs], llm_name, device=args.device),
            gdpa1_qwen_paraphrased=extract_llm_prompt_embeddings([build_property_prompt(s, mode="paraphrased") for s in gd_specs], llm_name, device=args.device),
            gdpa1_qwen_minimal=extract_llm_prompt_embeddings([build_property_prompt(s, mode="templated_minimal") for s in gd_specs], llm_name, device=args.device),
            gdpa1_roberta=extract_llm_prompt_embeddings([build_property_prompt(s) for s in gd_specs], "roberta-base", device=args.device),
            jain2017_qwen=extract_llm_prompt_embeddings([build_property_prompt(s) for s in jn_specs], llm_name, device=args.device),
            jain2017_roberta=extract_llm_prompt_embeddings([build_property_prompt(s) for s in jn_specs], "roberta-base", device=args.device),
        )
        print(f"  -> Saved {ab_prm_path.name} in {time.time() - t0:.1f}s")

    # 4. Clinical Antibody Embeddings (ESM2-35M + AntiBERTy; ESM2-150M already cached)
    for tag, model_id in [
        ("esm2_35m", "facebook/esm2_t12_35M_UR50D"),
        ("esm2_150m", "facebook/esm2_t30_150M_UR50D"),
        ("antiberty", "jeffruffolo/AntiBERTy"),
    ]:
        for ds_name, csv_name in [("gdpa1", "gdpa1_curated.csv"), ("jain2017", "jain2017_curated.csv")]:
            out_p = EMBEDDINGS_DIR / f"{ds_name}_{tag}_embeddings.npz"
            if out_p.exists():
                existing = np.load(out_p)
                if "mean_chain_embeddings" in existing:
                    continue
            ab_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / csv_name)
            # Extract separate VH and VL embeddings and concatenate -> (N, 4*D) paired representation!
            # Wait: for direct compatibility with single-chain pretraining (2*D), also store mean(VH, VL) of shape (N, 2*D)!
            vh_emb = extract_masked_lm_embeddings(
                ab_df["vh_clean"].tolist(), model_name=model_id, batch_size=64, max_length=256, device=args.device, num_workers=1
            )
            vl_emb = extract_masked_lm_embeddings(
                ab_df["vl_clean"].tolist(), model_name=model_id, batch_size=64, max_length=256, device=args.device, num_workers=1
            )
            linker_seqs = [f"{vh}GGGGSGGGGSGGGGS{vl}" for vh, vl in zip(ab_df["vh_clean"], ab_df["vl_clean"])]
            paired_emb = extract_masked_lm_embeddings(
                linker_seqs, model_name=model_id, batch_size=64, max_length=320, device=args.device, num_workers=1
            )
            np.savez_compressed(
                out_p,
                embeddings=paired_emb,
                vh_embeddings=vh_emb,
                vl_embeddings=vl_emb,
                mean_chain_embeddings=0.5 * (vh_emb + vl_emb),
            )
            print(f"  -> Saved {out_p.name}: paired={paired_emb.shape}")

    # 5. Full 141,916 Pretraining Antibody Embeddings (ESM2-35M across 8 parallel workers!)
    pt_35m_path = EMBEDDINGS_DIR / "pretrain_ab_esm2_35m_embeddings.npz"
    if not pt_35m_path.exists():
        t0 = time.time()
        print(f"[5/6] Extracting ESM2-35M embeddings for all {len(pt_df):,} decontaminated pretraining sequences...")
        pt_emb = extract_masked_lm_embeddings(
            pt_df["seq_clean"].tolist(),
            model_name="facebook/esm2_t12_35M_UR50D",
            batch_size=args.batch_size,
            max_length=192,
            device=args.device,
            num_workers=args.num_workers,
        )
        np.savez_compressed(pt_35m_path, embeddings=pt_emb)
        print(f"  -> Saved {pt_35m_path.name} ({pt_emb.shape}) in {time.time() - t0:.1f}s")

    # 6. Stratified 25,000-sequence ESM2-150M Pretraining Cache for Backbone Scaling Study
    pt_150m_path = EMBEDDINGS_DIR / "pretrain_ab_esm2_150m_25k_embeddings.npz"
    if not pt_150m_path.exists():
        t0 = time.time()
        rng = np.random.default_rng(42)
        sub_idx = np.sort(rng.choice(len(pt_df), size=min(25_000, len(pt_df)), replace=False))
        print(f"[6/6] Extracting ESM2-150M embeddings for {len(sub_idx):,} stratified pretraining sequences...")
        pt_150_emb = extract_masked_lm_embeddings(
            pt_df.iloc[sub_idx]["seq_clean"].tolist(),
            model_name="facebook/esm2_t30_150M_UR50D",
            batch_size=args.batch_size,
            max_length=192,
            device=args.device,
            num_workers=args.num_workers,
        )
        np.savez_compressed(pt_150m_path, row_indices=sub_idx, embeddings=pt_150_emb)
        print(f"  -> Saved {pt_150m_path.name} ({pt_150_emb.shape}) in {time.time() - t0:.1f}s")

    print("\nAll Phase 1 embeddings extracted and cached successfully!")


if __name__ == "__main__":
    main()
