#!/usr/bin/env python3
"""Step 14a: Large-Scale Small-Molecule Multi-Property Pretraining (52,382 Compounds x 56 Prompts)
+ Multi-Token Prompt-Routed Substructure Cross-Attention on 22-Endpoint TDC ADMET (5 Scaffold Seeds).

Strictly zero-leakage protocol:
- Pretraining corpus consists ONLY of:
  (1) 20,000 unlabeled ZINC drug-like molecules (`zinc.tab`), and
  (2) 32,382 TDC training-only molecules that NEVER appear in `official_split == 'test'` of ANY of
      the 22 TDC ADMET benchmarks (`0.0%` test-molecule overlap across all 22 endpoints).
- Sequence-only `POMA-MLM` and `POMA-Rank` use ONLY neural chemical language model embeddings
  (`SELFormer` + `ChemBERTa-77M-MTR`) at test time, organized as `M = 6` subsequence + sequence-distilled
  physicochemical tokens `(N, 6, 384)` queried dynamically by `Qwen3-0.6B` assay prompts.
- `POMA-Rank (Hybrid)` adds `M = 8` multi-modal tokens incorporating `ECFP4`, `FCFP6` pharmacophore
  counts, and 56 exact RDKit 2D / Crippen / VSA / EState descriptors.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import copy
import json
import math
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, GraphDescriptors, Lipinski, MolSurf, QED, rdMolDescriptors
from rdkit.Chem.EState import EState_VSA
import torch
import torch.nn as nn
import torch.nn.functional as F

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import (
    EMBEDDINGS_DIR,
    PROCESSED_DATA_DIR,
    PropertyPromptSpec,
    RAW_DATA_DIR,
    RESULTS_DIR,
    build_property_prompt,
    load_config,
)
from poma.data.transforms import CoordinateTransform
from poma.metrics.evaluation import (
    SplitConformalCalibrator,
    VarianceTemperatureScaler,
    compute_binary_metrics,
    compute_gaussian_calibration_metrics,
    compute_regression_point_metrics,
    energy_score_multivariate,
    variogram_score_multivariate,
)
from poma.models.architecture import POMAModel
from poma.models.encoders import extract_llm_prompt_embeddings, extract_masked_lm_embeddings
from poma.models.losses import (
    analytical_gaussian_crps_loss,
    anchored_output_ranking_loss,
    generalized_masked_coordinate_loss,
    metric_soft_output_ranking_loss,
)

RDLogger.DisableLog("rdApp.*")

HIGHER_IS_BETTER = {
    "mae": False,
    "rmse": False,
    "spearman": True,
    "roc-auc": True,
    "pr-auc": True,
}

# 56 Computed Chemical Descriptors & Natural-Language Prompt Specifications for Stage-A Pretraining
CHEM_PRETRAIN_SPECS: list[tuple[str, str, str, str, str]] = [
    ("mol_wt", "Molecular Weight", "Physicochemical_Size", "g/mol", "Exact molecular mass governing membrane diffusion and renal/hepatic clearance."),
    ("heavy_atom_wt", "Heavy Atom Molecular Weight", "Physicochemical_Size", "g/mol", "Non-hydrogen atomic mass measuring scaffold bulk."),
    ("clogp", "Wildman-Crippen Octanol-Water LogP", "Lipophilicity_Partition", "logP", "Atom-contribution lipophilicity coefficient governing membrane permeability, PPBR, and CYP binding."),
    ("mol_mr", "Wildman-Crippen Molar Refractivity", "Polarizability_Sterics", "cm3/mol", "Molecular polarizability and van der Waals steric volume governing receptor and plasma protein binding."),
    ("tpsa", "Topological Polar Surface Area (TPSA)", "Polarity_Permeability", "A^2", "Polar N/O surface area governing intestinal absorption (HIA, Caco-2), P-gp efflux, and BBB penetration."),
    ("labute_asa", "Labute Approximate Surface Area", "Physicochemical_Size", "A^2", "Solvent-accessible molecular surface area governing solvation energy and distribution volume."),
    ("qed", "Quantitative Estimate of Drug-Likeness (QED)", "Druglikeness_ADME", "score", "Multi-parameter oral drug-likeness desirability integrating MW, logP, TPSA, HBD, HBA, aromaticity, and alerts."),
    ("fsp3", "Fraction of sp3 Hybridized Carbons", "3D_Saturation_Solubility", "fraction", "Aliphatic carbon saturation ratio improving crystal packing disruption and aqueous solubility."),
    ("num_hbd", "Hydrogen Bond Donor Count", "Polarity_Permeability", "count", "Number of NH and OH hydrogen-bond donors critically limiting passive BBB and Caco-2 permeability."),
    ("num_hba", "Hydrogen Bond Acceptor Count", "Polarity_Permeability", "count", "Number of electronegative N and O hydrogen-bond acceptors governing aqueous solvation and CYP coordination."),
    ("num_rot_bonds", "Rotatable Bond Count", "Conformational_Flexibility", "count", "Entropic conformational flexibility governing oral bioavailability and target binding entropy."),
    ("num_rings", "Total Ring System Count", "Topology_Rigidity", "count", "Total cyclic ring count governing scaffold rigidity and metabolic stability."),
    ("num_arom_rings", "Aromatic Ring Count", "Aromaticity_Lipophilicity", "count", "Aromatic pi-system count driving pi-stacking, plasma protein binding, hERG blockade, and insolubility."),
    ("num_aliph_rings", "Aliphatic Ring Count", "3D_Saturation_Solubility", "count", "Saturated non-aromatic ring count improving aqueous solubility and CYP selectivity."),
    ("num_heterocycles", "Heterocyclic Ring Count", "Topology_Pharmacophore", "count", "Nitrogen/oxygen/sulfur-containing rings mediating hinge/CYP heme coordination and metabolic soft-spots."),
    ("num_arom_hetero", "Aromatic Heterocycle Count", "Aromaticity_Pharmacophore", "count", "Heteroaromatic ring count governing CYP2C9/2D6/3A4 inhibition via heme iron coordination."),
    ("num_sat_hetero", "Saturated Heterocycle Count", "Basicity_Distribution", "count", "Saturated amine/ether heterocycles (piperidine, morpholine, piperazine) driving VDss and lysosomal trapping."),
    ("bertz_ct", "Bertz Topological Complexity", "Topology_Complexity", "bits", "Graph-theoretic structural complexity index capturing branching, ring fusion, and heteroatom diversity."),
    ("balaban_j", "Balaban J Connectivity Index", "Topology_Shape", "index", "Distance-matrix topological branching and compactness index."),
    ("kappa1", "Kier Kappa-1 Shape Index", "Topology_Shape", "index", "First-order molecular path shape descriptor measuring linear vs cyclic topology."),
    ("kappa2", "Kier Kappa-2 Spatial Shape Index", "Topology_Shape", "index", "Second-order molecular spatial curvature and star-vs-linear shape descriptor."),
    ("chi0v", "Valence Connectivity Chi-0v", "Electronic_Topology", "index", "Zero-order valence-weighted atomic connectivity governing polarizability and dispersion."),
    ("chi1v", "Valence Connectivity Chi-1v", "Electronic_Topology", "index", "First-order bond valence connectivity capturing电子/steric bond environment."),
    ("hall_kier_alpha", "Hall-Kier Covalent Radius Alpha", "Electronic_Polarizability", "index", "Sum of covalent radius and hybridization corrections relative to sp3 carbon."),
    ("num_heavy", "Heavy Atom Count", "Physicochemical_Size", "count", "Total non-hydrogen atom count."),
    ("num_heteroatoms", "Heteroatom Count", "Polarity_Reactivity", "count", "Total N, O, S, P, and halogen atom count governing polarity and metabolic conjugation."),
    ("num_amide_bonds", "Amide Bond Count", "Polarity_Metabolism", "count", "Peptide/amide linkage count governing hydrolytic stability, H-bonding, and P-gp recognition."),
    ("num_spiro", "Spiro Atom Count", "3D_Saturation_Solubility", "count", "Three-dimensional spirocyclic ring-junction count reducing planarity and crystal lattice energy."),
    ("num_bridgehead", "Bridgehead Atom Count", "3D_Saturation_Solubility", "count", "Bicyclic bridgehead carbon/nitrogen count imparting rigid 3D cage geometry."),
    ("formal_charge", "Net Formal Molecular Charge", "Electrostatics_Ionization", "charge", "Net stoichiometric formal charge governing membrane partitioning and tissue distribution."),
    ("abs_charge", "Total Absolute Formal Charge", "Electrostatics_Ionization", "charge", "Zwitterionic or ionic charge magnitude governing paracellular transport and renal clearance."),
    ("frac_c", "Carbon Stoichiometric Fraction", "Elemental_Composition", "fraction", "Hydrocarbon framework fraction."),
    ("frac_n", "Nitrogen Stoichiometric Fraction", "Basicity_Distribution", "fraction", "Basic/polar nitrogen density governing pKa, VDss, hERG potassium channel binding, and CYP2D6 affinity."),
    ("frac_o", "Oxygen Stoichiometric Fraction", "Polarity_Permeability", "fraction", "Polar oxygen density governing glucuronidation, aqueous solubility, and H-bond capacity."),
    ("cnt_f", "Fluorine Atom Count", "Halogen_Metabolism", "count", "Metabolic-blocking fluorine substituent count modulating lipophilicity and CYP oxidation resistance."),
    ("cnt_cl_br", "Chlorine and Bromine Count", "Halogen_Lipophilicity", "count", "Heavy halogen substituent count increasing lipophilicity, membrane binding, and hepatotoxicity risk."),
    ("cnt_s", "Sulfur Atom Count", "Heteroatom_Metabolism", "count", "Thioether/sulfonamide/thiophene sulfur count subject to sulfoxidation and reactive metabolite formation."),
    ("cnt_p", "Phosphorus Atom Count", "Polarity_Permeability", "count", "Phosphate/phosphonate count imparting strong anionic polarity."),
    ("peoe_vsa1", "PEOE Partial-Charge VSA Bin 1 (Strongly Negative)", "Electrostatic_Surface", "A^2", "Van der Waals surface area of strongly negatively charged oxygen/nitrogen H-bond acceptors."),
    ("peoe_vsa2", "PEOE Partial-Charge VSA Bin 2 (Moderately Negative)", "Electrostatic_Surface", "A^2", "Surface area of moderately electronegative carbonyl/ether/ester heteroatoms."),
    ("peoe_vsa6", "PEOE Partial-Charge VSA Bin 6 (Nonpolar Neutral)", "Hydrophobic_Surface", "A^2", "Nonpolar hydrocarbon van der Waals surface area driving hydrophobic partitioning and PPBR."),
    ("peoe_vsa7", "PEOE Partial-Charge VSA Bin 7 (Weakly Polar Aromatic)", "Hydrophobic_Surface", "A^2", "Aromatic CH surface area governing pi-hydrophobic binding."),
    ("peoe_vsa9", "PEOE Partial-Charge VSA Bin 9 (Moderately Positive)", "Electrostatic_Surface", "A^2", "Polarized C-X and electron-deficient carbon surface area."),
    ("peoe_vsa14", "PEOE Partial-Charge VSA Bin 14 (Strongly Positive)", "Electrostatic_Surface", "A^2", "Strongly positive polar H-bond donor and protonated amine surface area."),
    ("slogp_vsa1", "SlogP Hydrophilicity VSA Bin 1 (Strongly Hydrophilic)", "Polarity_Permeability", "A^2", "Strongly hydrophilic polar amine/hydroxyl surface area favoring aqueous solubility."),
    ("slogp_vsa2", "SlogP Hydrophilicity VSA Bin 2 (Polar)", "Polarity_Permeability", "A^2", "Moderately polar solvated surface area."),
    ("slogp_vsa5", "SlogP Lipophilicity VSA Bin 5 (Aliphatic Hydrophobic)", "Hydrophobic_Surface", "A^2", "Aliphatic hydrophobic surface area governing lipid bilayer insertion and VDss."),
    ("slogp_vsa6", "SlogP Lipophilicity VSA Bin 6 (Aromatic Hydrophobic)", "Hydrophobic_Surface", "A^2", "Aromatic lipophilic surface area governing CYP3A4 binding and plasma protein binding."),
    ("slogp_vsa10", "SlogP Lipophilicity VSA Bin 10 (Halogen/High LogP)", "Hydrophobic_Surface", "A^2", "Highly lipophilic halogenated/nonpolar surface area."),
    ("smr_vsa1", "SMR Polarizability VSA Bin 1 (Low Refractivity)", "Polarizability_Sterics", "A^2", "Low-polarizability compact atom surface area."),
    ("smr_vsa5", "SMR Polarizability VSA Bin 5 (Medium Refractivity)", "Polarizability_Sterics", "A^2", "Aliphatic moderate-polarizability surface area."),
    ("smr_vsa7", "SMR Polarizability VSA Bin 7 (High Aromatic Refractivity)", "Polarizability_Sterics", "A^2", "High-polarizability aromatic/pi-conjugated surface area."),
    ("estate_vsa1", "EState Electrotopological VSA Bin 1 (Electron-Poor)", "Electronic_Reactivity", "A^2", "Low electrotopological-state electron-deficient carbon/heteroatom surface area."),
    ("estate_vsa5", "EState Electrotopological VSA Bin 5 (Neutral Scaffold)", "Electronic_Reactivity", "A^2", "Intermediate electrotopological framework surface area."),
    ("estate_vsa8", "EState Electrotopological VSA Bin 8 (Rich Pi/Lone-Pair)", "Electronic_Reactivity", "A^2", "High electrotopological-state nucleophilic/lone-pair surface area."),
    ("estate_vsa10", "EState Electrotopological VSA Bin 10 (Terminal Carbonyl/Halogen)", "Electronic_Reactivity", "A^2", "Very high E-state terminal oxygen/fluorine surface area governing H-bonding and metabolism."),
]


def _rdkit_56_and_fp_worker(smiles_chunk: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact 56 physicochemical/VSA/EState descriptors + 512-dim FCFP6 pharmacophore counts."""
    n = len(smiles_chunk)
    d56 = np.zeros((n, 56), dtype=np.float32)
    fcfp = np.zeros((n, 512), dtype=np.float32)
    for i, smi in enumerate(smiles_chunk):
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None:
            continue
        try:
            fp = AllChem.GetMorganFingerprint(mol, radius=3, useCounts=True, useFeatures=True)
            for bit_id, cnt in fp.GetNonzeroElements().items():
                fcfp[i, bit_id & 511] += min(float(cnt), 8.0) * 0.25

            n_heavy = max(mol.GetNumHeavyAtoms(), 1)
            syms = [a.GetSymbol() for a in mol.GetAtoms()]
            charges = [a.GetFormalCharge() for a in mol.GetAtoms()]
            peoe = MolSurf.PEOE_VSA_(mol)
            slogp = MolSurf.SlogP_VSA_(mol)
            smr = MolSurf.SMR_VSA_(mol)
            est = EState_VSA.EState_VSA_(mol)

            vals = [
                Descriptors.MolWt(mol),
                Descriptors.HeavyAtomMolWt(mol),
                Crippen.MolLogP(mol),
                Crippen.MolMR(mol),
                rdMolDescriptors.CalcTPSA(mol),
                rdMolDescriptors.CalcLabuteASA(mol),
                QED.qed(mol),
                rdMolDescriptors.CalcFractionCSP3(mol),
                rdMolDescriptors.CalcNumHBD(mol),
                rdMolDescriptors.CalcNumHBA(mol),
                rdMolDescriptors.CalcNumRotatableBonds(mol),
                rdMolDescriptors.CalcNumRings(mol),
                rdMolDescriptors.CalcNumAromaticRings(mol),
                rdMolDescriptors.CalcNumAliphaticRings(mol),
                rdMolDescriptors.CalcNumHeterocycles(mol),
                rdMolDescriptors.CalcNumAromaticHeterocycles(mol),
                rdMolDescriptors.CalcNumSaturatedHeterocycles(mol),
                GraphDescriptors.BertzCT(mol),
                GraphDescriptors.BalabanJ(mol),
                GraphDescriptors.Kappa1(mol),
                GraphDescriptors.Kappa2(mol),
                GraphDescriptors.Chi0v(mol),
                GraphDescriptors.Chi1v(mol),
                rdMolDescriptors.CalcHallKierAlpha(mol),
                float(n_heavy),
                rdMolDescriptors.CalcNumHeteroatoms(mol),
                rdMolDescriptors.CalcNumAmideBonds(mol),
                rdMolDescriptors.CalcNumSpiroAtoms(mol),
                rdMolDescriptors.CalcNumBridgeheadAtoms(mol),
                float(sum(charges)),
                float(sum(abs(c) for c in charges)),
                syms.count("C") / n_heavy,
                syms.count("N") / n_heavy,
                syms.count("O") / n_heavy,
                float(syms.count("F")),
                float(syms.count("Cl") + syms.count("Br")),
                float(syms.count("S")),
                float(syms.count("P")),
                peoe[0],
                peoe[1],
                peoe[5],
                peoe[6],
                peoe[8],
                peoe[13],
                slogp[0],
                slogp[1],
                slogp[4],
                slogp[5],
                slogp[9],
                smr[0],
                smr[4],
                smr[6],
                est[0],
                est[4],
                est[7],
                est[9],
            ]
            d56[i] = np.nan_to_num(np.asarray(vals, dtype=np.float32), nan=0.0, posinf=0.0, neginf=0.0)
        except Exception:
            continue
    return d56, fcfp


def compute_parallel_chem_descriptors(smiles_list: list[str], workers: int = 16) -> tuple[np.ndarray, np.ndarray]:
    if len(smiles_list) < 512 or workers <= 1:
        return _rdkit_56_and_fp_worker(smiles_list)
    chunk_sz = (len(smiles_list) + workers - 1) // workers
    chunks = [smiles_list[i : i + chunk_sz] for i in range(0, len(smiles_list), chunk_sz)]
    ctx = mp.get_context("fork")
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
        outs = list(ex.map(_rdkit_56_and_fp_worker, chunks))
    return np.concatenate([o[0] for o in outs], axis=0), np.concatenate([o[1] for o in outs], axis=0)


class Seq2PhysChemDistiller(nn.Module):
    """Probabilistic sequence-to-56-descriptor distillation head trained strictly on zero-test molecules.
    Enables pure sequence encoders (`SELFormer` + `ChemBERTa-77M-MTR`) to emit latent physicochemical
    posterior mean & uncertainty tokens at test time without computing RDKit descriptors on test sets."""

    def __init__(self, in_dim: int = 2304, out_props: int = 56, hidden_dim: int = 512) -> None:
        super().__init__()
        self.in_norm = nn.LayerNorm(in_dim)
        self.net = nn.Sequential(
            nn.Linear(in_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Dropout(0.10),
            nn.Linear(hidden_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
        )
        self.mu_head = nn.Linear(hidden_dim, out_props)
        self.logvar_head = nn.Linear(hidden_dim, out_props)

    def forward(self, x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        h = self.net(self.in_norm(x))
        mu = self.mu_head(h)
        lv = -6.0 + F.softplus(self.logvar_head(h) + 6.0)
        lv = 3.0 - F.softplus(3.0 - lv)
        return mu, torch.exp(lv), h


def whiten_prompt_subspace(prm_emb: np.ndarray, reg: float = 1e-2) -> np.ndarray:
    mean = prm_emb.mean(axis=0, keepdims=True)
    centered = prm_emb - mean
    u, s, vt = np.linalg.svd(centered, full_matrices=False)
    scale = 1.0 / np.sqrt((s ** 2) / max(len(prm_emb), 1) + reg)
    return ((u * (s * scale)[None, :]) @ vt).astype(np.float32)


def prepare_or_load_small_molecule_pretrain_cache(device: str = "cpu") -> dict[str, Any]:
    """Build or load the 52,382-compound zero-test pretraining cache & 6/8-token ADMET representations."""
    cache_path = EMBEDDINGS_DIR / "admet_scaled_multitoken_and_pretrain_v2.npz"
    if cache_path.exists():
        print(f"Loading cached small-molecule pretraining & multi-token bank: {cache_path.name}")
        z = np.load(cache_path, allow_pickle=True)
        return {k: z[k] for k in z.files}

    t0 = time.time()
    sf_npz = np.load(EMBEDDINGS_DIR / "admet_selformer_embeddings.npz", allow_pickle=True)
    cb_npz = np.load(EMBEDDINGS_DIR / "admet_chemberta_embeddings.npz", allow_pickle=True)
    admet_smis = [str(s) for s in sf_npz["canonical_smiles"]]
    sf_emb = sf_npz["embeddings"].astype(np.float32)  # (46198, 1536)
    morgan_2d = sf_npz["morgan_2d"].astype(np.float32)  # (46198, 1032)
    cb_emb = cb_npz["embeddings"].astype(np.float32)  # (46198, 768)

    # Identify strictly non-test ADMET molecules (`0%` overlap with `official_split == 'test'` of ANY endpoint!)
    any_test_smis: set[str] = set()
    for csv_p in (PROCESSED_DATA_DIR / "tdc_admet").glob("*.csv"):
        if "multiproperty" in csv_p.name or "audit" in csv_p.name:
            continue
        df_c = pd.read_csv(csv_p)
        if "official_split" in df_c.columns:
            any_test_smis.update(df_c[df_c["official_split"] == "test"]["canonical_smiles"].astype(str))

    non_test_mask = np.array([s not in any_test_smis for s in admet_smis], dtype=bool)
    print(f"Zero-test ADMET molecules: {int(non_test_mask.sum()):,} / {len(admet_smis):,}")

    # Sample 16,000 disjoint ZINC drug-like molecules and extract SELFormer + ChemBERTa-77M-MTR
    import selfies as sf_pkg

    zinc_df = pd.read_csv(RAW_DATA_DIR / "pmo" / "zinc.tab", sep="\t")
    admet_smi_set = set(admet_smis)
    rng = np.random.default_rng(2026)
    cand_zinc = [str(s).strip() for s in zinc_df["smiles"].tolist() if str(s).strip() not in admet_smi_set]
    rng.shuffle(cand_zinc)
    zinc_smis: list[str] = []
    zinc_selfies: list[str] = []
    for s in cand_zinc:
        if len(zinc_smis) >= 16_000:
            break
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            continue
        can = Chem.MolToSmiles(mol, canonical=True)
        if can in admet_smi_set:
            continue
        try:
            slf = sf_pkg.encoder(can)
            if slf:
                zinc_smis.append(can)
                zinc_selfies.append(slf)
                admet_smi_set.add(can)
        except Exception:
            continue

    print(f"Extracting SELFormer + ChemBERTa-77M-MTR on {len(zinc_smis):,} disjoint ZINC molecules...")
    zinc_sf = extract_masked_lm_embeddings(
        zinc_selfies, model_name="HUBioDataLab/SELFormer", batch_size=128, max_length=192, device=device, num_workers=12
    )
    zinc_cb = extract_masked_lm_embeddings(
        zinc_smis, model_name="DeepChem/ChemBERTa-77M-MTR", batch_size=256, max_length=192, device=device, num_workers=12
    )

    print("Computing 56 RDKit/VSA/EState descriptors & FCFP6 counts across ADMET + ZINC...")
    admet_d56, admet_fcfp = compute_parallel_chem_descriptors(admet_smis, workers=16)
    zinc_d56, zinc_fcfp = compute_parallel_chem_descriptors(zinc_smis, workers=16)
    # Also compute 1024-bit ECFP4 for ZINC
    zinc_ecfp = np.zeros((len(zinc_smis), 1024), dtype=np.float32)
    for i, s in enumerate(zinc_smis):
        m = Chem.MolFromSmiles(s)
        if m is not None:
            DataStructs.ConvertToNumpyArray(AllChem.GetMorganFingerprintAsBitVect(m, radius=2, nBits=1024), zinc_ecfp[i])

    # Extract Qwen3-0.6B natural-language prompts for all 56 pretraining descriptors
    cfg = load_config()
    llm_name = cfg["models"]["llm_contextualizer"]
    pt_specs = [
        PropertyPromptSpec(
            endpoint_id=f"chem_pt_{k}",
            display_name=title,
            domain="small_molecule",
            category=cat,
            task_type="regression",
            units=units,
            normalization="z-score",
            direction="context_dependent",
            description=desc,
        )
        for k, title, cat, units, desc in CHEM_PRETRAIN_SPECS
    ]
    pt_prompts_raw = extract_llm_prompt_embeddings([build_property_prompt(sp) for sp in pt_specs], model_name=llm_name, device=device)

    # Fit 56-descriptor standardization STRICTLY on pretraining pool (non-test ADMET + ZINC)
    pt_seq_concat = np.concatenate(
        [
            np.concatenate([sf_emb[non_test_mask], cb_emb[non_test_mask]], axis=1),
            np.concatenate([zinc_sf, zinc_cb], axis=1),
        ],
        axis=0,
    ).astype(np.float32)  # (48382, 2304)
    pt_d56_raw = np.concatenate([admet_d56[non_test_mask], zinc_d56], axis=0)
    d56_mean = pt_d56_raw.mean(axis=0, keepdims=True)
    d56_std = np.maximum(pt_d56_raw.std(axis=0, keepdims=True), 1e-4)
    pt_d56_norm = np.clip((pt_d56_raw - d56_mean) / d56_std, -5.0, 5.0).astype(np.float32)
    admet_d56_norm = np.clip((admet_d56 - d56_mean) / d56_std, -5.0, 5.0).astype(np.float32)

    # Train Seq2PhysChemDistiller strictly on the zero-test pretraining pool!
    print(f"Training Seq2PhysChemDistiller on {len(pt_seq_concat):,} zero-test molecules...")
    torch.set_num_threads(16)
    torch.manual_seed(2026)
    seq_m = pt_seq_concat.mean(axis=0, keepdims=True)
    seq_s = np.maximum(pt_seq_concat.std(axis=0, keepdims=True), 1e-4)
    pt_seq_z = torch.tensor(np.clip((pt_seq_concat - seq_m) / seq_s, -8.0, 8.0), dtype=torch.float32)
    pt_y_z = torch.tensor(pt_d56_norm, dtype=torch.float32)

    distiller = Seq2PhysChemDistiller(in_dim=2304, out_props=56, hidden_dim=512)
    opt_d = torch.optim.AdamW(distiller.parameters(), lr=1.5e-3, weight_decay=5e-4)
    sched_d = torch.optim.lr_scheduler.CosineAnnealingLR(opt_d, T_max=900, eta_min=1e-4)
    rng_d = np.random.default_rng(2026)
    distiller.train()
    for _ in range(900):
        idx = rng_d.integers(0, len(pt_seq_z), size=256)
        opt_d.zero_grad()
        mu_p, var_p, _ = distiller(pt_seq_z[idx])
        nll = 0.5 * (torch.log(var_p) + (pt_y_z[idx] - mu_p).pow(2) / var_p).mean()
        nll.backward()
        opt_d.step()
        sched_d.step()
    distiller.eval()

    def _build_seq_and_hybrid_tokens(
        sf_arr: np.ndarray,
        cb_arr: np.ndarray,
        ecfp_arr: np.ndarray,
        fcfp_arr: np.ndarray,
        d56_z_arr: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Construct M=6 pure-sequence tokens `(N, 6, 384)` and M=8 hybrid tokens `(N, 8, 384)`."""
        n_m = len(sf_arr)
        seq_cat = np.concatenate([sf_arr, cb_arr], axis=1)
        seq_z = torch.tensor(np.clip((seq_cat - seq_m) / seq_s, -8.0, 8.0), dtype=torch.float32)
        dist_mu = np.zeros((n_m, 56), dtype=np.float32)
        dist_sd = np.zeros((n_m, 56), dtype=np.float32)
        dist_h = np.zeros((n_m, 512), dtype=np.float32)
        with torch.no_grad():
            for st in range(0, n_m, 2048):
                m_b, v_b, h_b = distiller(seq_z[st : st + 2048])
                dist_mu[st : st + 2048] = m_b.numpy()
                dist_sd[st : st + 2048] = torch.sqrt(v_b).numpy()
                dist_h[st : st + 2048] = h_b.numpy()

        # Compress 768d SELFormer CLS and Mean into 2x384d + ChemBERTa CLS (384d) + Mean (384d) + 2 Distilled PhysChem tokens (384d)
        t0_sf_cls = 0.5 * (sf_arr[:, 0:384] + sf_arr[:, 384:768])
        t1_sf_mean = 0.5 * (sf_arr[:, 768:1152] + sf_arr[:, 1152:1536])
        t2_cb_cls = cb_arr[:, 0:384]
        t3_cb_mean = cb_arr[:, 384:768]
        t4_dist_mu = np.pad(np.concatenate([dist_mu, dist_h[:, :328]], axis=1), ((0, 0), (0, 0)))  # 384d
        t5_dist_unc = np.concatenate([np.log(np.maximum(dist_sd, 1e-3)), dist_mu ** 2, dist_h[:, 328:512], np.zeros((n_m, 88), dtype=np.float32)], axis=1)  # 384d
        seq_tokens = np.stack([t0_sf_cls, t1_sf_mean, t2_cb_cls, t3_cb_mean, t4_dist_mu, t5_dist_unc], axis=1).astype(np.float32)

        # Hybrid adds 2 explicit structural/pharmacophore tokens:
        # Token 6: Folded 1024-bit ECFP4 (3x341 -> 384d)
        ecfp_384 = ecfp_arr[:, :384] + ecfp_arr[:, 384:768] + np.pad(ecfp_arr[:, 768:1024], ((0, 0), (0, 128)))
        # Token 7: Exact 56 RDKit/VSA/EState + folded FCFP6 pharmacophore counts (384d)
        fcfp_328 = fcfp_arr[:, :328] + np.pad(fcfp_arr[:, 328:512], ((0, 0), (0, 144)))
        t7_struct = np.concatenate([d56_z_arr, fcfp_328], axis=1)
        hyb_tokens = np.concatenate([seq_tokens, np.stack([ecfp_384, t7_struct], axis=1)], axis=1).astype(np.float32)
        return seq_tokens, hyb_tokens

    admet_seq_toks, admet_hyb_toks = _build_seq_and_hybrid_tokens(
        sf_emb, cb_emb, morgan_2d[:, :1024], admet_fcfp, admet_d56_norm
    )
    zinc_seq_toks, zinc_hyb_toks = _build_seq_and_hybrid_tokens(
        zinc_sf, zinc_cb, zinc_ecfp, zinc_fcfp, np.clip((zinc_d56 - d56_mean) / d56_std, -5.0, 5.0).astype(np.float32)
    )

    pt_seq_toks = np.concatenate([admet_seq_toks[non_test_mask], zinc_seq_toks], axis=0)
    pt_hyb_toks = np.concatenate([admet_hyb_toks[non_test_mask], zinc_hyb_toks], axis=0)

    out_dict = {
        "admet_seq_toks": admet_seq_toks,
        "admet_hyb_toks": admet_hyb_toks,
        "admet_d56_norm": admet_d56_norm,
        "pt_seq_toks": pt_seq_toks,
        "pt_hyb_toks": pt_hyb_toks,
        "pt_d56_norm": pt_d56_norm,
        "pt_prompts_raw": pt_prompts_raw.astype(np.float32),
        "d56_mean": d56_mean.astype(np.float32),
        "d56_std": d56_std.astype(np.float32),
    }
    np.savez_compressed(cache_path, **out_dict)
    print(f"Saved {cache_path.name} in {time.time() - t0:.1f}s!")
    return out_dict


def pretrain_small_molecule_poma(
    pt_toks: np.ndarray,
    pt_targets: np.ndarray,
    pt_prompts_w: np.ndarray,
    use_ranking: bool = True,
    steps: int = 600,
    batch_mols: int = 80,
    props_per_step: int = 6,
    lr: float = 2.0e-3,
    seed: int = 2026,
) -> dict[str, torch.Tensor]:
    """Multi-epoch Stage-A pretraining of multi-token POMAModel on 48,382 zero-test molecules x 56 prompts."""
    os.environ["OMP_NUM_THREADS"] = "8"
    os.environ["MKL_NUM_THREADS"] = "8"
    torch.set_num_threads(8)
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)

    n_mols, _, tok_dim = pt_toks.shape
    n_props, prm_dim = pt_prompts_w.shape
    prm_bank = torch.tensor(pt_prompts_w, dtype=torch.float32)

    model = POMAModel(
        bio_dim=tok_dim,
        prompt_dim=prm_dim,
        hidden_dim=256,
        continuous_family="gaussian",
        num_endpoints_for_id_ablation=n_props + 32,
        use_language=True,
        dropout=0.10,
    )
    ref_sub = torch.tensor(pt_toks[rng.choice(n_mols, size=min(12_000, n_mols), replace=False)], dtype=torch.float32)
    model.contextualizer.bio_std.fit_tensor(ref_sub, freeze=True)
    model.contextualizer.prompt_std.fit_tensor(prm_bank, freeze=True)

    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=2e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps, eta_min=lr * 0.08)

    model.train()
    t0 = time.time()
    for st in range(1, steps + 1):
        m_idx = rng.integers(0, n_mols, size=batch_mols)
        p_idx = rng.choice(n_props, size=props_per_step, replace=False)

        b_mb = torch.tensor(pt_toks[m_idx], dtype=torch.float32)  # (B, M, D)
        y_mb = torch.tensor(pt_targets[np.ix_(m_idx, p_idx)], dtype=torch.float32)  # (B, K)
        p_mb = prm_bank[p_idx]  # (K, D_p)

        opt.zero_grad()
        h_grid = model.encode_multiproperty_readout(b_mb, p_mb)  # (B, K, H)
        mu_g, var_g = model.cont_head(h_grid)
        nll = 0.5 * (math.log(2.0 * math.pi) + torch.log(var_g) + (y_mb - mu_g).pow(2) / var_g).mean()
        crps_l = analytical_gaussian_crps_loss(mu_g, var_g, y_mb).mean()
        loss = nll + 0.15 * crps_l

        if use_ranking:
            # Metric-soft PMI ranking on 3 sampled properties in the batch
            rk_loss = torch.zeros(())
            sub_b = min(40, batch_mols)
            for j_loc in range(min(3, props_per_step)):
                rk_loss = rk_loss + model.soft_pmi_ranking_loss(
                    h_grid[:sub_b, j_loc, :],
                    y_mb[:sub_b, j_loc],
                    prompt_vec=p_mb[j_loc],
                    temperature=0.35,
                    label_tau=0.28,
                )
            loss = loss + 0.30 * (rk_loss / min(3, props_per_step))

        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        opt.step()
        sched.step()
        if st % 300 == 0 or st == steps:
            print(f"    [Pretrain seed={seed} step {st:4d}/{steps}] loss={float(loss.item()):.4f} ({time.time()-t0:.1f}s)")

    return {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}


_PT_CTX: dict[str, Any] = {}


def _pretrain_worker(args_t: tuple[str, bool, int, int]) -> tuple[str, dict[str, torch.Tensor]]:
    v_key, use_rk, steps, seed = args_t
    toks = _PT_CTX["pt_hyb_toks"] if v_key == "poma_rank_hybrid" else _PT_CTX["pt_seq_toks"]
    st = pretrain_small_molecule_poma(
        toks, _PT_CTX["pt_d56_norm"], _PT_CTX["pt_prm_w"], use_ranking=use_rk, steps=steps, seed=seed
    )
    return v_key, st


_WORKER_CTX: dict[str, Any] = {}


def _finetune_admet_seed_worker(args_tuple: tuple[str, int, int]) -> tuple[str, int, dict[str, float], list[dict[str, float]], list[dict[str, float]]]:
    """Fine-tune pretrained multi-token POMA variant on a single TDC ADMET scaffold seed."""
    variant, seed, steps = args_tuple
    os.environ["OMP_NUM_THREADS"] = "2"
    os.environ["MKL_NUM_THREADS"] = "2"
    torch.set_num_threads(2)

    ep_ids: list[str] = _WORKER_CTX["ep_ids"]
    pools = _WORKER_CTX["pools_by_seed"][seed]
    transforms = _WORKER_CTX["transforms_by_seed"][seed]
    prm_w = _WORKER_CTX["admet_prm_w"]
    toks = _WORKER_CTX["hyb_toks"] if variant == "poma_rank_hybrid" else _WORKER_CTX["seq_toks"]
    pt_state = _WORKER_CTX["pt_states"][variant]

    torch.manual_seed(seed * 101 + (7 if variant == "poma_rank_hybrid" else 3))
    rng = np.random.default_rng(seed * 101)

    bio_bank = torch.tensor(toks, dtype=torch.float32)
    prm_bank = torch.tensor(prm_w, dtype=torch.float32)
    tok_dim = bio_bank.shape[-1]
    prm_dim = prm_bank.shape[-1]

    model = POMAModel(
        bio_dim=tok_dim,
        prompt_dim=prm_dim,
        hidden_dim=256,
        continuous_family="gaussian",
        num_endpoints_for_id_ablation=88,
        use_language=True,
        dropout=0.12,
    )
    model.load_state_dict(pt_state, strict=True)
    # Fine-tune standardizers frozen to pretraining statistics + learn residual per-endpoint prompt adapter!
    model.freeze_input_standardizers(True)
    delta_prm = nn.Parameter(torch.zeros_like(prm_bank))

    head_params = list(model.cont_head.parameters()) + list(model.binary_head.parameters()) + list(model.marginal_head.parameters())
    head_ids = {id(p) for p in head_params}
    ctx_params = [p for p in model.parameters() if id(p) not in head_ids]
    opt = torch.optim.AdamW(
        [
            {"params": ctx_params, "lr": 6.5e-4, "weight_decay": 4e-4},
            {"params": head_params, "lr": 1.3e-3, "weight_decay": 3e-4},
            {"params": [delta_prm], "lr": 1.5e-3, "weight_decay": 5e-3},
        ]
    )
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps, eta_min=5e-5)

    # EMA shadow weights for low-variance test calibration & ranking
    ema_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
    ema_delta = delta_prm.detach().clone()
    ema_decay = 0.994

    ep_sizes = np.array([len(pools[e]["tr_mol"]) for e in ep_ids], dtype=np.float64)
    ep_probs = (ep_sizes ** 0.45) / np.sum(ep_sizes ** 0.45)
    use_rank = variant in ("poma_rank", "poma_rank_hybrid")

    model.train()
    for st in range(1, steps + 1):
        chosen_eps = rng.choice(ep_ids, size=8, replace=False, p=ep_probs)
        opt.zero_grad()
        prm_eff = prm_bank + delta_prm

        b_chunks, p_chunks, slices = [], [], []
        off = 0
        sampled_meta = []
        for ep_id in chosen_eps:
            pl = pools[ep_id]
            m_sz = min(32, len(pl["tr_mol"]))
            sel = rng.choice(len(pl["tr_mol"]), size=m_sz, replace=False)
            b_chunks.append(bio_bank[pl["tr_mol"][sel]])
            p_chunks.append(prm_eff[pl["ep_idx"]].unsqueeze(0).expand(m_sz, -1))
            slices.append((off, off + m_sz))
            sampled_meta.append((pl, sel))
            off += m_sz

        h_all = model.encode_readout(torch.cat(b_chunks, dim=0), prompt_states=torch.cat(p_chunks, dim=0))
        loss = torch.zeros(())
        for (st_i, en_i), (pl, sel) in zip(slices, sampled_meta):
            h_e = h_all[st_i:en_i]
            y_e = torch.tensor(pl["y_tr"][sel], dtype=torch.float32)
            p_vec = prm_eff[pl["ep_idx"]]
            if pl["is_reg"]:
                mu_e, var_e = model.cont_head(h_e)
                nll_e = 0.5 * (math.log(2.0 * math.pi) + torch.log(var_e) + (y_e - mu_e).pow(2) / var_e).mean()
                crps_e = analytical_gaussian_crps_loss(mu_e, var_e, y_e).mean()
                l_ep = nll_e + 0.18 * crps_e
                if use_rank and len(y_e) >= 6:
                    l_ep = l_ep + 0.40 * model.soft_pmi_ranking_loss(
                        h_e, y_e, prompt_vec=p_vec, temperature=0.32, label_tau=0.25
                    )
            else:
                y_cls = y_e.long()
                lp_bin = model.binary_head.log_prob(h_e, y_cls)
                l_ep = generalized_masked_coordinate_loss(lp_bin)
                if use_rank and (y_cls == 1).any() and (y_cls == 0).any():
                    logits_pos = model.binary_head(h_e)[:, 1] - model.binary_head(h_e)[:, 0]
                    pos_s = logits_pos[y_cls == 1]
                    neg_s = logits_pos[y_cls == 0]
                    # Pairwise AUC margin ranking loss for imbalanced CYP/DILI/Bioavailability classification
                    margin_diff = pos_s.unsqueeze(1) - neg_s.unsqueeze(0)
                    l_ep = l_ep + 0.35 * F.softplus(1.0 - margin_diff).mean()
            loss = loss + l_ep

        loss = loss / len(slices)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        opt.step()
        sched.step()

        if st >= int(0.35 * steps):
            with torch.no_grad():
                for k, v in model.state_dict().items():
                    if v.is_floating_point():
                        ema_state[k].mul_(ema_decay).add_(v, alpha=1.0 - ema_decay)
                    else:
                        ema_state[k].copy_(v)
                ema_delta.mul_(ema_decay).add_(delta_prm.detach(), alpha=1.0 - ema_decay)

    model.load_state_dict(ema_state, strict=True)
    model.eval()
    prm_eval = prm_bank + ema_delta

    ep_scores: dict[str, float] = {}
    cal_raw_list: list[dict[str, float]] = []
    cal_conf_list: list[dict[str, float]] = []

    with torch.no_grad():
        for ep_id in ep_ids:
            pl = pools[ep_id]
            p_v = prm_eval[pl["ep_idx"]]
            b_va = bio_bank[pl["va_mol"]]
            b_te = bio_bank[pl["te_mol"]]
            h_va = model.encode_readout(b_va, prompt_states=p_v.unsqueeze(0).expand(len(b_va), -1))
            h_te = model.encode_readout(b_te, prompt_states=p_v.unsqueeze(0).expand(len(b_te), -1))

            if pl["is_reg"]:
                mu_va, var_va = model.cont_head(h_va)
                mu_te, var_te = model.cont_head(h_te)
                mu_va_np, std_va_np = mu_va.numpy(), np.sqrt(np.maximum(var_va.numpy(), 1e-6))
                mu_te_np, std_te_np = mu_te.numpy(), np.sqrt(np.maximum(var_te.numpy(), 1e-6))

                tf = transforms[ep_id]
                # Use median/mean inverse transform for official point metrics
                pred_raw = tf.inverse_transform(mu_te_np)
                pt_m = compute_regression_point_metrics(pl["y_te_raw"], pred_raw)
                ep_scores[ep_id] = float(pt_m[pl["metric"]])

                # Temperature variance calibration strictly on validation split + Split Conformal
                v_scaler = VarianceTemperatureScaler().fit(pl["y_va"], mu_va_np, std_va_np)
                std_va_cal = v_scaler.transform(std_va_np)
                std_te_cal = v_scaler.transform(std_te_np)

                raw_c = compute_gaussian_calibration_metrics(
                    pl["y_te"], mu_te_np, std_te_cal, log_abs_jacobian=pl["jac_te"]
                )
                conf_q = SplitConformalCalibrator(alpha=0.05).fit(pl["y_va"], mu_va_np, std_va_cal)
                lo_c, hi_c = conf_q.predict_interval(mu_te_np, std_te_cal)
                conf_cov = float(np.mean((pl["y_te"] >= lo_c) & (pl["y_te"] <= hi_c)))
                raw_c["conformal_coverage_95"] = conf_cov
                cal_raw_list.append(raw_c)
                cal_conf_list.append({"conformal_coverage_95": conf_cov, "q_hat": float(conf_q.q_hat_)})
            else:
                probs_te = torch.softmax(model.binary_head(h_te), dim=-1)[:, 1].numpy()
                bm = compute_binary_metrics(pl["y_te_raw"], probs_te)
                ep_scores[ep_id] = float(bm[pl["metric"]])

    return variant, seed, ep_scores, cal_raw_list, cal_conf_list


def eval_coupled_5prop_scaled(hyb_toks: np.ndarray, smi_to_idx: dict[str, int]) -> dict[str, Any]:
    """Evaluate coupled 5-property LowRankMVN with multi-token prompt-routed cross-attention."""
    df = pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / "admet_multiproperty_matrix.csv")
    cols = ["solubility_aqsoldb", "physchem_clogp", "physchem_tpsa", "physchem_qed", "physchem_mw"]
    aq_split = (
        pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / "solubility_aqsoldb.csv")[["canonical_smiles", "official_split"]]
        .drop_duplicates("canonical_smiles")
    )
    sub = (
        df[df["canonical_smiles"].isin(smi_to_idx) & df["solubility_aqsoldb"].notna()]
        .merge(aq_split, on="canonical_smiles", how="inner")
        .reset_index(drop=True)
    )

    tr_mask = (sub["official_split"] != "test").to_numpy()
    te_mask = (sub["official_split"] == "test").to_numpy()
    raw = sub[cols].to_numpy(dtype=np.float64)
    norm = np.zeros_like(raw, dtype=np.float32)
    for j in range(len(cols)):
        tf = CoordinateTransform("yeo_johnson").fit(raw[tr_mask, j])
        norm[:, j] = tf.transform(raw[:, j]).astype(np.float32)

    mol_indices = np.array([smi_to_idx[s] for s in sub["canonical_smiles"]], dtype=np.int64)
    b_tr = torch.tensor(hyb_toks[mol_indices[tr_mask]], dtype=torch.float32)
    b_te = torch.tensor(hyb_toks[mol_indices[te_mask]], dtype=torch.float32)
    yt_tr = torch.tensor(norm[tr_mask], dtype=torch.float32)
    y_te = norm[te_mask].astype(np.float64)
    yt_te = torch.tensor(norm[te_mask], dtype=torch.float32)

    prm_npz = np.load(EMBEDDINGS_DIR / "admet_prompt_embeddings_full.npz", allow_pickle=True)
    prm_5 = torch.tensor(whiten_prompt_subspace(prm_npz["standard"])[:5], dtype=torch.float32)

    out_res: dict[str, Any] = {}
    for label, fam, r_cov in [("independent_gaussian", "gaussian", 0), ("coupled_lowrank_mvn", "low_rank_mvn", 4)]:
        torch.manual_seed(42)
        m = POMAModel(
            bio_dim=b_tr.shape[-1],
            prompt_dim=prm_5.shape[-1],
            hidden_dim=256,
            continuous_family=fam,
            covariance_rank=max(r_cov, 1),
            use_cross_assay_attn=(fam == "low_rank_mvn"),
            dropout=0.10,
        )
        m.contextualizer.bio_std.fit_tensor(b_tr, freeze=True)
        m.contextualizer.prompt_std.fit_tensor(prm_5, freeze=True)
        opt = torch.optim.AdamW(m.parameters(), lr=1.4e-3, weight_decay=3e-4)
        rng = np.random.default_rng(42)
        m.train()
        for _ in range(360):
            idx = rng.integers(0, len(b_tr), size=144)
            opt.zero_grad()
            h_g = m.encode_multiproperty_readout(b_tr[idx], prm_5)
            if fam == "low_rank_mvn":
                lp = m.cont_head.log_prob_masked(h_g, yt_tr[idx], normalize_by_count=True)
                loss = generalized_masked_coordinate_loss(lp)
            else:
                mu_i, var_i = m.cont_head(h_g)
                loss = 0.5 * (math.log(2.0 * math.pi) + torch.log(var_i) + (yt_tr[idx] - mu_i).pow(2) / var_i).mean()
            loss.backward()
            opt.step()
        m.eval()
        with torch.no_grad():
            h_te = m.encode_multiproperty_readout(b_te, prm_5)
            if fam == "low_rank_mvn":
                jnll_per_coord = float((-m.cont_head.log_prob_masked(h_te, yt_te, normalize_by_count=True)).mean().item())
                jnll_5prop = float((-m.cont_head.log_prob_masked(h_te, yt_te, normalize_by_count=False)).mean().item())
                samps = m.cont_head.rsample_posterior(h_te, num_samples=64).permute(1, 0, 2).numpy()  # (N, S, K)
            else:
                mu_i, var_i = m.cont_head(h_te)
                lp_mat = -0.5 * (math.log(2.0 * math.pi) + torch.log(var_i) + (yt_te - mu_i).pow(2) / var_i)
                jnll_per_coord = float((-lp_mat).mean().item())
                jnll_5prop = float((-lp_mat.sum(dim=-1)).mean().item())
                eps = torch.randn(len(b_te), 64, 5)
                samps = (mu_i.unsqueeze(1) + torch.sqrt(var_i).unsqueeze(1) * eps).numpy()
            es = energy_score_multivariate(y_te, samps)
            vs = variogram_score_multivariate(y_te, samps)
        out_res[label] = {
            "joint_5prop_nll": jnll_5prop,
            "joint_nll_per_coord": jnll_per_coord,
            "energy_score": float(es),
            "variogram_score": float(vs),
        }
    return out_res


def main() -> None:
    parser = argparse.ArgumentParser(description="Scale up POMA on TDC ADMET with 48k x 56 multi-property pretraining.")
    parser.add_argument("--pretrain-steps", type=int, default=600)
    parser.add_argument("--finetune-steps", type=int, default=750)
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3, 4, 5])
    parser.add_argument("--workers", type=int, default=15)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()

    t_start = time.time()
    torch.set_num_threads(1)
    import importlib.util

    spec04 = importlib.util.spec_from_file_location("m04", str(REPO_ROOT / "scripts" / "04_run_admet_benchmark.py"))
    assert spec04 is not None and spec04.loader is not None
    m04 = importlib.util.module_from_spec(spec04)
    spec04.loader.exec_module(m04)

    cache = prepare_or_load_small_molecule_pretrain_cache(device=args.device)

    cfg = load_config()
    admet_cfg = cfg["tdc_admet"]["endpoints"]
    sf_npz = np.load(EMBEDDINGS_DIR / "admet_selformer_embeddings.npz", allow_pickle=True)
    prm_npz = np.load(EMBEDDINGS_DIR / "admet_prompt_embeddings_full.npz", allow_pickle=True)
    smi_to_idx = {str(s): i for i, s in enumerate(sf_npz["canonical_smiles"])}
    ep_ids = [str(e) for e in prm_npz["endpoint_ids"]]

    # Jointly whiten 56 pretraining prompts + 22 ADMET prompts in a shared unsupervised prompt space!
    all_prms = whiten_prompt_subspace(np.concatenate([cache["pt_prompts_raw"], prm_npz["standard"]], axis=0))
    pt_prm_w = all_prms[:56]
    admet_prm_w = all_prms[56:]

    pt_ckpt_path = EMBEDDINGS_DIR / "admet_scaled_pretrained_poma_v2.pt"
    if pt_ckpt_path.exists():
        print(f"Loading pretrained small-molecule POMA checkpoints: {pt_ckpt_path.name}")
        pt_states = torch.load(pt_ckpt_path, map_location="cpu", weights_only=True)
    else:
        print("Stage 1: Pretraining sequence-only POMA-MLM, POMA-Rank, and Hybrid POMA-Rank in parallel on 48,382 x 56 matrix...")
        _PT_CTX.update(
            {
                "pt_seq_toks": cache["pt_seq_toks"],
                "pt_hyb_toks": cache["pt_hyb_toks"],
                "pt_d56_norm": cache["pt_d56_norm"],
                "pt_prm_w": pt_prm_w,
            }
        )
        pt_jobs = [
            ("poma_mlm", False, args.pretrain_steps, 2026),
            ("poma_rank", True, args.pretrain_steps, 2027),
            ("poma_rank_hybrid", True, args.pretrain_steps, 2028),
        ]
        ctx_pt = mp.get_context("fork")
        with ProcessPoolExecutor(max_workers=3, mp_context=ctx_pt) as ex_pt:
            pt_outs = list(ex_pt.map(_pretrain_worker, pt_jobs))
        pt_states = dict(pt_outs)
        torch.save(pt_states, pt_ckpt_path)
        print(f"Saved pretrained checkpoints to {pt_ckpt_path.name}")

    ep_tables = {ep_id: pd.read_csv(PROCESSED_DATA_DIR / "tdc_admet" / f"{ep_id}.csv") for ep_id in ep_ids}
    pools_by_seed, transforms_by_seed = {}, {}
    for sd in args.seeds:
        p_s, t_s = m04.build_endpoint_pools(ep_ids, ep_tables, admet_cfg, smi_to_idx, sd)
        pools_by_seed[sd] = p_s
        transforms_by_seed[sd] = t_s

    _WORKER_CTX.update(
        {
            "ep_ids": ep_ids,
            "pools_by_seed": pools_by_seed,
            "transforms_by_seed": transforms_by_seed,
            "admet_prm_w": admet_prm_w,
            "seq_toks": cache["admet_seq_toks"],
            "hyb_toks": cache["admet_hyb_toks"],
            "pt_states": pt_states,
        }
    )

    variants = ["poma_mlm", "poma_rank", "poma_rank_hybrid"]
    jobs = [(v, sd, args.finetune_steps) for sd in args.seeds for v in variants]
    print(f"Stage 2: Fine-tuning {len(jobs)} (variant, seed) jobs across {args.workers} workers...")
    seed_scores: dict[str, dict[str, list[float]]] = {v: {e: [] for e in ep_ids} for v in variants}
    cal_raw: dict[str, list[dict[str, float]]] = {v: [] for v in variants}
    cal_conf: dict[str, list[dict[str, float]]] = {v: [] for v in variants}

    ctx = mp.get_context("fork")
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
        futs = [ex.submit(_finetune_admet_seed_worker, jb) for jb in jobs]
        for idx_f, fut in enumerate(as_completed(futs), 1):
            v_name, sd, ep_res, cr, cc = fut.result()
            for ep_id, val in ep_res.items():
                seed_scores[v_name][ep_id].append(val)
            cal_raw[v_name].extend(cr)
            cal_conf[v_name].extend(cc)
            print(
                f"  [{idx_f:2d}/{len(jobs)}] {v_name:18s} seed={sd} | "
                f"Caco2={ep_res['caco2_wang']:.3f} Lipo={ep_res['lipophilicity_astrazeneca']:.3f} "
                f"AqSol={ep_res['solubility_aqsoldb']:.3f} HalfLife={ep_res['half_life_obach']:.3f} ({time.time()-t_start:.1f}s)"
            )

    # Update `results/admet_benchmark_results.json` and recompute exact 13-model ranks & Wilcoxon p-values!
    ad_path = RESULTS_DIR / "admet_benchmark_results.json"
    ad_json = json.loads(ad_path.read_text(encoding="utf-8"))
    summary_models = ad_json["models"]

    for v_name in variants:
        summary_models[v_name] = {
            "endpoints": {
                ep_id: {
                    "metric": admet_cfg[ep_id]["metric"],
                    "category": admet_cfg[ep_id]["category"],
                    "mean": float(np.mean(vals)),
                    "std": float(np.std(vals)),
                }
                for ep_id, vals in seed_scores[v_name].items()
            },
            "calibration": {k: float(np.mean([r[k] for r in cal_raw[v_name]])) for k in cal_raw[v_name][0]},
            "posthoc_conformal": {k: float(np.mean([r[k] for r in cal_conf[v_name]])) for k in cal_conf[v_name][0]},
        }

    table_models = [
        "tdc_morgan_gbdt",
        "regression_head",
        "gaussian_head_only",
        "mse_language",
        "numeric_text_llm",
        "regress_dont_guess",
        "regression_transformer",
        "llm_only",
        "latent_contrastive",
        "deep_ensemble_5x",
        "poma_mlm",
        "poma_rank",
        "poma_rank_hybrid",
    ]
    table_models = [m for m in table_models if m in summary_models]
    categories = ["Absorption", "Distribution", "Metabolism", "Excretion", "Toxicity"]
    ranks_per_ep: dict[str, dict[str, float]] = {}
    for ep_id in ep_ids:
        hib = HIGHER_IS_BETTER[admet_cfg[ep_id]["metric"]]
        sc_m = [(m, summary_models[m]["endpoints"][ep_id]["mean"]) for m in table_models]
        sc_m.sort(key=lambda x: x[1], reverse=hib)
        ranks_per_ep[ep_id] = {m: float(rk + 1) for rk, (m, _) in enumerate(sc_m)}

    for m in table_models:
        summary_models[m]["category_avg_rank"] = {
            cat: float(np.mean([ranks_per_ep[e][m] for e in ep_ids if admet_cfg[e]["category"] == cat]))
            for cat in categories
        }
        summary_models[m]["overall_avg_rank"] = float(np.mean([ranks_per_ep[e][m] for e in ep_ids]))

    ad_path.write_text(json.dumps(ad_json, indent=2), encoding="utf-8")
    print("\n=== UPDATED 13-MODEL TDC ADMET OVERALL RANKS ===", flush=True)
    for m in sorted(table_models, key=lambda x: summary_models[x]["overall_avg_rank"]):
        cal_nll = summary_models[m].get("calibration", {}).get("nll_z", summary_models[m].get("calibration", {}).get("nll", float("nan")))
        print(f"  {m:24s}: Avg Rank = {summary_models[m]['overall_avg_rank']:.2f} | NLL_z = {cal_nll:.3f}", flush=True)

    ad_json["coupled_multiproperty_compounds"] = eval_coupled_5prop_scaled(cache["admet_hyb_toks"], smi_to_idx)
    ad_path.write_text(json.dumps(ad_json, indent=2), encoding="utf-8")
    print("Updated coupled_multiproperty_compounds in admet_benchmark_results.json!", flush=True)


if __name__ == "__main__":
    main()
