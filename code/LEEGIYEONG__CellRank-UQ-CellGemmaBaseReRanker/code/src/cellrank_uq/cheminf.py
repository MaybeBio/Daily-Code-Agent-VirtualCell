"""Cheminformatics featurization, applicability domain, and developability filters."""

from __future__ import annotations

import os
import sys
from functools import lru_cache
from typing import Any

import pandas as pd
from rdkit import Chem, DataStructs, RDConfig
from rdkit.Chem import FilterCatalog, QED, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

from .prompt_builder import canonicalize_smiles

_SA_SCORE_DIR = os.path.join(RDConfig.RDContribDir, "SA_Score")
if _SA_SCORE_DIR not in sys.path:
    sys.path.append(_SA_SCORE_DIR)
import sascorer  # type: ignore[import-not-found]


def _build_filter_catalog(catalog_type: Any) -> FilterCatalog.FilterCatalog:
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(catalog_type)
    return FilterCatalog.FilterCatalog(params)


_PAINS_CATALOG = _build_filter_catalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
_BRENK_CATALOG = _build_filter_catalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)


@lru_cache(maxsize=8)
def _morgan_generator(radius: int, n_bits: int) -> Any:
    return rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)


def mol_from_smiles(smiles: str) -> Chem.Mol:
    """Parse a SMILES string into an RDKit Mol, raising ValueError if invalid."""
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES must be a non-empty string.")
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        raise ValueError(f"Invalid SMILES string: {smiles!r}")
    return mol


def morgan_fingerprint(mol: Chem.Mol, radius: int = 2, n_bits: int = 2048) -> Any:
    """Compute Morgan bit-vector fingerprint (default r=2, 2048 bits)."""
    return _morgan_generator(radius, n_bits).GetFingerprint(mol)


def compute_max_tanimoto(
    smiles: str,
    ref_fps: list[Any],
    exclude_smiles: str | None = None,
    ref_smiles: list[str] | None = None,
) -> float:
    """Return maximum Tanimoto similarity against ``ref_fps``."""
    if not ref_fps:
        return 0.0
    mol = mol_from_smiles(smiles)
    fp = morgan_fingerprint(mol)
    sims = DataStructs.BulkTanimotoSimilarity(fp, ref_fps)

    if exclude_smiles is not None and ref_smiles is not None:
        canon_excl = canonicalize_smiles(exclude_smiles)
        filtered = [
            float(s)
            for s, ref_s in zip(sims, ref_smiles)
            if ref_s != canon_excl
        ]
        return max(filtered) if filtered else 0.0
    return float(max(sims))


def compute_ad_penalty(max_tanimoto: float, threshold: float = 0.40) -> float:
    """Compute Applicability Domain OOD penalty ``max(0, threshold - T_max) / threshold``."""
    if threshold <= 0:
        raise ValueError("threshold must be positive.")
    return float(max(0.0, threshold - float(max_tanimoto)) / threshold)


def compute_qed(mol: Chem.Mol) -> float:
    """Compute Quantitative Estimate of Drug-likeness (QED) in [0, 1]."""
    return float(QED.qed(mol))


def compute_sa_score(mol: Chem.Mol) -> float:
    """Compute Synthetic Accessibility (SA) score in [1, 10]."""
    return float(sascorer.calculateScore(mol))


def has_pains_alert(mol: Chem.Mol) -> bool:
    """Return True if molecule triggers any RDKit PAINS filter."""
    return bool(_PAINS_CATALOG.HasMatch(mol))


def has_brenk_alert(mol: Chem.Mol) -> bool:
    """Return True if molecule triggers any RDKit BRENK structural alert."""
    return bool(_BRENK_CATALOG.HasMatch(mol))


def compute_developability_score(
    qed: float, sa_score: float, brenk_alert: bool
) -> float:
    """Compute developability score ``S_dev = 0.5*QED + 0.5*(1 - (SA-1)/9) - 0.25*I_BRENK``."""
    sa_norm = 1.0 - (float(sa_score) - 1.0) / 9.0
    penalty = 0.25 if brenk_alert else 0.0
    return float(0.5 * float(qed) + 0.5 * sa_norm - penalty)


def compute_murcko_scaffold(mol: Chem.Mol) -> str:
    """Return generic Bemis-Murcko scaffold SMILES string."""
    return str(MurckoScaffold.MurckoScaffoldSmiles(mol=mol))


def featurize_molecules(
    df: pd.DataFrame,
    ref_smiles_list: list[str],
    smiles_col: str = "smiles",
    threshold: float = 0.40,
    exclude_self: bool = False,
) -> pd.DataFrame:
    """Compute RDKit AD, developability, and scaffold columns for a molecule table."""
    canon_refs = [canonicalize_smiles(s) for s in ref_smiles_list]
    ref_fps = [morgan_fingerprint(mol_from_smiles(s)) for s in canon_refs]

    rows: list[dict[str, Any]] = []
    for raw_smiles in df[smiles_col].tolist():
        canon = canonicalize_smiles(raw_smiles)
        mol = mol_from_smiles(canon)
        t_max = compute_max_tanimoto(
            canon,
            ref_fps,
            exclude_smiles=canon if exclude_self else None,
            ref_smiles=canon_refs if exclude_self else None,
        )
        ad_pen = compute_ad_penalty(t_max, threshold=threshold)
        qed_val = compute_qed(mol)
        sa_val = compute_sa_score(mol)
        pains = has_pains_alert(mol)
        brenk = has_brenk_alert(mol)
        dev = compute_developability_score(qed_val, sa_val, brenk)
        scaffold = compute_murcko_scaffold(mol)
        rows.append(
            {
                "canonical_smiles": canon,
                "max_tanimoto": t_max,
                "ad_penalty": ad_pen,
                "is_ood": bool(t_max < threshold),
                "qed": qed_val,
                "sa_score": sa_val,
                "pains_alert": pains,
                "brenk_alert": brenk,
                "dev_score": dev,
                "murcko_scaffold": scaffold,
            }
        )

    feat_df = pd.DataFrame(rows, index=df.index)
    out = df.copy()
    for col in feat_df.columns:
        out[col] = feat_df[col]
    return out
