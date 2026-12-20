"""Unit tests for cheminformatics, applicability domain, and developability."""

from __future__ import annotations

import pandas as pd
import pytest

from cellrank_uq.cheminf import (
    compute_ad_penalty,
    compute_developability_score,
    compute_max_tanimoto,
    compute_murcko_scaffold,
    compute_qed,
    compute_sa_score,
    featurize_molecules,
    has_brenk_alert,
    has_pains_alert,
    mol_from_smiles,
    morgan_fingerprint,
)

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
RHODANINE_PAINS = "O=C1NC(=S)SC1=Cc1ccccc1"
ETHANOL = "CCO"


def test_tanimoto_similarity_and_exclude_self() -> None:
    ref_smiles = [ASPIRIN, "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"]  # Aspirin, Caffeine
    ref_fps = [morgan_fingerprint(mol_from_smiles(s)) for s in ref_smiles]

    t_self = compute_max_tanimoto(ASPIRIN, ref_fps)
    assert t_self == pytest.approx(1.0)

    t_excl = compute_max_tanimoto(
        ASPIRIN, ref_fps, exclude_smiles=ASPIRIN, ref_smiles=ref_smiles
    )
    assert t_excl < 0.40

    t_ood = compute_max_tanimoto(ETHANOL, ref_fps)
    assert t_ood < 0.40


def test_ad_penalty_boundaries() -> None:
    assert compute_ad_penalty(0.40, threshold=0.40) == pytest.approx(0.0)
    assert compute_ad_penalty(0.60, threshold=0.40) == pytest.approx(0.0)
    assert compute_ad_penalty(0.20, threshold=0.40) == pytest.approx(0.5)
    assert compute_ad_penalty(0.00, threshold=0.40) == pytest.approx(1.0)


def test_qed_sa_alerts_and_dev_score() -> None:
    aspirin_mol = mol_from_smiles(ASPIRIN)
    pains_mol = mol_from_smiles(RHODANINE_PAINS)

    qed_val = compute_qed(aspirin_mol)
    sa_val = compute_sa_score(aspirin_mol)
    assert 0.0 <= qed_val <= 1.0
    assert 1.0 <= sa_val <= 10.0

    assert has_pains_alert(pains_mol) is True
    assert has_pains_alert(aspirin_mol) is False
    assert isinstance(has_brenk_alert(aspirin_mol), bool)

    dev_no_brenk = compute_developability_score(0.8, 1.0, False)
    assert dev_no_brenk == pytest.approx(0.5 * 0.8 + 0.5 * 1.0)

    dev_with_brenk = compute_developability_score(0.8, 10.0, True)
    assert dev_with_brenk == pytest.approx(0.5 * 0.8 + 0.0 - 0.25)


def test_murcko_scaffold_and_featurize_molecules() -> None:
    assert compute_murcko_scaffold(mol_from_smiles(ASPIRIN)) == "c1ccccc1"

    df = pd.DataFrame(
        [
            {"drug_id": "d1", "smiles": ASPIRIN},
            {"drug_id": "d2", "smiles": RHODANINE_PAINS},
        ]
    )
    out = featurize_molecules(df, ref_smiles_list=[ASPIRIN], exclude_self=False)
    expected_cols = {
        "canonical_smiles",
        "max_tanimoto",
        "ad_penalty",
        "is_ood",
        "qed",
        "sa_score",
        "pains_alert",
        "brenk_alert",
        "dev_score",
        "murcko_scaffold",
    }
    assert expected_cols.issubset(set(out.columns))
    assert out.loc[0, "max_tanimoto"] == pytest.approx(1.0)
    assert bool(out.loc[0, "is_ood"]) is False
    assert bool(out.loc[1, "pains_alert"]) is True
