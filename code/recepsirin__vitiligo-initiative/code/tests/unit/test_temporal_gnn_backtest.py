"""Unit and integrity tests for the zero-leakage frozen-cutoff temporal GNN backtest."""

from __future__ import annotations

import json
import math
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent.parent
BACKTEST_JSON = ROOT / "docs" / "gnn-temporal-backtest.json"
BACKTEST_SVG = ROOT / "docs" / "figures" / "methods" / "fig18_gnn_temporal_backtest.svg"
BACKTEST_MD = ROOT / "docs" / "gnn-temporal-backtest.md"
DB_PATH = ROOT / "data" / "vitiligo.db"

try:
    import torch  # noqa: F401
    import torch_geometric  # noqa: F401

    from vitiligo.gnn.temporal_backtest import (
        build_frozen_temporal_graph,
        edge_permitted_at_cutoff,
        evaluate_ranking_method,
        normalize_temporal_drug_name,
        score_degree_baseline,
        score_two_hop_shared_target_baseline,
    )

    HAS_GNN_DEPS = True
except ImportError:
    HAS_GNN_DEPS = False


def test_committed_temporal_backtest_json_and_svg_integrity() -> None:
    """Committed temporal backtest JSON and SVG pass zero-leakage and schema invariants in CI."""
    assert BACKTEST_JSON.exists(), "docs/gnn-temporal-backtest.json must be committed"
    assert BACKTEST_SVG.exists(), "fig18_gnn_temporal_backtest.svg must be committed"
    assert BACKTEST_MD.exists(), "docs/gnn-temporal-backtest.md must be committed"

    data = json.loads(BACKTEST_JSON.read_text(encoding="utf-8"))
    assert data["study_design"] == "retrospective_frozen_temporal_backtest"
    assert data["causal_ladder_tier"] == "strictly_below_perturbation_in_vitro"

    for key in ("cutoff_2020_primary", "cutoff_2022_sensitivity"):
        exp = data[key]
        audit = exp["graph_audit"]
        assert audit["node_features_masked_zero_leakage"] is True
        assert audit["verified_clinical_leakage_edges"] == 0
        assert audit["frozen_edges_retained"] < audit["total_edges_full_kg"]
        assert audit["future_trial_evaluable_count"] >= 5

        for method in ("frozen_gnn_ensemble", "two_hop_adamic_adar", "node_degree_hub"):
            res = exp["future_clinical_trials_eval"][method]
            assert 0.0 <= res["auroc"] <= 1.0
            assert math.isfinite(res["hedges_g"])
            assert 0.0 <= res["exact_perm_p_auroc_one_sided"] <= 1.0
            assert res["auroc_ci95"][0] <= res["auroc"] <= res["auroc_ci95"][1]

    loo = data["leave_upadacitinib_out_2020"]
    assert loo["graph_audit"]["verified_clinical_leakage_edges"] == 0
    upa = loo["upadacitinib_zero_shot_ranks"]
    assert set(upa.keys()) == {"frozen_gnn_ensemble", "two_hop_adamic_adar", "node_degree_hub"}
    assert upa["node_degree_hub"]["rank"] == 1

    # SVG well-formed XML & zero private paths
    svg_text = BACKTEST_SVG.read_text(encoding="utf-8")
    assert "/Users/" not in svg_text
    root = ET.fromstring(svg_text)
    assert root.tag.endswith("svg")


@pytest.mark.skipif(not HAS_GNN_DEPS, reason="torch and torch_geometric required")
def test_temporal_code_name_aliases_and_edge_cutoff_filters() -> None:
    """Code-name aliases resolve identically and undated clinical priors are strictly blocked."""
    assert normalize_temporal_drug_name("INCB054707") == "povorcitinib"
    assert normalize_temporal_drug_name("Povorcitinib phosphate") == "povorcitinib"
    assert normalize_temporal_drug_name("ABT-494") == "upadacitinib"
    assert normalize_temporal_drug_name("BMS-986165") == "deucravacitinib"

    doc_y = {"1001": 2019, "2002": 2023}
    doi_y: dict[str, int] = {}
    tr_y = {"NCT04818346": 2021, "NCT03607487": 2018}

    # Undated OpenTargets TREATS must be blocked at cutoff 2020
    assert not edge_permitted_at_cutoff(
        predicate="TREATS",
        evidence=[{"source_id": "opentargets:CHEMBL5314592"}],
        cutoff_year=2020,
        doc_year=doc_y,
        doc_doi_year=doi_y,
        trial_year=tr_y,
    )
    # Post-cutoff 2021 vitiligo trial must be blocked at cutoff 2020
    assert not edge_permitted_at_cutoff(
        predicate="TESTED_IN",
        evidence=[{"source_id": "ctgov:NCT04818346"}],
        cutoff_year=2020,
        doc_year=doc_y,
        doc_doi_year=doi_y,
        trial_year=tr_y,
    )
    # Timeless ChEMBL INHIBITS must be permitted
    assert edge_permitted_at_cutoff(
        predicate="INHIBITS",
        evidence=[{"source_id": "chembl:CHEMBL123"}],
        cutoff_year=2020,
        doc_year=doc_y,
        doc_doi_year=doi_y,
        trial_year=tr_y,
    )
    # Blocking vitiligo trial IDs drops AE edge whose sole pre-cutoff item is blocked
    assert not edge_permitted_at_cutoff(
        predicate="CHANGES",
        evidence=[{"source_id": "ctgov:NCT03607487"}],
        cutoff_year=2020,
        doc_year=doc_y,
        doc_doi_year=doi_y,
        trial_year=tr_y,
        blocked_source_ids={"NCT03607487"},
    )
    # Pre-cutoff 2019 publication is permitted
    assert edge_permitted_at_cutoff(
        predicate="INHIBITS",
        evidence=[{"source_id": "pmid:1001"}],
        cutoff_year=2020,
        doc_year=doc_y,
        doc_doi_year=doi_y,
        trial_year=tr_y,
    )


@pytest.mark.skipif(not HAS_GNN_DEPS, reason="torch and torch_geometric required")
def test_baselines_and_ranking_evaluator_on_synthetic_cohort() -> None:
    """2-hop Adamic-Adar, degree hub, and hardened ranking evaluator produce exact expected order."""
    frozen_vit_drugs = {"known_jak_a", "known_jak_b"}
    frozen_drug_targets = {
        "known_jak_a": {10, 11},
        "known_jak_b": {10},
        "future_jak": {10},
        "unrelated_drug": {99},
    }
    candidates = [
        {
            "canon_name": "future_jak",
            "frozen_target_indices": [10],
            "frozen_total_degree": 4,
            "frozen_mech_targets": 1,
            "first_trial_year": 2024,
            "first_vitiligo_year": 2024,
            "is_future_trial": True,
        },
        {
            "canon_name": "unrelated_drug",
            "frozen_target_indices": [99],
            "frozen_total_degree": 50,
            "frozen_mech_targets": 1,
            "first_trial_year": None,
            "first_vitiligo_year": None,
            "is_future_trial": False,
        },
    ]
    th = score_two_hop_shared_target_baseline(candidates, frozen_vit_drugs, frozen_drug_targets)
    deg = score_degree_baseline(candidates)
    assert th["future_jak"] > th["unrelated_drug"] == 0.0
    assert deg["unrelated_drug"] > deg["future_jak"]

    ev = evaluate_ranking_method(
        method_name="two_hop",
        scores_by_canon=th,
        candidates=candidates,
        positive_flag_key="is_future_trial",
        n_boot=200,
    )
    assert ev["auroc"] == 1.0
    assert ev["positive_drug_ranks"][0]["rank"] == 1


@pytest.mark.skipif(
    not HAS_GNN_DEPS or not DB_PATH.exists(),
    reason="requires local data/vitiligo.db and torch/torch_geometric",
)
def test_live_frozen_graph_build_has_zero_leakage() -> None:
    """Rebuilding the <=2020 frozen KG locally verifies 0 leaked edges and masks node_features."""
    bundle = build_frozen_temporal_graph(cutoff_year=2020, db_path=DB_PATH)
    audit = bundle["graph_audit"]
    assert audit["verified_clinical_leakage_edges"] == 0
    assert audit["node_features_masked_zero_leakage"] is True
    assert bundle["frozen_dataset"].node_features is None
    assert "povorcitinib" in bundle["future_trial_evaluable"]
    assert "deucravacitinib" in bundle["future_trial_evaluable"]
