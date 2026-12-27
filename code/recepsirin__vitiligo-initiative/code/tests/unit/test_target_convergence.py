"""Unit tests for the deterministic 6-layer translational target evidence matrix."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from vitiligo.reports.target_convergence import (
    DEFAULT_ROOT,
    TARGET_PANEL,
    _sqlite_has_target_convergence_corpus,
    build_target_convergence_matrix,
    load_or_build_target_convergence_matrix,
    render_target_convergence_markdown,
)


def test_target_convergence_live_or_committed_consistency() -> None:
    matrix = load_or_build_target_convergence_matrix(DEFAULT_ROOT)
    assert matrix["schema_version"] == "1.0"
    assert matrix["preregistration_seals"]["all_ok"] is True
    assert matrix["preregistration_seals"]["verified"] == matrix["preregistration_seals"]["total"]
    assert matrix["preregistration_seals"]["total"] >= 23

    s = matrix["summary"]
    assert s["n_targets"] == len(TARGET_PANEL) == 33
    assert s["n_axes"] == 6
    assert set(s["clinically_validated_targets"]) == {"JAK1", "JAK2", "JAK3", "TYK2"}
    assert set(s["clinical_repurposing_targets"]) == {"IL15", "PDE4B"}
    assert {"IL15RA", "IL7R", "IL2RG", "IL21R", "IL1RN", "ITGA6", "LAMC2"}.issubset(
        set(s["zero_kg_drug_white_space_targets"])
    )
    assert {"IFNG", "CXCL10", "GZMB", "IL15", "IL15RA", "CXCL16", "KIT", "DCT", "TYR"}.issubset(
        set(s["three_species_conserved_targets"])
    )
    assert {"TYR", "IL2RA", "GZMB", "IL1RAPL1", "IL21R"}.issubset(set(s["gwas_anchored_targets"]))

    by_sym = {row["symbol"]: row for row in matrix["targets"]}

    # Strict pharmacology check: Monobenzone on TYR must be marked depigmenting, not repigmenting.
    assert by_sym["TYR"]["clinical_drug"]["highest_vitiligo_stage"] == "APPROVAL_DEPIGMENTING"
    assert by_sym["TYR"]["translational_class"] == "Reservoir / Lineage Marker"

    # Negative control S1PR1 must have negative-control tiers and never be flagged as white space.
    s1pr1 = by_sym["S1PR1"]
    assert s1pr1["translational_class"] == "Vascular Negative Control"
    assert s1pr1["is_white_space"] is False
    assert s1pr1["human_tissue"]["tier"] == -1
    assert s1pr1["causal_perturbation"]["tier"] == -1
    assert s1pr1["species_conservation"]["tier"] == -1
    assert s1pr1["clinical_drug"]["tier"] == -1

    # Strict JSON serializability (no NaN / Inf)
    encoded = json.dumps(matrix, allow_nan=False)
    assert "NaN" not in encoded

    # Markdown renderer includes all key targets and numbers
    md = render_target_convergence_markdown(matrix)
    assert "6-Layer Translational Target Evidence Convergence Matrix" in md
    assert "`IL7R`" in md
    assert "`IL15RA`" in md
    assert "`ITGA6`" in md
    assert "`LAMC2`" in md
    assert "`S1PR1`" in md
    assert "Approved (depig.)" in md


def test_target_convergence_matches_committed_json() -> None:
    committed_path = DEFAULT_ROOT / "docs" / "target-convergence-matrix.json"
    assert committed_path.exists()
    committed = json.loads(committed_path.read_text(encoding="utf-8"))

    db_path = DEFAULT_ROOT / "data" / "vitiligo.db"
    if _sqlite_has_target_convergence_corpus(db_path):
        live = build_target_convergence_matrix(DEFAULT_ROOT, db_path=db_path)
        assert live == committed
    else:
        pytest.skip("populated data/vitiligo.db not present in lightweight test environment")


def test_target_convergence_offline_fallback(tmp_path: Path) -> None:
    import sqlite3

    committed_path = DEFAULT_ROOT / "docs" / "target-convergence-matrix.json"
    fake_docs = tmp_path / "docs"
    fake_docs.mkdir(parents=True)
    (fake_docs / "target-convergence-matrix.json").write_text(
        committed_path.read_text(encoding="utf-8"),
        encoding="utf-8",
    )

    loaded = load_or_build_target_convergence_matrix(
        root=tmp_path,
        db_path=tmp_path / "missing.db",
    )
    assert loaded["source_mode"] == "precomputed_json_fallback"
    assert loaded["summary"]["n_targets"] == 33

    # An empty SQLite file (e.g. created by an unrelated CLI/storage test in CI) must also fall back
    empty_db = tmp_path / "empty.db"
    conn = sqlite3.connect(empty_db)
    conn.execute("CREATE TABLE priors (id INTEGER PRIMARY KEY)")
    conn.execute("CREATE TABLE graph_edges (id INTEGER PRIMARY KEY)")
    conn.execute("CREATE TABLE genetic_associations (id INTEGER PRIMARY KEY)")
    conn.close()
    loaded_empty = load_or_build_target_convergence_matrix(root=tmp_path, db_path=empty_db)
    assert loaded_empty["source_mode"] == "precomputed_json_fallback"
    assert set(loaded_empty["summary"]["clinically_validated_targets"]) == {
        "JAK1",
        "JAK2",
        "JAK3",
        "TYK2",
    }


def test_cli_report_target_matrix(tmp_path: Path) -> None:
    from typer.testing import CliRunner

    from vitiligo.cli import app

    runner = CliRunner()
    out_json = tmp_path / "matrix.json"
    out_md = tmp_path / "matrix.md"
    result = runner.invoke(
        app,
        ["report", "target-matrix", "--json", str(out_json), "--markdown", str(out_md)],
    )
    assert result.exit_code == 0, result.output
    assert "33" in result.output
    assert out_json.exists() and out_md.exists()
    data = json.loads(out_json.read_text(encoding="utf-8"))
    assert data["summary"]["n_targets"] == 33
