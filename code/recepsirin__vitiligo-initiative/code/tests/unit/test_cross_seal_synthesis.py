"""Unit tests for the deterministic cross-seal translational evidence synthesizer."""

from __future__ import annotations

import json
from pathlib import Path

from vitiligo.reports.cross_seal_synthesis import (
    build_cross_seal_synthesis,
    render_cross_seal_markdown,
)


def test_cross_seal_synthesis_accounts_for_all_57_geos_and_25_seals() -> None:
    syn = build_cross_seal_synthesis()
    assert syn["schema_version"] == "1.2.0"
    assert syn["preregistration_seals"]["total"] == 34
    assert syn["preregistration_seals"]["verified"] == 34
    assert syn["preregistration_seals"]["all_verified"] is True

    cc = syn["corpus_completion"]
    assert cc["n_omics_proteomics_seals"] == 12
    assert cc["n_unique_geos_in_seals_12_to_23"] == 37
    assert cc["n_foundational_derivation_only_geos"] == 3
    assert cc["n_total_audited_viable_geos"] == 40
    assert cc["n_excluded_or_wrapper_geos"] == 17
    assert cc["n_total_corpus_geos_accounted"] == 57
    assert cc["viable_expression_completion_pct"] == 100.0
    assert set(cc["mammalian_species"]) == {
        "Canis lupus familiaris",
        "Homo sapiens",
        "Mus musculus",
    }

    # Zero overlap between audited and excluded GEO sets
    audited = set(cc["audited_geos"])
    excluded = {e["accession"] for e in cc["excluded_or_wrapper_geos"]}
    assert audited.isdisjoint(excluded)
    assert len(audited) == 40
    assert len(excluded) == 17


def test_cross_seal_synthesis_ledgers_and_markdown_rendering() -> None:
    syn = build_cross_seal_synthesis()
    assert len(syn["s1pr1_16_context_ledger"]) == 16
    assert len(syn["endothelium_free_strm_proofs"]) == 4
    assert len(syn["mcsc_validation_ladder"]) == 8
    assert len(syn["causal_target_specificity_matrix"]) == 9
    assert syn["verdict_accounting"]["total_mechanical_verdicts_across_12_seals"] >= 45

    # Strict RFC 8259 JSON round-trip (no NaN / Inf)
    raw = json.dumps(syn, allow_nan=False)
    assert json.loads(raw) == syn

    md = render_cross_seal_markdown(syn)
    assert "# Cross-Seal Translational Evidence Synthesis (`v1.2.0`)" in md
    assert "34/34" in md
    assert "GSE154024" in md
    assert "GSE326094" in md
    assert "CANINE_AUTOIMMUNE_IFN_CONSERVATION_CONFIRMED" in md
    assert "SC_PMEL_SKIN_STRM_NOT_CONFIRMED" in md
    assert "MCSC_CORE=-0.64" in md
    assert "MEL_DIFF=-1.35" in md


def test_cross_seal_synthesis_degrades_gracefully_on_empty_root(tmp_path: Path) -> None:
    syn = build_cross_seal_synthesis(root=tmp_path)
    assert syn["preregistration_seals"]["verified"] == 0
    assert syn["preregistration_seals"]["all_verified"] is False
    assert len(syn["s1pr1_16_context_ledger"]) == 16


def test_cli_report_validations_and_synthesis(tmp_path: Path) -> None:
    from typer.testing import CliRunner

    from vitiligo.cli import app

    runner = CliRunner()
    val_json = tmp_path / "val.json"
    res_val = runner.invoke(app, ["report", "validations", "--json", str(val_json)])
    assert res_val.exit_code == 0, res_val.output
    assert "34/34" in res_val.output
    assert json.loads(val_json.read_text(encoding="utf-8"))["seals"]["verified"] == 34

    syn_json = tmp_path / "syn.json"
    syn_md = tmp_path / "syn.md"
    res_syn = runner.invoke(
        app, ["report", "synthesis", "--json", str(syn_json), "--markdown", str(syn_md)]
    )
    assert res_syn.exit_code == 0, res_syn.output
    assert "40" in res_syn.output
    assert (
        json.loads(syn_json.read_text(encoding="utf-8"))["corpus_completion"][
            "n_total_corpus_geos_accounted"
        ]
        == 57
    )
    assert "Cross-Seal Translational Evidence Synthesis" in syn_md.read_text(encoding="utf-8")
