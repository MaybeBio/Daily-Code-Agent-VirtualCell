from pathlib import Path

import pandas as pd

from agents import KnowledgeProvider, TaskIntentParser, extract_json_from_response


def test_extract_json_from_response_handles_fenced_payload():
    content = "```json\n{\"skill_sequence\": [\"PCASkill\", \"UMAPSkill\"]}\n```"

    parsed = extract_json_from_response(content)

    assert parsed == {"skill_sequence": ["PCASkill", "UMAPSkill"]}


def test_extract_json_from_response_handles_embedded_json_object():
    content = "Planner notes: use this payload {\"task_type\": \"integration\", \"has_gap\": false} thanks"

    parsed = extract_json_from_response(content)

    assert parsed["task_type"] == "integration"
    assert parsed["has_gap"] is False


def test_extract_json_from_response_returns_empty_dict_for_invalid_json():
    assert extract_json_from_response("not json at all") == {}


def test_task_intent_parser_extracts_modalities_and_subsets():
    parser = TaskIntentParser("Integrate RNA and ATAC; genes: EPCAM, KRT19; batches: b1,b2")

    assert parser.detect_modalities() == ["ATAC_gene_activity", "RNA"]
    subset = parser.extract_subset_preferences()
    assert "EPCAM" in subset["genes"]
    assert "KRT19" in subset["genes"]
    assert subset["batches"] == ["b1", "b2"]


def test_knowledge_provider_fallback_uses_local_markers_and_caches_load(monkeypatch, tmp_path):
    provider = KnowledgeProvider()
    marker_file = tmp_path / "panglao_markers.tsv"
    marker_file.write_text("tissue\tgene\nlung\tSFTPA1\nlung\tAGER\n", encoding="utf-8")
    provider.panglao_path = marker_file

    read_calls = {"count": 0}
    original_read_csv = pd.read_csv

    def counting_read_csv(*args, **kwargs):
        read_calls["count"] += 1
        return original_read_csv(*args, **kwargs)

    monkeypatch.setattr(pd, "read_csv", counting_read_csv)

    first = provider.generate_context({"n_cells": 100, "batch_candidates": ["batch"]}, "lung integration", None, "mock-model")
    second = provider.generate_context({"n_cells": 50, "batch_candidates": []}, "lung qc", None, "mock-model")

    assert first["marker_genes"][:2] == ["SFTPA1", "AGER"]
    assert second["knowledge_provenance"]["source"] == "fallback"
    assert read_calls["count"] == 1
