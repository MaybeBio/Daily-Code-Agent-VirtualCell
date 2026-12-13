"""Tests for the frozen MPBind BA1 adapter and its window response policy."""

import hashlib
import json
import math
from pathlib import Path

import pytest

from evalkit.cli import main
from evalkit.datasets import DATASETS, mpbind


@pytest.fixture
def frozen(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    rows = [
        {"id": "chain-z", "sequence": "ACDEF", "positive_residues": [1, 3]},
        {"id": "chain-a", "sequence": "ACDE", "positive_residues": []},
        {"id": "chain-b", "sequence": "ACD", "positive_residues": [1, 2, 3]},
    ]
    labels = tmp_path / mpbind.LABELS_FILE
    labels.write_text("".join(json.dumps(row) + "\n" for row in rows))
    sha = hashlib.sha256(labels.read_bytes()).hexdigest()
    manifest = {"protocol": mpbind.PROTOCOL, "labels_file": labels.name, "rows": len(rows), "sha256": sha}
    (tmp_path / "mpbind-frozen.json").write_text(json.dumps(manifest))
    monkeypatch.setattr(mpbind, "FROZEN_ROWS", len(rows))
    monkeypatch.setattr(mpbind, "LABELS_SHA256", sha)
    return labels


def test_load_checks_frozen_identity_before_slicing(frozen: Path) -> None:
    dataset = mpbind.MpbindBa1()
    assert DATASETS[dataset.name].protocol == mpbind.PROTOCOL
    full = dataset.load(frozen.parent)
    assert [item.eval_id for item in full] == ["chain-z", "chain-a", "chain-b"]
    assert dataset.load(frozen, per_type=2) == full[:2]
    assert mpbind.references_digest(full) != mpbind.references_digest(reversed(full))
    with pytest.raises(ValueError, match="per_type"):
        dataset.load(frozen, per_type=0)
    with frozen.open("a") as stream:
        stream.write("\n")
    with pytest.raises(ValueError, match="checksum"):
        dataset.load(frozen, per_type=1)


@pytest.mark.parametrize("content", ["[0]", "[6]", "[true]", "[1.0]", '{"sites":[1]}', "1", ""])
def test_parse_rejects_malformed_answers(content: str) -> None:
    assert mpbind.parse_sites(content, 5) is None


def test_parse_uses_last_answer_after_reasoning_and_deduplicates() -> None:
    content = '<answer>[5]</answer></think><answer>[4]</answer><ANSWER>{"residues":[3,1,3]}</ANSWER>'
    assert mpbind.parse_sites(content, 5) == {1, 3}
    assert mpbind.parse_sites("<answer>[]</answer>", 5) == set()


def test_score_uses_different_f1_and_mcc_denominators(frozen: Path) -> None:
    predictions = {
        "chain-z": {"content": "[1,4]"},
        "chain-a": {"content": "[]", "status": "ok"},
        "chain-b": {"content": "[1,2,3]", "status": "truncated"},
    }
    result = mpbind.MpbindBa1().score(frozen, predictions)
    assert result.metrics == {
        "n": 3, "residues": 12, "invalid": 1, "tp": 1, "fp": 1, "fn": 4, "tn": 6,
        "f1": 2 / 7, "pooled_f1": 2 / 7,
        "mcc": 2 / math.sqrt(700), "pooled_mcc": 2 / math.sqrt(700),
        "protein_mean_f1": 0.5, "protein_mean_f1_n": 1, "protein_mean_f1_undefined": 2,
        "protein_mean_mcc": 1 / (6 + 1e-10) / 3, "protein_mean_mcc_n": 3,
        "statuses": {"ok": 2, "truncated": 1},
    }
    assert [row["f1"] for row in result.rows] == [0.5, None, None]
    assert result.rows[-1]["prediction"] == []
    assert result.rows[-1]["valid"] is False


def test_cli_dataset_alias_scores_missing_as_empty(frozen: Path, capsys: pytest.CaptureFixture[str]) -> None:
    responses = frozen.with_name("responses.jsonl")
    responses.write_text('{"eval_id":"chain-z","status":"api_error","content":"[1,3]"}\n')
    main(["score", "--dataset", "mpbind-ba1", "--references", str(frozen), "--responses", str(responses)])
    summary = json.loads(capsys.readouterr().out)
    assert summary["n"] == 3
    assert summary["fn"] == 5
    assert summary["invalid"] == 3
    assert summary["statuses"] == {"api_error": 1, "missing": 2}


@pytest.fixture
def windows(tmp_path: Path) -> list[mpbind.Window]:
    path = tmp_path / "windows.jsonl"
    docs = [
        {"eval_id": "left", "parent_id": "chain", "length": 6, "core": [1, 3], "reference": [1, 3]},
        {"eval_id": "right", "parent_id": "chain", "length": 6, "core": [4, 6], "reference": [6]},
    ]
    path.write_text("".join(json.dumps({**doc, "protocol": mpbind.PROTOCOL}) + "\n" for doc in docs))
    return mpbind.load_windows(path)


def test_window_merge_clips_absolute_context_and_conserves_usage(windows: list[mpbind.Window]) -> None:
    predictions = {
        "right": {"status": "ok", "content": "[3,4,6]", "usage": {"prompt_tokens": 20}},
        "left": {"status": "ok", "content": "[1,5]", "raw": {"usage": {"prompt_tokens": 10}}},
    }
    merged = mpbind.merge_window_sites(reversed(windows), predictions)["chain"]
    assert merged == {"eval_id": "chain", "status": "ok", "length": 6, "reference": [1, 3, 6],
                      "content": "<answer>[1, 4, 6]</answer>", "raw": {"usage": {"prompt_tokens": 30}}}


@pytest.mark.parametrize(("right", "status"), [
    (None, "missing"),
    ({"status": "api_error", "content": "[4,6]", "raw": None}, "api_error"),
    ({"status": "empty", "content": "[4,6]"}, "invalid_window"),
    ({"status": "truncated", "content": "[4,6]"}, "invalid_window"),
    ({"status": "ok", "content": "[0]"}, "invalid_window"),
])
def test_invalid_window_discards_the_chain_prediction(
    windows: list[mpbind.Window], right: dict[str, object] | None, status: str,
) -> None:
    predictions: dict[str, dict[str, object]] = {"left": {"status": "ok", "content": "[1]"}}
    if right is not None:
        predictions["right"] = right
    row = mpbind.merge_window_sites(windows, predictions)["chain"]
    assert row["status"] == status
    assert row["content"] == ""
    assert row["reference"] == [1, 3, 6]


def test_window_status_can_be_configured_and_cores_must_cover_the_chain(windows: list[mpbind.Window]) -> None:
    predictions = {"left": {"status": "ok", "content": "[1]"}, "right": {"status": "truncated", "content": "[6]"}}
    row = mpbind.merge_window_sites(windows, predictions, invalid_statuses=frozenset({"api_error"}))["chain"]
    assert row["status"] == "truncated"
    assert row["content"] == "<answer>[1, 6]</answer>"
    with pytest.raises(ValueError, match="partition"):
        mpbind.merge_window_sites(windows[:1], predictions)
