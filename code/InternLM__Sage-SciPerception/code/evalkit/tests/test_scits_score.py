import json
from pathlib import Path
import subprocess

import pytest

from evalkit.contract import read_predictions
from evalkit.datasets import scits
from evalkit.score import score_files

CLASSES = scits.NEU06_CLASSES


def _refs(*labels: str) -> list[scits.Reference]:
    return [scits.Reference(f"NEU06:{index}", (label,)) for index, label in enumerate(labels)]


@pytest.mark.parametrize(
    ("content", "predicted", "valid"),
    [
        ("Delta dominates.</think><answer>N3</answer>", {"N3"}, True),
        ("think</think>\n<answer>\nREM\n</answer>", {"REM"}, True),
        ("</think>```\nWake\n```", {"Wake"}, True),
        ("<answer>Wake</answer></think><answer>N1</answer>", {"N1"}, True),
        ("</think><answer>N2\nN3</answer>", {"N2", "N3"}, True),
        ("</think><answer>N2 stage</answer>", set(), False),
        ("</think><answer>wake</answer>", set(), False),
        ("</think><answer>N2\nunsure</answer>", {"N2"}, False),
        ("", set(), False),
    ],
)
def test_parse_follows_historical_label_membership(content: str, predicted: set[str], valid: bool) -> None:
    assert scits.parse(content, CLASSES) == (frozenset(predicted), valid)


def test_score_counts_invalid_and_missing_in_denominator() -> None:
    refs = _refs("Wake", "Wake", "N2", "N3")
    responses = {
        "NEU06:0": {"content": "</think><answer>Wake</answer>", "status": "ok"},
        "NEU06:1": {"content": "</think><answer>N2</answer>", "status": "ok"},
        "NEU06:2": {"content": "</think>no idea", "status": "truncated"},
    }
    metrics = scits.score_labels(refs, responses, CLASSES)["metrics"]
    per_class = metrics["per_class"]
    assert per_class["Wake"] == {"support": 2, "tp": 1, "fp": 0, "fn": 1, "f1": 2 / 3}
    assert per_class["N2"] == {"support": 1, "tp": 0, "fp": 1, "fn": 1, "f1": 0.0}
    assert per_class["N3"]["fn"] == 1 and list(per_class) == ["Wake", "N2", "N3"]
    assert metrics["macro_f1"] == pytest.approx((2 / 3) / 3)
    assert metrics["accuracy"] == 0.25
    assert (metrics["invalid"], metrics["missing"]) == (2, 1)
    assert metrics["statuses"] == {"missing": 1, "ok": 2, "truncated": 1}


def _meta(path: Path, labels: list[str]) -> Path:
    with path.open("w") as stream:
        for index, label in enumerate(labels):
            row = {"task_id": ["NEU06"], "id": f"EEG_test_{index}",
                   "gt_result": {"class_list": {"default": list(CLASSES)}, "gt_class": {"default": [label]}}}
            stream.write(json.dumps(row) + "\n")
        stream.write(json.dumps({"task_id": ["PHU01"], "id": "other", "gt_result": {}}) + "\n")
    return path


def test_loader_rejects_a_different_test_set(tmp_path: Path) -> None:
    meta = _meta(tmp_path / "meta_data.jsonl", ["Wake", "N1"])
    with pytest.raises(ValueError, match="not the frozen scits-neu06-v1 test set"):
        scits.load_neu06(meta)
    loaded = scits.load_neu06(meta, verify=False)
    assert [ref.eval_id for ref in loaded] == ["NEU06:EEG_test_0", "NEU06:EEG_test_1"]


def test_scoring_uses_protocol_classes() -> None:
    metrics = scits.ScitsNeu06().score_items(_refs("REM"), {"NEU06:0": {"content": "</think><answer>REM</answer>"}})[0]
    assert metrics["macro_f1"] == 1.0 and metrics["invalid"] == 0


def test_responses_keep_last_record_and_align_by_id(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    meta = _meta(tmp_path / "meta_data.jsonl", ["Wake", "N1", "N2"])
    responses = tmp_path / "responses.jsonl"
    records = [
        {"eval_id": "NEU06:EEG_test_2", "content": "</think><answer>N2</answer>"},
        {"eval_id": "NEU06:EEG_test_0", "content": "</think><answer>N1</answer>", "status": "ok"},
        {"eval_id": "NEU06:EEG_test_0", "content": "</think><answer>Wake</answer>", "status": "ok"},
        {"eval_id": "NEU06:stray", "content": "</think><answer>Wake</answer>"},
    ]
    responses.write_text("".join(json.dumps(record) + "\n" for record in records))
    predictions = read_predictions(responses)
    assert predictions.superseded == 1 and predictions.unbound == 4
    assert predictions.latest["NEU06:EEG_test_0"]["content"].endswith("<answer>Wake</answer>")

    digest = scits.references_digest(scits.load_neu06(meta, verify=False))
    monkeypatch.setattr(scits, "NEU06_REFERENCES_SHA256", digest)
    monkeypatch.setattr(scits, "NEU06_ROWS", 3)
    full = score_files("scits-neu06", meta, responses)
    assert full["summary"]["missing"] == 1 and full["summary"]["accuracy"] == pytest.approx(2 / 3)
    assert full["summary"]["responses"]["unexpected_ids"] == 1 and full["summary"]["run"]["bound"] is False
    assert [row["eval_id"] for row in full["rows"]] == ["NEU06:EEG_test_0", "NEU06:EEG_test_1", "NEU06:EEG_test_2"]
    subset = score_files("scits-neu06", meta, responses, only_responded=True)
    assert subset["summary"]["rows"] == 2 and subset["summary"]["macro_f1"] == 1.0
    assert subset["summary"]["scope"] == "subset: frozen IDs with a response record"


def test_score_cli_rejects_unfrozen_references(tmp_path: Path) -> None:
    meta = _meta(tmp_path / "meta_data.jsonl", ["Wake"])
    responses = tmp_path / "responses.jsonl"
    responses.write_text("")
    result = subprocess.run(
        ["scip-eval", "score", "--task", "scits-neu06", "--references", str(meta), "--responses", str(responses)],
        capture_output=True, text=True,
    )
    assert result.returncode != 0 and "not the frozen" in result.stderr
