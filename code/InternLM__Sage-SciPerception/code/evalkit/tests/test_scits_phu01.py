"""PHU01 carries multiple labels and preserves the historical score contract."""

import json
from pathlib import Path

import pytest

from evalkit.cli import main
from evalkit.datasets import scits


@pytest.fixture
def references(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, Path]:
    refs = [
        scits.Reference("PHU01:00001", ("MI", "CD")),
        scits.Reference("PHU01:00002", ("NORM",)),
        scits.Reference("PHU01:00003", ("STTC", "HYP")),
    ]
    monkeypatch.setattr(scits, "PHU01_ROWS", len(refs))
    monkeypatch.setattr(scits, "PHU01_REFERENCES_SHA256", scits.references_digest(refs))
    source = tmp_path / "meta_data.jsonl"
    archive = tmp_path / "data.jsonl"
    source.write_text("".join(
        json.dumps({"task_id": ["PHU01"], "id": ref.eval_id.split(":")[1],
                    "gt_result": {"gt_class": {"default": ref.labels}}}) + "\n"
        for ref in refs
    ) + '{"task_id": ["NEU06"]}\n')
    archive.write_text("".join(json.dumps({"task_type": "PHU01", "eval_id": ref.eval_id,
                                          "reference": ref.labels}) + "\n" for ref in refs))
    return source, archive


def test_both_reference_formats_are_frozen(references: tuple[Path, Path]) -> None:
    dataset = scits.ScitsPhu01()
    source, archive = references
    assert dataset.load(source) == dataset.load(archive)
    archive.write_text(archive.read_text().replace('"NORM"', '"MI"'))
    with pytest.raises(ValueError, match="not the frozen"):
        dataset.load(archive)


def test_multilabel_cli_matches_legacy_metrics(
    references: tuple[Path, Path], tmp_path: Path, capsys: pytest.CaptureFixture[str],
) -> None:
    _, archive = references
    responses = tmp_path / "responses.jsonl"
    records = [
        {"eval_id": "PHU01:00001", "content": "<answer>NORM</answer>"},
        {"eval_id": "PHU01:00001", "content": "Consider the leads.</think><answer>CD\nMI\nMI</answer>"},
        {"eval_id": "PHU01:00002", "content": "<answer>\n```\nNORM\nMI, HYP\n```\n</answer>"},
    ]
    responses.write_text("".join(json.dumps(item) + "\n" for item in records))
    main(["score", "--dataset", "scits-phu01", "--references", str(archive), "--responses", str(responses)])
    result = json.loads(capsys.readouterr().out)
    assert result["protocol"] == "scits-classification-text-3dp-ecg100hz-v1"
    assert result["n"] == 3
    assert result["macro_f1"] == 0.6
    assert result["exact_accuracy"] == 2 / 3
    assert result["per_class_f1"] == {"CD": 1.0, "HYP": 0.0, "MI": 1.0, "NORM": 1.0, "STTC": 0.0}
    assert result["invalid"] == 2
    assert result["missing"] == 1
    assert result["responses"]["superseded_records"] == 1


def test_phu01_macro_f1_uses_sorted_present_classes() -> None:
    refs = [scits.Reference("a", ("MI", "CD")), scits.Reference("b", ("MI",))]
    metrics, rows = scits.ScitsPhu01().score_items(refs, {
        "a": {"content": "<answer>MI\ncd\nNORM</answer>"},
        "b": {"content": "<answer>MI</answer>", "status": "truncated"},
    })
    assert metrics["per_class_f1"] == {"CD": 0.0, "MI": 1.0}
    assert rows[0]["prediction"] == ["MI", "NORM"]
    assert not rows[0]["valid"]
    assert rows[1]["valid"] and rows[1]["status"] == "truncated"
