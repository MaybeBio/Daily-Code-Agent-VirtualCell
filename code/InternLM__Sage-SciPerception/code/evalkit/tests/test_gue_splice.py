"""Exercise the GUE source schema, strict predictions and archived scoring convention."""

import hashlib
import json
import math
from pathlib import Path

import pytest

from evalkit.cli import main
from evalkit.datasets import gue


@pytest.mark.parametrize(("content", "label"), [
    (' {"label": 0}\n', 0),
    ('reason</think><answer>{"label":1}</answer>', 1),
    ('```json\n{"label":2}\n```', 2),
    ('<think>reason</think>\n{"label":2}', 2),
    ("1", None),
    ('{"label":"1"}', None),
    ('{"label":1.0}', None),
    ('{"label":true}', None),
    ('{"label":3}', None),
    ('{"label":null}', None),
    ('{"label":NaN}', None),
    ('{"label":0,"label":1}', None),
    ('{"label":0,"other":1}', None),
    ('[{"label":0}]', None),
    ('{"label":0} {"label":1}', None),
    ('label: {"label":1}', None),
    ("", None),
])
def test_parse_splice_label(content: str, label: int | None) -> None:
    assert gue.parse_splice_label(content) == label


def test_raw_and_archived_references_agree(tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
                                           capsys: pytest.CaptureFixture[str]) -> None:
    raw = tmp_path / "test.csv"
    seq = "ACGT" * 100
    raw.write_text(f"sequence,label\n{seq},1\n{seq},2\n")
    fixture_digest = hashlib.sha256(b'[["splice:0",1],["splice:1",2]]').hexdigest()
    monkeypatch.setattr(gue, "TEST_ROWS", 2)
    monkeypatch.setattr(gue, "REFERENCES_SHA256", fixture_digest)
    dataset = gue.GueSplice()
    loaded = dataset.load(raw)
    assert [(row.eval_id, row.label) for row in loaded] == [("splice:0", 1), ("splice:1", 2)]
    question, bases = loaded[0].question.split("\n\n")
    assert question == gue.RAW_QUESTION and "".join(bases.splitlines()) == seq
    assert [len(line) for line in bases.splitlines()] == [60] * 6 + [40]
    raw.write_text(f"sequence,label\n{seq},2\n{seq},1\n")
    with pytest.raises(ValueError, match="not the frozen"):
        dataset.load(raw)
    raw.write_text(f"sequence,label\n{seq},3\n")
    with pytest.raises(ValueError, match="label must be"):
        dataset.load(raw)

    archive = tmp_path / "data.jsonl"
    archive.write_text("".join(json.dumps({"eval_id": ref.eval_id, "reference": ref.label,
                                           "question": ref.question, "protocol": dataset.protocol}) + "\n"
                               for ref in loaded))
    assert dataset.load(archive) == loaded
    responses = tmp_path / "responses.jsonl"
    responses.write_text(json.dumps({"eval_id": "splice:0", "content": '{"label":1}'}) + "\n")
    out = tmp_path / "score"
    main(["score", "--dataset", "gue-splice", "--references", str(archive), "--responses", str(responses),
          "--out-dir", str(out)])
    summary = json.loads(capsys.readouterr().out)
    assert summary["protocol"] == dataset.protocol
    assert (summary["n"], summary["accuracy"], summary["invalid"]) == (2, 0.5, 1)
    assert json.loads((out / "summary.json").read_text()) == summary
    assert json.loads((out / "scores.jsonl").read_text().splitlines()[-1])["status"] == "missing"


def test_classification_includes_invalid_outputs_and_all_classes() -> None:
    dataset = gue.GueSplice()
    truth = [0, 0, 1, 1, 2, 2]
    refs = [gue.SpliceReference(str(i), label, "") for i, label in enumerate(truth)]
    content = ('{"label":0}', '{"label":1}', '{"label":1}', "1", '{"label":2}')
    predictions = {str(i): {"content": value} for i, value in enumerate(content)}
    metrics, rows = dataset.score_items(refs, predictions)
    assert metrics["n"] == 6 and metrics["accuracy"] == 0.5 and metrics["invalid"] == 2
    assert metrics["mcc"] == pytest.approx(10 / math.sqrt(24 * 26))
    assert metrics["macro_f1"] == pytest.approx(11 / 18)
    assert metrics["per_class"] == {
        "0": {"support": 2, "tp": 1, "fp": 0, "fn": 1, "f1": 2 / 3},
        "1": {"support": 2, "tp": 1, "fp": 1, "fn": 1, "f1": 0.5},
        "2": {"support": 2, "tp": 1, "fp": 0, "fn": 1, "f1": 2 / 3},
    }
    assert [(row["valid"], row["status"]) for row in rows[-3:]] == [(False, "ok"), (True, "ok"), (False, "missing")]
    single, _ = dataset.score_items(refs[:1], predictions)
    assert single["mcc"] == 0.0 and single["macro_f1"] == 1 / 3
