"""Regression cases for PSR's frozen subset, numeric parser and ranking metrics."""

from collections import Counter
from dataclasses import asdict
import json
from pathlib import Path

import pytest

from evalkit import cli
from evalkit.datasets.atom3d import PROTOCOL, Atom3dPsr, Reference, backbone_text, parse_number, stratified


def test_canonical_quota_and_source_order() -> None:
    docs = [Reference(f"{target}:{decoy}", str(target), float(decoy))
            for target in range(85) for decoy in range(13)]
    selected = stratified(docs, 1000)
    assert selected == [ref for target in range(85) for ref in docs[13 * target:13 * target + 11 + (target < 65)]]
    assert Counter(Counter(ref.target for ref in selected).values()) == {12: 65, 11: 20}
    assert stratified(docs, 1) == docs[:1]
    assert stratified(docs, 0) == []
    assert stratified(docs, len(docs) + 1) == docs


def test_round_robin_skips_exhausted_targets() -> None:
    a, b, c, d = [Reference(item, item[0], 0.0) for item in ("B1", "B2", "A1", "A2")]
    assert stratified([a, b, c, d], 3) == [a, b, c]
    assert stratified([a, c, d], 3) == [a, c, d]


@pytest.mark.parametrize(
    ("content", "expected"),
    [
        ('<answer>0.1</answer></think><answer>0.5</answer><ANSWER>{"value":"0.7"}</ANSWER>', 0.7),
        ('```json\n"0.25"\n```', 0.25),
        ("-0.1", -0.1),
        ("+0.1", None),
        ('{"value":true}', None),
        ('"Infinity"', None),
        ("1e999", None),
        ("0.7 is my guess", None),
        ("", None),
    ],
)
def test_historical_numeric_answers(content: str, expected: float | None) -> None:
    assert parse_number(content) == expected


def test_scorer_cli_uses_ties_target_means_and_all_frozen_ids(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    refs = [Reference(str(index), target, value) for index, (target, value) in enumerate(
        [("A", 0.1), ("A", 0.1), ("A", 0.3), ("B", 0.4), ("B", 0.5), ("C", 0.6), ("C", 0.7)]
    )]
    references = tmp_path / "data.jsonl"
    references.write_text("".join(json.dumps(asdict(ref)) + "\n" for ref in refs))
    responses = tmp_path / "responses.jsonl"
    records = [
        {"eval_id": str(index), "content": prediction}
        for index, prediction in enumerate(["0.9", "0.1", "0.3", "0.5", "0.4", "invalid"])
    ] + [{"eval_id": "0", "content": "0.1", "status": "truncated"}]
    responses.write_text("".join(json.dumps(row) + "\n" for row in records))
    cli.main(["score", "--dataset", "atom3d-psr", "--references", str(references),
              "--responses", str(responses), "--out-dir", str(tmp_path / "scores")])
    summary = json.loads(capsys.readouterr().out)
    assert summary["protocol"] == PROTOCOL
    assert summary["responses"]["superseded_records"] == 1
    assert summary["n"] == 7
    assert summary["scored"] == 5
    assert summary["coverage"] == 5 / 7
    assert summary["targets"] == 3
    assert summary["targets_with_defined_correlation"] == 2
    assert summary["mean_spearman"] == pytest.approx(0.0)
    assert summary["global_spearman"] == pytest.approx(0.8947368421052632)
    assert summary["per_target"]["C"] == {"n": 2, "scored": 0, "spearman": None}
    rows = [json.loads(line) for line in (tmp_path / "scores" / "scores.jsonl").read_text().splitlines()]
    assert rows[0]["prediction"] == 0.1 and rows[0]["status"] == "truncated"
    assert rows[-1]["prediction"] is None and rows[-1]["status"] == "missing"


def test_constant_and_empty_pairs_have_undefined_correlations() -> None:
    refs = [Reference("one", "A", 0.1), Reference("two", "A", 0.2)]
    scores, _ = Atom3dPsr().score_items(refs, {ref.eval_id: {"content": "0.2"} for ref in refs})
    assert scores["scored"] == 2
    assert scores["targets_with_defined_correlation"] == 0
    assert scores["mean_spearman"] is scores["global_spearman"] is None
    empty, _ = Atom3dPsr().score_items([], {})
    assert empty["n"] == 0 and empty["coverage"] == 0.0


def test_backbone_text_groups_insertion_codes_and_marks_missing_atoms() -> None:
    table = {
        "columns": ["chain", "residue", "insertion_code", "resname", "name", "x", "y", "z"],
        "data": [
            ["A", 5, "", "GLY", "CA", 1.1, 1.22, 1.337],
            ["A", 5, "", "GLY", "N", 0, 0, 0],
            ["A", 5, "A", "ALA", "CB", 9, 9, 9],
            ["A", 5, "A", "ALA", "O", 2, 2, 2],
        ],
    }
    assert backbone_text(table).splitlines() == [
        "1 GLY 0.00 0.00 0.00 1.10 1.22 1.34 nan nan nan nan nan nan",
        "2 ALA nan nan nan nan nan nan nan nan nan 2.00 2.00 2.00",
    ]
