import csv
import json
from pathlib import Path

import pytest

from evalkit import cli
from evalkit.datasets import DATASETS, beacon


@pytest.mark.parametrize(
    ("content", "prediction"),
    [
        ("5S_rRNA", "5S_rRNA"),
        ("leader</think><answer>tRNA</answer>", "tRNA"),
        ("<answer>tRNA</answer><ANSWER>Intron_gpI</ANSWER>", "Intron_gpI"),
        ("</think>```text\n5_8S_rRNA\n```", "5_8S_rRNA"),
        ("<answer>Intron_gpII</answer>", "Intron_gpII"),
        ("<answer>Likely tRNA or riboswitch.</answer>", "riboswitch"),
        ("5S_RRNA", None),
        ("leader</think><answer>unknown</answer>", None),
        ("", None),
    ],
)
def test_parse_matches_historical_protocol(content: str, prediction: str | None) -> None:
    assert beacon.parse(content) == prediction


@pytest.mark.parametrize("sequence_column", ["seq", "sequence"])
def test_load_raw_csv_preserves_numeric_class_order(tmp_path: Path, sequence_column: str) -> None:
    raw = tmp_path / "test.csv"
    classes = ("5S_rRNA", "5_8S_rRNA", "tRNA", "ribozyme", "CD-box", "Intron_gpI", "Intron_gpII",
               "HACA-box", "riboswitch", "miRNA", "IRES", "leader", "scaRNA")
    with raw.open("w", newline="") as stream:
        csv.writer(stream).writerows([(sequence_column, "label"), *(("ACTT", i) for i in range(13))])
    assert beacon.load_ncrna(raw, verify=False) == [
        beacon.Reference(f"NoncodingRNAFamily:{i}", label, "ACTT") for i, label in enumerate(classes)
    ]
    with pytest.raises(ValueError, match="is not the frozen NoncodingRNAFamily test set"):
        beacon.load_ncrna(raw)


def test_reject_negative_csv_label(tmp_path: Path) -> None:
    raw = tmp_path / "test.csv"
    raw.write_text("sequence,label\nACTT,-1\n")
    with pytest.raises(ValueError, match="invalid sequence or family index"):
        beacon.load_ncrna(raw, verify=False)


def test_score_cli_loads_archive_and_counts_invalid(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch,
) -> None:
    archive = tmp_path / "data.jsonl"
    responses = tmp_path / "responses.jsonl"
    out = tmp_path / "score"
    refs = [beacon.Reference(f"NoncodingRNAFamily:{i}", label)
            for i, label in enumerate(("5S_rRNA", "tRNA", "miRNA", "leader", "ribozyme"))]
    docs = [{"eval_id": ref.eval_id, "task_type": beacon.NCRNA_TASK, "protocol": beacon.NCRNA_PROTOCOL,
             "reference": ref.label} for ref in refs]
    archive.write_text("\n".join(map(json.dumps, docs + [{"task_type": "Modification"}])))
    records = [
        {"eval_id": refs[0].eval_id, "content": "<answer>5S_rRNA</answer>"},
        {"eval_id": refs[1].eval_id, "content": "unknown", "status": "ok"},
        {"eval_id": refs[2].eval_id, "content": "<answer>miRNA</answer>", "status": "truncated"},
        {"eval_id": refs[3].eval_id, "content": "ribozyme", "status": "ok"},
    ]
    responses.write_text("\n".join(map(json.dumps, records)))
    monkeypatch.setattr(beacon, "NCRNA_ROWS", len(refs))
    monkeypatch.setattr(beacon, "NCRNA_REFERENCES_SHA256", beacon.references_digest(refs))
    assert isinstance(DATASETS["beacon-ncrna"], beacon.BeaconNcRna)
    assert beacon.load_ncrna(archive) == refs
    args = ["score", "--dataset", "beacon-ncrna", "--references", str(archive), "--responses", str(responses)]
    cli.main([*args, "--out-dir", str(out)])
    result = json.loads(capsys.readouterr().out)
    assert result["protocol"] == "beacon-rna-bioinstructions-v1"
    assert (result["metric"], result["score"], result["exact"], result["invalid"], result["n"]) == ("Acc", .2, .2, 3, 5)
    assert result["statuses"] == {"missing": 1, "ok": 3, "truncated": 1}
    scored = [json.loads(line) for line in (out / "scores.jsonl").read_text().splitlines()]
    assert [row["prediction"] for row in scored] == ["5S_rRNA", None, None, "ribozyme", None]
    assert [row["valid"] for row in scored] == [True, False, False, True, False]

    cli.main([*args, "--only-responded"])
    subset = json.loads(capsys.readouterr().out)
    assert (subset["score"], subset["invalid"], subset["n"]) == (.25, 2, 4)

    docs[0]["reference"] = "tRNA"
    archive.write_text("\n".join(map(json.dumps, docs)))
    with pytest.raises(ValueError, match="is not the frozen NoncodingRNAFamily test set"):
        beacon.load_ncrna(archive)
