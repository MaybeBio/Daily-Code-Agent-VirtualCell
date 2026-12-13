from contextlib import closing
import json
import math
from pathlib import Path
import sqlite3

import pytest

from evalkit.datasets import simxrd
from evalkit.score import score_files


@pytest.fixture
def ol_database(tmp_path: Path) -> Path:
    path = tmp_path / "OL # test?.db"
    with closing(sqlite3.connect(path)) as connection, connection:
        connection.execute("CREATE TABLE systems (id INTEGER PRIMARY KEY, key_value_pairs TEXT)")
        connection.executemany(
            "INSERT INTO systems VALUES (?, ?)",
            [(row_id, json.dumps({"tager": str([group, 0]), "latt_dis": "[2.0, 2.0]",
                                  "intensity": "[11, 22]"}))
             for row_id, group in ((10, 142), (3, 74), (1, 15), (2, 2))],
        )
    return path


def test_raw_sqlite_prefix_and_text_question(ol_database: Path) -> None:
    dataset = simxrd.SimXrdOl()
    assert simxrd.count_ol(ol_database) == 4
    assert dataset.load(ol_database, per_type=3) == [
        simxrd.Reference("OLtest:1", "monoclinic"),
        simxrd.Reference("OLtest:2", "triclinic"),
        simxrd.Reference("OLtest:3", "orthorhombic"),
    ]
    assert [ref.eval_id for ref in dataset.load(ol_database)] == ["OLtest:1", "OLtest:2", "OLtest:3", "OLtest:10"]
    assert dataset.load(ol_database, per_type=0) == []
    question = simxrd.text_question(ol_database, 1)
    assert "maximum intensity in a 0.1-degree bin" in question
    assert question.endswith("\n\n45.35 100.0")


def test_sqlite_opens_read_only(tmp_path: Path) -> None:
    absent = tmp_path / "absent.db"
    with pytest.raises(sqlite3.OperationalError):
        simxrd.load_ol(absent)
    assert not absent.exists()


def test_space_group_boundaries() -> None:
    for lower, upper, label in zip((1, 3, 16, 75, 143, 168, 195), (2, 15, 74, 142, 167, 194, 230),
                                   simxrd.LABELS, strict=True):
        assert simxrd.crystal_system(lower) == simxrd.crystal_system(upper) == label
    for invalid in (0, 231):
        with pytest.raises(ValueError, match="Unknown space group"):
            simxrd.crystal_system(invalid)


@pytest.mark.parametrize(("content", "label"), [
    ("thinking</think><answer>Cubic.</answer>", "cubic"),
    ("<answer>cubic</answer></think><ANSWER>\nTrigonal\n</ANSWER>", "trigonal"),
    ("```\nHexagonal\n```", "hexagonal"),
    ("possibly cubic", None),
    ("cubic\nhexagonal", None),
    ("", None),
])
def test_parse_single_label(content: str, label: str | None) -> None:
    assert simxrd.parse(content) == label


def test_score_registered_dataset_and_subset(ol_database: Path, tmp_path: Path) -> None:
    responses = tmp_path / "responses.jsonl"
    records = [
        {"eval_id": "OLtest:1", "content": "wrong"},
        {"eval_id": "OLtest:1", "content": "<answer>monoclinic</answer>"},
        {"eval_id": "OLtest:2", "content": "monoclinic"},
        {"eval_id": "OLtest:3", "content": "orthorhombic", "status": "truncated"},
        {"eval_id": "OLtest:4", "content": "cubic"},
    ]
    responses.write_text("".join(json.dumps(record) + "\n" for record in records))
    result = score_files("simxrd-ol", ol_database, responses)
    summary = result["summary"]
    assert summary["protocol"] == simxrd.PROTOCOL and summary["reference_rows"] == 4
    assert summary["n"] == 4 and summary["accuracy"] == 0.25 and summary["invalid"] == 2
    assert summary["statuses"] == {"missing": 1, "ok": 2, "truncated": 1}
    assert summary["mcc"] == 2 / math.sqrt(96)
    assert summary["macro_f1"] == (2 / 3) / 7
    assert summary["responses"]["superseded_records"] == summary["responses"]["unexpected_ids"] == 1
    classes = summary["per_class"]
    assert tuple(classes) == simxrd.LABELS
    assert classes["monoclinic"] == {"support": 1, "tp": 1, "fp": 1, "fn": 0, "f1": 2 / 3}
    assert classes["orthorhombic"] == {"support": 1, "tp": 0, "fp": 0, "fn": 1, "f1": 0.0}
    assert [row["prediction"] for row in result["rows"]] == ["monoclinic", "monoclinic", None, None]
    subset = score_files("simxrd-ol", ol_database, responses, only_responded=True)["summary"]
    assert subset["n"] == 3 and subset["invalid"] == 1 and subset["scope"].startswith("subset")


def test_archive_references_sort_and_reject_duplicates(tmp_path: Path) -> None:
    path = tmp_path / "data.jsonl"
    first = json.dumps({"eval_id": "OLtest:12", "reference": "cubic", "protocol": simxrd.PROTOCOL})
    second = json.dumps({"eval_id": "OLtest:2", "reference": "triclinic"})
    path.write_text(f"{first}\n{second}\n")
    assert simxrd.SimXrdOl().load(path, per_type=1) == [simxrd.Reference("OLtest:2", "triclinic")]
    path.write_text(f"{first}\n{first}\n")
    with pytest.raises(ValueError, match="duplicate reference ID"):
        simxrd.SimXrdOl().load(path)
