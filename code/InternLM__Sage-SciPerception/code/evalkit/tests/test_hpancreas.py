from contextlib import nullcontext
import importlib.util
import json
from pathlib import Path
import sys
from types import ModuleType

import pytest

from evalkit.datasets import hpancreas
from evalkit.score import score_files


def test_score_cell_types() -> None:
    references = [hpancreas.CellReference(f"hpancreas:{index}", label)
                  for index, label in enumerate(("alpha", "alpha", "beta", "beta", "MHC class II", "MHC class II"))]
    metrics, rows = hpancreas.HPancreas().score_items(references, {
        "hpancreas:0": {"content": "maybe beta</think><answer>Alpha</answer>"},
        "hpancreas:1": {"content": "beta"},
        "hpancreas:2": {"content": "beta", "status": "truncated"},
        "hpancreas:3": {"content": "alpha or beta"},
        "hpancreas:4": {"content": "```text\nmhc class ii\n```"},
    })
    assert [row["prediction"] for row in rows] == ["alpha", "beta", None, None, "MHC class II", None]
    assert metrics["accuracy"] == 2 / 6
    assert metrics["metric"] == "Macro-F1"
    assert metrics["score"] == metrics["macro_f1"] == pytest.approx(4 / 9)
    assert metrics["invalid"] == 3
    assert metrics["missing"] == 1
    assert metrics["per_class"]["beta"] == {"support": 2, "tp": 0, "fp": 1, "fn": 2, "f1": 0.0}


class _Codes(list[int]):
    def min(self) -> int:
        return min(self)

    def max(self) -> int:
        return max(self)


class _Dataset:
    def __init__(self, values: list[str] | _Codes) -> None:
        self.values = values

    def asstr(self) -> "_Dataset":
        return self

    def __getitem__(self, index: slice) -> list[str] | _Codes:
        assert index == slice(None)
        return self.values


class _Obs(dict[str, _Dataset]):
    attrs = {"_index": "_index"}


def _fake_query() -> dict[str, _Obs]:
    return {"obs": _Obs({
        "_index": _Dataset(["cell-a", "cell-b"]),
        "Celltype/categories": _Dataset(["alpha", "beta"]),
        "Celltype/codes": _Dataset(_Codes([1, 0])),
    })}


def _install_fake_h5py(monkeypatch: pytest.MonkeyPatch, source: dict[str, _Obs]) -> None:
    module = ModuleType("h5py")
    module.__dict__["File"] = lambda path, mode: nullcontext(source)
    monkeypatch.setitem(sys.modules, "h5py", module)


@pytest.fixture
def frozen_query(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    monkeypatch.setattr(hpancreas, "TEST_ROWS", 2)
    monkeypatch.setattr(hpancreas, "REFERENCES_SHA256",
                        "bbb6918f67341b088a0a6c798203f83efcc647dddb5029f679cf365f48f2cfae")
    return tmp_path / "demo_test.h5ad"


def _write_responses(responses: Path) -> None:
    records = [{"eval_id": "hpancreas:cell-a", "content": "beta"},
               {"eval_id": "hpancreas:unknown", "content": "alpha"}]
    responses.write_text("\n".join(map(json.dumps, records)), encoding="utf-8")


def test_score_files_loads_frozen_query(frozen_query: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    source = _fake_query()
    _install_fake_h5py(monkeypatch, source)
    assert hpancreas.load_hpancreas(frozen_query) == [
        hpancreas.CellReference("hpancreas:cell-a", "beta"),
        hpancreas.CellReference("hpancreas:cell-b", "alpha"),
    ]
    responses = frozen_query.with_name("responses.jsonl")
    _write_responses(responses)
    result = score_files("hpancreas", frozen_query, responses)
    assert [row["eval_id"] for row in result["rows"]] == ["hpancreas:cell-a", "hpancreas:cell-b"]
    assert result["summary"]["responses"]["unexpected_ids"] == 1
    assert result["summary"]["score"] == 0.5
    responded = score_files("hpancreas", frozen_query, responses, only_responded=True)
    assert responded["summary"]["score"] == 1.0
    assert [row["eval_id"] for row in responded["rows"]] == ["hpancreas:cell-a"]

    source["obs"]["Celltype/codes"] = _Dataset(_Codes([0, 0]))
    with pytest.raises(ValueError, match="not the frozen hPancreas query split"):
        score_files("hpancreas", frozen_query, responses)


@pytest.mark.parametrize("missing", ["obs", "_index", "Celltype/categories", "Celltype/codes"])
def test_load_hpancreas_requires_obs_metadata(
    frozen_query: Path, monkeypatch: pytest.MonkeyPatch, missing: str,
) -> None:
    source = _fake_query()
    if missing == "obs":
        del source["obs"]
    else:
        del source["obs"][missing]
    _install_fake_h5py(monkeypatch, source)
    with pytest.raises(ValueError, match="expected hPancreas obs metadata"):
        hpancreas.load_hpancreas(frozen_query)


def test_load_hpancreas_requires_h5py(frozen_query: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(sys.modules, "h5py", None)
    with pytest.raises(RuntimeError, match="hPancreas requires h5py"):
        hpancreas.load_hpancreas(frozen_query)


if importlib.util.find_spec("h5py") is not None:
    def test_score_files_real_h5py_roundtrip(frozen_query: Path) -> None:
        h5py = importlib.import_module("h5py")
        with h5py.File(frozen_query, "w") as source:
            obs = source.create_group("obs")
            obs.attrs["_index"] = "_index"
            obs["_index"] = [b"cell-a", b"cell-b"]
            obs["Celltype/categories"] = [b"alpha", b"beta"]
            obs["Celltype/codes"] = [1, 0]
        responses = frozen_query.with_name("responses.jsonl")
        _write_responses(responses)
        result = score_files("hpancreas", frozen_query, responses)
        assert [row["reference"] for row in result["rows"]] == ["beta", "alpha"]
        assert result["summary"]["score"] == 0.5
