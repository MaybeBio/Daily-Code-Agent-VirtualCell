"""QM9S protocol and molecular scoring regressions."""

import json
from pathlib import Path
import subprocess
import sys

import pytest

from evalkit.cli import main
from evalkit.datasets import DATASETS
from evalkit.datasets.qm9s import Qm9sAllSpectra
from evalkit.datasets.qm9s import dataset as qm9s
from evalkit.datasets.qm9s.scoring import SIMILARITIES, canonical, extract_smiles, grade, select_solver


@pytest.mark.parametrize(("text", "smiles"), [
    (None, None),
    ("  ", None),
    ("<think>unstated</think>\n CCO ", "CCO"),
    ("<answer>N</answer></think><answer>\n COC \n</answer><answer>CCO</answer>", "COC"),
    ("<answer> </answer> CCO", None),
    ("```smiles\nCCO\n```", "```smiles\nCCO\n```"),
])
def test_extract_smiles(text: str | None, smiles: str | None) -> None:
    assert extract_smiles(text) == smiles


def write_references(path: Path) -> list[qm9s.Reference]:
    refs = [qm9s.Reference("allspectra-000081", "CCO"), qm9s.Reference("allspectra-000047", "CCC")]
    path.write_text("".join(json.dumps(
        {"eval_id": ref.eval_id, "task_type": "allspectra", "reference": {"row": int(ref.eval_id[-6:]),
                                                                        "smiles": ref.smiles}}
    ) + "\n" for ref in refs))
    return refs


def test_reference_protocol(tmp_path: Path) -> None:
    dataset = DATASETS["qm9s-allspectra"]
    assert isinstance(dataset, Qm9sAllSpectra)
    assert dataset.protocol == "diffspectra-compute-metrics-v1"
    path = tmp_path / "refs.jsonl"
    refs = write_references(path)
    assert qm9s.load_allspectra(path, verify=False) == refs
    assert qm9s.references_digest(refs) == qm9s.references_digest(refs[::-1])
    with pytest.raises(ValueError, match="not the frozen QM9S test set"):
        dataset.load(path)
    path.write_text(path.read_text() * 2)
    with pytest.raises(ValueError, match="duplicate evaluation IDs"):
        qm9s.load_allspectra(path, verify=False)


def test_import_does_not_load_chemistry() -> None:
    code = (
        "import sys; from evalkit.datasets import DATASETS; "
        "assert 'qm9s-allspectra' in DATASETS; "
        "assert not {'rdkit', 'myopic_mces', 'pulp'}.intersection(sys.modules)"
    )
    subprocess.run([sys.executable, "-c", code], check=True, capture_output=True)


def test_canonicalization() -> None:
    pytest.importorskip("rdkit")
    assert canonical("CC(=O)C")[1] == canonical("CC(O)=C")[1] == "CC(C)=O"
    assert canonical("OC(C)F")[1] == canonical("FC(C)O")[1]
    assert canonical("C.O") == canonical("not a molecule") == (None, None)


@pytest.fixture
def solver() -> str:
    pytest.importorskip("rdkit")
    pytest.importorskip("pulp")
    pytest.importorskip("myopic_mces")
    return select_solver()


def test_similarity_and_mces(solver: str) -> None:
    exact = grade("CCO", "<answer>OCC</answer>", solver=solver)
    assert exact["valid"] and exact["exact"]
    assert exact["predicted"] == exact["true"] == "CCO"
    assert exact["mces"] == 0
    assert exact["tanimoto_morgan"] == exact["cosine_morgan"] == exact["tanimoto_maccs"] == exact["fgsim"] == 1
    related = grade("CCO", "CC", solver=solver)
    assert related["valid"] and not related["exact"] and related["mces"] == 1
    invalid = grade("CCO", "C.O", solver=solver)
    assert not invalid["valid"] and not invalid["exact"] and invalid["mces"] == 2
    assert all(invalid[name] == 0 for name in SIMILARITIES)


def test_scoring_status_and_parallel_cli(
    solver: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str],
) -> None:
    references = tmp_path / "refs.jsonl"
    refs = write_references(references)
    monkeypatch.setattr(qm9s, "EVAL_ROWS", len(refs))
    monkeypatch.setattr(qm9s, "REFERENCES_SHA256", qm9s.references_digest(refs))
    responses = tmp_path / "responses.jsonl"
    responses.write_text(json.dumps({"eval_id": refs[0].eval_id, "status": "truncated", "content": "CCO"}) + "\n")
    out = tmp_path / "score"
    main(["score", "--dataset", "qm9s-allspectra", "--references", str(references), "--responses", str(responses),
          "--out-dir", str(out), "--workers", "2"])
    summary = json.loads(capsys.readouterr().out)
    assert summary["statuses"] == {"truncated": 1, "missing": 1}
    assert not summary["complete"]
    assert summary["overall"]["n"] == 2 and summary["overall"]["parsed"] == summary["overall"]["acc@1"] == 0
    assert summary["overall"]["mces"] == 2 and summary["overall"]["mces_parsed_only"] is None
    scored = [json.loads(line) for line in (out / "scores.jsonl").read_text().splitlines()]
    assert [row["eval_id"] for row in scored] == [ref.eval_id for ref in refs]
    assert all(row["smiles"] is None for row in scored)
