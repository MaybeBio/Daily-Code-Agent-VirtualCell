"""Unit tests for the unified RELAY open-source inference engine and CLI."""

from __future__ import annotations

import json
import os
from pathlib import Path
import shutil

import pytest

from relay import RelayEngine, verify_manifest
from relay.cli import main as cli_main


def _env_path(var: str) -> Path | None:
    value = os.environ.get(var)
    return Path(value) if value else None


@pytest.mark.parametrize(
    ("env_var", "expected_version", "expected_cell"),
    [
        ("RELAY_PERTURBQA_MODEL", "relay-perturbqa-samecell-v1", "k562"),
        ("RELAY_GENETAK_MODEL", "relay-genetak-compounds-v1", "c32"),
    ],
)
def test_checkpoint_contracts(tmp_path: Path, env_var: str, expected_version: str, expected_cell: str) -> None:
    model_root = _env_path(env_var)
    if model_root is None or not model_root.is_dir():
        pytest.skip(f"{env_var} is not set")

    manifest = verify_manifest(model_root)
    assert manifest["model_version"] == expected_version
    assert manifest["reference_stripped"] is True
    assert not (model_root / "reference").exists()

    engine = RelayEngine(model_root, verify_sha256=True, threads=4)
    cell_model = engine.cells[expected_cell]
    known_symbols = json.loads((model_root / "knowledge_symbols.json").read_text(encoding="utf-8"))
    p0, p1 = known_symbols[0], known_symbols[1]
    g0, g1 = cell_model.genes[0], cell_model.genes[1]

    # Order & duplicate preservation
    rows, warnings = engine.predict(expected_cell, [(p0, g0), (p1, g1), (p0, g0)])
    assert len(rows) == 3
    assert rows[0]["de_score"] == rows[2]["de_score"]
    assert rows[0]["dir_score"] == rows[2]["dir_score"]
    assert rows[0]["label"] in ("non_de", "down", "up")

    # Unknown gene rejected
    with pytest.raises(ValueError, match="outside this cell's frozen axis"):
        engine.predict(expected_cell, [(p0, "NONEXISTENT_GENE_XYZ_999")])

    # Zero-knowledge fallback triggers explicit warning
    rows_fb, warns_fb = engine.predict(expected_cell, [("__UNKNOWN_PERT_999__", g0)])
    assert len(rows_fb) == 1
    assert any(w.startswith("zero_knowledge_fallback:") for w in warns_fb)

    # CLI smoke test (JSON -> CSV)
    in_json = tmp_path / "req.json"
    out_csv = tmp_path / "out.csv"
    in_json.write_text(json.dumps({"perturbation": p0, "genes": [g0, g1]}), encoding="utf-8")
    rc = cli_main(
        [
            "predict",
            "--model-root",
            str(model_root),
            "--cell",
            expected_cell,
            "--input",
            str(in_json),
            "--output",
            str(out_csv),
            "--threads",
            "4",
        ]
    )
    assert rc == 0
    lines = out_csv.read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 3  # header + 2 rows

    # Manifest tamper detection on isolated lightweight copy
    tampered = tmp_path / "tampered"
    shutil.copytree(model_root, tampered, symlinks=True)
    ks_path = tampered / "knowledge_symbols.json"
    ks_path.write_text(ks_path.read_text(encoding="utf-8") + " ", encoding="utf-8")
    with pytest.raises(ValueError, match="integrity failure"):
        verify_manifest(tampered)
