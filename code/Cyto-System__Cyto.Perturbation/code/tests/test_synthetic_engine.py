"""Self-contained unit tests for RelayEngine, CLI, and security contracts (no external weights)."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import shutil

import numpy as np
from scipy import sparse
import pytest
import torch

from relay import RelayEngine, SharedHead, file_sha256, verify_manifest
from relay.cli import main as cli_main


def _build_synthetic_checkpoint(
    root: Path,
    *,
    model_version: str,
    perturbation_kind: str,
    has_effect_increment: bool,
    cell: str,
    symbols: list[str],
    dual_dtype: str = "float32",
) -> Path:
    cell_dir = root / cell
    cell_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(17)
    genes = [f"G{i}" for i in range(24)]
    dtype = np.float32 if dual_dtype == "float32" else np.float64

    (root / "knowledge_symbols.json").write_text(json.dumps(symbols), encoding="utf-8")
    metadata = {
        "cell": cell,
        "genes": genes,
        "train_perturbations": symbols,
        "ridge_alpha": 1.0,
        "coefficient": 0.25 if has_effect_increment else 0.0,
        "thresholds": {"de": 0.05, "dir": 0.0},
    }
    (cell_dir / "metadata.json").write_text(json.dumps(metadata), encoding="utf-8")

    n_sym = len(symbols)
    support = sparse.eye(n_sym, format="csr", dtype=np.float64)
    sparse.save_npz(cell_dir / "support_features.npz", support)
    sparse.save_npz(cell_dir / "knowledge_features.npz", support)

    np.save(cell_dir / "signed_dual.npy", rng.normal(0, 0.08, (n_sym, len(genes))).astype(dtype))
    np.save(cell_dir / "magnitude_dual.npy", rng.normal(0, 0.05, (n_sym, len(genes))).astype(dtype))
    stats = {
        "signed_mean": np.full(len(genes), 0.1, dtype=np.float32),
        "magnitude_mean": np.full(len(genes), 0.2, dtype=np.float32),
    }
    if has_effect_increment:
        np.save(cell_dir / "effect_dual.npy", rng.normal(0, 0.04, (n_sym, len(genes))).astype(dtype))
        stats["effect_mean"] = np.ones(len(genes), dtype=np.float64)
        stats["increment_mean"] = np.ones(len(genes), dtype=np.float64)
        stats["increment_scale"] = np.ones(len(genes), dtype=np.float64)
    np.savez_compressed(cell_dir / "statistics.npz", **stats)

    np.savez_compressed(
        cell_dir / "embedding.npz",
        signed_scale=np.ones(len(genes), dtype=np.float32),
        magnitude_scale=np.ones(len(genes), dtype=np.float32),
        pca_components=rng.normal(0, 0.1, (32, len(genes) * 2)).astype(np.float32),
        pca_mean=np.zeros(len(genes) * 2, dtype=np.float32),
        pca_singular_values=np.ones(32, dtype=np.float32),
    )

    for seed in (17, 23, 31):
        torch.manual_seed(seed)
        head = SharedHead()
        torch.save(
            {
                "seed": seed,
                "input_width": 66,
                "state_dict": head.state_dict(),
                "mean": torch.zeros(66),
                "scale": torch.ones(66),
            },
            cell_dir / f"head_seed{seed}.pt",
        )

    files = {
        p.relative_to(root).as_posix(): {"bytes": p.stat().st_size, "sha256": file_sha256(p)}
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }
    manifest = {
        "schema_version": 2,
        "model_version": model_version,
        "perturbation_kind": perturbation_kind,
        "has_effect_increment": has_effect_increment,
        "dual_dtype": dual_dtype,
        "dir_readout": "analytic_anchor",
        "cells": {cell: {"genes": len(genes)}},
        "reference_stripped": True,
        "files": files,
    }
    (root / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    return root


@pytest.mark.parametrize(
    ("model_version", "kind", "has_effect", "cell", "symbols"),
    [
        ("relay-perturbqa-samecell-v1", "gene", True, "k562", ["TP53", "MYC", "BCR/ABL"]),
        ("relay-genetak-compounds-v1", "compound", False, "c32", ["AFATINIB", "5-FLUOROURACIL", "DRUG (A)"]),
    ],
)
def test_engine_and_cli_contracts(
    tmp_path: Path,
    model_version: str,
    kind: str,
    has_effect: bool,
    cell: str,
    symbols: list[str],
) -> None:
    ckpt = _build_synthetic_checkpoint(
        tmp_path / "ckpt",
        model_version=model_version,
        perturbation_kind=kind,
        has_effect_increment=has_effect,
        cell=cell,
        symbols=symbols,
    )

    # 1. Manifest verification & engine loading
    manifest = verify_manifest(ckpt)
    assert manifest["model_version"] == model_version
    engine = RelayEngine.from_pretrained(str(ckpt), verify_sha256=True, threads=2)
    assert engine.available_cells() == [cell]

    # 2. Pair prediction: order, duplicate invariance, analytic DIR identity
    p0, p1 = symbols[0], symbols[2]
    rows, warns = engine.predict(cell, [(p0, "G0"), (p1, "G1"), (p0, "G0")])
    assert len(rows) == 3
    assert warns == []
    assert rows[0]["de_score"] == rows[2]["de_score"]
    assert rows[0]["dir_score"] == rows[2]["dir_score"]
    assert rows[0]["label"] in ("non_de", "down", "up")

    model = engine.cells[cell]
    expected_dir0 = float(np.tanh(np.float32(model.signed_dual[0, 0]) + np.float32(0.1)))
    assert abs(rows[0]["dir_score"] - expected_dir0) < 1e-6

    # 3. Continuous profile prediction (r_hat = mu + d_hat)
    prof = engine.predict_profiles(cell, [p0, "__UNANNOTATED__"])
    assert prof["signed_profile"].shape == (2, 24)
    assert prof["fallback"] == ["__UNANNOTATED__"]
    np.testing.assert_allclose(prof["signed_profile"][1], np.full(24, 0.1, dtype=np.float32), atol=1e-6)

    # 4. Zero-knowledge fallback warning & unknown readout gene rejection
    fb_rows, fb_warns = engine.predict(cell, [("__NOVEL_PERT__", "G0")])
    assert fb_warns == ["zero_knowledge_fallback:__NOVEL_PERT__"]
    assert abs(fb_rows[0]["dir_score"] - float(np.tanh(np.float32(0.1)))) < 1e-6

    with pytest.raises(ValueError, match="frozen axis"):
        engine.predict(cell, [(p0, "UNKNOWN_GENE_999")])

    # 5. CLI: verify-manifest, predict (JSON -> CSV), evaluate
    assert cli_main(["verify-manifest", "--model-root", str(ckpt)]) == 0

    in_csv = tmp_path / "pairs.csv"
    out_csv = tmp_path / "preds.csv"
    gold_csv = tmp_path / "gold.csv"
    eval_json = tmp_path / "eval.json"

    with in_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pert", "gene"])
        for sym in symbols:
            for g in ("G0", "G1", "G2"):
                w.writerow([sym, g])

    assert cli_main(
        [
            "predict",
            "--model-root",
            str(ckpt),
            "--cell",
            cell,
            "--input",
            str(in_csv),
            "--output",
            str(out_csv),
            "--threads",
            "2",
        ]
    ) == 0

    # Write synthetic mixed-label gold CSV & test `relay evaluate`
    with gold_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pert", "gene", "label"])
        for i, sym in enumerate(symbols):
            for j, g in enumerate(("G0", "G1", "G2")):
                w.writerow([sym, g, (i + j) % 2])

    assert cli_main(
        [
            "evaluate",
            "--gold",
            str(gold_csv),
            "--pred",
            str(out_csv),
            "--train",
            str(gold_csv),
            "--task",
            "de",
            "--bootstrap",
            "50",
            "--output",
            str(eval_json),
        ]
    ) == 0
    payload = json.loads(eval_json.read_text(encoding="utf-8"))
    assert "metrics" in payload and "gene_prior_metrics" in payload
    assert payload["gene_prior_metrics"]["wg_bacc"] == pytest.approx(0.5)

    # 6. Tamper detection & path-escape rejection
    tampered = tmp_path / "tampered"
    shutil.copytree(ckpt, tampered)
    meta_path = tampered / cell / "metadata.json"
    meta_path.write_text(meta_path.read_text(encoding="utf-8") + " ", encoding="utf-8")
    with pytest.raises(ValueError, match="integrity failure"):
        verify_manifest(tampered)

    escaped = tmp_path / "escaped"
    shutil.copytree(ckpt, escaped)
    m_path = escaped / "manifest.json"
    m_data = json.loads(m_path.read_text(encoding="utf-8"))
    m_data["files"]["../../etc/passwd"] = {"bytes": 0, "sha256": "0" * 64}
    m_path.write_text(json.dumps(m_data), encoding="utf-8")
    with pytest.raises(ValueError, match="missing or outside root"):
        verify_manifest(escaped)
