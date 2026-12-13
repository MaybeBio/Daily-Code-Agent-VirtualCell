"""FastAPI integration and guardrail tests for scBridge-FM Web Workbench & CLI."""

from __future__ import annotations

import subprocess
import sys

import pytest
from fastapi.testclient import TestClient

from app.server import MAX_UPLOAD_BYTES, app

client = TestClient(app)


def test_index_and_status_endpoints() -> None:
    r_idx = client.get("/")
    assert r_idx.status_code == 200
    assert "scBridge-FM" in r_idx.text
    assert "no-store" in r_idx.headers.get("cache-control", "")

    r_st = client.get("/api/status")
    assert r_st.status_code == 200
    data = r_st.json()
    assert "hardware" in data
    assert data["hardware"]["device"] in {"cuda", "mps", "cpu"}
    assert data["hardware"]["recommended_tier"] in {"light", "base", "large"}
    assert "datasets" in data
    assert len(data["datasets"]) == 3


def test_summary_and_figures_endpoint() -> None:
    r_sum = client.get("/api/summary")
    assert r_sum.status_code == 200
    body = r_sum.json()
    assert "summary" in body
    assert "figures" in body
    assert len(body["figures"]) >= 7

    # Missing figure returns 404 safely
    r_404 = client.get("/figures/nonexistent_plot.png")
    assert r_404.status_code == 404


@pytest.mark.parametrize(
    ("tissue", "genes", "expected_substr"),
    [
        ("Human Pancreas", ["GHRL", "MBOAT4", "PHGR1", "ACSL1"], "epsilon"),
        ("Human Immune", ["LILRA4", "IL3RA", "CLEC4C", "IRF7", "IRF8"], "pdc"),
        ("Human Brain / CNS", ["MBP", "PLP1", "MOG", "MOBP", "MAG"], "oligodendrocyte"),
        ("Human Lung", ["SFTPC", "SFTPB", "SFTPA1", "NAPSA", "ABCA3"], "type 2"),
    ],
)
def test_gptcelltype_offline_kb_across_tissues(
    tissue: str, genes: list[str], expected_substr: str
) -> None:
    r = client.post(
        "/api/gptcelltype",
        json={"genes": genes, "tissue": tissue, "model": "offline_kb"},
    )
    assert r.status_code == 200
    res = r.json()
    assert res["mode"] == "offline_kb"
    assert res["latency_sec"] == 0.0
    assert expected_substr in res["predicted_cell_type"].lower()
    assert len(res["biological_rationale"]) > 10


def test_gptcelltype_rejects_empty_genes() -> None:
    r = client.post("/api/gptcelltype", json={"genes": [" ", ""], "tissue": "Human Pancreas", "model": "offline_kb"})
    assert r.status_code == 400


def test_annotate_upload_validation_and_size_guard(monkeypatch: pytest.MonkeyPatch) -> None:
    # Non-.h5ad extension rejected with 400
    r_bad = client.post(
        "/api/annotate",
        data={"dataset": "hpancreas"},
        files={"file": ("bad.txt", b"not an h5ad", "text/plain")},
    )
    assert r_bad.status_code == 400

    # Oversized .h5ad rejected with 413
    import app.server as srv

    monkeypatch.setattr(srv, "MAX_UPLOAD_BYTES", 16)
    assert MAX_UPLOAD_BYTES >= 100 * 1024 * 1024
    r_big = client.post(
        "/api/annotate",
        data={"dataset": "hpancreas"},
        files={"file": ("huge.h5ad", b"0" * 32, "application/octet-stream")},
    )
    assert r_big.status_code == 413


def test_attribute_and_perturb_across_atlases() -> None:
    # Skip gracefully only if checkpoints have not been downloaded yet
    st = client.get("/api/status").json()
    ckpts = {c["name"] for c in st["checkpoints"]}
    if not {"scbridge_hpancreas_base", "scbridge_myeloid_base", "scbridge_ms_base"}.issubset(ckpts):
        pytest.skip("Release checkpoints not present locally")

    for ds, ct, ko_genes in [
        ("hpancreas", "beta", ["IAPP", "HADH"]),
        ("myeloid", "Macro_C1QC", ["C1QA", "C1QB"]),
        ("ms", "oligodendrocyte A", ["MBP", "PLP1"]),
    ]:
        r_attr = client.post("/api/attribute", json={"dataset": ds, "cell_type": ct, "top_k": 10})
        assert r_attr.status_code == 200, r_attr.text
        d_attr = r_attr.json()
        assert d_attr["marker_validation"]["hit_count"] >= 2

        r_ko = client.post(
            "/api/perturb",
            json={"dataset": ds, "cell_type": ct, "genes": ko_genes, "use_llm": False},
        )
        assert r_ko.status_code == 200, r_ko.text
        d_ko = r_ko.json()
        assert d_ko["mean_latent_shift"] > 0.0
        assert len(d_ko["top_affected_genes"]) > 0

    # Unknown cell type must return HTTP 400
    r_err = client.post("/api/attribute", json={"dataset": "ms", "cell_type": "beta", "top_k": 10})
    assert r_err.status_code == 400


def test_cli_status_and_gptcelltype_smoke() -> None:
    p1 = subprocess.run(
        [sys.executable, "-m", "scbridge_fm.cli", "status"],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "hardware" in p1.stdout

    p2 = subprocess.run(
        [
            sys.executable,
            "-m",
            "scbridge_fm.cli",
            "gptcelltype",
            "--genes",
            "GHRL",
            "MBOAT4",
            "PHGR1",
            "--tissue",
            "Human Pancreas",
            "--model",
            "offline_kb",
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "epsilon" in p2.stdout.lower()
