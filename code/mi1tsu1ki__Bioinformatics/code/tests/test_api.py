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
    r_ko = client.post("/api/perturb", json={"dataset": "hpancreas", "cell_type": "beta", "genes": [" ", ""]})
    assert r_ko.status_code == 400
    assert client.post("/api/attribute", json={"dataset": "hpancreas", "cell_type": "beta", "top_k": 0}).status_code == 400
    assert client.post("/api/attribute", json={"dataset": "hpancreas", "cell_type": "beta", "top_k": -5}).status_code == 400


def test_annotate_upload_validation_and_size_guard(monkeypatch: pytest.MonkeyPatch, tmp_path) -> None:
    import anndata as ad
    import numpy as np

    # Non-.h5ad extension rejected with 400
    r_bad = client.post(
        "/api/annotate",
        data={"dataset": "hpancreas"},
        files={"file": ("bad.txt", b"not an h5ad", "text/plain")},
    )
    assert r_bad.status_code == 400

    # Corrupted non-HDF5 .h5ad rejected cleanly with 400
    r_corrupt = client.post(
        "/api/annotate",
        data={"dataset": "hpancreas"},
        files={"file": ("corrupt.h5ad", b"not_a_valid_hdf5", "application/octet-stream")},
    )
    assert r_corrupt.status_code == 400

    # Invalid dataset returns 404 consistently across all endpoints
    for ep, kw in [
        ("/api/annotate", {"data": {"dataset": "nonexistent_ds"}}),
        ("/api/attribute", {"json": {"dataset": "nonexistent_ds", "cell_type": "beta"}}),
        ("/api/perturb", {"json": {"dataset": "nonexistent_ds", "cell_type": "beta", "genes": ["IAPP"]}}),
    ]:
        assert client.post(ep, **kw).status_code == 404

    st = client.get("/api/status").json()
    ckpts = {c["name"] for c in st["checkpoints"]}
    if any(c.startswith("scbridge_hpancreas_") for c in ckpts):
        # 0-cell .h5ad rejected with 400
        a_empty = ad.AnnData(X=np.zeros((0, 5), dtype=np.float32))
        a_empty.var_names = ["HADH", "KRT19", "SPP1", "COL1A1", "COL1A2"]
        p_empty = tmp_path / "empty.h5ad"
        a_empty.write_h5ad(p_empty)
        r_empty = client.post(
            "/api/annotate",
            data={"dataset": "hpancreas"},
            files={"file": ("empty.h5ad", p_empty.read_bytes(), "application/octet-stream")},
        )
        assert r_empty.status_code == 400

        # 0-gene-overlap .h5ad rejected with 400
        a_zero = ad.AnnData(X=np.ones((12, 5), dtype=np.float32))
        a_zero.var_names = [f"FAKEGENE_{i}" for i in range(5)]
        p_zero = tmp_path / "zero.h5ad"
        a_zero.write_h5ad(p_zero)
        r_zero = client.post(
            "/api/annotate",
            data={"dataset": "hpancreas"},
            files={"file": ("zero.h5ad", p_zero.read_bytes(), "application/octet-stream")},
        )
        assert r_zero.status_code == 400

        # In-vocab NaN values sanitized safely -> HTTP 200
        x_nan = np.ones((12, 5), dtype=np.float32)
        x_nan[0, 0] = np.nan
        a_nan = ad.AnnData(X=x_nan)
        a_nan.var_names = ["HADH", "KRT19", "SPP1", "COL1A1", "COL1A2"]
        p_nan = tmp_path / "nan.h5ad"
        a_nan.write_h5ad(p_nan)
        r_nan = client.post(
            "/api/annotate",
            data={"dataset": "hpancreas"},
            files={"file": ("nan.h5ad", p_nan.read_bytes(), "application/octet-stream")},
        )
        assert r_nan.status_code == 200

        # X=None with no layers/raw rejected cleanly with HTTP 400
        import pandas as pd

        a_xnone = ad.AnnData(
            obs=pd.DataFrame(index=["c1", "c2"]),
            var=pd.DataFrame(index=["HADH", "KRT19"]),
        )
        p_xnone = tmp_path / "xnone.h5ad"
        a_xnone.write_h5ad(p_xnone)
        r_xnone = client.post(
            "/api/annotate",
            data={"dataset": "hpancreas"},
            files={"file": ("xnone.h5ad", p_xnone.read_bytes(), "application/octet-stream")},
        )
        assert r_xnone.status_code == 400

        # 10x-style X=None + layers['counts'] + Ensembl var_names + var['gene_symbols'] + Categorical NaN obs
        a_10x = ad.AnnData(
            X=None,
            obs=pd.DataFrame({"cell_type": pd.Categorical(["beta", None] * 6)}, index=[f"c{i}" for i in range(12)]),
            var=pd.DataFrame(
                {"gene_symbols": ["HADH", "KRT19", "SPP1", "COL1A1", "COL1A2"]},
                index=[f"ENSG0000000000{i}" for i in range(5)],
            ),
        )
        a_10x.layers["counts"] = np.ones((12, 5), dtype=np.float32) * 50.0
        p_10x = tmp_path / "10x_cat_nan.h5ad"
        a_10x.write_h5ad(p_10x)
        r_10x = client.post(
            "/api/annotate",
            data={"dataset": "hpancreas"},
            files={"file": ("10x_cat_nan.h5ad", p_10x.read_bytes(), "application/octet-stream")},
        )
        assert r_10x.status_code == 200
        d_10x = r_10x.json()
        assert d_10x["matched_genes"] == 5
        true_lbls = d_10x["points"]["true_label"]
        assert "nan" not in [x.lower() for x in true_lbls]
        assert "unknown" in true_lbls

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
    import os
    from pathlib import Path

    env = dict(os.environ)
    src_dir = str(Path(__file__).resolve().parents[1] / "src")
    env["PYTHONPATH"] = f"{src_dir}{os.pathsep}{env['PYTHONPATH']}" if env.get("PYTHONPATH") else src_dir
    env.pop("PYTHONIOENCODING", None)
    env.pop("PYTHONUTF8", None)

    p1 = subprocess.run(
        [sys.executable, "-m", "scbridge_fm.cli", "status"],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=env,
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
        encoding="utf-8",
        env=env,
        check=True,
    )
    assert "epsilon" in p2.stdout.lower()
    assert "胰岛" in p2.stdout

    p3 = subprocess.run(
        [sys.executable, "-m", "scbridge_fm.cli", "perturb", "--help"],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=env,
        check=True,
    )
    assert "--model" in p3.stdout

    # Missing .h5ad exits cleanly with [ERROR] and no raw Traceback
    p_miss = subprocess.run(
        [sys.executable, "-m", "scbridge_fm.cli", "annotate", "--input", "nonexistent_missing_slice.h5ad"],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=env,
        check=False,
    )
    assert p_miss.returncode == 1
    assert "[ERROR]" in p_miss.stderr
    assert "Traceback" not in p_miss.stderr

    # Invalid --datasets key rejected by argparse choices
    dl_script = Path(__file__).resolve().parents[1] / "scripts" / "download_datasets.py"
    p_bad_ds = subprocess.run(
        [sys.executable, str(dl_script), "--datasets", "invalid_dataset_key"],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=env,
        check=False,
    )
    assert p_bad_ds.returncode != 0


def test_annotate_output_h5ad_preserves_all_cells_and_obs(tmp_path) -> None:
    from pathlib import Path
    import anndata as ad
    from scbridge_fm.pipeline import ScBridgePipeline

    st = client.get("/api/status").json()
    ckpts = {c["name"] for c in st["checkpoints"]}
    if "scbridge_hpancreas_base" not in ckpts:
        pytest.skip("scbridge_hpancreas_base checkpoint not present locally")

    src = Path("data/demo/hpancreas_demo.h5ad")
    out_file = tmp_path / "annotated_full.h5ad"
    res = ScBridgePipeline().annotate_h5ad(
        src,
        dataset="hpancreas",
        output_h5ad=out_file,
        max_cells=60,
    )
    assert out_file.exists()
    adata = ad.read_h5ad(out_file)
    assert adata.n_obs == 750
    assert "Celltype" in adata.obs.columns
    for col in ("scbridge_pred", "scbridge_confidence", "scbridge_novelty"):
        assert col in adata.obs.columns
    assert "X_scbridge" in adata.obsm
    assert adata.obsm["X_scbridge"].shape[0] == 750
    assert res["n_cells"] == 750
    assert len(res["points"]["umap_x"]) == 60


def test_deployable_checkpoints_and_no_cross_organ_fallback() -> None:
    from scbridge_fm.pipeline import ScBridgePipeline

    pipe = ScBridgePipeline()
    ckpts = pipe.available_checkpoints()
    for c in ckpts:
        assert c["name"].startswith("scbridge_")
        assert c["dataset"] in {"hpancreas", "myeloid", "ms"}
        assert c["tier"] in {"light", "base", "large"}
        assert "baseline_mlp" not in c["name"]
        assert "scratch" not in c["name"]
        assert "openset" not in c["name"]
        if c["name"] == "scbridge_hpancreas_light":
            assert c["size_mb"] == 6.72
    if len(ckpts) >= 5:
        assert len(ckpts) == 5

    with pytest.raises(FileNotFoundError):
        pipe.select_default_checkpoint("unknown_organ")


def test_light_tier_auto_upgrade_and_explicit_missing_warning(tmp_path) -> None:
    from pathlib import Path
    import anndata as ad
    import numpy as np
    from scbridge_fm.pipeline import ScBridgePipeline

    st = client.get("/api/status").json()
    ckpts = {c["name"] for c in st["checkpoints"]}
    if not {"scbridge_hpancreas_light", "scbridge_hpancreas_base"}.issubset(ckpts):
        pytest.skip("hpancreas light/base checkpoints not present locally")

    # Use a compact slice containing alpha & beta cells so CPU verification finishes quickly
    full_ad = ad.read_h5ad(Path("data/demo/hpancreas_demo.h5ad"))
    cts = full_ad.obs["Celltype"].astype(str).to_numpy()
    idx_a = np.where(cts == "alpha")[0][:6]
    idx_b = np.where(cts == "beta")[0][:6]
    mini_path = tmp_path / "mini_pancreas.h5ad"
    full_ad[np.concatenate([idx_a, idx_b])].copy().write_h5ad(mini_path)

    cpu_pipe = ScBridgePipeline(prefer_device="cpu")

    # Auto mode on CPU upgrades from light -> base when requested genes are absent from light vocab
    res_auto = cpu_pipe.perturb_genes(
        mini_path, cell_type="alpha", knockout_genes=["GCG", "TM4SF4"], dataset="hpancreas", tier=None
    )
    assert res_auto["loaded_tier"] == "base"
    assert res_auto["knocked_out_genes"] == ["GCG", "TM4SF4"]
    assert res_auto["missing_genes"] == []

    # Explicit light tier preserves user choice and explicitly reports missing genes
    res_light = cpu_pipe.perturb_genes(
        mini_path, cell_type="beta", knockout_genes=["IAPP", "HADH"], dataset="hpancreas", tier="light"
    )
    assert res_light["loaded_tier"] == "light"
    assert res_light["knocked_out_genes"] == ["HADH"]
    assert res_light["missing_genes"] == ["IAPP"]

    # Auto-mode attribution upgrades from light -> base on CPU to preserve canonical marker coverage
    attr_auto = cpu_pipe.attribute_cell_type(mini_path, cell_type="beta", dataset="hpancreas", tier=None)
    assert attr_auto["loaded_tier"] == "base"
    assert attr_auto["marker_validation"]["hit_count"] >= 2
    assert "IAPP" in [g["gene"] for g in attr_auto["top_genes"]]

    # Explicit light tier in attribution honors user choice
    attr_light = cpu_pipe.attribute_cell_type(mini_path, cell_type="beta", dataset="hpancreas", tier="light")
    assert attr_light["loaded_tier"] == "light"


def test_demo_slices_contain_rare_classes_and_zero_cell_guard() -> None:
    from pathlib import Path
    import anndata as ad

    st = client.get("/api/status").json()
    ds_map = {d["key"]: d for d in st["datasets"]}
    assert "available_tiers" in ds_map["hpancreas"]
    assert "demo_cell_type_counts" in ds_map["hpancreas"]

    h_demo = ad.read_h5ad(Path("data/demo/hpancreas_demo.h5ad"))
    assert h_demo.n_obs == 750
    h_cts = set(h_demo.obs["Celltype"].astype(str).unique())
    assert "epsilon" in h_cts and "mast" in h_cts

    m_demo = ad.read_h5ad(Path("data/demo/ms_demo.h5ad"))
    m_cts = set(m_demo.obs["celltype"].astype(str).unique())
    assert "oligodendrocyte C" in m_cts

    # Multi-platform / multi-donor batch resolution for Tab 1 visualization
    from scbridge_fm.data import load_normalized_h5ad

    _, _, _, pan_batches = load_normalized_h5ad(
        Path("data/demo/hpancreas_demo.h5ad"), prefer_multivalue_batch=True
    )
    assert set(pan_batches.tolist()) == {
        "Segerstolpe (Smart-seq2)",
        "Xin (Fluidigm C1)",
        "Lawlor (Fluidigm C1)",
    }
    _, _, _, ms_batches = load_normalized_h5ad(
        Path("data/demo/ms_demo.h5ad"), prefer_multivalue_batch=True
    )
    assert len(set(ms_batches.tolist())) >= 10

    # Zero-cell class guard: schwann has 0 true and 0 predicted cells in hpancreas_demo.h5ad under base tier
    ckpts = {c["name"] for c in st["checkpoints"]}
    if "scbridge_hpancreas_base" in ckpts:
        r_zero = client.post(
            "/api/perturb",
            json={"dataset": "hpancreas", "cell_type": "schwann", "genes": ["SOX10"], "tier": "base"},
        )
        assert r_zero.status_code == 400
