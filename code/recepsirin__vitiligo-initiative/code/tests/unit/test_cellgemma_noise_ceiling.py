"""Unit tests for the biological split-half noise-ceiling audit."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from vitiligo.cellgemma.noise_ceiling import (
    DEFAULT_AUDIT_JSON,
    DEFAULT_ROOT,
    compute_split_half_stats,
    load_or_build_noise_ceiling_audit,
    render_noise_ceiling_markdown,
    spearman_brown,
)


def test_spearman_brown_and_synthetic_signal_vs_noise() -> None:
    assert spearman_brown(0.5) == 2.0 / 3.0
    assert spearman_brown(0.0) is None
    assert spearman_brown(-0.2) is None

    rng = np.random.default_rng(42)
    truth = rng.normal(0.0, 2.0, size=500)
    clean_a = truth + rng.normal(0.0, 0.2, size=500)
    clean_b = truth + rng.normal(0.0, 0.2, size=500)
    clean_stats = compute_split_half_stats([clean_a], [clean_b])
    assert clean_stats["passes_015_gate"] is True
    assert clean_stats["median_pearson_r"] > 0.95
    assert clean_stats["spearman_brown_ceiling"] > 0.97

    null_a = rng.normal(0.0, 1.0, size=500)
    null_b = rng.normal(0.0, 1.0, size=500)
    null_stats = compute_split_half_stats([null_a], [null_b])
    assert abs(null_stats["median_pearson_r"]) < 0.15
    assert null_stats["passes_015_gate"] is False


def test_committed_noise_ceiling_audit_and_offline_fallback(tmp_path: Path) -> None:
    committed_path = DEFAULT_ROOT / DEFAULT_AUDIT_JSON
    assert committed_path.exists()
    committed = json.loads(committed_path.read_text(encoding="utf-8"))

    # Strict RFC-8259 JSON check (no NaN / Inf)
    encoded = json.dumps(committed, allow_nan=False)
    assert "NaN" not in encoded

    s = committed["summary"]
    # GSE272551 biological DEG ceiling is high (> 0.90 SB) while all 4 CellGemma decoders are < 10%
    assert s["gse272551_crisaborole_deg_ceiling_sb"] > 0.94
    assert s["gse272551_pf07038124_deg_ceiling_sb"] > 0.90
    assert s["gse272551_max_cellgemma_crisa_pct_ceiling"] < 10.0
    assert s["gse272551_max_cellgemma_pf_pct_ceiling"] < 5.0

    # Acute perturbations clear the 0.15 gate; vehicle null & unstimulated blood stay below it
    assert s["gse129921_ifng_expr_r_tot"] > 0.80
    assert s["gse234070_ifng_expr_r_tot"] > 0.80
    assert s["gse234070_jak1_sirna_expr_r_tot"] >= 0.15
    assert abs(s["gse234070_vehicle_null_r_tot"]) < 0.10
    assert s["gse203262_suction_blister_ls_nl_r_tot"] >= 0.15
    assert s["gse231794_unstim_blood_pbmc_r_tot"] < 0.0

    # Offline fallback when raw GEO tarballs are absent (CI mode)
    fake_docs = tmp_path / "docs"
    fake_docs.mkdir(parents=True)
    (fake_docs / "cellgemma-noise-ceiling-audit.json").write_text(
        committed_path.read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    loaded = load_or_build_noise_ceiling_audit(tmp_path)
    assert loaded["source_mode"] == "precomputed_json_fallback"
    assert loaded["summary"] == s

    md = render_noise_ceiling_markdown(loaded)
    assert "GSE272551" in md
    assert "GSE129921" in md
    assert "GSE234070" in md
    assert "GSE203262" in md
    assert "GSE231794" in md
    assert "+0.964" in md or "+0.959" in md
