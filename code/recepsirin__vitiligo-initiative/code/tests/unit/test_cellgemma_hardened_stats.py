"""Unit tests for vitiligo.cellgemma.hardened_stats."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import pytest

from vitiligo.cellgemma.hardened_stats import (
    bootstrap_sd_ratio,
    build_cellgemma_hardened_stats,
    compute_hardened_separation,
    fisher_z_ci,
)

ROOT = Path(__file__).resolve().parent.parent.parent


def test_exact_permutation_floor_and_perfect_separation() -> None:
    """Exhaustive permutation floor equals 1 / C(n1 + n2, n1) for small n."""
    res = compute_hardened_separation(
        [1.03, 1.04, 1.26, 0.88],
        [0.16, 0.09, 0.27],
        lower_is_better=False,
        seed=42,
        n_boot=1000,
    )
    assert res["exact_perm_mode"] == "exhaustive"
    assert res["n_permutations_possible"] == math.comb(7, 4) == 35
    assert abs(res["exact_perm_floor_one_sided"] - 1.0 / 35.0) < 1e-6
    assert abs(res["exact_perm_p_auroc_one_sided"] - 1.0 / 35.0) < 1e-6
    assert res["auroc"] == 1.0
    assert res["rank_biserial_r"] == 1.0
    assert res["hedges_g"] > 4.0
    assert res["non_overlap_gap_oriented"] > 0.6


def test_fisher_z_ci_bounds_and_sd_ratio() -> None:
    """Fisher-z CI brackets correlation and SD ratio reflects wider dispersion."""
    lo, hi = fisher_z_ci(0.751, 84)
    assert 0.60 < lo < 0.751 < hi < 0.86

    comp = bootstrap_sd_ratio(
        [0.52, 0.95, 1.03, 1.22, 1.44],
        [0.54, 0.67, 0.70, 0.72, 0.90],
        seed=42,
        n_boot=1000,
    )
    assert comp["sd_ratio_a_over_b"] > 2.0
    assert comp["sd_ratio_ci95"][0] > 0.0


def _assert_hardened_stats_payload(payload: dict[str, Any]) -> None:
    encoded = json.dumps(payload, allow_nan=False)
    assert len(encoded) > 5000
    assert len(payload["transfer_matrix_8_decoders"]) == 8
    assert len(payload["track3a_small_molecule_vs_ceiling"]) == 12

    cyt = payload["cytokine_calibration_hardened"]
    assert cyt["parse_prereg_4v3_ifn_jak"]["auroc"] == 1.0
    assert cyt["dong_prereg_4v3_ifn_jak"]["auroc"] == 1.0
    assert cyt["pooled_parse_dong_zscore_8v6_ifn_jak"]["auroc"] == 1.0
    assert cyt["pooled_parse_dong_zscore_8v6_ifn_jak"]["n_permutations_possible"] == 3003
    assert cyt["pooled_parse_dong_zscore_8v6_ifn_jak"]["exact_perm_p_auroc_one_sided"] < 0.0005
    assert cyt["expanded_parse_10_drivers_vs_6_controls_ifn_jak"]["auroc"] == 1.0
    assert cyt["expanded_parse_10_drivers_vs_6_controls_ifn_jak"]["n_permutations_possible"] == 8008
    assert payload["immunome_atlas_hardened"]["track4a_balanced_only"]["pearson_r"] == 0.8087


def test_committed_cellgemma_hardened_stats_json_integrity() -> None:
    """Committed hardened-stats artifact is finite and matches all 8-decoder invariants."""
    committed = ROOT / "docs" / "cellgemma-hardened-stats.json"
    assert committed.is_file()
    payload = json.loads(committed.read_text(encoding="utf-8"))
    _assert_hardened_stats_payload(payload)


def test_build_cellgemma_hardened_stats_from_local_exports() -> None:
    """Full rebuild from gitignored exports/ reproduces hardened statistics cleanly."""
    required = [
        ROOT / "exports" / "cellgemma_gate1_benchmark.json",
        ROOT / "exports" / "cellgemma_immune_benchmark.json",
        ROOT / "exports" / "cellgemma_cure_pathway_screen.json",
        ROOT / "exports" / "cellgemma_robustness_validation.json",
        ROOT / "exports" / "cellgemma_multidecoder_benchmark.json",
        ROOT / "exports" / "cellgemma_immunome_atlas.json",
    ]
    if not all(p.is_file() for p in required):
        pytest.skip("local CellGemma exports/ not present in lightweight CI environment")

    payload = build_cellgemma_hardened_stats(root=ROOT)
    _assert_hardened_stats_payload(payload)
