"""Offline unit tests for Work Package 1 (baseline transcriptome & Source: rank-shift audit)."""

from __future__ import annotations

import numpy as np
import pytest

from cellgemma_audit import baseline


def test_normalize_log1p_cp10k_basic_and_zero_row():
    counts = np.array([[100.0, 300.0, 600.0], [0.0, 0.0, 0.0]])
    norm = baseline.normalize_log1p_cp10k(counts)
    assert norm.dtype == np.float32
    np.testing.assert_allclose(norm[0], np.log1p([1000.0, 3000.0, 6000.0]), rtol=1e-5)
    np.testing.assert_array_equal(norm[1], np.zeros(3, dtype=np.float32))


def test_subset_genes_case_insensitive_and_deduplicates():
    mat = np.array([[1.0, 2.0, 3.0, 4.0]])
    sub, kept = baseline.subset_genes(mat, ["ifng", "GAPDH", "IFNG", "MALAT1"], {"IFNG", "MALAT1"})
    assert kept == ["IFNG", "MALAT1"]
    np.testing.assert_array_equal(sub, np.array([[1.0, 4.0]]))


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        ("CD14+ Monocytes", "CD14_Mono"),
        ("classical monocyte", "CD14_Mono"),
        ("CD16 Mono", "CD16_Mono"),
        ("CD4-positive, alpha-beta T cell", "CD4_T"),
        ("CD8+ TEM", "CD8_T"),
        ("natural killer cell", "NK"),
        ("NK", "NK"),
        ("naive B cell", "B"),
        ("pDC", "DC"),
        ("Platelet", None),
    ],
)
def test_canonical_cell_type(raw, expected):
    assert baseline.canonical_cell_type(raw) == expected


def test_top_k_jaccard_and_kendall_tau():
    a = ["G1", "G2", "G3", "G4"]
    b = ["G1", "G2", "G3", "G4"]
    assert baseline.top_k_jaccard(a, b, k=4) == pytest.approx(1.0)
    tau, _, n = baseline.top_k_kendall_tau(a, b, k=4)
    assert tau == pytest.approx(1.0)
    assert n == 4

    rev = ["G4", "G3", "G2", "G1"]
    tau_rev, _, n_rev = baseline.top_k_kendall_tau(a, rev, k=4)
    assert tau_rev == pytest.approx(-1.0)
    assert n_rev == 4

    disjoint = ["X1", "X2"]
    assert baseline.top_k_jaccard(a, disjoint, k=4) == pytest.approx(0.0)
    tau_d, _, n_d = baseline.top_k_kendall_tau(a, disjoint, k=4)
    assert np.isnan(tau_d) and n_d == 0


def test_hallmark_pathway_scores_detects_shift():
    rng = np.random.default_rng(42)
    genes = [f"G{i}" for i in range(20)]
    wes = rng.normal(loc=1.0, scale=0.1, size=(25, 20))
    afr = rng.normal(loc=1.0, scale=0.1, size=(25, 20))
    # Elevate the first 5 genes (interferon pathway) in African donors.
    afr[:, :5] += 1.5

    gene_sets = {
        "HALLMARK_INTERFERON_GAMMA_RESPONSE": {"G0", "G1", "G2", "G3", "G4"},
        "HALLMARK_NULL_TEST": {"G10", "G11", "G12", "G13", "G14"},
    }
    rows = baseline.hallmark_pathway_scores(afr, wes, genes, gene_sets, n_bootstrap=1000, seed=42)
    by_name = {r["pathway"]: r for r in rows}

    ifng = by_name["HALLMARK_INTERFERON_GAMMA_RESPONSE"]
    assert ifng["preregistered"] is True
    assert ifng["diff_african_minus_western"] > 1.0
    assert ifng["crosses_zero"] is False
    assert ifng["p_holm"] < 0.01

    null = by_name["HALLMARK_NULL_TEST"]
    assert null["preregistered"] is False
    assert abs(null["diff_african_minus_western"]) < 0.2


def test_donor_rank_overlap_returns_valid_intervals():
    rng = np.random.default_rng(7)
    genes = [f"G{i}" for i in range(50)]
    base = np.linspace(5.0, 0.1, 50)
    wes = np.clip(base + rng.normal(0, 0.05, size=(25, 50)), 0, None)
    afr = np.clip(base + rng.normal(0, 0.05, size=(25, 50)), 0, None)

    res = baseline.donor_rank_overlap(afr, wes, genes, k=20, n_bootstrap=500, seed=7)
    assert 0.8 <= res["consensus_jaccard"] <= 1.0
    assert res["donor_jaccard_ci_low"] <= res["donor_jaccard_mean"] <= res["donor_jaccard_ci_high"]
    assert res["n_donors_african"] == 25 and res["n_donors_western"] == 25
