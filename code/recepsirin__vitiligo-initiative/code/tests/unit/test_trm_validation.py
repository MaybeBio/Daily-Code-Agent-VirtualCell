"""Unit tests for pre-registered cross-cohort S_TRM validation."""

from __future__ import annotations

import numpy as np
import pytest

from vitiligo.models.trm_score import (
    CIRCULATING_EGRESS_GENES,
    HOUSEKEEPING_GENES,
    TRM_CORE_GENES,
)
from vitiligo.models.trm_validation import (
    COHORT_SPECS,
    MELANOCYTE_CONTROL_GENES,
    CohortSpec,
    classify_sample,
    evaluate_1mm_gene_feasibility,
    evaluate_contrast,
    extract_patient_id,
    normalize_expression_values,
    score_expression_cohort,
    stouffer_meta_analysis,
)
from vitiligo.sources.geo_expression import Expression


def test_normalize_expression_values_scales() -> None:
    counts = np.array([[100.0, 200.0], [900.0, 800.0]])
    cpm = normalize_expression_values(counts, "counts_cpm")
    assert np.allclose(cpm.sum(axis=0), [1_000_000.0, 1_000_000.0])
    assert np.isclose(cpm[0, 0], 100_000.0)

    logged = np.array([[0.0, 3.0], [1.0, 10.0]])
    lin = normalize_expression_values(logged, "log2_linearize")
    assert np.allclose(lin, [[1.0, 8.0], [2.0, 1024.0]])

    bg_sub = np.array([[-12.5, 0.0], [42.0, -0.1]])
    floored = normalize_expression_values(bg_sub, "linear_floor_zero")
    assert np.allclose(floored, [[0.0, 0.0], [42.0, 0.0]])


def test_gse311770_classification_handles_healthy_gezond_edge_case() -> None:
    spec = next(s for s in COHORT_SPECS if s.series == "GSE311770")
    assert classify_sample("23_Controle_15_gezond_G3", spec) == "healthy"
    assert classify_sample("10_controle_10_B2", spec) == "healthy"
    assert classify_sample("3_VP_002_01_lesioneel__C12", spec) == "lesional"
    assert classify_sample("4_VP_002_01_perilesioneel__D12", spec) == "perilesional"
    assert classify_sample("5_VP_002_01_gezond_E12", spec) == "unaffected"
    assert extract_patient_id("1_VP_008_01_X_lesioneel_huid_A1", spec) == "VP_008_01_X"
    assert extract_patient_id("1_VP_001_perilesioneel_huid_A12", spec) == "VP_001"


def test_score_expression_cohort_and_contrasts() -> None:
    genes = list(
        TRM_CORE_GENES + CIRCULATING_EGRESS_GENES + HOUSEKEEPING_GENES + MELANOCYTE_CONTROL_GENES
    )
    samples = [
        "1_VP_001_lesioneel",
        "2_VP_001_gezond",
        "3_VP_002_lesioneel",
        "4_VP_002_gezond",
        "5_VP_003_lesioneel",
        "6_VP_003_gezond",
        "7_VP_004_lesioneel",
        "8_VP_004_gezond",
        "9_VP_005_lesioneel",
        "10_VP_005_gezond",
        "11_VP_006_lesioneel",
        "12_VP_006_gezond",
        "13_Control_1",
        "14_Control_2",
        "15_Control_3",
    ]
    n_genes, n_samples = len(genes), len(samples)
    vals = np.full((n_genes, n_samples), 10.0, dtype=float)
    gidx = {g: i for i, g in enumerate(genes)}

    for col, s in enumerate(samples):
        is_ls = "_lesioneel" in s
        for g in TRM_CORE_GENES:
            vals[gidx[g], col] = (400.0 + 35.0 * col) if is_ls else (8.0 + 1.5 * col)
        for g in CIRCULATING_EGRESS_GENES:
            vals[gidx[g], col] = 10.0 + 0.5 * col
        for g in HOUSEKEEPING_GENES:
            vals[gidx[g], col] = 10_000.0
        for g in MELANOCYTE_CONTROL_GENES:
            vals[gidx[g], col] = (5.0 + 0.5 * col) if is_ls else (2_000.0 + 50.0 * col)

    spec = CohortSpec(
        series="SYNTH",
        description="Synthetic paired skin cohort",
        scale="counts_cpm",
        pair_pattern=r"(VP_\d+)",
        healthy_pattern=r"Control",
        lesional_pattern=r"_lesioneel",
        unaffected_pattern=r"_gezond",
    )
    expr = Expression(genes=genes, samples=samples, values=vals)
    recs = score_expression_cohort(expr, spec)
    assert len(recs) == len(samples)

    paired = evaluate_contrast(
        recs,
        series="SYNTH",
        contrast_id="LS_vs_NL",
        case_group="lesional",
        control_group="unaffected",
        metric="s_trm",
        paired=True,
        alternative="greater",
    )
    assert paired.n_pairs == 6
    assert paired.frac_case_gt_control == pytest.approx(1.0)
    assert paired.hedges_g > 1.0
    assert paired.p_value < 0.05

    unpaired = evaluate_contrast(
        recs,
        series="SYNTH",
        contrast_id="LS_vs_HC",
        case_group="lesional",
        control_group="healthy",
        metric="s_trm",
        paired=False,
        alternative="greater",
    )
    assert unpaired.auroc == pytest.approx(1.0)
    assert unpaired.p_value < 0.05

    mel = evaluate_contrast(
        recs,
        series="SYNTH",
        contrast_id="LS_vs_NL_mel",
        case_group="lesional",
        control_group="unaffected",
        metric="melanocyte_control",
        paired=True,
        alternative="less",
    )
    assert mel.hedges_g < -1.0
    assert mel.p_value < 0.05

    feas = evaluate_1mm_gene_feasibility(expr, spec, recs)
    assert feas["h1a_pass"] is True
    assert feas["core_genes_median_cpm_ge1_in_ls_or_pl"] == 11

    # Dropout failure branch: zero out 5 core genes so only 6/11 remain detected
    vals_drop = vals.copy()
    for g in TRM_CORE_GENES[:5]:
        vals_drop[gidx[g], :] = 0.0
    expr_drop = Expression(genes=genes, samples=samples, values=vals_drop)
    recs_drop = score_expression_cohort(expr_drop, spec)
    feas_drop = evaluate_1mm_gene_feasibility(expr_drop, spec, recs_drop)
    assert feas_drop["h1a_pass"] is False
    assert feas_drop["core_genes_median_cpm_ge1_in_ls_or_pl"] == 6
    assert feas_drop["frac_ls_pl_samples_detecting_ge9_core_gt0"] == 0.0


def test_stouffer_meta_analysis() -> None:
    meta = stouffer_meta_analysis([0.001, 0.01, 0.05, 0.2])
    assert meta["n_cohorts"] == 4
    assert meta["stouffer_z"] > 3.0
    assert meta["stouffer_p_one_sided"] < 0.001

    null_meta = stouffer_meta_analysis([0.5, 0.5, 0.5, 0.5])
    assert null_meta["stouffer_z"] == pytest.approx(0.0, abs=1e-9)
    assert null_meta["stouffer_p_one_sided"] == pytest.approx(0.5, abs=1e-9)
