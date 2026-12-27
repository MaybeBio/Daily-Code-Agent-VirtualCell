"""Unit tests for the Follicular McSC Reservoir Signature (S_McSC)."""

from __future__ import annotations

import numpy as np
import pytest

from vitiligo.models.follicular_score import (
    MCSC_CORE_GENES,
    MEL_DIFF_GENES,
    compute_follicular_score,
    evaluate_1mm_mcsc_feasibility,
    evaluate_follicular_contrast,
    score_follicular_cohort,
)
from vitiligo.models.trm_score import HOUSEKEEPING_GENES
from vitiligo.models.trm_validation import CohortSpec
from vitiligo.sources.geo_expression import Expression


def test_compute_follicular_score_separates_bulge_from_mature_pigment() -> None:
    bulge_rich = {
        **dict.fromkeys(MCSC_CORE_GENES, 40.0),
        **dict.fromkeys(MEL_DIFF_GENES, 0.0),
        **dict.fromkeys(HOUSEKEEPING_GENES, 1000.0),
    }
    res_bulge = compute_follicular_score(bulge_rich)
    assert res_bulge.s_mcsc > 0.5
    assert res_bulge.s_mel_diff == pytest.approx(0.0)
    assert res_bulge.detected_mcsc_genes == 12
    assert res_bulge.mcsc_ge1 == 12

    empty = compute_follicular_score({})
    assert empty.s_mcsc == 0.0
    assert empty.s_mel_diff == 0.0
    assert empty.detected_mcsc_genes == 0


def test_score_follicular_cohort_depletion_and_1mm_feasibility() -> None:
    genes = list(MCSC_CORE_GENES + MEL_DIFF_GENES + HOUSEKEEPING_GENES)
    samples = [
        "1_VP_001_lesioneel",
        "2_VP_001_perilesioneel",
        "3_VP_001_gezond",
        "4_VP_002_lesioneel",
        "5_VP_002_perilesioneel",
        "6_VP_002_gezond",
        "7_VP_003_lesioneel",
        "8_VP_003_perilesioneel",
        "9_VP_003_gezond",
        "10_VP_004_lesioneel",
        "11_VP_004_perilesioneel",
        "12_VP_004_gezond",
        "13_VP_005_lesioneel",
        "14_VP_005_perilesioneel",
        "15_VP_005_gezond",
        "16_VP_006_lesioneel",
        "17_VP_006_perilesioneel",
        "18_VP_006_gezond",
        "19_Control_1",
        "20_Control_2",
        "21_Control_3",
    ]
    vals = np.full((len(genes), len(samples)), 10.0, dtype=float)
    gidx = {g: i for i, g in enumerate(genes)}

    for col, s in enumerate(samples):
        is_ls = "_lesioneel" in s
        is_pl = "_perilesioneel" in s
        for g in MCSC_CORE_GENES:
            vals[gidx[g], col] = (
                (25.0 + col) if is_ls else ((60.0 + 2 * col) if is_pl else (150.0 + 3 * col))
            )
        for g in MEL_DIFF_GENES:
            vals[gidx[g], col] = (
                (2.0 + 0.1 * col) if is_ls else ((40.0 + col) if is_pl else (400.0 + 5 * col))
            )
        for g in HOUSEKEEPING_GENES:
            vals[gidx[g], col] = 10_000.0

    spec = CohortSpec(
        series="SYNTH_MCSC",
        description="Synthetic McSC cohort",
        scale="counts_cpm",
        pair_pattern=r"(VP_\d+)",
        healthy_pattern=r"Control",
        lesional_pattern=r"_lesioneel",
        perilesional_pattern=r"_perilesioneel",
        unaffected_pattern=r"_gezond",
    )
    expr = Expression(genes=genes, samples=samples, values=vals)
    recs = score_follicular_cohort(expr, spec)

    depl = evaluate_follicular_contrast(
        recs,
        series="SYNTH_MCSC",
        contrast_id="LS_vs_NL",
        case_group="lesional",
        control_group="unaffected",
        metric="s_mcsc",
        paired=True,
        alternative="less",
    )
    assert depl.n_pairs == 6
    assert depl.hedges_g < -1.0
    assert depl.p_value < 0.05
    assert depl.frac_case_lt_control == pytest.approx(1.0)

    hc_depl = evaluate_follicular_contrast(
        recs,
        series="SYNTH_MCSC",
        contrast_id="LS_vs_HC",
        case_group="lesional",
        control_group="healthy",
        metric="s_mcsc",
        paired=False,
        alternative="less",
    )
    assert hc_depl.auroc == pytest.approx(1.0)
    assert hc_depl.p_value < 0.05

    feas = evaluate_1mm_mcsc_feasibility(expr, recs)
    assert feas["f1a_pass"] is True
    assert feas["mcsc_genes_median_cpm_ge1_in_ls_or_pl"] == 12
