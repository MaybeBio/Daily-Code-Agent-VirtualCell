"""Unit tests for VAL-NICHE-2026-V1 empirically powered wet-lab validation engine."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from vitiligo.models.wetlab_validation_design import (
    DEFAULT_OUTPUT_JSON,
    DEFAULT_ROOT,
    EFFECT_30PCT_TOX_LOG2,
    EFFECT_50PCT_DROP_LOG2,
    GSE234070_SAMPLES,
    IFN_JAK_PANEL,
    MEL_DIFF_PANEL,
    TROPHIC_RECEPTOR_GENES,
    build_val_niche_wetlab_package,
    exact_t_power,
    log2_drop_to_linear_pct,
    min_sample_size_for_power,
    minimum_detectable_log2_effect,
    render_val_niche_protocol_markdown,
)


def test_exact_t_power_properties_and_extreme_snr_stability() -> None:
    # Monotonicity with N and effect size
    p4 = exact_t_power(1.0, 0.5, 4, design="paired", alpha=0.05)
    p8 = exact_t_power(1.0, 0.5, 8, design="paired", alpha=0.05)
    assert 0.0 < p4 < p8 <= 1.0

    # Paired strictly more powerful than two-sample at identical SD and N
    p_paired = exact_t_power(0.6, 0.5, 6, design="paired", alpha=0.05)
    p_unpaired = exact_t_power(0.6, 0.5, 6, design="two_sample", alpha=0.05)
    assert p_paired > p_unpaired

    # Extreme SNR must never produce NaN (Boost nct tail regression guard)
    for design in ("paired", "two_sample"):
        for n in (3, 6, 16):
            pw = exact_t_power(1.0, 0.04, n, design=design, alpha=0.01)
            assert math.isfinite(pw)
            assert pw == pytest.approx(1.0, abs=1e-6)


def test_mde_inverts_power_and_linear_pct() -> None:
    mde = minimum_detectable_log2_effect(0.40, 8, target_power=0.80, design="paired", alpha=0.05)
    pw_check = exact_t_power(mde, 0.40, 8, design="paired", alpha=0.05)
    assert pw_check == pytest.approx(0.80, abs=1e-3)
    assert log2_drop_to_linear_pct(1.0) == pytest.approx(50.0, abs=1e-6)
    assert log2_drop_to_linear_pct(EFFECT_30PCT_TOX_LOG2) == pytest.approx(30.0, abs=1e-6)

    n_req = min_sample_size_for_power(
        EFFECT_50PCT_DROP_LOG2, 0.50, target_power=0.80, design="paired", alpha=0.01
    )
    assert n_req is not None and n_req >= 4
    assert exact_t_power(EFFECT_50PCT_DROP_LOG2, 0.50, n_req, design="paired", alpha=0.01) >= 0.80
    assert (
        exact_t_power(EFFECT_50PCT_DROP_LOG2, 0.50, n_req - 1, design="paired", alpha=0.01) < 0.80
    )


def test_synthetic_end_to_end_wetlab_package_no_geo_files_required() -> None:
    rng = np.random.default_rng(42)
    genes = sorted(set(IFN_JAK_PANEL) | set(TROPHIC_RECEPTOR_GENES) | set(MEL_DIFF_PANEL))

    g234: dict[str, dict[str, float]] = {}
    for gsm, (arm, _t, _r) in GSE234070_SAMPLES.items():
        base = 50.0 if "Stimulated" in arm else 5.0
        g234[gsm] = {g: float(max(0.1, base * (1.0 + 0.25 * rng.normal()))) for g in genes}

    g129: dict[str, dict[str, float]] = {}
    for d in ("D1", "D2", "D3", "D4"):
        for cond, scale in (("PBS", 40.0), ("IFNg", 18.0), ("DMSO", 42.0)):
            g129[f"{d}_{cond}"] = {
                g: float(max(0.1, scale * (1.0 + 0.1 * rng.normal()))) for g in genes
            }

    g272 = {g: np.maximum(1.0, 100.0 + rng.normal(0.0, 5.0, size=24)) for g in genes}
    seal31 = {
        "protocol_id": "PREREG-TEST-31",
        "seal": {"sha256_prefix": "aaa111"},
        "arm4_ctgov_human_safety": {
            "escape_candidate_audits": [
                {
                    "drug_name": "MARAVIROC",
                    "active_exposures": 2732,
                    "active_pigment_vitiligo_events": 0,
                }
            ],
            "kit_collision_polypharmacology_audits": [
                {
                    "drug_name": "PAZOPANIB",
                    "active_exposures": 1525,
                    "active_pigment_vitiligo_events": 76,
                }
            ],
            "locked_wrong_direction_controls": [],
        },
    }
    seal32 = {
        "protocol_id": "PREREG-TEST-32",
        "seal": {"sha256_prefix": "bbb222"},
        "arm1_topical_permeation": {
            "dermatology_references": [
                {
                    "name": "RUXOLITINIB",
                    "mw": 306.4,
                    "potts_guy_log10_kp": -2.13,
                    "permeation_class": "PASSIVE_TOPICAL_WINDOW",
                }
            ]
        },
        "arm4_human_skin_target_engagement": {
            "per_gene": {
                "CXCR4": {
                    "gse298871_by_lineage": {"Melanocyte": {"pct_positive": 0.0}},
                    "gse234070_jak1_kd_retained_pct": 157.9,
                }
            }
        },
        "per_lead": [
            {
                "drug_name": "MAVORIXAFOR",
                "drug_type": "Small molecule",
                "target": "CXCR4",
                "max_clinical_stage": "APPROVAL",
                "descriptors": {"mw": 349.5, "potts_guy_log10_kp_cm_h": -2.31},
                "permeation_class": "PASSIVE_TOPICAL_WINDOW",
                "chembl_potency_selectivity": {
                    "on_target_median_pchembl": 7.64,
                    "on_target_median_ic50_nm": 22.91,
                    "counter_screen": {"KIT": {"max_pchembl": None}},
                },
                "newly_caught_hidden_biochem_kit": False,
                "assay_tier": "TIER_A_PASSIVE_TOPICAL_NANOMOLAR_CLEAN",
            },
            {
                "drug_name": "PAZOPANIB",
                "drug_type": "Small molecule",
                "target": "CSF1R",
                "max_clinical_stage": "APPROVAL",
                "descriptors": {"mw": 437.5, "potts_guy_log10_kp_cm_h": -3.16},
                "permeation_class": "BORDERLINE_ENHANCED_TOPICAL",
                "chembl_potency_selectivity": {
                    "on_target_median_pchembl": 7.47,
                    "on_target_median_ic50_nm": 33.88,
                    "counter_screen": {"KIT": {"max_pchembl": 8.74}},
                },
                "newly_caught_hidden_biochem_kit": False,
                "assay_tier": "TIER_D_BLOCKED_KIT_COLLISION_OR_SAFETY_KILL",
            },
        ],
    }

    pkg = build_val_niche_wetlab_package(
        gse234070_by_gsm=g234,
        gse129921_by_sample=g129,
        gse272551_by_gene=g272,
        seal31=seal31,
        seal32=seal32,
    )
    # Strict JSON compliance (no NaN / Inf)
    raw = json.dumps(pkg, allow_nan=False)
    assert "MAVORIXAFOR" in raw and "PAZOPANIB" in raw and "RUXOLITINIB" in raw
    assert pkg["summary"]["n_endpoints_calibrated"] == 12
    assert len(pkg["stages"]) == 3
    md = render_val_niche_protocol_markdown(pkg)
    assert "VAL-NICHE-2026-V1" in md
    assert "MAVORIXAFOR" in md


def test_committed_val_niche_wetlab_json_contract() -> None:
    path = Path(DEFAULT_ROOT) / DEFAULT_OUTPUT_JSON
    if not path.is_file():
        pytest.skip("Committed val-niche-wetlab-power.json not present")
    pkg = json.loads(path.read_text(encoding="utf-8"))
    assert pkg["protocol_id"] == "VAL-NICHE-2026-V1"
    assert pkg["summary"]["n_qualified_leads"] == 5
    assert pkg["summary"]["explant_composite_sd_reduction_ratio"] > 2.5
    assert pkg["summary"]["melanocyte_n_30pct_tox_paired_alpha01"] == 6
