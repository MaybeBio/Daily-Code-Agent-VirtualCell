"""Scaffold verification tests for Gate 2 configs, manifests, and ADR invariants."""

from pathlib import Path

import pytest
from pydantic import ValidationError

from sud_fm_bench.config import (
    ScGPTCheckpointConfig,
    load_harmonization_config,
    load_input_manifest,
    load_study_config,
)

REPO_ROOT = Path(__file__).resolve().parents[2]


def test_frozen_study_config_invariants() -> None:
    cfg = load_study_config(REPO_ROOT / "configs" / "study.yaml")

    # Refinement 1: microglia-safe gene/UMI floor + per-donor 3 MAD audit + HIV-negative guard
    assert cfg.qc.min_genes == 300
    assert cfg.qc.min_counts == 500
    assert cfg.qc.max_genes == 7500
    assert cfg.qc.max_pct_mt == 5.0
    assert cfg.qc.per_donor_mad_audit_k == 3.0
    assert cfg.qc.require_hiv_negative is True

    # 2x2 Foundation Model Matrix + Colab T4 sm_75 SDPA guard
    gf_ids = {m.id for m in cfg.foundation_models.geneformer}
    scgpt_ids = {m.id for m in cfg.foundation_models.scgpt}
    assert gf_ids == {"geneformer_v1_10m", "geneformer_v2_104m"}
    assert scgpt_ids == {"scgpt_human", "scgpt_brain"}
    for scgpt_cfg in cfg.foundation_models.scgpt:
        assert scgpt_cfg.fast_transformer is False
        assert scgpt_cfg.attention_backend == "pytorch_sdpa"
        assert scgpt_cfg.n_bins == 51
        assert scgpt_cfg.duplicate_symbol_policy == "sum_raw_counts"

    # Refinement 2: M=5 equal-frequency quantile ECE + Temperature/Platt recalibration
    assert cfg.evaluation.calibration_primary == "temperature"
    assert cfg.evaluation.calibration_secondary == "platt"
    assert cfg.evaluation.ece_n_bins == 5
    assert cfg.evaluation.ece_binning_strategy == "quantile"

    # Refinement 3: Phipson & Smyth (b+1)/(B+1) + B=200 CI / B=1000 real-cohort permutations
    assert cfg.evaluation.permutation_p_formula == "exact_plus_one"
    assert cfg.evaluation.n_permutations_ci_null == 200
    assert cfg.evaluation.n_permutations_real_fdr == 1000
    assert cfg.features_and_baselines.scvi_gene_likelihood == "nb"


def test_smoke_config_and_manifest_validate() -> None:
    smoke = load_study_config(REPO_ROOT / "configs" / "smoke_synthetic.yaml")
    assert smoke.subsampling.max_total_nuclei == 1200

    harm = load_harmonization_config(REPO_ROOT / "configs" / "celltype_harmonization.yaml")
    assert len(harm.canonical_classes) == 7
    assert set(harm.canonical_classes) == set(harm.canonical_markers.keys())

    manifest = load_input_manifest(REPO_ROOT / "manifests" / "input_datasets.yaml")
    assert all(ds.open_access is True for ds in manifest.datasets)
    ids = {ds.id for ds in manifest.datasets}
    assert {"aud_warden_dlpfc", "oud_scorch_rana_pfc", "cud_scorch_kellis_ba9"}.issubset(ids)


def test_scgpt_rejects_flash_attention_on_t4() -> None:
    with pytest.raises(ValidationError):
        ScGPTCheckpointConfig(
            id="scgpt_bad",
            checkpoint="scGPT_brain",
            n_bins=51,
            gene_id_type="hgnc",
            duplicate_symbol_policy="sum_raw_counts",
            fast_transformer=True,  # type: ignore[arg-type]
            attention_backend="pytorch_sdpa",
            dtype="float16",
            t4_batch_size=32,
        )
