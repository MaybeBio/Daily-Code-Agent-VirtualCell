"""Layer 1 Unit Tests: 2x2 FM checkpoint contracts & Colab T4 sm_75 SDPA guardrails (T6a/T6b)."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import pandas as pd
import pytest

from sud_fm_bench.config import load_study_config
from sud_fm_bench.foundation.geneformer_embed import extract_geneformer_embeddings
from sud_fm_bench.foundation.scgpt_embed import extract_scgpt_embeddings

REPO_ROOT = Path(__file__).resolve().parents[2]


def test_2x2_fm_configs_enforce_t4_sdpa_and_gene_contracts() -> None:
    cfg = load_study_config(REPO_ROOT / "configs" / "study.yaml")
    gf_by_id = {m.id: m for m in cfg.foundation_models.geneformer}
    assert gf_by_id["geneformer_v1_10m"].context_length == 2048
    assert gf_by_id["geneformer_v2_104m"].context_length == 4096
    assert all(m.gene_id_type == "ensembl" for m in gf_by_id.values())

    scgpt_by_id = {m.id: m for m in cfg.foundation_models.scgpt}
    assert set(scgpt_by_id.keys()) == {"scgpt_human", "scgpt_brain"}
    for m in scgpt_by_id.values():
        assert m.fast_transformer is False
        assert m.attention_backend == "pytorch_sdpa"
        assert m.n_bins == 51
        assert m.duplicate_symbol_policy == "sum_raw_counts"


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T6a")
def test_geneformer_extractor_contract_red(
    synthetic_dlpfc_bundle: tuple[ad.AnnData, pd.DataFrame],
) -> None:
    adata, _ = synthetic_dlpfc_bundle
    cfg = load_study_config(REPO_ROOT / "configs" / "study.yaml")
    emb = extract_geneformer_embeddings(adata, cfg.foundation_models.geneformer[0])
    assert emb.index.equals(adata.obs_names)
    assert not emb.isna().any().any()


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="Stage 04 Red test -> T6b")
def test_scgpt_extractor_contract_red(
    synthetic_dlpfc_bundle: tuple[ad.AnnData, pd.DataFrame],
) -> None:
    adata, _ = synthetic_dlpfc_bundle
    cfg = load_study_config(REPO_ROOT / "configs" / "study.yaml")
    emb = extract_scgpt_embeddings(adata, cfg.foundation_models.scgpt[0])
    assert emb.index.equals(adata.obs_names)
    assert not emb.isna().any().any()
