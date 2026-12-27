"""Unit tests for pre-registered single-cell compartment deconvolution (GSE298871)."""

from __future__ import annotations

import numpy as np
from scipy.sparse import csc_array

from vitiligo.models.trm_deconvolution import (
    SampleDeconvolutionResult,
    deconvolve_single_sample,
    evaluate_gse298871_results,
)


def _make_synthetic_sample(
    *,
    gsm_id: str,
    group: str,
    patient_id: str,
    trm_boost: float,
    mel_level: float,
    endo_s1pr1: float,
) -> SampleDeconvolutionResult:
    """Build a synthetic multi-compartment sparse matrix meeting QC (>=200 UMI, >=100 genes)."""
    tracked = [
        "PECAM1",
        "CLDN5",
        "CD3D",
        "KRT14",
        "COL1A1",
        "DCN",
        "S1PR1",
        "CCR7",
        "SELL",
        "CD8A",
        "ITGAE",
        "CD69",
        "CXCR6",
        "CXCL9",
        "CXCL10",
        "TYR",
        "TYRP1",
        "PMEL",
        "MLANA",
        "DCT",
        "PAX3",
        "MITF",
        "KIT",
        "SOX10",
        "EDNRB",
        "LGR5",
        "ACTB",
        "GAPDH",
        "RPLP0",
    ]
    bg_genes = [f"BG_{i}" for i in range(110)]
    genes = tracked + bg_genes
    gidx = {g: i for i, g in enumerate(genes)}

    n_endo, n_t, n_ker = 15, 15, 30
    n_cells = n_endo + n_t + n_ker
    dense = np.zeros((len(genes), n_cells), dtype=np.float64)
    # Every cell passes QC: 105 background genes with count=2 -> >=210 UMI and >=105 genes
    dense[len(tracked) : len(tracked) + 105, :] = 2.0
    dense[gidx["ACTB"], :] = 20.0
    dense[gidx["GAPDH"], :] = 20.0
    dense[gidx["RPLP0"], :] = 20.0

    # Endothelial cells carry the bulk of S1PR1
    dense[gidx["PECAM1"], :n_endo] = 5.0
    dense[gidx["CLDN5"], :n_endo] = 5.0
    dense[gidx["S1PR1"], :n_endo] = endo_s1pr1

    # T cells carry TRM genes scaled by trm_boost and minimal S1PR1
    t_slice = slice(n_endo, n_endo + n_t)
    dense[gidx["CD3D"], t_slice] = 5.0
    for g in ("CD8A", "ITGAE", "CD69", "CXCR6", "CXCL9", "CXCL10"):
        dense[gidx[g], t_slice] = trm_boost
    dense[gidx["S1PR1"], t_slice] = 0.2

    # Epidermal keratinocytes + melanocyte/McSC signal
    k_slice = slice(n_endo + n_t, n_cells)
    dense[gidx["KRT14"], k_slice] = 10.0
    for g in (
        "TYR",
        "TYRP1",
        "PMEL",
        "MLANA",
        "DCT",
        "PAX3",
        "MITF",
        "KIT",
        "SOX10",
        "EDNRB",
        "LGR5",
    ):
        dense[gidx[g], k_slice] = mel_level

    return deconvolve_single_sample(
        gsm_id=gsm_id,
        sample_label=f"{patient_id}_{group}",
        group=group,
        patient_id=patient_id,
        gene_symbols=genes,
        count_matrix=csc_array(dense),
    )


def test_endothelial_confounding_and_compartment_rescue_synthetic() -> None:
    samples: list[SampleDeconvolutionResult] = []
    # 6 LS samples with high T_RM, low melanocyte/McSC, and HUGE endothelial S1PR1
    # (simulating dermal S1PR1 masking LS > HC in whole_skin until endothelium is removed)
    for i in range(6):
        samples.append(
            _make_synthetic_sample(
                gsm_id=f"GSM_LS_{i}",
                group="LS",
                patient_id=f"P{i}",
                trm_boost=12.0 + i * 0.5,
                mel_level=0.5 + i * 0.1,
                endo_s1pr1=45.0 + i * 2.0,
            )
        )
    # 6 HC samples with low T_RM, high melanocyte/McSC, lower endothelial S1PR1
    for i in range(6):
        samples.append(
            _make_synthetic_sample(
                gsm_id=f"GSM_HC_{i}",
                group="HC",
                patient_id=f"H{i}",
                trm_boost=1.0 + i * 0.2,
                mel_level=15.0 + i * 0.5,
                endo_s1pr1=6.0 + i * 0.5,
            )
        )

    rep = evaluate_gse298871_results(samples, prereg_sha256="deadbeef")
    dec = rep["decision"]
    assert dec["h4_positive_control"] is True
    assert dec["h1a_endo_s1pr1_dominant"] is True
    assert dec["h1b_endo_removal_reduces_s1pr1"] is True
    assert dec["h2a_trm_compartment_rescue"] is True
    assert dec["h2b_log_circ_elevated_in_whole_skin"] is True
    assert dec["h3_mcsc_replicated"] is True
    assert dec["trm_deconvolution_verdict"] == "ENDOTHELIAL_CONFOUNDING_CONFIRMED_AND_RESCUED"
    assert dec["mcsc_replication_verdict"] == "MCSC_SC_REPLICATED"
    assert rep["h1_endothelial_s1pr1"]["pooled_endothelial_share"] > 0.90
