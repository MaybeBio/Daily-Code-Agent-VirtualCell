"""Pre-registered single-cell compartment deconvolution of S_TRM & S_McSC (GSE298871).

Implements ``PREREG-TRM-SC-DECONV-2026-V1`` (sealed prior to opening
``data/geo/GSE298871/GSE298871_RAW.tar`` in
``forecasts/trm-singlecell-deconvolution-preregistration.sha256``):

- Tests whether dermal vascular endothelial cells (``PECAM1+`` and
  ``CLDN5/CDH5/VWF+``) are the dominant source of ``S1PR1`` UMIs in human
  whole-skin vitiligo biopsies (H1a, H1b).
- Tests whether removing vascular endothelium (``non_endothelial``) or isolating
  the epidermal/T-cell compartment (``epidermal_proxy``) rescues unmodified
  sealed ``S_TRM`` (``compute_trm_score``) relative to whole-skin pseudobulk (H2).
- Tests independent whole-skin single-cell replication of unmodified sealed
  12-gene ``S_McSC`` (``compute_follicular_score``, H3) alongside mature
  melanocyte loss positive control ``S_mel_diff`` (H4).
"""

from __future__ import annotations

import gzip
import io
import math
import tarfile
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats
from scipy.io import mmread
from scipy.sparse import csc_array

from vitiligo.models.follicular_score import ALL_MCSC_PANEL_GENES, compute_follicular_score
from vitiligo.models.trm_score import (
    CIRCULATING_EGRESS_GENES,
    HOUSEKEEPING_GENES,
    TRM_CORE_GENES,
    compute_trm_score,
)

# Fixed sample metadata from GEO GSE298871 titles (locked before matrix inspection)
GSE298871_SAMPLES: dict[str, tuple[str, str, str]] = {
    # gsm: (sample_label, group, patient_id)
    "GSM9025365": ("465", "HC", "HC_465"),
    "GSM9025366": ("486_LS", "LS", "486"),
    "GSM9025367": ("486_NL", "NL", "486"),
    "GSM9025368": ("632", "HC", "HC_632"),
    "GSM9025369": ("658", "HC", "HC_658"),
    "GSM9025370": ("BIO023_LS", "LS", "BIO023"),
    "GSM9025371": ("CON161", "HC", "HC_CON161"),
    "GSM9025372": ("CON171", "HC", "HC_CON171"),
    "GSM9025373": ("CON194", "HC", "HC_CON194"),
    "GSM9025374": ("DER114_LS", "LS", "DER114"),
    "GSM9025375": ("DER114_NL", "NL", "DER114"),
    "GSM9025376": ("DER115_LS", "LS", "DER115"),
    "GSM9025377": ("DER115_NL", "NL", "DER115"),
    "GSM9025378": ("DER119_LS", "LS", "DER119"),
    "GSM9025379": ("DER119_NL", "NL", "DER119"),
    "GSM9025380": ("DER120_LS", "LS", "DER120"),
    "GSM9025381": ("DER120_NL", "NL", "DER120"),
}

# Pre-registered canonical compartment markers (PREREG-TRM-SC-DECONV-2026-V1 Section 3)
ENDO_PRIMARY = "PECAM1"
ENDO_SUPPORT: tuple[str, ...] = ("CLDN5", "CDH5", "VWF")
T_CELL_MARKERS: tuple[str, ...] = ("CD3D", "CD3E", "CD3G", "TRAC")
EPIDERMAL_MARKERS: tuple[str, ...] = (
    "KRT14",
    "KRT5",
    "KRT1",
    "KRT10",
    "MLANA",
    "PMEL",
    "DCT",
    "TYRP1",
    "CD207",
)
FIBRO_MARKERS: tuple[str, ...] = ("COL1A1", "DCN")

ALL_TRACKED_GENES: tuple[str, ...] = tuple(
    dict.fromkeys(
        TRM_CORE_GENES
        + CIRCULATING_EGRESS_GENES
        + HOUSEKEEPING_GENES
        + ALL_MCSC_PANEL_GENES
        + (ENDO_PRIMARY,)
        + ENDO_SUPPORT
        + T_CELL_MARKERS
        + EPIDERMAL_MARKERS
        + FIBRO_MARKERS
    )
)

MIN_UMI_PER_CELL = 200
MIN_GENES_PER_CELL = 100
MIN_TCELLS_FOR_SCORING = 10


@dataclass(frozen=True)
class CompartmentScores:
    compartment: str
    n_cells: int
    total_umi: float
    s_trm: float
    score_core_geom: float
    log_trm: float
    log_circ: float
    log_norm: float
    s1pr1_cp10k: float
    ccr7_cp10k: float
    sell_cp10k: float
    s_mcsc: float
    s_mcsc_lineage: float
    s_mcsc_niche: float
    s_mel_diff: float
    detected_trm_gt0: int
    detected_mcsc_gt0: int


@dataclass(frozen=True)
class SampleDeconvolutionResult:
    gsm_id: str
    sample_label: str
    group: str
    patient_id: str
    n_cells_raw: int
    n_cells_qc: int
    n_endothelial: int
    n_t_cell: int
    n_epidermal_proxy: int
    n_dermal_fibroblast: int
    s1pr1_umi_total: float
    s1pr1_umi_endothelial: float
    s1pr1_umi_t_cell: float
    s1pr1_umi_epidermal_non_t: float
    s1pr1_umi_other: float
    s1pr1_endothelial_share: float
    s1pr1_t_cell_share: float
    s1pr1_removal_reduction_frac: float
    compartments: dict[str, CompartmentScores]


def _gene_row_counts(
    mat: csc_array,
    gene_to_rows: dict[str, list[int]],
    gene: str,
) -> np.ndarray:
    rows = gene_to_rows.get(gene)
    if not rows:
        return np.zeros(mat.shape[1], dtype=np.float64)
    if len(rows) == 1:
        return np.asarray(mat[rows[0], :].toarray(), dtype=np.float64).ravel()
    return np.asarray(mat[rows, :].sum(axis=0), dtype=np.float64).ravel()


def _any_positive(
    mat: csc_array,
    gene_to_rows: dict[str, list[int]],
    genes: tuple[str, ...],
) -> np.ndarray:
    mask = np.zeros(mat.shape[1], dtype=bool)
    for g in genes:
        mask |= _gene_row_counts(mat, gene_to_rows, g) > 0.0
    return mask


def _score_compartment_cp10k(
    compartment: str,
    cell_mask: np.ndarray,
    total_umi_per_cell: np.ndarray,
    tracked_counts: dict[str, np.ndarray],
    sample_id: str,
) -> CompartmentScores:
    n_cells = int(cell_mask.sum())
    comp_umi = float(total_umi_per_cell[cell_mask].sum()) if n_cells > 0 else 0.0
    if n_cells == 0 or comp_umi <= 0.0:
        return CompartmentScores(
            compartment=compartment,
            n_cells=n_cells,
            total_umi=comp_umi,
            s_trm=float("nan"),
            score_core_geom=float("nan"),
            log_trm=float("nan"),
            log_circ=float("nan"),
            log_norm=float("nan"),
            s1pr1_cp10k=float("nan"),
            ccr7_cp10k=float("nan"),
            sell_cp10k=float("nan"),
            s_mcsc=float("nan"),
            s_mcsc_lineage=float("nan"),
            s_mcsc_niche=float("nan"),
            s_mel_diff=float("nan"),
            detected_trm_gt0=0,
            detected_mcsc_gt0=0,
        )

    scale = 1e4 / comp_umi
    expr_cp10k: dict[str, float] = {
        g: float(arr[cell_mask].sum()) * scale for g, arr in tracked_counts.items()
    }
    trm_res = compute_trm_score(expr_cp10k)
    log_trm = math.log2(1.0 + trm_res.trm_core_mean)
    log_circ = math.log2(1.0 + trm_res.circulating_mean)
    log_norm = math.log2(1.0 + trm_res.housekeeping_mean) if trm_res.housekeeping_mean > 0 else 1.0
    score_core_geom = float(log_trm / max(log_norm, 1e-6))

    mcsc_res = compute_follicular_score(expr_cp10k, sample_id=sample_id)

    return CompartmentScores(
        compartment=compartment,
        n_cells=n_cells,
        total_umi=comp_umi,
        s_trm=trm_res.normalized_score,
        score_core_geom=score_core_geom,
        log_trm=log_trm,
        log_circ=log_circ,
        log_norm=log_norm,
        s1pr1_cp10k=expr_cp10k.get("S1PR1", 0.0),
        ccr7_cp10k=expr_cp10k.get("CCR7", 0.0),
        sell_cp10k=expr_cp10k.get("SELL", 0.0),
        s_mcsc=mcsc_res.s_mcsc,
        s_mcsc_lineage=mcsc_res.s_mcsc_lineage,
        s_mcsc_niche=mcsc_res.s_mcsc_niche,
        s_mel_diff=mcsc_res.s_mel_diff,
        detected_trm_gt0=sum(expr_cp10k.get(g, 0.0) > 0.0 for g in TRM_CORE_GENES),
        detected_mcsc_gt0=mcsc_res.mcsc_gt0,
    )


def deconvolve_single_sample(
    *,
    gsm_id: str,
    sample_label: str,
    group: str,
    patient_id: str,
    gene_symbols: list[str],
    count_matrix: csc_array,
) -> SampleDeconvolutionResult:
    """Apply PREREG-TRM-SC-DECONV-2026-V1 QC, compartmenting, and scoring to one sample."""
    n_cells_raw = int(count_matrix.shape[1])
    total_umi_raw = np.asarray(count_matrix.sum(axis=0), dtype=np.float64).ravel()
    detected_genes_raw = np.diff(count_matrix.indptr)
    qc_mask = (total_umi_raw >= MIN_UMI_PER_CELL) & (detected_genes_raw >= MIN_GENES_PER_CELL)

    mat_qc = csc_array(count_matrix[:, qc_mask])
    n_cells_qc = int(mat_qc.shape[1])
    total_umi_qc = np.asarray(mat_qc.sum(axis=0), dtype=np.float64).ravel()

    gene_to_rows: dict[str, list[int]] = {}
    for idx, sym in enumerate(gene_symbols):
        up = sym.strip().upper()
        if up in ALL_TRACKED_GENES:
            gene_to_rows.setdefault(up, []).append(idx)

    tracked_counts: dict[str, np.ndarray] = {
        g: _gene_row_counts(mat_qc, gene_to_rows, g) for g in ALL_TRACKED_GENES
    }

    # Exact pre-registered compartment rules (Section 3)
    endo_mask = (tracked_counts[ENDO_PRIMARY] > 0.0) & _any_positive(
        mat_qc, gene_to_rows, ENDO_SUPPORT
    )
    t_cell_mask = _any_positive(mat_qc, gene_to_rows, T_CELL_MARKERS) & (~endo_mask)
    epi_non_t_mask = (
        _any_positive(mat_qc, gene_to_rows, EPIDERMAL_MARKERS) & (~endo_mask) & (~t_cell_mask)
    )
    epi_proxy_mask = epi_non_t_mask | t_cell_mask
    fibro_mask = (
        (tracked_counts["COL1A1"] >= 2.0)
        & (tracked_counts["DCN"] >= 2.0)
        & (~endo_mask)
        & (~epi_proxy_mask)
    )
    whole_mask = np.ones(n_cells_qc, dtype=bool)
    non_endo_mask = ~endo_mask

    # S1PR1 UMI compartment attribution
    s1pr1_vec = tracked_counts["S1PR1"]
    s1_total = float(s1pr1_vec.sum())
    s1_endo = float(s1pr1_vec[endo_mask].sum())
    s1_t = float(s1pr1_vec[t_cell_mask].sum())
    s1_epi_non_t = float(s1pr1_vec[epi_non_t_mask].sum())
    s1_other = float(s1_total - s1_endo - s1_t - s1_epi_non_t)

    comp_defs = {
        "whole_skin": whole_mask,
        "non_endothelial": non_endo_mask,
        "epidermal_proxy": epi_proxy_mask,
        "t_cell": t_cell_mask,
    }
    compartments: dict[str, CompartmentScores] = {}
    for cname, cmask in comp_defs.items():
        if cname == "t_cell" and int(cmask.sum()) < MIN_TCELLS_FOR_SCORING:
            compartments[cname] = _score_compartment_cp10k(
                cname,
                np.zeros(n_cells_qc, dtype=bool),
                total_umi_qc,
                tracked_counts,
                sample_label,
            )
        else:
            compartments[cname] = _score_compartment_cp10k(
                cname, cmask, total_umi_qc, tracked_counts, sample_label
            )

    ws_s1 = compartments["whole_skin"].s1pr1_cp10k
    ne_s1 = compartments["non_endothelial"].s1pr1_cp10k
    red_frac = (ws_s1 - ne_s1) / ws_s1 if (ws_s1 > 0.0 and not math.isnan(ne_s1)) else 0.0

    return SampleDeconvolutionResult(
        gsm_id=gsm_id,
        sample_label=sample_label,
        group=group,
        patient_id=patient_id,
        n_cells_raw=n_cells_raw,
        n_cells_qc=n_cells_qc,
        n_endothelial=int(endo_mask.sum()),
        n_t_cell=int(t_cell_mask.sum()),
        n_epidermal_proxy=int(epi_proxy_mask.sum()),
        n_dermal_fibroblast=int(fibro_mask.sum()),
        s1pr1_umi_total=s1_total,
        s1pr1_umi_endothelial=s1_endo,
        s1pr1_umi_t_cell=s1_t,
        s1pr1_umi_epidermal_non_t=s1_epi_non_t,
        s1pr1_umi_other=s1_other,
        s1pr1_endothelial_share=(s1_endo / s1_total) if s1_total > 0 else 0.0,
        s1pr1_t_cell_share=(s1_t / s1_total) if s1_total > 0 else 0.0,
        s1pr1_removal_reduction_frac=float(red_frac),
        compartments=compartments,
    )


def _hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return float("nan")
    va = float(np.var(a, ddof=1))
    vb = float(np.var(b, ddof=1))
    pooled = math.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
    if pooled <= 0.0:
        return 0.0
    d = (float(np.mean(a)) - float(np.mean(b))) / pooled
    j = 1.0 - 3.0 / (4.0 * (na + nb) - 9.0)
    return float(d * j)


def _unpaired_contrast(
    cases: list[float],
    controls: list[float],
    *,
    alternative: str,  # "greater" | "less"
) -> dict[str, Any]:
    ca = np.asarray([x for x in cases if not math.isnan(x)], dtype=float)
    co = np.asarray([x for x in controls if not math.isnan(x)], dtype=float)
    if len(ca) == 0 or len(co) == 0:
        return {
            "n_case": len(ca),
            "n_control": len(co),
            "auroc": float("nan"),
            "hedges_g": float("nan"),
            "p_value": float("nan"),
        }
    u_stat, p_val = stats.mannwhitneyu(ca, co, alternative=alternative, method="exact")
    u_num = float(u_stat)
    auroc = (
        u_num / (len(ca) * len(co))
        if alternative == "greater"
        else 1.0 - u_num / (len(ca) * len(co))
    )
    return {
        "n_case": len(ca),
        "n_control": len(co),
        "case_median": float(np.median(ca)),
        "control_median": float(np.median(co)),
        "case_mean": float(np.mean(ca)),
        "control_mean": float(np.mean(co)),
        "auroc": float(auroc),
        "hedges_g": _hedges_g(ca, co),
        "u_statistic": u_num,
        "p_value": float(p_val),
    }


def _paired_contrast(
    a_vals: list[float],
    b_vals: list[float],
    *,
    alternative: str,  # "greater" | "less"
) -> dict[str, Any]:
    pairs = [
        (a, b) for a, b in zip(a_vals, b_vals, strict=True) if not (math.isnan(a) or math.isnan(b))
    ]
    if not pairs:
        return {"n_pairs": 0, "p_value": float("nan"), "frac_expected": float("nan")}
    aa = np.asarray([p[0] for p in pairs], dtype=float)
    bb = np.asarray([p[1] for p in pairs], dtype=float)
    diff = aa - bb
    if np.all(diff == 0.0):
        p_val = 1.0
        stat = 0.0
    else:
        res = stats.wilcoxon(diff, alternative=alternative, zero_method="wilcox")
        stat = float(res.statistic)
        p_val = float(res.pvalue)
    frac = float(np.mean(aa > bb)) if alternative == "greater" else float(np.mean(aa < bb))
    return {
        "n_pairs": len(pairs),
        "a_median": float(np.median(aa)),
        "b_median": float(np.median(bb)),
        "median_diff": float(np.median(diff)),
        "frac_expected": frac,
        "wilcoxon_stat": stat,
        "p_value": p_val,
    }


def evaluate_gse298871_results(
    samples: list[SampleDeconvolutionResult],
    *,
    prereg_sha256: str,
) -> dict[str, Any]:
    """Evaluate all pre-registered H1-H4 hypotheses and emit mechanical verdicts."""
    ls = [s for s in samples if s.group == "LS"]
    nl = [s for s in samples if s.group == "NL"]
    hc = [s for s in samples if s.group == "HC"]
    nl_by_pid = {s.patient_id: s for s in nl}
    paired_ls_nl = [(s, nl_by_pid[s.patient_id]) for s in ls if s.patient_id in nl_by_pid]

    # H4: Positive control melanocyte loss (whole_skin s_mel_diff, LS < HC)
    h4_ls_hc = _unpaired_contrast(
        [s.compartments["whole_skin"].s_mel_diff for s in ls],
        [s.compartments["whole_skin"].s_mel_diff for s in hc],
        alternative="less",
    )
    h4_pass = bool(h4_ls_hc["auroc"] >= 0.90 and h4_ls_hc["p_value"] < 0.01)

    # H1a & H1b: Endothelial S1PR1 source & removal reduction across all 17 biopsies
    tot_s1 = sum(s.s1pr1_umi_total for s in samples)
    tot_endo_s1 = sum(s.s1pr1_umi_endothelial for s in samples)
    tot_t_s1 = sum(s.s1pr1_umi_t_cell for s in samples)
    tot_epi_non_t_s1 = sum(s.s1pr1_umi_epidermal_non_t for s in samples)
    tot_other_s1 = sum(s.s1pr1_umi_other for s in samples)
    pooled_endo_share = tot_endo_s1 / tot_s1 if tot_s1 > 0 else 0.0
    pooled_t_share = tot_t_s1 / tot_s1 if tot_s1 > 0 else 0.0

    h1a_paired = _paired_contrast(
        [s.s1pr1_umi_endothelial for s in samples],
        [s.s1pr1_umi_t_cell for s in samples],
        alternative="greater",
    )
    h1a_pass = bool(
        pooled_endo_share > 0.50 and tot_endo_s1 > tot_t_s1 and h1a_paired["p_value"] < 0.05
    )

    red_vals = [s.s1pr1_removal_reduction_frac for s in samples]
    median_s1_red = float(np.median(red_vals)) if red_vals else 0.0
    h1b_paired = _paired_contrast(
        [s.compartments["whole_skin"].s1pr1_cp10k for s in samples],
        [s.compartments["non_endothelial"].s1pr1_cp10k for s in samples],
        alternative="greater",
    )
    h1b_pass = bool(median_s1_red >= 0.50 and h1b_paired["p_value"] < 0.01)

    # H2: Sealed S_TRM across compartments (LS vs HC primary, LS vs NL paired secondary)
    trm_by_comp: dict[str, Any] = {}
    for comp in ("whole_skin", "non_endothelial", "epidermal_proxy", "t_cell"):
        trm_by_comp[comp] = {
            "s_trm_ls_vs_hc": _unpaired_contrast(
                [s.compartments[comp].s_trm for s in ls],
                [s.compartments[comp].s_trm for s in hc],
                alternative="greater",
            ),
            "s_trm_ls_vs_nl_paired": _paired_contrast(
                [a.compartments[comp].s_trm for a, _ in paired_ls_nl],
                [b.compartments[comp].s_trm for _, b in paired_ls_nl],
                alternative="greater",
            ),
            "score_core_geom_ls_vs_hc": _unpaired_contrast(
                [s.compartments[comp].score_core_geom for s in ls],
                [s.compartments[comp].score_core_geom for s in hc],
                alternative="greater",
            ),
            "log_circ_ls_vs_hc": _unpaired_contrast(
                [s.compartments[comp].log_circ for s in ls],
                [s.compartments[comp].log_circ for s in hc],
                alternative="greater",
            ),
        }

    ws_auroc = trm_by_comp["whole_skin"]["s_trm_ls_vs_hc"]["auroc"]
    ws_g = trm_by_comp["whole_skin"]["s_trm_ls_vs_hc"]["hedges_g"]

    def _comp_rescues(comp: str) -> bool:
        c = trm_by_comp[comp]["s_trm_ls_vs_hc"]
        meets_bar = bool(c["auroc"] >= 0.80 and c["p_value"] < 0.05)
        improves = bool(c["auroc"] > ws_auroc or (c["auroc"] >= 0.80 and c["hedges_g"] > ws_g))
        return meets_bar and improves

    h2a_non_endo = _comp_rescues("non_endothelial")
    h2a_epi_proxy = _comp_rescues("epidermal_proxy")
    h2a_pass = h2a_non_endo or h2a_epi_proxy

    h2b_log_circ = _paired_contrast(
        [s.compartments["whole_skin"].log_circ for s in samples],
        [s.compartments["epidermal_proxy"].log_circ for s in samples],
        alternative="greater",
    )
    h2b_pass = bool(h2b_log_circ["p_value"] < 0.01)

    # H3: Independent whole-skin single-cell replication of sealed S_McSC
    mcsc_ws_ls_hc = _unpaired_contrast(
        [s.compartments["whole_skin"].s_mcsc for s in ls],
        [s.compartments["whole_skin"].s_mcsc for s in hc],
        alternative="less",
    )
    mcsc_ws_ls_nl = _paired_contrast(
        [a.compartments["whole_skin"].s_mcsc for a, _ in paired_ls_nl],
        [b.compartments["whole_skin"].s_mcsc for _, b in paired_ls_nl],
        alternative="less",
    )
    mcsc_epi_ls_hc = _unpaired_contrast(
        [s.compartments["epidermal_proxy"].s_mcsc for s in ls],
        [s.compartments["epidermal_proxy"].s_mcsc for s in hc],
        alternative="less",
    )
    mcsc_lineage_ls_hc = _unpaired_contrast(
        [s.compartments["whole_skin"].s_mcsc_lineage for s in ls],
        [s.compartments["whole_skin"].s_mcsc_lineage for s in hc],
        alternative="less",
    )
    mcsc_niche_ls_hc = _unpaired_contrast(
        [s.compartments["whole_skin"].s_mcsc_niche for s in ls],
        [s.compartments["whole_skin"].s_mcsc_niche for s in hc],
        alternative="less",
    )
    h3_pass = bool(mcsc_ws_ls_hc["auroc"] >= 0.80 and mcsc_ws_ls_hc["p_value"] < 0.05)

    # Mechanical verdicts
    if not h4_pass:
        trm_verdict = "POSITIVE_CONTROL_FAIL"
    elif h1a_pass and h1b_pass and h2a_pass:
        trm_verdict = "ENDOTHELIAL_CONFOUNDING_CONFIRMED_AND_RESCUED"
    elif h1a_pass and h1b_pass:
        trm_verdict = "ENDOTHELIAL_CONFOUNDING_CONFIRMED_NO_RESCUE"
    else:
        trm_verdict = "ENDOTHELIAL_HYPOTHESIS_REFUTED"

    mcsc_verdict = "MCSC_SC_REPLICATED" if (h4_pass and h3_pass) else "MCSC_SC_NOT_REPLICATED"

    return {
        "preregistration_id": "PREREG-TRM-SC-DECONV-2026-V1",
        "preregistration_sha256": prereg_sha256,
        "generated_at": datetime.now(UTC).isoformat(),
        "cohort": {
            "series": "GSE298871",
            "n_samples": len(samples),
            "n_ls": len(ls),
            "n_nl": len(nl),
            "n_hc": len(hc),
            "n_paired_ls_nl": len(paired_ls_nl),
            "total_cells_raw": sum(s.n_cells_raw for s in samples),
            "total_cells_qc": sum(s.n_cells_qc for s in samples),
            "total_endothelial_cells": sum(s.n_endothelial for s in samples),
            "total_t_cells": sum(s.n_t_cell for s in samples),
            "total_epidermal_proxy_cells": sum(s.n_epidermal_proxy for s in samples),
        },
        "h4_positive_control_melanocyte_loss": {
            "whole_skin_s_mel_diff_ls_vs_hc": h4_ls_hc,
            "pass": h4_pass,
        },
        "h1_endothelial_s1pr1": {
            "pooled_s1pr1_umi_total": tot_s1,
            "pooled_s1pr1_umi_endothelial": tot_endo_s1,
            "pooled_s1pr1_umi_t_cell": tot_t_s1,
            "pooled_s1pr1_umi_epidermal_non_t": tot_epi_non_t_s1,
            "pooled_s1pr1_umi_other": tot_other_s1,
            "pooled_endothelial_share": pooled_endo_share,
            "pooled_t_cell_share": pooled_t_share,
            "h1a_paired_endo_gt_t": h1a_paired,
            "h1a_pass": h1a_pass,
            "h1b_median_s1pr1_cp10k_reduction_frac": median_s1_red,
            "h1b_paired_ws_gt_non_endo": h1b_paired,
            "h1b_pass": h1b_pass,
        },
        "h2_compartment_trm_rescue": {
            "by_compartment": trm_by_comp,
            "h2a_non_endothelial_rescue": h2a_non_endo,
            "h2a_epidermal_proxy_rescue": h2a_epi_proxy,
            "h2a_pass": h2a_pass,
            "h2b_log_circ_ws_gt_epidermal": h2b_log_circ,
            "h2b_pass": h2b_pass,
        },
        "h3_mcsc_replication": {
            "whole_skin_s_mcsc_ls_vs_hc": mcsc_ws_ls_hc,
            "whole_skin_s_mcsc_ls_vs_nl_paired": mcsc_ws_ls_nl,
            "epidermal_proxy_s_mcsc_ls_vs_hc": mcsc_epi_ls_hc,
            "whole_skin_s_mcsc_lineage_ls_vs_hc": mcsc_lineage_ls_hc,
            "whole_skin_s_mcsc_niche_ls_vs_hc": mcsc_niche_ls_hc,
            "h3_pass": h3_pass,
        },
        "decision": {
            "h4_positive_control": h4_pass,
            "h1a_endo_s1pr1_dominant": h1a_pass,
            "h1b_endo_removal_reduces_s1pr1": h1b_pass,
            "h2a_trm_compartment_rescue": h2a_pass,
            "h2b_log_circ_elevated_in_whole_skin": h2b_pass,
            "h3_mcsc_replicated": h3_pass,
            "trm_deconvolution_verdict": trm_verdict,
            "mcsc_replication_verdict": mcsc_verdict,
        },
        "samples": [asdict(s) for s in samples],
    }


def _read_features_gz(raw_bytes: bytes) -> list[str]:
    symbols: list[str] = []
    with gzip.GzipFile(fileobj=io.BytesIO(raw_bytes), mode="rb") as gz:
        for line in gz:
            parts = line.decode("utf-8").rstrip("\r\n").split("\t")
            symbols.append(parts[1] if len(parts) >= 2 else parts[0])
    return symbols


def _read_mtx_gz_csc(raw_bytes: bytes) -> csc_array:
    with gzip.GzipFile(fileobj=io.BytesIO(raw_bytes), mode="rb") as gz:
        mat = mmread(gz, spmatrix=False)
    return csc_array(mat, dtype=np.float64)


def run_gse298871_deconvolution(
    tar_path: Path,
    *,
    prereg_sha256: str,
) -> dict[str, Any]:
    """Stream all 17 GSM 10x matrices from GSE298871_RAW.tar and evaluate H1-H4."""
    by_gsm: dict[str, dict[str, bytes]] = {}
    with tarfile.open(tar_path, "r") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            name = Path(member.name).name
            gsm = name.split("_", 1)[0]
            if gsm not in GSE298871_SAMPLES:
                continue
            if name.endswith("_features.tsv.gz"):
                kind = "features"
            elif name.endswith("_matrix.mtx.gz"):
                kind = "matrix"
            else:
                continue
            extracted = tf.extractfile(member)
            if extracted is None:
                continue
            by_gsm.setdefault(gsm, {})[kind] = extracted.read()

    results: list[SampleDeconvolutionResult] = []
    for gsm in sorted(GSE298871_SAMPLES):
        sample_label, group, patient_id = GSE298871_SAMPLES[gsm]
        blobs = by_gsm.get(gsm)
        if not blobs or "features" not in blobs or "matrix" not in blobs:
            raise FileNotFoundError(f"Missing features/matrix files for {gsm} in {tar_path}")
        genes = _read_features_gz(blobs["features"])
        mat = _read_mtx_gz_csc(blobs["matrix"])
        results.append(
            deconvolve_single_sample(
                gsm_id=gsm,
                sample_label=sample_label,
                group=group,
                patient_id=patient_id,
                gene_symbols=genes,
                count_matrix=mat,
            )
        )
    return evaluate_gse298871_results(results, prereg_sha256=prereg_sha256)
