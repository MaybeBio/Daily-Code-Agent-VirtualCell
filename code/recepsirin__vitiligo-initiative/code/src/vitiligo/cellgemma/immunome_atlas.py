"""Pre-registered Phase B: Cell-Type & Donor-Resolved Dual-Decoder Vitiligo Immunome Atlas.

Implements `PREREG-CELLGEMMA-IMMUNOME-ATLAS-2026-V6`
(`docs/cellgemma-immunome-atlas-preregistration.md`) across the two validated
human PBMC cytokine decoders (`parse` and `dong`, each AUROC 1.000):

- Track 4A (168 runs): 6 immune lineages (CD8+, CD4+, Treg, NK, Monocyte/DC, B cell)
  x 2 disease states (PV1-PV5 pooled vs HC1-HC3 pooled) x 7 mechanistic cytokines
  (IFNG, IL15, IL7, IL2, IL1B, IL10, TGFB1) x 2 decoders (`parse`, `dong`).
- Track 4B (128 runs): 8 individual human donors (PV1-PV5 vs HC1-HC3) across whole
  PBMCs (5 cytokines: IFNG, IL15, IL7, IL1B, IL10) and isolated CD8+ T cells
  (3 cytokines: IFNG, IL15, IL7) x 2 decoders (`parse`, `dong`) for true biological
  replicate patient-priming vs. baseline-ceiling statistics.
"""

from __future__ import annotations

import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import mannwhitneyu, pearsonr, ttest_ind

from vitiligo.cellgemma.baselines import (
    GSE231794_ALL_DONORS,
    GSE231794_HC_DONORS,
    GSE231794_PV_DONORS,
    IMMUNOME_LINEAGE_LABELS,
    IMMUNOME_LINEAGES,
    BaselineProfile,
    compute_pseudobulk_log2fc,
    load_immunome_baselines,
)
from vitiligo.cellgemma.benchmark import IFN_JAK_MODULE
from vitiligo.cellgemma.decoder import classify_sign_collapse
from vitiligo.cellgemma.engine import CellGemmaRunner, PerturbationResult
from vitiligo.cellgemma.immune_benchmark import score_immune_prediction
from vitiligo.logging import get_logger

logger = get_logger(__name__)

DEFAULT_IMMUNOME_ATLAS_JSON = Path("exports/cellgemma_immunome_atlas.json")
DEFAULT_IMMUNOME_ATLAS_MD = Path("exports/cellgemma-immunome-atlas-report.md")

IMMUNOME_DECODERS: tuple[str, ...] = ("parse", "dong")

TRACK4A_CYTOKINES: tuple[str, ...] = (
    "IFNG",
    "IL15",
    "IL7",
    "IL2",
    "IL1B",
    "IL10",
    "TGFB1",
)
TRACK4B_PBMC_CYTOKINES: tuple[str, ...] = ("IFNG", "IL15", "IL7", "IL1B", "IL10")
TRACK4B_CD8_CYTOKINES: tuple[str, ...] = ("IFNG", "IL15", "IL7")

CYTOKINE_MECHANISM_AXIS: dict[str, str] = {
    "IFNG": "th1_type2_ifn",
    "IL15": "gamma_c_trm_primary",
    "IL7": "gamma_c_escape",
    "IL2": "gamma_c_treg_selectivity",
    "IL1B": "innate_inflammasome",
    "IL10": "regulatory_tolerance",
    "TGFB1": "regulatory_residency_axis",
}

# Locked lineage-specific modules (verified 100% present in both `parse` and `dong`)
TREG_IDENTITY_GENES: tuple[str, ...] = (
    "FOXP3",
    "IL2RA",
    "CTLA4",
    "IKZF2",
    "TIGIT",
    "TNFRSF18",
    "TNFRSF4",
    "CCR4",
    "IL10",
    "TGFB1",
    "LRRC32",
    "STAT5A",
)
CD8_CYTOTOXIC_GENES: tuple[str, ...] = (
    "GZMB",
    "GZMA",
    "GZMH",
    "PRF1",
    "NKG7",
    "GNLY",
    "IFNG",
    "FASLG",
    "CST7",
    "KLRD1",
    "CCL5",
)
TRM_RESIDENCY_POS_GENES: tuple[str, ...] = (
    "ITGAE",
    "CD69",
    "CXCR6",
    "CXCR3",
    "ZNF683",
    "RUNX3",
    "PRDM1",
    "ITGA1",
)
TRM_RESIDENCY_NEG_GENES: tuple[str, ...] = (
    "S1PR1",
    "KLF2",
    "CCR7",
    "SELL",
)
MYELOID_INFLAMMASOME_GENES: tuple[str, ...] = (
    "IL1B",
    "IL1A",
    "IL1RN",
    "NLRP3",
    "CASP1",
    "TNF",
    "IL6",
    "CXCL8",
    "CCL3",
    "CCL4",
    "NFKBIA",
    "PTGS2",
    "S100A8",
    "S100A9",
)
BCELL_ACTIVATION_GENES: tuple[str, ...] = (
    "MS4A1",
    "CD79A",
    "CD19",
    "CD83",
    "CD69",
    "HLA-DRA",
    "HLA-DQA1",
    "IRF4",
    "PRDM1",
    "AICDA",
)

TRACKED_IMMUNOME_MARKERS: tuple[str, ...] = (
    "CXCL9",
    "CXCL10",
    "CXCL11",
    "STAT1",
    "IRF1",
    "IDO1",
    "SOCS1",
    "FOXP3",
    "IL2RA",
    "CTLA4",
    "GZMB",
    "PRF1",
    "ITGAE",
    "CD69",
    "IL1B",
    "IL1RN",
    "NLRP3",
    "IL10",
)

TRACK4B_SCORED_MODULES: tuple[str, ...] = (
    "ifn_jak_lfc",
    "trm_score_delta",
    "cd8_cytotoxic_lfc",
    "myeloid_inflammasome_lfc",
    "treg_identity_lfc",
)


def _mean_array_module(
    predicted_lfc: np.ndarray, g2i: dict[str, int], genes: tuple[str, ...]
) -> float:
    vals = [float(predicted_lfc[g2i[g]]) for g in genes if g in g2i]
    return float(np.mean(vals)) if vals else 0.0


def _mean_dict_module(lfc_map: dict[str, float], genes: tuple[str, ...]) -> float:
    vals = [lfc_map[g] for g in genes if g in lfc_map]
    return float(np.mean(vals)) if vals else 0.0


def _hedges_g(a: list[float], b: list[float]) -> float:
    """Small-sample bias-corrected Hedges' g (a minus b)."""
    if len(a) < 2 or len(b) < 2:
        return 0.0
    arr_a = np.asarray(a, dtype=np.float64)
    arr_b = np.asarray(b, dtype=np.float64)
    na, nb = len(arr_a), len(arr_b)
    va = float(np.var(arr_a, ddof=1))
    vb = float(np.var(arr_b, ddof=1))
    denom_df = na + nb - 2
    pooled_sd = float(np.sqrt(((na - 1) * va + (nb - 1) * vb) / denom_df)) if denom_df > 0 else 0.0
    if pooled_sd <= 1e-12:
        return 0.0
    d = (float(np.mean(arr_a)) - float(np.mean(arr_b))) / pooled_sd
    j = 1.0 - (3.0 / (4.0 * denom_df - 1.0)) if denom_df > 1 else 1.0
    return float(d * j)


def _two_group_stats(pv: list[float], hc: list[float]) -> dict[str, Any]:
    """Welch t-test, Mann-Whitney U, and Hedges' g for biological donor replicates."""
    pv_arr = np.asarray(pv, dtype=np.float64)
    hc_arr = np.asarray(hc, dtype=np.float64)
    pv_mean = float(np.mean(pv_arr)) if len(pv_arr) else 0.0
    hc_mean = float(np.mean(hc_arr)) if len(hc_arr) else 0.0
    pv_sd = float(np.std(pv_arr, ddof=1)) if len(pv_arr) > 1 else 0.0
    hc_sd = float(np.std(hc_arr, ddof=1)) if len(hc_arr) > 1 else 0.0
    delta = pv_mean - hc_mean
    if len(pv_arr) >= 2 and len(hc_arr) >= 2:
        if pv_sd <= 1e-12 and hc_sd <= 1e-12:
            welch_t = 0.0
            welch_p = 1.0
        else:
            t_res = ttest_ind(pv_arr, hc_arr, equal_var=False)
            welch_t = float(t_res.statistic) if np.isfinite(t_res.statistic) else 0.0
            welch_p = float(t_res.pvalue) if np.isfinite(t_res.pvalue) else 1.0
        mw_res = mannwhitneyu(pv_arr, hc_arr, alternative="two-sided")
        mw_p = float(mw_res.pvalue) if np.isfinite(mw_res.pvalue) else 1.0
    else:
        welch_t = 0.0
        welch_p = 1.0
        mw_p = 1.0
    return {
        "n_pv": len(pv),
        "n_hc": len(hc),
        "pv_mean": round(pv_mean, 4),
        "pv_sd": round(pv_sd, 4),
        "hc_mean": round(hc_mean, 4),
        "hc_sd": round(hc_sd, 4),
        "delta_pv_minus_hc": round(delta, 4),
        "hedges_g": round(_hedges_g(pv, hc), 3),
        "welch_t": round(welch_t, 3),
        "welch_p": round(welch_p, 5),
        "mw_p": round(mw_p, 5),
    }


def score_immunome_prediction(
    res: PerturbationResult,
    *,
    track: str,
    lineage: str,
    disease_group: str,
    donor_id: str | None = None,
) -> dict[str, Any]:
    """Score one Phase B prediction across IFN/JAK, sealed S_TRM, and 5 immune lineage modules."""
    base = score_immune_prediction(res)
    g2i = {g.upper(): i for i, g in enumerate(res.genes)}

    treg_lfc = _mean_array_module(res.predicted_lfc, g2i, TREG_IDENTITY_GENES)
    cd8_cyto_lfc = _mean_array_module(res.predicted_lfc, g2i, CD8_CYTOTOXIC_GENES)
    trm_pos_lfc = _mean_array_module(res.predicted_lfc, g2i, TRM_RESIDENCY_POS_GENES)
    trm_neg_lfc = _mean_array_module(res.predicted_lfc, g2i, TRM_RESIDENCY_NEG_GENES)
    trm_residency_lfc = trm_pos_lfc - trm_neg_lfc
    myeloid_lfc = _mean_array_module(res.predicted_lfc, g2i, MYELOID_INFLAMMASOME_GENES)
    bcell_lfc = _mean_array_module(res.predicted_lfc, g2i, BCELL_ACTIVATION_GENES)

    up_set = set(res.up_genes)
    down_set = set(res.down_genes)
    marker_lfcs = {
        g: round(float(res.predicted_lfc[g2i[g]]), 4) for g in TRACKED_IMMUNOME_MARKERS if g in g2i
    }

    cyt = res.perturbation_name.removeprefix("CYTOKINE:").strip()
    ifn_mod = base["ifn_jak_module"]
    trm_idx = base["trm_index"]
    sc = classify_sign_collapse(res.raw_text)
    return {
        "track": track,
        "decoder": res.dataset,
        "baseline_id": res.baseline_id,
        "lineage": lineage,
        "lineage_label": IMMUNOME_LINEAGE_LABELS.get(lineage, lineage),
        "disease_group": disease_group,
        "donor_id": donor_id or f"{disease_group}_pooled",
        "cytokine": cyt,
        "mechanism_axis": CYTOKINE_MECHANISM_AXIS.get(cyt, "other"),
        "seed": res.seed,
        "cache_key": res.cache_key,
        "sign_collapse_kind": sc["sign_collapse_kind"],
        "has_sign_collapse": sc["has_sign_collapse"],
        "first_break_word_idx": sc["first_break_word_idx"],
        "ifn_jak_lfc": round(float(ifn_mod["mean_lfc"]), 4),
        "ifn_jak_hits": int(ifn_mod["n_up_hits"]),
        "trm_score_ctrl": round(float(trm_idx["ctrl_trm_score"]), 4),
        "trm_score_pred": round(float(trm_idx["pred_trm_score"]), 4),
        "trm_score_delta": round(float(trm_idx["delta_trm_score"]), 4),
        "treg_identity_lfc": round(treg_lfc, 4),
        "treg_identity_up_hits": sum(1 for g in TREG_IDENTITY_GENES if g in up_set),
        "cd8_cytotoxic_lfc": round(cd8_cyto_lfc, 4),
        "cd8_cytotoxic_up_hits": sum(1 for g in CD8_CYTOTOXIC_GENES if g in up_set),
        "trm_residency_lfc": round(trm_residency_lfc, 4),
        "myeloid_inflammasome_lfc": round(myeloid_lfc, 4),
        "myeloid_inflammasome_up_hits": sum(1 for g in MYELOID_INFLAMMASOME_GENES if g in up_set),
        "bcell_activation_lfc": round(bcell_lfc, 4),
        "foxp3_lfc": marker_lfcs.get("FOXP3", 0.0),
        "il2ra_lfc": marker_lfcs.get("IL2RA", 0.0),
        "itgae_lfc": marker_lfcs.get("ITGAE", 0.0),
        "gzmb_lfc": marker_lfcs.get("GZMB", 0.0),
        "il1b_lfc": marker_lfcs.get("IL1B", 0.0),
        "il1rn_lfc": marker_lfcs.get("IL1RN", 0.0),
        "foxp3_direction": (
            "up" if "FOXP3" in up_set else "down" if "FOXP3" in down_set else "none"
        ),
        "n_up": base["n_up"],
        "n_down": base["n_down"],
        "is_truncated": base["is_truncated"],
        "marker_lfcs": marker_lfcs,
        "top_up": base["top_up"][:8],
        "top_down": base["top_down"][:8],
    }


def summarize_observed_immunome(
    profiles: dict[str, BaselineProfile],
    donor_cell_counts: dict[str, dict[str, int]],
) -> dict[str, Any]:
    """Compute real observed GSE231794 lineage proportions and baseline PV vs. HC shifts."""
    proportions: list[dict[str, Any]] = []
    for lin in IMMUNOME_LINEAGES:
        pv_pct = [
            100.0 * donor_cell_counts[d].get(lin, 0) / max(1, donor_cell_counts[d].get("all", 1))
            for d in GSE231794_PV_DONORS
        ]
        hc_pct = [
            100.0 * donor_cell_counts[d].get(lin, 0) / max(1, donor_cell_counts[d].get("all", 1))
            for d in GSE231794_HC_DONORS
        ]
        stats = _two_group_stats(pv_pct, hc_pct)
        pv_cells = sum(donor_cell_counts[d].get(lin, 0) for d in GSE231794_PV_DONORS)
        hc_cells = sum(donor_cell_counts[d].get(lin, 0) for d in GSE231794_HC_DONORS)
        ratio = (stats["pv_mean"] / stats["hc_mean"]) if stats["hc_mean"] > 1e-9 else 0.0
        proportions.append(
            {
                "lineage": lin,
                "lineage_label": IMMUNOME_LINEAGE_LABELS[lin],
                "pv_total_cells": pv_cells,
                "hc_total_cells": hc_cells,
                "pv_pct_mean": round(stats["pv_mean"], 2),
                "pv_pct_sd": round(stats["pv_sd"], 2),
                "hc_pct_mean": round(stats["hc_mean"], 2),
                "hc_pct_sd": round(stats["hc_sd"], 2),
                "pv_to_hc_ratio": round(ratio, 2),
                "welch_p": stats["welch_p"],
                "mw_p": stats["mw_p"],
            }
        )

    baseline_pv_vs_hc: list[dict[str, Any]] = []
    for lin in IMMUNOME_LINEAGES:
        pv_prof = profiles[f"gse231794_pv_lineage_{lin}"]
        hc_prof = profiles[f"gse231794_hc_lineage_{lin}"]
        lfc = compute_pseudobulk_log2fc(pv_prof, hc_prof)
        trm_res = _mean_dict_module(lfc, TRM_RESIDENCY_POS_GENES) - _mean_dict_module(
            lfc, TRM_RESIDENCY_NEG_GENES
        )
        baseline_pv_vs_hc.append(
            {
                "lineage": lin,
                "lineage_label": IMMUNOME_LINEAGE_LABELS[lin],
                "pv_cells": pv_prof.n_cells_or_samples,
                "hc_cells": hc_prof.n_cells_or_samples,
                "ifn_jak_log2fc": round(_mean_dict_module(lfc, IFN_JAK_MODULE), 4),
                "treg_identity_log2fc": round(_mean_dict_module(lfc, TREG_IDENTITY_GENES), 4),
                "cd8_cytotoxic_log2fc": round(_mean_dict_module(lfc, CD8_CYTOTOXIC_GENES), 4),
                "trm_residency_log2fc": round(trm_res, 4),
                "myeloid_inflammasome_log2fc": round(
                    _mean_dict_module(lfc, MYELOID_INFLAMMASOME_GENES), 4
                ),
                "bcell_activation_log2fc": round(_mean_dict_module(lfc, BCELL_ACTIVATION_GENES), 4),
            }
        )

    return {
        "n_pv_donors": len(GSE231794_PV_DONORS),
        "n_hc_donors": len(GSE231794_HC_DONORS),
        "pv_total_cells": sum(donor_cell_counts[d].get("all", 0) for d in GSE231794_PV_DONORS),
        "hc_total_cells": sum(donor_cell_counts[d].get("all", 0) for d in GSE231794_HC_DONORS),
        "lineage_proportions": proportions,
        "baseline_pv_vs_hc_modules": baseline_pv_vs_hc,
    }


def evaluate_track4a_hypotheses(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Evaluate pre-registered Track 4A hypotheses H-I1, H-I2a, H-I2b, and H-I3."""
    by_key: dict[tuple[str, str, str, str], dict[str, Any]] = {
        (str(r["decoder"]), str(r["disease_group"]), str(r["lineage"]), str(r["cytokine"])): r
        for r in rows
    }

    # H-I1: Cross-decoder concordance across all matched (disease, lineage, cytokine) pairs
    parse_vals: list[float] = []
    dong_vals: list[float] = []
    parse_clean_vals: list[float] = []
    dong_clean_vals: list[float] = []
    parse_myeloid: list[float] = []
    dong_myeloid: list[float] = []
    parse_treg: list[float] = []
    dong_treg: list[float] = []
    sign_agree = 0
    sign_total = 0

    for grp in ("pv", "hc"):
        for lin in IMMUNOME_LINEAGES:
            for cyt in TRACK4A_CYTOKINES:
                rp = by_key.get(("parse", grp, lin, cyt))
                rd = by_key.get(("dong", grp, lin, cyt))
                if rp is None or rd is None:
                    continue
                vp = float(rp["ifn_jak_lfc"])
                vd = float(rd["ifn_jak_lfc"])
                parse_vals.append(vp)
                dong_vals.append(vd)
                if not rp.get("has_sign_collapse") and not rd.get("has_sign_collapse"):
                    parse_clean_vals.append(vp)
                    dong_clean_vals.append(vd)
                parse_myeloid.append(float(rp["myeloid_inflammasome_lfc"]))
                dong_myeloid.append(float(rd["myeloid_inflammasome_lfc"]))
                parse_treg.append(float(rp["treg_identity_lfc"]))
                dong_treg.append(float(rd["treg_identity_lfc"]))
                if abs(vp) >= 0.05 or abs(vd) >= 0.05:
                    sign_total += 1
                    if (vp >= 0 and vd >= 0) or (vp < 0 and vd < 0):
                        sign_agree += 1

    def _safe_r(a: list[float], b: list[float]) -> tuple[float, float]:
        if len(a) < 3 or np.std(a) < 1e-12 or np.std(b) < 1e-12:
            return 0.0, 1.0
        r_val, p_val = pearsonr(a, b)
        return float(r_val), float(p_val)

    r_ifn, p_ifn = _safe_r(parse_vals, dong_vals)
    r_ifn_clean, p_ifn_clean = _safe_r(parse_clean_vals, dong_clean_vals)
    r_mye, p_mye = _safe_r(parse_myeloid, dong_myeloid)
    r_treg, p_treg = _safe_r(parse_treg, dong_treg)
    sign_rate = (sign_agree / sign_total) if sign_total > 0 else 0.0
    hi1_pass = r_ifn >= 0.70 and p_ifn < 1e-6

    qc_by_kind: dict[str, int] = {}
    for r in rows:
        k = str(r.get("sign_collapse_kind", "none"))
        qc_by_kind[k] = qc_by_kind.get(k, 0) + 1

    # H-I2a: IL1B myeloid inflammasome specificity in mono_dc vs 5 lymphoid lineages
    lymphoid = ("cd8", "cd4", "treg", "nk", "bcell")
    il1b_checks: list[dict[str, Any]] = []
    for dec in IMMUNOME_DECODERS:
        for grp in ("pv", "hc"):
            mono_row = by_key.get((dec, grp, "mono_dc", "IL1B"))
            lym_rows = [by_key.get((dec, grp, lin, "IL1B")) for lin in lymphoid]
            lym_vals = [float(r["myeloid_inflammasome_lfc"]) for r in lym_rows if r is not None]
            mono_val = float(mono_row["myeloid_inflammasome_lfc"]) if mono_row is not None else 0.0
            lym_mean = float(np.mean(lym_vals)) if lym_vals else 0.0
            margin = mono_val - lym_mean
            il1b_checks.append(
                {
                    "decoder": dec,
                    "disease_group": grp,
                    "mono_dc_lfc": round(mono_val, 4),
                    "lymphoid_mean_lfc": round(lym_mean, 4),
                    "myeloid_margin": round(margin, 4),
                    "passed": margin >= 0.10,
                }
            )
    hi2a_pass = bool(il1b_checks) and all(c["passed"] for c in il1b_checks)

    # H-I2b: Treg-Sparing Selectivity Index (Treg_Identity in Treg minus IFN_JAK / Cyto in CD8)
    selectivity_rows: list[dict[str, Any]] = []
    for grp in ("pv", "hc"):
        for cyt in TRACK4A_CYTOKINES:
            dec_si_treg: dict[str, float] = {}
            dec_si_cyto: dict[str, float] = {}
            treg_vals_c: list[float] = []
            cd8_ifn_c: list[float] = []
            cd8_cyto_c: list[float] = []
            for dec in IMMUNOME_DECODERS:
                r_treg_row = by_key.get((dec, grp, "treg", cyt))
                r_cd8_row = by_key.get((dec, grp, "cd8", cyt))
                if r_treg_row is None or r_cd8_row is None:
                    continue
                t_val = float(r_treg_row["treg_identity_lfc"])
                c_ifn = float(r_cd8_row["ifn_jak_lfc"])
                c_cyto = float(r_cd8_row["cd8_cytotoxic_lfc"])
                dec_si_treg[dec] = t_val - c_ifn
                dec_si_cyto[dec] = t_val - c_cyto
                treg_vals_c.append(t_val)
                cd8_ifn_c.append(c_ifn)
                cd8_cyto_c.append(c_cyto)
            selectivity_rows.append(
                {
                    "disease_group": grp,
                    "cytokine": cyt,
                    "mechanism_axis": CYTOKINE_MECHANISM_AXIS.get(cyt, "other"),
                    "treg_identity_mean": round(float(np.mean(treg_vals_c)), 4)
                    if treg_vals_c
                    else 0.0,
                    "cd8_ifn_jak_mean": round(float(np.mean(cd8_ifn_c)), 4) if cd8_ifn_c else 0.0,
                    "cd8_cytotoxic_mean": round(float(np.mean(cd8_cyto_c)), 4)
                    if cd8_cyto_c
                    else 0.0,
                    "parse_si_treg": round(dec_si_treg.get("parse", 0.0), 4),
                    "dong_si_treg": round(dec_si_treg.get("dong", 0.0), 4),
                    "consensus_si_treg": round(float(np.mean(list(dec_si_treg.values()))), 4)
                    if dec_si_treg
                    else 0.0,
                    "parse_si_cyto": round(dec_si_cyto.get("parse", 0.0), 4),
                    "dong_si_cyto": round(dec_si_cyto.get("dong", 0.0), 4),
                    "consensus_si_cyto": round(float(np.mean(list(dec_si_cyto.values()))), 4)
                    if dec_si_cyto
                    else 0.0,
                }
            )
    selectivity_rows.sort(
        key=lambda r: (r["disease_group"] != "pv", -float(r["consensus_si_treg"]))
    )

    # Check H-I2b in PV: IL2, IL10, TGFB1 all beat max(IFNG, IL15) in BOTH decoders on SI_Treg
    pv_sel = {r["cytokine"]: r for r in selectivity_rows if r["disease_group"] == "pv"}
    hi2b_pass = True
    for dec_col in ("parse_si_treg", "dong_si_treg"):
        eff_max = max(
            float(pv_sel.get("IFNG", {}).get(dec_col, 0.0)),
            float(pv_sel.get("IL15", {}).get(dec_col, 0.0)),
        )
        for tol_cyt in ("IL2", "IL10", "TGFB1"):
            if float(pv_sel.get(tol_cyt, {}).get(dec_col, -999.0)) <= eff_max:
                hi2b_pass = False

    # H-I3: Lineage-intrinsic gamma-c redundancy (IL7 & IL2 >= 40% of IL15 in PV cd8 & nk)
    gc_checks: list[dict[str, Any]] = []
    for dec in IMMUNOME_DECODERS:
        for lin in ("cd8", "nk"):
            r15 = by_key.get((dec, "pv", lin, "IL15"))
            r7 = by_key.get((dec, "pv", lin, "IL7"))
            r2 = by_key.get((dec, "pv", lin, "IL2"))
            v15 = float(r15["ifn_jak_lfc"]) if r15 is not None else 0.0
            v7 = float(r7["ifn_jak_lfc"]) if r7 is not None else 0.0
            v2 = float(r2["ifn_jak_lfc"]) if r2 is not None else 0.0
            frac7 = (v7 / v15) if v15 > 0.05 else 0.0
            frac2 = (v2 / v15) if v15 > 0.05 else 0.0
            gc_checks.append(
                {
                    "decoder": dec,
                    "lineage": lin,
                    "il15_ifn_lfc": round(v15, 4),
                    "il7_ifn_lfc": round(v7, 4),
                    "il2_ifn_lfc": round(v2, 4),
                    "il7_fraction_of_il15": round(frac7, 3),
                    "il2_fraction_of_il15": round(frac2, 3),
                    "passed": (v15 > 0.15 and frac7 >= 0.40 and frac2 >= 0.40),
                }
            )
    hi3_pass = bool(gc_checks) and all(c["passed"] for c in gc_checks)

    # Dual-decoder consensus lineage x cytokine heatmap table (PV and HC)
    consensus_matrix: list[dict[str, Any]] = []
    for grp in ("pv", "hc"):
        for lin in IMMUNOME_LINEAGES:
            for cyt in TRACK4A_CYTOKINES:
                rp = by_key.get(("parse", grp, lin, cyt))
                rd = by_key.get(("dong", grp, lin, cyt))
                if rp is None and rd is None:
                    continue
                both = [r for r in (rp, rd) if r is not None]
                consensus_matrix.append(
                    {
                        "disease_group": grp,
                        "lineage": lin,
                        "lineage_label": IMMUNOME_LINEAGE_LABELS[lin],
                        "cytokine": cyt,
                        "parse_ifn_jak_lfc": float(rp["ifn_jak_lfc"]) if rp else None,
                        "dong_ifn_jak_lfc": float(rd["ifn_jak_lfc"]) if rd else None,
                        "mean_ifn_jak_lfc": round(
                            float(np.mean([float(r["ifn_jak_lfc"]) for r in both])), 4
                        ),
                        "mean_trm_delta": round(
                            float(np.mean([float(r["trm_score_delta"]) for r in both])), 4
                        ),
                        "mean_treg_identity_lfc": round(
                            float(np.mean([float(r["treg_identity_lfc"]) for r in both])), 4
                        ),
                        "mean_cd8_cytotoxic_lfc": round(
                            float(np.mean([float(r["cd8_cytotoxic_lfc"]) for r in both])), 4
                        ),
                        "mean_trm_residency_lfc": round(
                            float(np.mean([float(r["trm_residency_lfc"]) for r in both])), 4
                        ),
                        "mean_myeloid_inflammasome_lfc": round(
                            float(np.mean([float(r["myeloid_inflammasome_lfc"]) for r in both])),
                            4,
                        ),
                        "mean_bcell_activation_lfc": round(
                            float(np.mean([float(r["bcell_activation_lfc"]) for r in both])), 4
                        ),
                    }
                )

    return {
        "h_i1_dual_decoder_concordance": {
            "n_matched_pairs": len(parse_vals),
            "ifn_jak_pearson_r": round(r_ifn, 4),
            "ifn_jak_pearson_p": float(f"{p_ifn:.3e}"),
            "balanced_only_n_pairs": len(parse_clean_vals),
            "balanced_only_ifn_pearson_r": round(r_ifn_clean, 4),
            "balanced_only_ifn_pearson_p": float(f"{p_ifn_clean:.3e}"),
            "myeloid_pearson_r": round(r_mye, 4),
            "myeloid_pearson_p": float(f"{p_mye:.3e}"),
            "treg_pearson_r": round(r_treg, 4),
            "treg_pearson_p": float(f"{p_treg:.3e}"),
            "active_sign_concordance": round(sign_rate, 4),
            "passed": hi1_pass,
            "verdict": "PASS" if hi1_pass else "FAIL",
        },
        "qc_sign_collapse": {
            "n_total_runs": len(rows),
            "n_collapsed_runs": sum(1 for r in rows if r.get("has_sign_collapse")),
            "by_kind": qc_by_kind,
        },
        "h_i2a_il1b_myeloid_specificity": {
            "checks": il1b_checks,
            "passed": hi2a_pass,
            "verdict": "PASS" if hi2a_pass else "FAIL",
        },
        "h_i2b_treg_selectivity": {
            "passed": hi2b_pass,
            "verdict": "PASS" if hi2b_pass else "FAIL",
            "table": selectivity_rows,
        },
        "h_i3_gamma_c_lineage_redundancy": {
            "checks": gc_checks,
            "passed": hi3_pass,
            "verdict": "PASS" if hi3_pass else "FAIL",
        },
        "consensus_matrix": consensus_matrix,
    }


def evaluate_track4b_hypotheses(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Evaluate Track 4B donor-replicate priming (H-I4) and inter-donor variance (H-I5)."""
    # Group rows by (compartment, cytokine, decoder, disease_group)
    grouped: dict[tuple[str, str, str, str], list[dict[str, Any]]] = {}
    for r in rows:
        key = (
            str(r["lineage"]),
            str(r["cytokine"]),
            str(r["decoder"]),
            str(r["disease_group"]),
        )
        grouped.setdefault(key, []).append(r)

    compartments_and_cytokines: list[tuple[str, str]] = [
        ("pbmc", c) for c in TRACK4B_PBMC_CYTOKINES
    ] + [("cd8", c) for c in TRACK4B_CD8_CYTOKINES]

    contrasts: list[dict[str, Any]] = []
    parse_sds: list[float] = []
    dong_sds: list[float] = []

    for comp, cyt in compartments_and_cytokines:
        for mod in TRACK4B_SCORED_MODULES:
            per_dec: dict[str, dict[str, Any]] = {}
            for dec in IMMUNOME_DECODERS:
                pv_rows = grouped.get((comp, cyt, dec, "pv"), [])
                hc_rows = grouped.get((comp, cyt, dec, "hc"), [])
                pv_vals = [float(r[mod]) for r in pv_rows]
                hc_vals = [float(r[mod]) for r in hc_rows]
                st = _two_group_stats(pv_vals, hc_vals)
                per_dec[dec] = st
                if mod == "ifn_jak_lfc":
                    if dec == "parse":
                        parse_sds.extend([st["pv_sd"], st["hc_sd"]])
                    else:
                        dong_sds.extend([st["pv_sd"], st["hc_sd"]])

            sp = per_dec["parse"]
            sd = per_dec["dong"]
            dp = float(sp["delta_pv_minus_hc"])
            dd = float(sd["delta_pv_minus_hc"])
            same_sign = (dp > 0 and dd > 0) or (dp < 0 and dd < 0)
            sig_p = (float(sp["welch_p"]) < 0.05 and abs(float(sp["hedges_g"])) >= 1.0) or (
                float(sd["welch_p"]) < 0.05 and abs(float(sd["hedges_g"])) >= 1.0
            )
            if not same_sign:
                status = "DECODER_DISCORDANT"
            elif sig_p and dp > 0:
                status = "VALIDATED_PRIMING"
            elif sig_p and dp < 0:
                status = "VALIDATED_CEILING_BLUNTING"
            else:
                status = "CONCORDANT_NS"

            contrasts.append(
                {
                    "compartment": comp,
                    "cytokine": cyt,
                    "module": mod,
                    "parse": sp,
                    "dong": sd,
                    "mean_delta_pv_minus_hc": round(0.5 * (dp + dd), 4),
                    "same_sign": same_sign,
                    "status": status,
                }
            )

    validated = [
        c for c in contrasts if c["status"] in ("VALIDATED_PRIMING", "VALIDATED_CEILING_BLUNTING")
    ]
    parse_mean_sd = float(np.mean(parse_sds)) if parse_sds else 0.0
    dong_mean_sd = float(np.mean(dong_sds)) if dong_sds else 0.0
    variance_ratio = (parse_mean_sd / dong_mean_sd) if dong_mean_sd > 1e-12 else 0.0

    return {
        "n_contrasts": len(contrasts),
        "n_validated_donor_shifts": len(validated),
        "validated_shifts": validated,
        "all_contrasts": contrasts,
        "h_i5_inter_donor_variance": {
            "parse_mean_ifn_sd": round(parse_mean_sd, 4),
            "dong_mean_ifn_sd": round(dong_mean_sd, 4),
            "parse_to_dong_sd_ratio": round(variance_ratio, 3),
            "dong_lower_variance": dong_mean_sd < parse_mean_sd,
            "verdict": (
                "DONG_LOWER_INTER_DONOR_SD"
                if dong_mean_sd < parse_mean_sd
                else "PARSE_LOWER_OR_EQUAL_SD"
            ),
        },
    }


def render_immunome_atlas_markdown(payload: dict[str, Any]) -> str:
    """Render concise Markdown report for the Phase B dual-decoder immunome atlas."""
    obs = payload["observed_cohort"]
    t4a = payload["track4a_summary"]
    t4b = payload["track4b_summary"]
    hi1 = t4a["h_i1_dual_decoder_concordance"]
    hi2a = t4a["h_i2a_il1b_myeloid_specificity"]
    hi2b = t4a["h_i2b_treg_selectivity"]
    hi3 = t4a["h_i3_gamma_c_lineage_redundancy"]
    hi5 = t4b["h_i5_inter_donor_variance"]

    lines = [
        "# CellGemma Phase B: Cell-Type & Donor-Resolved Vitiligo Immunome Atlas",
        "",
        f"**Pre-Registration:** `{payload['preregistration_id']}`  ",
        f"**Generated:** `{payload['generated_at']}`  ",
        f"**Evaluations:** `{payload['n_track4a_runs']}` Track 4A (6 lineages x 2 states x 7 cytokines x 2 decoders) + "
        f"`{payload['n_track4b_runs']}` Track 4B (8 donors x 2 compartments x 2 decoders) = "
        f"`{payload['n_total_runs']}` dual-decoder runs (`parse` + `dong`).",
        "",
        "## 1. Pre-Registered Verdict Summary",
        "",
        "| Hypothesis | Pre-Registered Question | Verdict | Key Metric |",
        "|---|---|---|---|",
        f"| **H-I1** | Dual-decoder (`parse` vs `dong`) cross-lineage concordance (N={hi1['n_matched_pairs']} pairs) | **{hi1['verdict']}** | "
        f"IFN/JAK r={hi1['ifn_jak_pearson_r']:+.3f} (p={hi1['ifn_jak_pearson_p']:.2e}; balanced-only N={hi1['balanced_only_n_pairs']} r={hi1['balanced_only_ifn_pearson_r']:+.3f}); Myeloid r={hi1['myeloid_pearson_r']:+.3f}; sign agreement={100 * hi1['active_sign_concordance']:.1f}% |",
        f"| **H-I2a** | `IL1B` myeloid inflammasome specificity (`mono_dc` vs lymphoid margin >= +0.10 in both decoders) | **{hi2a['verdict']}** | "
        + "; ".join(
            f"{c['decoder']}/{c['disease_group'].upper()} {c['myeloid_margin']:+.3f}"
            for c in hi2a["checks"]
        )
        + " |",
        f"| **H-I2b** | Treg-sparing selectivity (`IL2`, `IL10`, `TGFB1` > `IFNG`, `IL15` in PV, both decoders) | **{hi2b['verdict']}** | "
        + "; ".join(
            f"{r['cytokine']} SI={r['consensus_si_treg']:+.3f}"
            for r in hi2b["table"]
            if r["disease_group"] == "pv"
        )
        + " |",
        f"| **H-I3** | Lineage-intrinsic gamma-c escape (`IL7` & `IL2` >= 40% of `IL15` in PV `cd8` & `nk`) | **{hi3['verdict']}** | "
        + "; ".join(
            f"{c['decoder']}/{c['lineage']} IL7={100 * c['il7_fraction_of_il15']:.0f}%, IL2={100 * c['il2_fraction_of_il15']:.0f}%"
            for c in hi3["checks"]
        )
        + " |",
        f"| **H-I4** | Biological-replicate patient priming vs ceiling (`PV1-PV5` vs `HC1-HC3`, dual-decoder) | "
        f"**{t4b['n_validated_donor_shifts']} validated shifts** | Out of {t4b['n_contrasts']} `(compartment, cytokine, module)` tests |",
        f"| **H-I5** | Biological inter-donor variance (`dong` vs `parse`) | **{hi5['verdict']}** | "
        f"`dong` mean IFN SD={hi5['dong_mean_ifn_sd']:.4f} vs `parse`={hi5['parse_mean_ifn_sd']:.4f} ({hi5['parse_to_dong_sd_ratio']:.2f}x) |",
        "",
        "## 2. Real Observed GSE231794 Cohort Composition (135,256 Single Cells)",
        "",
        "| Lineage | PV Cells (5 Donors) | HC Cells (3 Donors) | PV % (Mean +/- SD) | HC % (Mean +/- SD) | PV/HC Ratio | Welch p |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in obs["lineage_proportions"]:
        lines.append(
            f"| {row['lineage_label']} | {row['pv_total_cells']:,} | {row['hc_total_cells']:,} | "
            f"{row['pv_pct_mean']:.2f}% +/- {row['pv_pct_sd']:.2f}% | "
            f"{row['hc_pct_mean']:.2f}% +/- {row['hc_pct_sd']:.2f}% | "
            f"{row['pv_to_hc_ratio']:.2f}x | {row['welch_p']:.4f} |"
        )

    lines.extend(
        [
            "",
            "## 3. Track 4A: Treg-Sparing vs. CD8+ Effector Selectivity (PV Cohort, Dual-Decoder Consensus)",
            "",
            "| Cytokine | Axis | Treg Identity (Treg) | CD8+ IFN/JAK | CD8+ Cytotoxic | Parse SI_Treg | Dong SI_Treg | Consensus SI_Treg | Consensus SI_Cyto |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for row in hi2b["table"]:
        if row["disease_group"] != "pv":
            continue
        lines.append(
            f"| **{row['cytokine']}** | `{row['mechanism_axis']}` | "
            f"{row['treg_identity_mean']:+.4f} | {row['cd8_ifn_jak_mean']:+.4f} | "
            f"{row['cd8_cytotoxic_mean']:+.4f} | {row['parse_si_treg']:+.4f} | "
            f"{row['dong_si_treg']:+.4f} | **{row['consensus_si_treg']:+.4f}** | "
            f"{row['consensus_si_cyto']:+.4f} |"
        )

    lines.extend(
        [
            "",
            "## 4. Track 4B: Donor-Replicate Patient Priming & Ceiling Shifts (PV1-PV5 vs HC1-HC3)",
            "",
            "| Compartment | Cytokine | Module | Parse Delta (p, g) | Dong Delta (p, g) | Consensus Status |",
            "|---|---|---|---:|---:|---|",
        ]
    )
    for c in t4b["all_contrasts"]:
        if c["module"] != "ifn_jak_lfc" and c["status"] not in (
            "VALIDATED_PRIMING",
            "VALIDATED_CEILING_BLUNTING",
        ):
            continue
        sp, sd = c["parse"], c["dong"]
        lines.append(
            f"| `{c['compartment']}` | **{c['cytokine']}** | `{c['module']}` | "
            f"{sp['delta_pv_minus_hc']:+.4f} (p={sp['welch_p']:.4f}, g={sp['hedges_g']:+.2f}) | "
            f"{sd['delta_pv_minus_hc']:+.4f} (p={sd['welch_p']:.4f}, g={sd['hedges_g']:+.2f}) | "
            f"**{c['status']}** |"
        )

    lines.append("")
    return "\n".join(lines)


def run_immunome_atlas(
    *,
    runner: CellGemmaRunner | None = None,
    batch_size: int = 4,
    seed: int = 42,
    temperature: float = 0.7,
    max_new_tokens: int = 512,
    force_rerun: bool = False,
    output_json: Path = DEFAULT_IMMUNOME_ATLAS_JSON,
    output_md: Path = DEFAULT_IMMUNOME_ATLAS_MD,
) -> dict[str, Any]:
    """Execute the full pre-registered Phase B dual-decoder immunome atlas."""
    cg = runner or CellGemmaRunner()
    profiles, donor_cell_counts = load_immunome_baselines()
    observed = summarize_observed_immunome(profiles, donor_cell_counts)

    # Track 4A: 6 lineages x 2 disease states x 7 cytokines x 2 decoders = 168 runs
    track4a_rows: list[dict[str, Any]] = []
    for dec in IMMUNOME_DECODERS:
        for grp in ("pv", "hc"):
            for lin in IMMUNOME_LINEAGES:
                bid = f"gse231794_{grp}_lineage_{lin}"
                prof = profiles[bid]
                logger.info(
                    "Track 4A [%s] %s (%d cells): %d cytokines",
                    dec,
                    bid,
                    prof.n_cells_or_samples,
                    len(TRACK4A_CYTOKINES),
                )
                preds = cg.predict_cytokines_batch(
                    baseline=prof,
                    cytokine_specs=[(c, [c]) for c in TRACK4A_CYTOKINES],
                    dataset=dec,
                    seed=seed,
                    temperature=temperature,
                    max_new_tokens=max_new_tokens,
                    batch_size=batch_size,
                    force_rerun=force_rerun,
                )
                for res in preds:
                    track4a_rows.append(
                        score_immunome_prediction(
                            res,
                            track="track4a_lineage_atlas",
                            lineage=lin,
                            disease_group=grp,
                            donor_id=f"{grp}_pooled",
                        )
                    )

    # Track 4B: 8 individual donors x 2 compartments x 2 decoders = 128 runs
    track4b_rows: list[dict[str, Any]] = []
    for dec in IMMUNOME_DECODERS:
        for comp, cyts in (
            ("pbmc", TRACK4B_PBMC_CYTOKINES),
            ("cd8", TRACK4B_CD8_CYTOKINES),
        ):
            for donor_id in GSE231794_ALL_DONORS:
                grp = "pv" if donor_id in GSE231794_PV_DONORS else "hc"
                bid = f"gse231794_donor_{donor_id}_{comp}"
                prof = profiles[bid]
                logger.info(
                    "Track 4B [%s] %s (%d cells): %d cytokines",
                    dec,
                    bid,
                    prof.n_cells_or_samples,
                    len(cyts),
                )
                preds = cg.predict_cytokines_batch(
                    baseline=prof,
                    cytokine_specs=[(c, [c]) for c in cyts],
                    dataset=dec,
                    seed=seed,
                    temperature=temperature,
                    max_new_tokens=max_new_tokens,
                    batch_size=batch_size,
                    force_rerun=force_rerun,
                )
                for res in preds:
                    track4b_rows.append(
                        score_immunome_prediction(
                            res,
                            track="track4b_donor_priming",
                            lineage=comp,
                            disease_group=grp,
                            donor_id=donor_id.upper(),
                        )
                    )

    track4a_summary = evaluate_track4a_hypotheses(track4a_rows)
    track4b_summary = evaluate_track4b_hypotheses(track4b_rows)

    payload: dict[str, Any] = {
        "preregistration_id": "PREREG-CELLGEMMA-IMMUNOME-ATLAS-2026-V6",
        "generated_at": datetime.now(UTC).isoformat(),
        "model_id": cg.model_id,
        "decoders": list(IMMUNOME_DECODERS),
        "seed": seed,
        "temperature": temperature,
        "max_new_tokens": max_new_tokens,
        "n_track4a_runs": len(track4a_rows),
        "n_track4b_runs": len(track4b_rows),
        "n_total_runs": len(track4a_rows) + len(track4b_rows),
        "observed_cohort": observed,
        "track4a_summary": track4a_summary,
        "track4b_summary": track4b_summary,
        "track4a_runs": track4a_rows,
        "track4b_runs": track4b_rows,
    }

    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    output_md.parent.mkdir(parents=True, exist_ok=True)
    output_md.write_text(render_immunome_atlas_markdown(payload), encoding="utf-8")
    logger.info(
        "Phase B Immunome Atlas complete (%d runs) -> %s",
        payload["n_total_runs"],
        output_json,
    )
    return payload
