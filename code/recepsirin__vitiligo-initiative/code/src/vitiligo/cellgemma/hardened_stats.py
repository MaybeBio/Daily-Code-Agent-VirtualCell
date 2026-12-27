"""Hardened small-sample statistics for the pre-registered CellGemma 8-decoder audit.

Computes exact exhaustive permutation p-values (with explicit discrete minimum
achievable floors ``1 / C(n1 + n2, n1)``), small-sample bias-corrected Hedges' g,
rank-biserial correlations, stratified bootstrap 95% confidence intervals, Fisher-z
correlation confidence intervals, and Brown-Forsythe variance comparisons directly
from committed benchmark JSON outputs (zero GPU, fully deterministic).
"""

from __future__ import annotations

import itertools
import json
import math
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats


def hedges_g(pos: np.ndarray, neg: np.ndarray) -> float:
    """Compute small-sample bias-corrected Hedges' g (pos - neg)."""
    n1, n2 = len(pos), len(neg)
    if n1 < 2 or n2 < 2:
        return 0.0
    s1 = float(np.var(pos, ddof=1))
    s2 = float(np.var(neg, ddof=1))
    df = n1 + n2 - 2
    pooled_var = ((n1 - 1) * s1 + (n2 - 1) * s2) / df
    if pooled_var <= 0.0:
        return 0.0
    d = (float(np.mean(pos)) - float(np.mean(neg))) / math.sqrt(pooled_var)
    j_corr = 1.0 - (3.0 / (4.0 * df - 1.0)) if df > 1 else 1.0
    return float(d * j_corr)


def _auroc_from_arrays(pos: np.ndarray, neg: np.ndarray, *, lower_is_better: bool) -> float:
    """Compute exact Mann-Whitney AUROC without NaN on degenerate ties."""
    a = -pos if lower_is_better else pos
    b = -neg if lower_is_better else neg
    # Broadcast pairwise comparisons: (n_pos, n_neg)
    diff = a[:, None] - b[None, :]
    wins = float(np.sum(diff > 0.0)) + 0.5 * float(np.sum(diff == 0.0))
    return wins / float(len(a) * len(b))


def fisher_z_ci(r: float, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Compute exact Fisher-z confidence interval for Pearson correlation r."""
    if n <= 3:
        return (-1.0, 1.0)
    r_clip = max(-0.999999, min(0.999999, float(r)))
    z = math.atanh(r_clip)
    se = 1.0 / math.sqrt(n - 3)
    z_crit = float(stats.norm.ppf(1.0 - alpha / 2.0))
    lo = math.tanh(z - z_crit * se)
    hi = math.tanh(z + z_crit * se)
    return (round(lo, 4), round(hi, 4))


def compute_hardened_separation(
    pos_vals: list[float],
    neg_vals: list[float],
    *,
    lower_is_better: bool = False,
    seed: int = 20261224,
    n_boot: int = 10000,
    max_exact_perms: int = 20000,
) -> dict[str, Any]:
    """Compute hardened exact-permutation, effect-size, and bootstrap-CI metrics."""
    pos = np.asarray(pos_vals, dtype=np.float64)
    neg = np.asarray(neg_vals, dtype=np.float64)
    n1, n2 = len(pos), len(neg)
    if n1 == 0 or n2 == 0:
        raise ValueError("Both positive and negative groups must be non-empty")

    auroc = _auroc_from_arrays(pos, neg, lower_is_better=lower_is_better)
    rank_biserial = 2.0 * auroc - 1.0

    # Signed values oriented so higher = more aligned with positive group expectation
    pos_dir = -pos if lower_is_better else pos
    neg_dir = -neg if lower_is_better else neg
    obs_diff = float(np.mean(pos) - np.mean(neg))
    obs_diff_dir = float(np.mean(pos_dir) - np.mean(neg_dir))
    g_val = hedges_g(pos, neg)
    gap_dir = float(np.min(pos_dir) - np.max(neg_dir))

    # Exact discrete permutation null for difference-in-means AND AUROC
    n_comb = math.comb(n1 + n2, n1)
    p_min_one_sided = 1.0 / float(n_comb)
    combined = np.concatenate([pos_dir, neg_dir])
    total_sum = float(np.sum(combined))
    rng = np.random.default_rng(seed)

    if n_comb <= max_exact_perms:
        exact_mode = "exhaustive"
        ge_mean = 0
        ge_abs_mean = 0
        ge_auroc = 0
        obs_auroc_tol = auroc - 1e-12
        for comb in itertools.combinations(range(n1 + n2), n1):
            idx = list(comb)
            sub_sum = float(np.sum(combined[idx]))
            perm_diff = (sub_sum / n1) - ((total_sum - sub_sum) / n2)
            if perm_diff >= obs_diff_dir - 1e-12:
                ge_mean += 1
            if abs(perm_diff) >= abs(obs_diff_dir) - 1e-12:
                ge_abs_mean += 1
            mask = np.zeros(n1 + n2, dtype=bool)
            mask[idx] = True
            p_auroc = _auroc_from_arrays(combined[mask], combined[~mask], lower_is_better=False)
            if p_auroc >= obs_auroc_tol:
                ge_auroc += 1
        perm_p_mean_one = ge_mean / float(n_comb)
        perm_p_mean_two = ge_abs_mean / float(n_comb)
        perm_p_auroc_one = ge_auroc / float(n_comb)
        n_perms_eval = n_comb
    else:
        exact_mode = "monte_carlo"
        n_mc = 20000
        ge_mean = 0
        ge_abs_mean = 0
        ge_auroc = 0
        obs_auroc_tol = auroc - 1e-12
        for _ in range(n_mc):
            perm = rng.permutation(combined)
            p_a, p_b = perm[:n1], perm[n1:]
            perm_diff = float(np.mean(p_a) - np.mean(p_b))
            if perm_diff >= obs_diff_dir - 1e-12:
                ge_mean += 1
            if abs(perm_diff) >= abs(obs_diff_dir) - 1e-12:
                ge_abs_mean += 1
            if _auroc_from_arrays(p_a, p_b, lower_is_better=False) >= obs_auroc_tol:
                ge_auroc += 1
        perm_p_mean_one = (ge_mean + 1) / float(n_mc + 1)
        perm_p_mean_two = (ge_abs_mean + 1) / float(n_mc + 1)
        perm_p_auroc_one = (ge_auroc + 1) / float(n_mc + 1)
        n_perms_eval = n_mc

    # Stratified bootstrap 95% CIs on AUROC and raw mean difference (pos - neg)
    boot_aurocs = np.empty(n_boot, dtype=np.float64)
    boot_diffs = np.empty(n_boot, dtype=np.float64)
    pos_idx = rng.integers(0, n1, size=(n_boot, n1))
    neg_idx = rng.integers(0, n2, size=(n_boot, n2))
    p_samples = pos[pos_idx]
    n_samples = neg[neg_idx]
    boot_diffs = np.mean(p_samples, axis=1) - np.mean(n_samples, axis=1)
    p_dir_s = -p_samples if lower_is_better else p_samples
    n_dir_s = -n_samples if lower_is_better else n_samples
    for b_i in range(n_boot):
        diff_m = p_dir_s[b_i, :, None] - n_dir_s[b_i, None, :]
        boot_aurocs[b_i] = (
            float(np.sum(diff_m > 0.0)) + 0.5 * float(np.sum(diff_m == 0.0))
        ) / float(n1 * n2)

    auroc_ci = (
        round(float(np.quantile(boot_aurocs, 0.025)), 4),
        round(float(np.quantile(boot_aurocs, 0.975)), 4),
    )
    diff_ci = (
        round(float(np.quantile(boot_diffs, 0.025)), 4),
        round(float(np.quantile(boot_diffs, 0.975)), 4),
    )

    mw_alt = "less" if lower_is_better else "greater"
    mw = stats.mannwhitneyu(pos, neg, alternative=mw_alt, method="auto")

    return {
        "n_pos": n1,
        "n_neg": n2,
        "lower_is_better": lower_is_better,
        "pos_mean": round(float(np.mean(pos)), 5),
        "pos_sd": round(float(np.std(pos, ddof=1)), 5) if n1 > 1 else 0.0,
        "pos_min": round(float(np.min(pos)), 5),
        "pos_max": round(float(np.max(pos)), 5),
        "neg_mean": round(float(np.mean(neg)), 5),
        "neg_sd": round(float(np.std(neg, ddof=1)), 5) if n2 > 1 else 0.0,
        "neg_min": round(float(np.min(neg)), 5),
        "neg_max": round(float(np.max(neg)), 5),
        "delta_mean_pos_minus_neg": round(obs_diff, 5),
        "delta_mean_ci95": list(diff_ci),
        "hedges_g": round(g_val, 3),
        "non_overlap_gap_oriented": round(gap_dir, 5),
        "auroc": round(auroc, 4),
        "auroc_ci95": list(auroc_ci),
        "rank_biserial_r": round(rank_biserial, 4),
        "mannwhitney_u": round(float(mw.statistic), 2),
        "mannwhitney_p_one_sided": round(float(mw.pvalue), 6),
        "exact_perm_mode": exact_mode,
        "n_permutations_possible": n_comb,
        "n_permutations_evaluated": n_perms_eval,
        "exact_perm_floor_one_sided": round(p_min_one_sided, 6),
        "exact_perm_p_auroc_one_sided": round(perm_p_auroc_one, 6),
        "exact_perm_p_mean_one_sided": round(perm_p_mean_one, 6),
        "exact_perm_p_mean_two_sided": round(perm_p_mean_two, 6),
    }


def bootstrap_sd_ratio(
    a_vals: list[float],
    b_vals: list[float],
    *,
    seed: int = 20261224,
    n_boot: int = 10000,
) -> dict[str, Any]:
    """Compare dispersion between two multi-seed arms via SD ratio CI and Brown-Forsythe test."""
    a = np.asarray(a_vals, dtype=np.float64)
    b = np.asarray(b_vals, dtype=np.float64)
    sd_a = float(np.std(a, ddof=1))
    sd_b = float(np.std(b, ddof=1))
    ratio = sd_a / sd_b if sd_b > 0.0 else 0.0
    bf_stat, bf_p = stats.levene(a, b, center="median")
    rng = np.random.default_rng(seed)
    a_s = a[rng.integers(0, len(a), size=(n_boot, len(a)))]
    b_s = b[rng.integers(0, len(b), size=(n_boot, len(b)))]
    sd_a_s = np.std(a_s, axis=1, ddof=1)
    sd_b_s = np.std(b_s, axis=1, ddof=1)
    valid = sd_b_s > 1e-12
    ratios = sd_a_s[valid] / sd_b_s[valid]
    ci = (
        round(float(np.quantile(ratios, 0.025)), 3) if len(ratios) else 0.0,
        round(float(np.quantile(ratios, 0.975)), 3) if len(ratios) else 0.0,
    )
    return {
        "n_a": len(a),
        "n_b": len(b),
        "sd_a": round(sd_a, 5),
        "sd_b": round(sd_b, 5),
        "sd_ratio_a_over_b": round(ratio, 3),
        "sd_ratio_ci95": list(ci),
        "brown_forsythe_stat": round(float(bf_stat), 4),
        "brown_forsythe_p": round(float(bf_p), 6),
    }


def _zscore_list(vals: list[float]) -> list[float]:
    arr = np.asarray(vals, dtype=np.float64)
    sd = float(np.std(arr, ddof=1))
    if sd <= 1e-12:
        return [0.0 for _ in vals]
    mu = float(np.mean(arr))
    return [float((v - mu) / sd) for v in arr]


def build_cellgemma_hardened_stats(root: Path = Path(".")) -> dict[str, Any]:
    """Build complete hardened statistical audit across all 8 benchmarked CellGemma decoders."""
    g1 = json.loads((root / "exports" / "cellgemma_gate1_benchmark.json").read_text("utf-8"))
    g2 = json.loads((root / "exports" / "cellgemma_immune_benchmark.json").read_text("utf-8"))
    cure = json.loads((root / "exports" / "cellgemma_cure_pathway_screen.json").read_text("utf-8"))
    rob = json.loads((root / "exports" / "cellgemma_robustness_validation.json").read_text("utf-8"))
    multi = json.loads(
        (root / "exports" / "cellgemma_multidecoder_benchmark.json").read_text("utf-8")
    )
    atlas = json.loads((root / "exports" / "cellgemma_immunome_atlas.json").read_text("utf-8"))
    nc = json.loads((root / "docs" / "cellgemma-noise-ceiling-audit.json").read_text("utf-8"))

    # 1. Track 3A: All 4 small-molecule decoders vs GSE272551 biological split-half ceilings
    deg_ceilings = {
        "crisaborole": {
            "r_tot": float(
                nc["cohorts"]["GSE272551"]["arms"]["crisaborole"]["cross_plate_degs"][
                    "median_pearson_r"
                ]
            ),
            "r_sb": float(
                nc["cohorts"]["GSE272551"]["arms"]["crisaborole"]["cross_plate_degs"][
                    "spearman_brown_ceiling"
                ]
            ),
        },
        "PF-07038124": {
            "r_tot": float(
                nc["cohorts"]["GSE272551"]["arms"]["PF-07038124"]["cross_plate_degs"][
                    "median_pearson_r"
                ]
            ),
            "r_sb": float(
                nc["cohorts"]["GSE272551"]["arms"]["PF-07038124"]["cross_plate_degs"][
                    "spearman_brown_ceiling"
                ]
            ),
        },
    }
    track3a_rows: list[dict[str, Any]] = []
    for r in multi["track3a_small_molecules"]["rows"]:
        gt = str(r["ground_truth_arm"])
        r_cg = float(r["pearson_cellgemma"])
        n_deg = int(r["n_overlap_degs"])
        ci_lo, ci_hi = fisher_z_ci(r_cg, n_deg)
        ceil = deg_ceilings[gt]
        pct_sb = round(100.0 * r_cg / ceil["r_sb"], 2)
        track3a_rows.append(
            {
                "decoder": r["decoder"],
                "drug_name": r["drug_name"],
                "ground_truth_arm": gt,
                "n_overlap_degs": n_deg,
                "pearson_cellgemma": r_cg,
                "pearson_ci95": [ci_lo, ci_hi],
                "pearson_pvalue": float(r["pearson_pvalue"]),
                "pearson_mean_shift": float(r["pearson_mean_shift"]),
                "biological_deg_ceiling_rtot": round(ceil["r_tot"], 4),
                "biological_deg_ceiling_rsb": round(ceil["r_sb"], 4),
                "pct_of_sb_ceiling": pct_sb,
                "n_residual_overlap": int(r["n_residual_overlap"]),
                "n_residual_concordant": int(r["n_residual_concordant"]),
                "n_up": int(r["n_up"]),
                "n_down": int(r["n_down"]),
                "beats_mean_shift": bool(r["beats_mean_shift"]),
                "caveats": (
                    ["truncated_at_512_tokens_550_floor", "unadjusted_sciplex_1index_offset"]
                    if r["decoder"] == "sciplex"
                    else ["truncated_at_512_tokens_550_floor"]
                ),
            }
        )

    # 2. Gate 1B: Small-molecule JAKi vs KG-hub negatives across 3 primary human contexts
    gate1b_hardened: dict[str, Any] = {}
    for ctx in (
        "gse231794_pv_pbmc_cd8",
        "gse203262_lesional_tcells",
        "gse203262_lesional_keratinocytes",
    ):
        sub = [p for p in g1["track1b_predictions"] if p["baseline_id"] == ctx]
        pos_ifn = [
            float(p["ifn_jak_module"]["mean_lfc"])
            for p in sub
            if p["control_group"] == "jaki_active"
        ]
        neg_ifn = [
            float(p["ifn_jak_module"]["mean_lfc"])
            for p in sub
            if p["control_group"] == "kg_hub_suspect"
        ]
        pos_trm = [
            float(p["trm_index"]["delta_trm_score"])
            for p in sub
            if p["control_group"] == "jaki_active"
        ]
        neg_trm = [
            float(p["trm_index"]["delta_trm_score"])
            for p in sub
            if p["control_group"] == "kg_hub_suspect"
        ]
        gate1b_hardened[ctx] = {
            "ifn_jak_lfc": compute_hardened_separation(pos_ifn, neg_ifn, lower_is_better=True),
            "delta_trm": compute_hardened_separation(pos_trm, neg_trm, lower_is_better=True),
        }

    # 3. Gate 2A (parse) & Track 3B (dong) PBMC cytokine calibration + pooled dual-decoder & 16-cytokine checks
    parse_pbmc = [r for r in g2["track2a_cytokines"] if r["baseline_id"] == "gse231794_hc_pbmc_all"]
    dong_pbmc = multi["track3b_dong_cytokines"]["calibration_rows"]

    p_pos_ifn = [
        float(r["ifn_jak_module"]["mean_lfc"])
        for r in parse_pbmc
        if r["control_group"] == "th1_vitiligo_driver"
    ]
    p_neg_ifn = [
        float(r["ifn_jak_module"]["mean_lfc"])
        for r in parse_pbmc
        if r["control_group"] == "th2_reg_control"
    ]
    p_neg_plus_tnf_ifn = [
        float(r["ifn_jak_module"]["mean_lfc"])
        for r in parse_pbmc
        if r["control_group"] in ("th2_reg_control", "proinflammatory_comparator")
    ]
    p_pos_trm = [
        float(r["trm_index"]["delta_trm_score"])
        for r in parse_pbmc
        if r["control_group"] == "th1_vitiligo_driver"
    ]
    p_neg_trm = [
        float(r["trm_index"]["delta_trm_score"])
        for r in parse_pbmc
        if r["control_group"] == "th2_reg_control"
    ]

    d_pos_ifn = [
        float(r["ifn_jak_module"]["mean_lfc"])
        for r in dong_pbmc
        if r["control_group"] == "th1_vitiligo_driver"
    ]
    d_neg_ifn = [
        float(r["ifn_jak_module"]["mean_lfc"])
        for r in dong_pbmc
        if r["control_group"] == "th2_reg_control"
    ]
    d_neg_plus_tnf_ifn = [
        float(r["ifn_jak_module"]["mean_lfc"])
        for r in dong_pbmc
        if r["control_group"] in ("th2_reg_control", "proinflammatory_comparator")
    ]
    d_pos_trm = [
        float(r["trm_index"]["delta_trm_score"])
        for r in dong_pbmc
        if r["control_group"] == "th1_vitiligo_driver"
    ]
    d_neg_trm = [
        float(r["trm_index"]["delta_trm_score"])
        for r in dong_pbmc
        if r["control_group"] == "th2_reg_control"
    ]

    # Within-decoder z-scored pooled dual-decoder test (removes decoder scale offset cleanly)
    p_all7_z = _zscore_list(p_pos_ifn + p_neg_ifn)
    d_all7_z = _zscore_list(d_pos_ifn + d_neg_ifn)
    pooled_pos_z = p_all7_z[:4] + d_all7_z[:4]
    pooled_neg_z = p_all7_z[4:] + d_all7_z[4:]

    p_all8_z = _zscore_list(p_pos_ifn + p_neg_plus_tnf_ifn)
    d_all8_z = _zscore_list(d_pos_ifn + d_neg_plus_tnf_ifn)
    pooled8_pos_z = p_all8_z[:4] + d_all8_z[:4]
    pooled8_neg_z = p_all8_z[4:] + d_all8_z[4:]

    # Expanded Axis 3A cytokine panel (parse): canonical IFN/Th1/gamma-c vitiligo drivers vs Th2/reg/failed-clinical controls
    axis3a_map = {
        str(r["cytokine"]): float(r["ifn_jak_lfc"]) for r in cure["axis3a_escape_drivers"]
    }
    exp_pos_names = [
        "IFNG",
        "IL15",
        "IL12A",
        "IL12B",
        "IL27",
        "IFNB1",
        "IFNA2",
        "IL2",
        "IL7",
        "IL21",
    ]
    exp_neg_names = ["IL4", "IL13", "TGFB1", "IL17A", "TNF", "IL18"]
    p_by_lbl = {
        str(r["cytokine_label"]): float(r["ifn_jak_module"]["mean_lfc"]) for r in parse_pbmc
    }
    exp_pos_vals = [axis3a_map[k] for k in exp_pos_names]
    exp_neg_vals = [axis3a_map[k] if k in axis3a_map else p_by_lbl[k] for k in exp_neg_names]

    cytokine_hardened: dict[str, Any] = {
        "parse_prereg_4v3_ifn_jak": compute_hardened_separation(
            p_pos_ifn, p_neg_ifn, lower_is_better=False
        ),
        "parse_prereg_4v3_delta_trm": compute_hardened_separation(
            p_pos_trm, p_neg_trm, lower_is_better=False
        ),
        "parse_with_tnf_4v4_ifn_jak": compute_hardened_separation(
            p_pos_ifn, p_neg_plus_tnf_ifn, lower_is_better=False
        ),
        "dong_prereg_4v3_ifn_jak": compute_hardened_separation(
            d_pos_ifn, d_neg_ifn, lower_is_better=False
        ),
        "dong_prereg_4v3_delta_trm": compute_hardened_separation(
            d_pos_trm, d_neg_trm, lower_is_better=False
        ),
        "dong_with_tnf_4v4_ifn_jak": compute_hardened_separation(
            d_pos_ifn, d_neg_plus_tnf_ifn, lower_is_better=False
        ),
        "pooled_parse_dong_zscore_8v6_ifn_jak": compute_hardened_separation(
            pooled_pos_z, pooled_neg_z, lower_is_better=False
        ),
        "pooled_parse_dong_zscore_with_tnf_8v8_ifn_jak": compute_hardened_separation(
            pooled8_pos_z, pooled8_neg_z, lower_is_better=False
        ),
        "expanded_parse_10_drivers_vs_6_controls_ifn_jak": {
            "driver_cytokines": exp_pos_names,
            "control_cytokines": exp_neg_names,
            **compute_hardened_separation(exp_pos_vals, exp_neg_vals, lower_is_better=False),
        },
        "per_cytokine_calibration_rows": [
            {
                "cytokine": r["cytokine_label"],
                "control_group": r["control_group"],
                "parse_ifn_jak_lfc": round(float(r["ifn_jak_module"]["mean_lfc"]), 4),
                "parse_delta_trm": round(float(r["trm_index"]["delta_trm_score"]), 4),
                "dong_ifn_jak_lfc": round(
                    float(
                        next(
                            x["ifn_jak_module"]["mean_lfc"]
                            for x in dong_pbmc
                            if x["cytokine_label"] == r["cytokine_label"]
                        )
                    ),
                    4,
                ),
                "dong_delta_trm": round(
                    float(
                        next(
                            x["trm_index"]["delta_trm_score"]
                            for x in dong_pbmc
                            if x["cytokine_label"] == r["cytokine_label"]
                        )
                    ),
                    4,
                ),
            }
            for r in parse_pbmc
        ],
    }

    # 4. Gate 2B: jurkat CRISPRi separation + unexpressed skin-control false-positive audit
    kd_rows = g2["track2b_knockdowns"]
    pos_kd = [
        float(r["trm_cytotoxic_module"]["mean_lfc"])
        for r in kd_rows
        if r["control_group"] == "positive_immune_target"
    ]
    skin_neg_kd = [
        float(r["trm_cytotoxic_module"]["mean_lfc"])
        for r in kd_rows
        if r["control_group"] == "negative_skin_only"
    ]
    expr_neg_kd = [
        float(r["trm_cytotoxic_module"]["mean_lfc"])
        for r in kd_rows
        if r["control_group"] == "negative_expressed_tcell"
    ]
    gate2b_hardened: dict[str, Any] = {
        "cyto_vs_skin_neg_8v6": compute_hardened_separation(
            pos_kd, skin_neg_kd, lower_is_better=True
        ),
        "cyto_vs_all_neg_8v10": compute_hardened_separation(
            pos_kd, skin_neg_kd + expr_neg_kd, lower_is_better=True
        ),
        "cyto_vs_expressed_t_neg_8v4": compute_hardened_separation(
            pos_kd, expr_neg_kd, lower_is_better=True
        ),
        "unexpressed_skin_false_positives": [
            {
                "gene": r["target_gene"],
                "baseline_pv_cd8_counts": float(r["baseline_pv_cd8_counts"]),
                "trm_cytotoxic_lfc": round(float(r["trm_cytotoxic_module"]["mean_lfc"]), 4),
                "delta_trm_score": round(float(r["trm_index"]["delta_trm_score"]), 4),
            }
            for r in kd_rows
            if r["control_group"] == "negative_skin_only"
        ],
    }

    # 5. Multi-seed combinatorial robustness (parse vs dong, N=5 seeds)
    parse_arms = {a["arm"]: a for a in rob["arms"]}
    dong_arms = {a["arm"]: a for a in multi["track3b_dong_cytokines"]["arms"]}
    shared_arms = [
        "IFNG+IL15",
        "IFNG+IL15+IL1RN",
        "IFNG+IL15+IL4",
        "IFNG+IL15+IL1B",
        "IFNG+IL15+IL1B+IL1RN",
        "IFNG+IL15+IL7",
    ]
    robustness_comparison: dict[str, Any] = {}
    for arm in shared_arms:
        p_vals = [float(s["ifn_jak_lfc"]) for s in parse_arms[arm]["per_seed"]]
        d_vals = [float(s["ifn_jak_lfc"]) for s in dong_arms[arm]["per_seed"]]
        robustness_comparison[arm] = {
            "parse_ifn_values": [round(x, 4) for x in p_vals],
            "dong_ifn_values": [round(x, 4) for x in d_vals],
            "parse_mean": round(float(np.mean(p_vals)), 4),
            "dong_mean": round(float(np.mean(d_vals)), 4),
            **bootstrap_sd_ratio(p_vals, d_vals),
        }

    # 6. Track 4A/4B Immunome Atlas + Stage-1 sign-collapse QC
    h_i1 = atlas["track4a_summary"]["h_i1_dual_decoder_concordance"]
    r_all = float(h_i1["ifn_jak_pearson_r"])
    n_all = int(h_i1["n_matched_pairs"])
    r_bal = float(h_i1["balanced_only_ifn_pearson_r"])
    n_bal = int(h_i1["balanced_only_n_pairs"])

    # Sign-collapse inventory across Track 4A (168) + Track 4B (128)
    qc_4b_kinds: dict[str, int] = {}
    for row in atlas["track4b_runs"]:
        k = str(row.get("sign_collapse_kind", "none"))
        qc_4b_kinds[k] = qc_4b_kinds.get(k, 0) + 1

    # Extract 8-donor CD8+ IL15 delta_trm values for exact permutation check
    cd8_il15_parse = [
        r
        for r in atlas["track4b_runs"]
        if r["decoder"] == "parse" and r["lineage"] == "cd8" and r["cytokine"] == "IL15"
    ]
    pv_il15 = [float(r["trm_score_delta"]) for r in cd8_il15_parse if r["disease_group"] == "pv"]
    hc_il15 = [float(r["trm_score_delta"]) for r in cd8_il15_parse if r["disease_group"] == "hc"]

    atlas_hardened = {
        "track4a_all_pairs": {
            "n_pairs": n_all,
            "pearson_r": r_all,
            "pearson_ci95": list(fisher_z_ci(r_all, n_all)),
            "pearson_p": float(h_i1["ifn_jak_pearson_p"]),
            "active_sign_concordance": float(h_i1["active_sign_concordance"]),
        },
        "track4a_balanced_only": {
            "n_pairs": n_bal,
            "pearson_r": r_bal,
            "pearson_ci95": list(fisher_z_ci(r_bal, n_bal)),
            "pearson_p": float(h_i1["balanced_only_ifn_pearson_p"]),
        },
        "track4a_sign_collapse": atlas["track4a_summary"]["qc_sign_collapse"],
        "track4b_sign_collapse": {
            "n_total_runs": len(atlas["track4b_runs"]),
            "n_collapsed_runs": sum(v for k, v in qc_4b_kinds.items() if k != "none"),
            "by_kind": qc_4b_kinds,
        },
        "track4b_cd8_il15_ceiling_blunting_parse": compute_hardened_separation(
            pv_il15, hc_il15, lower_is_better=True
        ),
    }

    # 7. Track 3C TISCH clinical mirror summary + non-fallback sparsity
    tisch_rows = []
    for row in multi["track3c_tisch_clinical"]["rows"]:
        cc = row["pv_cd8_concordance"]
        n_ov = int(cc["n_obs_degs_overlap"])
        n_res = int(cc["n_residual_overlap"])
        n_con = int(cc["n_residual_concordant"])
        r_cg = float(cc["pearson_cellgemma"])
        tisch_rows.append(
            {
                "treatment": row["treatment"],
                "control_group": row["control_group"],
                "n_obs_degs_overlap": n_ov,
                "n_residual_overlap": n_res,
                "non_fallback_pct": round(100.0 * n_res / n_ov, 2) if n_ov else 0.0,
                "n_residual_concordant": n_con,
                "stage1_sign_accuracy": round(float(cc["residual_sign_accuracy"]), 4),
                "stage1_sign_pvalue": float(cc["residual_sign_pvalue"]),
                "pearson_cellgemma": r_cg,
                "pearson_ci95": list(fisher_z_ci(r_cg, n_ov)),
                "pearson_mean_shift": float(cc["pearson_mean_shift"]),
                "ifn_up_hits": int(row["ifn_up_hits"]),
            }
        )

    # 8. Master 8-decoder transfer summary table
    transfer_map = [
        {
            "decoder": "parse",
            "modality": "Primary human PBMC cytokines (Parse 10M)",
            "vitiligo_target": "GSE231794 healthy & PV PBMCs (6 lineages, 8 donors)",
            "domain_alignment": "In-distribution (human PBMC cytokines)",
            "verdict": "PASS",
            "headline_metric": f"AUROC 1.000 (g = {cytokine_hardened['parse_prereg_4v3_ifn_jak']['hedges_g']:+.2f}; pooled w/ dong p = {cytokine_hardened['pooled_parse_dong_zscore_8v6_ifn_jak']['exact_perm_p_auroc_one_sided']:.4g})",
        },
        {
            "decoder": "dong",
            "modality": "Combinatorial PBMC cytokines (Dong)",
            "vitiligo_target": "GSE231794 healthy & PV PBMCs (6 lineages, 8 donors)",
            "domain_alignment": "In-distribution (human PBMC cytokines)",
            "verdict": "PASS",
            "headline_metric": f"AUROC 1.000 (g = {cytokine_hardened['dong_prereg_4v3_ifn_jak']['hedges_g']:+.2f}); 2.70x lower triple-storm SD vs parse",
        },
        {
            "decoder": "tahoe",
            "modality": "Cancer cell-line small molecules (Tahoe-100M)",
            "vitiligo_target": "GSE272551 3D human skin + GSE203262/GSE231794 JAKi",
            "domain_alignment": "Out-of-distribution (cancer lines -> primary skin)",
            "verdict": "FAIL",
            "headline_metric": "Crisaborole r = +0.051 (5.3% of r_SB=0.959); PF r = -0.096; JAKi AUROC 0.35-0.56",
        },
        {
            "decoder": "l1000",
            "modality": "Bulk cancer small molecules (LINCS L1000)",
            "vitiligo_target": "GSE272551 3D pigmented human skin",
            "domain_alignment": "Out-of-distribution (bulk cancer -> 3D skin)",
            "verdict": "FAIL",
            "headline_metric": "Crisaborole r = +0.027 (2.8% of ceiling); Haloperidol neg ctrl r = +0.037",
        },
        {
            "decoder": "emeraldbay",
            "modality": "Cancer cell-line small molecules (EmeraldBay)",
            "vitiligo_target": "GSE272551 3D pigmented human skin",
            "domain_alignment": "Out-of-distribution (cancer lines -> 3D skin)",
            "verdict": "FAIL",
            "headline_metric": "Crisaborole r = +0.081 (8.4% of ceiling, p = 0.20); PF r = -0.011",
        },
        {
            "decoder": "sciplex",
            "modality": "Cancer cell-line small molecules (SciPlex 3)",
            "vitiligo_target": "GSE272551 3D pigmented human skin",
            "domain_alignment": "Out-of-distribution (unadjusted for 1-index offset)",
            "verdict": "FAIL (caveated)",
            "headline_metric": "Crisaborole r = +0.085 (p = 0.18); Haloperidol neg ctrl r = +0.095",
        },
        {
            "decoder": "jurkat",
            "modality": "Immortalized T-cell CRISPRi (Jurkat)",
            "vitiligo_target": "GSE231794 PV PBMC CD8+ T cells (30 KDs)",
            "domain_alignment": "Partial mismatch (lineage regression on unexpressed genes)",
            "verdict": "FAIL",
            "headline_metric": f"AUROC 0.479 vs skin-only negs (g = {gate2b_hardened['cyto_vs_skin_neg_8v6']['hedges_g']:+.2f}); KRT14/MITF false positives",
        },
        {
            "decoder": "tisch",
            "modality": "Tumor-microenvironment clinical cohorts (TISCH2)",
            "vitiligo_target": "GSE231794 peripheral CD8+ T cells (4 treatments)",
            "domain_alignment": "Out-of-distribution (TME -> peripheral blood CD8+)",
            "verdict": "FAIL",
            "headline_metric": "0/16 IFN/JAK hits; 0.14%-3.76% non-fallback across 1,464 DEGs; prior flips sign",
        },
    ]

    return {
        "schema_version": "1.0",
        "generated_at": datetime.now(UTC).isoformat(),
        "model_id": "google/cellgemma-e4b",
        "license": "Apache-2.0",
        "causal_ladder_tier": "strictly_below_perturbation_in_vitro",
        "transfer_matrix_8_decoders": transfer_map,
        "track3a_small_molecule_vs_ceiling": track3a_rows,
        "gate1b_small_molecule_separations": gate1b_hardened,
        "cytokine_calibration_hardened": cytokine_hardened,
        "gate2b_jurkat_crispri_hardened": gate2b_hardened,
        "multiseed_robustness_parse_vs_dong": robustness_comparison,
        "immunome_atlas_hardened": atlas_hardened,
        "track3c_tisch_clinical_hardened": {
            "baseline_id": multi["track3c_tisch_clinical"]["baseline_id"],
            "rows": tisch_rows,
            "three_way_sign_decomposition_note": (
                "On Anti-PD-1 + Anti-CTLA-4 (seed=42, n=1, max_new_tokens=512), "
                "38/1,464 overlapping DEGs were emitted: Stage-1 +/- token concordance = 11/38 (28.9%, p=0.0139), "
                "Stage-2 decoded residual res_vec concordance = 15/38 (39.5%, four low-ctrl +1 tokens receive small negative MLP residuals), "
                "total pred - ctrl concordance = 16/38 (42.1%, p=0.418) vs. 17/38 (44.7%) for static mean_shift alone "
                "(e.g. NKG7 flips from emitted -1 and res_vec -0.321 to total +0.113 after adding mean_shift +0.434)."
            ),
        },
    }
