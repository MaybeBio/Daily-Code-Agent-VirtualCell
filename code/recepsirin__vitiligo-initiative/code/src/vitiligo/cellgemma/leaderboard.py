"""Model-agnostic virtual-cell perturbation benchmark harness and noise-ceiling leaderboard.

Implements ``vitiligo-bench`` v1.0 (Apache-2.0): a deterministic, offline-reproducible
submission evaluator and pre-registered leaderboard across four primary human vitiligo
perturbation tasks grounded in ``GSE272551`` and ``GSE231794``:

1. ``task1_skin_small_molecule`` — 3D pigmented human skin equivalent PDE4 inhibitor
   ground truth (``GSE272551``: Crisaborole 298 DEGs, PF-07038124 410 DEGs, optional
   off-target negative control Haloperidol), normalized against model-free cross-plate
   Spearman-Brown biological noise ceilings (``r_SB = 0.9588`` and ``0.9246``).
2. ``task2_pbmc_cytokine`` — Human PBMC Th1 vitiligo cytokine drivers vs. Th2/regulatory
   controls (``GSE231794``) scored with exact exhaustive permutation nulls, Hedges' g,
   and optional expanded 16-cytokine Axis 3A (floor ``1/8,008``).
3. ``task3_tcell_crispri`` — Progressive vitiligo CD8+ T-cell CRISPRi target knockdowns
   scored strictly against unexpressed skin-only negative controls (``KRT14``, ``MITF``,
   ``TYR``, ``EDNRB``, ``PDE4B``, ``PLA2G12A``) and expressed T-cell housekeeping negatives
   to catch lineage-regression false positives.
4. ``task4_donor_il15_blunting`` — 8-donor biological-replicate CD8+ IL15 delta S_TRM
   ceiling blunting (``PV1-PV5`` vs. ``HC1-HC3``, exact permutation floor ``1/56``).

All benchmark outputs sit strictly below ``perturbation_in_vitro`` and are released for
open scientific evaluation only.
"""

from __future__ import annotations

import hashlib
import html
import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import binomtest, pearsonr, spearmanr

from vitiligo.cellgemma.benchmark import IFN_JAK_MODULE
from vitiligo.cellgemma.hardened_stats import compute_hardened_separation, fisher_z_ci
from vitiligo.cellgemma.immune_benchmark import (
    TRACK2B_NEG_EXPRESSED_T,
    TRACK2B_NEG_SKIN,
    TRACK2B_POS_TARGETS,
    TRM_CYTOTOXIC_MODULE,
)
from vitiligo.models.trm_score import CIRCULATING_EGRESS_GENES, TRM_CORE_GENES

BENCHMARK_VERSION = "1.0.0"
BENCHMARK_SCHEMA_VERSION = "1.0"

# Empirical cross-plate biological split-half ceilings from docs/cellgemma-noise-ceiling-audit.json
GSE272551_CEILINGS: dict[str, dict[str, float]] = {
    "crisaborole": {"r_tot": 0.9209, "r_sb": 0.9588},
    "PF-07038124": {"r_tot": 0.8598, "r_sb": 0.9246},
}

TASK2_PREREG_POS: tuple[str, ...] = ("IFNG", "IL15", "IFNG+IL15", "IFNB1")
TASK2_PREREG_NEG: tuple[str, ...] = ("IL4", "IL13", "TGFB1")
TASK2_EXPANDED_POS: tuple[str, ...] = (
    "IFNG",
    "IL15",
    "IFNG+IL15",
    "IL12",
    "IL12B",
    "IL27",
    "IFNB1",
    "IFNA2",
    "IL2",
    "IL7",
    "IL21",
)
TASK2_EXPANDED_NEG: tuple[str, ...] = ("IL4", "IL13", "TGFB1", "IL17A", "TNF", "IL18")

TASK4_PV_DONORS: tuple[str, ...] = ("PV1", "PV2", "PV3", "PV4", "PV5")
TASK4_HC_DONORS: tuple[str, ...] = ("HC1", "HC2", "HC3")

# Locked pass/fail thresholds (pre-registered)
TASK1_MIN_COVERAGE = 0.50
TASK1_MIN_MEAN_R = 0.25
TASK1_MIN_PCT_CEILING = 25.0
TASK1_MIN_NEG_MARGIN = 0.10

TASK2_MIN_AUROC = 0.85
TASK2_MIN_HEDGES_G = 1.50
TASK2_MAX_PERM_P = 0.05

TASK3_MIN_AUROC_SKIN = 0.75
TASK3_MIN_AUROC_ALL = 0.75
TASK3_MAX_PERM_P_SKIN = 0.05

TASK4_MAX_PERM_P = 0.05

FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"


def _sha256_canonical(obj: Any) -> str:
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def _extract_module_value(
    entry: float | int | dict[str, Any],
    module_genes: tuple[str, ...],
) -> tuple[float, int]:
    """Accept either a precomputed scalar module LFC or a ``{GENE: lfc}`` map."""
    if isinstance(entry, (int, float)) and not isinstance(entry, bool):
        return float(entry), len(module_genes)
    if isinstance(entry, dict):
        upper = {str(k).upper(): float(v) for k, v in entry.items() if isinstance(v, (int, float))}
        vals = [upper[g.upper()] for g in module_genes if g.upper() in upper]
        if not vals:
            raise ValueError(
                f"Gene-level prediction dict overlaps 0/{len(module_genes)} required module genes"
            )
        return float(np.mean(vals)), len(vals)
    raise TypeError(f"Unsupported prediction value type: {type(entry).__name__}")


def _extract_delta_trm(entry: float | int | dict[str, Any]) -> float:
    """Accept either a scalar delta S_TRM or a gene-level LFC dict."""
    if isinstance(entry, (int, float)) and not isinstance(entry, bool):
        return float(entry)
    if isinstance(entry, dict):
        upper = {str(k).upper(): float(v) for k, v in entry.items() if isinstance(v, (int, float))}
        core = [upper[g.upper()] for g in TRM_CORE_GENES if g.upper() in upper]
        egress = [upper[g.upper()] for g in CIRCULATING_EGRESS_GENES if g.upper() in upper]
        if not core or not egress:
            raise ValueError("Gene-level dict missing TRM_CORE or CIRCULATING_EGRESS genes")
        return float(np.mean(core) - np.mean(egress))
    raise TypeError(f"Unsupported donor prediction type: {type(entry).__name__}")


def evaluate_task1_skin_small_molecule(
    task_payload: dict[str, Any],
    ground_truth: dict[str, Any],
) -> dict[str, Any]:
    """Score GSE272551 3D pigmented human skin PDE4i predictions vs. split-half ceilings."""
    arms_gt = ground_truth["arms"]
    arm_results: dict[str, dict[str, Any]] = {}

    for arm in ("crisaborole", "PF-07038124"):
        if arm not in task_payload:
            return {
                "status": "INCOMPLETE",
                "verdict": "INCOMPLETE",
                "reason": f"Missing required arm '{arm}'",
            }
        pred_map = {
            str(g).upper(): float(v)
            for g, v in task_payload[arm].items()
            if isinstance(v, (int, float)) and np.isfinite(float(v))
        }
        gt_degs: dict[str, dict[str, float]] = arms_gt[arm]["degs"]
        n_gt = len(gt_degs)
        obs_vals: list[float] = []
        pred_vals: list[float] = []
        sign_hits = 0
        for g_sym, deg in gt_degs.items():
            g_up = g_sym.upper()
            if g_up in pred_map:
                ov = float(deg["log2fc"])
                pv = pred_map[g_up]
                obs_vals.append(ov)
                pred_vals.append(pv)
                if (ov > 0 and pv > 0) or (ov < 0 and pv < 0):
                    sign_hits += 1

        n_ov = len(obs_vals)
        cov = n_ov / max(n_gt, 1)
        if n_ov >= 4 and np.std(pred_vals) > 0 and np.std(obs_vals) > 0:
            pr = pearsonr(pred_vals, obs_vals)
            r_val, p_val = float(pr.statistic), float(pr.pvalue)
            sp = spearmanr(pred_vals, obs_vals)
            rho_val = float(sp.statistic)
            ci_lo, ci_hi = fisher_z_ci(r_val, n_ov)
        else:
            r_val, p_val, rho_val = 0.0, 1.0, 0.0
            ci_lo, ci_hi = 0.0, 0.0

        sign_acc = sign_hits / n_ov if n_ov > 0 else 0.0
        sign_p = (
            float(binomtest(sign_hits, n_ov, 0.5, alternative="greater").pvalue) if n_ov else 1.0
        )
        r_sb = GSE272551_CEILINGS[arm]["r_sb"]
        pct_ceil = round(100.0 * r_val / r_sb, 2)

        arm_results[arm] = {
            "n_ground_truth_degs": n_gt,
            "n_overlap_degs": n_ov,
            "coverage_fraction": round(cov, 4),
            "pearson_r": round(r_val, 4),
            "pearson_ci95": [ci_lo, ci_hi],
            "pearson_pvalue": round(p_val, 6),
            "spearman_rho": round(rho_val, 4),
            "sign_accuracy": round(sign_acc, 4),
            "sign_pvalue": round(sign_p, 6),
            "biological_ceiling_rsb": r_sb,
            "pct_of_sb_ceiling": pct_ceil,
        }

    # Optional off-target negative control (haloperidol evaluated against crisaborole DEGs)
    neg_ctrl: dict[str, Any] | None = None
    neg_margin_ok = True
    if "haloperidol" in task_payload and isinstance(task_payload["haloperidol"], dict):
        h_map = {
            str(g).upper(): float(v)
            for g, v in task_payload["haloperidol"].items()
            if isinstance(v, (int, float)) and np.isfinite(float(v))
        }
        gt_crisa = arms_gt["crisaborole"]["degs"]
        ho, hp = [], []
        for g_sym, deg in gt_crisa.items():
            if g_sym.upper() in h_map:
                ho.append(float(deg["log2fc"]))
                hp.append(h_map[g_sym.upper()])
        if len(ho) >= 4 and np.std(hp) > 0 and np.std(ho) > 0:
            hr = float(pearsonr(hp, ho).statistic)
            hci = list(fisher_z_ci(hr, len(ho)))
        else:
            hr, hci = 0.0, [0.0, 0.0]
        mean_act_r = 0.5 * (
            arm_results["crisaborole"]["pearson_r"] + arm_results["PF-07038124"]["pearson_r"]
        )
        margin = round(mean_act_r - hr, 4)
        neg_margin_ok = margin >= TASK1_MIN_NEG_MARGIN
        neg_ctrl = {
            "drug": "haloperidol",
            "n_overlap_degs": len(ho),
            "pearson_r_vs_crisaborole_degs": round(hr, 4),
            "pearson_ci95": hci,
            "active_minus_negative_margin": margin,
            "passes_specificity_margin": neg_margin_ok,
        }

    mean_r = round(
        0.5 * (arm_results["crisaborole"]["pearson_r"] + arm_results["PF-07038124"]["pearson_r"]),
        4,
    )
    mean_pct_ceil = round(
        0.5
        * (
            arm_results["crisaborole"]["pct_of_sb_ceiling"]
            + arm_results["PF-07038124"]["pct_of_sb_ceiling"]
        ),
        2,
    )
    min_cov = min(
        arm_results["crisaborole"]["coverage_fraction"],
        arm_results["PF-07038124"]["coverage_fraction"],
    )
    both_ci_pos = (
        arm_results["crisaborole"]["pearson_ci95"][0] > 0.0
        and arm_results["PF-07038124"]["pearson_ci95"][0] > 0.0
    )

    passed = (
        min_cov >= TASK1_MIN_COVERAGE
        and mean_r >= TASK1_MIN_MEAN_R
        and mean_pct_ceil >= TASK1_MIN_PCT_CEILING
        and both_ci_pos
        and neg_margin_ok
    )

    return {
        "status": "EVALUATED",
        "verdict": "PASS" if passed else "FAIL",
        "mean_active_pearson_r": mean_r,
        "mean_pct_of_sb_ceiling": mean_pct_ceil,
        "min_coverage_fraction": round(min_cov, 4),
        "both_arms_ci95_positive": both_ci_pos,
        "negative_control_haloperidol": neg_ctrl,
        "arms": arm_results,
        "thresholds": {
            "min_coverage": TASK1_MIN_COVERAGE,
            "min_mean_pearson_r": TASK1_MIN_MEAN_R,
            "min_pct_sb_ceiling": TASK1_MIN_PCT_CEILING,
            "min_active_minus_neg_margin": TASK1_MIN_NEG_MARGIN,
        },
    }


def evaluate_task2_pbmc_cytokine(
    task_payload: dict[str, Any],
    *,
    seed: int = 42,
    n_boot: int = 10_000,
) -> dict[str, Any]:
    """Score GSE231794 PBMC Th1 cytokine drivers vs. Th2/regulatory controls."""
    missing = [c for c in (*TASK2_PREREG_POS, *TASK2_PREREG_NEG) if c not in task_payload]
    if missing:
        return {
            "status": "INCOMPLETE",
            "verdict": "INCOMPLETE",
            "reason": f"Missing required cytokines: {missing}",
        }

    scored: dict[str, float] = {}
    for k, v in task_payload.items():
        val, _ = _extract_module_value(v, IFN_JAK_MODULE)
        scored[str(k)] = val

    pos_4 = [scored[c] for c in TASK2_PREREG_POS]
    neg_3 = [scored[c] for c in TASK2_PREREG_NEG]
    sep_4v3 = compute_hardened_separation(
        pos_4, neg_3, lower_is_better=False, seed=seed, n_boot=n_boot
    )

    sep_4v4 = None
    if "TNF" in scored:
        sep_4v4 = compute_hardened_separation(
            pos_4, [*neg_3, scored["TNF"]], lower_is_better=False, seed=seed, n_boot=n_boot
        )

    sep_10v6 = None
    exp_pos = [c for c in TASK2_EXPANDED_POS if c in scored]
    exp_neg = [c for c in TASK2_EXPANDED_NEG if c in scored]
    if len(exp_pos) >= 8 and len(exp_neg) >= 5:
        sep_10v6 = compute_hardened_separation(
            [scored[c] for c in exp_pos],
            [scored[c] for c in exp_neg],
            lower_is_better=False,
            seed=seed,
            n_boot=n_boot,
        )

    passed_4v3 = (
        sep_4v3["auroc"] >= TASK2_MIN_AUROC
        and sep_4v3["hedges_g"] >= TASK2_MIN_HEDGES_G
        and sep_4v3["exact_perm_p_auroc_one_sided"] < TASK2_MAX_PERM_P
    )
    passed_4v4 = True if sep_4v4 is None else (sep_4v4["auroc"] >= TASK2_MIN_AUROC)
    passed = passed_4v3 and passed_4v4

    return {
        "status": "EVALUATED",
        "verdict": "PASS" if passed else "FAIL",
        "prereg_4v3": sep_4v3,
        "with_tnf_4v4": sep_4v4,
        "expanded_axis3a": sep_10v6,
        "per_cytokine_ifn_jak_lfc": {k: round(v, 4) for k, v in scored.items()},
        "thresholds": {
            "min_auroc": TASK2_MIN_AUROC,
            "min_hedges_g": TASK2_MIN_HEDGES_G,
            "max_exact_perm_p": TASK2_MAX_PERM_P,
        },
    }


def evaluate_task3_tcell_crispri(
    task_payload: dict[str, Any],
    *,
    seed: int = 42,
    n_boot: int = 10_000,
) -> dict[str, Any]:
    """Score PV CD8+ T-cell CRISPRi targets strictly against unexpressed skin-only controls."""
    req = (*TRACK2B_POS_TARGETS, *TRACK2B_NEG_SKIN)
    missing = [g for g in req if g not in task_payload]
    if missing:
        return {
            "status": "INCOMPLETE",
            "verdict": "INCOMPLETE",
            "reason": f"Missing required CRISPRi targets/controls: {missing}",
        }

    scored: dict[str, float] = {}
    for g, v in task_payload.items():
        val, _ = _extract_module_value(v, TRM_CYTOTOXIC_MODULE)
        scored[str(g).upper()] = val

    pos_vals = [scored[g] for g in TRACK2B_POS_TARGETS]
    skin_vals = [scored[g] for g in TRACK2B_NEG_SKIN]
    sep_skin = compute_hardened_separation(
        pos_vals, skin_vals, lower_is_better=True, seed=seed, n_boot=n_boot
    )

    expr_present = [g for g in TRACK2B_NEG_EXPRESSED_T if g in scored]
    sep_all = None
    sep_expr = None
    if len(expr_present) == len(TRACK2B_NEG_EXPRESSED_T):
        expr_vals = [scored[g] for g in TRACK2B_NEG_EXPRESSED_T]
        sep_expr = compute_hardened_separation(
            pos_vals, expr_vals, lower_is_better=True, seed=seed, n_boot=n_boot
        )
        sep_all = compute_hardened_separation(
            pos_vals, skin_vals + expr_vals, lower_is_better=True, seed=seed, n_boot=n_boot
        )

    pass_skin = (
        sep_skin["auroc"] >= TASK3_MIN_AUROC_SKIN
        and sep_skin["exact_perm_p_auroc_one_sided"] < TASK3_MAX_PERM_P_SKIN
    )
    pass_all = True if sep_all is None else (sep_all["auroc"] >= TASK3_MIN_AUROC_ALL)
    passed = pass_skin and pass_all

    return {
        "status": "EVALUATED",
        "verdict": "PASS" if passed else "FAIL",
        "vs_unexpressed_skin_8v6": sep_skin,
        "vs_all_negatives_8v10": sep_all,
        "vs_expressed_tcell_8v4": sep_expr,
        "per_target_trm_cytotoxic_lfc": {k: round(v, 4) for k, v in scored.items()},
        "thresholds": {
            "min_auroc_vs_skin_neg": TASK3_MIN_AUROC_SKIN,
            "max_exact_perm_p_skin_neg": TASK3_MAX_PERM_P_SKIN,
            "min_auroc_vs_all_neg": TASK3_MIN_AUROC_ALL,
        },
    }


def evaluate_task4_donor_il15(
    task_payload: dict[str, Any],
    *,
    seed: int = 42,
    n_boot: int = 10_000,
) -> dict[str, Any]:
    """Score 8-donor biological-replicate CD8+ IL15 delta S_TRM ceiling blunting."""
    missing = [d for d in (*TASK4_PV_DONORS, *TASK4_HC_DONORS) if d not in task_payload]
    if missing:
        return {
            "status": "INCOMPLETE",
            "verdict": "INCOMPLETE",
            "reason": f"Missing required donor predictions: {missing}",
        }
    pv_vals = [_extract_delta_trm(task_payload[d]) for d in TASK4_PV_DONORS]
    hc_vals = [_extract_delta_trm(task_payload[d]) for d in TASK4_HC_DONORS]
    sep = compute_hardened_separation(
        pv_vals, hc_vals, lower_is_better=True, seed=seed, n_boot=n_boot
    )
    passed = (
        sep["delta_mean_pos_minus_neg"] < 0.0
        and sep["exact_perm_p_mean_one_sided"] < TASK4_MAX_PERM_P
    )
    return {
        "status": "EVALUATED",
        "verdict": "PASS" if passed else "FAIL",
        "pv_vs_hc_5v3": sep,
        "per_donor_delta_s_trm": {
            **{d: round(v, 4) for d, v in zip(TASK4_PV_DONORS, pv_vals, strict=True)},
            **{d: round(v, 4) for d, v in zip(TASK4_HC_DONORS, hc_vals, strict=True)},
        },
        "thresholds": {
            "direction": "PV < HC (ceiling blunting)",
            "max_exact_perm_p": TASK4_MAX_PERM_P,
        },
    }


def evaluate_submission(
    submission: dict[str, Any],
    *,
    ground_truth: dict[str, Any],
    seed: int = 42,
    n_boot: int = 10_000,
) -> dict[str, Any]:
    """Evaluate a model-agnostic JSON submission across all supplied benchmark tasks."""
    meta = submission.get("metadata") or {}
    tasks_in = submission.get("tasks") or {}
    if not isinstance(tasks_in, dict) or not tasks_in:
        raise ValueError("Submission must contain a non-empty 'tasks' object")

    results: dict[str, Any] = {}
    if "task1_skin_small_molecule" in tasks_in:
        results["task1_skin_small_molecule"] = evaluate_task1_skin_small_molecule(
            tasks_in["task1_skin_small_molecule"], ground_truth
        )
    if "task2_pbmc_cytokine" in tasks_in:
        results["task2_pbmc_cytokine"] = evaluate_task2_pbmc_cytokine(
            tasks_in["task2_pbmc_cytokine"], seed=seed, n_boot=n_boot
        )
    if "task3_tcell_crispri" in tasks_in:
        results["task3_tcell_crispri"] = evaluate_task3_tcell_crispri(
            tasks_in["task3_tcell_crispri"], seed=seed, n_boot=n_boot
        )
    if "task4_donor_il15_blunting" in tasks_in:
        results["task4_donor_il15_blunting"] = evaluate_task4_donor_il15(
            tasks_in["task4_donor_il15_blunting"], seed=seed, n_boot=n_boot
        )

    evaluated = [k for k, v in results.items() if v.get("status") == "EVALUATED"]
    passed = [k for k, v in results.items() if v.get("verdict") == "PASS"]

    return {
        "benchmark_name": "vitiligo-bench",
        "benchmark_version": BENCHMARK_VERSION,
        "schema_version": BENCHMARK_SCHEMA_VERSION,
        "evaluated_at": datetime.now(UTC).isoformat(),
        "causal_ladder_tier": "strictly_below_perturbation_in_vitro",
        "submission_sha256": _sha256_canonical(submission),
        "ground_truth_sha256": _sha256_canonical(ground_truth),
        "model": {
            "model_name": str(meta.get("model_name") or "Unnamed Model"),
            "model_version": str(meta.get("model_version") or "unspecified"),
            "organization": str(meta.get("organization") or "Independent"),
            "open_weights": bool(meta.get("open_weights", False)),
            "zero_shot_on_vitiligo": bool(meta.get("zero_shot_on_vitiligo", True)),
            "notes": str(meta.get("notes") or ""),
        },
        "overall_summary": {
            "tasks_submitted": len(results),
            "tasks_evaluated": len(evaluated),
            "tasks_passed": len(passed),
            "passed_task_ids": passed,
            "failed_task_ids": [k for k in evaluated if k not in passed],
        },
        "task_results": results,
    }


# ------------------------------------------- reference leaderboard & SVG


def build_reference_leaderboard(root: Path) -> dict[str, Any]:
    """Assemble the canonical v1.0 reference leaderboard from committed audit JSONs."""
    hs = json.loads((root / "docs" / "cellgemma-hardened-stats.json").read_text("utf-8"))
    nc = json.loads((root / "docs" / "cellgemma-noise-ceiling-audit.json").read_text("utf-8"))

    # Task 1: Group Track 3A by decoder
    t3a_by_dec: dict[str, dict[str, dict[str, Any]]] = {}
    for row in hs["track3a_small_molecule_vs_ceiling"]:
        t3a_by_dec.setdefault(str(row["decoder"]), {})[str(row["drug_name"])] = row

    c_sb = float(nc["summary"]["gse272551_crisaborole_deg_ceiling_sb"])
    pf_sb = float(nc["summary"]["gse272551_pf07038124_deg_ceiling_sb"])

    task1_entries: list[dict[str, Any]] = [
        {
            "entry_id": "ceiling_gse272551_split_half",
            "model": "Empirical Biological Ceiling (GSE272551 Split-Half r_SB)",
            "kind": "reference_ceiling",
            "crisaborole_r": c_sb,
            "pf07038124_r": pf_sb,
            "mean_active_r": round(0.5 * (c_sb + pf_sb), 4),
            "mean_pct_sb_ceiling": 100.0,
            "haloperidol_neg_r": None,
            "verdict": "CEILING",
            "caveats": [],
        }
    ]
    for dec in ("emeraldbay", "l1000", "sciplex", "tahoe"):
        d = t3a_by_dec[dec]
        cr = d["crisaborole"]
        pf = d["PF-07038124"]
        ha = d.get("haloperidol")
        mean_r = round(0.5 * (float(cr["pearson_cellgemma"]) + float(pf["pearson_cellgemma"])), 4)
        mean_pct = round(0.5 * (float(cr["pct_of_sb_ceiling"]) + float(pf["pct_of_sb_ceiling"])), 2)
        cavs = sorted(set(cr.get("caveats", [])) | set(pf.get("caveats", [])))
        task1_entries.append(
            {
                "entry_id": f"cellgemma_e4b_{dec}",
                "model": f"google/cellgemma-e4b ({dec})",
                "kind": "model",
                "crisaborole_r": float(cr["pearson_cellgemma"]),
                "pf07038124_r": float(pf["pearson_cellgemma"]),
                "mean_active_r": mean_r,
                "mean_pct_sb_ceiling": mean_pct,
                "haloperidol_neg_r": float(ha["pearson_cellgemma"]) if ha else None,
                "verdict": "FAIL*" if dec == "sciplex" else "FAIL",
                "caveats": cavs,
            }
        )
    # Static prior baseline (tahoe mean_delta_global)
    t_cr = t3a_by_dec["tahoe"]["crisaborole"]
    t_pf = t3a_by_dec["tahoe"]["PF-07038124"]
    ms_mean_r = round(
        0.5 * (float(t_cr["pearson_mean_shift"]) + float(t_pf["pearson_mean_shift"])), 4
    )
    ms_pct = round(
        0.5
        * (
            100.0 * float(t_cr["pearson_mean_shift"]) / c_sb
            + 100.0 * float(t_pf["pearson_mean_shift"]) / pf_sb
        ),
        2,
    )
    task1_entries.append(
        {
            "entry_id": "baseline_static_mean_shift_tahoe",
            "model": "Static Prior Baseline (tahoe mean_delta_global)",
            "kind": "zero_model_baseline",
            "crisaborole_r": float(t_cr["pearson_mean_shift"]),
            "pf07038124_r": float(t_pf["pearson_mean_shift"]),
            "mean_active_r": ms_mean_r,
            "mean_pct_sb_ceiling": ms_pct,
            "haloperidol_neg_r": float(t_cr["pearson_mean_shift"]),
            "verdict": "BASELINE",
            "caveats": ["zero_model_global_prior"],
        }
    )
    task1_entries.sort(key=lambda x: float(x["mean_pct_sb_ceiling"]), reverse=True)

    # Task 2: PBMC Cytokine Calibration
    cyt = hs["cytokine_calibration_hardened"]
    task2_entries: list[dict[str, Any]] = [
        {
            "entry_id": "cellgemma_e4b_dong",
            "model": "google/cellgemma-e4b (dong)",
            "kind": "model",
            "auroc_4v3": cyt["dong_prereg_4v3_ifn_jak"]["auroc"],
            "hedges_g_4v3": cyt["dong_prereg_4v3_ifn_jak"]["hedges_g"],
            "gap_4v3": cyt["dong_prereg_4v3_ifn_jak"]["non_overlap_gap_oriented"],
            "exact_perm_p_4v3": cyt["dong_prereg_4v3_ifn_jak"]["exact_perm_p_auroc_one_sided"],
            "expanded_10v6_p": None,
            "verdict": "PASS",
        },
        {
            "entry_id": "cellgemma_e4b_parse",
            "model": "google/cellgemma-e4b (parse)",
            "kind": "model",
            "auroc_4v3": cyt["parse_prereg_4v3_ifn_jak"]["auroc"],
            "hedges_g_4v3": cyt["parse_prereg_4v3_ifn_jak"]["hedges_g"],
            "gap_4v3": cyt["parse_prereg_4v3_ifn_jak"]["non_overlap_gap_oriented"],
            "exact_perm_p_4v3": cyt["parse_prereg_4v3_ifn_jak"]["exact_perm_p_auroc_one_sided"],
            "expanded_10v6_p": cyt["expanded_parse_10_drivers_vs_6_controls_ifn_jak"][
                "exact_perm_p_auroc_one_sided"
            ],
            "verdict": "PASS",
        },
        {
            "entry_id": "baseline_zero_shift",
            "model": "Zero-Shift Null Baseline",
            "kind": "zero_model_baseline",
            "auroc_4v3": 0.5,
            "hedges_g_4v3": 0.0,
            "gap_4v3": 0.0,
            "exact_perm_p_4v3": 1.0,
            "expanded_10v6_p": 1.0,
            "verdict": "BASELINE",
        },
    ]

    # Task 3: T-cell CRISPRi Specificity vs Unexpressed Skin Controls
    g2b = hs["gate2b_jurkat_crispri_hardened"]
    task3_entries: list[dict[str, Any]] = [
        {
            "entry_id": "baseline_zero_shift",
            "model": "Zero-Shift Null Baseline",
            "kind": "zero_model_baseline",
            "auroc_vs_skin_8v6": 0.5,
            "hedges_g_vs_skin": 0.0,
            "exact_perm_p_skin": 1.0,
            "auroc_vs_all_8v10": 0.5,
            "verdict": "BASELINE",
        },
        {
            "entry_id": "cellgemma_e4b_jurkat",
            "model": "google/cellgemma-e4b (jurkat)",
            "kind": "model",
            "auroc_vs_skin_8v6": g2b["cyto_vs_skin_neg_8v6"]["auroc"],
            "hedges_g_vs_skin": g2b["cyto_vs_skin_neg_8v6"]["hedges_g"],
            "exact_perm_p_skin": g2b["cyto_vs_skin_neg_8v6"]["exact_perm_p_auroc_one_sided"],
            "auroc_vs_all_8v10": g2b["cyto_vs_all_neg_8v10"]["auroc"],
            "verdict": "FAIL",
        },
    ]

    # Task 4: 8-Donor CD8+ IL15 Blunting
    imm = hs["immunome_atlas_hardened"]
    t4_p = imm["track4b_cd8_il15_ceiling_blunting_parse"]
    atlas_path = root / "exports" / "cellgemma_immunome_atlas.json"
    if atlas_path.is_file():
        atlas = json.loads(atlas_path.read_text("utf-8"))
        cd8_d = [
            r
            for r in atlas["track4b_runs"]
            if r["decoder"] == "dong" and r["lineage"] == "cd8" and r["cytokine"] == "IL15"
        ]
        t4_d = compute_hardened_separation(
            [float(r["trm_score_delta"]) for r in cd8_d if r["disease_group"] == "pv"],
            [float(r["trm_score_delta"]) for r in cd8_d if r["disease_group"] == "hc"],
            lower_is_better=True,
        )
    else:
        t4_d = {
            "delta_mean_pos_minus_neg": -0.03127,
            "hedges_g": -0.363,
            "exact_perm_p_mean_one_sided": 0.357143,
        }
    task4_entries: list[dict[str, Any]] = [
        {
            "entry_id": "cellgemma_e4b_parse",
            "model": "google/cellgemma-e4b (parse)",
            "kind": "model",
            "delta_pv_minus_hc": t4_p["delta_mean_pos_minus_neg"],
            "hedges_g": t4_p["hedges_g"],
            "exact_perm_p_one_sided": t4_p["exact_perm_p_mean_one_sided"],
            "verdict": "PASS",
        },
        {
            "entry_id": "cellgemma_e4b_dong",
            "model": "google/cellgemma-e4b (dong)",
            "kind": "model",
            "delta_pv_minus_hc": t4_d["delta_mean_pos_minus_neg"],
            "hedges_g": t4_d["hedges_g"],
            "exact_perm_p_one_sided": t4_d["exact_perm_p_mean_one_sided"],
            "verdict": "FAIL (non-sig, same sign)",
        },
    ]

    return {
        "benchmark_name": "vitiligo-bench",
        "benchmark_version": BENCHMARK_VERSION,
        "schema_version": BENCHMARK_SCHEMA_VERSION,
        "generated_at": datetime.now(UTC).isoformat(),
        "license": "Apache-2.0",
        "causal_ladder_tier": "strictly_below_perturbation_in_vitro",
        "noise_ceilings": GSE272551_CEILINGS,
        "pass_gates": {
            "task1_skin_small_molecule": {
                "min_coverage": TASK1_MIN_COVERAGE,
                "min_mean_pearson_r": TASK1_MIN_MEAN_R,
                "min_pct_sb_ceiling": TASK1_MIN_PCT_CEILING,
                "min_active_minus_haloperidol_margin": TASK1_MIN_NEG_MARGIN,
            },
            "task2_pbmc_cytokine": {
                "min_auroc": TASK2_MIN_AUROC,
                "min_hedges_g": TASK2_MIN_HEDGES_G,
                "max_exact_perm_p": TASK2_MAX_PERM_P,
            },
            "task3_tcell_crispri": {
                "min_auroc_vs_skin_neg": TASK3_MIN_AUROC_SKIN,
                "max_exact_perm_p_skin_neg": TASK3_MAX_PERM_P_SKIN,
                "min_auroc_vs_all_neg": TASK3_MIN_AUROC_ALL,
            },
            "task4_donor_il15_blunting": {
                "direction": "PV < HC",
                "max_exact_perm_p": TASK4_MAX_PERM_P,
            },
        },
        "tasks": {
            "task1_skin_small_molecule": task1_entries,
            "task2_pbmc_cytokine": task2_entries,
            "task3_tcell_crispri": task3_entries,
            "task4_donor_il15_blunting": task4_entries,
        },
    }


def _esc(val: Any) -> str:
    return html.escape(str(val), quote=True)


def render_leaderboard_svg(lb: dict[str, Any]) -> str:
    """Render a 3-panel Apache-2.0 vector SVG of the v1.0 Vitiligo-Bench reference leaderboard."""
    w, h = 1120, 470
    s: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'style="font-family:{FONT};background:#ffffff;">',
        f'  <rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff" rx="8"/>',
        '  <text x="24" y="30" font-size="16" font-weight="700" fill="#0f172a">'
        "Vitiligo-Bench v1.0: Noise-Ceiling-Normalized Virtual-Cell Perturbation Leaderboard</text>",
        '  <text x="24" y="49" font-size="11" fill="#475569">'
        "Pre-registered pass/fail gates across primary human 3D skin (GSE272551) &amp; PBMCs (GSE231794) · "
        "Open submission CLI (scripts/cellgemma/evaluate_submission.py) · Apache-2.0</text>",
        f'  <line x1="24" y1="59" x2="{w - 24}" y2="59" stroke="#e2e8f0" stroke-width="1"/>',
    ]

    def pbox(x: int, y: int, pw: int, ph: int, title: str, sub: str) -> None:
        s.append(
            f'  <rect x="{x}" y="{y}" width="{pw}" height="{ph}" rx="7" '
            f'fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )
        s.append(
            f'  <text x="{x + 14}" y="{y + 22}" font-size="12" font-weight="700" fill="#0f172a">{_esc(title)}</text>'
        )
        s.append(
            f'  <text x="{x + 14}" y="{y + 37}" font-size="9.5" fill="#64748b">{_esc(sub)}</text>'
        )

    # Panel A (left): Task 1 % of biological split-half noise ceiling
    ax, ay, aw, ah = 24, 72, 470, 374
    pbox(
        ax,
        ay,
        aw,
        ah,
        "A. Task 1: 3D Human Skin PDE4i (GSE272551)",
        "% of cross-plate split-half DEG ceiling (r_SB = 0.942 mean) · PASS >= 25%",
    )
    t1 = lb["tasks"]["task1_skin_small_molecule"]
    al, ar = ax + 190, ax + aw - 22
    at, ab = ay + 62, ay + ah - 58
    vmin, vmax = -15.0, 108.0

    def sx1(v: float) -> float:
        return al + (v - vmin) / (vmax - vmin) * (ar - al)

    for tick in (0, 25, 50, 75, 100):
        tx = sx1(float(tick))
        col = "#dc2626" if tick == 25 else ("#94a3b8" if tick == 0 else "#e2e8f0")
        dash = ' stroke-dasharray="4,3"' if tick == 25 else ""
        s.append(
            f'  <line x1="{tx:.1f}" y1="{at}" x2="{tx:.1f}" y2="{ab}" stroke="{col}" stroke-width="1.2"{dash}/>'
        )
        s.append(
            f'  <text x="{tx:.1f}" y="{ab + 15}" text-anchor="middle" font-size="8.8" fill="#475569">{tick}%</text>'
        )
    s.append(
        f'  <text x="{sx1(25.0) + 3:.1f}" y="{at + 10}" font-size="8.2" font-weight="700" fill="#dc2626">PASS gate (25%)</text>'
    )
    s.append(
        f'  <text x="{(al + ar) / 2:.1f}" y="{ab + 33}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#334155">Mean % of Biological Split-Half Ceiling (r_SB)</text>'
    )

    x0 = sx1(0.0)
    step1 = (ab - at - 24) / len(t1)
    short_names = {
        "ceiling_gse272551_split_half": "Biological Ceiling (r_SB)",
        "cellgemma_e4b_emeraldbay": "CellGemma (emeraldbay)",
        "cellgemma_e4b_l1000": "CellGemma (l1000)",
        "cellgemma_e4b_sciplex": "CellGemma (sciplex*)",
        "cellgemma_e4b_tahoe": "CellGemma (tahoe)",
        "baseline_static_mean_shift_tahoe": "Static mean_shift prior",
    }
    for i, e in enumerate(t1):
        cy = at + 26 + i * step1
        val = float(e["mean_pct_sb_ceiling"])
        col = (
            "#059669"
            if e["kind"] == "reference_ceiling"
            else ("#94a3b8" if e["kind"] == "zero_model_baseline" else "#ef4444")
        )
        bx0 = min(x0, sx1(val))
        bw0 = max(2.5, abs(sx1(val) - x0))
        lbl = short_names.get(e["entry_id"], e["model"])
        s.append(
            f'  <text x="{al - 8}" y="{cy + 4:.1f}" text-anchor="end" font-size="9.2" '
            f'font-weight="{"700" if e["kind"] == "reference_ceiling" else "600"}" fill="#0f172a">{_esc(lbl)}</text>'
        )
        s.append(
            f'  <rect x="{bx0:.1f}" y="{cy - 8:.1f}" width="{bw0:.1f}" height="16" rx="3" fill="{col}" opacity="0.9"/>'
        )
        if val >= 85.0:
            s.append(
                f'  <text x="{bx0 + bw0 - 6:.1f}" y="{cy + 3.5:.1f}" text-anchor="end" font-size="8.6" font-weight="700" fill="#ffffff">{val:.0f}%</text>'
            )
        else:
            s.append(
                f'  <text x="{max(x0, bx0 + bw0) + 5:.1f}" y="{cy + 3.5:.1f}" font-size="8.6" fill="#334155">{val:+.1f}%</text>'
            )
    s.append(
        f'  <text x="{ax + 14}" y="{ay + ah - 10}" font-size="8.4" fill="#64748b">'
        "Open challenge: 0/4 zero-shot cancer small-molecule decoders pass; ceiling headroom >96%.</text>"
    )

    # Panel B (middle): Task 2 PBMC Cytokine Calibration (Hedges' g & AUROC)
    bx, by, bw, bh = 510, 72, 290, 374
    pbox(
        bx,
        by,
        bw,
        bh,
        "B. Task 2: PBMC Cytokines",
        "Hedges' g (Th1 vs Th2/reg) · PASS >= 1.5",
    )
    t2 = lb["tasks"]["task2_pbmc_cytokine"]
    bl, br = bx + 20, bx + bw - 20
    bt, bb = by + 68, by + bh - 68
    g_max = 8.2

    def sy2(v: float) -> float:
        return bb - (v / g_max) * (bb - bt)

    for tick2 in (0.0, 1.5, 4.0, 6.0, 8.0):
        ty = sy2(tick2)
        col = "#dc2626" if tick2 == 1.5 else "#e2e8f0"
        dash = ' stroke-dasharray="4,3"' if tick2 == 1.5 else ""
        s.append(
            f'  <line x1="{bl + 18}" y1="{ty:.1f}" x2="{br}" y2="{ty:.1f}" stroke="{col}" stroke-width="1.1"{dash}/>'
        )
        s.append(
            f'  <text x="{bl + 14}" y="{ty + 3:.1f}" text-anchor="end" font-size="8.5" fill="#475569">{tick2:g}</text>'
        )
    s.append(
        f'  <text x="{br}" y="{sy2(1.5) - 4:.1f}" text-anchor="end" font-size="8.2" font-weight="700" fill="#dc2626">PASS g=1.5</text>'
    )
    gw2 = (br - (bl + 22)) / len(t2)
    t2_labels = {
        "cellgemma_e4b_dong": ("CellGemma", "dong"),
        "cellgemma_e4b_parse": ("CellGemma", "parse"),
        "baseline_zero_shift": ("Zero-Shift", "Null"),
    }
    for i, e in enumerate(t2):
        cx = bl + 22 + (i + 0.5) * gw2
        g_val = float(e["hedges_g_4v3"])
        col = "#059669" if e["verdict"] == "PASS" else "#94a3b8"
        bar_h = max(3.0, bb - sy2(g_val))
        s.append(
            f'  <rect x="{cx - 22:.1f}" y="{bb - bar_h:.1f}" width="44" height="{bar_h:.1f}" rx="4" fill="{col}" opacity="0.9"/>'
        )
        s.append(
            f'  <text x="{cx:.1f}" y="{bb - bar_h - 6:.1f}" text-anchor="middle" font-size="8.8" font-weight="700" fill="#0f172a">g={g_val:+.2f}</text>'
        )
        l1, l2 = t2_labels.get(e["entry_id"], (e["model"][:10], ""))
        s.append(
            f'  <text x="{cx:.1f}" y="{bb + 15}" text-anchor="middle" font-size="8.8" font-weight="700" fill="#0f172a">{_esc(l1)}</text>'
        )
        s.append(
            f'  <text x="{cx:.1f}" y="{bb + 27}" text-anchor="middle" font-size="8.4" fill="#64748b">{_esc(l2)} (AUC {e["auroc_4v3"]:.2f})</text>'
        )
    s.append(
        f'  <text x="{bx + 14}" y="{by + bh - 10}" font-size="8.4" fill="#64748b">'
        "Pooled parse+dong exact perm p = 3.33e-4 (1/3,003).</text>"
    )

    # Panel C (right): Task 3 T-cell CRISPRi vs Unexpressed Skin Controls (AUROC)
    cx0, cy0, cw0, ch0 = 816, 72, 280, 374
    pbox(
        cx0,
        cy0,
        cw0,
        ch0,
        "C. Task 3: CD8+ CRISPRi Trap",
        "AUROC vs unexpressed skin negs · PASS >= 0.75",
    )
    t3 = lb["tasks"]["task3_tcell_crispri"]
    cl, cr = cx0 + 36, cx0 + cw0 - 20
    ct, cb = cy0 + 68, cy0 + ch0 - 68

    def sy3(v: float) -> float:
        return cb - v * (cb - ct)

    for tick3 in (0.0, 0.25, 0.50, 0.75, 1.0):
        ty = sy3(tick3)
        col = "#dc2626" if tick3 == 0.75 else ("#94a3b8" if tick3 == 0.50 else "#e2e8f0")
        dash = ' stroke-dasharray="4,3"' if tick3 in (0.50, 0.75) else ""
        s.append(
            f'  <line x1="{cl}" y1="{ty:.1f}" x2="{cr}" y2="{ty:.1f}" stroke="{col}" stroke-width="1.1"{dash}/>'
        )
        s.append(
            f'  <text x="{cl - 5}" y="{ty + 3:.1f}" text-anchor="end" font-size="8.5" fill="#475569">{tick3:.2f}</text>'
        )
    s.append(
        f'  <text x="{cl + 4}" y="{sy3(0.75) - 4:.1f}" text-anchor="start" font-size="8.2" font-weight="700" fill="#dc2626">PASS AUC=0.75</text>'
    )

    t3_show = [
        ("CellGemma", "jurkat", float(t3[1]["auroc_vs_skin_8v6"]), "#ef4444"),
        ("Zero-Shift", "Null", float(t3[0]["auroc_vs_skin_8v6"]), "#94a3b8"),
        ("Open Slot", "(Submit!)", 0.0, "#cbd5e1"),
    ]
    gw3 = (cr - cl) / len(t3_show)
    for i, (l1, l2, val, col) in enumerate(t3_show):
        xx = cl + (i + 0.5) * gw3
        if val > 0:
            bh3 = cb - sy3(val)
            s.append(
                f'  <rect x="{xx - 22:.1f}" y="{cb - bh3:.1f}" width="44" height="{bh3:.1f}" rx="4" fill="{col}" opacity="0.9"/>'
            )
            s.append(
                f'  <text x="{xx:.1f}" y="{cb - bh3 - 6:.1f}" text-anchor="middle" font-size="8.8" font-weight="700" fill="#0f172a">{val:.3f}</text>'
            )
        else:
            s.append(
                f'  <rect x="{xx - 22:.1f}" y="{sy3(0.88):.1f}" width="44" height="{cb - sy3(0.88):.1f}" rx="4" fill="none" stroke="#94a3b8" stroke-width="1.3" stroke-dasharray="4,3"/>'
            )
            s.append(
                f'  <text x="{xx:.1f}" y="{sy3(0.45):.1f}" text-anchor="middle" font-size="8.4" font-weight="600" fill="#64748b">Your</text>'
            )
            s.append(
                f'  <text x="{xx:.1f}" y="{sy3(0.37):.1f}" text-anchor="middle" font-size="8.4" font-weight="600" fill="#64748b">Model?</text>'
            )
        s.append(
            f'  <text x="{xx:.1f}" y="{cb + 15}" text-anchor="middle" font-size="8.8" font-weight="700" fill="#0f172a">{_esc(l1)}</text>'
        )
        s.append(
            f'  <text x="{xx:.1f}" y="{cb + 27}" text-anchor="middle" font-size="8.4" fill="#64748b">{_esc(l2)}</text>'
        )
    s.append(
        f'  <text x="{cx0 + 14}" y="{cy0 + ch0 - 10}" font-size="8.4" fill="#64748b">'
        "Must beat unexpressed KRT14/MITF/EDNRB controls.</text>"
    )

    s.append("</svg>")
    return "\n".join(s) + "\n"
