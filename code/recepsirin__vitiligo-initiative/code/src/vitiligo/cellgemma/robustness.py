"""Multi-seed statistical robustness, triple-storm rescue, and dual-rescue validation.

Implements `PREREG-CELLGEMMA-ROBUSTNESS-2026-V4` (`docs/cellgemma-robustness-preregistration.md`)
exclusively on the Gate-2A-validated `decoders/parse/` human PBMC modality of
`google/cellgemma-e4b` (AUROC 1.000, p = 0.0286).
"""

from __future__ import annotations

import json
import math
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import mannwhitneyu, ttest_ind
from scipy.stats import t as student_t

from vitiligo.cellgemma.baselines import load_all_vitiligo_baselines
from vitiligo.cellgemma.engine import CellGemmaRunner
from vitiligo.cellgemma.immune_benchmark import score_immune_prediction
from vitiligo.logging import get_logger

logger = get_logger(__name__)

DEFAULT_ROBUSTNESS_JSON = Path("exports/cellgemma_robustness_validation.json")
DEFAULT_ROBUSTNESS_MD = Path("exports/cellgemma-robustness-report.md")

# Locked 5 independent seeds for PREREG-CELLGEMMA-ROBUSTNESS-2026-V4
ROBUSTNESS_SEEDS: tuple[int, ...] = (42, 101, 202, 303, 404)

# Locked 8 perturbation arms (label, cytokines, role)
ROBUSTNESS_ARMS: tuple[tuple[str, tuple[str, ...], str], ...] = (
    ("IFNG+IL15", ("IFNG", "IL15"), "storm_baseline"),
    ("IFNG+IL15+IL1RN", ("IFNG", "IL15", "IL1RN"), "single_rescuer_il1ra"),
    ("IFNG+IL15+IL22", ("IFNG", "IL15", "IL22"), "single_rescuer_il22"),
    ("IFNG+IL15+IL4", ("IFNG", "IL15", "IL4"), "single_rescuer_il4"),
    ("IFNG+IL15+IL1RN+IL22", ("IFNG", "IL15", "IL1RN", "IL22"), "dual_rescue_synergy"),
    ("IFNG+IL15+IL1B", ("IFNG", "IL15", "IL1B"), "triple_storm_il1b"),
    ("IFNG+IL15+IL1B+IL1RN", ("IFNG", "IL15", "IL1B", "IL1RN"), "triple_storm_rescue_il1ra"),
    ("IFNG+IL15+IL7", ("IFNG", "IL15", "IL7"), "specificity_control_il7"),
)

TRACKED_EFFECTOR_GENES: tuple[str, ...] = (
    "CXCL9",
    "CXCL10",
    "CXCL11",
    "IDO1",
    "ISG15",
    "STAT1",
    "GBP1",
    "S100A9",
    "CCL3",
    "CCL4",
    "GZMB",
    "PRF1",
)


def summarize_samples(values: list[float]) -> dict[str, float]:
    """Compute mean, sample SD, SE, median, min/max, and 95% Student-t CI."""
    arr = np.asarray(values, dtype=np.float64)
    n = int(arr.size)
    if n == 0:
        return {
            "n": 0,
            "mean": 0.0,
            "sd": 0.0,
            "se": 0.0,
            "ci95_low": 0.0,
            "ci95_high": 0.0,
            "median": 0.0,
            "min": 0.0,
            "max": 0.0,
        }
    mean = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if n >= 2 else 0.0
    se = sd / math.sqrt(n) if n >= 2 else 0.0
    t_crit = float(student_t.ppf(0.975, df=n - 1)) if n >= 2 else 0.0
    margin = t_crit * se
    return {
        "n": n,
        "mean": round(mean, 5),
        "sd": round(sd, 5),
        "se": round(se, 5),
        "ci95_low": round(mean - margin, 5),
        "ci95_high": round(mean + margin, 5),
        "median": round(float(np.median(arr)), 5),
        "min": round(float(np.min(arr)), 5),
        "max": round(float(np.max(arr)), 5),
    }


def compare_two_arms(treat_vals: list[float], ref_vals: list[float]) -> dict[str, float]:
    """Compute Welch's two-sided t-test, Welch 95% CI, exact Mann-Whitney U, and Cohen's d."""
    a = np.asarray(treat_vals, dtype=np.float64)
    b = np.asarray(ref_vals, dtype=np.float64)
    na, nb = int(a.size), int(b.size)
    ma, mb = float(np.mean(a)), float(np.mean(b))
    delta = ma - mb
    pct_red = (-delta / mb) if abs(mb) > 1e-9 else 0.0

    va = float(np.var(a, ddof=1)) if na >= 2 else 0.0
    vb = float(np.var(b, ddof=1)) if nb >= 2 else 0.0
    se_diff = math.sqrt((va / max(na, 1)) + (vb / max(nb, 1)))

    if se_diff <= 1e-12:
        t_stat = 0.0 if abs(delta) <= 1e-12 else (-1e6 if delta < 0 else 1e6)
        p_welch = 1.0 if abs(delta) <= 1e-12 else 0.0
        ci_lo, ci_hi = delta, delta
    else:
        tr = ttest_ind(a, b, equal_var=False)
        t_stat = float(tr.statistic)
        p_welch = float(tr.pvalue)
        num = (va / na + vb / nb) ** 2
        den = ((va / na) ** 2 / max(na - 1, 1)) + ((vb / nb) ** 2 / max(nb - 1, 1))
        df_w = num / den if den > 1e-15 else float(max(na + nb - 2, 1))
        t_crit = float(student_t.ppf(0.975, df=df_w))
        ci_lo = delta - t_crit * se_diff
        ci_hi = delta + t_crit * se_diff

    combined = list(treat_vals) + list(ref_vals)
    mw_method = "exact" if len(set(combined)) == len(combined) else "auto"
    mw = mannwhitneyu(a, b, alternative="two-sided", method=mw_method)
    u_stat = float(mw.statistic)
    p_mw = float(mw.pvalue)

    pooled_var = (((na - 1) * va) + ((nb - 1) * vb)) / max(na + nb - 2, 1)
    cohens_d = (delta / math.sqrt(pooled_var)) if pooled_var > 1e-12 else 0.0

    return {
        "treat_mean": round(ma, 5),
        "ref_mean": round(mb, 5),
        "delta_mean": round(delta, 5),
        "pct_reduction_vs_ref": round(pct_red, 4),
        "ci95_delta_low": round(ci_lo, 5),
        "ci95_delta_high": round(ci_hi, 5),
        "welch_t": round(t_stat, 4),
        "welch_p": round(p_welch, 6),
        "mannwhitney_u": round(u_stat, 2),
        "mannwhitney_p": round(p_mw, 6),
        "cohens_d": round(cohens_d, 4),
    }


def evaluate_robustness_hypotheses(
    *,
    arm_summaries: dict[str, dict[str, Any]],
    contrasts_vs_storm: dict[str, dict[str, Any]],
    triple_rescue_contrast: dict[str, Any],
    dual_vs_best_single_contrast: dict[str, Any],
    best_single_rescuer: str,
) -> dict[str, Any]:
    """Apply locked PREREG-CELLGEMMA-ROBUSTNESS-2026-V4 decision rules for H1-H4."""
    # H1: Multi-seed replication for single rescuers (IL1RN, IL22, IL4)
    h1_results: dict[str, dict[str, Any]] = {}
    for arm_label in ("IFNG+IL15+IL1RN", "IFNG+IL15+IL22", "IFNG+IL15+IL4"):
        c_ifn = contrasts_vs_storm[arm_label]["ifn_jak_lfc"]
        c_trm = contrasts_vs_storm[arm_label]["delta_trm_score"]
        cyto_seeds = int(arm_summaries[arm_label]["cytotoxic_induction_seeds"])
        ifn_pass = bool(c_ifn["delta_mean"] <= -0.15 and c_ifn["welch_p"] < 0.05)
        trm_pass = bool(c_trm["delta_mean"] <= -0.03 and c_trm["welch_p"] < 0.05)
        replicated = bool((ifn_pass or trm_pass) and cyto_seeds == 0)
        h1_results[arm_label] = {
            "verdict": "REPLICATED" if replicated else "UNREPLICATED_DOWNGRADE",
            "replicated": replicated,
            "ifn_bar_met": ifn_pass,
            "trm_bar_met": trm_pass,
            "cytotoxic_induction_seeds": cyto_seeds,
            "delta_ifn_mean": c_ifn["delta_mean"],
            "pct_ifn_reduction": c_ifn["pct_reduction_vs_ref"],
            "welch_p_ifn": c_ifn["welch_p"],
            "delta_trm_mean": c_trm["delta_mean"],
            "welch_p_trm": c_trm["welch_p"],
        }

    # H2: Triple-storm rescue (IFNG+IL15+IL1B+IL1RN vs IFNG+IL15+IL1B)
    t_ifn = triple_rescue_contrast["ifn_jak_lfc"]
    t_trm = triple_rescue_contrast["delta_trm_score"]
    t_cyto = int(arm_summaries["IFNG+IL15+IL1B+IL1RN"]["cytotoxic_induction_seeds"])
    h2_ifn_pass = bool(t_ifn["delta_mean"] <= -0.15 and t_ifn["welch_p"] < 0.05)
    h2_trm_pass = bool(t_trm["delta_mean"] <= -0.03 and t_trm["welch_p"] < 0.05)
    h2_pass = bool((h2_ifn_pass or h2_trm_pass) and t_cyto == 0)
    h2_result = {
        "verdict": "TRIPLE_STORM_RESCUED" if h2_pass else "TRIPLE_STORM_NOT_RESCUED",
        "passed": h2_pass,
        "ifn_bar_met": h2_ifn_pass,
        "trm_bar_met": h2_trm_pass,
        "cytotoxic_induction_seeds": t_cyto,
        "delta_ifn_mean": t_ifn["delta_mean"],
        "pct_ifn_reduction": t_ifn["pct_reduction_vs_ref"],
        "welch_p_ifn": t_ifn["welch_p"],
        "delta_trm_mean": t_trm["delta_mean"],
        "welch_p_trm": t_trm["welch_p"],
    }

    # H3: Dual rescue synergy (IFNG+IL15+IL1RN+IL22 vs single agents)
    d_dual = float(contrasts_vs_storm["IFNG+IL15+IL1RN+IL22"]["ifn_jak_lfc"]["delta_mean"])
    d_il1rn = float(contrasts_vs_storm["IFNG+IL15+IL1RN"]["ifn_jak_lfc"]["delta_mean"])
    d_il22 = float(contrasts_vs_storm["IFNG+IL15+IL22"]["ifn_jak_lfc"]["delta_mean"])
    additive_expected = d_il1rn + d_il22
    additive_excess = d_dual - additive_expected
    d_vs_best = float(dual_vs_best_single_contrast["ifn_jak_lfc"]["delta_mean"])
    p_vs_best = float(dual_vs_best_single_contrast["ifn_jak_lfc"]["welch_p"])
    if d_vs_best < -0.05 and p_vs_best < 0.05 and additive_excess < -0.05:
        h3_tier = "SYNERGISTIC"
    elif d_vs_best <= -0.05:
        h3_tier = "IMPROVED_ADDITIVE"
    elif abs(d_vs_best) < 0.05:
        h3_tier = "REDUNDANT_CEILING"
    else:
        h3_tier = "ANTAGONISTIC"
    h3_result = {
        "verdict": h3_tier,
        "best_single_rescuer": best_single_rescuer,
        "dual_delta_ifn_vs_storm": round(d_dual, 5),
        "il1rn_delta_ifn_vs_storm": round(d_il1rn, 5),
        "il22_delta_ifn_vs_storm": round(d_il22, 5),
        "additive_expected_delta": round(additive_expected, 5),
        "additive_excess": round(additive_excess, 5),
        "dual_vs_best_single_delta_ifn": round(d_vs_best, 5),
        "dual_vs_best_single_welch_p": round(p_vs_best, 6),
    }

    # H4: Specificity negative control (IFNG+IL15+IL7 should NOT rescue the storm)
    il7_ifn = contrasts_vs_storm["IFNG+IL15+IL7"]["ifn_jak_lfc"]
    dilution_flag = bool(il7_ifn["delta_mean"] <= -0.15 and il7_ifn["welch_p"] < 0.05)
    h4_pass = bool(il7_ifn["delta_mean"] > -0.15)
    h4_result = {
        "verdict": (
            "PROMPT_DILUTION_ARTIFACT_HALT"
            if dilution_flag
            else ("SPECIFIC" if h4_pass else "BORDERLINE_NONSPECIFIC")
        ),
        "passed": h4_pass,
        "prompt_dilution_flagged": dilution_flag,
        "delta_ifn_mean": il7_ifn["delta_mean"],
        "welch_p_ifn": il7_ifn["welch_p"],
    }

    return {
        "h1_single_rescuer_replication": h1_results,
        "h2_triple_storm_il1b_rescue": h2_result,
        "h3_dual_rescue_synergy": h3_result,
        "h4_specificity_control": h4_result,
    }


def run_robustness_validation(
    *,
    runner: CellGemmaRunner | None = None,
    seeds: tuple[int, ...] = ROBUSTNESS_SEEDS,
    max_new_tokens: int = 512,
    batch_size: int = 2,
    temperature: float = 0.7,
    out_json: Path = DEFAULT_ROBUSTNESS_JSON,
    out_md: Path = DEFAULT_ROBUSTNESS_MD,
    force_rerun: bool = False,
) -> dict[str, Any]:
    """Execute PREREG-CELLGEMMA-ROBUSTNESS-2026-V4 across all 8 locked arms x N seeds."""
    cg = runner or CellGemmaRunner()
    baselines = load_all_vitiligo_baselines()
    hc_all = baselines["gse231794_hc_pbmc_all"]

    cyt_specs: list[tuple[str, list[str]]] = [
        (label, list(cyts)) for label, cyts, _role in ROBUSTNESS_ARMS
    ]
    arm_roles = {label: role for label, _cyts, role in ROBUSTNESS_ARMS}
    arm_cyts = {label: list(cyts) for label, cyts, _role in ROBUSTNESS_ARMS}

    # Collect per-seed scored runs for every arm
    per_arm_runs: dict[str, list[dict[str, Any]]] = {label: [] for label, _c, _r in ROBUSTNESS_ARMS}

    for seed in seeds:
        logger.info(
            "[Robustness V4] Running %d arms on %s (seed=%d)...",
            len(cyt_specs),
            hc_all.baseline_id,
            seed,
        )
        results = cg.predict_cytokines_batch(
            baseline=hc_all,
            cytokine_specs=cyt_specs,
            dataset="parse",
            seed=seed,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            batch_size=batch_size,
            force_rerun=force_rerun,
        )
        for (label, _cyts, _role), res in zip(ROBUSTNESS_ARMS, results, strict=True):
            scored = score_immune_prediction(res)
            up_set = set(res.up_genes)
            down_set = set(res.down_genes)
            cyto_hits = list(scored["trm_cytotoxic_module"]["hit_genes"])
            induces_cyto = any(g in ("+GZMB", "+PRF1") for g in cyto_hits)
            per_arm_runs[label].append(
                {
                    "seed": seed,
                    "cache_key": res.cache_key,
                    "ifn_jak_lfc": round(float(scored["ifn_jak_module"]["mean_lfc"]), 5),
                    "ifn_up_hits": int(scored["ifn_jak_module"]["n_up_hits"]),
                    "ifn_hits": list(scored["ifn_jak_module"]["hit_genes"]),
                    "delta_trm_score": round(float(scored["trm_index"]["delta_trm_score"]), 5),
                    "trm_cytotoxic_lfc": round(
                        float(scored["trm_cytotoxic_module"]["mean_lfc"]), 5
                    ),
                    "trm_cytotoxic_hits": cyto_hits,
                    "induces_cytotoxins": induces_cyto,
                    "n_up": int(scored["n_up"]),
                    "n_down": int(scored["n_down"]),
                    "is_truncated": bool(res.is_truncated),
                    "tracked_up": [g for g in TRACKED_EFFECTOR_GENES if g in up_set],
                    "tracked_down": [g for g in TRACKED_EFFECTOR_GENES if g in down_set],
                    "top_up": [x["gene"] for x in scored["top_up"][:6]],
                    "top_down": [x["gene"] for x in scored["top_down"][:6]],
                }
            )

    # Aggregate per-arm statistics and per-gene reproducibility frequency
    arm_summaries: dict[str, dict[str, Any]] = {}
    for label, _cyts, _role in ROBUSTNESS_ARMS:
        runs = per_arm_runs[label]
        ifn_vals = [float(r["ifn_jak_lfc"]) for r in runs]
        hits_vals = [float(r["ifn_up_hits"]) for r in runs]
        trm_vals = [float(r["delta_trm_score"]) for r in runs]
        cyto_vals = [float(r["trm_cytotoxic_lfc"]) for r in runs]
        gene_freq: dict[str, dict[str, int]] = {}
        for g in TRACKED_EFFECTOR_GENES:
            n_up_g = sum(1 for r in runs if g in r["tracked_up"])
            n_dn_g = sum(1 for r in runs if g in r["tracked_down"])
            gene_freq[g] = {"up_seeds": n_up_g, "down_seeds": n_dn_g}
        arm_summaries[label] = {
            "arm": label,
            "cytokines": arm_cyts[label],
            "role": arm_roles[label],
            "n_seeds": len(runs),
            "ifn_jak_lfc": summarize_samples(ifn_vals),
            "ifn_up_hits": summarize_samples(hits_vals),
            "delta_trm_score": summarize_samples(trm_vals),
            "trm_cytotoxic_lfc": summarize_samples(cyto_vals),
            "cytotoxic_induction_seeds": sum(1 for r in runs if r["induces_cytotoxins"]),
            "gene_reproducibility": gene_freq,
            "per_seed": runs,
        }

    def _contrast(treat_label: str, ref_label: str) -> dict[str, Any]:
        tr = per_arm_runs[treat_label]
        rf = per_arm_runs[ref_label]
        return {
            "treat_arm": treat_label,
            "ref_arm": ref_label,
            "ifn_jak_lfc": compare_two_arms(
                [float(r["ifn_jak_lfc"]) for r in tr],
                [float(r["ifn_jak_lfc"]) for r in rf],
            ),
            "delta_trm_score": compare_two_arms(
                [float(r["delta_trm_score"]) for r in tr],
                [float(r["delta_trm_score"]) for r in rf],
            ),
            "trm_cytotoxic_lfc": compare_two_arms(
                [float(r["trm_cytotoxic_lfc"]) for r in tr],
                [float(r["trm_cytotoxic_lfc"]) for r in rf],
            ),
            "ifn_up_hits": compare_two_arms(
                [float(r["ifn_up_hits"]) for r in tr],
                [float(r["ifn_up_hits"]) for r in rf],
            ),
        }

    # Contrasts of all non-baseline arms vs IFNG+IL15 storm baseline
    contrasts_vs_storm: dict[str, dict[str, Any]] = {}
    for label, _cyts, _role in ROBUSTNESS_ARMS:
        if label == "IFNG+IL15":
            continue
        contrasts_vs_storm[label] = _contrast(label, "IFNG+IL15")

    triple_rescue_contrast = _contrast("IFNG+IL15+IL1B+IL1RN", "IFNG+IL15+IL1B")

    # Determine best single rescuer between IL1RN and IL22 on IFN/JAK mean LFC
    il1rn_mean = float(arm_summaries["IFNG+IL15+IL1RN"]["ifn_jak_lfc"]["mean"])
    il22_mean = float(arm_summaries["IFNG+IL15+IL22"]["ifn_jak_lfc"]["mean"])
    best_single = "IFNG+IL15+IL1RN" if il1rn_mean <= il22_mean else "IFNG+IL15+IL22"
    dual_vs_best_single_contrast = _contrast("IFNG+IL15+IL1RN+IL22", best_single)

    hypotheses = evaluate_robustness_hypotheses(
        arm_summaries=arm_summaries,
        contrasts_vs_storm=contrasts_vs_storm,
        triple_rescue_contrast=triple_rescue_contrast,
        dual_vs_best_single_contrast=dual_vs_best_single_contrast,
        best_single_rescuer=best_single,
    )

    payload: dict[str, Any] = {
        "document_id": "PREREG-CELLGEMMA-ROBUSTNESS-2026-V4",
        "generated_at": datetime.now(UTC).isoformat(),
        "model_id": cg.model_id,
        "decoder": "parse",
        "baseline_id": hc_all.baseline_id,
        "seeds": list(seeds),
        "temperature": temperature,
        "max_new_tokens": max_new_tokens,
        "prior_gate_validation": "Gate 2A PASS (AUROC 1.000, p = 0.0286 on GSE231794 PBMCs)",
        "causal_ladder_tier": "in_silico_perturbation_below_in_vitro_multiseed_statistical_audit",
        "arms": [arm_summaries[label] for label, _c, _r in ROBUSTNESS_ARMS],
        "contrasts_vs_storm": contrasts_vs_storm,
        "triple_storm_rescue_contrast": triple_rescue_contrast,
        "dual_vs_best_single_contrast": dual_vs_best_single_contrast,
        "hypotheses": hypotheses,
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    out_md.write_text(render_robustness_markdown(payload), encoding="utf-8")
    logger.info(
        "[Robustness V4] Complete. H1(IL1RN)=%s, H2(triple)=%s, H3(dual)=%s, H4(spec)=%s",
        hypotheses["h1_single_rescuer_replication"]["IFNG+IL15+IL1RN"]["verdict"],
        hypotheses["h2_triple_storm_il1b_rescue"]["verdict"],
        hypotheses["h3_dual_rescue_synergy"]["verdict"],
        hypotheses["h4_specificity_control"]["verdict"],
    )
    return payload


def render_robustness_markdown(payload: dict[str, Any]) -> str:
    """Render auditable Markdown report for PREREG-CELLGEMMA-ROBUSTNESS-2026-V4."""
    hyp = payload["hypotheses"]
    h1 = hyp["h1_single_rescuer_replication"]
    h2 = hyp["h2_triple_storm_il1b_rescue"]
    h3 = hyp["h3_dual_rescue_synergy"]
    h4 = hyp["h4_specificity_control"]

    lines = [
        "# CellGemma Multi-Seed Robustness, Triple-Storm & Dual-Rescue Validation",
        "",
        f"**Pre-Registration ID:** `{payload['document_id']}`  ",
        f"**Model:** `{payload['model_id']}` (`decoders/{payload['decoder']}/`, {payload['prior_gate_validation']})  ",
        f"**Baseline:** `{payload['baseline_id']}` | **Seeds (N={len(payload['seeds'])}):** `{', '.join(str(s) for s in payload['seeds'])}` | **Temperature:** `{payload['temperature']}`  ",
        f"**Generated:** `{payload['generated_at']}`",
        "",
        "## Pre-Registered Hypothesis Verdicts (H1-H4)",
        "",
        f"- **H1 (`IFNG+IL15+IL1RN` vs storm):** `{h1['IFNG+IL15+IL1RN']['verdict']}` (`Delta IFN = {h1['IFNG+IL15+IL1RN']['delta_ifn_mean']:+.4f}`, `{h1['IFNG+IL15+IL1RN']['pct_ifn_reduction'] * 100:+.1f}%`, Welch `p = {h1['IFNG+IL15+IL1RN']['welch_p_ifn']:.4g}`; `Delta S_TRM = {h1['IFNG+IL15+IL1RN']['delta_trm_mean']:+.5f}`, Welch `p = {h1['IFNG+IL15+IL1RN']['welch_p_trm']:.4g}`)",
        f"- **H1 (`IFNG+IL15+IL22` vs storm):** `{h1['IFNG+IL15+IL22']['verdict']}` (`Delta IFN = {h1['IFNG+IL15+IL22']['delta_ifn_mean']:+.4f}`, `{h1['IFNG+IL15+IL22']['pct_ifn_reduction'] * 100:+.1f}%`, Welch `p = {h1['IFNG+IL15+IL22']['welch_p_ifn']:.4g}`; `Delta S_TRM = {h1['IFNG+IL15+IL22']['delta_trm_mean']:+.5f}`, Welch `p = {h1['IFNG+IL15+IL22']['welch_p_trm']:.4g}`)",
        f"- **H1 (`IFNG+IL15+IL4` vs storm):** `{h1['IFNG+IL15+IL4']['verdict']}` (`Delta IFN = {h1['IFNG+IL15+IL4']['delta_ifn_mean']:+.4f}`, `{h1['IFNG+IL15+IL4']['pct_ifn_reduction'] * 100:+.1f}%`, Welch `p = {h1['IFNG+IL15+IL4']['welch_p_ifn']:.4g}`; `Delta S_TRM = {h1['IFNG+IL15+IL4']['delta_trm_mean']:+.5f}`, Welch `p = {h1['IFNG+IL15+IL4']['welch_p_trm']:.4g}`)",
        f"- **H2 (`IFNG+IL15+IL1B+IL1RN` vs `IFNG+IL15+IL1B` triple storm):** `{h2['verdict']}` (`Delta IFN = {h2['delta_ifn_mean']:+.4f}`, `{h2['pct_ifn_reduction'] * 100:+.1f}%`, Welch `p = {h2['welch_p_ifn']:.4g}`; `Delta S_TRM = {h2['delta_trm_mean']:+.5f}`, Welch `p = {h2['welch_p_trm']:.4g}`)",
        f"- **H3 (`IFNG+IL15+IL1RN+IL22` vs best single `{h3['best_single_rescuer']}`):** `{h3['verdict']}` (`Delta vs best = {h3['dual_vs_best_single_delta_ifn']:+.4f}`, Welch `p = {h3['dual_vs_best_single_welch_p']:.4g}`, additive excess `{h3['additive_excess']:+.4f}`)",
        f"- **H4 (Specificity control `IFNG+IL15+IL7` vs storm):** `{h4['verdict']}` (`Delta IFN = {h4['delta_ifn_mean']:+.4f}`, Welch `p = {h4['welch_p_ifn']:.4g}`)",
        "",
        "---",
        "",
        "## 1. Per-Arm 5-Seed Summary (Mean +/- SD & 95% t-CI)",
        "",
        "| Arm | Role | IFN/JAK LFC (Mean +/- SD) | IFN/JAK 95% CI | IFN Up Hits | Delta S_TRM (Mean +/- SD) | Delta S_TRM 95% CI | +GZMB/+PRF1 Seeds |",
        "|---|---|---:|---|---:|---:|---|---:|",
    ]
    for arm in payload["arms"]:
        ifn = arm["ifn_jak_lfc"]
        hits = arm["ifn_up_hits"]
        trm = arm["delta_trm_score"]
        lines.append(
            f"| **{arm['arm']}** | `{arm['role']}` | `{ifn['mean']:+.4f} +/- {ifn['sd']:.4f}` | "
            f"`[{ifn['ci95_low']:+.4f}, {ifn['ci95_high']:+.4f}]` | "
            f"`{hits['mean']:.1f}/16` | `{trm['mean']:+.5f} +/- {trm['sd']:.5f}` | "
            f"`[{trm['ci95_low']:+.5f}, {trm['ci95_high']:+.5f}]` | {arm['cytotoxic_induction_seeds']}/{arm['n_seeds']} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 2. Pairwise Contrasts vs. `IFNG+IL15` Storm Baseline",
            "",
            "| Arm vs. `IFNG+IL15` | Delta IFN/JAK | 95% CI (Delta IFN) | % Storm Change | Welch p (IFN) | MW p (IFN) | Delta S_TRM | Welch p (TRM) | Cohen d (IFN) |",
            "|---|---:|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for label, c in payload["contrasts_vs_storm"].items():
        ci = c["ifn_jak_lfc"]
        ct = c["delta_trm_score"]
        lines.append(
            f"| **{label}** | `{ci['delta_mean']:+.4f}` | `[{ci['ci95_delta_low']:+.4f}, {ci['ci95_delta_high']:+.4f}]` | "
            f"`{ci['pct_reduction_vs_ref'] * 100:+.1f}%` | `{ci['welch_p']:.4g}` | `{ci['mannwhitney_p']:.4g}` | "
            f"`{ct['delta_mean']:+.5f}` | `{ct['welch_p']:.4g}` | `{ci['cohens_d']:+.2f}` |"
        )

    trc = payload["triple_storm_rescue_contrast"]
    lines.extend(
        [
            "",
            "---",
            "",
            "## 3. Direct Triple-Storm & Dual-Rescue Contrasts",
            "",
            "| Contrast | Delta IFN/JAK | 95% CI (Delta IFN) | % Reduction | Welch p (IFN) | MW p (IFN) | Delta S_TRM | Welch p (TRM) |",
            "|---|---:|---|---:|---:|---:|---:|---:|",
            f"| **`IFNG+IL15+IL1B+IL1RN` vs `IFNG+IL15+IL1B`** | `{trc['ifn_jak_lfc']['delta_mean']:+.4f}` | "
            f"`[{trc['ifn_jak_lfc']['ci95_delta_low']:+.4f}, {trc['ifn_jak_lfc']['ci95_delta_high']:+.4f}]` | "
            f"`{trc['ifn_jak_lfc']['pct_reduction_vs_ref'] * 100:+.1f}%` | `{trc['ifn_jak_lfc']['welch_p']:.4g}` | "
            f"`{trc['ifn_jak_lfc']['mannwhitney_p']:.4g}` | `{trc['delta_trm_score']['delta_mean']:+.5f}` | `{trc['delta_trm_score']['welch_p']:.4g}` |",
        ]
    )
    dbc = payload["dual_vs_best_single_contrast"]
    lines.append(
        f"| **`IFNG+IL15+IL1RN+IL22` vs `{dbc['ref_arm']}`** | `{dbc['ifn_jak_lfc']['delta_mean']:+.4f}` | "
        f"`[{dbc['ifn_jak_lfc']['ci95_delta_low']:+.4f}, {dbc['ifn_jak_lfc']['ci95_delta_high']:+.4f}]` | "
        f"`{dbc['ifn_jak_lfc']['pct_reduction_vs_ref'] * 100:+.1f}%` | `{dbc['ifn_jak_lfc']['welch_p']:.4g}` | "
        f"`{dbc['ifn_jak_lfc']['mannwhitney_p']:.4g}` | `{dbc['delta_trm_score']['delta_mean']:+.5f}` | `{dbc['delta_trm_score']['welch_p']:.4g}` |"
    )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 4. Per-Gene Reproducibility Frequency Across Seeds (+up / -down out of N)",
            "",
            "| Arm | " + " | ".join(TRACKED_EFFECTOR_GENES) + " |",
            "|---|" + "|".join("---:" for _ in TRACKED_EFFECTOR_GENES) + "|",
        ]
    )
    for arm in payload["arms"]:
        gf = arm["gene_reproducibility"]
        cells = []
        for g in TRACKED_EFFECTOR_GENES:
            u = gf[g]["up_seeds"]
            d = gf[g]["down_seeds"]
            if u and d:
                cells.append(f"+{u}/-{d}")
            elif u:
                cells.append(f"+{u}")
            elif d:
                cells.append(f"-{d}")
            else:
                cells.append("0")
        lines.append(f"| **{arm['arm']}** | " + " | ".join(cells) + " |")

    lines.append("")
    lines.append(
        "*Multi-seed in-silico perturbation statistical audit (below `perturbation_in_vitro` on the causal ladder). Wet-lab ex-vivo validation required.*"
    )
    return "\n".join(lines) + "\n"
