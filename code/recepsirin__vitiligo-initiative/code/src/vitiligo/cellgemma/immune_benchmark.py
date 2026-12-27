"""Pre-registered Gate 2 In-Distribution Immune Benchmark for CellGemma.

Implements `PREREG-CELLGEMMA-IMMUNE-2026-V2` (`docs/cellgemma-immune-preregistration.md`):
- Track 2A: Human PBMC cytokine perturbations (`decoders/parse/`) on `GSE231794` healthy
  controls (`HC1-3`) vs. observed progressive vitiligo signatures (`PV1-5` - `HC1-3`).
- Track 2B: Human T-cell CRISPRi target knockdowns (`decoders/jurkat/`) on `GSE231794`
  progressive vitiligo CD8+ T cells (`PV1-5`), validating 8 positive vitiligo immune targets
  against 6 skin-lineage + 4 expression-matched non-effector T-cell controls before promoting
  12 exploratory vitiligo GWAS / T_RM genetic targets.
"""

from __future__ import annotations

import json
from dataclasses import asdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import binomtest, pearsonr

from vitiligo.cellgemma.baselines import (
    compute_pseudobulk_log2fc,
    load_all_vitiligo_baselines,
)
from vitiligo.cellgemma.benchmark import (
    GroupSeparationMetrics,
    evaluate_group_separation,
    score_module,
    score_vitiligo_prediction,
)
from vitiligo.cellgemma.engine import CellGemmaRunner, PerturbationResult
from vitiligo.logging import get_logger
from vitiligo.models.trm_score import TRM_CORE_GENES

logger = get_logger(__name__)

DEFAULT_IMMUNE_JSON = Path("exports/cellgemma_immune_benchmark.json")
DEFAULT_IMMUNE_MD = Path("exports/cellgemma-immune-report.md")

# Locked 18-gene CD8+ T_RM & cytotoxic effector module (PREREG-CELLGEMMA-IMMUNE-2026-V2)
TRM_CYTOTOXIC_MODULE: tuple[str, ...] = (
    *TRM_CORE_GENES,
    "NKG7",
    "GNLY",
    "GZMA",
    "GZMH",
    "IFNG",
    "CCL4",
    "CCL5",
)

# Locked Track 2A PBMC cytokine panel (label, cytokine_genes, group)
TRACK2A_CYTOKINES: tuple[tuple[str, list[str], str], ...] = (
    ("IFNG", ["IFNG"], "th1_vitiligo_driver"),
    ("IL15", ["IL15"], "th1_vitiligo_driver"),
    ("IFNG+IL15", ["IFNG", "IL15"], "th1_vitiligo_driver"),
    ("IFNB1", ["IFNB1"], "th1_vitiligo_driver"),
    ("TNF", ["TNF"], "proinflammatory_comparator"),
    ("IL4", ["IL4"], "th2_reg_control"),
    ("IL13", ["IL13"], "th2_reg_control"),
    ("TGFB1", ["TGFB1"], "th2_reg_control"),
)

# Locked Track 2B T-cell CRISPRi target panels
TRACK2B_POS_TARGETS: tuple[str, ...] = (
    "JAK1",
    "JAK2",
    "JAK3",
    "STAT1",
    "STAT3",
    "IFNGR1",
    "IL2RB",
    "TYK2",
)
TRACK2B_NEG_SKIN: tuple[str, ...] = (
    "PDE4B",
    "MITF",
    "TYR",
    "KRT14",
    "EDNRB",
    "PLA2G12A",
)
TRACK2B_NEG_EXPRESSED_T: tuple[str, ...] = (
    "ACTN4",
    "MDH1",
    "TALDO1",
    "GSTO1",
)
TRACK2B_EXPLORATORY: tuple[str, ...] = (
    "IL2RG",
    "STAT5A",
    "STAT5B",
    "IRF1",
    "CXCR3",
    "CXCR6",
    "ITGAE",
    "CD69",
    "TBX21",
    "RUNX3",
    "PTPN22",
    "SYK",
)


def score_immune_prediction(result: PerturbationResult) -> dict[str, Any]:
    """Extend standard vitiligo module scoring with the 18-gene TRM_CYTOTOXIC_MODULE."""
    base_scored = score_vitiligo_prediction(result)
    cyto_mod = score_module(
        genes=result.genes,
        predicted_lfc=result.predicted_lfc,
        residual_vec=result.residual_vec,
        up_genes=result.up_genes,
        down_genes=result.down_genes,
        module_genes=TRM_CYTOTOXIC_MODULE,
    )
    return {
        **base_scored,
        "trm_cytotoxic_module": asdict(cyto_mod),
    }


def evaluate_disease_concordance(
    *,
    result: PerturbationResult,
    observed_pv_vs_hc_lfc: dict[str, float],
    min_abs_obs_lfc: float = 0.25,
) -> dict[str, Any]:
    """Measure alignment between predicted cytokine shift on HC cells and observed PV vs HC DEGs."""
    g2i = {g.upper(): i for i, g in enumerate(result.genes)}
    mean_shift_lfc = result.baseline_expr - result.ctrl_expr

    obs_vals: list[float] = []
    pred_vals: list[float] = []
    mean_vals: list[float] = []
    obs_filtered = {
        g: lfc for g, lfc in observed_pv_vs_hc_lfc.items() if abs(lfc) >= min_abs_obs_lfc
    }
    for sym, obs in obs_filtered.items():
        if sym in g2i:
            idx = g2i[sym]
            obs_vals.append(obs)
            pred_vals.append(float(result.predicted_lfc[idx]))
            mean_vals.append(float(mean_shift_lfc[idx]))

    n_ov = len(obs_vals)
    if n_ov >= 3 and np.std(pred_vals) > 0 and np.std(obs_vals) > 0:
        pr = pearsonr(pred_vals, obs_vals)
        r_cg, p_cg = float(pr.statistic), float(pr.pvalue)
    else:
        r_cg, p_cg = 0.0, 1.0

    if n_ov >= 3 and np.std(mean_vals) > 0 and np.std(obs_vals) > 0:
        r_mean = float(pearsonr(mean_vals, obs_vals).statistic)
    else:
        r_mean = 0.0

    n_res_ov = 0
    n_res_ok = 0
    for sym in result.up_genes:
        if sym in obs_filtered:
            n_res_ov += 1
            if obs_filtered[sym] > 0:
                n_res_ok += 1
    for sym in result.down_genes:
        if sym in obs_filtered:
            n_res_ov += 1
            if obs_filtered[sym] < 0:
                n_res_ok += 1
    sign_acc = (n_res_ok / n_res_ov) if n_res_ov > 0 else 0.0
    sign_p = float(binomtest(n_res_ok, n_res_ov, 0.5).pvalue) if n_res_ov > 0 else 1.0

    return {
        "n_obs_degs_overlap": n_ov,
        "pearson_cellgemma": round(r_cg, 4),
        "pearson_pvalue": round(p_cg, 6),
        "pearson_mean_shift": round(r_mean, 4),
        "n_residual_overlap": n_res_ov,
        "n_residual_concordant": n_res_ok,
        "residual_sign_accuracy": round(sign_acc, 4),
        "residual_sign_pvalue": round(sign_p, 6),
    }


def decide_immune_gate_verdict(
    *,
    track2a_pbmc_rows: list[dict[str, Any]],
    track2a_pbmc_sep: GroupSeparationMetrics,
    track2b_sep_skin_cyto: GroupSeparationMetrics,
    track2b_sep_all_cyto: GroupSeparationMetrics,
    track2b_sep_skin_trm: GroupSeparationMetrics,
    track2b_sep_all_trm: GroupSeparationMetrics,
) -> dict[str, Any]:
    """Apply pre-registered PREREG-CELLGEMMA-IMMUNE-2026-V2 pass/stop criteria strictly."""
    by_label = {str(r["cytokine_label"]): r for r in track2a_pbmc_rows}
    ifng = by_label.get("IFNG")
    combo = by_label.get("IFNG+IL15")

    ifng_strong = bool(
        ifng
        and float(ifng["ifn_jak_module"]["mean_lfc"]) > 0.10
        and int(ifng["ifn_jak_module"]["n_up_hits"]) >= 4
    )
    combo_strong = bool(
        combo
        and float(combo["ifn_jak_module"]["mean_lfc"]) > 0.10
        and int(combo["ifn_jak_module"]["n_up_hits"]) >= 4
    )
    track2a_passed = bool(
        ifng_strong
        and combo_strong
        and track2a_pbmc_sep.auroc >= 0.85
        and track2a_pbmc_sep.mannwhitney_p < 0.05
    )

    cyto_pass = bool(
        track2b_sep_skin_cyto.auroc >= 0.75
        and track2b_sep_skin_cyto.mannwhitney_p < 0.05
        and track2b_sep_all_cyto.auroc >= 0.75
        and track2b_sep_all_cyto.mannwhitney_p < 0.05
    )
    trm_pass = bool(
        track2b_sep_skin_trm.auroc >= 0.75
        and track2b_sep_skin_trm.mannwhitney_p < 0.05
        and track2b_sep_all_trm.auroc >= 0.75
        and track2b_sep_all_trm.mannwhitney_p < 0.05
    )
    track2b_passed = bool(cyto_pass or trm_pass)

    if track2a_passed and track2b_passed:
        verdict = "PASS"
        recommendation = (
            "Both in-distribution immune modalities passed: PBMC cytokine stimulation (parse) "
            "and T-cell CRISPRi target validation (jurkat). Publish the validated cytokine & "
            "20-gene immune target prioritization atlas to the static Space (below in vitro)."
        )
    elif track2a_passed:
        verdict = "PARTIAL_PASS_CYTOKINES_ONLY"
        recommendation = (
            "Track 2A (parse PBMC cytokines) passed; Track 2B (jurkat CRISPRi) failed the "
            "locked positive-vs-negative target gate. Publish only the PBMC cytokine perturbation "
            "atlas and withhold exploratory CRISPR target rankings."
        )
    elif track2b_passed:
        verdict = "PARTIAL_PASS_CRISPR_ONLY"
        recommendation = (
            "Track 2B (jurkat T-cell CRISPRi) passed; Track 2A (parse PBMC cytokines) failed. "
            "Publish only the validated T-cell genetic target screen and archive Track 2A."
        )
    else:
        verdict = "FAIL"
        recommendation = (
            "Neither in-distribution immune track met its pre-registered bar. Enforce stop rule, "
            "archive openly under Methods & data, and exclude from discovery rankings."
        )

    return {
        "verdict": verdict,
        "track2a_passed": track2a_passed,
        "track2a_ifng_strong": ifng_strong,
        "track2a_combo_strong": combo_strong,
        "track2b_passed": track2b_passed,
        "track2b_cyto_pass": cyto_pass,
        "track2b_trm_pass": trm_pass,
        "recommendation": recommendation,
    }


def run_immune_gate_benchmark(
    *,
    runner: CellGemmaRunner | None = None,
    max_new_tokens: int = 512,
    batch_size: int = 2,
    seed: int = 42,
    temperature: float = 0.7,
    out_json: Path = DEFAULT_IMMUNE_JSON,
    out_md: Path = DEFAULT_IMMUNE_MD,
    force_rerun: bool = False,
) -> dict[str, Any]:
    """Execute PREREG-CELLGEMMA-IMMUNE-2026-V2 (Track 2A parse cytokines + Track 2B jurkat CRISPRi)."""
    cg = runner or CellGemmaRunner()
    baselines = load_all_vitiligo_baselines()

    hc_all = baselines["gse231794_hc_pbmc_all"]
    pv_all = baselines["gse231794_pv_pbmc_all"]
    hc_cd8 = baselines["gse231794_hc_pbmc_cd8"]
    pv_cd8 = baselines["gse231794_pv_pbmc_cd8"]

    obs_lfc_all = compute_pseudobulk_log2fc(pv_all, hc_all)
    obs_lfc_cd8 = compute_pseudobulk_log2fc(pv_cd8, hc_cd8)

    # --- Track 2A: Parse PBMC Cytokine Stimulations on Healthy Human Donors ---
    cyt_specs = [(label, genes) for label, genes, _grp in TRACK2A_CYTOKINES]
    track2a_rows: list[dict[str, Any]] = []
    track2a_separations: dict[str, GroupSeparationMetrics] = {}

    for base, obs_lfc in ((hc_all, obs_lfc_all), (hc_cd8, obs_lfc_cd8)):
        logger.info(
            "[Track 2A] Running %d cytokine perturbations on %s...",
            len(cyt_specs),
            base.baseline_id,
        )
        batch_res = cg.predict_cytokines_batch(
            baseline=base,
            cytokine_specs=cyt_specs,
            dataset="parse",
            seed=seed,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            batch_size=batch_size,
            force_rerun=force_rerun,
        )
        drv_ifn: list[float] = []
        ctl_ifn: list[float] = []
        drv_trm: list[float] = []
        ctl_trm: list[float] = []

        for (label, genes_list, group), res in zip(TRACK2A_CYTOKINES, batch_res, strict=True):
            scored = score_immune_prediction(res)
            scored["cytokine_label"] = label
            scored["cytokine_genes"] = genes_list
            scored["control_group"] = group
            scored["pv_vs_hc_concordance"] = evaluate_disease_concordance(
                result=res,
                observed_pv_vs_hc_lfc=obs_lfc,
            )
            track2a_rows.append(scored)

            if group == "th1_vitiligo_driver":
                drv_ifn.append(float(scored["ifn_jak_module"]["mean_lfc"]))
                drv_trm.append(float(scored["trm_index"]["delta_trm_score"]))
            elif group == "th2_reg_control":
                ctl_ifn.append(float(scored["ifn_jak_module"]["mean_lfc"]))
                ctl_trm.append(float(scored["trm_index"]["delta_trm_score"]))

        track2a_separations[f"{base.baseline_id}__ifn_jak_induction"] = evaluate_group_separation(
            metric_name=f"{base.baseline_id}: IFN-gamma/JAK induction (Th1 drivers vs Th2/reg)",
            pos_scores=drv_ifn,
            neg_scores=ctl_ifn,
            lower_is_better=False,  # Higher = stronger induction
        )
        track2a_separations[f"{base.baseline_id}__delta_trm_induction"] = evaluate_group_separation(
            metric_name=f"{base.baseline_id}: Sealed delta S_TRM induction (Th1 drivers vs Th2/reg)",
            pos_scores=drv_trm,
            neg_scores=ctl_trm,
            lower_is_better=False,
        )

    # --- Track 2B: Jurkat T-Cell CRISPRi Knockdown Gate & Target Screen ---
    all_kd_specs: list[tuple[str, str]] = (
        [(g, "positive_immune_target") for g in TRACK2B_POS_TARGETS]
        + [(g, "negative_skin_only") for g in TRACK2B_NEG_SKIN]
        + [(g, "negative_expressed_tcell") for g in TRACK2B_NEG_EXPRESSED_T]
        + [(g, "exploratory_vitiligo_target") for g in TRACK2B_EXPLORATORY]
    )
    logger.info(
        "[Track 2B] Running %d CRISPR knockdowns (`jurkat`) on %s...",
        len(all_kd_specs),
        pv_cd8.baseline_id,
    )
    kd_res_list = cg.predict_crispr_batch(
        baseline=pv_cd8,
        genes_to_kd=[g for g, _grp in all_kd_specs],
        dataset="jurkat",
        seed=seed,
        temperature=temperature,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        force_rerun=force_rerun,
    )

    track2b_rows: list[dict[str, Any]] = []
    pos_cyto: list[float] = []
    skin_cyto: list[float] = []
    expr_cyto: list[float] = []
    pos_trm: list[float] = []
    skin_trm: list[float] = []
    expr_trm: list[float] = []

    for (gene, group), res in zip(all_kd_specs, kd_res_list, strict=True):
        scored = score_immune_prediction(res)
        scored["target_gene"] = gene
        scored["control_group"] = group
        scored["baseline_pv_cd8_counts"] = round(float(pv_cd8.raw_counts.get(gene, 0.0)), 1)
        track2b_rows.append(scored)

        cyto_val = float(scored["trm_cytotoxic_module"]["mean_lfc"])
        trm_val = float(scored["trm_index"]["delta_trm_score"])
        if group == "positive_immune_target":
            pos_cyto.append(cyto_val)
            pos_trm.append(trm_val)
        elif group == "negative_skin_only":
            skin_cyto.append(cyto_val)
            skin_trm.append(trm_val)
        elif group == "negative_expressed_tcell":
            expr_cyto.append(cyto_val)
            expr_trm.append(trm_val)

    sep_skin_cyto = evaluate_group_separation(
        metric_name="PV CD8+ CRISPRi: TRM_CYTOTOXIC LFC (8 pos vs 6 skin-only neg)",
        pos_scores=pos_cyto,
        neg_scores=skin_cyto,
        lower_is_better=True,
    )
    sep_all_cyto = evaluate_group_separation(
        metric_name="PV CD8+ CRISPRi: TRM_CYTOTOXIC LFC (8 pos vs 10 combined neg)",
        pos_scores=pos_cyto,
        neg_scores=[*skin_cyto, *expr_cyto],
        lower_is_better=True,
    )
    sep_expr_cyto = evaluate_group_separation(
        metric_name="PV CD8+ CRISPRi: TRM_CYTOTOXIC LFC (8 pos vs 4 expressed T-cell neg)",
        pos_scores=pos_cyto,
        neg_scores=expr_cyto,
        lower_is_better=True,
    )
    sep_skin_trm = evaluate_group_separation(
        metric_name="PV CD8+ CRISPRi: Sealed delta S_TRM (8 pos vs 6 skin-only neg)",
        pos_scores=pos_trm,
        neg_scores=skin_trm,
        lower_is_better=True,
    )
    sep_all_trm = evaluate_group_separation(
        metric_name="PV CD8+ CRISPRi: Sealed delta S_TRM (8 pos vs 10 combined neg)",
        pos_scores=pos_trm,
        neg_scores=[*skin_trm, *expr_trm],
        lower_is_better=True,
    )

    track2b_separations = {
        "cyto_vs_skin_neg": sep_skin_cyto,
        "cyto_vs_all_neg": sep_all_cyto,
        "cyto_vs_expressed_t_neg": sep_expr_cyto,
        "trm_vs_skin_neg": sep_skin_trm,
        "trm_vs_all_neg": sep_all_trm,
    }

    pbmc_all_rows = [r for r in track2a_rows if r["baseline_id"] == "gse231794_hc_pbmc_all"]
    decision = decide_immune_gate_verdict(
        track2a_pbmc_rows=pbmc_all_rows,
        track2a_pbmc_sep=track2a_separations["gse231794_hc_pbmc_all__ifn_jak_induction"],
        track2b_sep_skin_cyto=sep_skin_cyto,
        track2b_sep_all_cyto=sep_all_cyto,
        track2b_sep_skin_trm=sep_skin_trm,
        track2b_sep_all_trm=sep_all_trm,
    )

    # Sort Track 2B targets by TRM_CYTOTOXIC_MODULE suppression (most negative first)
    ranked_targets = sorted(
        [
            r
            for r in track2b_rows
            if r["control_group"] in ("positive_immune_target", "exploratory_vitiligo_target")
        ],
        key=lambda r: float(r["trm_cytotoxic_module"]["mean_lfc"]),
    )
    for rank, row in enumerate(ranked_targets, 1):
        row["suppression_rank"] = rank

    payload: dict[str, Any] = {
        "document_id": "PREREG-CELLGEMMA-IMMUNE-2026-V2",
        "generated_at": datetime.now(UTC).isoformat(),
        "model_id": cg.model_id,
        "causal_ladder_tier": "in_silico_perturbation_below_in_vitro",
        "inference_config": {
            "seed": seed,
            "temperature": temperature,
            "max_new_tokens": max_new_tokens,
            "batch_size": batch_size,
            "cytokine_decoder": "parse",
            "crispr_decoder": "jurkat",
        },
        "decision": decision,
        "baselines": [
            {
                "baseline_id": b.baseline_id,
                "title": b.title,
                "source_gse": b.source_gse,
                "n_cells_or_samples": b.n_cells_or_samples,
                "n_donors": b.n_donors,
                "n_expressed_genes": len(b.raw_counts),
            }
            for b in (hc_all, pv_all, hc_cd8, pv_cd8)
        ],
        "track2a_separations": {k: asdict(v) for k, v in track2a_separations.items()},
        "track2a_cytokines": track2a_rows,
        "track2b_separations": {k: asdict(v) for k, v in track2b_separations.items()},
        "track2b_knockdowns": track2b_rows,
        "track2b_ranked_targets": ranked_targets if decision["track2b_passed"] else [],
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    out_md.write_text(render_immune_gate_markdown(payload), encoding="utf-8")
    logger.info(
        "Immune Gate verdict: %s | Wrote %s and %s",
        decision["verdict"],
        out_json,
        out_md,
    )
    return payload


def render_immune_gate_markdown(payload: dict[str, Any]) -> str:
    """Render auditable Markdown report for PREREG-CELLGEMMA-IMMUNE-2026-V2."""
    dec = payload["decision"]
    lines = [
        "# CellGemma Gate 2 — In-Distribution Immune Modalities Report",
        "",
        f"**Pre-Registration ID:** `{payload['document_id']}`  ",
        f"**Model:** `{payload['model_id']}` (`parse` PBMC cytokines & `jurkat` T-cell CRISPRi)  ",
        f"**Generated:** `{payload['generated_at']}`  ",
        f"**Verdict:** **`{dec['verdict']}`**",
        "",
        f"> {dec['recommendation']}",
        "",
        "---",
        "",
        "## 1. Track 2A — PBMC Cytokine Perturbations (`decoders/parse/` on `GSE231794` HC)",
        "",
        "| Context & Metric | Th1 Drivers Mean (n=4) | Th2/Reg Mean (n=3) | AUROC | Mann-Whitney p |",
        "|---|---:|---:|---:|---:|",
    ]
    for sep in payload["track2a_separations"].values():
        lines.append(
            f"| {sep['metric_name']} | `{sep['pos_mean']:+.5f}` | `{sep['neg_mean']:+.5f}` | "
            f"**`{sep['auroc']:.3f}`** | {sep['mannwhitney_p']:.4g} |"
        )

    lines.extend(
        [
            "",
            "| Baseline | Cytokine | Group | IFN-gamma/JAK LFC | IFN Up Hits | TRM Cyto LFC | Delta S_TRM | PV-vs-HC r (sign acc) |",
            "|---|---|---|---:|---:|---:|---:|---|",
        ]
    )
    for row in payload["track2a_cytokines"]:
        conc = row["pv_vs_hc_concordance"]
        lines.append(
            f"| `{row['baseline_id']}` | **{row['cytokine_label']}** | `{row['control_group']}` | "
            f"`{row['ifn_jak_module']['mean_lfc']:+.4f}` | {row['ifn_jak_module']['n_up_hits']} | "
            f"`{row['trm_cytotoxic_module']['mean_lfc']:+.4f}` | `{row['trm_index']['delta_trm_score']:+.5f}` | "
            f"`r={conc['pearson_cellgemma']:+.3f}` ({conc['residual_sign_accuracy'] * 100:.0f}%, {conc['n_residual_concordant']}/{conc['n_residual_overlap']}) |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 2. Track 2B — T-Cell CRISPRi Target Validation (`decoders/jurkat/` on `GSE231794` PV CD8+)",
            "",
            "| Separation Metric | Positive Targets Mean (n=8) | Negative Controls Mean | AUROC | Mann-Whitney p |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    for sep in payload["track2b_separations"].values():
        lines.append(
            f"| {sep['metric_name']} | `{sep['pos_mean']:+.5f}` | `{sep['neg_mean']:+.5f}` | "
            f"**`{sep['auroc']:.3f}`** | {sep['mannwhitney_p']:.4g} |"
        )

    lines.extend(
        [
            "",
            "| Gene | Group | PV CD8 Counts | n_up / n_down | TRM Cyto LFC | Delta S_TRM | IFN-gamma/JAK LFC | Key Cytotoxic/TRM Hits |",
            "|---|---|---:|---:|---:|---:|---:|---|",
        ]
    )
    sorted_kds = sorted(
        payload["track2b_knockdowns"],
        key=lambda r: float(r["trm_cytotoxic_module"]["mean_lfc"]),
    )
    for row in sorted_kds:
        hits = ", ".join(row["trm_cytotoxic_module"]["hit_genes"][:5]) or "—"
        lines.append(
            f"| **{row['target_gene']}** | `{row['control_group']}` | {row['baseline_pv_cd8_counts']:.0f} | "
            f"{row['n_up']} / {row['n_down']} | `{row['trm_cytotoxic_module']['mean_lfc']:+.4f}` | "
            f"`{row['trm_index']['delta_trm_score']:+.5f}` | `{row['ifn_jak_module']['mean_lfc']:+.4f}` | {hits} |"
        )

    lines.append("")
    lines.append(
        "*In-silico perturbation model benchmark (below `perturbation_in_vitro` on the causal ladder). Research use only.*"
    )
    return "\n".join(lines) + "\n"
