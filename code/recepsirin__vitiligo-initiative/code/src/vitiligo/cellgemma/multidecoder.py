"""Pre-registered Gate 3: Multi-Decoder Small-Molecule, Dong Combinatorial & TISCH Clinical Benchmark.

Implements `PREREG-CELLGEMMA-MULTIDECODER-2026-V5`
(`docs/cellgemma-multidecoder-preregistration.md`):
- Track 3A: Complete all-4 small-molecule decoder benchmark (`tahoe`, `l1000`, `emeraldbay`,
  `sciplex`) against primary pigmented human skin (`GSE272551`, `MEL-300-B`).
- Track 3B: Combinatorial PBMC cytokine decoder (`decoders/dong/`) Gate 2A calibration +
  5-seed combinatorial storm rescue & triple-storm stability audit vs. `decoders/parse/`.
- Track 3C: Clinical checkpoint-induced vitiligo mirror test (`decoders/tisch/`) on
  primary human CD8+ T cells (`gse231794_hc_pbmc_cd8`).
"""

from __future__ import annotations

import json
from dataclasses import asdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from vitiligo.cellgemma.baselines import (
    compute_pseudobulk_log2fc,
    load_all_vitiligo_baselines,
    load_gse272551_ground_truth,
)
from vitiligo.cellgemma.benchmark import (
    GSE272551Eval,
    evaluate_group_separation,
    evaluate_gse272551_prediction,
    load_smiles_lookup,
    score_vitiligo_prediction,
)
from vitiligo.cellgemma.engine import CellGemmaRunner
from vitiligo.cellgemma.immune_benchmark import (
    TRACK2A_CYTOKINES,
    evaluate_disease_concordance,
    score_immune_prediction,
)
from vitiligo.cellgemma.robustness import (
    ROBUSTNESS_SEEDS,
    TRACKED_EFFECTOR_GENES,
    compare_two_arms,
    summarize_samples,
)
from vitiligo.logging import get_logger

logger = get_logger(__name__)

DEFAULT_MULTIDECODER_JSON = Path("exports/cellgemma_multidecoder_benchmark.json")
DEFAULT_MULTIDECODER_MD = Path("exports/cellgemma-multidecoder-report.md")

SMALL_MOLECULE_DECODERS: tuple[str, ...] = ("tahoe", "l1000", "emeraldbay", "sciplex")
TRACK3A_SPECS: tuple[tuple[str, str], ...] = (
    ("crisaborole", "crisaborole"),
    ("PF-07038124", "PF-07038124"),
    ("haloperidol", "crisaborole"),
)

# Locked 7 combinatorial arms for Track 3B-2 (`decoders/dong/`)
DONG_ROBUSTNESS_ARMS: tuple[tuple[str, tuple[str, ...], str], ...] = (
    ("IFNG+IL15", ("IFNG", "IL15"), "storm_baseline"),
    ("IFNG+IL15+IL1RN", ("IFNG", "IL15", "IL1RN"), "single_rescuer_il1ra"),
    ("IFNG+IL15+IL10", ("IFNG", "IL15", "IL10"), "single_rescuer_il10"),
    ("IFNG+IL15+IL4", ("IFNG", "IL15", "IL4"), "single_rescuer_il4"),
    ("IFNG+IL15+IL1B", ("IFNG", "IL15", "IL1B"), "triple_storm_il1b"),
    ("IFNG+IL15+IL1B+IL1RN", ("IFNG", "IL15", "IL1B", "IL1RN"), "triple_storm_rescue_il1ra"),
    ("IFNG+IL15+IL7", ("IFNG", "IL15", "IL7"), "specificity_control_il7"),
)

# Reference Parse V4 SDs from PREREG-CELLGEMMA-ROBUSTNESS-2026-V4 for H-D1 variance check
PARSE_V4_REF_SD: dict[str, float] = {
    "IFNG+IL15": 0.0777,
    "IFNG+IL15+IL1RN": 0.1833,
    "IFNG+IL15+IL1B+IL1RN": 0.3756,
}

# Locked Track 3C clinical treatments (`decoders/tisch/`)
TISCH_CLINICAL_TREATMENTS: tuple[tuple[str, str], ...] = (
    ("Anti-PD-1", "checkpoint_vitiligo_inducer"),
    ("Anti-PD-1 + Anti-CTLA-4", "checkpoint_vitiligo_inducer"),
    ("Chemotherapy", "non_checkpoint_comparator"),
    ("Cisplatin", "non_checkpoint_comparator"),
)


def evaluate_small_molecule_decoder(evals: list[GSE272551Eval]) -> dict[str, Any]:
    """Apply locked Track 3A primary-skin transfer criteria to one small-molecule decoder."""
    by_drug = {e.drug_name.lower(): e for e in evals}
    neg = by_drug.get("haloperidol")
    neg_r = neg.pearson_cellgemma if neg is not None else 0.0

    passing_arms: list[str] = []
    for key in ("crisaborole", "pf-07038124"):
        ev = by_drug.get(key)
        if ev is None:
            continue
        ok = (
            ev.pearson_cellgemma >= 0.25
            and ev.pearson_pvalue < 0.01
            and ev.beats_mean_shift
            and (ev.pearson_cellgemma - neg_r) >= 0.10
            and ev.residual_sign_accuracy >= 0.60
            and ev.residual_sign_pvalue < 0.05
        )
        if ok:
            passing_arms.append(key)

    return {
        "passed": bool(passing_arms),
        "verdict": "PASS" if passing_arms else "FAIL",
        "passing_arms": passing_arms,
        "haloperidol_r": round(neg_r, 4),
    }


def evaluate_dong_hypotheses(
    *,
    cal_rows: list[dict[str, Any]],
    cal_auroc: float,
    cal_p: float,
    arm_summaries: dict[str, dict[str, Any]],
    contrasts_vs_storm: dict[str, dict[str, Any]],
    triple_rescue_contrast: dict[str, Any],
) -> dict[str, Any]:
    """Apply locked PREREG-CELLGEMMA-MULTIDECODER-2026-V5 Track 3B criteria (cal + D1-D4)."""
    by_label = {str(r["cytokine_label"]): r for r in cal_rows}
    ifng = by_label.get("IFNG")
    combo = by_label.get("IFNG+IL15")
    cal_pass = bool(
        ifng
        and combo
        and float(ifng["ifn_jak_module"]["mean_lfc"]) > 0.10
        and int(ifng["ifn_jak_module"]["n_up_hits"]) >= 4
        and float(combo["ifn_jak_module"]["mean_lfc"]) > 0.10
        and int(combo["ifn_jak_module"]["n_up_hits"]) >= 4
        and cal_auroc >= 0.85
        and cal_p < 0.05
    )

    # D1: Combinatorial variance reduction vs Parse V4
    sd_il1rn = float(arm_summaries["IFNG+IL15+IL1RN"]["ifn_jak_lfc"]["sd"])
    sd_triple = float(arm_summaries["IFNG+IL15+IL1B+IL1RN"]["ifn_jak_lfc"]["sd"])
    d1_il1rn_lower = sd_il1rn < PARSE_V4_REF_SD["IFNG+IL15+IL1RN"]
    d1_triple_lower = sd_triple < PARSE_V4_REF_SD["IFNG+IL15+IL1B+IL1RN"]
    d1_result = {
        "verdict": (
            "LOWER_VARIANCE_THAN_PARSE"
            if (d1_il1rn_lower and d1_triple_lower)
            else (
                "PARTIAL_VARIANCE_REDUCTION"
                if (d1_il1rn_lower or d1_triple_lower)
                else "NO_VARIANCE_REDUCTION"
            )
        ),
        "dong_il1rn_sd": round(sd_il1rn, 5),
        "parse_il1rn_sd": PARSE_V4_REF_SD["IFNG+IL15+IL1RN"],
        "dong_triple_rescue_sd": round(sd_triple, 5),
        "parse_triple_rescue_sd": PARSE_V4_REF_SD["IFNG+IL15+IL1B+IL1RN"],
    }

    # D2: Replicated combinatorial rescue (IL1RN, IL10, IL4 vs IFNG+IL15)
    d2_results: dict[str, dict[str, Any]] = {}
    for arm_label in ("IFNG+IL15+IL1RN", "IFNG+IL15+IL10", "IFNG+IL15+IL4"):
        c_ifn = contrasts_vs_storm[arm_label]["ifn_jak_lfc"]
        c_trm = contrasts_vs_storm[arm_label]["delta_trm_score"]
        cyto_seeds = int(arm_summaries[arm_label]["cytotoxic_induction_seeds"])
        ifn_pass = bool(c_ifn["delta_mean"] <= -0.15 and c_ifn["welch_p"] < 0.05)
        trm_pass = bool(c_trm["delta_mean"] <= -0.03 and c_trm["welch_p"] < 0.05)
        ok = bool((ifn_pass or trm_pass) and cyto_seeds == 0)
        d2_results[arm_label] = {
            "verdict": "REPLICATED_RESCUE" if ok else "NOT_REPLICATED",
            "replicated": ok,
            "delta_ifn_mean": c_ifn["delta_mean"],
            "pct_ifn_reduction": c_ifn["pct_reduction_vs_ref"],
            "welch_p_ifn": c_ifn["welch_p"],
            "delta_trm_mean": c_trm["delta_mean"],
            "welch_p_trm": c_trm["welch_p"],
            "cytotoxic_induction_seeds": cyto_seeds,
        }

    # D3: Triple-storm rescue (IFNG+IL15+IL1B+IL1RN vs IFNG+IL15+IL1B)
    t_ifn = triple_rescue_contrast["ifn_jak_lfc"]
    t_trm = triple_rescue_contrast["delta_trm_score"]
    t_cyto = int(arm_summaries["IFNG+IL15+IL1B+IL1RN"]["cytotoxic_induction_seeds"])
    d3_pass = bool(
        (
            (t_ifn["delta_mean"] <= -0.15 and t_ifn["welch_p"] < 0.05)
            or (t_trm["delta_mean"] <= -0.03 and t_trm["welch_p"] < 0.05)
        )
        and t_cyto == 0
    )
    d3_result = {
        "verdict": "TRIPLE_STORM_RESCUED" if d3_pass else "TRIPLE_STORM_NOT_RESCUED",
        "passed": d3_pass,
        "delta_ifn_mean": t_ifn["delta_mean"],
        "pct_ifn_reduction": t_ifn["pct_reduction_vs_ref"],
        "welch_p_ifn": t_ifn["welch_p"],
        "delta_trm_mean": t_trm["delta_mean"],
        "welch_p_trm": t_trm["welch_p"],
        "cytotoxic_induction_seeds": t_cyto,
    }

    # D4: Specificity negative control (`IFNG+IL15+IL7`)
    il7_ifn = contrasts_vs_storm["IFNG+IL15+IL7"]["ifn_jak_lfc"]
    dilution = bool(il7_ifn["delta_mean"] <= -0.15 and il7_ifn["welch_p"] < 0.05)
    d4_pass = bool(il7_ifn["delta_mean"] > -0.15)
    d4_result = {
        "verdict": (
            "PROMPT_DILUTION_ARTIFACT_HALT"
            if dilution
            else ("SPECIFIC" if d4_pass else "BORDERLINE_NONSPECIFIC")
        ),
        "passed": d4_pass,
        "delta_ifn_mean": il7_ifn["delta_mean"],
        "welch_p_ifn": il7_ifn["welch_p"],
    }

    return {
        "track3b_calibration_passed": cal_pass,
        "track3b_calibration_verdict": "PASS" if cal_pass else "FAIL",
        "d1_variance_vs_parse": d1_result,
        "d2_combinatorial_rescues": d2_results,
        "d3_triple_storm_rescue": d3_result,
        "d4_specificity_control": d4_result,
    }


def run_multidecoder_benchmark(
    *,
    runner: CellGemmaRunner | None = None,
    seeds: tuple[int, ...] = ROBUSTNESS_SEEDS,
    max_new_tokens: int = 512,
    batch_size: int = 2,
    temperature: float = 0.7,
    out_json: Path = DEFAULT_MULTIDECODER_JSON,
    out_md: Path = DEFAULT_MULTIDECODER_MD,
    force_rerun: bool = False,
) -> dict[str, Any]:
    """Execute PREREG-CELLGEMMA-MULTIDECODER-2026-V5 across Tracks 3A, 3B, and 3C."""
    cg = runner or CellGemmaRunner()
    baselines = load_all_vitiligo_baselines()
    smiles_lookup = load_smiles_lookup()
    gt_272551 = load_gse272551_ground_truth()

    mel_base = baselines["gse272551_mel300b_dmso"]
    hc_all = baselines["gse231794_hc_pbmc_all"]
    hc_cd8 = baselines["gse231794_hc_pbmc_cd8"]
    pv_cd8 = baselines["gse231794_pv_pbmc_cd8"]
    obs_lfc_cd8 = compute_pseudobulk_log2fc(pv_cd8, hc_cd8)

    # =========================================================================
    # Track 3A: All-4 Small-Molecule Decoders on Primary Pigmented Human Skin
    # =========================================================================
    track3a_decoders: dict[str, dict[str, Any]] = {}
    track3a_flat_rows: list[dict[str, Any]] = []
    for dec in SMALL_MOLECULE_DECODERS:
        logger.info("[Track 3A] Running 3 GSE272551 drugs (5.0 uM) under decoder '%s'...", dec)
        batch_res = cg.predict_drugs_batch(
            baseline=mel_base,
            drugs=[(d, smiles_lookup[d.lower()]) for d, _ in TRACK3A_SPECS],
            concentration_um=5.0,
            dataset=dec,
            seed=42,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            batch_size=batch_size,
            force_rerun=force_rerun,
        )
        ev_objs: list[GSE272551Eval] = []
        ev_dicts: list[dict[str, Any]] = []
        for (drug_name, arm_key), res in zip(TRACK3A_SPECS, batch_res, strict=True):
            ev = evaluate_gse272551_prediction(
                drug_name=drug_name,
                ground_truth_arm=arm_key,
                concentration_um=5.0,
                genes=res.genes,
                predicted_lfc=res.predicted_lfc,
                mean_shift_lfc=res.baseline_expr - res.ctrl_expr,
                up_genes=res.up_genes,
                down_genes=res.down_genes,
                ground_truth=gt_272551[arm_key],
            )
            ev_objs.append(ev)
            scored = score_vitiligo_prediction(res)
            row = {"decoder": dec, **asdict(ev), "n_up": scored["n_up"], "n_down": scored["n_down"]}
            ev_dicts.append(row)
            track3a_flat_rows.append(row)
        verdict = evaluate_small_molecule_decoder(ev_objs)
        track3a_decoders[dec] = {
            "decoder": dec,
            "decision": verdict,
            "arms": ev_dicts,
        }

    # =========================================================================
    # Track 3B-1: `decoders/dong/` Gate 2A Head-to-Head Cytokine Calibration
    # =========================================================================
    logger.info("[Track 3B-1] Running 8 Gate-2A cytokines under decoder 'dong'...")
    cal_specs = [(label, genes) for label, genes, _grp in TRACK2A_CYTOKINES]
    cal_results = cg.predict_cytokines_batch(
        baseline=hc_all,
        cytokine_specs=cal_specs,
        dataset="dong",
        seed=42,
        temperature=temperature,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        force_rerun=force_rerun,
    )
    cal_rows: list[dict[str, Any]] = []
    pos_ifn: list[float] = []
    neg_ifn: list[float] = []
    pos_trm: list[float] = []
    neg_trm: list[float] = []
    for (label, genes_list, grp), res in zip(TRACK2A_CYTOKINES, cal_results, strict=True):
        scored = score_immune_prediction(res)
        if grp == "th1_vitiligo_driver":
            pos_ifn.append(float(scored["ifn_jak_module"]["mean_lfc"]))
            pos_trm.append(float(scored["trm_index"]["delta_trm_score"]))
        elif grp == "th2_reg_control":
            neg_ifn.append(float(scored["ifn_jak_module"]["mean_lfc"]))
            neg_trm.append(float(scored["trm_index"]["delta_trm_score"]))
        cal_rows.append(
            {
                "decoder": "dong",
                "baseline_id": hc_all.baseline_id,
                "cytokine_label": label,
                "cytokine_genes": genes_list,
                "control_group": grp,
                **scored,
            }
        )
    cal_sep_ifn = evaluate_group_separation(
        metric_name="dong_hc_pbmc_ifn_jak",
        pos_scores=pos_ifn,
        neg_scores=neg_ifn,
        lower_is_better=False,
    )
    cal_sep_trm = evaluate_group_separation(
        metric_name="dong_hc_pbmc_delta_trm",
        pos_scores=pos_trm,
        neg_scores=neg_trm,
        lower_is_better=False,
    )

    # =========================================================================
    # Track 3B-2: `decoders/dong/` 5-Seed Combinatorial Rescue & Triple Storm
    # =========================================================================
    dong_specs: list[tuple[str, list[str]]] = [
        (label, list(cyts)) for label, cyts, _role in DONG_ROBUSTNESS_ARMS
    ]
    arm_roles = {label: role for label, _c, role in DONG_ROBUSTNESS_ARMS}
    arm_cyts = {label: list(cyts) for label, cyts, _r in DONG_ROBUSTNESS_ARMS}
    per_arm_runs: dict[str, list[dict[str, Any]]] = {
        label: [] for label, _c, _r in DONG_ROBUSTNESS_ARMS
    }

    for seed in seeds:
        logger.info(
            "[Track 3B-2] Running %d dong combinatorial arms on %s (seed=%d)...",
            len(dong_specs),
            hc_all.baseline_id,
            seed,
        )
        batch_res = cg.predict_cytokines_batch(
            baseline=hc_all,
            cytokine_specs=dong_specs,
            dataset="dong",
            seed=seed,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            batch_size=batch_size,
            force_rerun=force_rerun,
        )
        for (label, _c, _r), res in zip(DONG_ROBUSTNESS_ARMS, batch_res, strict=True):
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
                    "tracked_up": [g for g in TRACKED_EFFECTOR_GENES if g in up_set],
                    "tracked_down": [g for g in TRACKED_EFFECTOR_GENES if g in down_set],
                    "top_up": [x["gene"] for x in scored["top_up"][:6]],
                    "top_down": [x["gene"] for x in scored["top_down"][:6]],
                }
            )

    arm_summaries: dict[str, dict[str, Any]] = {}
    for label, _c, _r in DONG_ROBUSTNESS_ARMS:
        runs = per_arm_runs[label]
        gene_freq: dict[str, dict[str, int]] = {
            g: {
                "up_seeds": sum(1 for r in runs if g in r["tracked_up"]),
                "down_seeds": sum(1 for r in runs if g in r["tracked_down"]),
            }
            for g in TRACKED_EFFECTOR_GENES
        }
        arm_summaries[label] = {
            "arm": label,
            "decoder": "dong",
            "cytokines": arm_cyts[label],
            "role": arm_roles[label],
            "n_seeds": len(runs),
            "ifn_jak_lfc": summarize_samples([float(r["ifn_jak_lfc"]) for r in runs]),
            "ifn_up_hits": summarize_samples([float(r["ifn_up_hits"]) for r in runs]),
            "delta_trm_score": summarize_samples([float(r["delta_trm_score"]) for r in runs]),
            "trm_cytotoxic_lfc": summarize_samples([float(r["trm_cytotoxic_lfc"]) for r in runs]),
            "cytotoxic_induction_seeds": sum(1 for r in runs if r["induces_cytotoxins"]),
            "gene_reproducibility": gene_freq,
            "per_seed": runs,
        }

    def _contrast(tr_label: str, rf_label: str) -> dict[str, Any]:
        tr = per_arm_runs[tr_label]
        rf = per_arm_runs[rf_label]
        return {
            "treat_arm": tr_label,
            "ref_arm": rf_label,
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
        }

    contrasts_vs_storm = {
        label: _contrast(label, "IFNG+IL15")
        for label, _c, _r in DONG_ROBUSTNESS_ARMS
        if label != "IFNG+IL15"
    }
    triple_contrast = _contrast("IFNG+IL15+IL1B+IL1RN", "IFNG+IL15+IL1B")
    dong_hyp = evaluate_dong_hypotheses(
        cal_rows=cal_rows,
        cal_auroc=cal_sep_ifn.auroc,
        cal_p=cal_sep_ifn.mannwhitney_p,
        arm_summaries=arm_summaries,
        contrasts_vs_storm=contrasts_vs_storm,
        triple_rescue_contrast=triple_contrast,
    )

    # =========================================================================
    # Track 3C: `decoders/tisch/` Clinical Checkpoint-Induced Vitiligo Mirror
    # =========================================================================
    logger.info("[Track 3C] Running 4 clinical treatments under decoder 'tisch' on HC CD8+...")
    tisch_res = cg.predict_clinical_batch(
        baseline=hc_cd8,
        treatments=[t for t, _g in TISCH_CLINICAL_TREATMENTS],
        dataset="tisch",
        seed=42,
        temperature=temperature,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        force_rerun=force_rerun,
    )
    tisch_rows: list[dict[str, Any]] = []
    for (treat, grp), res in zip(TISCH_CLINICAL_TREATMENTS, tisch_res, strict=True):
        scored = score_immune_prediction(res)
        conc = evaluate_disease_concordance(
            result=res,
            observed_pv_vs_hc_lfc=obs_lfc_cd8,
            min_abs_obs_lfc=0.25,
        )
        tisch_rows.append(
            {
                "decoder": "tisch",
                "baseline_id": hc_cd8.baseline_id,
                "treatment": treat,
                "control_group": grp,
                "ifn_jak_lfc": round(float(scored["ifn_jak_module"]["mean_lfc"]), 5),
                "ifn_up_hits": int(scored["ifn_jak_module"]["n_up_hits"]),
                "ifn_hits": list(scored["ifn_jak_module"]["hit_genes"]),
                "trm_cytotoxic_lfc": round(float(scored["trm_cytotoxic_module"]["mean_lfc"]), 5),
                "trm_cytotoxic_hits": list(scored["trm_cytotoxic_module"]["hit_genes"]),
                "delta_trm_score": round(float(scored["trm_index"]["delta_trm_score"]), 5),
                "pv_cd8_concordance": conc,
                "n_up": int(scored["n_up"]),
                "n_down": int(scored["n_down"]),
                "top_up": [x["gene"] for x in scored["top_up"][:6]],
                "top_down": [x["gene"] for x in scored["top_down"][:6]],
            }
        )

    payload: dict[str, Any] = {
        "document_id": "PREREG-CELLGEMMA-MULTIDECODER-2026-V5",
        "generated_at": datetime.now(UTC).isoformat(),
        "model_id": cg.model_id,
        "seeds": list(seeds),
        "temperature": temperature,
        "max_new_tokens": max_new_tokens,
        "causal_ladder_tier": "in_silico_perturbation_below_in_vitro_multidecoder_benchmark",
        "track3a_small_molecules": {
            "decoders": track3a_decoders,
            "rows": track3a_flat_rows,
            "passing_decoders": [
                d for d, obj in track3a_decoders.items() if obj["decision"]["passed"]
            ],
        },
        "track3b_dong_cytokines": {
            "calibration_rows": cal_rows,
            "calibration_sep_ifn": asdict(cal_sep_ifn),
            "calibration_sep_trm": asdict(cal_sep_trm),
            "arms": [arm_summaries[label] for label, _c, _r in DONG_ROBUSTNESS_ARMS],
            "contrasts_vs_storm": contrasts_vs_storm,
            "triple_storm_rescue_contrast": triple_contrast,
            "hypotheses": dong_hyp,
        },
        "track3c_tisch_clinical": {
            "baseline_id": hc_cd8.baseline_id,
            "rows": tisch_rows,
        },
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    out_md.write_text(render_multidecoder_markdown(payload), encoding="utf-8")
    logger.info(
        "[Gate 3 Multi-Decoder] Complete. Small-mol pass=%s | dong cal=%s (AUROC=%.3f) | D1=%s | D3=%s | D4=%s",
        payload["track3a_small_molecules"]["passing_decoders"] or "none",
        dong_hyp["track3b_calibration_verdict"],
        cal_sep_ifn.auroc,
        dong_hyp["d1_variance_vs_parse"]["verdict"],
        dong_hyp["d3_triple_storm_rescue"]["verdict"],
        dong_hyp["d4_specificity_control"]["verdict"],
    )
    return payload


def render_multidecoder_markdown(payload: dict[str, Any]) -> str:
    """Render auditable Markdown report for PREREG-CELLGEMMA-MULTIDECODER-2026-V5."""
    t3a = payload["track3a_small_molecules"]
    t3b = payload["track3b_dong_cytokines"]
    t3c = payload["track3c_tisch_clinical"]
    dh = t3b["hypotheses"]

    lines = [
        "# CellGemma Multi-Decoder Benchmark: Small Molecules (4 Decoders), Dong Combinatorial PBMCs & TISCH Clinical Mirror",
        "",
        f"**Pre-Registration ID:** `{payload['document_id']}`  ",
        f"**Model:** `{payload['model_id']}` | **Generated:** `{payload['generated_at']}`",
        "",
        "## 1. Track 3A — All-4 Small-Molecule Decoders on Primary Pigmented Human Skin (`GSE272551`, `MEL-300-B`)",
        "",
        f"**Passing small-molecule decoders:** `{', '.join(t3a['passing_decoders']) or 'NONE (0/4 passed)'}`",
        "",
        "| Decoder | Verdict | Drug (5 uM) | Overlap DEGs | Pearson r (p) | Mean-Shift r | Residual Sign Acc (p) | Beats Mean? |",
        "|---|---|---|---:|---:|---:|---:|---|",
    ]
    for dec in SMALL_MOLECULE_DECODERS:
        obj = t3a["decoders"][dec]
        v = obj["decision"]["verdict"]
        for a in obj["arms"]:
            lines.append(
                f"| `{dec}` | **{v}** | `{a['drug_name']}` | {a['n_overlap_degs']} | "
                f"`{a['pearson_cellgemma']:+.4f}` (`p={a['pearson_pvalue']:.3g}`) | "
                f"`{a['pearson_mean_shift']:+.4f}` | "
                f"`{a['residual_sign_accuracy'] * 100:.1f}%` ({a['n_residual_concordant']}/{a['n_residual_overlap']}, `p={a['residual_sign_pvalue']:.3g}`) | "
                f"{'yes' if a['beats_mean_shift'] else 'no'} |"
            )

    sep_ifn = t3b["calibration_sep_ifn"]
    sep_trm = t3b["calibration_sep_trm"]
    lines.extend(
        [
            "",
            "---",
            "",
            "## 2. Track 3B — `decoders/dong/` PBMC Calibration & 5-Seed Combinatorial Audit",
            "",
            f"- **Gate 2A Calibration (`dong`):** **`{dh['track3b_calibration_verdict']}`** "
            f"(IFN/JAK AUROC `{sep_ifn['auroc']:.3f}`, MW `p = {sep_ifn['mannwhitney_p']:.4g}`; "
            f"Delta S_TRM AUROC `{sep_trm['auroc']:.3f}`, MW `p = {sep_trm['mannwhitney_p']:.4g}`)",
            f"- **D1 (Variance vs Parse V4):** `{dh['d1_variance_vs_parse']['verdict']}` "
            f"(`IL1RN` SD `{dh['d1_variance_vs_parse']['dong_il1rn_sd']:.4f}` vs parse `{dh['d1_variance_vs_parse']['parse_il1rn_sd']:.4f}`; "
            f"triple rescue SD `{dh['d1_variance_vs_parse']['dong_triple_rescue_sd']:.4f}` vs parse `{dh['d1_variance_vs_parse']['parse_triple_rescue_sd']:.4f}`)",
            "- **D2 (`IL1RN` / `IL10` / `IL4` rescues):** "
            + " | ".join(
                f"`{k}`: `{v['verdict']}` (`Delta={v['delta_ifn_mean']:+.4f}`, `p={v['welch_p_ifn']:.4g}`)"
                for k, v in dh["d2_combinatorial_rescues"].items()
            ),
            f"- **D3 (Triple-storm `IL1B+IL1RN` vs `IL1B`):** `{dh['d3_triple_storm_rescue']['verdict']}` "
            f"(`Delta IFN = {dh['d3_triple_storm_rescue']['delta_ifn_mean']:+.4f}`, `p = {dh['d3_triple_storm_rescue']['welch_p_ifn']:.4g}`)",
            f"- **D4 (Specificity control `IL7`):** `{dh['d4_specificity_control']['verdict']}` "
            f"(`Delta IFN = {dh['d4_specificity_control']['delta_ifn_mean']:+.4f}`, `p = {dh['d4_specificity_control']['welch_p_ifn']:.4g}`)",
            "",
            "| Arm (`dong`, N=5 seeds) | IFN/JAK Mean +/- SD | 95% CI | Delta vs Storm (Welch p) | Delta S_TRM Mean +/- SD | CXCL9 / IDO1 Seeds | +GZMB/+PRF1 |",
            "|---|---:|---|---:|---:|---:|---:|",
        ]
    )
    contrasts = t3b["contrasts_vs_storm"]
    for a in t3b["arms"]:
        ifn = a["ifn_jak_lfc"]
        trm = a["delta_trm_score"]
        c = contrasts.get(a["arm"])
        d_txt = (
            f"`{c['ifn_jak_lfc']['delta_mean']:+.4f}` (`p={c['ifn_jak_lfc']['welch_p']:.3g}`)"
            if c
            else "baseline"
        )
        cx9 = a["gene_reproducibility"]["CXCL9"]["up_seeds"]
        ido = a["gene_reproducibility"]["IDO1"]["up_seeds"]
        lines.append(
            f"| **{a['arm']}** | `{ifn['mean']:+.4f} +/- {ifn['sd']:.4f}` | "
            f"`[{ifn['ci95_low']:+.3f}, {ifn['ci95_high']:+.3f}]` | {d_txt} | "
            f"`{trm['mean']:+.5f} +/- {trm['sd']:.5f}` | {cx9}/5, {ido}/5 | {a['cytotoxic_induction_seeds']}/5 |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 3. Track 3C — `decoders/tisch/` Clinical Checkpoint-Induced Vitiligo Mirror (`gse231794_hc_pbmc_cd8`)",
            "",
            "| Clinical Treatment | Group | IFN/JAK LFC | IFN Up Hits | TRM Cyto LFC | Delta S_TRM | PV CD8+ Pearson r | Top Up Genes |",
            "|---|---|---:|---:|---:|---:|---:|---|",
        ]
    )
    for r in t3c["rows"]:
        lines.append(
            f"| **{r['treatment']}** | `{r['control_group']}` | `{r['ifn_jak_lfc']:+.4f}` | "
            f"{r['ifn_up_hits']}/16 | `{r['trm_cytotoxic_lfc']:+.4f}` | `{r['delta_trm_score']:+.5f}` | "
            f"`{r['pv_cd8_concordance']['pearson_cellgemma']:+.4f}` | {', '.join(r['top_up'][:5])} |"
        )

    lines.append("")
    lines.append(
        "*Pre-registered multi-decoder in-silico audit (below `perturbation_in_vitro` on the causal ladder).*"
    )
    return "\n".join(lines) + "\n"
