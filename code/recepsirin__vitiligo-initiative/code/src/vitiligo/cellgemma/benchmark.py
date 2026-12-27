"""Pre-registered Gate 1 CellGemma benchmark and Gate 2 vitiligo virtual screen.

Implements PREREG-CELLGEMMA-GATE1-2026-V1 (`docs/cellgemma-gate1-preregistration.md`):
- Track 1C: Official Panobinostat Tahoe sanity check + CRISPR knockdown of triad targets.
- Track 1A: Held-out human 3D skin + melanocyte ground-truth perturbation (`GSE272551`,
  Crisaborole and PF-07038124 vs. DMSO) compared against `mean_delta_global` baseline.
- Track 1B: Active vitiligo immune drugs (JAKi / calcineurin / PDE4i) vs. KG-hub suspects
  across human vitiligo single-cell states (`GSE203262` lesional T cells & keratinocytes,
  `GSE231794` progressive NSV PBMC CD8+ T cells).
- Gate 2: Batch virtual screening of Stage-2 reranked candidates + reverse-screen suspects.
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import binomtest, mannwhitneyu, pearsonr, spearmanr

from vitiligo.cellgemma.baselines import (
    BaselineProfile,
    GroundTruthDEG,
    load_all_vitiligo_baselines,
    load_gse272551_ground_truth,
)
from vitiligo.cellgemma.engine import CellGemmaRunner, PerturbationResult
from vitiligo.logging import get_logger
from vitiligo.models.trm_score import (
    CIRCULATING_EGRESS_GENES,
    HOUSEKEEPING_GENES,
    TRM_CORE_GENES,
    compute_trm_score,
)

logger = get_logger(__name__)

DEFAULT_SMILES_CACHE = Path("data/cache/gnn/drug_smiles.json")
DEFAULT_RERANK_JSON = Path("exports/gnn_reranked_candidates.json")
DEFAULT_REVERSE_JSON = Path("exports/reverse_target_screening.json")
DEFAULT_GATE1_JSON = Path("exports/cellgemma_gate1_benchmark.json")
DEFAULT_GATE1_MD = Path("exports/cellgemma-gate1-report.md")
DEFAULT_SCREEN_JSON = Path("exports/cellgemma_perturbation_screen.json")
DEFAULT_SCREEN_MD = Path("exports/cellgemma-screen-report.md")

# Pre-registered PubChem SMILES for PF-07038124 (CID 148293990, GSE272551 pan-PDE4i)
PF_07038124_SMILES = "B1(C[C@@H](CO1)C2=CN=CC(=C2)C3=CC(=C(C=C3)OC)OCCC)O"

# Pre-registered biological readout modules (PREREG-CELLGEMMA-GATE1-2026-V1)
IFN_JAK_MODULE: tuple[str, ...] = (
    "CXCL9",
    "CXCL10",
    "CXCL11",
    "STAT1",
    "IRF1",
    "GBP1",
    "GBP2",
    "ISG15",
    "MX1",
    "OAS1",
    "B2M",
    "HLA-A",
    "HLA-B",
    "HLA-C",
    "SOCS1",
    "IDO1",
)

REGEN_MODULE: tuple[str, ...] = (
    "MITF",
    "TYR",
    "TYRP1",
    "DCT",
    "PMEL",
    "MLANA",
    "KIT",
    "EDNRB",
    "CTNNB1",
)

BARRIER_PDE4_GENES: tuple[str, ...] = ("PDE4B", "PDE4A", "PDE4D")
CAMP_EFFECTOR_GENES: tuple[str, ...] = ("NR4A1", "NR4A2", "DUSP1", "CREB1")

# Locked Track 1B drug control panel
LOCKED_JAKI_ACTIVES: tuple[str, ...] = (
    "ruxolitinib",
    "baricitinib",
    "tofacitinib",
    "ritlecitinib",
    "upadacitinib",
    "povorcitinib",
)
LOCKED_OTHER_ACTIVES: tuple[str, ...] = (
    "tacrolimus",
    "roflumilast",
    "apremilast",
    "crisaborole",
)
LOCKED_KG_HUB_SUSPECTS: tuple[str, ...] = (
    "lorlatinib",
    "fulvestrant",
    "cobicistat",
    "haloperidol",
)
LOCKED_CRISPR_TARGETS: tuple[str, ...] = ("JAK1", "STAT1", "IL2RB", "PDE4B")


@dataclass(frozen=True)
class ModuleScore:
    """Quantitative perturbation shift across a pre-registered gene module."""

    mean_lfc: float
    mean_residual: float
    rank_score: float
    n_present: int
    n_up_hits: int
    n_down_hits: int
    hit_genes: list[str]


@dataclass(frozen=True)
class GSE272551Eval:
    """Comparison of CellGemma vs. mean-shift baseline against real GSE272551 DESeq2 DEGs."""

    drug_name: str
    ground_truth_arm: str
    concentration_um: float
    n_overlap_degs: int
    pearson_cellgemma: float
    pearson_pvalue: float
    pearson_mean_shift: float
    spearman_cellgemma: float
    n_residual_overlap: int
    n_residual_concordant: int
    residual_sign_accuracy: float
    residual_sign_pvalue: float
    beats_mean_shift: bool


@dataclass(frozen=True)
class GroupSeparationMetrics:
    """Non-parametric separation between positive actives and negative KG-hub controls."""

    metric_name: str
    n_pos: int
    n_neg: int
    pos_mean: float
    neg_mean: float
    auroc: float
    mannwhitney_u: float
    mannwhitney_p: float
    lower_is_better: bool


def score_module(
    *,
    genes: list[str],
    predicted_lfc: np.ndarray,
    residual_vec: np.ndarray,
    up_genes: list[str],
    down_genes: list[str],
    module_genes: tuple[str, ...],
) -> ModuleScore:
    """Compute Stage-2 mean LFC/residual and Stage-1 signed rank score over `module_genes`."""
    g2i = {g.upper(): i for i, g in enumerate(genes)}
    up_rank = {g: i for i, g in enumerate(up_genes)}
    down_rank = {g: i for i, g in enumerate(down_genes)}
    n_up = max(1, len(up_genes))
    n_down = max(1, len(down_genes))

    lfcs: list[float] = []
    residuals: list[float] = []
    rank_contribs: list[float] = []
    hits: list[str] = []
    up_hits = 0
    down_hits = 0

    for gene in module_genes:
        sym = gene.upper()
        if sym in g2i:
            idx = g2i[sym]
            lfcs.append(float(predicted_lfc[idx]))
            residuals.append(float(residual_vec[idx]))
        if sym in up_rank:
            up_hits += 1
            weight = 1.0 - (up_rank[sym] / n_up)
            rank_contribs.append(weight)
            hits.append(f"+{sym}")
        elif sym in down_rank:
            down_hits += 1
            weight = 1.0 - (down_rank[sym] / n_down)
            rank_contribs.append(-weight)
            hits.append(f"-{sym}")
        else:
            rank_contribs.append(0.0)

    return ModuleScore(
        mean_lfc=float(np.mean(lfcs)) if lfcs else 0.0,
        mean_residual=float(np.mean(residuals)) if residuals else 0.0,
        rank_score=float(np.mean(rank_contribs)) if rank_contribs else 0.0,
        n_present=len(lfcs),
        n_up_hits=up_hits,
        n_down_hits=down_hits,
        hit_genes=hits,
    )


def compute_predicted_trm_delta(
    *,
    genes: list[str],
    ctrl_expr: np.ndarray,
    predicted_expr: np.ndarray,
) -> dict[str, float]:
    """Compute change in sealed S_TRM relapse index from control to predicted expression."""
    g2i = {g.upper(): i for i, g in enumerate(genes)}
    needed = set(TRM_CORE_GENES) | set(CIRCULATING_EGRESS_GENES) | set(HOUSEKEEPING_GENES)
    ctrl_linear = {
        g: float(np.expm1(max(0.0, float(ctrl_expr[g2i[g]])))) for g in needed if g in g2i
    }
    pred_linear = {
        g: float(np.expm1(max(0.0, float(predicted_expr[g2i[g]])))) for g in needed if g in g2i
    }
    res_ctrl = compute_trm_score(ctrl_linear)
    res_pred = compute_trm_score(pred_linear)
    return {
        "ctrl_trm_score": round(res_ctrl.normalized_score, 6),
        "pred_trm_score": round(res_pred.normalized_score, 6),
        "delta_trm_score": round(res_pred.normalized_score - res_ctrl.normalized_score, 6),
    }


def evaluate_gse272551_prediction(
    *,
    drug_name: str,
    ground_truth_arm: str,
    concentration_um: float,
    genes: list[str],
    predicted_lfc: np.ndarray,
    mean_shift_lfc: np.ndarray,
    up_genes: list[str],
    down_genes: list[str],
    ground_truth: dict[str, GroundTruthDEG],
) -> GSE272551Eval:
    """Evaluate predicted vs. observed GSE272551 differential expression against mean-shift baseline."""
    g2i = {g.upper(): i for i, g in enumerate(genes)}
    obs_vals: list[float] = []
    pred_vals: list[float] = []
    mean_vals: list[float] = []
    for sym, deg in ground_truth.items():
        if sym in g2i:
            idx = g2i[sym]
            obs_vals.append(deg.log2fc)
            pred_vals.append(float(predicted_lfc[idx]))
            mean_vals.append(float(mean_shift_lfc[idx]))

    n_ov = len(obs_vals)
    if n_ov >= 3 and np.std(pred_vals) > 0 and np.std(obs_vals) > 0:
        pr_res = pearsonr(pred_vals, obs_vals)
        r_cg = float(pr_res.statistic)
        p_cg = float(pr_res.pvalue)
        sp_res = spearmanr(pred_vals, obs_vals)
        rho_cg = float(sp_res.statistic)
    else:
        r_cg, p_cg, rho_cg = 0.0, 1.0, 0.0

    if n_ov >= 3 and np.std(mean_vals) > 0 and np.std(obs_vals) > 0:
        r_mean = float(pearsonr(mean_vals, obs_vals).statistic)
    else:
        r_mean = 0.0

    n_res_ov = 0
    n_res_ok = 0
    for sym in up_genes:
        if sym in ground_truth:
            n_res_ov += 1
            if ground_truth[sym].log2fc > 0:
                n_res_ok += 1
    for sym in down_genes:
        if sym in ground_truth:
            n_res_ov += 1
            if ground_truth[sym].log2fc < 0:
                n_res_ok += 1

    sign_acc = (n_res_ok / n_res_ov) if n_res_ov > 0 else 0.0
    sign_p = float(binomtest(n_res_ok, n_res_ov, 0.5).pvalue) if n_res_ov > 0 else 1.0

    return GSE272551Eval(
        drug_name=drug_name,
        ground_truth_arm=ground_truth_arm,
        concentration_um=concentration_um,
        n_overlap_degs=n_ov,
        pearson_cellgemma=round(r_cg, 4),
        pearson_pvalue=round(p_cg, 6),
        pearson_mean_shift=round(r_mean, 4),
        spearman_cellgemma=round(rho_cg, 4),
        n_residual_overlap=n_res_ov,
        n_residual_concordant=n_res_ok,
        residual_sign_accuracy=round(sign_acc, 4),
        residual_sign_pvalue=round(sign_p, 6),
        beats_mean_shift=bool(r_cg > r_mean and p_cg < 0.05),
    )


def evaluate_group_separation(
    *,
    metric_name: str,
    pos_scores: list[float],
    neg_scores: list[float],
    lower_is_better: bool = True,
) -> GroupSeparationMetrics:
    """Compute AUROC and Mann-Whitney U separation between positive and negative drug groups."""
    if not pos_scores or not neg_scores:
        return GroupSeparationMetrics(
            metric_name=metric_name,
            n_pos=len(pos_scores),
            n_neg=len(neg_scores),
            pos_mean=0.0,
            neg_mean=0.0,
            auroc=0.5,
            mannwhitney_u=0.0,
            mannwhitney_p=1.0,
            lower_is_better=lower_is_better,
        )

    pos_arr = np.asarray(pos_scores, dtype=np.float64)
    neg_arr = np.asarray(neg_scores, dtype=np.float64)
    # Orient so higher effective value favors `pos_scores`
    eff_pos = -pos_arr if lower_is_better else pos_arr
    eff_neg = -neg_arr if lower_is_better else neg_arr

    wins = 0.0
    for pv in eff_pos:
        for nv in eff_neg:
            if pv > nv:
                wins += 1.0
            elif math.isclose(pv, nv, rel_tol=1e-9, abs_tol=1e-12):
                wins += 0.5
    auroc = wins / (len(eff_pos) * len(eff_neg))

    mw = mannwhitneyu(eff_pos, eff_neg, alternative="greater")
    return GroupSeparationMetrics(
        metric_name=metric_name,
        n_pos=len(pos_scores),
        n_neg=len(neg_scores),
        pos_mean=round(float(pos_arr.mean()), 5),
        neg_mean=round(float(neg_arr.mean()), 5),
        auroc=round(float(auroc), 4),
        mannwhitney_u=round(float(mw.statistic), 4),
        mannwhitney_p=round(float(mw.pvalue), 6),
        lower_is_better=lower_is_better,
    )


def score_vitiligo_prediction(result: PerturbationResult) -> dict[str, Any]:
    """Compute all pre-registered vitiligo module readouts for a PerturbationResult."""
    ifn_mod = score_module(
        genes=result.genes,
        predicted_lfc=result.predicted_lfc,
        residual_vec=result.residual_vec,
        up_genes=result.up_genes,
        down_genes=result.down_genes,
        module_genes=IFN_JAK_MODULE,
    )
    trm_mod = score_module(
        genes=result.genes,
        predicted_lfc=result.predicted_lfc,
        residual_vec=result.residual_vec,
        up_genes=result.up_genes,
        down_genes=result.down_genes,
        module_genes=TRM_CORE_GENES,
    )
    regen_mod = score_module(
        genes=result.genes,
        predicted_lfc=result.predicted_lfc,
        residual_vec=result.residual_vec,
        up_genes=result.up_genes,
        down_genes=result.down_genes,
        module_genes=REGEN_MODULE,
    )
    pde4_mod = score_module(
        genes=result.genes,
        predicted_lfc=result.predicted_lfc,
        residual_vec=result.residual_vec,
        up_genes=result.up_genes,
        down_genes=result.down_genes,
        module_genes=BARRIER_PDE4_GENES,
    )
    camp_mod = score_module(
        genes=result.genes,
        predicted_lfc=result.predicted_lfc,
        residual_vec=result.residual_vec,
        up_genes=result.up_genes,
        down_genes=result.down_genes,
        module_genes=CAMP_EFFECTOR_GENES,
    )
    trm_delta = compute_predicted_trm_delta(
        genes=result.genes,
        ctrl_expr=result.ctrl_expr,
        predicted_expr=result.predicted_expr,
    )

    # Combined immune suppression index (negative = stronger suppression of IFN-g + TRM core)
    immune_suppression_lfc = 0.5 * (ifn_mod.mean_lfc + trm_mod.mean_lfc)
    immune_suppression_rank = 0.5 * (ifn_mod.rank_score + trm_mod.rank_score)
    barrier_reversal_lfc = camp_mod.mean_lfc - pde4_mod.mean_lfc

    return {
        **result.summary_dict(top_n=8),
        "ifn_jak_module": asdict(ifn_mod),
        "trm_core_module": asdict(trm_mod),
        "regen_module": asdict(regen_mod),
        "barrier_pde4_module": asdict(pde4_mod),
        "camp_effector_module": asdict(camp_mod),
        "trm_index": trm_delta,
        "immune_suppression_lfc": round(immune_suppression_lfc, 5),
        "immune_suppression_rank": round(immune_suppression_rank, 5),
        "barrier_reversal_lfc": round(barrier_reversal_lfc, 5),
    }


def load_smiles_lookup(smiles_cache: Path = DEFAULT_SMILES_CACHE) -> dict[str, str]:
    """Load lowercase drug_name -> SMILES dictionary from local cache plus PF-07038124."""
    lookup: dict[str, str] = {"pf-07038124": PF_07038124_SMILES}
    if smiles_cache.is_file():
        raw = json.loads(smiles_cache.read_text(encoding="utf-8"))
        for k, v in raw.items():
            if v:
                lookup[str(k).strip().lower()] = str(v).strip()
    return lookup


def decide_gate1_verdict(
    *,
    sanity_passed: bool,
    track1a_evals: list[GSE272551Eval],
    track1b_separations: dict[str, GroupSeparationMetrics],
) -> dict[str, Any]:
    """Apply the pre-registered PASS / PARTIAL_PASS / FAIL decision rules strictly."""
    track1a_passed = any(
        ev.ground_truth_arm in ("crisaborole", "PF-07038124")
        and ev.drug_name.lower() == ev.ground_truth_arm.lower()
        and (
            ev.beats_mean_shift
            or (ev.residual_sign_accuracy > 0.55 and ev.residual_sign_pvalue < 0.05)
        )
        for ev in track1a_evals
    )

    track1b_passing_contexts = [
        ctx
        for ctx, sep in track1b_separations.items()
        if sep.auroc >= 0.70 and sep.pos_mean < sep.neg_mean
    ]
    track1b_passed = len(track1b_passing_contexts) > 0

    if not sanity_passed:
        verdict = "INFRASTRUCTURE_ERROR"
        recommendation = "Track 1C official Panobinostat sanity check failed; debug inference before interpreting results."
    elif track1a_passed and track1b_passed:
        verdict = "PASS"
        recommendation = (
            "Both primary skin-model (GSE272551) and immune/TRM separation gates passed. "
            "Proceed to Gate 2 offline triage screen and publish pre-computed artifact to the static Space."
        )
    elif track1a_passed or track1b_passed:
        verdict = "PARTIAL_PASS"
        passed_axes = []
        if track1a_passed:
            passed_axes.append("Track 1A (GSE272551 PDE4i skin model)")
        if track1b_passed:
            passed_axes.append(f"Track 1B ({', '.join(track1b_passing_contexts)})")
        recommendation = (
            f"Axis-scoped pass on {', '.join(passed_axes)}. Publish Gate 1 transparently, "
            "run Gate 2 only on validated contexts, and mark failed axes as out-of-distribution."
        )
    else:
        verdict = "FAIL"
        recommendation = (
            "Track 1C sanity passed (pipeline verified), but neither Track 1A nor Track 1B met "
            "pre-registered thresholds. Do not add CellGemma scores to drug rankings; archive negative benchmark."
        )

    return {
        "verdict": verdict,
        "sanity_passed": sanity_passed,
        "track1a_passed": track1a_passed,
        "track1b_passed": track1b_passed,
        "track1b_passing_contexts": track1b_passing_contexts,
        "recommendation": recommendation,
    }


def run_gate1_benchmark(
    *,
    runner: CellGemmaRunner | None = None,
    max_new_tokens: int = 512,
    batch_size: int = 4,
    seed: int = 42,
    temperature: float = 0.7,
    out_json: Path = DEFAULT_GATE1_JSON,
    out_md: Path = DEFAULT_GATE1_MD,
    force_rerun: bool = False,
) -> dict[str, Any]:
    """Execute the full pre-registered Gate 1 CellGemma benchmark."""
    cg = runner or CellGemmaRunner()
    baselines = load_all_vitiligo_baselines()
    smiles_lookup = load_smiles_lookup()
    gt_272551 = load_gse272551_ground_truth()

    # --- Track 1C: Official Tahoe Panobinostat Sanity Check ---
    logger.info("[Track 1C] Running official Tahoe Panobinostat sanity preset...")
    pano = cg.predict_official_control(
        dataset="tahoe",
        cell_idx=0,
        drug_name="Panobinostat",
        smiles="Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
        concentration_um=0.5,
        seed=seed,
        temperature=temperature,
        max_new_tokens=1024,  # reuse already-verified 1024-tok cache
        force_rerun=force_rerun,
    )
    canonical_hdac_markers = {"H1-0", "H3-3B", "CALR", "CDKN1A", "HSPA5", "MDM2", "H1-2", "H1-4"}
    pano_hits = sorted(canonical_hdac_markers & (set(pano.up_genes) | set(pano.down_genes)))
    sanity_passed = (len(pano.up_genes) + len(pano.down_genes)) >= 20 and len(pano_hits) >= 1

    # Orthogonal CRISPR knockdowns of triad targets on vitiligo PBMC CD8+ T cells (`jurkat` decoder)
    pbmc_baseline = baselines["gse231794_pv_pbmc_cd8"]
    logger.info(
        "[Track 1C] Running CRISPR knockdowns %s on %s...",
        LOCKED_CRISPR_TARGETS,
        pbmc_baseline.baseline_id,
    )
    kd_batch = cg.predict_crispr_batch(
        baseline=pbmc_baseline,
        genes_to_kd=list(LOCKED_CRISPR_TARGETS),
        dataset="jurkat",
        seed=seed,
        temperature=temperature,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        force_rerun=force_rerun,
    )
    crispr_results = [score_vitiligo_prediction(kd_res) for kd_res in kd_batch]

    # --- Track 1A: GSE272551 Held-Out Human 3D Skin + Melanocytes ---
    mel_baseline = baselines["gse272551_mel300b_dmso"]
    track1a_specs = [
        ("crisaborole", "crisaborole"),
        ("PF-07038124", "PF-07038124"),
        ("haloperidol", "crisaborole"),  # negative-control drug tested against Crisaborole DEGs
    ]
    logger.info("[Track 1A] Running 3 drugs (5.0 uM) on %s...", mel_baseline.baseline_id)
    t1a_batch = cg.predict_drugs_batch(
        baseline=mel_baseline,
        drugs=[(d, smiles_lookup[d.lower()]) for d, _ in track1a_specs],
        concentration_um=5.0,
        dataset="tahoe",
        seed=seed,
        temperature=temperature,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        force_rerun=force_rerun,
    )
    track1a_evals: list[GSE272551Eval] = []
    track1a_details: list[dict[str, Any]] = []
    for (drug_name, arm_key), res in zip(track1a_specs, t1a_batch, strict=True):
        mean_shift_lfc = res.baseline_expr - res.ctrl_expr
        ev = evaluate_gse272551_prediction(
            drug_name=drug_name,
            ground_truth_arm=arm_key,
            concentration_um=5.0,
            genes=res.genes,
            predicted_lfc=res.predicted_lfc,
            mean_shift_lfc=mean_shift_lfc,
            up_genes=res.up_genes,
            down_genes=res.down_genes,
            ground_truth=gt_272551[arm_key],
        )
        track1a_evals.append(ev)
        track1a_details.append({**asdict(ev), "prediction": score_vitiligo_prediction(res)})

    # --- Track 1B: Active Vitiligo Drugs vs. KG-Hub Suspects across 3 Vitiligo scRNA-seq Baselines ---
    track1b_baselines = [
        baselines["gse231794_pv_pbmc_cd8"],
        baselines["gse203262_lesional_tcells"],
        baselines["gse203262_lesional_keratinocytes"],
    ]
    all_panel: list[tuple[str, str]] = (
        [(d, "jaki_active") for d in LOCKED_JAKI_ACTIVES]
        + [(d, "other_active") for d in LOCKED_OTHER_ACTIVES]
        + [(d, "kg_hub_suspect") for d in LOCKED_KG_HUB_SUSPECTS]
    )

    track1b_rows: list[dict[str, Any]] = []
    separations: dict[str, GroupSeparationMetrics] = {}

    for base in track1b_baselines:
        jaki_ifn_lfc: list[float] = []
        hub_ifn_lfc: list[float] = []
        jaki_comb_lfc: list[float] = []
        hub_comb_lfc: list[float] = []
        jaki_trm_delta: list[float] = []
        hub_trm_delta: list[float] = []

        logger.info("[Track 1B] Running %d panel drugs on %s...", len(all_panel), base.baseline_id)
        batch_results = cg.predict_drugs_batch(
            baseline=base,
            drugs=[(d, smiles_lookup[d.lower()]) for d, _ in all_panel],
            concentration_um=1.0,
            dataset="tahoe",
            seed=seed,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            batch_size=batch_size,
            force_rerun=force_rerun,
        )
        for (_drug_name, group), res in zip(all_panel, batch_results, strict=True):
            scored = score_vitiligo_prediction(res)
            scored["control_group"] = group
            track1b_rows.append(scored)

            if group == "jaki_active":
                jaki_ifn_lfc.append(float(scored["ifn_jak_module"]["mean_lfc"]))
                jaki_comb_lfc.append(float(scored["immune_suppression_lfc"]))
                jaki_trm_delta.append(float(scored["trm_index"]["delta_trm_score"]))
            elif group == "kg_hub_suspect":
                hub_ifn_lfc.append(float(scored["ifn_jak_module"]["mean_lfc"]))
                hub_comb_lfc.append(float(scored["immune_suppression_lfc"]))
                hub_trm_delta.append(float(scored["trm_index"]["delta_trm_score"]))

        separations[f"{base.baseline_id}__ifn_jak_lfc"] = evaluate_group_separation(
            metric_name=f"{base.baseline_id}: IFN-gamma/JAK module mean LFC (JAKi vs KG-hub)",
            pos_scores=jaki_ifn_lfc,
            neg_scores=hub_ifn_lfc,
            lower_is_better=True,
        )
        separations[f"{base.baseline_id}__immune_combined_lfc"] = evaluate_group_separation(
            metric_name=f"{base.baseline_id}: IFN+TRM combined LFC (JAKi vs KG-hub)",
            pos_scores=jaki_comb_lfc,
            neg_scores=hub_comb_lfc,
            lower_is_better=True,
        )
        separations[f"{base.baseline_id}__delta_trm"] = evaluate_group_separation(
            metric_name=f"{base.baseline_id}: Sealed delta S_TRM (JAKi vs KG-hub)",
            pos_scores=jaki_trm_delta,
            neg_scores=hub_trm_delta,
            lower_is_better=True,
        )

    decision = decide_gate1_verdict(
        sanity_passed=sanity_passed,
        track1a_evals=track1a_evals,
        track1b_separations=separations,
    )

    payload: dict[str, Any] = {
        "document_id": "PREREG-CELLGEMMA-GATE1-2026-V1",
        "generated_at": datetime.now(UTC).isoformat(),
        "model_id": cg.model_id,
        "inference_config": {
            "seed": seed,
            "temperature": temperature,
            "max_new_tokens": max_new_tokens,
            "batch_size": batch_size,
            "small_molecule_decoder": "tahoe",
            "crispr_decoder": "jurkat",
        },
        "decision": decision,
        "baselines": [
            {
                "baseline_id": b.baseline_id,
                "title": b.title,
                "source_gse": b.source_gse,
                "tissue_context": b.tissue_context,
                "n_cells_or_samples": b.n_cells_or_samples,
                "n_donors": b.n_donors,
                "n_expressed_genes": len(b.raw_counts),
            }
            for b in baselines.values()
        ],
        "track1c_sanity": {
            "passed": sanity_passed,
            "canonical_hdac_hits": pano_hits,
            "panobinostat": pano.summary_dict(top_n=12),
            "crispr_target_knockdowns": crispr_results,
        },
        "track1a_gse272551": track1a_details,
        "track1b_separations": {k: asdict(v) for k, v in separations.items()},
        "track1b_predictions": track1b_rows,
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    out_md.write_text(render_gate1_markdown(payload), encoding="utf-8")
    logger.info(
        "Gate 1 verdict: %s | Wrote %s and %s",
        decision["verdict"],
        out_json,
        out_md,
    )
    return payload


def render_gate1_markdown(payload: dict[str, Any]) -> str:
    """Render an auditable Markdown report of the Gate 1 CellGemma benchmark."""
    dec = payload["decision"]
    lines = [
        "# CellGemma Gate 1 Benchmark Report (Vitiligo)",
        "",
        f"**Pre-Registration ID:** `{payload['document_id']}`  ",
        f"**Model:** `{payload['model_id']}`  ",
        f"**Generated:** `{payload['generated_at']}`  ",
        f"**Gate 1 Verdict:** **`{dec['verdict']}`**",
        "",
        f"> {dec['recommendation']}",
        "",
        "---",
        "",
        "## 1. Track 1C — Implementation Sanity & Genetic Target Knockdowns",
        "",
    ]
    pano = payload["track1c_sanity"]["panobinostat"]
    hits = ", ".join(payload["track1c_sanity"]["canonical_hdac_hits"]) or "none"
    lines.extend(
        [
            f"- **Official Tahoe Panobinostat (0.5 uM, A549):** `n_up={pano['n_up']}`, `n_down={pano['n_down']}`, "
            f"canonical HDAC markers hit: `{hits}` (**{'PASS' if payload['track1c_sanity']['passed'] else 'FAIL'}**).",
            "",
            "### Orthogonal CRISPR Knockdowns (`jurkat` decoder on `gse231794_pv_pbmc_cd8`)",
            "",
            "| Target KD | n_up / n_down | IFN-gamma/JAK LFC | TRM Core LFC | Delta S_TRM | Top Down Hits |",
            "|---|---:|---:|---:|---:|---|",
        ]
    )
    for kd in payload["track1c_sanity"]["crispr_target_knockdowns"]:
        top_dn = ", ".join(x["gene"] for x in kd["top_down"][:5])
        lines.append(
            f"| **{kd['perturbation_name']}** | {kd['n_up']} / {kd['n_down']} | "
            f"`{kd['ifn_jak_module']['mean_lfc']:+.4f}` | `{kd['trm_core_module']['mean_lfc']:+.4f}` | "
            f"`{kd['trm_index']['delta_trm_score']:+.5f}` | {top_dn} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 2. Track 1A — Held-Out Human 3D Skin + Melanocytes (`GSE272551`)",
            "",
            "| Drug (5 uM) | Ground Truth Arm | Overlap DEGs | Pearson r (CellGemma) | Pearson r (Mean Shift) | Residual Sign Acc (k/n) | Sign p | Beats Mean Shift? |",
            "|---|---|---:|---:|---:|---|---:|:---:|",
        ]
    )
    for ev in payload["track1a_gse272551"]:
        lines.append(
            f"| **{ev['drug_name']}** | `{ev['ground_truth_arm']}` | {ev['n_overlap_degs']} | "
            f"`{ev['pearson_cellgemma']:+.4f}` (p={ev['pearson_pvalue']:.4g}) | "
            f"`{ev['pearson_mean_shift']:+.4f}` | "
            f"`{ev['residual_sign_accuracy'] * 100:.1f}%` ({ev['n_residual_concordant']}/{ev['n_residual_overlap']}) | "
            f"{ev['residual_sign_pvalue']:.4g} | **{'YES' if ev['beats_mean_shift'] else 'NO'}** |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 3. Track 1B — Active JAKi vs. KG-Hub Suspect Separation",
            "",
            "| Context & Metric | JAKi Mean (n=6) | KG-Hub Mean (n=4) | AUROC | Mann-Whitney p |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    for sep in payload["track1b_separations"].values():
        lines.append(
            f"| {sep['metric_name']} | `{sep['pos_mean']:+.5f}` | `{sep['neg_mean']:+.5f}` | "
            f"**`{sep['auroc']:.3f}`** | {sep['mannwhitney_p']:.4g} |"
        )

    lines.extend(
        [
            "",
            "### Per-Drug Summary (`gse231794_pv_pbmc_cd8` and `gse203262_lesional_tcells`)",
            "",
            "| Baseline | Drug | Group | IFN-gamma/JAK LFC | IFN Hits | TRM LFC | Delta S_TRM | Barrier Reversal |",
            "|---|---|---|---:|---|---:|---:|---:|",
        ]
    )
    for row in payload["track1b_predictions"]:
        if row["baseline_id"] not in ("gse231794_pv_pbmc_cd8", "gse203262_lesional_tcells"):
            continue
        ifn_hits = ", ".join(row["ifn_jak_module"]["hit_genes"][:4]) or "—"
        lines.append(
            f"| `{row['baseline_id']}` | **{row['perturbation_name']}** | `{row['control_group']}` | "
            f"`{row['ifn_jak_module']['mean_lfc']:+.4f}` | {ifn_hits} | "
            f"`{row['trm_core_module']['mean_lfc']:+.4f}` | `{row['trm_index']['delta_trm_score']:+.5f}` | "
            f"`{row['barrier_reversal_lfc']:+.4f}` |"
        )

    lines.append("")
    lines.append(
        "*In-silico perturbation model benchmark (below `perturbation_in_vitro` on the causal ladder). Research use only.*"
    )
    return "\n".join(lines) + "\n"


def run_candidate_screen(
    *,
    runner: CellGemmaRunner | None = None,
    gate1_json: Path = DEFAULT_GATE1_JSON,
    rerank_json: Path = DEFAULT_RERANK_JSON,
    reverse_json: Path = DEFAULT_REVERSE_JSON,
    baselines_to_run: tuple[str, ...] = (
        "gse231794_pv_pbmc_cd8",
        "gse203262_lesional_tcells",
        "gse203262_lesional_keratinocytes",
    ),
    concentration_um: float = 1.0,
    max_new_tokens: int = 512,
    batch_size: int = 4,
    seed: int = 42,
    temperature: float = 0.7,
    out_json: Path = DEFAULT_SCREEN_JSON,
    out_md: Path = DEFAULT_SCREEN_MD,
    force_rerun: bool = False,
    allow_failed_gate1: bool = False,
) -> dict[str, Any]:
    """Run Gate 2 offline batch CellGemma triage across all Stage-2 reranked candidates + KG-hub comparators."""
    if gate1_json.is_file() and not allow_failed_gate1:
        g1_check = json.loads(gate1_json.read_text(encoding="utf-8"))
        verdict = str(g1_check.get("decision", {}).get("verdict", ""))
        if verdict in ("FAIL", "INFRASTRUCTURE_ERROR"):
            raise RuntimeError(
                f"Blocked by pre-registered Gate 1 stop rule (verdict={verdict} in {gate1_json}). "
                "Pass allow_failed_gate1=True / --allow-failed-gate1 only for exploratory diagnostics."
            )

    cg = runner or CellGemmaRunner()
    baselines = load_all_vitiligo_baselines()
    smiles_lookup = load_smiles_lookup()

    reranked = json.loads(rerank_json.read_text(encoding="utf-8"))
    stage2_cands: list[dict[str, Any]] = reranked.get("candidates", [])

    gate1_summary: dict[str, Any] | None = None
    if gate1_json.is_file():
        g1 = json.loads(gate1_json.read_text(encoding="utf-8"))
        gate1_summary = {
            "document_id": g1.get("document_id"),
            "decision": g1.get("decision"),
            "track1a_summary": [
                {
                    "drug_name": e["drug_name"],
                    "ground_truth_arm": e["ground_truth_arm"],
                    "pearson_cellgemma": e["pearson_cellgemma"],
                    "pearson_mean_shift": e["pearson_mean_shift"],
                    "residual_sign_accuracy": e["residual_sign_accuracy"],
                    "beats_mean_shift": e["beats_mean_shift"],
                }
                for e in g1.get("track1a_gse272551", [])
            ],
            "track1b_separations": g1.get("track1b_separations", {}),
            "track1c_sanity_passed": g1.get("track1c_sanity", {}).get("passed", False),
            "crispr_target_knockdowns": g1.get("track1c_sanity", {}).get(
                "crispr_target_knockdowns", []
            ),
        }

    # Combine all Stage-2 reranked candidates plus top reverse-screen comparators (deduplicated)
    entries: list[dict[str, Any]] = []
    seen_lower: set[str] = set()
    for c in stage2_cands:
        name = str(c["drug_name"]).strip()
        key = name.lower()
        if key in seen_lower:
            continue
        seen_lower.add(key)
        entries.append(
            {
                "drug_name": name,
                "source_pool": "stage2_reranked",
                "stage2_rank": c.get("stage2_rank"),
                "gnn_probability": c.get("probability"),
                "gnn_pillar": c.get("curative_triad_alignment"),
                "safety_tier": c.get("safety_tier"),
            }
        )

    if reverse_json.is_file():
        rev = json.loads(reverse_json.read_text(encoding="utf-8"))
        for suspect in (
            "lorlatinib",
            "Fulvestrant",
            "plerixafor",
            "Cobicistat",
            "Haloperidol",
            "crisaborole",
        ):
            key = suspect.lower()
            if key not in seen_lower and key in smiles_lookup:
                seen_lower.add(key)
                entries.append(
                    {
                        "drug_name": suspect,
                        "source_pool": "reverse_screen_comparator",
                        "stage2_rank": None,
                        "gnn_probability": None,
                        "gnn_pillar": "Reverse-screen comparator",
                        "safety_tier": "Comparator",
                    }
                )
        _ = rev

    screenable: list[tuple[dict[str, Any], str]] = []
    skipped: list[str] = []
    for entry in entries:
        name = str(entry["drug_name"])
        sm = smiles_lookup.get(name.lower())
        if not sm:
            skipped.append(name)
        else:
            screenable.append((entry, sm))

    # Batch by baseline so every batch shares identical input-length baseline sentences
    scored_by_baseline: dict[str, dict[str, dict[str, Any]]] = {}
    drug_pairs = [(str(e["drug_name"]), sm) for e, sm in screenable]
    for bid in baselines_to_run:
        base: BaselineProfile = baselines[bid]
        logger.info("[Screen] Batching %d drugs on %s...", len(drug_pairs), bid)
        batch_res = cg.predict_drugs_batch(
            baseline=base,
            drugs=drug_pairs,
            concentration_um=concentration_um,
            dataset="tahoe",
            seed=seed,
            temperature=temperature,
            max_new_tokens=max_new_tokens,
            batch_size=batch_size,
            force_rerun=force_rerun,
        )
        scored_by_baseline[bid] = {
            res.perturbation_name: score_vitiligo_prediction(res) for res in batch_res
        }

    screened_rows: list[dict[str, Any]] = []
    for entry, _sm in screenable:
        name = str(entry["drug_name"])
        per_baseline = {bid: scored_by_baseline[bid][name] for bid in baselines_to_run}

        ifn_lfcs = [per_baseline[b]["ifn_jak_module"]["mean_lfc"] for b in baselines_to_run]
        trm_lfcs = [per_baseline[b]["trm_core_module"]["mean_lfc"] for b in baselines_to_run]
        delta_trms = [per_baseline[b]["trm_index"]["delta_trm_score"] for b in baselines_to_run]
        regen_lfcs = [per_baseline[b]["regen_module"]["mean_lfc"] for b in baselines_to_run]
        barrier_lfcs = [per_baseline[b]["barrier_reversal_lfc"] for b in baselines_to_run]
        ifn_hits_all = sorted(
            {h for b in baselines_to_run for h in per_baseline[b]["ifn_jak_module"]["hit_genes"]}
        )
        trm_hits_all = sorted(
            {h for b in baselines_to_run for h in per_baseline[b]["trm_core_module"]["hit_genes"]}
        )
        regen_hits_all = sorted(
            {h for b in baselines_to_run for h in per_baseline[b]["regen_module"]["hit_genes"]}
        )

        mean_ifn = float(np.mean(ifn_lfcs))
        mean_trm = float(np.mean(trm_lfcs))
        mean_delta_trm = float(np.mean(delta_trms))
        mean_regen = float(np.mean(regen_lfcs))
        mean_barrier = float(np.mean(barrier_lfcs))

        screened_rows.append(
            {
                **entry,
                "smiles": per_baseline[baselines_to_run[0]]["smiles"],
                "mean_ifn_jak_lfc": round(mean_ifn, 5),
                "mean_trm_core_lfc": round(mean_trm, 5),
                "mean_immune_suppression_lfc": round(0.5 * (mean_ifn + mean_trm), 5),
                "mean_delta_trm_score": round(mean_delta_trm, 6),
                "mean_regen_lfc": round(mean_regen, 5),
                "mean_barrier_reversal_lfc": round(mean_barrier, 5),
                "ifn_hits": ifn_hits_all,
                "trm_hits": trm_hits_all,
                "regen_hits": regen_hits_all,
                "by_baseline": {
                    b: {
                        "ifn_jak_lfc": per_baseline[b]["ifn_jak_module"]["mean_lfc"],
                        "trm_core_lfc": per_baseline[b]["trm_core_module"]["mean_lfc"],
                        "delta_trm_score": per_baseline[b]["trm_index"]["delta_trm_score"],
                        "regen_lfc": per_baseline[b]["regen_module"]["mean_lfc"],
                        "barrier_reversal_lfc": per_baseline[b]["barrier_reversal_lfc"],
                        "n_up": per_baseline[b]["n_up"],
                        "n_down": per_baseline[b]["n_down"],
                        "top_up": [x["gene"] for x in per_baseline[b]["top_up"][:5]],
                        "top_down": [x["gene"] for x in per_baseline[b]["top_down"][:5]],
                    }
                    for b in baselines_to_run
                },
            }
        )

    # Rank by immune suppression (most negative IFN+TRM shift first)
    screened_rows.sort(key=lambda r: float(r["mean_immune_suppression_lfc"]))
    for rank, row in enumerate(screened_rows, 1):
        row["perturbation_rank"] = rank

    payload: dict[str, Any] = {
        "schema_version": "1.0",
        "generated_at": datetime.now(UTC).isoformat(),
        "model_id": cg.model_id,
        "causal_ladder_tier": "in_silico_perturbation_below_in_vitro",
        "decoder_proxy": "tahoe",
        "concentration_um": concentration_um,
        "baselines_evaluated": list(baselines_to_run),
        "caveat": (
            "In-silico perturbation predictions from google/cellgemma-e4b using the Tahoe small-molecule "
            "ExpressionDecoder applied to human vitiligo single-cell pseudobulk baselines. Predictions sit "
            "below perturbation_in_vitro on the causal ladder and require experimental validation."
        ),
        "gate1": gate1_summary,
        "n_screened": len(screened_rows),
        "skipped_no_smiles": skipped,
        "candidates": screened_rows,
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    out_md.write_text(render_screen_markdown(payload), encoding="utf-8")
    logger.info("Screened %d candidates -> %s", len(screened_rows), out_json)
    return payload


def render_screen_markdown(payload: dict[str, Any]) -> str:
    """Render Markdown summary of the CellGemma virtual perturbation triage screen."""
    g1_verdict = (
        payload["gate1"]["decision"]["verdict"]
        if payload.get("gate1") and payload["gate1"].get("decision")
        else "NOT_RUN"
    )
    lines = [
        "# CellGemma In-Silico Perturbation Triage Screen",
        "",
        f"**Model:** `{payload['model_id']}` (Stage-2 decoder: `{payload['decoder_proxy']}`, `{payload['concentration_um']} uM`)  ",
        f"**Gate 1 Status:** `{g1_verdict}`  ",
        f"**Baselines:** `{', '.join(payload['baselines_evaluated'])}`  ",
        "",
        f"> {payload['caveat']}",
        "",
        "| Perturb Rank | Stage-2 GNN Rank | Drug | Pool | Mean IFN-gamma/JAK LFC | Mean TRM LFC | Mean Delta S_TRM | Mean Regen LFC | Barrier Reversal | IFN/TRM Residual Hits |",
        "|---:|---:|---|---|---:|---:|---:|---:|---:|---|",
    ]
    for row in payload["candidates"]:
        s2 = str(row["stage2_rank"]) if row["stage2_rank"] is not None else "—"
        hits = ", ".join((row["ifn_hits"] + row["trm_hits"])[:5]) or "—"
        lines.append(
            f"| **{row['perturbation_rank']}** | {s2} | **{row['drug_name']}** | `{row['source_pool']}` | "
            f"`{row['mean_ifn_jak_lfc']:+.4f}` | `{row['mean_trm_core_lfc']:+.4f}` | "
            f"`{row['mean_delta_trm_score']:+.5f}` | `{row['mean_regen_lfc']:+.4f}` | "
            f"`{row['mean_barrier_reversal_lfc']:+.4f}` | {hits} |"
        )
    return "\n".join(lines) + "\n"
