"""Cross-cohort validation of the sealed 17-gene T_RM Relapse Signature (S_TRM).

Implements the pre-registered evaluation locked in
``docs/durability/trm-cross-cohort-preregistration.md`` (PREREG-TRM-CROSSCOHORT-2026-V1)
against four independent human bulk skin cohorts:
- GSE311770: 105 stitchless 1 mm punch biopsy bulk RNA-seq samples (primary feasibility cohort)
- GSE65127: 40 Affymetrix GPL570 whole-skin microarray samples (LS, PL, NL, HC)
- GSE75819: 30 Illumina GPL6884 paired whole-skin microarray samples (LS, NL)
- GSE53146: 10 Illumina GPL10558 whole-skin microarray samples (LS, HC)

The primary score calls the unmodified ``compute_trm_score`` from
``vitiligo.models.trm_score``. Secondary diagnostic decompositions (sub-components,
per-gene 1 mm detection, geometric/core-only sensitivity, melanocyte positive control)
are reported strictly as diagnostics and never override the sealed primary verdict.
"""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Literal

import numpy as np
from scipy import stats

from vitiligo.models.trm_score import (
    CIRCULATING_EGRESS_GENES,
    HOUSEKEEPING_GENES,
    TRM_CORE_GENES,
    compute_trm_score,
)
from vitiligo.sources.geo_expression import (
    Expression,
    annotation_path,
    array_by_gene,
    counts_by_gene,
    hgnc_path,
    series_matrix_path,
)
from vitiligo.sources.geo_files import DEFAULT_CACHE

MELANOCYTE_CONTROL_GENES: tuple[str, ...] = ("TYR", "TYRP1", "DCT", "PMEL", "MLANA")
ALL_PANEL_GENES: tuple[str, ...] = TRM_CORE_GENES + CIRCULATING_EGRESS_GENES + HOUSEKEEPING_GENES

ScaleMode = Literal["counts_cpm", "log2_linearize", "linear_floor_zero"]
TissueGroup = Literal["lesional", "perilesional", "unaffected", "healthy"]


@dataclass(frozen=True)
class CohortSpec:
    """Locked cohort specification matching PREREG-TRM-CROSSCOHORT-2026-V1."""

    series: str
    description: str
    scale: ScaleMode
    platform: str | None = None
    counts_file: str | None = None
    pair_pattern: str | None = None
    healthy_pattern: str | None = None
    lesional_pattern: str | None = None
    perilesional_pattern: str | None = None
    unaffected_pattern: str | None = None


COHORT_SPECS: tuple[CohortSpec, ...] = (
    CohortSpec(
        series="GSE311770",
        description="1 mm stitchless punch biopsy bulk RNA-seq (105 samples)",
        scale="counts_cpm",
        counts_file="GSE311770_all_samples_rsem_gene_counts.tsv.gz",
        pair_pattern=r"(VP_\d+(?:_\d+)?(?:_X)?)",
        healthy_pattern=r"(?i)control|controle",
        lesional_pattern=r"_lesioneel",
        perilesional_pattern=r"_perilesioneel",
        unaffected_pattern=r"_gezond",
    ),
    CohortSpec(
        series="GSE65127",
        description="Affymetrix GPL570 whole-skin microarray (40 samples; Regazzetti 2015)",
        scale="log2_linearize",
        platform="GPL570",
        pair_pattern=r"\[(\d+)_",
        healthy_pattern=r"^Healthy",
        lesional_pattern=r"^Lesional",
        perilesional_pattern=r"^Peri-Lesional",
        unaffected_pattern=r"^Non Lesional",
    ),
    CohortSpec(
        series="GSE75819",
        description="Illumina GPL6884 paired whole-skin microarray (30 samples; Singh 2017)",
        scale="linear_floor_zero",
        platform="GPL6884",
        pair_pattern=r"^(VD\d+)",
        lesional_pattern=r"V$",
        unaffected_pattern=r"N$",
    ),
    CohortSpec(
        series="GSE53146",
        description="Illumina GPL10558 whole-skin microarray (10 samples; Rashighi 2014)",
        scale="linear_floor_zero",
        platform="GPL10558",
        healthy_pattern=r"^Control",
        lesional_pattern=r"^Vitiligo",
    ),
)


@dataclass(frozen=True)
class SampleScoreRecord:
    """Primary sealed S_TRM score plus locked diagnostic components for one sample."""

    series: str
    sample_id: str
    group: TissueGroup
    patient_id: str | None
    s_trm: float
    s_raw: float
    trm_core_mean: float
    circulating_mean: float
    housekeeping_mean: float
    log_trm: float
    log_circ: float
    log_hk: float
    score_core: float
    score_geom: float
    score_core_geom: float
    melanocyte_control: float
    core_present: int
    core_gt0: int
    core_ge1: int


@dataclass(frozen=True)
class ContrastResult:
    """Statistical evaluation of one pre-registered contrast."""

    series: str
    contrast_id: str
    case_group: TissueGroup
    control_group: TissueGroup
    metric: str
    paired: bool
    alternative: str
    n_case: int
    n_control: int
    n_pairs: int
    case_mean: float
    case_median: float
    control_mean: float
    control_median: float
    mean_diff: float
    median_diff: float
    hedges_g: float
    statistic: float
    p_value: float
    auroc: float | None
    frac_case_gt_control: float | None


def normalize_expression_values(values: np.ndarray, scale: ScaleMode) -> np.ndarray:
    """Transform cohort expression matrix to non-negative linear scale per pre-registration."""
    arr = np.asarray(values, dtype=float)
    if scale == "counts_cpm":
        totals = np.sum(np.maximum(arr, 0.0), axis=0, keepdims=True)
        safe_totals = np.where(totals > 0.0, totals, 1.0)
        return np.asarray(np.maximum(arr, 0.0) / safe_totals * 1_000_000.0, dtype=float)
    if scale == "log2_linearize":
        return np.asarray(np.power(2.0, arr), dtype=float)
    if scale == "linear_floor_zero":
        return np.asarray(np.maximum(arr, 0.0), dtype=float)
    raise ValueError(f"Unsupported scale mode: {scale}")


def classify_sample(sample_name: str, spec: CohortSpec) -> TissueGroup:
    """Assign a sample to its locked tissue group (healthy checked before unaffected)."""
    if spec.healthy_pattern and re.search(spec.healthy_pattern, sample_name):
        return "healthy"
    if spec.perilesional_pattern and re.search(spec.perilesional_pattern, sample_name):
        return "perilesional"
    if spec.lesional_pattern and re.search(spec.lesional_pattern, sample_name):
        return "lesional"
    if spec.unaffected_pattern and re.search(spec.unaffected_pattern, sample_name):
        return "unaffected"
    raise ValueError(f"Sample {sample_name!r} in {spec.series} did not match any tissue group")


def extract_patient_id(sample_name: str, spec: CohortSpec) -> str | None:
    """Extract within-patient pairing key using the locked cohort regex."""
    if not spec.pair_pattern:
        return None
    match = re.search(spec.pair_pattern, sample_name)
    return match.group(1) if match else None


def load_cohort_expression(spec: CohortSpec, cache: Path = DEFAULT_CACHE) -> Expression:
    """Load raw gene-by-sample expression matrix for a cohort from the local GEO cache."""
    if spec.counts_file is not None:
        return counts_by_gene(cache / spec.series / spec.counts_file, hgnc_path(cache))
    if spec.platform is not None:
        return array_by_gene(
            series_matrix_path(spec.series, cache),
            annotation_path(spec.platform, cache),
        )
    raise ValueError(f"Cohort {spec.series} must define either counts_file or platform")


def score_expression_cohort(expr: Expression, spec: CohortSpec) -> list[SampleScoreRecord]:
    """Score every sample in an Expression matrix with sealed S_TRM and locked diagnostics."""
    linear = normalize_expression_values(expr.values, spec.scale)
    gene_index = {g.upper(): idx for idx, g in enumerate(expr.genes)}

    present_core = [g for g in TRM_CORE_GENES if g in gene_index]
    present_circ = [g for g in CIRCULATING_EGRESS_GENES if g in gene_index]
    present_hk = [g for g in HOUSEKEEPING_GENES if g in gene_index]
    present_mel = [g for g in MELANOCYTE_CONTROL_GENES if g in gene_index]

    records: list[SampleScoreRecord] = []
    epsilon = 1e-6

    for col, sample_name in enumerate(expr.samples):
        group = classify_sample(sample_name, spec)
        patient_id = extract_patient_id(sample_name, spec) if group != "healthy" else None

        panel_expr: dict[str, float] = {
            g: float(linear[gene_index[g], col]) for g in present_core + present_circ + present_hk
        }
        sealed = compute_trm_score(panel_expr, epsilon=epsilon)

        core_vals = np.array([panel_expr[g] for g in present_core], dtype=float)
        circ_vals = np.array([panel_expr[g] for g in present_circ], dtype=float)
        hk_vals = np.array([panel_expr[g] for g in present_hk], dtype=float)
        mel_vals = np.array(
            [float(linear[gene_index[g], col]) for g in present_mel],
            dtype=float,
        )

        log_trm = float(np.log2(1.0 + sealed.trm_core_mean))
        log_circ = float(np.log2(1.0 + sealed.circulating_mean))
        log_hk = (
            float(np.log2(1.0 + sealed.housekeeping_mean)) if sealed.housekeeping_mean > 0 else 1.0
        )
        score_core = float(log_trm / max(log_hk, epsilon))

        geom_core = float(np.mean(np.log2(1.0 + core_vals))) if len(core_vals) else 0.0
        geom_circ = float(np.mean(np.log2(1.0 + circ_vals))) if len(circ_vals) else 0.0
        geom_hk = float(np.mean(np.log2(1.0 + hk_vals))) if len(hk_vals) else 1.0
        score_geom = float((geom_core - geom_circ) / max(geom_hk, epsilon))
        score_core_geom = float(geom_core / max(geom_hk, epsilon))
        mel_score = float(np.mean(np.log2(1.0 + mel_vals))) if len(mel_vals) else float("nan")

        records.append(
            SampleScoreRecord(
                series=spec.series,
                sample_id=sample_name,
                group=group,
                patient_id=patient_id,
                s_trm=sealed.normalized_score,
                s_raw=sealed.raw_score,
                trm_core_mean=sealed.trm_core_mean,
                circulating_mean=sealed.circulating_mean,
                housekeeping_mean=sealed.housekeeping_mean,
                log_trm=log_trm,
                log_circ=log_circ,
                log_hk=log_hk,
                score_core=score_core,
                score_geom=score_geom,
                score_core_geom=score_core_geom,
                melanocyte_control=mel_score,
                core_present=len(present_core),
                core_gt0=int(np.sum(core_vals > 0.0)),
                core_ge1=int(np.sum(core_vals >= 1.0)),
            )
        )
    return records


def _hedges_j(df: int) -> float:
    """Small-sample Hedges' g bias-correction factor J(df)."""
    if df <= 1:
        return 1.0
    return float(1.0 - 3.0 / (4.0 * df - 1.0))


def evaluate_contrast(
    records: list[SampleScoreRecord],
    series: str,
    contrast_id: str,
    case_group: TissueGroup,
    control_group: TissueGroup,
    metric: str = "s_trm",
    paired: bool = True,
    alternative: Literal["greater", "less", "two-sided"] = "greater",
) -> ContrastResult:
    """Evaluate a paired or unpaired contrast for a chosen metric field."""
    cases = [r for r in records if r.group == case_group]
    ctrls = [r for r in records if r.group == control_group]

    if paired:
        case_by_pid = {r.patient_id: r for r in cases if r.patient_id is not None}
        ctrl_by_pid = {r.patient_id: r for r in ctrls if r.patient_id is not None}
        shared = sorted(set(case_by_pid) & set(ctrl_by_pid))
        if not shared:
            raise ValueError(f"No shared pairs for {series} {contrast_id}")
        x = np.array([float(getattr(case_by_pid[p], metric)) for p in shared], dtype=float)
        y = np.array([float(getattr(ctrl_by_pid[p], metric)) for p in shared], dtype=float)
        diffs = x - y
        sd = float(np.std(diffs, ddof=1)) if len(diffs) > 1 else 0.0
        g_z = (float(np.mean(diffs)) / sd * _hedges_j(len(diffs) - 1)) if sd > 0.0 else 0.0
        if np.allclose(diffs, 0.0):
            stat_val, p_val = 0.0, 1.0
        else:
            wres = stats.wilcoxon(x, y, alternative=alternative, zero_method="wilcox")
            stat_val = float(wres.statistic)
            p_val = float(wres.pvalue)
        return ContrastResult(
            series=series,
            contrast_id=contrast_id,
            case_group=case_group,
            control_group=control_group,
            metric=metric,
            paired=True,
            alternative=alternative,
            n_case=len(x),
            n_control=len(y),
            n_pairs=len(shared),
            case_mean=float(np.mean(x)),
            case_median=float(np.median(x)),
            control_mean=float(np.mean(y)),
            control_median=float(np.median(y)),
            mean_diff=float(np.mean(diffs)),
            median_diff=float(np.median(diffs)),
            hedges_g=g_z,
            statistic=stat_val,
            p_value=p_val,
            auroc=None,
            frac_case_gt_control=float(np.mean(diffs > 0.0)),
        )

    x = np.array([float(getattr(r, metric)) for r in cases], dtype=float)
    y = np.array([float(getattr(r, metric)) for r in ctrls], dtype=float)
    if len(x) == 0 or len(y) == 0:
        raise ValueError(f"Empty group for {series} {contrast_id}")
    mwu = stats.mannwhitneyu(x, y, alternative=alternative)
    u_stat = float(mwu.statistic)
    auroc = float(u_stat / (len(x) * len(y)))
    df = len(x) + len(y) - 2
    s_pooled = (
        float(np.sqrt(((len(x) - 1) * np.var(x, ddof=1) + (len(y) - 1) * np.var(y, ddof=1)) / df))
        if df > 0
        else 0.0
    )
    hedges_g = (
        (float(np.mean(x) - np.mean(y)) / s_pooled * _hedges_j(df)) if s_pooled > 0.0 else 0.0
    )
    return ContrastResult(
        series=series,
        contrast_id=contrast_id,
        case_group=case_group,
        control_group=control_group,
        metric=metric,
        paired=False,
        alternative=alternative,
        n_case=len(x),
        n_control=len(y),
        n_pairs=0,
        case_mean=float(np.mean(x)),
        case_median=float(np.median(x)),
        control_mean=float(np.mean(y)),
        control_median=float(np.median(y)),
        mean_diff=float(np.mean(x) - np.mean(y)),
        median_diff=float(np.median(x) - np.median(y)),
        hedges_g=hedges_g,
        statistic=u_stat,
        p_value=float(mwu.pvalue),
        auroc=auroc,
        frac_case_gt_control=None,
    )


def stouffer_meta_analysis(one_sided_p_values: list[float]) -> dict[str, Any]:
    """Combine independent one-sided p-values via unweighted Stouffer Z-method."""
    if not one_sided_p_values:
        raise ValueError("At least one p-value is required")
    clipped = [float(np.clip(p, 1e-15, 1.0 - 1e-15)) for p in one_sided_p_values]
    z_scores = [float(stats.norm.isf(p)) for p in clipped]
    combined_z = float(np.sum(z_scores) / np.sqrt(len(z_scores)))
    combined_p = float(stats.norm.sf(combined_z))
    return {
        "n_cohorts": len(z_scores),
        "cohort_z_scores": z_scores,
        "stouffer_z": combined_z,
        "stouffer_p_one_sided": combined_p,
    }


def evaluate_1mm_gene_feasibility(
    expr: Expression,
    spec: CohortSpec,
    records: list[SampleScoreRecord],
) -> dict[str, Any]:
    """Evaluate per-gene detection and paired fold changes in GSE311770 1 mm biopsies."""
    cpm = normalize_expression_values(expr.values, "counts_cpm")
    gene_index = {g.upper(): idx for idx, g in enumerate(expr.genes)}
    sample_col = {s: idx for idx, s in enumerate(expr.samples)}

    ls_recs = [r for r in records if r.group == "lesional"]
    pl_recs = [r for r in records if r.group == "perilesional"]
    nl_recs = [r for r in records if r.group == "unaffected"]
    hc_recs = [r for r in records if r.group == "healthy"]

    ls_by_pid = {r.patient_id: sample_col[r.sample_id] for r in ls_recs if r.patient_id}
    pl_by_pid = {r.patient_id: sample_col[r.sample_id] for r in pl_recs if r.patient_id}
    nl_by_pid = {r.patient_id: sample_col[r.sample_id] for r in nl_recs if r.patient_id}

    ls_nl_pids = sorted(set(ls_by_pid) & set(nl_by_pid))
    pl_nl_pids = sorted(set(pl_by_pid) & set(nl_by_pid))

    ls_cols = [sample_col[r.sample_id] for r in ls_recs]
    pl_cols = [sample_col[r.sample_id] for r in pl_recs]
    nl_cols = [sample_col[r.sample_id] for r in nl_recs]
    hc_cols = [sample_col[r.sample_id] for r in hc_recs]

    per_gene: list[dict[str, Any]] = []
    core_ge1_count = 0

    for gene in ALL_PANEL_GENES:
        panel = (
            "trm_core"
            if gene in TRM_CORE_GENES
            else ("circulating" if gene in CIRCULATING_EGRESS_GENES else "housekeeping")
        )
        row = cpm[gene_index[gene], :]
        ls_vals = row[ls_cols]
        pl_vals = row[pl_cols]
        nl_vals = row[nl_cols]
        hc_vals = row[hc_cols]

        ls_med = float(np.median(ls_vals)) if len(ls_vals) else float("nan")
        pl_med = float(np.median(pl_vals)) if len(pl_vals) else float("nan")
        nl_med = float(np.median(nl_vals)) if len(nl_vals) else float("nan")
        hc_med = float(np.median(hc_vals)) if len(hc_vals) else float("nan")
        if panel == "trm_core" and (
            (np.isfinite(ls_med) and ls_med >= 1.0) or (np.isfinite(pl_med) and pl_med >= 1.0)
        ):
            core_ge1_count += 1

        # Paired LS vs NL
        if ls_nl_pids:
            ls_p = np.array([row[ls_by_pid[p]] for p in ls_nl_pids], dtype=float)
            nl_p_ls = np.array([row[nl_by_pid[p]] for p in ls_nl_pids], dtype=float)
            lfc_ls_nl = float(np.mean(np.log2((ls_p + 0.5) / (nl_p_ls + 0.5))))
            p_ls_nl = (
                1.0
                if np.allclose(ls_p - nl_p_ls, 0.0)
                else float(stats.wilcoxon(ls_p, nl_p_ls, alternative="greater").pvalue)
            )
        else:
            lfc_ls_nl, p_ls_nl = float("nan"), float("nan")

        # Paired PL vs NL
        if pl_nl_pids:
            pl_p = np.array([row[pl_by_pid[p]] for p in pl_nl_pids], dtype=float)
            nl_p_pl = np.array([row[nl_by_pid[p]] for p in pl_nl_pids], dtype=float)
            lfc_pl_nl = float(np.mean(np.log2((pl_p + 0.5) / (nl_p_pl + 0.5))))
            p_pl_nl = (
                1.0
                if np.allclose(pl_p - nl_p_pl, 0.0)
                else float(stats.wilcoxon(pl_p, nl_p_pl, alternative="greater").pvalue)
            )
        else:
            lfc_pl_nl, p_pl_nl = float("nan"), float("nan")

        disease_vals = np.concatenate([ls_vals, pl_vals])
        per_gene.append(
            {
                "gene": gene,
                "panel": panel,
                "median_cpm_ls": ls_med,
                "median_cpm_pl": pl_med,
                "median_cpm_nl": nl_med,
                "median_cpm_hc": hc_med,
                "frac_gt0_ls_pl": float(np.mean(disease_vals > 0.0)),
                "frac_ge1_ls_pl": float(np.mean(disease_vals >= 1.0)),
                "paired_lfc_ls_vs_nl": lfc_ls_nl,
                "wilcoxon_p_ls_gt_nl": p_ls_nl,
                "paired_lfc_pl_vs_nl": lfc_pl_nl,
                "wilcoxon_p_pl_gt_nl": p_pl_nl,
            }
        )

    ls_pl_recs = ls_recs + pl_recs
    frac_samples_ge9_core = float(np.mean([r.core_gt0 >= 9 for r in ls_pl_recs]))
    h1a_pass = bool(core_ge1_count >= 10 and frac_samples_ge9_core >= 0.90)

    return {
        "n_lesional_plus_perilesional": len(ls_pl_recs),
        "core_genes_median_cpm_ge1_in_ls_or_pl": core_ge1_count,
        "total_core_genes": len(TRM_CORE_GENES),
        "frac_ls_pl_samples_detecting_ge9_core_gt0": frac_samples_ge9_core,
        "h1a_pass": h1a_pass,
        "per_gene": per_gene,
    }


def run_preregistered_validation(cache: Path = DEFAULT_CACHE) -> dict[str, Any]:
    """Execute the full pre-registered cross-cohort S_TRM validation protocol."""
    cohort_records: dict[str, list[SampleScoreRecord]] = {}
    cohort_summaries: dict[str, Any] = {}
    gse311770_feasibility: dict[str, Any] | None = None

    for spec in COHORT_SPECS:
        expr = load_cohort_expression(spec, cache=cache)
        records = score_expression_cohort(expr, spec)
        cohort_records[spec.series] = records
        group_counts = {
            g: sum(1 for r in records if r.group == g)
            for g in ("lesional", "perilesional", "unaffected", "healthy")
            if any(r.group == g for r in records)
        }
        cohort_summaries[spec.series] = {
            "description": spec.description,
            "scale": spec.scale,
            "n_samples": len(records),
            "group_counts": group_counts,
            "core_genes_present": records[0].core_present if records else 0,
        }
        if spec.series == "GSE311770":
            gse311770_feasibility = evaluate_1mm_gene_feasibility(expr, spec, records)

    # 7 primary pre-registered contrasts on sealed S_TRM
    contrast_defs: list[tuple[str, str, TissueGroup, TissueGroup, bool]] = [
        ("GSE311770", "LS_vs_NL_paired", "lesional", "unaffected", True),
        ("GSE311770", "PL_vs_NL_paired", "perilesional", "unaffected", True),
        ("GSE311770", "LS_vs_HC_unpaired", "lesional", "healthy", False),
        ("GSE65127", "LS_vs_NL_paired", "lesional", "unaffected", True),
        ("GSE65127", "PL_vs_NL_paired", "perilesional", "unaffected", True),
        ("GSE75819", "LS_vs_NL_paired", "lesional", "unaffected", True),
        ("GSE53146", "LS_vs_HC_unpaired", "lesional", "healthy", False),
    ]

    primary_contrasts = [
        evaluate_contrast(
            cohort_records[series],
            series=series,
            contrast_id=cid,
            case_group=case_g,
            control_group=ctrl_g,
            metric="s_trm",
            paired=paired,
            alternative="greater",
        )
        for series, cid, case_g, ctrl_g, paired in contrast_defs
    ]

    # One primary independent contrast per cohort for Stouffer meta-analysis (contrasts 0, 3, 5, 6)
    independent_primary = [
        primary_contrasts[0],  # GSE311770 LS vs NL
        primary_contrasts[3],  # GSE65127 LS vs NL
        primary_contrasts[5],  # GSE75819 LS vs NL
        primary_contrasts[6],  # GSE53146 LS vs HC
    ]
    meta = stouffer_meta_analysis([c.p_value for c in independent_primary])
    n_positive_cohorts = sum(1 for c in independent_primary if c.hedges_g > 0.0)

    # Secondary diagnostics across all 7 contrasts
    diagnostic_metrics = (
        "log_trm",
        "log_circ",
        "log_hk",
        "score_core",
        "score_geom",
        "score_core_geom",
    )
    diagnostics: dict[str, list[dict[str, Any]]] = {}
    for metric in diagnostic_metrics:
        metric_results = [
            evaluate_contrast(
                cohort_records[series],
                series=series,
                contrast_id=cid,
                case_group=case_g,
                control_group=ctrl_g,
                metric=metric,
                paired=paired,
                alternative="greater",
            )
            for series, cid, case_g, ctrl_g, paired in contrast_defs
        ]
        ind_p = [
            metric_results[0].p_value,
            metric_results[3].p_value,
            metric_results[5].p_value,
            metric_results[6].p_value,
        ]
        diagnostics[metric] = [asdict(r) for r in metric_results]
        diagnostics[f"{metric}_stouffer"] = [stouffer_meta_analysis(ind_p)]

    # Positive-control melanocyte check (one-sided less: lesional < control)
    mel_defs: list[tuple[str, str, TissueGroup, TissueGroup, bool]] = [
        ("GSE311770", "LS_vs_NL_paired", "lesional", "unaffected", True),
        ("GSE311770", "LS_vs_HC_unpaired", "lesional", "healthy", False),
        ("GSE65127", "LS_vs_NL_paired", "lesional", "unaffected", True),
        ("GSE75819", "LS_vs_NL_paired", "lesional", "unaffected", True),
        ("GSE53146", "LS_vs_HC_unpaired", "lesional", "healthy", False),
    ]
    melanocyte_checks = [
        asdict(
            evaluate_contrast(
                cohort_records[series],
                series=series,
                contrast_id=cid,
                case_group=case_g,
                control_group=ctrl_g,
                metric="melanocyte_control",
                paired=paired,
                alternative="less",
            )
        )
        for series, cid, case_g, ctrl_g, paired in mel_defs
    ]

    # Spatial gradient PL vs LS (two-sided)
    spatial_pl_vs_ls = [
        asdict(
            evaluate_contrast(
                cohort_records[series],
                series=series,
                contrast_id="PL_vs_LS_paired",
                case_group="perilesional",
                control_group="lesional",
                metric=metric,
                paired=True,
                alternative="two-sided",
            )
        )
        for series in ("GSE311770", "GSE65127")
        for metric in ("s_trm", "score_core", "score_geom", "score_core_geom")
    ]

    assert gse311770_feasibility is not None
    h1a_pass = bool(gse311770_feasibility["h1a_pass"])
    h1b_res = primary_contrasts[0]
    h1c_res = primary_contrasts[1]
    h1d_res = primary_contrasts[2]
    h1b_pass = bool(h1b_res.p_value < 0.05 and h1b_res.hedges_g > 0.0)
    h1c_pass = bool(h1c_res.p_value < 0.05 and h1c_res.hedges_g > 0.0)
    h1d_pass = bool(h1d_res.p_value < 0.05 and (h1d_res.auroc or 0.0) > 0.50)
    stouffer_pass = bool(meta["stouffer_p_one_sided"] < 0.01)
    cohorts_positive_pass = bool(n_positive_cohorts >= 3)
    full_pass = bool(h1a_pass and h1b_pass and h1c_pass and cohorts_positive_pass and stouffer_pass)

    if full_pass:
        verdict = "FULL_PASS_SEALED_STRM_BULK_READY"
    elif h1a_pass:
        verdict = "DOMAIN_SHIFT_OR_PARTIAL_SEE_DIAGNOSTICS"
    else:
        verdict = "ASSAY_DETECTION_FAILURE_1MM"

    return {
        "preregistration_id": "PREREG-TRM-CROSSCOHORT-2026-V1",
        "sealed_hypothesis": "trm-il15-relapse (seal 2c102804)",
        "cohorts": cohort_summaries,
        "feasibility_1mm_gse311770": gse311770_feasibility,
        "primary_contrasts_sealed_s_trm": [asdict(c) for c in primary_contrasts],
        "cross_cohort_meta_sealed_s_trm": {
            "independent_contrasts": [f"{c.series}:{c.contrast_id}" for c in independent_primary],
            "n_cohorts_positive_hedges_g": n_positive_cohorts,
            **meta,
        },
        "decision": {
            "h1a_1mm_detection": h1a_pass,
            "h1b_gse311770_ls_gt_nl": h1b_pass,
            "h1c_gse311770_pl_gt_nl": h1c_pass,
            "h1d_gse311770_ls_gt_hc": h1d_pass,
            "h2_at_least_3_of_4_positive": cohorts_positive_pass,
            "h2_stouffer_p_lt_001": stouffer_pass,
            "full_pass": full_pass,
            "verdict": verdict,
        },
        "secondary_diagnostics": diagnostics,
        "melanocyte_positive_control": melanocyte_checks,
        "spatial_gradient_pl_vs_ls": spatial_pl_vs_ls,
        "sample_scores": {
            series: [asdict(r) for r in recs] for series, recs in cohort_records.items()
        },
    }
