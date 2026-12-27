"""Follicular Melanocyte Stem-Cell (McSC) Reservoir Signature (S_McSC) and validation.

Implements the locked 12-gene follicular bulge mobilization signature derived from
``GSE150954`` (laser-captured hair-follicle bulge melanocyte and keratinocyte
precursors, untreated vs NB-UVB repigmenting vitiligo skin) and pre-registered in
``docs/repigmentation/follicular-reservoir-preregistration.md`` (PREREG-MCSC-2026-V1).

Addresses Roadmap Item 2.1 and mechanistic hypothesis
``follicular-reservoir-limits-repigmentation`` in ``curation/mechanisms.json``:
- Separates the 12-gene follicular bulge precursor/mobilization score (``S_McSC``)
  from the 4-gene mature epidermal melanocyte differentiation comparator
  (``S_mel_diff``: TYR, TYRP1, PMEL, MLANA).
- Evaluates 1 mm stitchless punch biopsy assay feasibility (``GSE311770``),
  cross-cohort lesional depletion (``GSE311770``, ``GSE65127``, ``GSE75819``,
  ``GSE53146``), perilesional margin spatial gradient, and the exploratory
  ``GSE256271`` paired NB-UVB responder vs non-responder first check.
"""

from __future__ import annotations

import csv
import gzip
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Literal

import numpy as np
from scipy import stats

from vitiligo.models.trm_score import HOUSEKEEPING_GENES
from vitiligo.models.trm_validation import (
    COHORT_SPECS,
    CohortSpec,
    TissueGroup,
    classify_sample,
    extract_patient_id,
    load_cohort_expression,
    normalize_expression_values,
    stouffer_meta_analysis,
)
from vitiligo.sources.geo_expression import Expression
from vitiligo.sources.geo_files import DEFAULT_CACHE

# 12-gene follicular bulge McSC identity & GSE150954 NB-UVB mobilization panel
MCSC_CORE_GENES: tuple[str, ...] = (
    "DCT",  # Amelanotic bulge McSC marker
    "PAX3",  # Neural-crest / McSC lineage transcription factor
    "MITF",  # Master melanocyte lineage transcription factor
    "KIT",  # c-KIT stem-cell factor receptor
    "SOX10",  # Melanoblast / McSC lineage survival factor
    "KCTD10",  # Headline GSE150954 bulge mobilization regulator
    "CTNNB1",  # Beta-catenin WNT effector
    "EDNRB",  # Endothelin receptor B
    "SNAI2",  # Slug EMT/migration factor
    "LGR5",  # Hair-follicle bulge stem-cell niche marker
    "RHOA",  # Headline GSE150954 RHO-GTPase motility axis
    "SOX9",  # Outer root sheath / bulge stem-cell niche factor
)

# Diagnostic sub-partition locked in PREREG-MCSC-2026-V1 Section 4
MCSC_LINEAGE_SUBSET: tuple[str, ...] = ("DCT", "PAX3", "MITF", "KIT", "SOX10", "EDNRB", "LGR5")
MCSC_NICHE_SUBSET: tuple[str, ...] = ("KCTD10", "CTNNB1", "SNAI2", "RHOA", "SOX9")

# 4-gene mature epidermal melanocyte differentiation comparator (Competing Explanation #2)
MEL_DIFF_GENES: tuple[str, ...] = ("TYR", "TYRP1", "PMEL", "MLANA")

ALL_MCSC_PANEL_GENES: tuple[str, ...] = MCSC_CORE_GENES + MEL_DIFF_GENES + HOUSEKEEPING_GENES


@dataclass(frozen=True)
class FollicularScoreResult:
    """Follicular McSC reservoir score and mature pigment comparator for one sample."""

    sample_id: str
    s_mcsc: float
    s_mel_diff: float
    s_mcsc_lineage: float
    s_mcsc_niche: float
    log_mcsc_mean: float
    log_mel_diff_mean: float
    log_hk_mean: float
    detected_mcsc_genes: int
    total_mcsc_genes: int
    mcsc_gt0: int
    mcsc_ge1: int


@dataclass(frozen=True)
class FollicularSampleRecord:
    """Scored sample with cohort metadata for statistical contrasts."""

    series: str
    sample_id: str
    group: TissueGroup
    patient_id: str | None
    s_mcsc: float
    s_mel_diff: float
    s_mcsc_lineage: float
    s_mcsc_niche: float
    mcsc_present: int
    mcsc_gt0: int
    mcsc_ge1: int


@dataclass(frozen=True)
class FollicularContrastResult:
    """Statistical evaluation of one contrast for a follicular metric."""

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
    frac_case_lt_control: float | None


def compute_follicular_score(
    expression: dict[str, float],
    *,
    sample_id: str = "sample",
    epsilon: float = 1e-6,
) -> FollicularScoreResult:
    """Compute locked S_McSC and mature epidermal comparator S_mel_diff for one sample."""
    expr_upper = {k.upper(): max(float(v), 0.0) for k, v in expression.items() if k != "SAMPLE_ID"}

    mcsc_raw = [expr_upper[g] for g in MCSC_CORE_GENES if g in expr_upper]
    mel_raw = [expr_upper[g] for g in MEL_DIFF_GENES if g in expr_upper]
    lin_raw = [expr_upper[g] for g in MCSC_LINEAGE_SUBSET if g in expr_upper]
    niche_raw = [expr_upper[g] for g in MCSC_NICHE_SUBSET if g in expr_upper]
    hk_raw = [expr_upper[g] for g in HOUSEKEEPING_GENES if g in expr_upper]

    log_mcsc = float(np.mean(np.log2(1.0 + np.asarray(mcsc_raw, dtype=float)))) if mcsc_raw else 0.0
    log_mel = float(np.mean(np.log2(1.0 + np.asarray(mel_raw, dtype=float)))) if mel_raw else 0.0
    log_lin = float(np.mean(np.log2(1.0 + np.asarray(lin_raw, dtype=float)))) if lin_raw else 0.0
    log_niche = (
        float(np.mean(np.log2(1.0 + np.asarray(niche_raw, dtype=float)))) if niche_raw else 0.0
    )
    log_hk = float(np.mean(np.log2(1.0 + np.asarray(hk_raw, dtype=float)))) if hk_raw else 1.0
    denom = max(log_hk, epsilon)

    return FollicularScoreResult(
        sample_id=str(expression.get("SAMPLE_ID", sample_id)),
        s_mcsc=float(log_mcsc / denom),
        s_mel_diff=float(log_mel / denom),
        s_mcsc_lineage=float(log_lin / denom),
        s_mcsc_niche=float(log_niche / denom),
        log_mcsc_mean=log_mcsc,
        log_mel_diff_mean=log_mel,
        log_hk_mean=log_hk,
        detected_mcsc_genes=len(mcsc_raw),
        total_mcsc_genes=len(MCSC_CORE_GENES),
        mcsc_gt0=sum(v > 0.0 for v in mcsc_raw),
        mcsc_ge1=sum(v >= 1.0 for v in mcsc_raw),
    )


def score_follicular_cohort(expr: Expression, spec: CohortSpec) -> list[FollicularSampleRecord]:
    """Score every sample in an Expression matrix with locked S_McSC and S_mel_diff."""
    linear = normalize_expression_values(expr.values, spec.scale)
    gene_index = {g.upper(): idx for idx, g in enumerate(expr.genes)}
    present = [g for g in ALL_MCSC_PANEL_GENES if g in gene_index]

    records: list[FollicularSampleRecord] = []
    for col, sample_name in enumerate(expr.samples):
        group = classify_sample(sample_name, spec)
        patient_id = extract_patient_id(sample_name, spec) if group != "healthy" else None
        panel_map = {g: float(linear[gene_index[g], col]) for g in present}
        res = compute_follicular_score(panel_map, sample_id=sample_name)
        records.append(
            FollicularSampleRecord(
                series=spec.series,
                sample_id=sample_name,
                group=group,
                patient_id=patient_id,
                s_mcsc=res.s_mcsc,
                s_mel_diff=res.s_mel_diff,
                s_mcsc_lineage=res.s_mcsc_lineage,
                s_mcsc_niche=res.s_mcsc_niche,
                mcsc_present=res.detected_mcsc_genes,
                mcsc_gt0=res.mcsc_gt0,
                mcsc_ge1=res.mcsc_ge1,
            )
        )
    return records


def _hedges_j(df: int) -> float:
    if df <= 1:
        return 1.0
    return float(1.0 - 3.0 / (4.0 * df - 1.0))


def evaluate_follicular_contrast(
    records: list[FollicularSampleRecord],
    series: str,
    contrast_id: str,
    case_group: TissueGroup,
    control_group: TissueGroup,
    *,
    metric: str = "s_mcsc",
    paired: bool = True,
    alternative: Literal["greater", "less", "two-sided"] = "less",
) -> FollicularContrastResult:
    """Evaluate a paired or unpaired contrast for a follicular metric."""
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
        return FollicularContrastResult(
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
            frac_case_lt_control=float(np.mean(diffs < 0.0)),
        )

    x = np.array([float(getattr(r, metric)) for r in cases], dtype=float)
    y = np.array([float(getattr(r, metric)) for r in ctrls], dtype=float)
    if len(x) == 0 or len(y) == 0:
        raise ValueError(f"Empty group for {series} {contrast_id}")
    mwu = stats.mannwhitneyu(x, y, alternative=alternative)
    u_stat = float(mwu.statistic)
    # For "less" (LS < HC), report depletion AUROC = P(ctrl > case) = 1 - U / (n_case * n_ctrl)
    raw_auroc = float(u_stat / (len(x) * len(y)))
    auroc = (1.0 - raw_auroc) if alternative == "less" else raw_auroc
    df = len(x) + len(y) - 2
    s_pooled = (
        float(np.sqrt(((len(x) - 1) * np.var(x, ddof=1) + (len(y) - 1) * np.var(y, ddof=1)) / df))
        if df > 0
        else 0.0
    )
    hedges_g = (
        (float(np.mean(x) - np.mean(y)) / s_pooled * _hedges_j(df)) if s_pooled > 0.0 else 0.0
    )
    return FollicularContrastResult(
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
        frac_case_lt_control=None,
    )


def evaluate_1mm_mcsc_feasibility(
    expr: Expression,
    records: list[FollicularSampleRecord],
) -> dict[str, Any]:
    """Evaluate per-gene 1 mm punch detection and LS/PL depletion in GSE311770."""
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
    mcsc_ge1_count = 0

    for gene in ALL_MCSC_PANEL_GENES:
        panel = (
            "mcsc_lineage"
            if gene in MCSC_LINEAGE_SUBSET
            else (
                "mcsc_niche"
                if gene in MCSC_NICHE_SUBSET
                else ("mel_diff" if gene in MEL_DIFF_GENES else "housekeeping")
            )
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
        if gene in MCSC_CORE_GENES and (
            (np.isfinite(ls_med) and ls_med >= 1.0) or (np.isfinite(pl_med) and pl_med >= 1.0)
        ):
            mcsc_ge1_count += 1

        if ls_nl_pids:
            ls_p = np.array([row[ls_by_pid[p]] for p in ls_nl_pids], dtype=float)
            nl_p = np.array([row[nl_by_pid[p]] for p in ls_nl_pids], dtype=float)
            lfc_ls_nl = float(np.mean(np.log2((ls_p + 0.5) / (nl_p + 0.5))))
            p_ls_lt_nl = (
                1.0
                if np.allclose(ls_p - nl_p, 0.0)
                else float(stats.wilcoxon(ls_p, nl_p, alternative="less").pvalue)
            )
        else:
            lfc_ls_nl, p_ls_lt_nl = float("nan"), float("nan")

        if pl_nl_pids:
            pl_p = np.array([row[pl_by_pid[p]] for p in pl_nl_pids], dtype=float)
            nl_p2 = np.array([row[nl_by_pid[p]] for p in pl_nl_pids], dtype=float)
            lfc_pl_nl = float(np.mean(np.log2((pl_p + 0.5) / (nl_p2 + 0.5))))
            p_pl_lt_nl = (
                1.0
                if np.allclose(pl_p - nl_p2, 0.0)
                else float(stats.wilcoxon(pl_p, nl_p2, alternative="less").pvalue)
            )
        else:
            lfc_pl_nl, p_pl_lt_nl = float("nan"), float("nan")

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
                "wilcoxon_p_ls_lt_nl": p_ls_lt_nl,
                "paired_lfc_pl_vs_nl": lfc_pl_nl,
                "wilcoxon_p_pl_lt_nl": p_pl_lt_nl,
            }
        )

    ls_pl_recs = ls_recs + pl_recs
    frac_ge10 = float(np.mean([r.mcsc_gt0 >= 10 for r in ls_pl_recs]))
    f1a_pass = bool(mcsc_ge1_count >= 10 and frac_ge10 >= 0.90)

    return {
        "n_lesional_plus_perilesional": len(ls_pl_recs),
        "mcsc_genes_median_cpm_ge1_in_ls_or_pl": mcsc_ge1_count,
        "total_mcsc_genes": len(MCSC_CORE_GENES),
        "frac_ls_pl_samples_detecting_ge10_mcsc_gt0": frac_ge10,
        "f1a_pass": f1a_pass,
        "per_gene": per_gene,
    }


def evaluate_gse256271_first_check(cache: Path = DEFAULT_CACHE) -> dict[str, Any]:
    """Evaluate exploratory F4 first check on GSE256271 (n = 4 NB-UVB pairs)."""
    csv_path = cache / "GSE256271" / "GSE256271_deseq_table_Normalized_all_IE_Final.csv.gz"
    table: dict[str, dict[str, float]] = {}
    resp_cols = [f"Patient_{i}_IE_Responding" for i in range(1, 5)]
    non_cols = [f"Patient_{i}_IE_NonResponding" for i in range(1, 5)]
    panel_set = set(ALL_MCSC_PANEL_GENES)

    with gzip.open(csv_path, "rt", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            g = (row.get("Gene") or "").strip().upper()
            if g not in panel_set:
                continue
            table[g] = {c: max(float(row[c]), 0.0) for c in resp_cols + non_cols}

    pairs: list[dict[str, Any]] = []
    for i in range(1, 5):
        rc, nc = f"Patient_{i}_IE_Responding", f"Patient_{i}_IE_NonResponding"
        r_res = compute_follicular_score({g: table[g][rc] for g in table}, sample_id=rc)
        n_res = compute_follicular_score({g: table[g][nc] for g in table}, sample_id=nc)
        pairs.append(
            {
                "patient": f"Patient_{i}",
                "responding_s_mcsc": r_res.s_mcsc,
                "nonresponding_s_mcsc": n_res.s_mcsc,
                "delta_s_mcsc": r_res.s_mcsc - n_res.s_mcsc,
                "responding_s_mel_diff": r_res.s_mel_diff,
                "nonresponding_s_mel_diff": n_res.s_mel_diff,
                "delta_s_mel_diff": r_res.s_mel_diff - n_res.s_mel_diff,
                "responding_s_mcsc_lineage": r_res.s_mcsc_lineage,
                "nonresponding_s_mcsc_lineage": n_res.s_mcsc_lineage,
                "delta_s_mcsc_lineage": r_res.s_mcsc_lineage - n_res.s_mcsc_lineage,
                "responding_mcsc_gt0": r_res.mcsc_gt0,
                "nonresponding_mcsc_gt0": n_res.mcsc_gt0,
            }
        )

    def _pair_stats(key_r: str, key_n: str) -> dict[str, Any]:
        x = np.array([p[key_r] for p in pairs], dtype=float)
        y = np.array([p[key_n] for p in pairs], dtype=float)
        diffs = x - y
        sd = float(np.std(diffs, ddof=1))
        g_z = (float(np.mean(diffs)) / sd * _hedges_j(len(diffs) - 1)) if sd > 0 else 0.0
        p_val = (
            1.0
            if np.allclose(diffs, 0.0)
            else float(stats.wilcoxon(x, y, alternative="greater").pvalue)
        )
        return {
            "n_pairs": len(pairs),
            "n_responding_gt_nonresponding": int(np.sum(diffs > 0.0)),
            "responding_median": float(np.median(x)),
            "nonresponding_median": float(np.median(y)),
            "median_diff": float(np.median(diffs)),
            "hedges_g_z": g_z,
            "wilcoxon_p_one_sided": p_val,
        }

    per_gene = [
        {
            "gene": g,
            "resp_values": [table[g][c] for c in resp_cols] if g in table else [],
            "nonresp_values": [table[g][c] for c in non_cols] if g in table else [],
            "resp_gt0": sum(table[g][c] > 0.0 for c in resp_cols) if g in table else 0,
            "nonresp_gt0": sum(table[g][c] > 0.0 for c in non_cols) if g in table else 0,
        }
        for g in MCSC_CORE_GENES + MEL_DIFF_GENES
    ]

    return {
        "caveat": (
            "Exploratory first check only (n = 4 paired FFPE TempO-Seq epidermal scrapes; "
            "minimum possible exact one-sided Wilcoxon p = 0.0625; pervasive zero-inflation)."
        ),
        "s_mcsc": _pair_stats("responding_s_mcsc", "nonresponding_s_mcsc"),
        "s_mcsc_lineage": _pair_stats("responding_s_mcsc_lineage", "nonresponding_s_mcsc_lineage"),
        "s_mel_diff": _pair_stats("responding_s_mel_diff", "nonresponding_s_mel_diff"),
        "pairs": pairs,
        "per_gene": per_gene,
    }


def run_preregistered_mcsc_validation(cache: Path = DEFAULT_CACHE) -> dict[str, Any]:
    """Execute the full pre-registered follicular McSC validation (PREREG-MCSC-2026-V1)."""
    cohort_records: dict[str, list[FollicularSampleRecord]] = {}
    cohort_summaries: dict[str, Any] = {}
    gse311770_feasibility: dict[str, Any] | None = None

    for spec in COHORT_SPECS:
        expr = load_cohort_expression(spec, cache=cache)
        records = score_follicular_cohort(expr, spec)
        cohort_records[spec.series] = records
        cohort_summaries[spec.series] = {
            "description": spec.description,
            "scale": spec.scale,
            "n_samples": len(records),
            "mcsc_genes_present": records[0].mcsc_present if records else 0,
        }
        if spec.series == "GSE311770":
            gse311770_feasibility = evaluate_1mm_mcsc_feasibility(expr, records)

    # F2: 5 pre-registered lesional depletion contrasts (one-sided less: LS < control)
    f2_defs: list[tuple[str, str, TissueGroup, TissueGroup, bool]] = [
        ("GSE311770", "LS_vs_NL_paired", "lesional", "unaffected", True),
        ("GSE311770", "LS_vs_HC_unpaired", "lesional", "healthy", False),
        ("GSE65127", "LS_vs_NL_paired", "lesional", "unaffected", True),
        ("GSE75819", "LS_vs_NL_paired", "lesional", "unaffected", True),
        ("GSE53146", "LS_vs_HC_unpaired", "lesional", "healthy", False),
    ]

    metrics_eval: dict[str, Any] = {}
    for metric in ("s_mcsc", "s_mel_diff", "s_mcsc_lineage", "s_mcsc_niche"):
        res_list = [
            evaluate_follicular_contrast(
                cohort_records[series],
                series=series,
                contrast_id=cid,
                case_group=case_g,
                control_group=ctrl_g,
                metric=metric,
                paired=paired,
                alternative="less",
            )
            for series, cid, case_g, ctrl_g, paired in f2_defs
        ]
        # Independent cohort primary contrasts: indices 0, 2, 3, 4
        ind = [res_list[0], res_list[2], res_list[3], res_list[4]]
        meta = stouffer_meta_analysis([c.p_value for c in ind])
        metrics_eval[metric] = {
            "contrasts": [asdict(c) for c in res_list],
            "n_independent_cohorts_depleted": sum(1 for c in ind if c.hedges_g < 0.0),
            **meta,
        }

    # F3: Spatial gradient PL vs LS (two-sided paired Wilcoxon)
    spatial_pl_vs_ls = [
        asdict(
            evaluate_follicular_contrast(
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
        for metric in ("s_mcsc", "s_mel_diff", "s_mcsc_lineage", "s_mcsc_niche")
    ]

    # F4: GSE256271 first check
    gse256271_check = evaluate_gse256271_first_check(cache=cache)

    assert gse311770_feasibility is not None
    f1a_pass = bool(gse311770_feasibility["f1a_pass"])
    s_mcsc_eval = metrics_eval["s_mcsc"]
    gse31_ls_nl = s_mcsc_eval["contrasts"][0]
    gse31_ls_nl_pass = bool(gse31_ls_nl["p_value"] < 0.05 and gse31_ls_nl["hedges_g"] < 0.0)
    cohorts_depleted_pass = bool(s_mcsc_eval["n_independent_cohorts_depleted"] >= 3)
    stouffer_pass = bool(s_mcsc_eval["stouffer_p_one_sided"] < 0.01)
    full_pass = bool(f1a_pass and gse31_ls_nl_pass and cohorts_depleted_pass and stouffer_pass)

    if full_pass:
        verdict = "MCSC_1MM_BULK_READY"
    elif f1a_pass:
        verdict = "DETECTED_IN_1MM_PARTIAL_DEPLETION_SEE_DIAGNOSTICS"
    else:
        verdict = "ASSAY_DETECTION_FAILURE_1MM"

    return {
        "preregistration_id": "PREREG-MCSC-2026-V1",
        "hypothesis_id": "follicular-reservoir-limits-repigmentation",
        "cohorts": cohort_summaries,
        "feasibility_1mm_gse311770": gse311770_feasibility,
        "cross_cohort_depletion": metrics_eval,
        "spatial_gradient_pl_vs_ls": spatial_pl_vs_ls,
        "first_check_gse256271": gse256271_check,
        "decision": {
            "f1a_1mm_detection": f1a_pass,
            "f2_gse311770_ls_lt_nl": gse31_ls_nl_pass,
            "f2_at_least_3_of_4_depleted": cohorts_depleted_pass,
            "f2_stouffer_p_lt_001": stouffer_pass,
            "full_pass": full_pass,
            "verdict": verdict,
        },
        "sample_scores": {
            series: [asdict(r) for r in recs] for series, recs in cohort_records.items()
        },
    }
