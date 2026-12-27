"""Arm-level baseline vitiligo severity extracted from ClinicalTrials.gov results.

Reads baseline disease severity measures (F-VASI, T-VASI, F-BSA, T-BSA) per
trial arm directly from ClinicalTrials.gov v2 study records stored in the local
corpus:

1. ``resultsSection.baselineCharacteristicsModule`` (primary source, always
   preferred when present).
2. ``resultsSection.outcomeMeasuresModule`` rows whose class title is
   ``"Baseline"`` (strict fallback used only when the baseline characteristics
   module does not report that metric for the trial, e.g. NCT05247489).

Nothing is hand-curated or guessed. Subgroup/site-excluded measures (such as
``"without Noncompliant Site"``), genital-only BSA, non-vitiligo BSA (such as
body surface area in m^2 or psoriasis BSA), and categorical counts are excluded.
Each extracted row preserves the raw measure title, parameter type, spread,
denominator, and extraction source for auditability.
"""

from __future__ import annotations

import csv
import re
from collections import Counter
from collections.abc import Sequence
from dataclasses import asdict, dataclass, fields
from pathlib import Path
from typing import Any

from sqlmodel import Session, select

from vitiligo.reports.jak import JakTrial, _denom_counts, _str_or_none, jak_record_from_ctgov
from vitiligo.reports.jak_arms import parse_arm
from vitiligo.storage import Trial, TrialSourceKind, get_engine

METRICS = ("F-VASI", "T-VASI", "F-BSA", "T-BSA")
_CONTINUOUS_PARAMS = frozenset({"MEAN", "MEDIAN", "GEOMETRIC_MEAN", "LEAST_SQUARES_MEAN"})
_FREQUENCY_MULTIPLIER = {"QD": 1.0, "BID": 2.0, None: 1.0}

_FVASI_RE = re.compile(
    r"\bF\s*-?\s*VASI\b|(?:Face|Facial)\s+Vitiligo\s+Area\s+Scoring\s+Index",
    re.IGNORECASE,
)
_TVASI_RE = re.compile(
    r"\bT\s*-?\s*VASI\b|Total(?:\s+Body)?\s+Vitiligo\s+Area\s+Scoring\s+Index",
    re.IGNORECASE,
)
_FBSA_RE = re.compile(
    r"\bF\s*-?\s*BSA\b|(?:Face|Facial)\s+Body\s+Surface\s+Area",
    re.IGNORECASE,
)
_TBSA_RE = re.compile(
    r"\bT\s*-?\s*BSA\b|Total\s+Body\s+Surface\s+Area",
    re.IGNORECASE,
)
_EXCLUDED_MEASURE_RE = re.compile(
    r"without\s+noncompliant|subgroup|subset|genital|psoriasis|eczema|"
    r"atopic\s+dermatitis|alopecia|leukotrichia|percent(?:age)?\s+change",
    re.IGNORECASE,
)
_CHANGE_TITLE_RE = re.compile(r"\bchange\s+from\s+baseline\b", re.IGNORECASE)
_EXTENSION_TITLE_RE = re.compile(r"extension|withdrawal|long[\s-]term", re.IGNORECASE)
_BSA_PCT_UNIT_RE = re.compile(r"percent|%|bsa|surface\s+area", re.IGNORECASE)
_METRIC_AREA_UNIT_RE = re.compile(r"\bm\s*\^?\s*2\b|square\s+meter", re.IGNORECASE)


@dataclass(frozen=True)
class ArmBaselineSeverity:
    """One registry-posted baseline severity summary for one arm and one metric."""

    source_id: str
    group_id: str
    arm_label: str
    arm_role: str  # active | placebo | sequence | total
    arm_agent: str | None
    daily_dose: float | None
    dose_unit: str | None
    loading_dose_value: float | None
    phototherapy: bool
    metric: str  # F-VASI | T-VASI | F-BSA | T-BSA
    value: float
    param_type: str | None
    spread: float | None
    dispersion_type: str | None
    n_analyzed: int | None
    unit: str | None
    measure_title: str
    source: str  # baseline_module | outcome_baseline


def _to_float(value: Any) -> float | None:
    if value is None:
        return None
    try:
        return float(str(value).strip())
    except ValueError:
        return None


def _to_int(value: Any) -> int | None:
    num = _to_float(value)
    return int(num) if num is not None and num.is_integer() else None


def _daily_dose(dose_value: float | None, frequency: str | None) -> float | None:
    if dose_value is None:
        return None
    return dose_value * _FREQUENCY_MULTIPLIER.get(frequency, 1.0)


def _norm_label(label: str) -> str:
    return " ".join(label.strip().lower().split())


def classify_baseline_metric(
    title: str,
    unit: str | None = None,
    *,
    allow_change_title: bool = False,
) -> str | None:
    """Classify a CT.gov baseline measure title into F-VASI, T-VASI, F-BSA, T-BSA, or None."""
    if not title or _EXCLUDED_MEASURE_RE.search(title):
        return None
    if not allow_change_title and _CHANGE_TITLE_RE.search(title):
        return None
    if _FVASI_RE.search(title) and not _TVASI_RE.search(title):
        return "F-VASI"
    if _TVASI_RE.search(title) and not _FVASI_RE.search(title):
        return "T-VASI"
    unit_text = unit or ""
    if _METRIC_AREA_UNIT_RE.search(unit_text):
        return None
    if _FBSA_RE.search(title) and (not unit_text or _BSA_PCT_UNIT_RE.search(unit_text)):
        return "F-BSA"
    if _TBSA_RE.search(title) and (not unit_text or _BSA_PCT_UNIT_RE.search(unit_text)):
        return "T-BSA"
    return None


def _build_record(
    *,
    source_id: str,
    trial: JakTrial | None,
    group_id: str,
    group_title: str,
    metric: str,
    value: float,
    param_type: str | None,
    spread: float | None,
    dispersion_type: str | None,
    n_analyzed: int | None,
    unit: str | None,
    measure_title: str,
    source: str,
) -> ArmBaselineSeverity:
    if _norm_label(group_title) == "total":
        return ArmBaselineSeverity(
            source_id=source_id,
            group_id=group_id,
            arm_label=group_title,
            arm_role="total",
            arm_agent=None,
            daily_dose=None,
            dose_unit=None,
            loading_dose_value=None,
            phototherapy=False,
            metric=metric,
            value=value,
            param_type=param_type,
            spread=spread,
            dispersion_type=dispersion_type,
            n_analyzed=n_analyzed,
            unit=unit,
            measure_title=measure_title,
            source=source,
        )
    if trial is not None:
        spec = parse_arm(group_title, trial)
        role = spec.role
        agent = spec.agent if role == "active" else None
        dose = _daily_dose(spec.dose_value, spec.frequency) if role == "active" else None
        dose_unit = spec.dose_unit if role == "active" else None
        loading = spec.loading_dose_value if role == "active" else None
        photo = spec.phototherapy
    else:
        role = "unknown"
        agent = None
        dose = None
        dose_unit = None
        loading = None
        photo = False
    return ArmBaselineSeverity(
        source_id=source_id,
        group_id=group_id,
        arm_label=group_title,
        arm_role=role,
        arm_agent=agent,
        daily_dose=dose,
        dose_unit=dose_unit,
        loading_dose_value=loading,
        phototherapy=photo,
        metric=metric,
        value=value,
        param_type=param_type,
        spread=spread,
        dispersion_type=dispersion_type,
        n_analyzed=n_analyzed,
        unit=unit,
        measure_title=measure_title,
        source=source,
    )


def _priority(rec: ArmBaselineSeverity) -> tuple[int, int, int]:
    """Lower tuple wins when deduplicating (source_id, arm_label, metric)."""
    source_rank = 0 if rec.source == "baseline_module" else 1
    param_rank = 0 if (rec.param_type or "").upper() == "MEAN" else 1
    n_rank = -(rec.n_analyzed or 0)
    return (source_rank, param_rank, n_rank)


def parse_ctgov_baseline_severity(
    study: dict[str, Any],
    *,
    trial: JakTrial | None = None,
    include_total: bool = False,
) -> list[ArmBaselineSeverity]:
    """Extract arm-level baseline VASI/BSA measures from a raw CT.gov v2 study."""
    ident = (study.get("protocolSection") or {}).get("identificationModule") or {}
    source_id = _str_or_none(ident.get("nctId")) or (trial.source_id if trial else "")
    if not source_id:
        return []
    conditions = ((study.get("protocolSection") or {}).get("conditionsModule") or {}).get(
        "conditions"
    ) or []
    if conditions and not any("vitiligo" in str(c).lower() for c in conditions):
        return []
    if trial is None:
        trial = jak_record_from_ctgov(study)

    results = study.get("resultsSection") or {}
    candidates: list[ArmBaselineSeverity] = []
    baseline_metrics_seen: set[str] = set()

    # 1. Primary source: BaselineCharacteristicsModule
    bm = results.get("baselineCharacteristicsModule") or {}
    bm_groups = {
        str(g.get("id")): _str_or_none(g.get("title")) or str(g.get("id"))
        for g in bm.get("groups") or []
        if g.get("id") is not None
    }
    bm_denoms = _denom_counts(bm.get("denoms"))
    for measure in bm.get("measures") or []:
        title = _str_or_none(measure.get("title")) or ""
        unit = _str_or_none(measure.get("unitOfMeasure"))
        param_type = (_str_or_none(measure.get("paramType")) or "").upper()
        if param_type not in _CONTINUOUS_PARAMS:
            continue
        metric = classify_baseline_metric(title, unit, allow_change_title=False)
        if metric is None:
            continue
        measure_denoms = _denom_counts(measure.get("denoms")) or bm_denoms
        disp = _str_or_none(measure.get("dispersionType"))
        for cls in measure.get("classes") or []:
            cls_denoms = _denom_counts(cls.get("denoms")) or measure_denoms
            for cat in cls.get("categories") or []:
                for m in cat.get("measurements") or []:
                    gid = str(m.get("groupId"))
                    gtitle = bm_groups.get(gid, gid)
                    if not include_total and _norm_label(gtitle) == "total":
                        continue
                    val = _to_float(m.get("value"))
                    if val is None or val <= 0.0:
                        continue
                    baseline_metrics_seen.add(metric)
                    candidates.append(
                        _build_record(
                            source_id=source_id,
                            trial=trial,
                            group_id=gid,
                            group_title=gtitle,
                            metric=metric,
                            value=val,
                            param_type=param_type,
                            spread=_to_float(m.get("spread")),
                            dispersion_type=disp,
                            n_analyzed=_to_int(cls_denoms.get(gid)),
                            unit=unit,
                            measure_title=title,
                            source="baseline_module",
                        )
                    )

    # 2. Fallback: OutcomeMeasuresModule rows with class_title == "Baseline"
    # Only for metrics absent from BaselineCharacteristicsModule, and never for
    # extension outcomes where "Baseline" may refer to extension re-entry.
    om_module = results.get("outcomeMeasuresModule") or {}
    for om in om_module.get("outcomeMeasures") or []:
        title = _str_or_none(om.get("title")) or ""
        if _EXTENSION_TITLE_RE.search(title):
            continue
        unit = _str_or_none(om.get("unitOfMeasure"))
        param_type = (_str_or_none(om.get("paramType")) or "").upper()
        if param_type not in _CONTINUOUS_PARAMS:
            continue
        metric = classify_baseline_metric(title, unit, allow_change_title=True)
        if metric is None or metric in baseline_metrics_seen:
            continue
        om_groups = {
            str(g.get("id")): _str_or_none(g.get("title")) or str(g.get("id"))
            for g in om.get("groups") or []
            if g.get("id") is not None
        }
        om_denoms = _denom_counts(om.get("denoms"))
        disp = _str_or_none(om.get("dispersionType"))
        for cls in om.get("classes") or []:
            if _norm_label(_str_or_none(cls.get("title")) or "") != "baseline":
                continue
            cls_denoms = _denom_counts(cls.get("denoms")) or om_denoms
            for cat in cls.get("categories") or []:
                for m in cat.get("measurements") or []:
                    gid = str(m.get("groupId"))
                    gtitle = om_groups.get(gid, gid)
                    if not include_total and _norm_label(gtitle) == "total":
                        continue
                    val = _to_float(m.get("value"))
                    if val is None or val <= 0.0:
                        continue
                    candidates.append(
                        _build_record(
                            source_id=source_id,
                            trial=trial,
                            group_id=gid,
                            group_title=gtitle,
                            metric=metric,
                            value=val,
                            param_type=param_type,
                            spread=_to_float(m.get("spread")),
                            dispersion_type=disp,
                            n_analyzed=_to_int(cls_denoms.get(gid)),
                            unit=unit,
                            measure_title=title,
                            source="outcome_baseline",
                        )
                    )

    # Deduplicate by (source_id, normalized arm_label, metric), keeping highest-priority row.
    best: dict[tuple[str, str, str], ArmBaselineSeverity] = {}
    for rec in candidates:
        key = (rec.source_id, _norm_label(rec.arm_label), rec.metric)
        prev = best.get(key)
        if prev is None or _priority(rec) < _priority(prev):
            best[key] = rec
    return sorted(best.values(), key=lambda r: (r.source_id, r.metric, r.group_id, r.arm_label))


def extract_baseline_severity(
    source_ids: Sequence[str] | None = None,
    *,
    include_total: bool = False,
) -> list[ArmBaselineSeverity]:
    """Extract arm-level baseline VASI/BSA severity from ClinicalTrials.gov records in the DB."""
    with Session(get_engine(), expire_on_commit=False) as session:
        stmt = select(Trial).where(
            Trial.source == TrialSourceKind.CTGOV,
            Trial.has_results == True,  # noqa: E712
        )
        if source_ids is not None:
            stmt = stmt.where(Trial.source_id.in_(list(source_ids)))  # type: ignore[attr-defined]
        trials = list(session.exec(stmt).all())

    records: list[ArmBaselineSeverity] = []
    for trial in sorted(trials, key=lambda t: t.source_id):
        study = (trial.raw_metadata or {}).get("study")
        if not study:
            continue
        records.extend(parse_ctgov_baseline_severity(study, include_total=include_total))
    return records


def arm_regimen_key(
    source_id: str,
    active: bool,
    agent: str | None,
    daily_dose: float | None,
    dose_unit: str | None,
    loading_dose: float | None,
    phototherapy: bool,
) -> tuple[Any, ...]:
    """Canonical arm identity matching ``jak_mbma.build_dataset``."""
    return (
        source_id,
        active,
        agent if active else None,
        daily_dose if active else None,
        dose_unit if active else None,
        loading_dose if active else None,
        bool(phototherapy),
    )


def resolve_baseline_severity(
    records: Sequence[ArmBaselineSeverity],
    metric: str,
    *,
    source_id: str,
    arm_label: str,
    active: bool,
    agent: str | None,
    daily_dose: float | None,
    dose_unit: str | None,
    loading_dose: float | None,
    phototherapy: bool,
) -> float | None:
    """Resolve one arm's baseline severity for ``metric`` (exact label, then unique regimen key)."""
    matching = [
        r
        for r in records
        if r.source_id == source_id and r.metric == metric and r.arm_role != "total"
    ]
    if not matching:
        return None
    norm = _norm_label(arm_label)
    exact = [r for r in matching if _norm_label(r.arm_label) == norm]
    if len(exact) == 1:
        return exact[0].value
    target_key = arm_regimen_key(
        source_id, active, agent, daily_dose, dose_unit, loading_dose, phototherapy
    )
    by_regimen = [
        r
        for r in matching
        if r.arm_role in ("active", "placebo")
        and arm_regimen_key(
            r.source_id,
            r.arm_role == "active",
            r.arm_agent,
            r.daily_dose,
            r.dose_unit,
            r.loading_dose_value,
            r.phototherapy,
        )
        == target_key
    ]
    if len(by_regimen) == 1:
        return by_regimen[0].value
    return None


def summarize_baseline_severity(records: Sequence[ArmBaselineSeverity]) -> dict[str, Any]:
    """Coverage summary across trials, arms, metrics, and extraction sources."""
    arm_rows = [r for r in records if r.arm_role != "total"]
    by_metric: dict[str, dict[str, Any]] = {}
    for metric in METRICS:
        sub = [r for r in arm_rows if r.metric == metric]
        if not sub:
            continue
        vals = [r.value for r in sub]
        by_metric[metric] = {
            "trials": sorted({r.source_id for r in sub}),
            "arms": len(sub),
            "min": min(vals),
            "max": max(vals),
            "sources": dict(Counter(r.source for r in sub)),
        }
    return {
        "records": len(arm_rows),
        "trials": sorted({r.source_id for r in arm_rows}),
        "by_metric": by_metric,
    }


_CSV_FIELDS = [f.name for f in fields(ArmBaselineSeverity)]


def write_baseline_severity_csv(records: Sequence[ArmBaselineSeverity], path: Path) -> None:
    """Write arm-level baseline severity records to CSV."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=_CSV_FIELDS)
        writer.writeheader()
        for rec in records:
            row = asdict(rec)
            writer.writerow({k: "" if v is None else v for k, v in row.items()})
