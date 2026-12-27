"""Deterministic audit of disease-activity and spread endpoints in registered vitiligo trials.

Operationalizes the transparent outcome-matching rule documented in
``docs/spread/README.md`` across all registered vitiligo trials (ClinicalTrials.gov,
EU CTIS, WHO ICTRP, ISRCTN; excluding publication-only stubs).
"""

from __future__ import annotations

import json
import re
from dataclasses import asdict, dataclass
from typing import Any

from sqlmodel import Session, select

from vitiligo.storage import Trial, TrialSourceKind, get_engine

ACTIVITY_PATTERNS: dict[str, re.Pattern[str]] = {
    "stabilization_arrest": re.compile(
        r"stabiliz|arrest|halt(?:ed|ing)?\s+(?:disease\s+)?progress|"
        r"stop(?:ping|ped)?\s+(?:disease\s+)?(?:spread|progress)|"
        r"no\s+new\s+lesion|absence\s+of\s+new\s+lesion|"
        r"new\s+(?:or\s+enlarging\s+)?lesion|"
        r"no\s+increase\s+in\s+(?:extent|bsa|lesion)|"
        r"disease\s+progression|progression\s+of\s+(?:disease|vitiligo)|"
        r"spreading\s+score|active\s+spread",
        re.IGNORECASE,
    ),
    "VIDA": re.compile(r"\bvida\b|vitiligo\s+disease\s+activity", re.IGNORECASE),
    "VSAS": re.compile(r"\bvsas\b|vitiligo\s+signs\s+of\s+activity", re.IGNORECASE),
    "VETF": re.compile(r"\bvetf\b|vitiligo\s+european\s+task\s+force", re.IGNORECASE),
}

# Excludes purely formulation/mechanical uses of "stabilization" or mRNA stability
_BIOMARKER_STABILITY_GUARD = re.compile(
    r"mRNA\s+stabiliz|destabiliz|tristetraprolin|stabiliz\w*\s+of\s+(?:the\s+)?(?:formulation|emulsion|cream|gel)",
    re.IGNORECASE,
)


@dataclass(frozen=True)
class ActivityTrialRecord:
    """One registered vitiligo trial with a disease-activity or spread outcome."""

    source_id: str
    source: str
    study_type: str
    interventional: bool
    has_results: bool
    title: str
    primary_categories: tuple[str, ...]
    secondary_categories: tuple[str, ...]
    all_categories: tuple[str, ...]


def _serialize_outcomes(outcomes: Any) -> str:
    if not outcomes:
        return ""
    if isinstance(outcomes, str):
        return outcomes
    return json.dumps(outcomes, ensure_ascii=False)


def _match_categories(text: str) -> tuple[str, ...]:
    if not text:
        return ()
    cleaned = _BIOMARKER_STABILITY_GUARD.sub("", text)
    found = [name for name, pat in ACTIVITY_PATTERNS.items() if pat.search(cleaned)]
    return tuple(sorted(found))


def is_vitiligo_trial_row(trial: Trial) -> bool:
    """Return True if a Trial record is a vitiligo study."""
    conds = " ".join(trial.conditions or [])
    blob = f"{trial.brief_title or ''} {trial.official_title or ''} {conds}".lower()
    return "vitiligo" in blob


def is_interventional_trial(study_type: str | None) -> bool:
    """Return True for interventional trial records (excluding observational/expanded access)."""
    st = (study_type or "").strip().upper()
    if not st:
        return False
    if "OBSERVATIONAL" in st or "EXPANDED" in st:
        return False
    return "INTERVENTION" in st or st in {"CT", "CLINICAL TRIAL"}


def classify_trial_activity(trial: Trial) -> ActivityTrialRecord | None:
    """Classify a single registered vitiligo trial's activity/spread outcomes."""
    pri_text = _serialize_outcomes(trial.primary_outcomes)
    sec_text = _serialize_outcomes(trial.secondary_outcomes)
    p_cats = _match_categories(pri_text)
    s_cats = _match_categories(sec_text)
    all_cats = tuple(sorted(set(p_cats) | set(s_cats)))
    if not all_cats:
        return None
    src = trial.source.value if isinstance(trial.source, TrialSourceKind) else str(trial.source)
    return ActivityTrialRecord(
        source_id=trial.source_id,
        source=src,
        study_type=trial.study_type or "",
        interventional=is_interventional_trial(trial.study_type),
        has_results=bool(trial.has_results),
        title=trial.brief_title or trial.official_title or "",
        primary_categories=p_cats,
        secondary_categories=s_cats,
        all_categories=all_cats,
    )


def summarize_activity_records(
    total_vitiligo: int,
    total_interventional: int,
    records: list[ActivityTrialRecord],
) -> dict[str, Any]:
    """Compute summary counts over a list of ActivityTrialRecord items."""
    inter = [r for r in records if r.interventional]
    obs = [r for r in records if not r.interventional]
    by_cat_inter = {
        cat: sum(1 for r in inter if cat in r.all_categories) for cat in ACTIVITY_PATTERNS
    }
    by_cat_all = {
        cat: sum(1 for r in records if cat in r.all_categories) for cat in ACTIVITY_PATTERNS
    }
    return {
        "total_registered_vitiligo": total_vitiligo,
        "total_interventional_vitiligo": total_interventional,
        "activity_trials_all": len(records),
        "activity_trials_interventional": len(inter),
        "activity_trials_observational_or_other": len(obs),
        "interventional_share_pct": round(100.0 * len(inter) / max(total_interventional, 1), 1),
        "interventional_primary": sum(1 for r in inter if r.primary_categories),
        "interventional_secondary": sum(1 for r in inter if r.secondary_categories),
        "interventional_with_posted_results": [r.source_id for r in inter if r.has_results],
        "by_category_interventional": by_cat_inter,
        "by_category_all": by_cat_all,
    }


def audit_spread_endpoints() -> dict[str, Any]:
    """Audit spread/disease-activity endpoints across all registered vitiligo trials in SQLite."""
    with Session(get_engine(), expire_on_commit=False) as session:
        all_trials = list(
            session.exec(select(Trial).where(Trial.source != TrialSourceKind.PUBLICATION)).all()
        )

    vit = [t for t in all_trials if is_vitiligo_trial_row(t)]
    ctgov = [t for t in vit if t.source == TrialSourceKind.CTGOV]

    all_recs = [rec for t in vit if (rec := classify_trial_activity(t)) is not None]
    ctgov_recs = [rec for t in ctgov if (rec := classify_trial_activity(t)) is not None]

    return {
        "all_registries": summarize_activity_records(
            total_vitiligo=len(vit),
            total_interventional=sum(1 for t in vit if is_interventional_trial(t.study_type)),
            records=all_recs,
        ),
        "ctgov": summarize_activity_records(
            total_vitiligo=len(ctgov),
            total_interventional=sum(1 for t in ctgov if is_interventional_trial(t.study_type)),
            records=ctgov_recs,
        ),
        "interventional_records": [
            asdict(r)
            for r in sorted(all_recs, key=lambda x: (x.source, x.source_id))
            if r.interventional
        ],
    }
