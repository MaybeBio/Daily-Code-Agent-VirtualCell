"""Deterministic registry-grounded clinical trial safety audit (Outcome 4).

Extracts serious adverse events (SAEs), all-cause mortality, and boxed-warning
adverse events of special interest (AESIs: MACE/cardiovascular, thromboembolism,
malignancy, serious infections/herpes zoster) directly from ClinicalTrials.gov
``adverseEventsModule`` records stored in ``data/vitiligo.db``.

Key data-hygiene safeguards:
- Excludes aggregate ``Total`` event groups so participants are never double-counted.
- Separates primary controlled periods from extension / Period-2 / open-label
  re-exposure arms so controlled active-vs-placebo rates remain uncontaminated.
- Preserves each trial's ``frequencyThreshold`` (0% vs 5%) and anchors cross-trial
  summaries strictly on SAEs and deaths, which always carry a mandatory 0% threshold
  on ClinicalTrials.gov.
"""

from __future__ import annotations

import json
import re
import sqlite3
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

# Targeted immunomodulator modality mapping for vitiligo trials with posted AE tables.
MODALITY_BY_NCT: dict[str, tuple[str, str]] = {
    # Topical JAK inhibitors
    "NCT04052425": ("topical_jak", "ruxolitinib cream"),
    "NCT04057573": ("topical_jak", "ruxolitinib cream"),
    "NCT04530344": ("topical_jak", "ruxolitinib cream (LTE)"),
    "NCT03099304": ("topical_jak", "ruxolitinib cream"),
    "NCT04896385": ("topical_jak", "ruxolitinib cream"),
    "NCT02809976": ("topical_jak", "ruxolitinib cream"),
    "NCT05247489": ("topical_jak", "ruxolitinib cream +/- NB-UVB"),
    "NCT05750823": ("topical_jak", "ruxolitinib cream"),
    "NCT03468855": ("topical_jak", "ATI-50002 topical"),
    "NCT04811131": ("topical_jak", "ARQ-252 cream"),
    # Oral JAK inhibitors
    "NCT03715829": ("oral_jak", "ritlecitinib / brepocitinib"),
    "NCT04818346": ("oral_jak", "povorcitinib"),
    "NCT04927975": ("oral_jak", "upadacitinib"),
    # Targeted biologics
    "NCT04338581": ("biologic_targeted", "AMG 714 (anti-IL-15)"),
    "NCT06113328": ("biologic_targeted", "MK-6194 (IL-2 mutein)"),
}

UNCONTROLLED_TRIALS = frozenset({"NCT02809976", "NCT05247489", "NCT05750823", "NCT03468855"})
EXTENSION_ONLY_TRIALS = frozenset({"NCT04530344"})

_TOTAL_RE = re.compile(r"^\s*(total|overall|all\s+participants?)\s*$", re.I)
_PLACEBO_RE = re.compile(r"\b(placebo|vehicle)\b", re.I)
_EXTENSION_ARM_RE = re.compile(
    r"(^\s*ex\b|\b(ext|extension|period\s*2|then\s+|open[- ]label)\b)", re.I
)

AESI_PATTERNS: dict[str, re.Pattern[str]] = {
    "death": re.compile(r"\bdeath\b", re.I),
    "mace_or_cv": re.compile(
        r"\b(myocardial\s+infarction|acute\s+coronary|coronary\s+artery|ischa?emic\s+stroke|"
        r"cerebrovascular|angina\s+pectoris|myocarditis|cardiac\s+arrest)\b",
        re.I,
    ),
    "vte_thromboembolism": re.compile(
        r"\b(pulmonary\s+embol|deep\s+vein\s+thromb|venous\s+thromb|embolism|thrombosis)\b",
        re.I,
    ),
    "malignancy": re.compile(
        r"\b(cancer|carcinoma|lymphoma|melanoma|leuka?emia|sarcoma|neoplasm\s+malignant)\b",
        re.I,
    ),
    "serious_infection_or_zoster": re.compile(
        r"\b(zoster|pneumonia|sepsis|tuberculosis|appendicitis|appendiceal\s+abscess|"
        r"cellulitis|meningitis|opportunistic|hepatitis\s+infectious|covid-19)\b",
        re.I,
    ),
}


@dataclass(frozen=True)
class EventGroupRecord:
    nct_id: str
    modality: str
    agent_label: str
    group_id: str
    group_title: str
    arm_role: str  # "active" | "control"
    exposure_period: str  # "primary_controlled" | "extension_or_uncontrolled"
    deaths_affected: int
    deaths_at_risk: int
    sae_affected: int
    sae_at_risk: int
    other_affected: int
    other_at_risk: int
    frequency_threshold_pct: float | None


@dataclass(frozen=True)
class AesiHit:
    nct_id: str
    modality: str
    agent_label: str
    category: str
    term: str
    group_id: str
    group_title: str
    arm_role: str
    exposure_period: str
    num_affected: int
    num_at_risk: int


def is_total_group(title: str) -> bool:
    """Return True when a CT.gov event group is an aggregate Total row."""
    return bool(_TOTAL_RE.match(title or ""))


def classify_arm_role(title: str) -> str:
    """Classify an event group as active or control (placebo/vehicle).

    Switch arms (e.g. ``Placebo Period 1, Then Upa 11 mg Period 2``) are active
    re-exposure arms rather than pure control arms.
    """
    low = (title or "").lower()
    if "then " in low or "/ mk-6194" in low or "/ ruxolitinib" in low:
        return "active"
    if _PLACEBO_RE.search(low):
        return "control"
    return "active"


def classify_exposure_period(nct_id: str, group_title: str) -> str:
    """Separate primary controlled periods from extension or uncontrolled exposure."""
    if nct_id in UNCONTROLLED_TRIALS or nct_id in EXTENSION_ONLY_TRIALS:
        return "extension_or_uncontrolled"
    if _EXTENSION_ARM_RE.search(group_title or ""):
        return "extension_or_uncontrolled"
    return "primary_controlled"


def classify_aesi_term(term: str) -> list[str]:
    """Return all boxed-warning AESI categories matched by a MedDRA SAE term."""
    return [cat for cat, pat in AESI_PATTERNS.items() if pat.search(term or "")]


def _safe_int(val: Any) -> int:
    if val is None:
        return 0
    try:
        return int(val)
    except (TypeError, ValueError):
        return 0


def _safe_float(val: Any) -> float | None:
    if val is None or val == "":
        return None
    try:
        return float(val)
    except (TypeError, ValueError):
        return None


def extract_trial_safety(
    nct_id: str,
    study: dict[str, Any],
) -> tuple[list[EventGroupRecord], list[AesiHit], dict[str, Any]]:
    """Extract deduplicated arm-level safety rows and AESI SAEs from one CT.gov study."""
    ps = study.get("protocolSection", {})
    rs = study.get("resultsSection", {})
    ae = rs.get("adverseEventsModule") or {}
    modality, agent_label = MODALITY_BY_NCT.get(nct_id, ("other_vitiligo", "other"))
    freq_thresh = _safe_float(ae.get("frequencyThreshold"))

    groups: list[EventGroupRecord] = []
    group_by_id: dict[str, EventGroupRecord] = {}
    for g in ae.get("eventGroups", []):
        title = str(g.get("title") or "").strip()
        if is_total_group(title):
            continue
        gid = str(g.get("id") or "")
        rec = EventGroupRecord(
            nct_id=nct_id,
            modality=modality,
            agent_label=agent_label,
            group_id=gid,
            group_title=title,
            arm_role=classify_arm_role(title),
            exposure_period=classify_exposure_period(nct_id, title),
            deaths_affected=_safe_int(g.get("deathsNumAffected")),
            deaths_at_risk=_safe_int(g.get("deathsNumAtRisk")),
            sae_affected=_safe_int(g.get("seriousNumAffected")),
            sae_at_risk=_safe_int(g.get("seriousNumAtRisk")),
            other_affected=_safe_int(g.get("otherNumAffected")),
            other_at_risk=_safe_int(g.get("otherNumAtRisk")),
            frequency_threshold_pct=freq_thresh,
        )
        groups.append(rec)
        group_by_id[gid] = rec

    aesi_hits: list[AesiHit] = []
    for ev in ae.get("seriousEvents", []):
        term = str(ev.get("term") or "").strip()
        cats = classify_aesi_term(term)
        if not cats:
            continue
        for st_row in ev.get("stats", []):
            affected = _safe_int(st_row.get("numAffected"))
            if affected <= 0:
                continue
            gid = str(st_row.get("groupId") or "")
            grec = group_by_id.get(gid)
            if grec is None:
                continue  # skips excluded Total rows automatically
            for cat in cats:
                aesi_hits.append(
                    AesiHit(
                        nct_id=nct_id,
                        modality=modality,
                        agent_label=agent_label,
                        category=cat,
                        term=term,
                        group_id=gid,
                        group_title=grec.group_title,
                        arm_role=grec.arm_role,
                        exposure_period=grec.exposure_period,
                        num_affected=affected,
                        num_at_risk=_safe_int(st_row.get("numAtRisk")) or grec.sae_at_risk,
                    )
                )

    trial_meta = {
        "nct_id": nct_id,
        "title": ps.get("identificationModule", {}).get("briefTitle", ""),
        "status": ps.get("statusModule", {}).get("overallStatus", ""),
        "phases": ps.get("designModule", {}).get("phases", []),
        "modality": modality,
        "agent_label": agent_label,
        "frequency_threshold_pct": freq_thresh,
        "n_event_groups_dedup": len(groups),
        "n_serious_event_terms": len(ae.get("seriousEvents", [])),
        "n_other_event_terms": len(ae.get("otherEvents", [])),
    }
    return groups, aesi_hits, trial_meta


def summarize_groups(
    groups: list[EventGroupRecord],
    *,
    modality: str,
    exposure_period: str,
    arm_role: str,
) -> dict[str, Any]:
    """Pool deaths and SAEs for one (modality, exposure_period, arm_role) slice."""
    subset = [
        g
        for g in groups
        if g.modality == modality
        and g.exposure_period == exposure_period
        and g.arm_role == arm_role
    ]
    n_trials = len({g.nct_id for g in subset})
    sae_aff = sum(g.sae_affected for g in subset)
    sae_risk = sum(g.sae_at_risk for g in subset)
    deaths_aff = sum(g.deaths_affected for g in subset)
    deaths_risk = sum(g.deaths_at_risk for g in subset)
    return {
        "modality": modality,
        "exposure_period": exposure_period,
        "arm_role": arm_role,
        "n_trials": n_trials,
        "n_arms": len(subset),
        "sae_affected": sae_aff,
        "sae_at_risk": sae_risk,
        "sae_rate_pct": round(sae_aff / sae_risk * 100.0, 2) if sae_risk else 0.0,
        "deaths_affected": deaths_aff,
        "deaths_at_risk": deaths_risk,
    }


def audit_vitiligo_safety_db(db_path: Path) -> dict[str, Any]:
    """Run the complete deterministic CT.gov safety audit across all vitiligo trials."""
    con = sqlite3.connect(db_path)
    try:
        rows = con.execute(
            "SELECT source_id, raw_metadata FROM trials WHERE source = 'CTGOV' ORDER BY source_id"
        ).fetchall()
    finally:
        con.close()

    all_groups: list[EventGroupRecord] = []
    all_aesi: list[AesiHit] = []
    trials_meta: list[dict[str, Any]] = []

    for sid, raw_s in rows:
        if not raw_s:
            continue
        raw = json.loads(raw_s)
        study = raw.get("study", raw)
        conds = " ".join(
            study.get("protocolSection", {}).get("conditionsModule", {}).get("conditions", [])
        ).lower()
        if "vitiligo" not in conds:
            continue
        ae = study.get("resultsSection", {}).get("adverseEventsModule")
        if not ae or not ae.get("eventGroups"):
            continue
        grps, hits, meta = extract_trial_safety(str(sid), study)
        all_groups.extend(grps)
        all_aesi.extend(hits)
        trials_meta.append(meta)

    modalities = ("topical_jak", "oral_jak", "biologic_targeted", "other_vitiligo")
    periods = ("primary_controlled", "extension_or_uncontrolled")
    roles = ("active", "control")

    pooled_summary = [
        summarize_groups(all_groups, modality=m, exposure_period=p, arm_role=r)
        for m in modalities
        for p in periods
        for r in roles
    ]
    pooled_summary = [row for row in pooled_summary if row["n_arms"] > 0]

    aesi_counts: dict[str, dict[str, int]] = {}
    for hit in all_aesi:
        bucket = aesi_counts.setdefault(hit.modality, {})
        bucket[hit.category] = bucket.get(hit.category, 0) + hit.num_affected

    return {
        "generated_at": datetime.now(UTC).isoformat(),
        "source": "ClinicalTrials.gov adverseEventsModule via data/vitiligo.db",
        "n_vitiligo_trials_with_posted_ae": len(trials_meta),
        "n_targeted_immunomodulator_trials": sum(
            1 for t in trials_meta if t["modality"] != "other_vitiligo"
        ),
        "pooled_summary": pooled_summary,
        "aesi_counts_by_modality": aesi_counts,
        "aesi_serious_events": [asdict(h) for h in all_aesi],
        "trials": trials_meta,
        "event_groups": [asdict(g) for g in all_groups],
    }
