"""Deterministic vitiligo clinical-trial eligibility matcher and global access audit.

Builds a strictly registry-grounded dataset of open-to-enrollment vitiligo clinical
trials (``Recruiting`` and ``Not yet recruiting``, plus EU-only CTIS trials authorised
to start) with:

- Zero cross-registry double counting (merges EU CTIS / ISRCTN / DRKS / ICTRP copies
  with canonical ClinicalTrials.gov records when they share an identifier, protocol
  code, or exact title, and never promotes a trial whose CTGov twin is already closed).
- Exact structured age-bound parsing (explicitly handling ``65+``, ``0 N/A (No limit)``,
  ``no limit``, ``>= 12age old``, EU CTIS ``ageGroup`` enums, and never silently
  excluding trials whose age range is unspecified).
- Negation- and section-aware eligibility parsing separating ``Inclusion Criteria``
  from ``Exclusion Criteria`` so a non-segmental trial that *excludes* segmental
  vitiligo is never tagged as enrolling segmental patients.
- Site-level recruitment hygiene (excludes individual ``COMPLETED`` / ``WITHDRAWN`` /
  ``TERMINATED`` / ``ACTIVE_NOT_RECRUITING`` facilities from open recruiting sites).
- Registry freshness transparency flagging old pre-2024 un-updated ``RECRUITING``
  records so patients and clinicians verify live enrollment directly on the registry.

Strictly informational registry indexing — intentionally decoupled from preclinical
drug-repurposing rankings and knowledge-graph predictions.
"""

from __future__ import annotations

import html
import re
from collections import Counter
from collections.abc import Iterable, Sequence
from typing import Any

from vitiligo.storage import Trial
from vitiligo.trials.explorer import (
    OBSERVATIONAL,
    TREATMENT_GROUPS,
    _same_trial_key,
    in_explorer,
    is_treatment_study,
    iso_date,
    phase_label,
    record_url,
    registry_of,
    status_label,
    treatment_groups,
    treatment_text,
)
from vitiligo.trials.relevance import is_registered

# ------------------------------------------------------------------ normalization

COUNTRY_ALIASES: dict[str, str] = {
    "Turkey (Türkiye)": "Turkey",
    "Türkiye": "Turkey",
    "Korea, Republic of": "South Korea",
    "Republic of Korea": "South Korea",
    "United States of America": "United States",
    "USA": "United States",
    "UK": "United Kingdom",
    "Iran, Islamic Republic of": "Iran",
    "Taiwan, Province of China": "Taiwan",
    "Russian Federation": "Russia",
    "Viet Nam": "Vietnam",
    "Hong Kong SAR": "Hong Kong",
}

COUNTRY_TO_REGION: dict[str, str] = {
    # North America
    "United States": "North America",
    "Canada": "North America",
    "Puerto Rico": "North America",
    # Europe
    "Austria": "Europe",
    "Belgium": "Europe",
    "Bulgaria": "Europe",
    "Croatia": "Europe",
    "Czechia": "Europe",
    "Czech Republic": "Europe",
    "Denmark": "Europe",
    "Estonia": "Europe",
    "Finland": "Europe",
    "France": "Europe",
    "Germany": "Europe",
    "Greece": "Europe",
    "Hungary": "Europe",
    "Ireland": "Europe",
    "Italy": "Europe",
    "Latvia": "Europe",
    "Lithuania": "Europe",
    "Malta": "Europe",
    "Netherlands": "Europe",
    "Norway": "Europe",
    "Poland": "Europe",
    "Portugal": "Europe",
    "Romania": "Europe",
    "Russia": "Europe",
    "Serbia": "Europe",
    "Slovakia": "Europe",
    "Slovenia": "Europe",
    "Spain": "Europe",
    "Sweden": "Europe",
    "Switzerland": "Europe",
    "Ukraine": "Europe",
    "United Kingdom": "Europe",
    # East & Southeast Asia
    "China": "East & Southeast Asia",
    "Hong Kong": "East & Southeast Asia",
    "Indonesia": "East & Southeast Asia",
    "Japan": "East & Southeast Asia",
    "Malaysia": "East & Southeast Asia",
    "Philippines": "East & Southeast Asia",
    "Singapore": "East & Southeast Asia",
    "South Korea": "East & Southeast Asia",
    "Taiwan": "East & Southeast Asia",
    "Thailand": "East & Southeast Asia",
    "Vietnam": "East & Southeast Asia",
    # South Asia
    "Bangladesh": "South Asia",
    "India": "South Asia",
    "Nepal": "South Asia",
    "Pakistan": "South Asia",
    "Sri Lanka": "South Asia",
    # Middle East & North Africa
    "Egypt": "Middle East & North Africa",
    "Iran": "Middle East & North Africa",
    "Iraq": "Middle East & North Africa",
    "Israel": "Middle East & North Africa",
    "Jordan": "Middle East & North Africa",
    "Kuwait": "Middle East & North Africa",
    "Lebanon": "Middle East & North Africa",
    "Morocco": "Middle East & North Africa",
    "Oman": "Middle East & North Africa",
    "Qatar": "Middle East & North Africa",
    "Saudi Arabia": "Middle East & North Africa",
    "Tunisia": "Middle East & North Africa",
    "Turkey": "Middle East & North Africa",
    "United Arab Emirates": "Middle East & North Africa",
    # Latin America & Caribbean
    "Argentina": "Latin America & Caribbean",
    "Brazil": "Latin America & Caribbean",
    "Chile": "Latin America & Caribbean",
    "Colombia": "Latin America & Caribbean",
    "Cuba": "Latin America & Caribbean",
    "Mexico": "Latin America & Caribbean",
    "Peru": "Latin America & Caribbean",
    # Sub-Saharan Africa
    "Ghana": "Sub-Saharan Africa",
    "Kenya": "Sub-Saharan Africa",
    "Nigeria": "Sub-Saharan Africa",
    "South Africa": "Sub-Saharan Africa",
    # Oceania
    "Australia": "Oceania",
    "New Zealand": "Oceania",
}

CLOSED_SITE_STATUSES = frozenset(
    {
        "COMPLETED",
        "WITHDRAWN",
        "TERMINATED",
        "SUSPENDED",
        "ACTIVE_NOT_RECRUITING",
        "NOT_RECRUITING",
    }
)

OPEN_ENROLLMENT_STATUSES = frozenset({"Recruiting", "Not yet recruiting"})
ACTIVE_CLOSED_ENROLLMENT_STATUSES = frozenset({"Active, not recruiting", "Enrolling by invitation"})

# Minimum year for considering an un-dated / old registry record recently active
RECENT_CUTOFF_YEAR = "2024"


def normalize_country(name: str | None) -> str | None:
    """Canonicalize country names consistently across registries and site objects."""
    if not name:
        return None
    cleaned = " ".join(html.unescape(str(name)).split()).strip()
    if not cleaned:
        return None
    return COUNTRY_ALIASES.get(cleaned, cleaned)


def region_of_country(country: str) -> str:
    """Map a normalized country name to a standard geographic region."""
    return COUNTRY_TO_REGION.get(country, "Other / Unmapped")


def _clean_text(text: str | None) -> str:
    if not text:
        return ""
    return " ".join(html.unescape(str(text)).split()).strip()


def _norm_title(text: str | None) -> str:
    return re.sub(r"[^a-z0-9]+", " ", html.unescape(text or "").lower()).strip()


# ------------------------------------------------------------------ age parsing

_NO_LIMIT_RE = re.compile(
    r"^(?:no\s*limit|not\s*applicable|n/?a|none|0\s+n/?a(?:\s*\(no\s*limit\))?|n/?a\s*\(no\s*limit\)|unlimited)$",
    re.IGNORECASE,
)
_AGE_NUM_RE = re.compile(
    r"(?:>=|<=|>|<|≥|≤)?\s*(\d+(?:\.\d+)?)\s*(\+)?\s*(year(?:s|-old|\(s\))?|yr(?:s)?|month(?:s|\(s\))?|week(?:s|\(s\))?|day(?:s|\(s\))?|age\s*old)?",
    re.IGNORECASE,
)


def parse_age_bound(raw: str | None, *, is_max: bool) -> tuple[float | None, str]:
    """Parse a structured registry age bound into ``(years, kind)``.

    ``kind`` is one of ``"exact"``, ``"no_limit"``, or ``"unspecified"``.
    Handles real-world registry quirks safely:
    - ``"65+"`` as ``maximum_age`` means **no upper limit** (``(None, "no_limit")``).
    - ``"0 N/A (No limit)"`` means **no limit** (never parsed as ``0`` years).
    - ``">= 12age old"``, ``"15years-old"``, ``"18 Year(s)"``, ``"6 Months"`` -> exact years.
    """
    text = _clean_text(raw)
    if not text or text in {"-", "--", "unknown", "not stated"}:
        return None, "unspecified"
    if _NO_LIMIT_RE.fullmatch(text):
        return None, "no_limit"
    if is_max and ("no limit" in text.lower() or text.endswith("+")):
        return None, "no_limit"

    m = _AGE_NUM_RE.search(text)
    if not m:
        return None, "unspecified"
    val = float(m.group(1))
    unit = (m.group(3) or "year").lower()
    if unit.startswith("month"):
        years = round(val / 12.0, 2)
    elif unit.startswith("week"):
        years = round(val / 52.1775, 2)
    elif unit.startswith("day"):
        years = round(val / 365.25, 3)
    else:
        years = round(val, 2)
    return years, "exact"


def parse_euctis_age_group(age_group: str | None) -> tuple[float | None, str, float | None, str]:
    """Derive exact structured age bounds from EMA EU CTIS ``ageGroup`` tokens."""
    text = _clean_text(age_group).lower()
    if not text:
        return None, "unspecified", None, "unspecified"
    has_child = "0-17" in text or "under 18" in text or "adolescent" in text or "children" in text
    has_adult = "18-64" in text
    has_elder = "65+" in text
    if not (has_child or has_adult or has_elder):
        return None, "unspecified", None, "unspecified"

    min_y: float | None = 0.0 if has_child else (18.0 if has_adult else 65.0)
    if has_elder:
        return min_y, "exact", None, "no_limit"
    if has_adult:
        return min_y, "exact", 64.0, "exact"
    return 0.0, "exact", 17.0, "exact"


def format_age_range(
    min_years: float | None,
    min_kind: str,
    max_years: float | None,
    max_kind: str,
) -> str:
    """Human-readable age eligibility label."""

    def _fmt(v: float) -> str:
        return str(int(v)) if v.is_integer() else f"{v:g}"

    if min_years is not None and max_years is not None:
        return f"{_fmt(min_years)}\u2013{_fmt(max_years)} years"
    if min_years is not None and max_kind == "no_limit":
        return f"{_fmt(min_years)}+ years"
    if min_years is not None:
        return f"{_fmt(min_years)}+ years (upper bound unstated)"
    if max_years is not None:
        return f"Up to {_fmt(max_years)} years"
    if min_kind == "no_limit" and max_kind == "no_limit":
        return "All ages (no limit)"
    if min_kind == "no_limit":
        return "No minimum age"
    return "Age not specified in registry"


# -------------------------------------------------------- eligibility parsing

_EXCLUSION_SPLIT_RE = re.compile(
    r"(?im)(?:^|\n)\s*(?:(?:key|main|general|major)\s+)?exclusion(?:\s+criteria)?\s*:?"
    r"|\b(?:key|main|general|major)?\s*exclusion\s+criteria\s*:",
)
_NON_SEGMENTAL_RE = re.compile(r"\bnon[\s-]+segmental\b", re.IGNORECASE)
_SEGMENTAL_RE = re.compile(r"\bsegmental\b", re.IGNORECASE)
_INLINE_SEG_EXCL_RE = re.compile(
    r"\b(?:exclud(?:ing|ed|es)?|except|other\s+than|not|without|no)\s+(?:patients?\s+with\s+)?segmental\b",
    re.IGNORECASE,
)
_ALL_TYPES_RE = re.compile(
    r"\b(?:all\s+types\s+of\s+vitiligo|any\s+(?:type|subtype|form)\s+of\s+vitiligo|"
    r"(?:segmental\s+(?:and|or)\s+nonsegmental|nonsegmental\s+(?:and|or)\s+segmental))\b",
    re.IGNORECASE,
)
_STABLE_INC_RE = re.compile(
    r"\b(?:stable\s+(?:nonsegmental\s+|segmental\s+|localized\s+|focal\s+|generalized\s+)?vitiligo|"
    r"stable\s+(?:disease|lesions?|patches?)|clinically\s+stable|"
    r"vitiligo\s+(?:that\s+has\s+been\s+|must\s+be\s+)?stable\b|"
    r"stability\s+criteria|stable\s+for\s+(?:at\s+least|more\s+than|>=|>|≥)|"
    r"stable\s+more\s+than\s+\d)\b",
    re.IGNORECASE,
)
_ACTIVE_NEGATED_RE = re.compile(
    r"\b(?:no|not|non|without|absence\s+of|free\s+of|excluding|except)\s*[\s-]*"
    r"(?:active|progressive|rapidly\s+progress(?:ing|ive)|unstable|disease\s+progression|new\s+lesions)\b",
    re.IGNORECASE,
)
_ACTIVE_INC_RE = re.compile(
    r"\b(?:(?:active|progressive|advancing|rapidly\s+progress(?:ing|ive)|unstable)\s+"
    r"(?:nonsegmental\s+|segmental\s+|generalized\s+)?vitiligo|"
    r"(?:active|progressive)\s+phase\s+of\s+vitiligo|"
    r"active\s*/\s*progressive\s+vitiligo|"
    r"vitiligo\s+(?:in\s+the\s+)?(?:active|progressive)\s+(?:stage|phase))\b",
    re.IGNORECASE,
)
_ACTIVE_EXC_RE = re.compile(
    r"\b(?:active|progressive|unstable|rapidly\s+progress(?:ing|ive))\s+"
    r"(?:nonsegmental\s+|segmental\s+|generalized\s+)?vitiligo\b",
    re.IGNORECASE,
)
_STABLE_EXC_RE = re.compile(
    r"\b(?:completely\s+)?stable\s+(?:nonsegmental\s+|segmental\s+|generalized\s+)?vitiligo\b",
    re.IGNORECASE,
)


def split_eligibility_sections(eligibility: str | None) -> tuple[str, str]:
    """Split eligibility text into ``(inclusion_text, exclusion_text)`` deterministically."""
    raw = html.unescape(eligibility or "").strip()
    if not raw:
        return "", ""
    parts = _EXCLUSION_SPLIT_RE.split(raw, maxsplit=1)
    inc = parts[0].strip()
    exc = parts[1].strip() if len(parts) > 1 else ""
    return inc, exc


def parse_eligibility_profile(title: str, eligibility: str | None) -> dict[str, Any]:
    """Parse vitiligo subtype & disease-activity restrictions conservatively.

    Returns ``subtype`` in ``{"non_segmental", "segmental", "both", "unspecified"}``
    and ``activity`` in ``{"stable", "active_progressive", "both", "unspecified"}``
    plus clean inclusion/exclusion excerpts for clinician/patient inspection.
    """
    inc_raw, exc_raw = split_eligibility_sections(eligibility)
    # Normalize "non- segmental" / "non-segmental" -> "nonsegmental" BEFORE checking "segmental"
    inc_norm = _NON_SEGMENTAL_RE.sub("nonsegmental", f"{title}\n{inc_raw}")
    exc_norm = _NON_SEGMENTAL_RE.sub("nonsegmental", exc_raw)

    has_nsv_inc = "nonsegmental" in inc_norm.lower()
    inline_seg_excl = bool(_INLINE_SEG_EXCL_RE.search(inc_norm))
    seg_in_exc = bool(_SEGMENTAL_RE.search(exc_norm))
    seg_excluded = seg_in_exc or inline_seg_excl

    # Strip explicit inline-excluded segmental clauses before testing positive segmental inclusion
    inc_wo_excl = _INLINE_SEG_EXCL_RE.sub(" ", inc_norm)
    has_seg_inc = bool(_SEGMENTAL_RE.search(inc_wo_excl))
    all_types = bool(_ALL_TYPES_RE.search(inc_wo_excl))

    if all_types or (has_nsv_inc and has_seg_inc and not seg_excluded):
        subtype = "both"
    elif has_seg_inc and not seg_excluded and not has_nsv_inc:
        subtype = "segmental"
    elif has_nsv_inc or seg_excluded:
        subtype = "non_segmental"
    else:
        subtype = "unspecified"

    # Disease activity (strip negated active/progressive phrases in inclusion text first)
    inc_act_clean = _ACTIVE_NEGATED_RE.sub(" ", inc_norm)
    stable_inc = bool(_STABLE_INC_RE.search(inc_norm))
    active_inc = bool(_ACTIVE_INC_RE.search(inc_act_clean))
    active_exc = bool(_ACTIVE_EXC_RE.search(exc_norm))
    stable_exc = bool(_STABLE_EXC_RE.search(exc_norm))

    if stable_inc and active_inc and not active_exc and not stable_exc:
        activity = "both"
    elif stable_inc and not active_inc:
        activity = "stable"
    elif active_inc and not stable_inc:
        activity = "active_progressive"
    elif active_exc and not stable_exc:
        activity = "stable"
    else:
        activity = "unspecified"

    inc_excerpt = _clean_text(re.sub(r"(?i)^inclusion\s+criteria\s*:?\s*", "", inc_raw))
    if len(inc_excerpt) > 360:
        inc_excerpt = inc_excerpt[:360].rsplit(" ", 1)[0].rstrip(" ,;:.") + "…"

    return {
        "subtype": subtype,
        "activity": activity,
        "inclusion_excerpt": inc_excerpt or None,
        "has_exclusion_section": bool(exc_raw),
    }


# --------------------------------------------------------------- sex & freshness


def normalize_sex(raw: str | None) -> str:
    text = _clean_text(raw).lower()
    if not text or text in {"-", "unknown", "not stated"}:
        return "All / Unspecified"
    if "female" in text and "male" in text:
        return "All"
    if text in {"all", "both"}:
        return "All"
    if text == "female":
        return "Female only"
    if text == "male":
        return "Male only"
    return "All / Unspecified"


def _euctis_last_updated(trial: Trial) -> str | None:
    if trial.source.value != "euctr":
        return None
    s = (trial.raw_metadata or {}).get("search") or {}
    return iso_date(s.get("lastUpdated")) or iso_date(s.get("lastPublicationUpdate"))


def _classify_freshness(
    *,
    last_updated: str | None,
    start: str | None,
    completion: str | None,
    snapshot_date: str,
) -> tuple[str, str | None]:
    """Flag un-updated pre-2024 recruiting records transparently."""
    snap_ym = snapshot_date[:7]
    if last_updated and last_updated[:4] >= RECENT_CUTOFF_YEAR:
        return "recent", None
    if completion and len(completion) >= 7 and completion[:7] >= snap_ym:
        return "recent", None
    if last_updated is None and start and start[:4] >= RECENT_CUTOFF_YEAR:
        return "recent", None

    ref = last_updated or start
    if ref:
        return (
            "verify_stale",
            f"Registry record not updated since {ref} — verify live recruitment on the official registry",
        )
    return (
        "verify_stale",
        "Registry update date not stated — verify live recruitment on the official registry",
    )


# ----------------------------------------------------------- site extraction


def extract_sites(trial: Trial, copy: Trial | None) -> tuple[list[dict[str, Any]], int, list[str]]:
    """Return ``(open_sites, closed_site_count, site_countries)`` with site-level hygiene."""
    raw_locs = trial.locations or (copy.locations if copy else None) or []
    open_sites: list[dict[str, Any]] = []
    closed_count = 0
    seen: set[tuple[str, str, str, str]] = set()
    site_countries: list[str] = []

    for loc in raw_locs:
        if not isinstance(loc, dict):
            continue
        raw_st = (str(loc.get("status") or "")).strip().upper()
        if raw_st in CLOSED_SITE_STATUSES:
            closed_count += 1
            continue
        country = normalize_country(loc.get("country"))
        city = _clean_text(loc.get("city")) or None
        state = _clean_text(loc.get("state")) or None
        facility = _clean_text(loc.get("facility")) or None
        if not (country or city or facility):
            continue
        key = (
            (facility or "").lower(),
            (city or "").lower(),
            (state or "").lower(),
            (country or "").lower(),
        )
        if key in seen:
            continue
        seen.add(key)
        if country and country not in site_countries:
            site_countries.append(country)
        site_st = (
            "Recruiting"
            if raw_st == "RECRUITING"
            else ("Not yet recruiting" if raw_st == "NOT_YET_RECRUITING" else "Unspecified")
        )
        entry: dict[str, Any] = {
            "facility": facility,
            "city": city,
            "state": state,
            "country": country,
            "status": site_st,
        }
        open_sites.append({k: v for k, v in entry.items() if v is not None})

    return open_sites, closed_count, site_countries


# -------------------------------------------------- cross-registry dedup & build


def _deduplicate_primary_pairs(trials: Iterable[Trial]) -> list[tuple[Trial, Trial | None]]:
    """Mirror ``explorer_rows`` primary+ICTRP pairing for every in-explorer trial."""
    chosen = [t for t in trials if in_explorer(t)]
    by_key: dict[str, list[Trial]] = {}
    for t in chosen:
        key = _same_trial_key(t.source_id) if is_registered(t) else f"pub:{t.source_id}"
        by_key.setdefault(key, []).append(t)
    pairs: list[tuple[Trial, Trial | None]] = []
    for copies in by_key.values():
        copies.sort(key=lambda x: x.source.value == "ictrp")
        pairs.append((copies[0], copies[1] if len(copies) > 1 else None))
    return pairs


def _find_ctgov_twins(
    pairs: Sequence[tuple[Trial, Trial | None]],
) -> dict[str, str]:
    """Map non-CTGov source_id -> canonical CTGov source_id via title or protocol code."""
    ctgov_trials = [p for p, _ in pairs if p.source.value == "ctgov"]
    by_title: dict[str, list[str]] = {}
    by_prefix65: dict[str, list[tuple[str, set[str]]]] = {}
    ctgov_raw_blobs: list[tuple[str, str]] = []
    for g in ctgov_trials:
        g_ctries = {nc for co in (g.countries or []) if (nc := normalize_country(co)) is not None}
        for raw in (g.brief_title, g.official_title):
            nt = _norm_title(raw)
            if len(nt) >= 35:
                by_title.setdefault(nt, []).append(g.source_id)
            if len(nt) >= 65:
                by_prefix65.setdefault(nt[:65], []).append((g.source_id, g_ctries))
        ctgov_raw_blobs.append((g.source_id, str(g.raw_metadata or "")))

    mapping: dict[str, str] = {}
    for p, _ in pairs:
        if p.source.value == "ctgov" or not is_registered(p):
            continue
        p_ctries = {nc for co in (p.countries or []) if (nc := normalize_country(co)) is not None}
        matched_nct: str | None = None
        for raw in (p.brief_title, p.official_title):
            nt = _norm_title(raw)
            if nt in by_title:
                matched_nct = by_title[nt][0]
                break
            if len(nt) >= 65 and nt[:65] in by_prefix65:
                for cand_nct, cand_ctries in by_prefix65[nt[:65]]:
                    if not p_ctries or not cand_ctries or (p_ctries & cand_ctries):
                        matched_nct = cand_nct
                        break
                if matched_nct:
                    break
        if matched_nct is None and p.source.value == "euctr":
            s = (p.raw_metadata or {}).get("search") or {}
            short = _clean_text(s.get("shortTitle"))
            # Avoid matching generic CT numbers onto themselves; require alphanumeric protocol token >= 5 chars
            if short and len(short) >= 5 and short != p.source_id:
                for nct_id, blob in ctgov_raw_blobs:
                    if short in blob:
                        matched_nct = nct_id
                        break
        if matched_nct:
            mapping[p.source_id] = matched_nct
    return mapping


def _is_eu_only_open_ctis(trial: Trial) -> tuple[bool, str | None]:
    """True when an EU-only CTIS record is genuinely open to new external enrollment."""
    if trial.source.value != "euctr":
        return False, None
    s = (trial.raw_metadata or {}).get("search") or {}
    ct_status = s.get("ctStatus")
    title_l = f"{trial.brief_title or ''} {trial.official_title or ''}".lower()
    if (
        "rollover" in title_l
        or "previously enrolled" in title_l
        or "long-term extension" in title_l
    ):
        return False, None
    if ct_status == 4:
        return True, "Recruiting"
    if ct_status == 2:
        return True, "Not yet recruiting"
    return False, None


def build_trial_finder_payload(trials: Sequence[Trial]) -> dict[str, Any]:
    """Build the complete open-enrollment Trial Finder payload and global geography audit."""
    pairs = _deduplicate_primary_pairs(trials)
    pair_by_id = {p.source_id: (p, c) for p, c in pairs}
    twin_to_ctgov = _find_ctgov_twins(pairs)

    # Reverse index: CTGov id -> list of linked non-CTGov twins (EU CTIS, DRKS, etc.)
    ctgov_linked: dict[str, list[Trial]] = {}
    for twin_id, nct_id in twin_to_ctgov.items():
        ctgov_linked.setdefault(nct_id, []).append(pair_by_id[twin_id][0])

    newest = max(t.retrieved_at for t in trials if in_explorer(t))
    snapshot_date = newest.date().isoformat()

    open_records: list[dict[str, Any]] = []
    closed_active_counts = Counter[str]()
    merged_twins_skipped = 0
    eu_rollover_excluded = 0

    for p, c in pairs:
        if not is_registered(p):
            continue
        # If this non-CTGov trial is already mirrored by a canonical CTGov record, do not double-count
        if p.source_id in twin_to_ctgov:
            st_twin = status_label(p)
            if st_twin in OPEN_ENROLLMENT_STATUSES or (
                p.source.value == "euctr" and st_twin == "Authorised"
            ):
                merged_twins_skipped += 1
            continue

        st = status_label(p)
        effective_status: str | None = None
        if st in OPEN_ENROLLMENT_STATUSES:
            effective_status = st
        elif st in ACTIVE_CLOSED_ENROLLMENT_STATUSES:
            closed_active_counts[st] += 1
            continue
        elif p.source.value == "euctr" and st == "Authorised":
            is_open, mapped_st = _is_eu_only_open_ctis(p)
            if is_open and mapped_st:
                effective_status = mapped_st
            else:
                eu_rollover_excluded += 1
                closed_active_counts["Authorised (rollover/closed)"] += 1
                continue
        else:
            continue

        linked_twins = ctgov_linked.get(p.source_id, [])

        # Titles (decode HTML entities like &#45;)
        brief = _clean_text(p.brief_title)
        official = _clean_text(p.official_title) or None
        if official and len(brief.split()) <= 2:
            title = official
            official_out = None
        else:
            title = brief or official or p.source_id
            official_out = official if official != title else None

        # Countries: primary + ICTRP copy + linked twins + site countries
        open_sites, closed_site_count, site_countries = extract_sites(p, c)
        raw_countries: list[str] = []
        for src_t in [p, *([c] if c else []), *linked_twins]:
            for co in src_t.countries or []:
                nc = normalize_country(co)
                if nc and nc not in raw_countries:
                    raw_countries.append(nc)
        for sc in site_countries:
            if sc not in raw_countries:
                raw_countries.append(sc)
        countries = sorted(raw_countries)
        regions = sorted({region_of_country(co) for co in countries})

        # Structured age parsing (primary -> ICTRP copy -> EU CTIS ageGroup fallback)
        raw_min = p.minimum_age or (c.minimum_age if c else None)
        raw_max = p.maximum_age or (c.maximum_age if c else None)
        min_y, min_kind = parse_age_bound(raw_min, is_max=False)
        max_y, max_kind = parse_age_bound(raw_max, is_max=True)
        age_source = "structured_field"
        if min_kind == "unspecified" and max_kind == "unspecified" and p.source.value == "euctr":
            ag = ((p.raw_metadata or {}).get("search") or {}).get("ageGroup")
            min_y, min_kind, max_y, max_kind = parse_euctis_age_group(ag)
            age_source = "euctis_age_group" if min_kind != "unspecified" else "unspecified"
        elif min_kind == "unspecified" and max_kind == "unspecified":
            age_source = "unspecified"

        pediatric_eligible: bool | None
        if min_y is not None:
            pediatric_eligible = min_y < 18.0
        elif min_kind == "no_limit":
            pediatric_eligible = True
        else:
            pediatric_eligible = None
        pediatric_only = bool(max_y is not None and max_y < 18.0)

        # Eligibility subtype & activity profile
        elig_raw = p.eligibility_criteria or (c.eligibility_criteria if c else None)
        elig_prof = parse_eligibility_profile(title, elig_raw)

        # Dates & freshness
        last_updated = (
            iso_date(p.last_update_date)
            or (iso_date(c.last_update_date) if c else None)
            or _euctis_last_updated(p)
        )
        start = iso_date(p.start_date) or (iso_date(c.start_date) if c else None)
        completion = iso_date(p.completion_date or p.primary_completion_date) or (
            iso_date(c.completion_date or c.primary_completion_date) if c else None
        )
        freshness, freshness_note = _classify_freshness(
            last_updated=last_updated,
            start=start,
            completion=completion,
            snapshot_date=snapshot_date,
        )

        # Treatment groups & study kind
        text_for_groups = treatment_text(p) + (" | " + treatment_text(c) if c else "")
        groups = treatment_groups(text_for_groups)
        interventional = is_treatment_study(p)
        study_kind = "Interventional" if interventional else "Observational"
        phase_str, phase_nums = phase_label(p.phases or [])

        # Interventions summary
        iv_names: list[str] = []
        for item in p.interventions or (c.interventions if c else []) or []:
            nm = _clean_text(item.get("name"))
            kind = _clean_text(item.get("type"))
            if not nm or nm.lower() == kind.lower() or nm.lower() in {"nil", "nil: nil", "none"}:
                continue
            if nm.lower() not in (x.lower() for x in iv_names):
                iv_names.append(nm)
        interventions_str = "; ".join(iv_names)
        if len(interventions_str) > 220:
            interventions_str = interventions_str[:220].rsplit(" ", 1)[0].rstrip(" ,;:.") + "…"

        sponsors = p.sponsors or (c.sponsors if c else []) or []
        lead = next(
            (s for s in sponsors if s.get("role") == "lead"), sponsors[0] if sponsors else None
        )
        sponsor = _clean_text((lead or {}).get("name")) or None

        linked_records = [
            {"id": lt.source_id, "registry": registry_of(lt), "url": record_url(lt)}
            for lt in linked_twins
        ]

        rec: dict[str, Any] = {
            "id": p.source_id,
            "registry": registry_of(p),
            "url": record_url(p),
            "linked_records": linked_records,
            "title": title,
            "official_title": official_out,
            "status": effective_status,
            "study_kind": study_kind,
            "phase": phase_str,
            "phases": phase_nums,
            "groups": groups + ([] if interventional else [OBSERVATIONAL]),
            "interventions": interventions_str or None,
            "sponsor": sponsor,
            "enrollment": p.enrollment_count or (c.enrollment_count if c else None) or None,
            "countries": countries,
            "regions": regions,
            "open_sites": open_sites,
            "open_site_count": len(open_sites),
            "closed_site_count": closed_site_count,
            "min_age_years": min_y,
            "min_age_kind": min_kind,
            "max_age_years": max_y,
            "max_age_kind": max_kind,
            "age_label": format_age_range(min_y, min_kind, max_y, max_kind),
            "age_source": age_source,
            "pediatric_eligible": pediatric_eligible,
            "pediatric_only": pediatric_only,
            "sex": normalize_sex(p.sex or (c.sex if c else None)),
            "subtype": elig_prof["subtype"],
            "activity": elig_prof["activity"],
            "inclusion_excerpt": elig_prof["inclusion_excerpt"],
            "start": start,
            "completion": completion,
            "last_updated": last_updated,
            "freshness": freshness,
            "freshness_note": freshness_note,
        }
        open_records.append(rec)

    # Sort deterministically: recent first, Recruiting before Not yet recruiting, sites first, newest date first
    open_records.sort(
        key=lambda r: (
            0 if r["freshness"] == "recent" else 1,
            0 if r["status"] == "Recruiting" else 1,
            0 if r["study_kind"] == "Interventional" else 1,
            -int(r["open_site_count"] > 0),
            r["id"],
        )
    )
    # Apply stable descending date tie-breaker inside each freshness/status/kind bucket
    open_records.sort(key=lambda r: str(r["last_updated"] or r["start"] or ""), reverse=True)
    open_records.sort(
        key=lambda r: (
            0 if r["freshness"] == "recent" else 1,
            0 if r["status"] == "Recruiting" else 1,
            0 if r["study_kind"] == "Interventional" else 1,
        )
    )

    audit = compute_geography_audit(
        open_records=open_records,
        closed_active_counts=dict(closed_active_counts),
        merged_twins_skipped=merged_twins_skipped,
        eu_rollover_excluded=eu_rollover_excluded,
        snapshot_date=snapshot_date,
    )

    return {
        "schema_version": "1.0",
        "title": "Vitiligo Recruiting Clinical Trial Finder",
        "disclaimer": (
            "Informational clinical-trial registry index compiled from official public "
            "registries (ClinicalTrials.gov, WHO ICTRP, EU CTIS, ISRCTN). Not medical "
            "advice. Always verify active recruitment, site availability, and full "
            "eligibility criteria directly with the trial coordinator or a dermatologist."
        ),
        "produced_by": "scripts/trials/export_trial_finder.py (vitiligo.trials.matcher)",
        "corpus_retrieved_through": snapshot_date,
        "summary": audit["summary"],
        "geography_audit": audit,
        "trials": open_records,
    }


def compute_geography_audit(
    *,
    open_records: Sequence[dict[str, Any]],
    closed_active_counts: dict[str, int],
    merged_twins_skipped: int,
    eu_rollover_excluded: int,
    snapshot_date: str,
) -> dict[str, Any]:
    """Compute global recruiting-trial geography, pediatric, registry, and freshness stats."""
    total = len(open_records)
    recruiting = sum(1 for r in open_records if r["status"] == "Recruiting")
    not_yet = sum(1 for r in open_records if r["status"] == "Not yet recruiting")
    interventional = sum(1 for r in open_records if r["study_kind"] == "Interventional")
    observational = total - interventional
    recent = sum(1 for r in open_records if r["freshness"] == "recent")
    stale = total - recent
    ctgov_n = sum(1 for r in open_records if r["registry"] == "ClinicalTrials.gov")
    non_ctgov_n = total - ctgov_n

    ped_yes = sum(1 for r in open_records if r["pediatric_eligible"] is True)
    ped_no = sum(1 for r in open_records if r["pediatric_eligible"] is False)
    ped_unk = sum(1 for r in open_records if r["pediatric_eligible"] is None)
    ped_only = sum(1 for r in open_records if r["pediatric_only"])

    # Recent interventional subset (highest clinical relevance for live patients)
    recent_int = [
        r
        for r in open_records
        if r["freshness"] == "recent" and r["study_kind"] == "Interventional"
    ]
    recent_int_ped = sum(1 for r in recent_int if r["pediatric_eligible"] is True)
    recent_int_non_ctgov = sum(1 for r in recent_int if r["registry"] != "ClinicalTrials.gov")

    distinct_sites = {
        (
            (s.get("facility") or "").lower(),
            (s.get("city") or "").lower(),
            (s.get("country") or "").lower(),
        )
        for r in open_records
        for s in r["open_sites"]
    }
    distinct_cities = {
        ((s.get("city") or "").lower(), (s.get("country") or "").lower())
        for r in open_records
        for s in r["open_sites"]
        if s.get("city")
    }

    by_registry = Counter(r["registry"] for r in open_records)
    by_subtype = Counter(r["subtype"] for r in open_records)
    by_activity = Counter(r["activity"] for r in open_records)
    by_group_interventional = Counter(
        g
        for r in open_records
        if r["study_kind"] == "Interventional"
        for g in r["groups"]
        if g != OBSERVATIONAL
    )

    # Regional breakdown (a multi-country trial counts once per region it enrolls in)
    all_regions = [
        "East & Southeast Asia",
        "South Asia",
        "Middle East & North Africa",
        "Europe",
        "North America",
        "Latin America & Caribbean",
        "Sub-Saharan Africa",
        "Oceania",
    ]
    region_rows: list[dict[str, Any]] = []
    for reg in all_regions:
        in_reg = [r for r in open_records if reg in r["regions"]]
        in_reg_recent = [r for r in in_reg if r["freshness"] == "recent"]
        in_reg_int = [r for r in in_reg if r["study_kind"] == "Interventional"]
        in_reg_ctgov = sum(1 for r in in_reg if r["registry"] == "ClinicalTrials.gov")
        in_reg_non_ctgov = len(in_reg) - in_reg_ctgov
        in_reg_ped = sum(1 for r in in_reg if r["pediatric_eligible"] is True)
        reg_sites = sum(
            1
            for r in in_reg
            for s in r["open_sites"]
            if s.get("country") and region_of_country(s["country"]) == reg
        )
        region_rows.append(
            {
                "region": reg,
                "open_trials": len(in_reg),
                "recent_open_trials": len(in_reg_recent),
                "interventional_open": len(in_reg_int),
                "pediatric_eligible": in_reg_ped,
                "ctgov_trials": in_reg_ctgov,
                "non_ctgov_trials": in_reg_non_ctgov,
                "pct_missed_by_ctgov_only": round(100.0 * in_reg_non_ctgov / len(in_reg), 1)
                if in_reg
                else 0.0,
                "open_site_listings": reg_sites,
            }
        )
    region_rows.sort(key=lambda x: (-x["open_trials"], x["region"]))

    # Country breakdown
    country_set = sorted({c for r in open_records for c in r["countries"]})
    country_rows: list[dict[str, Any]] = []
    for co in country_set:
        in_co = [r for r in open_records if co in r["countries"]]
        in_co_recent = [r for r in in_co if r["freshness"] == "recent"]
        in_co_ctgov = sum(1 for r in in_co if r["registry"] == "ClinicalTrials.gov")
        in_co_ped = sum(1 for r in in_co if r["pediatric_eligible"] is True)
        co_sites = sum(1 for r in in_co for s in r["open_sites"] if s.get("country") == co)
        country_rows.append(
            {
                "country": co,
                "region": region_of_country(co),
                "open_trials": len(in_co),
                "recent_open_trials": len(in_co_recent),
                "pediatric_eligible": in_co_ped,
                "ctgov_trials": in_co_ctgov,
                "non_ctgov_trials": len(in_co) - in_co_ctgov,
                "open_site_listings": co_sites,
            }
        )
    country_rows.sort(key=lambda x: (-x["open_trials"], x["country"]))

    return {
        "schema_version": "1.0",
        "corpus_retrieved_through": snapshot_date,
        "summary": {
            "total_open_enrollment": total,
            "recruiting": recruiting,
            "not_yet_recruiting": not_yet,
            "interventional_open": interventional,
            "observational_open": observational,
            "recent_2024_plus": recent,
            "verify_stale_pre_2024": stale,
            "pct_verify_stale": round(100.0 * stale / total, 1) if total else 0.0,
            "ctgov_open": ctgov_n,
            "non_ctgov_open": non_ctgov_n,
            "pct_missed_by_ctgov_only": round(100.0 * non_ctgov_n / total, 1) if total else 0.0,
            "recent_interventional_open": len(recent_int),
            "recent_interventional_pediatric": recent_int_ped,
            "recent_interventional_non_ctgov": recent_int_non_ctgov,
            "pediatric_eligible_open": ped_yes,
            "adult_only_open": ped_no,
            "age_unspecified_open": ped_unk,
            "pediatric_only_open": ped_only,
            "countries_with_open_trials": len(country_set),
            "distinct_open_sites": len(distinct_sites),
            "distinct_open_cities": len(distinct_cities),
            "cross_registry_twins_merged": merged_twins_skipped,
            "eu_rollover_excluded": eu_rollover_excluded,
            "active_closed_enrollment_excluded": closed_active_counts,
        },
        "by_registry": [{"registry": k, "open_trials": v} for k, v in by_registry.most_common()],
        "by_region": region_rows,
        "by_country": country_rows,
        "by_subtype": dict(by_subtype),
        "by_activity": dict(by_activity),
        "by_interventional_group": sorted(
            [
                {"group": g, "open_trials": by_group_interventional[g]}
                for g in TREATMENT_GROUPS
                if by_group_interventional[g]
            ],
            key=lambda x: (-int(x["open_trials"]), str(x["group"])),
        ),
    }


# ------------------------------------------------------- deterministic matcher


def match_trials(
    trials: Sequence[dict[str, Any]],
    *,
    country: str | None = None,
    location_query: str | None = None,
    age: float | None = None,
    subtype: str | None = None,
    activity: str | None = None,
    group: str | None = None,
    status: str | None = None,
    interventional_only: bool = False,
    recent_only: bool = False,
    include_unspecified_age: bool = True,
    include_unspecified_subtype: bool = True,
    include_unspecified_activity: bool = True,
) -> list[dict[str, Any]]:
    """Deterministically filter open vitiligo trials without silent false exclusions."""
    norm_ctry = normalize_country(country) if country else None
    loc_q = _clean_text(location_query).lower()
    out: list[dict[str, Any]] = []

    for r in trials:
        if interventional_only and r.get("study_kind") != "Interventional":
            continue
        if recent_only and r.get("freshness") != "recent":
            continue
        if status and r.get("status") != status:
            continue
        if group and group not in (r.get("groups") or []):
            continue
        if norm_ctry and norm_ctry not in (r.get("countries") or []):
            continue

        # Location substring search across country, state, city, facility
        matching_sites: list[dict[str, Any]] = []
        if loc_q:
            ctry_hit = any(loc_q in c.lower() for c in (r.get("countries") or []))
            for s in r.get("open_sites") or []:
                hay = " ".join(
                    str(s.get(k) or "") for k in ("facility", "city", "state", "country")
                ).lower()
                if loc_q in hay:
                    matching_sites.append(s)
            if not ctry_hit and not matching_sites:
                continue
        elif norm_ctry:
            matching_sites = [
                s for s in (r.get("open_sites") or []) if s.get("country") == norm_ctry
            ]

        # Age eligibility (never silently exclude unspecified unless user opts out)
        age_match = "not_filtered"
        if age is not None:
            min_y = r.get("min_age_years")
            max_y = r.get("max_age_years")
            min_k = r.get("min_age_kind")
            max_k = r.get("max_age_kind")
            if min_y is not None and age < min_y:
                continue
            if max_y is not None and age > max_y:
                continue
            if min_k == "unspecified" and max_k == "unspecified":
                if not include_unspecified_age:
                    continue
                age_match = "unspecified"
            elif min_k == "unspecified" or (max_k == "unspecified" and max_y is None):
                age_match = "partial_verify"
            else:
                age_match = "confirmed"

        # Subtype eligibility
        sub_match = "not_filtered"
        if subtype and subtype != "any":
            r_sub = r.get("subtype") or "unspecified"
            if r_sub == subtype or r_sub == "both":
                sub_match = "confirmed"
            elif r_sub == "unspecified":
                if not include_unspecified_subtype:
                    continue
                sub_match = "unspecified"
            else:
                continue

        # Disease activity eligibility
        act_match = "not_filtered"
        if activity and activity != "any":
            r_act = r.get("activity") or "unspecified"
            if r_act == activity or r_act == "both":
                act_match = "confirmed"
            elif r_act == "unspecified":
                if not include_unspecified_activity:
                    continue
                act_match = "unspecified"
            else:
                continue

        out.append(
            {
                **r,
                "match_meta": {
                    "age_match": age_match,
                    "subtype_match": sub_match,
                    "activity_match": act_match,
                    "matching_open_sites": matching_sites,
                },
            }
        )

    return out
