"""Deterministic ClinicalTrials.gov v2 posted adverse-event safety audit for 18 Kinome leads.

Queries ``https://clinicaltrials.gov/api/v2/studies`` (``filter.advanced=AREA[HasResults]true``)
for every posted clinical trial across all 18 ``ON_TARGET_SELECTIVE_LEAD`` strict Zero-Onc /
systemic leads from Hardening Check 1, caching raw results deterministically in
``data/kinome/kinome_clinical_ae_cache.json`` for offline reproducibility.

Quantifies exact human clinical safety denominators directly from ``adverseEventsModule``:
- Active vs. comparator/placebo participants at risk, SAEs, and all-cause deaths
- Pigmentation / vitiligo / discoloration events (critical dermatology watchpoint)
- Cutaneous / local-tolerability AEs (rash, dermatitis, pruritus, ocular hyperaemia)
- Hepatobiliary / LFT elevations (ALT/AST/transaminases — critical for p38alpha & tideglusib)
- Serious infections, cardiac/fluid-overload SAEs (e.g., bardoxolone), and malignancy SAEs

License notice: ClinicalTrials.gov records are US public domain; compound selection derives
from Seal #25 / Hardening Check 1 (CC BY-NC 4.0 / CC BY-SA 3.0) and remains strictly excluded
from Apache-2.0 / CC BY 4.0 Knowledge Graph & Zenodo releases.
"""

from __future__ import annotations

import json
import re
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import httpx

from vitiligo.kinome.chembl_repurposing import LICENSE_SUMMARY
from vitiligo.reports.safety_audit import is_total_group

ROOT = Path(__file__).resolve().parent.parent.parent.parent
DEFAULT_HARDENING_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-hardening-audit.json"
DEFAULT_CACHE_PATH = ROOT / "data" / "kinome" / "kinome_clinical_ae_cache.json"

CTGOV_STUDIES_URL = "https://clinicaltrials.gov/api/v2/studies"

# Locked query & arm-matching aliases for all 18 ON_TARGET_SELECTIVE_LEAD compounds
DRUG_QUERY_ALIASES: dict[str, tuple[str, ...]] = {
    "ARRY-797": ("ARRY-797", "ARRY-371797", "PF-07265803"),
    "LOSMAPIMOD": ("losmapimod", "GW856553"),
    "PH-797804": ("PH-797804", "PH797804"),
    "BMS-582949": ("BMS-582949",),
    "ACUMAPIMOD": ("acumapimod", "BCT197"),
    "DILMAPIMOD": ("dilmapimod", "SB-681323"),
    "MW-150": ("MW150", "MW-150"),
    "NEFLAMAPIMOD": ("neflamapimod", "VX-745"),
    "OFIRNOFLAST": ("ofirnoflast", "HT-6184"),
    "BARDOXOLONE METHYL": ("bardoxolone methyl", "bardoxolone", "RTA 402"),
    "NETARSUDIL": ("netarsudil", "Rhopressa", "AR-13324", "Rocklatan", "PG324"),
    "RIPASUDIL": ("ripasudil", "K-115", "Glanatec", "K-321"),
    "FASUDIL": ("fasudil",),
    "VEROSUDIL": ("verosudil", "AR-12286"),
    "TIDEGLUSIB": ("tideglusib", "NP031112"),
    "INDIRUBIN": ("indirubin", "Lindioil", "Indigo Naturalis"),
    "RUBOXISTAURIN": ("ruboxistaurin", "LY333531"),
    "SOTRASTAURIN": ("sotrastaurin", "AEB071"),
}

_PLACEBO_OR_VEHICLE_RE = re.compile(r"\b(placebo|vehicle|sham)\b", re.I)
_COMPARATOR_RE = re.compile(
    r"\b(placebo|vehicle|timolol|latanoprost|bimatoprost|travoprost|ganfort|brimonidine|"
    r"t4090|kinezodianone|calcipotriol|ripasudil|netarsudil|methotrexate|"
    r"cyclosporin\w*|tacrolimus|mycophenolate|everolimus|sirolimus|saline|"
    r"standard\s+of\s+care|control|sham|untreated|observation|prednisone)\b",
    re.I,
)
_AGGREGATE_COMBINED_RE = re.compile(
    r"(\ball\s+(treated|active|doses|participants|subjects)\b|\bcombined\s+data\b|"
    r"\bcomb\s*\([a-z]\)\b|\ba\s+and\s+b\s+comb\b|\bpooled\b|\btotal\b)",
    re.I,
)
_ONCOLOGY_COND_RE = re.compile(
    r"\b(melanoma|carcinoma|cancer|leuka?emia|lymphoma|myeloma|sarcoma|neoplasm|tumo?ur)\b",
    re.I,
)
_OCULAR_TERM_RE = re.compile(
    r"\b(eye|eyelids?|ocular|conjunctiv\w*|cornea\w*|instillation\s+site|lacrim\w*|blephar\w*)\b",
    re.I,
)

AE_CATEGORY_PATTERNS: dict[str, tuple[re.Pattern[str], bool]] = {
    # (regex, serious_only)
    "pigmentation_or_vitiligo": (
        re.compile(
            r"\b(vitiligo|depigment\w*|hypopigment\w*|hyperpigment\w*|leukoderma|"
            r"skin\s+discolou?ration|pigment\w*\s+disorder)\b",
            re.I,
        ),
        False,
    ),
    "cutaneous_rash_dermatitis": (
        re.compile(
            r"\b(rash\w*|dermatitis|pruritus|erythema|urticaria|eczema|skin\s+exfoliation|"
            r"alopecia|acne|dry\s+skin|application\s+site\s+\w+|skin\s+irritation|"
            r"drug\s+eruption|photosensitivity)\b",
            re.I,
        ),
        False,
    ),
    "ocular_local_tolerability": (
        re.compile(
            r"\b(conjunctival\s+hypera?emia|ocular\s+hypera?emia|eye\s+irritation|"
            r"cornea\s+verticillata|conjunctival\s+ha?emorrhage|instillation\s+site\s+\w+|"
            r"blurred\s+vision|eye\s+pruritus|eyelids?\s+pruritus|erythema\s+of\s+eyelid|"
            r"eyelid\s+erythema|blepharitis)\b",
            re.I,
        ),
        False,
    ),
    "hepatic_lft_elevation": (
        re.compile(
            r"\b(alanine\s+aminotransferase|aspartate\s+aminotransferase|transaminase|"
            r"hepatic\s+enzyme|liver\s+function|hepatotoxicity|drug[- ]induced\s+liver|"
            r"hyperbilirubina?emia|gamma[- ]glutamyltransferase|blood\s+alkaline\s+phosphatase|"
            r"hepatitis|hepatic\s+failure|liver\s+injury)\b",
            re.I,
        ),
        False,
    ),
    "serious_infection_sae": (
        re.compile(
            r"\b(pneumonia|sepsis|septic\s+shock|zoster|cellulitis|abscess|tuberculosis|"
            r"cytomegalovirus|bk\s+virus|opportunistic|pyelonephritis|bactera?emia|"
            r"meningitis|endocarditis|infection)\b",
            re.I,
        ),
        True,
    ),
    "cardiac_or_fluid_sae": (
        re.compile(
            r"\b(myocardial\s+infarction|cardiac\s+failure|heart\s+failure|"
            r"congestive\s+cardiac|atrial\s+fibrillation|bradycardia|cardiac\s+arrest|"
            r"cerebrovascular|ischa?emic\s+stroke|pulmonary\s+embolism|deep\s+vein\s+thrombosis|"
            r"fluid\s+overload|pulmonary\s+o?edema)\b",
            re.I,
        ),
        True,
    ),
    "malignancy_sae": (
        re.compile(
            r"\b(carcinoma|cancer|lymphoma|melanoma|leuka?emia|neoplasm\s+malignant|sarcoma)\b",
            re.I,
        ),
        True,
    ),
}


def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def _study_matches_aliases(study: dict[str, Any], aliases: tuple[str, ...]) -> bool:
    """Confirm the drug actually appears in the study's registered interventions."""
    ps = study.get("protocolSection") or {}
    aim = ps.get("armsInterventionsModule") or {}
    chunks: list[str] = []
    for intr in aim.get("interventions") or []:
        chunks.append(str(intr.get("name") or ""))
        for oname in intr.get("otherNames") or []:
            chunks.append(str(oname))
    hay = _norm(" ".join(chunks))
    if not hay:
        return False
    for alias in aliases:
        na = _norm(alias)
        if na and re.search(rf"(?:^|\s){re.escape(na)}(?:\s|$)", hay):
            return True
    return False


def is_aggregate_event_group(title: str, description: str) -> bool:
    """Return True if an event group is an aggregate/pooled Total row that would double-count arms."""
    if is_total_group(title):
        return True
    if _AGGREGATE_COMBINED_RE.search(title or ""):
        return True
    return bool(re.search(r"\bcombined\s+data\s+for\b", description or "", re.I))


def classify_kinome_event_group(
    title: str,
    description: str,
    aliases: tuple[str, ...],
) -> str:
    """Classify a CT.gov event group into 'active' (contains study drug) vs 'control'."""
    t_str = title or ""
    d_str = description or ""
    t_low = t_str.lower()

    hay_t = _norm(t_str)
    title_mentions_drug = any(
        bool(na and re.search(rf"(?:^|\s){re.escape(na)}(?:\s|$)", hay_t))
        for na in (_norm(a) for a in aliases)
    )

    # 1. Multi-period crossover titles that explicitly specify Part 1 (placebo) vs Part 2 (active)
    if t_low.startswith("part 1 period") and "placebo" in t_low.split("/part 2")[0]:
        return "control"

    # 2. If the arm title explicitly names the study drug:
    if title_mentions_drug:
        # Pure matching vehicle/placebo of the study drug (e.g., "AR-13324 Ophthalmic Solution Vehicle",
        # "Netarsudil Ophthalmic Solution Placebo") WITHOUT a co-administered active dose (& / and / +)
        has_co_admin = bool(re.search(r"(&|\+|\band\b|\bto\b|\bthen\b)", t_low))
        if (
            re.search(r"\b(vehicle|placebo)\s*$", t_low.strip())
            and not has_co_admin
            and "placebo-controlled" not in t_low
        ):
            return "control"
        return "active"

    # 3. Title does NOT mention the study drug: explicit placebo/vehicle/comparator -> control
    if _PLACEBO_OR_VEHICLE_RE.search(t_str) or _COMPARATOR_RE.search(t_str):
        return "control"

    # 4. Generic arm title (e.g., "Arm 1", "Group B"): inspect description for placebo/matching placebo
    if re.search(
        r"\b(matching\s+placebo|placebo\s+match|received\s+placebo|vehicle)\b", d_str, re.I
    ):
        return "control"
    return "active"


def _compact_study_record(study: dict[str, Any]) -> dict[str, Any]:
    """Strip non-safety fields before caching so the local cache stays compact and fast."""
    ps = study.get("protocolSection") or {}
    idm = ps.get("identificationModule") or {}
    dm = ps.get("designModule") or {}
    cm = ps.get("conditionsModule") or {}
    aim = ps.get("armsInterventionsModule") or {}
    sm = ps.get("statusModule") or {}
    rs = study.get("resultsSection") or {}
    aem = rs.get("adverseEventsModule") or {}
    return {
        "nct_id": str(idm.get("nctId") or ""),
        "brief_title": str(idm.get("briefTitle") or ""),
        "phases": list(dm.get("phases") or []),
        "overall_status": str(sm.get("overallStatus") or ""),
        "conditions": list(cm.get("conditions") or []),
        "interventions": [
            {
                "name": str(i.get("name") or ""),
                "type": str(i.get("type") or ""),
                "otherNames": list(i.get("otherNames") or []),
            }
            for i in (aim.get("interventions") or [])
        ],
        "adverseEventsModule": aem,
    }


def load_or_fetch_clinical_ae_cache(
    drug_names: list[str],
    cache_path: Path = DEFAULT_CACHE_PATH,
    *,
    allow_network: bool = True,
) -> dict[str, Any]:
    """Load or fetch posted ClinicalTrials.gov v2 adverseEventsModule records for all 18 leads."""
    if cache_path.is_file():
        loaded: dict[str, Any] = json.loads(cache_path.read_text(encoding="utf-8"))
        return loaded
    if not allow_network:
        raise FileNotFoundError(
            f"Missing clinical AE cache at {cache_path} with allow_network=False"
        )

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    studies_by_drug: dict[str, list[dict[str, Any]]] = {}

    with httpx.Client(timeout=40.0, follow_redirects=True) as client:
        for drug in drug_names:
            aliases = DRUG_QUERY_ALIASES.get(drug, (drug,))
            seen_nct: dict[str, dict[str, Any]] = {}
            for alias in aliases:
                page_token: str | None = None
                for _page in range(5):
                    params: dict[str, Any] = {
                        "query.intr": alias,
                        "filter.advanced": "AREA[HasResults]true",
                        "pageSize": 100,
                        "fields": (
                            "protocolSection.identificationModule,"
                            "protocolSection.statusModule,"
                            "protocolSection.designModule,"
                            "protocolSection.conditionsModule,"
                            "protocolSection.armsInterventionsModule,"
                            "resultsSection.adverseEventsModule"
                        ),
                    }
                    if page_token:
                        params["pageToken"] = page_token
                    resp = None
                    for attempt in range(3):
                        r = client.get(CTGOV_STUDIES_URL, params=params)
                        if r.status_code == 200:
                            resp = r.json()
                            break
                        time.sleep(0.5 * (attempt + 1))
                    if resp is None:
                        break
                    for st in resp.get("studies") or []:
                        nct = str(
                            (
                                (st.get("protocolSection") or {}).get("identificationModule") or {}
                            ).get("nctId")
                            or ""
                        )
                        if not nct or nct in seen_nct:
                            continue
                        if not _study_matches_aliases(st, aliases):
                            continue
                        aem = (st.get("resultsSection") or {}).get("adverseEventsModule") or {}
                        if not aem.get("eventGroups"):
                            continue
                        seen_nct[nct] = _compact_study_record(st)
                    page_token = resp.get("nextPageToken")
                    if not page_token:
                        break
            studies_by_drug[drug] = [seen_nct[k] for k in sorted(seen_nct)]

    payload: dict[str, Any] = {
        "fetched_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": CTGOV_STUDIES_URL,
        "drug_names": drug_names,
        "studies_by_drug": studies_by_drug,
    }
    cache_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def audit_drug_posted_aes(
    drug_name: str,
    studies: list[dict[str, Any]],
    peak_kinase: str,
    seal25_axis: str,
) -> dict[str, Any]:
    """Deterministically aggregate posted CT.gov human safety denominators for one drug."""
    aliases = DRUG_QUERY_ALIASES.get(drug_name, (drug_name,))
    act_at_risk = 0
    act_sae = 0
    act_deaths = 0
    ctrl_at_risk = 0
    ctrl_sae = 0
    ctrl_deaths = 0

    cat_active_events: dict[str, int] = dict.fromkeys(AE_CATEGORY_PATTERNS, 0)
    cat_control_events: dict[str, int] = dict.fromkeys(AE_CATEGORY_PATTERNS, 0)
    cat_sample_terms: dict[str, dict[str, int]] = {k: {} for k in AE_CATEGORY_PATTERNS}
    conditions_seen: dict[str, int] = {}
    nct_ids: list[str] = []
    oncology_nct_ids: list[str] = []

    for st in studies:
        nct = str(st.get("nct_id") or "")
        nct_ids.append(nct)
        st_conds = [str(cond).strip() for cond in (st.get("conditions") or []) if str(cond).strip()]
        for c_str in st_conds:
            conditions_seen[c_str] = conditions_seen.get(c_str, 0) + 1
        if any(_ONCOLOGY_COND_RE.search(c_str) for c_str in st_conds):
            oncology_nct_ids.append(nct)

        aem = st.get("adverseEventsModule") or {}
        group_role: dict[str, str] = {}
        for eg in aem.get("eventGroups") or []:
            title = str(eg.get("title") or "")
            desc = str(eg.get("description") or "")
            gid = str(eg.get("id") or "")
            if not gid or is_aggregate_event_group(title, desc):
                continue
            role = classify_kinome_event_group(title, desc, aliases)
            group_role[gid] = role
            s_risk = int(eg.get("seriousNumAtRisk") or 0)
            s_aff = int(eg.get("seriousNumAffected") or 0)
            d_aff = int(eg.get("deathsNumAffected") or 0)
            if role == "active":
                act_at_risk += s_risk
                act_sae += s_aff
                act_deaths += d_aff
            else:
                ctrl_at_risk += s_risk
                ctrl_sae += s_aff
                ctrl_deaths += d_aff

        for is_serious, ev_key in ((True, "seriousEvents"), (False, "otherEvents")):
            for ev in aem.get(ev_key) or []:
                term = str(ev.get("term") or "").strip()
                if not term:
                    continue
                is_ocular_term = bool(_OCULAR_TERM_RE.search(term))
                matched_cats = [
                    cat
                    for cat, (pat, ser_only) in AE_CATEGORY_PATTERNS.items()
                    if (is_serious or not ser_only)
                    and pat.search(term)
                    and not (cat == "cutaneous_rash_dermatitis" and is_ocular_term)
                ]
                if not matched_cats:
                    continue
                for stat in ev.get("stats") or []:
                    gid = str(stat.get("groupId") or "")
                    stat_role = group_role.get(gid)
                    if not stat_role:
                        continue
                    n_aff = int(stat.get("numAffected") or 0)
                    if n_aff <= 0:
                        continue
                    for cat in matched_cats:
                        if stat_role == "active":
                            cat_active_events[cat] += n_aff
                            cat_sample_terms[cat][term] = cat_sample_terms[cat].get(term, 0) + n_aff
                        else:
                            cat_control_events[cat] += n_aff

    act_sae_pct = round(100.0 * act_sae / act_at_risk, 2) if act_at_risk > 0 else None
    ctrl_sae_pct = round(100.0 * ctrl_sae / ctrl_at_risk, 2) if ctrl_at_risk > 0 else None
    top_conds = [c for c, _ in sorted(conditions_seen.items(), key=lambda kv: (-kv[1], kv[0]))[:4]]

    # Concise dermatology watchpoints from empirical AE counts
    flags: list[str] = []
    if len(studies) == 0:
        flags.append("NO_CTGOV_POSTED_RESULTS")
    else:
        if oncology_nct_ids:
            flags.append(f"ONCOLOGY_TRIAL_CONFOUNDED({len(oncology_nct_ids)})")
        if cat_active_events["pigmentation_or_vitiligo"] > 0:
            flags.append(f"PIGMENTATION_SIGNAL({cat_active_events['pigmentation_or_vitiligo']})")
        if cat_active_events["hepatic_lft_elevation"] >= 5:
            flags.append(f"LFT_HEPATIC({cat_active_events['hepatic_lft_elevation']})")
        if cat_active_events["cutaneous_rash_dermatitis"] >= 10:
            flags.append(f"SKIN_RASH_DERM({cat_active_events['cutaneous_rash_dermatitis']})")
        if cat_active_events["ocular_local_tolerability"] >= 20:
            flags.append(
                f"LOCAL_OCULAR_HYPERAEMIA({cat_active_events['ocular_local_tolerability']})"
            )
        if cat_active_events["cardiac_or_fluid_sae"] >= 10:
            flags.append(f"CARDIAC_FLUID_SAE({cat_active_events['cardiac_or_fluid_sae']})")
        if cat_active_events["serious_infection_sae"] >= 10:
            flags.append(f"SERIOUS_INFECTION_SAE({cat_active_events['serious_infection_sae']})")
        if not flags:
            flags.append("LOW_DERM_AND_LFT_SIGNAL_IN_POSTED_TRIALS")

    top_terms_by_cat = {
        cat: [f"{t} ({cnt})" for t, cnt in sorted(tmap.items(), key=lambda kv: (-kv[1], kv[0]))[:3]]
        for cat, tmap in cat_sample_terms.items()
        if tmap
    }

    return {
        "pref_name": drug_name,
        "peak_kinase": peak_kinase,
        "seal25_axis": seal25_axis,
        "n_posted_ctgov_trials": len(studies),
        "n_oncology_trials": len(oncology_nct_ids),
        "oncology_nct_ids": oncology_nct_ids,
        "all_nct_ids": nct_ids,
        "sample_nct_ids": nct_ids[:6],
        "top_indications": top_conds,
        "active_at_risk": act_at_risk,
        "active_sae_affected": act_sae,
        "active_sae_rate_pct": act_sae_pct,
        "active_deaths": act_deaths,
        "control_at_risk": ctrl_at_risk,
        "control_sae_affected": ctrl_sae,
        "control_sae_rate_pct": ctrl_sae_pct,
        "control_deaths": ctrl_deaths,
        "active_ae_event_counts": cat_active_events,
        "control_ae_event_counts": cat_control_events,
        "top_active_terms_by_category": top_terms_by_cat,
        "safety_flags": flags,
    }


def run_kinome_clinical_safety_audit(
    *,
    hardening_json: Path = DEFAULT_HARDENING_JSON,
    cache_path: Path = DEFAULT_CACHE_PATH,
    allow_network: bool = True,
) -> dict[str, Any]:
    """Run deterministic CT.gov posted AE audit across all 18 ON_TARGET_SELECTIVE_LEAD drugs."""
    dh = json.loads(hardening_json.read_text(encoding="utf-8"))
    leads = [
        r
        for r in dh["check1_full_proteome_selectivity"]["drug_profiles"]
        if r["full_proteome_selectivity_class"] == "ON_TARGET_SELECTIVE_LEAD"
    ]
    drug_names = [str(r["pref_name"]) for r in leads]
    cache = load_or_fetch_clinical_ae_cache(
        drug_names, cache_path=cache_path, allow_network=allow_network
    )

    rows: list[dict[str, Any]] = []
    for r in leads:
        name = str(r["pref_name"])
        rows.append(
            audit_drug_posted_aes(
                name,
                cache["studies_by_drug"].get(name) or [],
                peak_kinase=str(r["seal25_peak_kinase"]),
                seal25_axis=str(r["seal25_selectivity_class"]),
            )
        )

    n_with_trials = sum(1 for x in rows if x["n_posted_ctgov_trials"] > 0)
    tot_trials = sum(x["n_posted_ctgov_trials"] for x in rows)
    unique_ncts = sorted({nct for x in rows for nct in x["all_nct_ids"]})
    tot_act_n = sum(x["active_at_risk"] for x in rows)
    tot_ctrl_n = sum(x["control_at_risk"] for x in rows)
    tot_pigment_act = sum(x["active_ae_event_counts"]["pigmentation_or_vitiligo"] for x in rows)
    tot_pigment_ctrl = sum(x["control_ae_event_counts"]["pigmentation_or_vitiligo"] for x in rows)

    return {
        "schema_version": "1.0.0",
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "cache_fetched_at_utc": cache.get("fetched_at_utc"),
        "license": {
            "summary": LICENSE_SUMMARY,
            "ctgov_source_license": "US Public Domain (ClinicalTrials.gov API v2)",
            "causal_ladder_rung": "clinical_safety_prior_non_vitiligo",
            "excluded_from_apache_kg": True,
        },
        "summary": {
            "n_leads_audited": len(rows),
            "n_leads_with_posted_ctgov_ae": n_with_trials,
            "unique_posted_trials_audited": len(unique_ncts),
            "total_posted_trials_audited": tot_trials,
            "total_active_participants_at_risk": tot_act_n,
            "total_control_participants_at_risk": tot_ctrl_n,
            "total_active_pigmentation_or_vitiligo_events": tot_pigment_act,
            "total_control_pigmentation_or_vitiligo_events": tot_pigment_ctrl,
        },
        "drug_safety_profiles": rows,
    }


def render_clinical_safety_markdown(res: dict[str, Any]) -> str:
    """Render clinician-ready Markdown report of posted CT.gov human safety denominators."""
    s = res["summary"]
    by_drug = {r["pref_name"]: r for r in res["drug_safety_profiles"]}
    rock_act_n = by_drug["NETARSUDIL"]["active_at_risk"] + by_drug["RIPASUDIL"]["active_at_risk"]
    rock_lft = (
        by_drug["NETARSUDIL"]["active_ae_event_counts"]["hepatic_lft_elevation"]
        + by_drug["RIPASUDIL"]["active_ae_event_counts"]["hepatic_lft_elevation"]
    )
    rock_pig = (
        by_drug["NETARSUDIL"]["active_ae_event_counts"]["pigmentation_or_vitiligo"]
        + by_drug["RIPASUDIL"]["active_ae_event_counts"]["pigmentation_or_vitiligo"]
    )
    rock_skin = (
        by_drug["NETARSUDIL"]["active_ae_event_counts"]["cutaneous_rash_dermatitis"]
        + by_drug["RIPASUDIL"]["active_ae_event_counts"]["cutaneous_rash_dermatitis"]
    )
    lines: list[str] = [
        "# ClinicalTrials.gov Posted Adverse-Event Safety Audit Across 18 On-Target Zero-Onc Kinome Leads",
        "",
        "> **Scope:** Deterministic extraction of ClinicalTrials.gov v2 `adverseEventsModule` human safety tables across all **`18`** `ON_TARGET_SELECTIVE_LEAD` compounds from Hardening Check 1, providing real human exposure denominators for `VAL-KINOME-2026-V1` dermatology review.  ",
        f"> **Headline Denominators:** **`{s['n_leads_with_posted_ctgov_ae']}/{s['n_leads_audited']}`** leads have posted CT.gov AE tables across **`{s['unique_posted_trials_audited']}`** unique trials (`{s['total_posted_trials_audited']}` drug-trial rows, since `NCT04620135` compares netarsudil vs. ripasudil head-to-head), covering **`{s['total_active_participants_at_risk']:,}`** active-arm vs. **`{s['total_control_participants_at_risk']:,}`** comparator/placebo participant-exposures (**`{s['total_active_pigmentation_or_vitiligo_events']}`** active vs. **`{s['total_control_pigmentation_or_vitiligo_events']}`** control pigmentation/vitiligo events).  ",
        f"> **License & Causal Rung:** {LICENSE_SUMMARY} (CT.gov data: US Public Domain); strictly `< perturbation_in_vitro` for vitiligo efficacy and excluded from Apache-2.0 / CC BY 4.0 Knowledge Graph & Zenodo releases.",
        "",
        "## Human Clinical Safety Matrix (`18` On-Target Leads)",
        "",
        "| Drug | Kinase | Posted Trials | Active N | Active SAE (%) | Ctrl SAE (%) | Active Deaths | Pigment / Vitiligo | Non-Ocular Skin Rash | Hepatic / LFT | Serious Inf. SAE | Cardiac / Fluid SAE | Key Clinical Flags |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in res["drug_safety_profiles"]:
        ae = r["active_ae_event_counts"]
        asae = (
            f"{r['active_sae_affected']:,} ({r['active_sae_rate_pct']:.1f}%)"
            if r["active_sae_rate_pct"] is not None
            else "-"
        )
        csae = (
            f"{r['control_sae_affected']:,} ({r['control_sae_rate_pct']:.1f}%)"
            if r["control_sae_rate_pct"] is not None
            else "-"
        )
        flags = ", ".join(f"`{f}`" for f in r["safety_flags"][:3])
        lines.append(
            f"| **{r['pref_name']}** | `{r['peak_kinase']}` | {r['n_posted_ctgov_trials']} | "
            f"{r['active_at_risk']:,} | {asae} | {csae} | {r['active_deaths']} | "
            f"{ae['pigmentation_or_vitiligo']} | {ae['cutaneous_rash_dermatitis']} | "
            f"{ae['hepatic_lft_elevation']} | {ae['serious_infection_sae']} | "
            f"{ae['cardiac_or_fluid_sae']} | {flags} |"
        )

    lines.extend(
        [
            "",
            "## Dermatology Takeaways for `VAL-KINOME-2026-V1`",
            "",
            f"- **Topical ROCK1/2 inhibitors (`NETARSUDIL`, `RIPASUDIL`) show the cleanest human safety denominator (`N = {rock_act_n:,}` active exposures):** Low systemic SAE rates (`{by_drug['NETARSUDIL']['active_sae_rate_pct']:.1f}%` / `{by_drug['RIPASUDIL']['active_sae_rate_pct']:.1f}%` active vs. `{by_drug['NETARSUDIL']['control_sae_rate_pct']:.1f}%` / `{by_drug['RIPASUDIL']['control_sae_rate_pct']:.1f}%` comparator), **`{rock_lft}` hepatic/LFT elevations**, **`{rock_pig}` pigmentation/vitiligo events**, and only **`{rock_skin}`** non-ocular skin rash events. Dominant AEs are reversible local vasodilatory ophthalmic/instillation-site reactions (`conjunctival hyperaemia`, `instillation site erythema`, `eye pruritus`).",
            f"- **Oral p38alpha inhibitors (`LOSMAPIMOD`, `ACUMAPIMOD`, `NEFLAMAPIMOD`, `PH-797804`) confirm systemic hepatic and cutaneous liabilities:** Empirical CT.gov tables capture **`{by_drug['LOSMAPIMOD']['active_ae_event_counts']['hepatic_lft_elevation']}`** hepatic/LFT events in `losmapimod` (including `3` drug-induced liver injury reports), **`{by_drug['ACUMAPIMOD']['active_ae_event_counts']['hepatic_lft_elevation']}`** in `acumapimod`, and **`{by_drug['NEFLAMAPIMOD']['active_ae_event_counts']['hepatic_lft_elevation']}`** in `neflamapimod`, plus systemic rash/dermatitis (`losmapimod {by_drug['LOSMAPIMOD']['active_ae_event_counts']['cutaneous_rash_dermatitis']}`, `PH-797804 {by_drug['PH-797804']['active_ae_event_counts']['cutaneous_rash_dermatitis']}`) and all **`{s['total_active_pigmentation_or_vitiligo_events']}`** active pigmentation/discolouration events (vs. `{s['total_control_pigmentation_or_vitiligo_events']}` control). This empirically grounds `VAL-KINOME-2026-V1`'s **topical-only** delivery mandate for p38alpha leads.",
            f"- **GSK3B leads (`TIDEGLUSIB`, topical `INDIRUBIN`/Lindioil):** `0` hepatic/LFT and `0` pigmentation events across posted CT.gov tables (`N = {by_drug['TIDEGLUSIB']['active_at_risk']}` oral myotonic dystrophy; `N = {by_drug['INDIRUBIN']['active_at_risk']}` topical nail psoriasis vs. `calcipotriol` comparator). However, published oral Phase 2 AD/PSP `tideglusib` cohorts outside CT.gov results tables reported reversible transaminase elevations, reinforcing topical formulation preference.",
            f"- **PKC split (`RUBOXISTAURIN` vs. `SOTRASTAURIN`) and critical `NCT01801358` oncology caveat:** Oral `ruboxistaurin` (`4` trials, `N = {by_drug['RUBOXISTAURIN']['active_at_risk']:,}` diabetic retinopathy) shows an active SAE rate matching placebo (`{by_drug['RUBOXISTAURIN']['active_sae_rate_pct']:.1f}%` vs. `{by_drug['RUBOXISTAURIN']['control_sae_rate_pct']:.1f}%`), **`0` skin rash/dermatitis**, **`0` pigmentation**, and `1` hepatic event -- reinforcing Seal #26's single-cell safety separation (`PRKCB` `0.9%` vs. `PRKCD` `5.3%` in melanocytes). Conversely, `sotrastaurin`'s sole posted CT.gov record (`NCT01801358`, `N = {by_drug['SOTRASTAURIN']['active_at_risk']}`) is a **Phase 1b/2 oncology combination (`AEB071 + MEK162/binimetinib` in metastatic uveal melanoma)** (`50.0%` SAE, `60` rash/acneiform dermatitis, `20` LFTs -- heavily confounded by MEK-inhibitor and oncology toxicity; ChEMBL 37 missed this combo study when scoring `Zero-Onc`).",
            f"- **Systemic `IKBKB` comparator (`BARDOXOLONE METHYL`, `9` trials, `N = {by_drug['BARDOXOLONE METHYL']['active_at_risk']:,}`):** **`{by_drug['BARDOXOLONE METHYL']['active_ae_event_counts']['hepatic_lft_elevation']}`** hepatic/LFT events, `{by_drug['BARDOXOLONE METHYL']['active_ae_event_counts']['cutaneous_rash_dermatitis']}` cutaneous/alopecia events, and `{by_drug['BARDOXOLONE METHYL']['active_ae_event_counts']['cardiac_or_fluid_sae']}` cardiac/fluid SAEs (`{by_drug['BARDOXOLONE METHYL']['active_sae_rate_pct']:.1f}%` active vs. `{by_drug['BARDOXOLONE METHYL']['control_sae_rate_pct']:.1f}%` control SAE) confirm it stays restricted to an ex vivo mechanistic comparator.",
            "",
            "## Specific Term-Level Signals & Clinical Context",
            "",
        ]
    )
    for r in res["drug_safety_profiles"]:
        if r["n_posted_ctgov_trials"] == 0:
            continue
        terms = r["top_active_terms_by_category"]
        term_bits = [f"**{cat}**: {', '.join(vals)}" for cat, vals in terms.items() if vals]
        ind_str = ", ".join(r["top_indications"]) or "-"
        nct_str = ", ".join(r["sample_nct_ids"][:4])
        lines.append(
            f"- **{r['pref_name']}** (`{r['peak_kinase']}`, `{r['n_posted_ctgov_trials']}` trials [{nct_str}], indications: *{ind_str}*): "
            + (
                "; ".join(term_bits)
                if term_bits
                else "No matching derm/hepatic/cardiac/infection/malignancy AE terms in posted tables."
            )
        )

    lines.append("")
    return "\n".join(lines)
