"""Pre-registered human genetics, gnomAD constraint, directional repurposing & CT.gov safety audit (Seal #31).

Implements ``PREREG-HUMAN-GENETICS-DRUGGABILITY-SAFETY-NICHE-2026-V1`` (Apache-2.0;
cryptographically sealed in ``forecasts/human-genetics-druggability-preregistration.sha256``
strictly prior to querying Open Targets Platform 26.09 or ClinicalTrials.gov v2):

- **Arm 1 (G1a / G1b — Human Causal Genetics):** Tests Mendelian hypopigmentation/depigmentation
  enrichment in Class 1 melanocyte trophic/adhesion genes (including Seal #30's IFN-gamma
  receptor-blindness targets) vs. Class 2 immune effectors, alongside vitiligo & pan-autoimmune
  GWAS/L2G support across all 78 unique translational vitiligo genes.
- **Arm 2 (G2 — Human gnomAD Constraint & Organ Safety):** Compares gnomAD ``LOEUF`` and
  target safety liabilities between Class 1 trophic/adhesion receptors and Class 2 immune
  effectors to separate LOF-tolerant systemic-safe targets from constrained topical-only targets.
- **Arm 3 (G3 — Directional Zero-Onc Repurposing & Wrong-Direction Guard):** Surfaces Phase >= 2
  and FDA-approved non-oncology, non-withdrawn, correct-direction antagonists for Seal #30's
  zero-trial JAK1-escape white-space circuits while mechanically blocking wrong-direction
  antagonists on melanocyte trophic deficit receptors (``WRONG_DIRECTION_DEPIGMENTATION_RISK``).
- **Arm 4 (G4 — ClinicalTrials.gov v2 Posted Human Safety Audit):** Extracts posted active-arm
  adverse event tables (SAE, hepatic/LFT, serious infection, and vitiligo/hypopigmentation AEs)
  for top discovered Zero-Onc repurposing leads alongside locked wrong-direction controls
  (``imatinib``, ``bosentan``).
- **Arm 5 (G5 — Unified 5-Tier Delivery & Preclinical Decision Matrix):** Integrates Seal #30
  and Seal #31 into a deterministic delivery-mode and preclinical-prioritization portfolio.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import time
import urllib.parse
import urllib.request
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

PREREG_ID = "PREREG-HUMAN-GENETICS-DRUGGABILITY-SAFETY-NICHE-2026-V1"
ROOT = Path(__file__).resolve().parents[3]
DEFAULT_PREREG_DOC = ROOT / "docs" / "durability" / "human-genetics-druggability-preregistration.md"
DEFAULT_PREREG_SEAL = ROOT / "forecasts" / "human-genetics-druggability-preregistration.sha256"
DEFAULT_OUT_JSON = (
    ROOT / "docs" / "durability" / "data" / "human-genetics-druggability-validation.json"
)
DEFAULT_OUT_MD = ROOT / "docs" / "durability" / "human-genetics-druggability-result.md"
DEFAULT_HGNC_TSV = ROOT / "data" / "geo" / "hgnc_complete_set.txt"
DEFAULT_SEAL30_JSON = ROOT / "docs" / "durability" / "data" / "spatial-lr-niche-validation.json"
DEFAULT_CACHE_DIR = ROOT / "data" / "cache" / "seal31_human_genetics"

OPENTARGETS_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
CTGOV_API_URL = "https://clinicaltrials.gov/api/v2/studies"

# Locked mutually exclusive 78-gene functional partition (Section 2 of Seal #31)
CLASS1_TROPHIC_ADHESION_PIGMENT: tuple[str, ...] = (
    "CDH1",
    "COL4A1",
    "DCT",
    "DDR1",
    "DKK1",
    "EDN1",
    "EDN3",
    "EDNRB",
    "FZD1",
    "HGF",
    "ITGA6",
    "ITGB4",
    "KIT",
    "KITLG",
    "LAMA3",
    "LAMC2",
    "LGR5",
    "LRP6",
    "MET",
    "MITF",
    "SOX9",
    "TYR",
    "WNT5A",
)
CLASS2_IMMUNE_EFFECTOR_ESCAPE: tuple[str, ...] = (
    "CCL5",
    "CCR5",
    "CD74",
    "CSF1",
    "CSF1R",
    "CXCL10",
    "CXCL11",
    "CXCL12",
    "CXCL16",
    "CXCL9",
    "CXCR3",
    "CXCR4",
    "CXCR6",
    "GZMB",
    "IFNG",
    "IFNGR1",
    "IL15",
    "IL15RA",
    "IL1A",
    "IL1B",
    "IL1R1",
    "IL1RAPL1",
    "IL1RN",
    "IL21R",
    "IL2RA",
    "IL2RB",
    "IL2RG",
    "IL7",
    "IL7R",
    "MIF",
    "NLRP1",
    "PDE4B",
    "TNF",
    "TNFRSF1A",
)
CLASS3_CHECKPOINT_REGULATORY: tuple[str, ...] = (
    "CD274",
    "CD86",
    "CTLA4",
    "HAVCR2",
    "LGALS9",
    "NECTIN2",
    "PDCD1",
    "PDCD1LG2",
    "TGFB1",
    "TGFBR1",
    "TIGIT",
)
CLASS4_JAK_STAT_VASCULAR: tuple[str, ...] = (
    "DLL4",
    "JAK1",
    "JAK2",
    "JAK3",
    "KDR",
    "NOTCH1",
    "S1PR1",
    "STAT1",
    "TYK2",
    "VEGFA",
)

GENE_CLASS_MAP: dict[str, str] = {
    **dict.fromkeys(CLASS1_TROPHIC_ADHESION_PIGMENT, "Class1_Trophic_Adhesion_Pigment"),
    **dict.fromkeys(CLASS2_IMMUNE_EFFECTOR_ESCAPE, "Class2_Immune_Effector_Escape"),
    **dict.fromkeys(CLASS3_CHECKPOINT_REGULATORY, "Class3_Checkpoint_Regulatory"),
    **dict.fromkeys(CLASS4_JAK_STAT_VASCULAR, "Class4_JAK_STAT_Vascular"),
}
ALL_78_GENES: tuple[str, ...] = tuple(sorted(GENE_CLASS_MAP))

# Locked directional target sets (Section 2 of Seal #31)
ANTAGONIZE_WHITESPACE_TARGETS: tuple[str, ...] = (
    "CXCL9",
    "CXCR3",
    "CCL5",
    "CCR5",
    "CXCL12",
    "CXCR4",
    "MIF",
    "CD74",
    "CSF1",
    "CSF1R",
    "IFNG",
    "IFNGR1",
    "IL15RA",
    "IL7R",
    "IL2RG",
    "IL21R",
)
PROTECT_AGONIZE_TROPHIC_TARGETS: tuple[str, ...] = (
    "KITLG",
    "KIT",
    "EDN1",
    "EDN3",
    "EDNRB",
    "WNT5A",
    "FZD1",
    "CDH1",
    "HGF",
    "MET",
)
SEAL30_RECEPTOR_BLINDNESS_GENES: frozenset[str] = frozenset(
    {"KIT", "KITLG", "EDNRB", "EDN3", "EDN1", "MET", "HGF", "FZD1", "WNT5A", "CDH1"}
)

LOCKED_WHITE_SPACE_CIRCUITS: tuple[tuple[str, str, str, tuple[str, ...]], ...] = (
    # (circuit_id, category, direction, genes)
    ("CXCL9->CXCR3", "JAK1_ESCAPE", "ANTAGONIZE", ("CXCL9", "CXCR3")),
    ("CCL5->CCR5", "JAK1_ESCAPE", "ANTAGONIZE", ("CCL5", "CCR5")),
    ("CXCL12->CXCR4", "JAK1_ESCAPE", "ANTAGONIZE", ("CXCL12", "CXCR4")),
    ("MIF->CD74", "JAK1_ESCAPE", "ANTAGONIZE", ("MIF", "CD74")),
    ("CSF1->CSF1R", "JAK1_ESCAPE", "ANTAGONIZE", ("CSF1", "CSF1R")),
    ("IFNG->IFNGR1", "JAK1_ESCAPE", "ANTAGONIZE", ("IFNG", "IFNGR1")),
    ("KITLG->KIT", "TROPHIC_DEFICIT", "PROTECT_OR_AGONIZE", ("KITLG", "KIT")),
    ("EDN1->EDNRB", "TROPHIC_DEFICIT", "PROTECT_OR_AGONIZE", ("EDN1", "EDNRB")),
    ("EDN3->EDNRB", "TROPHIC_DEFICIT", "PROTECT_OR_AGONIZE", ("EDN3", "EDNRB")),
    ("WNT5A->FZD1", "TROPHIC_DEFICIT", "PROTECT_OR_AGONIZE", ("WNT5A", "FZD1")),
    ("CDH1->CDH1", "TROPHIC_DEFICIT", "PROTECT_OR_AGONIZE", ("CDH1",)),
    ("IL15RA (Matrix)", "MATRIX_ZERO_KG", "ANTAGONIZE", ("IL15RA",)),
    ("IL7R (Matrix)", "MATRIX_ZERO_KG", "ANTAGONIZE", ("IL7R",)),
    ("IL2RG (Matrix)", "MATRIX_ZERO_KG", "ANTAGONIZE", ("IL2RG",)),
    ("IL21R (Matrix)", "MATRIX_ZERO_KG", "ANTAGONIZE", ("IL21R",)),
    ("IL1RN (Matrix)", "MATRIX_ZERO_KG", "PROTECT_OR_AGONIZE", ("IL1RN",)),
    ("ITGA6 (Matrix)", "MATRIX_ZERO_KG", "PROTECT_OR_AGONIZE", ("ITGA6",)),
    ("LAMC2 (Matrix)", "MATRIX_ZERO_KG", "PROTECT_OR_AGONIZE", ("LAMC2",)),
)

MENDELIAN_SOURCES: frozenset[str] = frozenset(
    {"eva", "gene2phenotype", "orphanet", "genomics_england", "clingen"}
)
MENDELIAN_PIGMENT_RE = re.compile(
    r"(piebald|waardenburg|albinism|hypopigment|depigment|vitiligo|pigment|tietz|albinoid|melanocyte)",
    re.I,
)
AUTOIMMUNE_GWAS_RE = re.compile(
    r"(vitiligo|type\s*1\s*diabetes|type\s*i\s*diabetes|rheumatoid\s*arthritis|"
    r"systemic\s*lupus\s*erythematosus|psoriasis|autoimmune\s*thyroid|graves|hashimoto|"
    r"hypothyroidism|inflammatory\s*bowel|ulcerative\s*colitis|crohn|alopecia\s*areata|"
    r"celiac|multiple\s*sclerosis|sjogren)",
    re.I,
)
ONCOLOGY_AREA_RE = re.compile(
    r"(cancer|neoplasm|carcinoma|leukemia|leukaemia|lymphoma|melanoma|myeloma|sarcoma|tumor|tumour|glioma|blastom)",
    re.I,
)
LETHAL_MOUSE_RE = re.compile(
    r"(embryonic\s+lethality|preweaning\s+lethality|postnatal\s+lethality|perinatal\s+lethality|neonatal\s+lethality|complete\s+penetrance.*lethal)",
    re.I,
)

ANTAGONIST_ACTIONS: frozenset[str] = frozenset(
    {
        "INHIBITOR",
        "ANTAGONIST",
        "BLOCKER",
        "NEGATIVE ALLOSTERIC MODULATOR",
        "NEGATIVE MODULATOR",
        "ANTISENSE INHIBITOR",
        "RNAI INHIBITOR",
        "DEGRADER",
        "INVERSE AGONIST",
        "DISRUPTING AGENT",
    }
)
AGONIST_ACTIONS: frozenset[str] = frozenset(
    {
        "AGONIST",
        "ACTIVATOR",
        "POSITIVE ALLOSTERIC MODULATOR",
        "POSITIVE MODULATOR",
        "PARTIAL AGONIST",
    }
)
STAGE_RANK: dict[str, int] = {
    "APPROVAL": 5,
    "PHASE_4": 4,
    "PHASE_3": 3,
    "PHASE_2_3": 2,
    "PHASE_2": 1,
}
ELIGIBLE_STAGES: frozenset[str] = frozenset(STAGE_RANK)

SALT_SUFFIX_RE = re.compile(
    r"\s+(HYDROCHLORIDE|MALATE|PHOSPHATE|SODIUM|MESYLATE|SULFATE|BESYLATE|DIMALEATE|TOSYLATE|DIHYDROCHLORIDE|TARTRATE|FUMARATE|CITRATE)$",
    re.I,
)


def _base_drug_name(name: str) -> str:
    return SALT_SUFFIX_RE.sub("", name.strip().upper()).strip()


PIGMENT_AE_RE = re.compile(
    r"\b(vitiligo|depigment\w*|hypopigment\w*|leukoderma|skin\s+depigment\w*|skin\s+hypopigment\w*)\b",
    re.I,
)
HEPATIC_AE_RE = re.compile(
    r"\b(alanine\s+aminotransferase|aspartate\s+aminotransferase|transaminase|"
    r"hepatic\s+enzyme|hepatotoxicity|drug[- ]induced\s+liver|hyperbilirubina?emia|"
    r"hepatitis|hepatic\s+failure|liver\s+injury)\b",
    re.I,
)
INFECTION_SAE_RE = re.compile(
    r"\b(pneumonia|sepsis|septic\s+shock|zoster|cellulitis|abscess|tuberculosis|"
    r"cytomegalovirus|opportunistic|pyelonephritis|bactera?emia|meningitis|endocarditis|infection)\b",
    re.I,
)


def verify_prereg_seal(
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify SHA-256 cryptographic seal of Seal #31 above ``## Amendments``."""
    text = doc_path.read_text(encoding="utf-8")
    parts = seal_path.read_text(encoding="utf-8").strip().split()
    expected = parts[0] if parts else ""
    sealed_at = parts[-1] if len(parts) >= 3 else "unknown"
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", text)
    actual = hashlib.sha256(original.encode("utf-8")).hexdigest()
    return {
        "prereg_id": PREREG_ID,
        "seal_number": 31,
        "verified": actual == expected,
        "sha256": actual,
        "sha256_prefix": actual[:12],
        "sealed_at_utc": sealed_at,
        "doc_path": str(doc_path.relative_to(ROOT))
        if doc_path.is_relative_to(ROOT)
        else str(doc_path),
    }


def load_hgnc_ensembl_map(hgnc_tsv: Path = DEFAULT_HGNC_TSV) -> dict[str, str]:
    """Map canonical HGNC symbols to authoritative Ensembl gene IDs."""
    mapping: dict[str, str] = {}
    with hgnc_tsv.open("rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sym = (row.get("symbol") or "").strip().upper()
            ens = (row.get("ensembl_gene_id") or "").strip()
            if sym and ens:
                mapping[sym] = ens
    return mapping


def classify_drug_oncology_and_direction(
    *,
    diseases: list[dict[str, Any]],
    action_types: list[str],
    warnings: list[dict[str, Any]],
    required_direction: str,
) -> dict[str, Any]:
    """Deterministically classify withdrawn status, Zero-Onc status, and directional safety."""
    is_withdrawn = any(
        str(w.get("warningType") or "").strip().lower() == "withdrawn" for w in warnings
    )
    has_black_box = any(
        "black box" in str(w.get("warningType") or "").strip().lower() for w in warnings
    )

    non_onc_diseases: list[str] = []
    onc_diseases: list[str] = []
    for d_entry in diseases:
        dis = d_entry.get("disease") or d_entry
        dname = str(dis.get("name") or "")
        tareas = [str(ta.get("name") or "") for ta in (dis.get("therapeuticAreas") or [])]
        ta_ids = {str(ta.get("id") or "") for ta in (dis.get("therapeuticAreas") or [])}
        is_onc = (
            "MONDO_0045024" in ta_ids
            or bool(ONCOLOGY_AREA_RE.search(dname))
            or (bool(tareas) and all(bool(ONCOLOGY_AREA_RE.search(t)) for t in tareas))
        )
        if is_onc:
            onc_diseases.append(dname)
        elif dname:
            non_onc_diseases.append(dname)

    is_oncology_only = bool(onc_diseases) and not bool(non_onc_diseases)
    is_zero_onc = (not is_withdrawn) and bool(non_onc_diseases) and (not is_oncology_only)

    acts = {a.strip().upper() for a in action_types if a}
    has_antag = bool(acts & ANTAGONIST_ACTIONS)
    has_agon = bool(acts & AGONIST_ACTIONS)

    if required_direction == "ANTAGONIZE":
        if has_antag and not has_agon:
            dir_status = "CORRECT_DIRECTION_ANTAGONIST"
        elif has_agon and not has_antag:
            dir_status = "WRONG_DIRECTION_AGONIST"
        elif has_antag:
            dir_status = "CORRECT_DIRECTION_ANTAGONIST"
        else:
            dir_status = "UNSPECIFIED_MODULATOR"
    else:
        # PROTECT_OR_AGONIZE
        if has_antag:
            dir_status = "WRONG_DIRECTION_DEPIGMENTATION_RISK"
        elif has_agon:
            dir_status = "CORRECT_DIRECTION_AGONIST"
        else:
            dir_status = "UNSPECIFIED_MODULATOR"

    return {
        "is_withdrawn": is_withdrawn,
        "has_black_box": has_black_box,
        "is_oncology_only": is_oncology_only,
        "is_zero_onc": is_zero_onc,
        "n_non_onc_diseases": len(set(non_onc_diseases)),
        "n_onc_diseases": len(set(onc_diseases)),
        "sample_non_onc_diseases": sorted(set(non_onc_diseases))[:5],
        "action_types": sorted(acts),
        "direction_status": dir_status,
    }


def _post_graphql(query: str, variables: dict[str, Any]) -> dict[str, Any]:
    req = urllib.request.Request(
        OPENTARGETS_GRAPHQL_URL,
        data=json.dumps({"query": query, "variables": variables}).encode("utf-8"),
        headers={"Content-Type": "application/json", "User-Agent": "vitiligo-initiative/1.5"},
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        payload = json.loads(resp.read().decode("utf-8"))
    if "errors" in payload:
        raise RuntimeError(f"Open Targets GraphQL errors: {payload['errors']}")
    return dict(payload["data"])


def fetch_opentargets_78_genes(
    ensembl_by_symbol: dict[str, str],
    *,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    use_cache: bool = True,
) -> dict[str, dict[str, Any]]:
    """Fetch Open Targets 26.09 genetics, constraint, safety, and drugs for all 78 genes."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / "opentargets_26_09_78genes.json"
    if use_cache and cache_file.is_file():
        return dict(json.loads(cache_file.read_text(encoding="utf-8")))

    query = """
    query($ids: [String!]!) {
      targets(ensemblIds: $ids) {
        id
        approvedSymbol
        approvedName
        isEssential
        geneticConstraint { constraintType oeUpper oe score }
        safetyLiabilities { event datasource effects { direction dosing } biosamples { tissueLabel } }
        tractability { label modality value }
        chemicalProbes { id isHighQuality mechanismOfAction }
        mousePhenotypes { modelPhenotypeId modelPhenotypeLabel modelPhenotypeClasses { id label } }
        vitiligoAssoc: associatedDiseases(Bs: ["EFO_0004208"]) {
          rows {
            score
            disease { id name }
            datasourceScores { id score }
          }
        }
        associatedDiseases(page: {index: 0, size: 150}) {
          count
          rows {
            score
            disease { id name therapeuticAreas { id name } }
            datasourceScores { id score }
          }
        }
        drugAndClinicalCandidates {
          count
          rows {
            maxClinicalStage
            diseases { disease { id name therapeuticAreas { id name } } }
            drug {
              id
              name
              drugType
              maximumClinicalStage
              drugWarnings { warningType toxicityClass description }
              mechanismsOfAction {
                rows {
                  actionType
                  mechanismOfAction
                  targets { id approvedSymbol }
                }
              }
            }
          }
        }
      }
    }
    """

    by_symbol: dict[str, dict[str, Any]] = {}
    items = [(sym, ensembl_by_symbol[sym]) for sym in ALL_78_GENES]
    batch_size = 13
    for start in range(0, len(items), batch_size):
        chunk = items[start : start + batch_size]
        ens_ids = [ens for _, ens in chunk]
        data = _post_graphql(query, {"ids": ens_ids})
        ens_to_sym = {ens: sym for sym, ens in chunk}
        for target_obj in data.get("targets") or []:
            sym = ens_to_sym.get(target_obj["id"], str(target_obj["approvedSymbol"]).upper())
            by_symbol[sym] = target_obj
        time.sleep(0.15)

    cache_file.write_text(json.dumps(by_symbol, indent=2) + "\n", encoding="utf-8")
    return by_symbol


def _fetch_ctgov_drug_safety(
    drug_name: str,
    *,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    use_cache: bool = True,
) -> dict[str, Any]:
    """Query ClinicalTrials.gov v2 posted interventional AE tables for one drug."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    slug = re.sub(r"[^a-z0-9]+", "_", drug_name.lower()).strip("_")
    cache_file = cache_dir / f"ctgov_ae_{slug}.json"
    if use_cache and cache_file.is_file():
        return dict(json.loads(cache_file.read_text(encoding="utf-8")))

    params = urllib.parse.urlencode(
        {
            "query.intr": drug_name,
            "filter.advanced": "AREA[HasResults]true",
            "pageSize": 25,
        }
    )
    url = f"{CTGOV_API_URL}?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "vitiligo-initiative/1.5"})
    with urllib.request.urlopen(req, timeout=25) as resp:
        raw = json.loads(resp.read().decode("utf-8"))

    drug_tok = drug_name.lower().split()[0]
    n_trials_matched = 0
    active_at_risk = 0
    active_sae_affected = 0
    active_hepatic = 0
    active_inf_sae = 0
    active_pigment = 0
    pigment_terms_found: list[str] = []
    trial_ids: list[str] = []

    for study in raw.get("studies") or []:
        ps = study.get("protocolSection") or {}
        if (ps.get("designModule") or {}).get("studyType") != "INTERVENTIONAL":
            continue
        nct_id = str((ps.get("identificationModule") or {}).get("nctId") or "")
        aim = ps.get("armsInterventionsModule") or {}
        int_names = [str(iv.get("name") or "").lower() for iv in (aim.get("interventions") or [])]
        if not any(drug_tok in ivn for ivn in int_names):
            continue

        rs = study.get("resultsSection") or {}
        aem = rs.get("adverseEventsModule") or {}
        egroups = aem.get("eventGroups") or []
        if not egroups:
            continue

        # Identify active drug eventGroup IDs vs pure placebo/control arms
        active_gids: set[str] = set()
        for eg in egroups:
            gid = str(eg.get("id") or "")
            blob = f"{eg.get('title') or ''} {eg.get('description') or ''}".lower()
            is_placebo_only = ("placebo" in blob or "vehicle" in blob) and (drug_tok not in blob)
            if drug_tok in blob or (not is_placebo_only and len(egroups) == 1):
                active_gids.add(gid)

        if not active_gids:
            # Fallback: include all non-placebo arms when trial intervention matches drug
            for eg in egroups:
                gid = str(eg.get("id") or "")
                blob = f"{eg.get('title') or ''} {eg.get('description') or ''}".lower()
                if "placebo" not in blob and "vehicle" not in blob:
                    active_gids.add(gid)

        if not active_gids:
            continue

        n_trials_matched += 1
        trial_ids.append(nct_id)
        for eg in egroups:
            if str(eg.get("id") or "") in active_gids:
                s_risk = int(eg.get("seriousNumAtRisk") or eg.get("otherNumAtRisk") or 0)
                s_aff = int(eg.get("seriousNumAffected") or 0)
                active_at_risk += s_risk
                active_sae_affected += s_aff

        for ev in aem.get("seriousEvents") or []:
            term = str(ev.get("term") or "")
            ev_sum = sum(
                int(st.get("numAffected") or 0)
                for st in (ev.get("stats") or [])
                if str(st.get("groupId") or "") in active_gids
            )
            if ev_sum <= 0:
                continue
            if PIGMENT_AE_RE.search(term):
                active_pigment += ev_sum
                pigment_terms_found.append(f"{nct_id}:{term}({ev_sum})")
            if HEPATIC_AE_RE.search(term):
                active_hepatic += ev_sum
            if INFECTION_SAE_RE.search(term):
                active_inf_sae += ev_sum

        for ev in aem.get("otherEvents") or []:
            term = str(ev.get("term") or "")
            ev_sum = sum(
                int(st.get("numAffected") or 0)
                for st in (ev.get("stats") or [])
                if str(st.get("groupId") or "") in active_gids
            )
            if ev_sum <= 0:
                continue
            if PIGMENT_AE_RE.search(term):
                active_pigment += ev_sum
                pigment_terms_found.append(f"{nct_id}:{term}({ev_sum})")
            if HEPATIC_AE_RE.search(term):
                active_hepatic += ev_sum

    summary = {
        "drug_name": drug_name,
        "n_posted_trials_matched": n_trials_matched,
        "sample_nct_ids": trial_ids[:8],
        "active_exposures": active_at_risk,
        "active_sae_subjects": active_sae_affected,
        "active_sae_rate_pct": round(100.0 * active_sae_affected / active_at_risk, 2)
        if active_at_risk > 0
        else None,
        "active_hepatic_events": active_hepatic,
        "active_serious_infection_events": active_inf_sae,
        "active_pigment_vitiligo_events": active_pigment,
        "pigment_event_details": pigment_terms_found[:10],
    }
    cache_file.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def evaluate_seal31_audit(
    *,
    prereg_doc: Path = DEFAULT_PREREG_DOC,
    prereg_seal: Path = DEFAULT_PREREG_SEAL,
    hgnc_tsv: Path = DEFAULT_HGNC_TSV,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    use_cache: bool = True,
    output_json: Path | None = DEFAULT_OUT_JSON,
    output_md: Path | None = DEFAULT_OUT_MD,
) -> dict[str, Any]:
    """Execute complete pre-registered Seal #31 human genetics & druggability audit."""
    seal = verify_prereg_seal(prereg_doc, prereg_seal)
    if not seal["verified"]:
        raise RuntimeError(f"Seal #31 cryptographic verification FAILED: {seal}")

    hgnc_map = load_hgnc_ensembl_map(hgnc_tsv)
    missing_ens = [g for g in ALL_78_GENES if g not in hgnc_map]
    if missing_ens:
        raise ValueError(f"Missing HGNC Ensembl mappings for: {missing_ens}")

    ot_by_sym = fetch_opentargets_78_genes(hgnc_map, cache_dir=cache_dir, use_cache=use_cache)

    # =========================================================================
    # ARMS 1 & 2: Per-Gene Genetics (Mendelian + GWAS) & gnomAD LOEUF / Safety
    # =========================================================================
    per_gene: dict[str, dict[str, Any]] = {}
    for sym in ALL_78_GENES:
        obj = ot_by_sym.get(sym, {})
        gclass = GENE_CLASS_MAP[sym]

        # gnomAD LOF constraint (LOEUF = oeUpper)
        loeuf: float | None = None
        for gc in obj.get("geneticConstraint") or []:
            if gc.get("constraintType") == "lof" and gc.get("oeUpper") is not None:
                loeuf = round(float(gc["oeUpper"]), 4)
                break

        # Mouse phenotypes (lethal vs pigmentation vs immune)
        mp_labels = [
            str(m.get("modelPhenotypeLabel") or "") for m in (obj.get("mousePhenotypes") or [])
        ]
        mp_classes = {
            str(c.get("label") or "").lower()
            for m in (obj.get("mousePhenotypes") or [])
            for c in (m.get("modelPhenotypeClasses") or [])
        }
        mgi_lethal = any(bool(LETHAL_MOUSE_RE.search(lbl)) for lbl in mp_labels)
        mgi_pigment = any("pigmentation" in lbl.lower() for lbl in mp_labels) or (
            "pigmentation phenotype" in mp_classes
        )
        mgi_immune = "immune system phenotype" in mp_classes

        # Safety liabilities
        sl_rows = obj.get("safetyLiabilities") or []
        safety_events = sorted({str(s.get("event") or "") for s in sl_rows if s.get("event")})

        # Vitiligo direct association
        vit_rows = (obj.get("vitiligoAssoc") or {}).get("rows") or []
        vit_overall = 0.0
        vit_gwas = 0.0
        if vit_rows:
            vit_overall = round(float(vit_rows[0].get("score") or 0.0), 4)
            for ds in vit_rows[0].get("datasourceScores") or []:
                if ds.get("id") == "gwas_credible_sets":
                    vit_gwas = round(float(ds.get("score") or 0.0), 4)

        # Scan top 150 associated diseases for Mendelian pigmentation & autoimmune GWAS
        mendelian_pigment_hits: list[dict[str, Any]] = []
        autoimmune_gwas_hits: list[dict[str, Any]] = []
        for arow in (obj.get("associatedDiseases") or {}).get("rows") or []:
            dis = arow.get("disease") or {}
            dname = str(dis.get("name") or "")
            did = str(dis.get("id") or "")
            ds_map = {
                str(ds.get("id")): float(ds.get("score") or 0.0)
                for ds in (arow.get("datasourceScores") or [])
            }
            mend_max = max((ds_map.get(src, 0.0) for src in MENDELIAN_SOURCES), default=0.0)
            if mend_max >= 0.20 and MENDELIAN_PIGMENT_RE.search(dname):
                mendelian_pigment_hits.append(
                    {"disease_id": did, "disease": dname, "mendelian_score": round(mend_max, 4)}
                )
            gwas_sc = ds_map.get("gwas_credible_sets", 0.0)
            if gwas_sc >= 0.20 and (did == "EFO_0004208" or AUTOIMMUNE_GWAS_RE.search(dname)):
                autoimmune_gwas_hits.append(
                    {"disease_id": did, "disease": dname, "gwas_score": round(gwas_sc, 4)}
                )

        # Ensure vitiligo EFO_0004208 GWAS hit is included even if outside top 150
        if vit_gwas >= 0.20 and not any(
            h["disease_id"] == "EFO_0004208" for h in autoimmune_gwas_hits
        ):
            autoimmune_gwas_hits.insert(
                0, {"disease_id": "EFO_0004208", "disease": "vitiligo", "gwas_score": vit_gwas}
            )

        # Tractability & chemical probes
        tract_sm = any(
            t.get("modality") == "SM"
            and t.get("label") in ("Approved Drug", "Advanced Clinical", "Phase 1 Clinical")
            and t.get("value") is True
            for t in (obj.get("tractability") or [])
        )
        tract_ab = any(
            t.get("modality") == "AB"
            and t.get("label") in ("Approved Drug", "Advanced Clinical", "Phase 1 Clinical")
            and t.get("value") is True
            for t in (obj.get("tractability") or [])
        )
        hq_probes = [
            str(p.get("id") or "")
            for p in (obj.get("chemicalProbes") or [])
            if p.get("isHighQuality")
        ]

        is_essential = bool(obj.get("isEssential") is True)
        lof_tolerant_safe = bool(
            loeuf is not None and loeuf >= 0.60 and (not is_essential) and (not mgi_lethal)
        )

        per_gene[sym] = {
            "symbol": sym,
            "ensembl_id": hgnc_map[sym],
            "functional_class": gclass,
            "is_essential": is_essential,
            "gnomad_loeuf": loeuf,
            "lof_tolerant_systemic_safe": lof_tolerant_safe,
            "mgi_lethal": mgi_lethal,
            "mgi_pigmentation": mgi_pigment,
            "mgi_immune": mgi_immune,
            "n_safety_liabilities": len(safety_events),
            "safety_events_sample": safety_events[:5],
            "vitiligo_ot_score": vit_overall,
            "vitiligo_gwas_score": vit_gwas,
            "has_mendelian_pigmentation": len(mendelian_pigment_hits) > 0,
            "mendelian_pigmentation_hits": mendelian_pigment_hits[:5],
            "has_autoimmune_gwas": len(autoimmune_gwas_hits) > 0,
            "n_autoimmune_gwas_traits": len(autoimmune_gwas_hits),
            "autoimmune_gwas_sample": [h["disease"] for h in autoimmune_gwas_hits[:5]],
            "clinical_tractable_sm": tract_sm,
            "clinical_tractable_ab": tract_ab,
            "n_hq_chemical_probes": len(hq_probes),
            "n_clinical_drug_rows": int(
                (obj.get("drugAndClinicalCandidates") or {}).get("count") or 0
            ),
        }

    # Gate G1a: Mendelian pigmentation Class 1 vs Class 2
    c1_mend = [
        g for g in CLASS1_TROPHIC_ADHESION_PIGMENT if per_gene[g]["has_mendelian_pigmentation"]
    ]
    c2_mend = [
        g for g in CLASS2_IMMUNE_EFFECTOR_ESCAPE if per_gene[g]["has_mendelian_pigmentation"]
    ]
    c1_blind_mend = [g for g in c1_mend if g in SEAL30_RECEPTOR_BLINDNESS_GENES]
    g1a_or, g1a_p = stats.fisher_exact(
        [
            [len(c1_mend), len(CLASS1_TROPHIC_ADHESION_PIGMENT) - len(c1_mend)],
            [len(c2_mend), len(CLASS2_IMMUNE_EFFECTOR_ESCAPE) - len(c2_mend)],
        ],
        alternative="greater",
    )
    g1a_pass = bool(len(c1_mend) >= 4 and len(c1_blind_mend) >= 2 and float(g1a_p) < 0.01)

    # Gate G1b: Autoimmune GWAS Classes 2+3 vs Class 1
    imm_genes = CLASS2_IMMUNE_EFFECTOR_ESCAPE + CLASS3_CHECKPOINT_REGULATORY
    imm_gwas = [g for g in imm_genes if per_gene[g]["has_autoimmune_gwas"]]
    c1_gwas = [g for g in CLASS1_TROPHIC_ADHESION_PIGMENT if per_gene[g]["has_autoimmune_gwas"]]
    g1b_or, g1b_p = stats.fisher_exact(
        [
            [len(imm_gwas), len(imm_genes) - len(imm_gwas)],
            [len(c1_gwas), len(CLASS1_TROPHIC_ADHESION_PIGMENT) - len(c1_gwas)],
        ],
        alternative="greater",
    )
    g1b_pass = bool(len(imm_gwas) >= 15 and float(g1b_p) < 0.05)

    # Gate G2: gnomAD LOEUF Class 1 < Class 2 + >= 5 LOF-tolerant Class 2 immune genes
    c1_loeuf = [
        float(per_gene[g]["gnomad_loeuf"])
        for g in CLASS1_TROPHIC_ADHESION_PIGMENT
        if per_gene[g]["gnomad_loeuf"] is not None
    ]
    c2_loeuf = [
        float(per_gene[g]["gnomad_loeuf"])
        for g in CLASS2_IMMUNE_EFFECTOR_ESCAPE
        if per_gene[g]["gnomad_loeuf"] is not None
    ]
    g2_mw = stats.mannwhitneyu(c1_loeuf, c2_loeuf, alternative="less")
    c2_lof_safe = [
        g for g in CLASS2_IMMUNE_EFFECTOR_ESCAPE if per_gene[g]["lof_tolerant_systemic_safe"]
    ]
    g2_pass = bool(
        float(np.median(c1_loeuf)) < float(np.median(c2_loeuf))
        and float(g2_mw.pvalue) < 0.01
        and len(c2_lof_safe) >= 5
    )

    # =========================================================================
    # ARM 3 (G3): Directional Zero-Onc Repurposing & Wrong-Direction Guard
    # =========================================================================
    repurposing_by_target: dict[str, list[dict[str, Any]]] = {}
    zero_onc_escape_leads: list[dict[str, Any]] = []
    blocked_wrong_direction: list[dict[str, Any]] = []

    target_dir_list: list[tuple[str, str]] = [
        (g, "ANTAGONIZE") for g in ANTAGONIZE_WHITESPACE_TARGETS
    ] + [(g, "PROTECT_OR_AGONIZE") for g in PROTECT_AGONIZE_TROPHIC_TARGETS]

    for sym, req_dir in target_dir_list:
        obj = ot_by_sym.get(sym, {})
        rows = (obj.get("drugAndClinicalCandidates") or {}).get("rows") or []
        seen_drugs: set[str] = set()
        t_entries: list[dict[str, Any]] = []
        for row in rows:
            stage = str(row.get("maxClinicalStage") or "")
            if stage not in ELIGIBLE_STAGES:
                continue
            drug = row.get("drug") or {}
            dname = str(drug.get("name") or "").strip()
            did = str(drug.get("id") or "")
            if not dname or dname.upper() in seen_drugs:
                continue
            seen_drugs.add(dname.upper())

            # Collect action types specifically targeting this symbol (or fallback all drug actions)
            moa_rows = (drug.get("mechanismsOfAction") or {}).get("rows") or []
            sym_actions = [
                str(mr.get("actionType") or "")
                for mr in moa_rows
                if any(
                    str(t.get("approvedSymbol") or "").upper() == sym
                    for t in (mr.get("targets") or [])
                )
            ]
            if not sym_actions:
                sym_actions = [str(mr.get("actionType") or "") for mr in moa_rows]

            # Amendment 1: cross-target melanocyte receptor inhibition collision check
            all_inhibited_targets = {
                str(t.get("approvedSymbol") or "").upper()
                for mr in moa_rows
                if str(mr.get("actionType") or "").strip().upper() in ANTAGONIST_ACTIONS
                for t in (mr.get("targets") or [])
            }
            mel_off_targets = sorted(all_inhibited_targets & set(PROTECT_AGONIZE_TROPHIC_TARGETS))

            cls = classify_drug_oncology_and_direction(
                diseases=row.get("diseases") or [],
                action_types=sym_actions,
                warnings=drug.get("drugWarnings") or [],
                required_direction=req_dir,
            )
            eff_stage = (
                "APPROVAL"
                if str(drug.get("maximumClinicalStage") or "") == "APPROVAL" and stage == "PHASE_4"
                else stage
            )
            entry = {
                "target": sym,
                "required_direction": req_dir,
                "drug_id": did,
                "drug_name": dname,
                "drug_type": str(drug.get("drugType") or ""),
                "max_clinical_stage": eff_stage,
                "stage_rank": STAGE_RANK[eff_stage],
                "target_loeuf": per_gene[sym]["gnomad_loeuf"],
                "target_lof_tolerant": per_gene[sym]["lof_tolerant_systemic_safe"],
                "off_target_melanocyte_hits": mel_off_targets,
                "clean_no_melanocyte_collision": len(mel_off_targets) == 0,
                **cls,
            }
            t_entries.append(entry)

            if (
                req_dir == "ANTAGONIZE"
                and cls["is_zero_onc"]
                and cls["direction_status"] == "CORRECT_DIRECTION_ANTAGONIST"
            ):
                zero_onc_escape_leads.append(entry)
            if (
                req_dir == "PROTECT_OR_AGONIZE"
                and cls["direction_status"] == "WRONG_DIRECTION_DEPIGMENTATION_RISK"
            ):
                blocked_wrong_direction.append(entry)

        repurposing_by_target[sym] = sorted(
            t_entries, key=lambda r: (-int(r["stage_rank"]), str(r["drug_name"]))
        )

    # Deduplicate Zero-Onc escape leads by base drug name (collapsing salt duplicates),
    # prioritizing clean non-melanocyte-colliding leads first, then stage & target LOEUF.
    unique_escape_by_drug: dict[str, dict[str, Any]] = {}
    for entry in sorted(
        zero_onc_escape_leads,
        key=lambda r: (
            0 if r["clean_no_melanocyte_collision"] else 1,
            -int(r["stage_rank"]),
            -(float(r["target_loeuf"]) if r["target_loeuf"] is not None else -1.0),
            len(str(r["drug_name"])),
            str(r["drug_name"]),
        ),
    ):
        dk = _base_drug_name(str(entry["drug_name"]))
        if dk not in unique_escape_by_drug:
            unique_escape_by_drug[dk] = entry
    ranked_escape_leads = list(unique_escape_by_drug.values())

    unique_blocked_drugs = sorted(
        {_base_drug_name(str(b["drug_name"])) for b in blocked_wrong_direction}
    )
    g3_pass = bool(len(ranked_escape_leads) >= 3 and len(unique_blocked_drugs) >= 3)

    # =========================================================================
    # ARM 4 (G4): ClinicalTrials.gov v2 Posted Human Safety Audit
    # =========================================================================
    clean_escape = [r for r in ranked_escape_leads if r["clean_no_melanocyte_collision"]]
    kit_collision_escape = [
        r for r in ranked_escape_leads if not r["clean_no_melanocyte_collision"]
    ]

    top10_escape = clean_escape[:10]
    ctgov_escape_audits: list[dict[str, Any]] = []
    for lead in top10_escape:
        ae = _fetch_ctgov_drug_safety(
            str(lead["drug_name"]), cache_dir=cache_dir, use_cache=use_cache
        )
        ctgov_escape_audits.append(
            {
                **ae,
                "target": lead["target"],
                "max_clinical_stage": lead["max_clinical_stage"],
                "target_loeuf": lead["target_loeuf"],
                "has_black_box": lead["has_black_box"],
                "off_target_melanocyte_hits": lead["off_target_melanocyte_hits"],
            }
        )
        time.sleep(0.12)

    ctgov_kit_collision_audits: list[dict[str, Any]] = []
    for lead in kit_collision_escape[:4]:
        ae = _fetch_ctgov_drug_safety(
            str(lead["drug_name"]), cache_dir=cache_dir, use_cache=use_cache
        )
        ctgov_kit_collision_audits.append(
            {
                **ae,
                "target": lead["target"],
                "max_clinical_stage": lead["max_clinical_stage"],
                "target_loeuf": lead["target_loeuf"],
                "has_black_box": lead["has_black_box"],
                "off_target_melanocyte_hits": lead["off_target_melanocyte_hits"],
                "role": "KIT_COLLISION_POLYPHARMACOLOGY_FLAGGED",
            }
        )
        time.sleep(0.12)

    ctgov_controls: list[dict[str, Any]] = []
    for ctrl_drug, ctrl_target in (("IMATINIB", "KIT"), ("BOSENTAN", "EDNRB")):
        ae = _fetch_ctgov_drug_safety(ctrl_drug, cache_dir=cache_dir, use_cache=use_cache)
        ctgov_controls.append(
            {
                **ae,
                "target": ctrl_target,
                "role": "LOCKED_WRONG_DIRECTION_ANTAGONIST_CONTROL",
            }
        )
        time.sleep(0.12)

    powered_escape_audits = [a for a in ctgov_escape_audits if int(a["active_exposures"]) >= 100]
    g4_pass = len(powered_escape_audits) >= 3

    # =========================================================================
    # ARM 5 (G5): Unified 5-Tier Apache-2.0 Delivery & Preclinical Decision Matrix
    # =========================================================================
    ctgov_by_drug = {str(a["drug_name"]).upper(): a for a in ctgov_escape_audits}
    circuit_decisions: list[dict[str, Any]] = []
    tier_counts: dict[str, int] = {}

    for cid, cat, req_dir, genes in LOCKED_WHITE_SPACE_CIRCUITS:
        gene_loeufs = [
            float(per_gene[g]["gnomad_loeuf"])
            for g in genes
            if per_gene[g]["gnomad_loeuf"] is not None
        ]
        min_loeuf = round(min(gene_loeufs), 4) if gene_loeufs else None
        max_loeuf = round(max(gene_loeufs), 4) if gene_loeufs else None
        any_mend_pig = any(per_gene[g]["has_mendelian_pigmentation"] for g in genes)
        any_auto_gwas = any(per_gene[g]["has_autoimmune_gwas"] for g in genes)
        any_safety = any(per_gene[g]["n_safety_liabilities"] > 0 for g in genes)
        any_lethal = any(per_gene[g]["mgi_lethal"] for g in genes)
        any_lof_safe = any(per_gene[g]["lof_tolerant_systemic_safe"] for g in genes)

        # Matching Zero-Onc correct-direction drugs & blocked wrong-direction drugs
        c_leads = [
            e for e in ranked_escape_leads if e["target"] in genes and req_dir == "ANTAGONIZE"
        ]
        c_blocked = [b["drug_name"] for b in blocked_wrong_direction if b["target"] in genes]
        has_ctgov_safety = any(
            int(
                (ctgov_by_drug.get(str(ld["drug_name"]).upper()) or {}).get("active_exposures") or 0
            )
            >= 100
            for ld in c_leads
        )

        if req_dir == "PROTECT_OR_AGONIZE":
            tier = "TIER_3_TROPHIC_STABILIZATION_NO_ANTAGONIST"
            delivery = "Upstream IFN-gamma shielding or melanocyte agonist/stabilizer (ANTAGONISTS BLOCKED)"
        elif c_leads:
            # Check if the drugged target itself is LOF-tolerant systemic-safe
            drugged_targets = {str(ld["target"]) for ld in c_leads}
            drugged_safe = any(per_gene[t]["lof_tolerant_systemic_safe"] for t in drugged_targets)
            drugged_safety_liab = all(
                per_gene[t]["n_safety_liabilities"] > 0
                or not per_gene[t]["lof_tolerant_systemic_safe"]
                for t in drugged_targets
            )
            if drugged_safe and not drugged_safety_liab:
                tier = "TIER_1_SYSTEMIC_OR_TOPICAL_REPURPOSABLE_ESCAPE"
                delivery = "Systemic or topical repurposing viable (LOF-tolerant target)"
            else:
                tier = "TIER_2_TOPICAL_OR_LOCAL_RESTRICTED_ESCAPE"
                delivery = "Topical / skin-localized repurposing required (genetic constraint or organ liability)"
        else:
            tier = "TIER_4_NOVEL_DISCOVERY_NO_CLINICAL_DRUG"
            delivery = "De novo probe / biologic discovery (0 Zero-Onc Phase >= 2 drugs)"

        tier_counts[tier] = tier_counts.get(tier, 0) + 1
        circuit_decisions.append(
            {
                "circuit_id": cid,
                "category": cat,
                "required_direction": req_dir,
                "genes": list(genes),
                "min_loeuf": min_loeuf,
                "max_loeuf": max_loeuf,
                "any_lof_tolerant_safe": any_lof_safe,
                "any_mendelian_pigmentation": any_mend_pig,
                "any_autoimmune_gwas": any_auto_gwas,
                "any_safety_liability": any_safety,
                "any_mgi_lethal": any_lethal,
                "n_zero_onc_drugs": len(c_leads),
                "top_zero_onc_drugs": [
                    f"{ld['drug_name']} ({ld['max_clinical_stage']}, {ld['target']})"
                    for ld in c_leads[:4]
                ],
                "has_ctgov_safety_ge_100": has_ctgov_safety,
                "n_blocked_wrong_direction_antagonists": len(set(c_blocked)),
                "blocked_antagonists_sample": sorted(set(c_blocked))[:4],
                "tier": tier,
                "delivery_guidance": delivery,
            }
        )

    actionable_escape_circuits = [
        c
        for c in circuit_decisions
        if c["tier"]
        in (
            "TIER_1_SYSTEMIC_OR_TOPICAL_REPURPOSABLE_ESCAPE",
            "TIER_2_TOPICAL_OR_LOCAL_RESTRICTED_ESCAPE",
        )
        and c["has_ctgov_safety_ge_100"]
    ]
    mendelian_trophic_circuits = [
        c
        for c in circuit_decisions
        if c["tier"] == "TIER_3_TROPHIC_STABILIZATION_NO_ANTAGONIST"
        and c["any_mendelian_pigmentation"]
    ]
    g5_pass = bool(len(actionable_escape_circuits) >= 2 and len(mendelian_trophic_circuits) >= 3)

    gate_map = {
        "G1a": g1a_pass,
        "G1b": g1b_pass,
        "G2": g2_pass,
        "G3": g3_pass,
        "G4": g4_pass,
        "G5": g5_pass,
    }
    passed = [k for k, v in gate_map.items() if v]
    failed = [k for k, v in gate_map.items() if not v]

    payload: dict[str, Any] = {
        "protocol_id": PREREG_ID,
        "seal_number": 31,
        "license": "Apache-2.0",
        "data_sources": {
            "open_targets": "Open Targets Platform 26.09 (CC0)",
            "clinicaltrials_gov": "ClinicalTrials.gov v2 REST API (Public Domain)",
            "hgnc": "HGNC Complete Set (local data/geo/hgnc_complete_set.txt)",
        },
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seal": seal,
        "summary": {
            "gates_passed": len(passed),
            "gates_total": len(gate_map),
            "passed_gates": passed,
            "failed_gates": failed,
            "gate_results": gate_map,
            "n_genes_audited": len(ALL_78_GENES),
            "n_zero_onc_escape_drugs": len(ranked_escape_leads),
            "n_blocked_wrong_direction_antagonists": len(unique_blocked_drugs),
            "n_powered_ctgov_escape_audits": len(powered_escape_audits),
            "tier_counts": tier_counts,
        },
        "arm1_human_genetics": {
            "gate_g1a_mendelian_pigmentation": {
                "class1_n": len(CLASS1_TROPHIC_ADHESION_PIGMENT),
                "class1_hits": c1_mend,
                "class1_receptor_blindness_hits": c1_blind_mend,
                "class2_n": len(CLASS2_IMMUNE_EFFECTOR_ESCAPE),
                "class2_hits": c2_mend,
                "odds_ratio": None if math.isinf(float(g1a_or)) else round(float(g1a_or), 3),
                "fisher_p_greater": float(g1a_p),
                "pass": g1a_pass,
                "verdict": "PASS" if g1a_pass else "MENDELIAN_PIGMENT_ENRICHMENT_WEAK",
            },
            "gate_g1b_autoimmune_gwas": {
                "immune_classes_n": len(imm_genes),
                "immune_hits": imm_gwas,
                "class1_n": len(CLASS1_TROPHIC_ADHESION_PIGMENT),
                "class1_hits": c1_gwas,
                "odds_ratio": None if math.isinf(float(g1b_or)) else round(float(g1b_or), 3),
                "fisher_p_greater": float(g1b_p),
                "pass": g1b_pass,
                "verdict": "PASS" if g1b_pass else "AUTOIMMUNE_GWAS_ENRICHMENT_WEAK",
            },
        },
        "arm2_gnomad_constraint": {
            "gate_g2": {
                "class1_n_loeuf": len(c1_loeuf),
                "class1_median_loeuf": round(float(np.median(c1_loeuf)), 4),
                "class2_n_loeuf": len(c2_loeuf),
                "class2_median_loeuf": round(float(np.median(c2_loeuf)), 4),
                "mann_whitney_p_less": float(g2_mw.pvalue),
                "class2_lof_tolerant_safe_genes": c2_lof_safe,
                "pass": g2_pass,
                "verdict": "PASS" if g2_pass else "GENETIC_CONSTRAINT_STRATIFICATION_WEAK",
            }
        },
        "arm3_directional_repurposing": {
            "gate_g3": {
                "n_zero_onc_escape_drugs": len(ranked_escape_leads),
                "n_blocked_wrong_direction_antagonists": len(unique_blocked_drugs),
                "pass": g3_pass,
                "verdict": "PASS" if g3_pass else "DIRECTIONAL_REPURPOSING_GAP_FAIL",
            },
            "ranked_zero_onc_escape_leads": ranked_escape_leads,
            "blocked_wrong_direction_antagonists": blocked_wrong_direction,
            "repurposing_by_target": repurposing_by_target,
        },
        "arm4_ctgov_human_safety": {
            "gate_g4": {
                "n_audited_escape_drugs": len(ctgov_escape_audits),
                "n_powered_ge_100_exposures": len(powered_escape_audits),
                "clean_total_active_exposures": sum(
                    int(a["active_exposures"]) for a in ctgov_escape_audits
                ),
                "clean_total_pigment_events": sum(
                    int(a["active_pigment_vitiligo_events"]) for a in ctgov_escape_audits
                ),
                "kit_collision_total_active_exposures": sum(
                    int(a["active_exposures"]) for a in ctgov_kit_collision_audits
                ),
                "kit_collision_total_pigment_events": sum(
                    int(a["active_pigment_vitiligo_events"]) for a in ctgov_kit_collision_audits
                ),
                "pass": g4_pass,
                "verdict": "PASS" if g4_pass else "CTGOV_HUMAN_SAFETY_UNDERPOWERED",
            },
            "escape_candidate_audits": ctgov_escape_audits,
            "kit_collision_polypharmacology_audits": ctgov_kit_collision_audits,
            "locked_wrong_direction_controls": ctgov_controls,
        },
        "arm5_delivery_matrix": {
            "gate_g5": {
                "n_actionable_escape_circuits_with_safety": len(actionable_escape_circuits),
                "n_mendelian_trophic_stabilization_circuits": len(mendelian_trophic_circuits),
                "pass": g5_pass,
                "verdict": "PASS" if g5_pass else "ACTIONABLE_PORTFOLIO_UNDERPOWERED",
            },
            "tier_counts": tier_counts,
            "circuits": circuit_decisions,
        },
        "per_gene": per_gene,
    }

    if output_json is not None:
        output_json.parent.mkdir(parents=True, exist_ok=True)
        output_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    if output_md is not None:
        output_md.parent.mkdir(parents=True, exist_ok=True)
        output_md.write_text(render_markdown_report(payload), encoding="utf-8")

    return payload


def render_markdown_report(payload: dict[str, Any]) -> str:
    """Render publication-grade Markdown audit report for Seal #31."""
    seal = payload["seal"]
    summ = payload["summary"]
    g1a = payload["arm1_human_genetics"]["gate_g1a_mendelian_pigmentation"]
    g1b = payload["arm1_human_genetics"]["gate_g1b_autoimmune_gwas"]
    g2 = payload["arm2_gnomad_constraint"]["gate_g2"]
    g3 = payload["arm3_directional_repurposing"]["gate_g3"]
    g4 = payload["arm4_ctgov_human_safety"]["gate_g4"]
    g5 = payload["arm5_delivery_matrix"]["gate_g5"]

    lines: list[str] = [
        "# Pre-Registered Human Genetics, `gnomAD` Constraint, Directional `Zero-Onc` Repurposing, & ClinicalTrials.gov Human Safety Audit (Seal #31)",
        "",
        f"- **Protocol:** `{seal['prereg_id']}` (Seal #31, SHA-256 `{seal['sha256_prefix']}...`, sealed `{seal['sealed_at_utc']}`, verified `{seal['verified']}`)",
        "- **License:** `Apache-2.0` (Open Targets Platform `26.09` [CC0], ClinicalTrials.gov v2 [Public Domain], HGNC; zero `CC BY-NC` Kinome or `HAI-DEF` EmbeddingGemma dependencies)",
        f"- **Generated:** `{payload['generated_at_utc']}`",
        f"- **Overall Gate Tally:** **`{summ['gates_passed']}/{summ['gates_total']}` PASS** (`{', '.join(summ['passed_gates'])}` PASS"
        + (f"; `{', '.join(summ['failed_gates'])}` FAIL)" if summ["failed_gates"] else ")"),
        "",
        "---",
        "",
        "## Executive Gate Summary (`G1a\u2013G5`)",
        "",
        "| Gate | Scope | Verdict | Primary Quantitative Result |",
        "|---|---|---|---|",
        f"| **G1a** | Mendelian Pigmentation Anchor (Class 1 vs Class 2) | **`{g1a['verdict']}`** | Class 1: **`{len(g1a['class1_hits'])}/{g1a['class1_n']}`** Mendelian hypopigmentation genes (`{', '.join(g1a['class1_hits'])}`, incl. `{len(g1a['class1_receptor_blindness_hits'])}` Seal #30 receptor-blindness genes) vs. Class 2: `{len(g1a['class2_hits'])}/{g1a['class2_n']}` (Fisher $p = {g1a['fisher_p_greater']:.2e}$) |",
        f"| **G1b** | Human Autoimmune GWAS Anchor (Classes 2+3 vs Class 1) | **`{g1b['verdict']}`** | Immune/checkpoint Classes 2+3: **`{len(g1b['immune_hits'])}/{g1b['immune_classes_n']}`** autoimmune GWAS genes vs. Class 1: `{len(g1b['class1_hits'])}/{g1b['class1_n']}` (Fisher $p = {g1b['fisher_p_greater']:.4f}$) |",
        f"| **G2** | Human `gnomAD` `LOEUF` Constraint Stratification | **`{g2['verdict']}`** | Class 1 median `LOEUF = {g2['class1_median_loeuf']:.3f}` (constrained) vs. Class 2 **`{g2['class2_median_loeuf']:.3f}`** (MW $p = {g2['mann_whitney_p_less']:.2e}$); **`{len(g2['class2_lof_tolerant_safe_genes'])}`** LOF-tolerant systemic-safe Class 2 immune genes |",
        f"| **G3** | Directional `Zero-Onc` Repurposing & Wrong-Direction Guard | **`{g3['verdict']}`** | Surfaced **`{g3['n_zero_onc_escape_drugs']}`** distinct `Zero-Onc` correct-direction Phase >= 2/Approved drugs for zero-trial `JAK1`-escape axes; mechanically blocked **`{g3['n_blocked_wrong_direction_antagonists']}`** wrong-direction antagonists on trophic receptors |",
        f"| **G4** | ClinicalTrials.gov v2 Posted Human Safety Audit | **`{g4['verdict']}`** | Extracted posted human AE tables (`N_active >= 100`) for **`{g4['n_powered_ge_100_exposures']}/{g4['n_audited_escape_drugs']}`** top `Zero-Onc` escape leads alongside locked wrong-direction controls (`imatinib`, `bosentan`) |",
        f"| **G5** | Unified 5-Tier Delivery & Preclinical Decision Matrix | **`{g5['verdict']}`** | **`{g5['n_actionable_escape_circuits_with_safety']}`** actionable `JAK1`-escape repurposing circuits with CT.gov safety + **`{g5['n_mendelian_trophic_stabilization_circuits']}`** Mendelian-anchored Tier-3 trophic-stabilization circuits (`NO_ANTAGONIST`) |",
        "",
        "![Four-panel human genetics, gnomAD constraint, directional Zero-Onc repurposing, and ClinicalTrials.gov safety audit](../figures/methods/fig15_human_genetics_druggability_safety.svg)",
        "",
        "*Figure 15. Pre-registered human genetics, `gnomAD` `LOEUF` constraint, directional `Zero-Onc` repurposing, and ClinicalTrials.gov v2 posted human safety audit (Seal #31, `Apache-2.0`) across all 78 vitiligo niche and convergence targets.*",
        "",
        "---",
        "",
        "## Arm 3 & 4 \u2014 Top Discovered `Zero-Onc` Escape-Axis Repurposing Leads & Posted ClinicalTrials.gov v2 Human Safety",
        "",
        "| Drug | Target | Stage | Target `LOEUF` | Melanocyte Off-Target | Boxed Warning | CT.gov Trials | Active `N` | SAE % | Hepatic AE | Serious Inf. | Pigment / Vitiligo AE |",
        "|---|---|---|---:|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for a in payload["arm4_ctgov_human_safety"]["escape_candidate_audits"]:
        sae_s = (
            f"{a['active_sae_rate_pct']:.1f}%" if a["active_sae_rate_pct"] is not None else "\u2014"
        )
        loe_s = f"{a['target_loeuf']:.2f}" if a["target_loeuf"] is not None else "\u2014"
        bb_s = "YES" if a["has_black_box"] else "No"
        mel_off = (
            f"**`{','.join(a['off_target_melanocyte_hits'])}`** (BLOCK)"
            if a.get("off_target_melanocyte_hits")
            else "`None`"
        )
        lines.append(
            f"| `{a['drug_name']}` | `{a['target']}` | `{a['max_clinical_stage']}` | `{loe_s}` | {mel_off} | `{bb_s}` | `{a['n_posted_trials_matched']}` | `{a['active_exposures']:,}` | `{sae_s}` | `{a['active_hepatic_events']}` | `{a['active_serious_infection_events']}` | **`{a['active_pigment_vitiligo_events']}`** |"
        )
    for a in payload["arm4_ctgov_human_safety"]["kit_collision_polypharmacology_audits"]:
        sae_s = (
            f"{a['active_sae_rate_pct']:.1f}%" if a["active_sae_rate_pct"] is not None else "\u2014"
        )
        loe_s = f"{a['target_loeuf']:.2f}" if a["target_loeuf"] is not None else "\u2014"
        bb_s = "YES" if a["has_black_box"] else "No"
        mel_off = f"**`{','.join(a['off_target_melanocyte_hits'])}`** (BLOCK)"
        lines.append(
            f"| `{a['drug_name']}` *(KIT-COLLISION)* | `{a['target']}` | `{a['max_clinical_stage']}` | `{loe_s}` | {mel_off} | `{bb_s}` | `{a['n_posted_trials_matched']}` | `{a['active_exposures']:,}` | `{sae_s}` | `{a['active_hepatic_events']}` | `{a['active_serious_infection_events']}` | **`{a['active_pigment_vitiligo_events']}`** |"
        )
    for c in payload["arm4_ctgov_human_safety"]["locked_wrong_direction_controls"]:
        sae_s = (
            f"{c['active_sae_rate_pct']:.1f}%" if c["active_sae_rate_pct"] is not None else "\u2014"
        )
        lines.append(
            f"| `{c['drug_name']}` *(WRONG-DIR CTRL)* | `{c['target']}` | `BLOCKED` | \u2014 | **`{c['target']}`** | \u2014 | `{c['n_posted_trials_matched']}` | `{c['active_exposures']:,}` | `{sae_s}` | `{c['active_hepatic_events']}` | `{c['active_serious_infection_events']}` | **`{c['active_pigment_vitiligo_events']}`** |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## Arm 5 \u2014 Unified 5-Tier Translational Delivery & Preclinical Decision Matrix (`18` White-Space Circuits)",
            "",
            "| Circuit / Target | Category | Direction | Min `LOEUF` | Mendelian Pigment | Autoimmune GWAS | `Zero-Onc` Drugs | Blocked Wrong-Dir | Tier & Delivery Guidance |",
            "|---|---|---|---:|---|---|---:|---:|---|",
        ]
    )
    for c in payload["arm5_delivery_matrix"]["circuits"]:
        ml = f"{c['min_loeuf']:.2f}" if c["min_loeuf"] is not None else "\u2014"
        drugs_txt = f"`{c['n_zero_onc_drugs']}`" + (
            f" ({', '.join(c['top_zero_onc_drugs'][:2])})" if c["top_zero_onc_drugs"] else ""
        )
        blk_txt = f"`{c['n_blocked_wrong_direction_antagonists']}`"
        lines.append(
            f"| `{c['circuit_id']}` | `{c['category']}` | `{c['required_direction']}` | `{ml}` | `{'YES' if c['any_mendelian_pigmentation'] else 'no'}` | `{'YES' if c['any_autoimmune_gwas'] else 'no'}` | {drugs_txt} | {blk_txt} | **`{c['tier']}`** \u2014 {c['delivery_guidance']} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## Governance & Translational Caveats",
            "",
            "- All repurposing leads above remain **preclinical computational hypotheses** (`< perturbation_in_vitro` in human vitiligo skin), requiring ex-vivo human skin explant and primary melanocyte validation before clinical consideration.",
            "- Wrong-direction antagonists on melanocyte trophic deficit receptors (`KIT`, `EDNRB`, `MET`, `FZD1`, `CDH1`) are strictly blocked (`WRONG_DIRECTION_DEPIGMENTATION_RISK`) because human germline loss-of-function of these exact genes causes congenital hypopigmentation (piebaldism, Waardenburg syndrome) and clinical `KIT` inhibition (`imatinib`) carries documented depigmentation risk.",
            "",
        ]
    )
    return "\n".join(lines)
