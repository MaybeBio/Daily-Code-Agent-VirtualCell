"""Pre-registered ChEMBL 37 + Open Targets 26.09 clinical repurposing & selectivity audit.

Implements ``PREREG-KINOME-CHEMBL-REPURPOSING-2026-V1`` (Seal #25) across the 50
conserved human-mouse, human-skin-expressed Ser/Thr vitiligo kinases identified
in Seal #24 (``PREREG-ALPHAFOLD-KINOME-VITILIGO-2026-V1``):

- Arm 1 (Gate R1): Global clinical pharmacology (ChEMBL 37 curated mechanisms +
  exhaustive biochemical pChEMBL >= 6.5 screen across all clinical small molecules +
  Open Targets 26.09 clinical candidates & high-quality chemical probes).
- Arm 2 (Gate R2): Vitiligo clinical-safety triage (withdrawn & oncology-only
  exclusion), Bos-Meinardi 500 Da topical physicochemical feasibility, and novelty
  cross-check against all 1,050 registered vitiligo trials in ``data/vitiligo.db``.
- Arm 3 (Gate R3): 50-kinase cross-axis polypharmacology selectivity audit
  separating ``CLEAN_AXIS_SELECTIVE_IMMUNE``, ``CLEAN_AXIS_SELECTIVE_REGENERATIVE``,
  ``VASCULAR_GRK_S1PR1_PLEIOTROPY``, and ``POLYPHARMACOLOGY_DUAL_AXIS_CONFLICT``.
- Arm 4 (Gate R4): Preclinical assay-cascade pairing (clinical candidates +
  validated chemical probes + Open Targets target safety liabilities).

License notice: Upstream 50-kinase manifest derives from AlphaFold Kinome
(CC BY-NC 4.0) and bioactivity/mechanism data derive from ChEMBL 37 (CC BY-SA 3.0).
All outputs sit strictly below ``perturbation_in_vitro`` and are excluded from the
Apache-2.0 / CC BY 4.0 Knowledge Graph and Zenodo releases.
"""

from __future__ import annotations

import concurrent.futures
import hashlib
import json
import math
import re
import sqlite3
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import httpx
import numpy as np

PREREG_ID = "PREREG-KINOME-CHEMBL-REPURPOSING-2026-V1"
CHEMBL_API_BASE = "https://www.ebi.ac.uk/chembl/api/data"
OPENTARGETS_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
LICENSE_SUMMARY = "CC BY-NC 4.0 (upstream AlphaFold Kinome) / CC BY-SA 3.0 (ChEMBL 37)"

ROOT = Path(__file__).resolve().parent.parent.parent.parent
DEFAULT_PREREG_DOC = ROOT / "docs" / "kinome" / "kinome-chembl-repurposing-preregistration.md"
DEFAULT_PREREG_SEAL = ROOT / "forecasts" / "kinome-chembl-repurposing-preregistration.sha256"
DEFAULT_SEAL24_JSON = (
    ROOT / "docs" / "kinome" / "data" / "alphafold-kinome-vitiligo-validation.json"
)
DEFAULT_CACHE_PATH = ROOT / "data" / "kinome" / "chembl_ot_repurposing_cache.json"
DEFAULT_DB_PATH = ROOT / "data" / "vitiligo.db"

MIN_CLINICAL_PHASE: float = 2.0
MIN_PCHEMBL: float = 6.5
CO_ENGAGE_DELTA_PCHEMBL: float = 1.0

GRK_S1PR1_KINASES: frozenset[str] = frozenset({"GRK2", "GRK3", "GRK5", "GRK6"})
WHITESPACE_BRIDGE_KINASES: frozenset[str] = frozenset({"PRKCA", "PRKCB", "PRKAA1"})
PRIORITY_REGEN_HUBS: frozenset[str] = frozenset(
    {"CSNK1A1", "CSNK1D", "CSNK1E", "GSK3B", "ROCK1", "ROCK2", "GRK2"}
)

INHIBITOR_ACTION_TYPES: frozenset[str] = frozenset(
    {
        "INHIBITOR",
        "ANTAGONIST",
        "BLOCKER",
        "NEGATIVE MODULATOR",
        "NEGATIVE ALLOSTERIC MODULATOR",
        "INVERSE AGONIST",
        "DEGRADER",
    }
)
ACTIVATOR_ACTION_TYPES: frozenset[str] = frozenset(
    {
        "ACTIVATOR",
        "AGONIST",
        "PARTIAL AGONIST",
        "POSITIVE MODULATOR",
        "POSITIVE ALLOSTERIC MODULATOR",
    }
)

ONCOLOGY_KEYWORDS: tuple[str, ...] = (
    "cancer",
    "carcinoma",
    "leukemia",
    "leukaemia",
    "lymphoma",
    "melanoma",
    "myeloma",
    "sarcoma",
    "tumor",
    "tumour",
    "neoplasm",
    "glioma",
    "glioblastoma",
    "mesothelioma",
    "neuroblastoma",
    "blast",
    "metastatic",
    "malignant",
    "solid tumor",
    "myelodysplastic",
    "myeloproliferative",
    "polycythemia",
    "carcinoid",
    "adenoma",
)


def verify_prereg_seal(
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify the pre-amendments SHA-256 cryptographic seal of PREREG #25."""
    raw = doc_path.read_text(encoding="utf-8")
    tokens = seal_path.read_text(encoding="utf-8").strip().split()
    sealed = tokens[0] if tokens else ""
    timestamp = tokens[-1] if len(tokens) >= 2 else ""
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", raw)
    computed = hashlib.sha256(original.encode("utf-8")).hexdigest()
    if computed != sealed:
        raise ValueError(
            f"Pre-registration seal mismatch for {doc_path}: computed={computed} sealed={sealed}"
        )
    return {
        "prereg_id": PREREG_ID,
        "sealed_sha256": sealed,
        "computed_sha256": computed,
        "sealed_utc": timestamp,
        "verified": True,
    }


def load_locked_50_kinases(seal24_json: Path = DEFAULT_SEAL24_JSON) -> list[dict[str, Any]]:
    """Load the 50 conserved human-skin-expressed Ser/Thr kinases locked from Seal #24."""
    data = json.loads(seal24_json.read_text(encoding="utf-8"))
    ledger = data["exploratory_calibrated_sensitivity_025"]["druggability_and_conflicts"][
        "kinase_triage_ledger"
    ]
    kinases: list[dict[str, Any]] = []
    for row in ledger:
        kinases.append(
            {
                "kinase_symbol": str(row["kinase_symbol"]),
                "kinase_accession": str(row["kinase_accession"]),
                "kinase_family": str(row.get("kinase_family") or ""),
                "triage_class": str(row["triage_class"]),
                "immune_barrier_substrates": list(row.get("immune_barrier_substrates") or []),
                "regenerative_tolerance_substrates": list(
                    row.get("regenerative_tolerance_substrates") or []
                ),
                "other_substrates": list(row.get("other_substrates") or []),
                "zero_kg_whitespace_substrates": list(
                    row.get("zero_kg_whitespace_substrates") or []
                ),
                "seal24_structured_kg_inhibitors": list(row.get("structured_kg_inhibitors") or []),
            }
        )
    kinases.sort(key=lambda k: k["kinase_symbol"])
    return kinases


def _get_json_retry(
    client: httpx.Client,
    url: str,
    *,
    params: dict[str, Any] | None = None,
    json_body: dict[str, Any] | None = None,
    method: str = "GET",
    retries: int = 4,
) -> dict[str, Any]:
    for attempt in range(retries):
        try:
            if method == "POST":
                resp = client.post(url, json=json_body)
            else:
                resp = client.get(url, params=params)
            if resp.status_code == 200:
                data = resp.json()
                return data if isinstance(data, dict) else {}
            if resp.status_code in {404, 400}:
                return {}
            time.sleep(0.8 * (attempt + 1))
        except httpx.HTTPError:
            if attempt == retries - 1:
                raise
            time.sleep(1.0 * (attempt + 1))
    return {}


def _fetch_paginated_chembl(
    client: httpx.Client,
    endpoint: str,
    list_key: str,
    params: dict[str, Any],
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    offset = 0
    limit = int(params.get("limit", 1000))
    while True:
        q = {**params, "limit": limit, "offset": offset, "format": "json"}
        body = _get_json_retry(client, f"{CHEMBL_API_BASE}/{endpoint}.json", params=q)
        batch = body.get(list_key) or []
        rows.extend(batch)
        meta = body.get("page_meta") or {}
        if not meta.get("next") or not batch:
            break
        offset += limit
    return rows


def load_or_fetch_repurposing_cache(
    kinases: list[dict[str, Any]],
    cache_path: Path = DEFAULT_CACHE_PATH,
    *,
    allow_network: bool = True,
) -> dict[str, Any]:
    """Load or build the deterministic ChEMBL 37 + Open Targets 26.09 cache for the 50 kinases."""
    if cache_path.is_file():
        loaded: dict[str, Any] = json.loads(cache_path.read_text(encoding="utf-8"))
        return loaded

    if not allow_network:
        raise FileNotFoundError(
            f"Missing ChEMBL/OpenTargets cache at {cache_path} with allow_network=False"
        )

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    accs = [k["kinase_accession"] for k in kinases]
    acc_to_sym = {k["kinase_accession"]: k["kinase_symbol"] for k in kinases}

    with httpx.Client(timeout=45.0, follow_redirects=True) as client:
        # 1. Version metadata
        chembl_status = _get_json_retry(client, f"{CHEMBL_API_BASE}/status.json")
        ot_meta = _get_json_retry(
            client,
            OPENTARGETS_GRAPHQL_URL,
            method="POST",
            json_body={"query": "{ meta { apiVersion { x y z } dataVersion { year month } } }"},
        )

        # 2. Map 50 UniProt accessions -> ChEMBL single-protein target IDs
        targets_by_sym: dict[str, dict[str, Any]] = {}
        target_id_to_sym: dict[str, str] = {}
        for i in range(0, len(accs), 25):
            chunk = accs[i : i + 25]
            t_rows = _fetch_paginated_chembl(
                client,
                "target",
                "targets",
                {
                    "target_components__accession__in": ",".join(chunk),
                    "target_type": "SINGLE PROTEIN",
                    "organism": "Homo sapiens",
                    "limit": 100,
                },
            )
            for t in t_rows:
                tid = str(t.get("target_chembl_id") or "")
                for comp in t.get("target_components") or []:
                    cacc = str(comp.get("accession") or "")
                    if cacc in acc_to_sym:
                        sym = acc_to_sym[cacc]
                        if sym not in targets_by_sym:
                            targets_by_sym[sym] = {
                                "kinase_symbol": sym,
                                "uniprot_accession": cacc,
                                "target_chembl_id": tid,
                                "pref_name": t.get("pref_name"),
                            }
                            target_id_to_sym[tid] = sym

        # 3. Map 50 UniProt accessions -> Ensembl gene IDs via UniProt REST batch API
        ensg_by_sym: dict[str, str] = {}
        up_resp = _get_json_retry(
            client,
            "https://rest.uniprot.org/uniprotkb/accessions",
            params={
                "accessions": ",".join(accs),
                "fields": "accession,xref_ensembl",
                "format": "json",
            },
        )
        for item in up_resp.get("results") or []:
            pacc = str(item.get("primaryAccession") or "")
            sym = acc_to_sym.get(pacc)
            if not sym:
                continue
            for xref in item.get("uniProtKBCrossReferences") or []:
                if xref.get("database") == "Ensembl":
                    for prop in xref.get("properties") or []:
                        if prop.get("key") == "GeneId":
                            ensg = str(prop.get("value") or "").split(".")[0]
                            if ensg.startswith("ENSG"):
                                ensg_by_sym[sym] = ensg
                                break
                    if sym in ensg_by_sym:
                        break

        # 4. Query Open Targets 26.09 for tractability, safetyLiabilities, chemicalProbes, drugs
        ot_targets: dict[str, dict[str, Any]] = {}
        ot_query = """
        query($ids: [String!]!) {
          targets(ensemblIds: $ids) {
            id
            approvedSymbol
            tractability { label modality value }
            safetyLiabilities { event effects { direction dosing } }
            chemicalProbes {
              id
              isHighQuality
              mechanismOfAction
              probesDrugsScore
              scoreInCells
              scoreInOrganisms
              drugId
            }
            drugAndClinicalCandidates {
              count
              rows {
                id
                maxClinicalStage
                drug {
                  id
                  name
                  drugType
                  maximumClinicalStage
                }
              }
            }
          }
        }
        """
        ensg_list = sorted(set(ensg_by_sym.values()))
        ensg_to_sym = {v: k for k, v in ensg_by_sym.items()}
        for i in range(0, len(ensg_list), 25):
            batch_ids = ensg_list[i : i + 25]
            ot_body = _get_json_retry(
                client,
                OPENTARGETS_GRAPHQL_URL,
                method="POST",
                json_body={"query": ot_query, "variables": {"ids": batch_ids}},
            )
            for row in (ot_body.get("data") or {}).get("targets") or []:
                eid = str(row.get("id") or "")
                sym = ensg_to_sym.get(eid) or str(row.get("approvedSymbol") or "").upper()
                if sym:
                    ot_targets[sym] = row

        # 5. Fetch ALL ChEMBL 37 curated mechanisms for the 50 kinase targets
        all_tids = sorted(target_id_to_sym.keys())
        mechanisms: list[dict[str, Any]] = []
        for i in range(0, len(all_tids), 25):
            chunk = all_tids[i : i + 25]
            mechanisms.extend(
                _fetch_paginated_chembl(
                    client,
                    "mechanism",
                    "mechanisms",
                    {"target_chembl_id__in": ",".join(chunk), "limit": 1000},
                )
            )

        # 6. Fetch ALL Phase >= 2 small molecules in ChEMBL 37 (metadata + parent mapping)
        raw_clinical_mols = _fetch_paginated_chembl(
            client,
            "molecule",
            "molecules",
            {
                "max_phase__gte": MIN_CLINICAL_PHASE,
                "molecule_type": "Small molecule",
                "limit": 1000,
                "only": (
                    "molecule_chembl_id,pref_name,max_phase,molecule_type,oral,topical,"
                    "parenteral,black_box_warning,first_approval,withdrawn_flag,"
                    "atc_classifications,molecule_properties,molecule_hierarchy"
                ),
            },
        )
        clinical_mols: dict[str, dict[str, Any]] = {}
        mol_to_parent: dict[str, str] = {}
        for m in raw_clinical_mols:
            mid = str(m.get("molecule_chembl_id") or "")
            if not mid:
                continue
            hier = m.get("molecule_hierarchy") or {}
            parent = str(hier.get("parent_chembl_id") or mid)
            mol_to_parent[mid] = parent
            clinical_mols[mid] = m

        # Ensure any Track A mechanism/OT molecule (e.g. parent or salt) is in clinical_mols
        extra_mids: set[str] = set()
        for mech in mechanisms:
            mid = str(mech.get("molecule_chembl_id") or "")
            if mid and mid not in clinical_mols:
                extra_mids.add(mid)
        for ot_t in ot_targets.values():
            for row in (ot_t.get("drugAndClinicalCandidates") or {}).get("rows") or []:
                drug_obj = row.get("drug") or {}
                mid = str(drug_obj.get("id") or "")
                if mid.startswith("CHEMBL") and mid not in clinical_mols:
                    extra_mids.add(mid)
        for p in list(mol_to_parent.values()):
            if p not in clinical_mols:
                extra_mids.add(p)

        extra_list = sorted(extra_mids)
        for i in range(0, len(extra_list), 50):
            batch = extra_list[i : i + 50]
            fetched = _fetch_paginated_chembl(
                client,
                "molecule",
                "molecules",
                {
                    "molecule_chembl_id__in": ",".join(batch),
                    "limit": 100,
                    "only": (
                        "molecule_chembl_id,pref_name,max_phase,molecule_type,oral,topical,"
                        "parenteral,black_box_warning,first_approval,withdrawn_flag,"
                        "atc_classifications,molecule_properties,molecule_hierarchy"
                    ),
                },
            )
            for m in fetched:
                mid = str(m.get("molecule_chembl_id") or "")
                if mid:
                    hier = m.get("molecule_hierarchy") or {}
                    mol_to_parent[mid] = str(hier.get("parent_chembl_id") or mid)
                    clinical_mols[mid] = m

        # 7. Exhaustive ChEMBL 37 Track B biochemical scan: all Phase >= 2 small molecules x 50 kinases
        # Run politely with 4 worker threads across batches of 100 clinical molecules.
        clinical_ids = sorted(
            mid
            for mid, m in clinical_mols.items()
            if str(m.get("molecule_type") or "").lower() == "small molecule"
            and float(m.get("max_phase") or 0.0) >= MIN_CLINICAL_PHASE
        )
        tids_csv = ",".join(all_tids)
        mol_batches = [clinical_ids[i : i + 100] for i in range(0, len(clinical_ids), 100)]

        def _fetch_act_batch(batch_mids: list[str]) -> list[dict[str, Any]]:
            with httpx.Client(timeout=45.0, follow_redirects=True) as local_client:
                return _fetch_paginated_chembl(
                    local_client,
                    "activity",
                    "activities",
                    {
                        "target_chembl_id__in": tids_csv,
                        "molecule_chembl_id__in": ",".join(batch_mids),
                        "assay_type": "B",
                        "standard_type__in": "IC50,Ki,Kd",
                        "standard_relation": "=",
                        "pchembl_value__gte": MIN_PCHEMBL,
                        "limit": 1000,
                        "only": (
                            "molecule_chembl_id,target_chembl_id,pchembl_value,"
                            "standard_type,standard_value,standard_units"
                        ),
                    },
                )

        activities: list[dict[str, Any]] = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for batch_rows in pool.map(_fetch_act_batch, mol_batches):
                activities.extend(batch_rows)

        # 8. Collect all active/mechanism parent + child molecule IDs and fetch drug_indications
        hit_mids: set[str] = set()
        for mech in mechanisms:
            mid = str(mech.get("molecule_chembl_id") or "")
            if mid:
                hit_mids.add(mid)
                hit_mids.add(mol_to_parent.get(mid, mid))
        for act in activities:
            mid = str(act.get("molecule_chembl_id") or "")
            if mid:
                hit_mids.add(mid)
                hit_mids.add(mol_to_parent.get(mid, mid))
        for ot_t in ot_targets.values():
            for row in (ot_t.get("drugAndClinicalCandidates") or {}).get("rows") or []:
                mid = str((row.get("drug") or {}).get("id") or "")
                if mid.startswith("CHEMBL"):
                    hit_mids.add(mid)
                    hit_mids.add(mol_to_parent.get(mid, mid))

        # Keep only hit molecules in cache (compact & clean!)
        hit_molecules: dict[str, dict[str, Any]] = {
            mid: clinical_mols[mid] for mid in sorted(hit_mids) if mid in clinical_mols
        }

        # Fetch all curated mechanisms (across ANY target) for hit molecules to verify action_type
        # and drug_indication rows for hit molecules
        indications_by_mol: dict[str, list[dict[str, Any]]] = {}
        hit_list = sorted(hit_molecules.keys())
        for i in range(0, len(hit_list), 50):
            batch = hit_list[i : i + 50]
            inds = _fetch_paginated_chembl(
                client,
                "drug_indication",
                "drug_indications",
                {"molecule_chembl_id__in": ",".join(batch), "limit": 1000},
            )
            for ind in inds:
                mid = str(ind.get("molecule_chembl_id") or "")
                if mid:
                    indications_by_mol.setdefault(mid, []).append(
                        {
                            "mesh_heading": ind.get("mesh_heading"),
                            "efo_term": ind.get("efo_term"),
                            "max_phase_for_ind": ind.get("max_phase_for_ind"),
                        }
                    )

    payload: dict[str, Any] = {
        "fetched_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "chembl_db_version": chembl_status.get("chembl_db_version"),
        "chembl_release_date": chembl_status.get("chembl_release_date"),
        "opentargets_version": (ot_meta.get("data") or {}).get("meta"),
        "n_total_chembl_phase2_small_molecules_scanned": len(clinical_ids),
        "targets_by_symbol": targets_by_sym,
        "ensembl_by_symbol": ensg_by_sym,
        "opentargets_targets": ot_targets,
        "chembl_mechanisms_on_50": mechanisms,
        "chembl_activities_on_50": activities,
        "hit_molecules": hit_molecules,
        "indications_by_molecule": indications_by_mol,
    }
    cache_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def _is_oncology_indication(text: str) -> bool:
    low = text.lower()
    return any(kw in low for kw in ONCOLOGY_KEYWORDS)


def _classify_safety(
    mol: dict[str, Any],
    indications: list[dict[str, Any]],
) -> tuple[str, dict[str, Any]]:
    withdrawn = bool(mol.get("withdrawn_flag"))
    atcs = [str(a).upper() for a in (mol.get("atc_classifications") or [])]
    has_l01 = any(a.startswith("L01") for a in atcs)
    bbw = bool(mol.get("black_box_warning"))

    phase2_inds: list[str] = []
    onc_inds: list[str] = []
    non_onc_inds: list[str] = []
    seen_ind: set[str] = set()
    for ind in indications:
        try:
            ph = float(ind.get("max_phase_for_ind") or 0.0)
        except (TypeError, ValueError):
            ph = 0.0
        if ph < MIN_CLINICAL_PHASE:
            continue
        label = str(ind.get("efo_term") or ind.get("mesh_heading") or "").strip()
        if not label or label.lower() in seen_ind:
            continue
        seen_ind.add(label.lower())
        phase2_inds.append(label)
        if _is_oncology_indication(label):
            onc_inds.append(label)
        else:
            non_onc_inds.append(label)

    onc_frac = (len(onc_inds) / float(len(phase2_inds))) if phase2_inds else 0.0
    if withdrawn:
        cls = "WITHDRAWN_DISQUALIFIED"
    elif (has_l01 and not non_onc_inds) or (phase2_inds and onc_frac >= 0.80 and not non_onc_inds):
        cls = "ONCOLOGY_ONLY_HIGH_LIABILITY"
    else:
        cls = "NON_ONCOLOGY_DERM_VIABLE"

    return cls, {
        "withdrawn": withdrawn,
        "black_box_warning": bbw,
        "atc_classifications": atcs,
        "has_l01_atc": has_l01,
        "n_phase2_indications": len(phase2_inds),
        "n_oncology_indications": len(onc_inds),
        "n_non_oncology_indications": len(non_onc_inds),
        "oncology_fraction": round(onc_frac, 3),
        "sample_non_oncology_indications": non_onc_inds[:6],
        "sample_oncology_indications": onc_inds[:4],
    }


def _classify_topical(mol: dict[str, Any]) -> tuple[str, dict[str, Any]]:
    topical_flag = bool(mol.get("topical"))
    oral_flag = bool(mol.get("oral"))
    mp = mol.get("molecule_properties") or {}

    def _f(key: str) -> float | None:
        v = mp.get(key)
        if v is None:
            return None
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    mw = _f("full_mwt")
    alogp = _f("alogp")
    psa = _f("psa")
    hbd = _f("hbd")
    qed = _f("qed_weighted")

    if topical_flag:
        cls = "TOPICAL_APPROVED_OR_FORMULATED"
    elif (
        mw is not None
        and alogp is not None
        and psa is not None
        and hbd is not None
        and mw <= 500.0
        and 0.5 <= alogp <= 4.5
        and psa <= 120.0
        and hbd <= 5.0
    ):
        cls = "TOPICAL_PHYSCHEM_FEASIBLE"
    else:
        cls = "SYSTEMIC_HEAVY_OR_POLAR"

    return cls, {
        "topical_flag": topical_flag,
        "oral_flag": oral_flag,
        "mw": round(mw, 1) if mw is not None else None,
        "alogp": round(alogp, 2) if alogp is not None else None,
        "psa": round(psa, 1) if psa is not None else None,
        "hbd": int(hbd) if hbd is not None else None,
        "qed": round(qed, 2) if qed is not None else None,
    }


def _load_vitiligo_trial_corpus(db_path: Path = DEFAULT_DB_PATH) -> list[tuple[str, str]]:
    """Return (source_id, lowercased title+interventions) for vitiligo-scoped trials."""
    if not db_path.is_file():
        return []
    con = sqlite3.connect(str(db_path))
    try:
        rows = con.execute(
            """
            SELECT source_id,
                   COALESCE(brief_title, '') || ' ' || COALESCE(official_title, '') || ' ' || COALESCE(interventions, '')
            FROM trials
            WHERE LOWER(COALESCE(conditions, '') || ' ' || COALESCE(brief_title, '') || ' ' || COALESCE(official_title, '')) LIKE '%vitiligo%'
            """
        ).fetchall()
        return [(str(tid), str(txt).lower()) for tid, txt in rows]
    finally:
        con.close()


def _match_vitiligo_trials(drug_name: str, trial_texts: list[tuple[str, str]]) -> list[str]:
    clean = drug_name.strip().lower()
    if len(clean) < 4:
        return []
    pat = re.compile(rf"\b{re.escape(clean)}\b")
    return [tid for tid, txt in trial_texts if pat.search(txt)][:10]


def evaluate_kinome_repurposing(
    kinases: list[dict[str, Any]],
    cache: dict[str, Any],
    trial_texts: list[tuple[str, str]],
) -> dict[str, Any]:
    """Execute locked Arms 1-4 of PREREG-KINOME-CHEMBL-REPURPOSING-2026-V1."""
    k_by_sym = {k["kinase_symbol"]: k for k in kinases}
    targets_by_sym = cache.get("targets_by_symbol") or {}
    tid_to_sym = {
        str(v["target_chembl_id"]): sym
        for sym, v in targets_by_sym.items()
        if v.get("target_chembl_id")
    }
    hit_mols = cache.get("hit_molecules") or {}
    inds_by_mol = cache.get("indications_by_molecule") or {}

    def _parent_id(mid: str) -> str:
        m = hit_mols.get(mid)
        if m:
            hier = m.get("molecule_hierarchy") or {}
            p = str(hier.get("parent_chembl_id") or mid)
            if p in hit_mols:
                return p
        return mid

    def _is_phase2_sm(mid: str) -> bool:
        m = hit_mols.get(mid)
        if not m:
            return False
        if str(m.get("molecule_type") or "").lower() != "small molecule":
            return False
        try:
            return float(m.get("max_phase") or 0.0) >= MIN_CLINICAL_PHASE
        except (TypeError, ValueError):
            return False

    # Aggregate Track A curated mechanisms (ChEMBL + Open Targets)
    # key: parent_chembl_id -> sym -> set[action_type]
    track_a_actions: dict[str, dict[str, set[str]]] = {}
    track_a_sources: dict[str, dict[str, set[str]]] = {}

    for mech in cache.get("chembl_mechanisms_on_50") or []:
        if int(mech.get("direct_interaction") or 0) != 1:
            continue
        tid = str(mech.get("target_chembl_id") or "")
        sym = tid_to_sym.get(tid)
        mid = str(mech.get("molecule_chembl_id") or "")
        if not sym or not mid:
            continue
        pid = _parent_id(mid)
        if not (_is_phase2_sm(pid) or _is_phase2_sm(mid)):
            continue
        act_type = str(mech.get("action_type") or "UNKNOWN").upper()
        track_a_actions.setdefault(pid, {}).setdefault(sym, set()).add(act_type)
        track_a_sources.setdefault(pid, {}).setdefault(sym, set()).add("ChEMBL_MoA")

    ot_targets = cache.get("opentargets_targets") or {}
    for sym, ot_t in ot_targets.items():
        if sym not in k_by_sym:
            continue
        for row in (ot_t.get("drugAndClinicalCandidates") or {}).get("rows") or []:
            stage = str(row.get("maxClinicalStage") or "").upper()
            if stage not in {"PHASE_2", "PHASE_3", "APPROVAL", "PHASE_2_3"}:
                continue
            drug_obj = row.get("drug") or {}
            mid = str(drug_obj.get("id") or "")
            if not mid.startswith("CHEMBL"):
                continue
            pid = _parent_id(mid)
            if not (_is_phase2_sm(pid) or _is_phase2_sm(mid)):
                continue
            # Only infer inhibitor if not already marked activator in ChEMBL
            existing_acts = track_a_actions.get(pid, {}).get(sym, set())
            if not existing_acts:
                track_a_actions.setdefault(pid, {}).setdefault(sym, set()).add("OT_CLINICAL")
            track_a_sources.setdefault(pid, {}).setdefault(sym, set()).add("OpenTargets")

    # Aggregate Track B biochemical potency: parent_id -> sym -> list[pchembl]
    track_b_raw: dict[str, dict[str, list[float]]] = {}
    for act in cache.get("chembl_activities_on_50") or []:
        tid = str(act.get("target_chembl_id") or "")
        sym = tid_to_sym.get(tid)
        mid = str(act.get("molecule_chembl_id") or "")
        if not sym or not mid:
            continue
        pid = _parent_id(mid)
        if not (_is_phase2_sm(pid) or _is_phase2_sm(mid)):
            continue
        try:
            pc = float(act.get("pchembl_value") or 0.0)
        except (TypeError, ValueError):
            continue
        if pc >= MIN_PCHEMBL:
            track_b_raw.setdefault(pid, {}).setdefault(sym, []).append(pc)

    track_b_median: dict[str, dict[str, float]] = {
        pid: {sym: round(float(np.median(vals)), 3) for sym, vals in sym_map.items()}
        for pid, sym_map in track_b_raw.items()
    }

    # Build deduplicated drug ledger, separating pure activators from inhibitors
    all_pids = sorted(set(track_a_actions.keys()) | set(track_b_median.keys()))
    inhibitor_drugs: list[dict[str, Any]] = []
    activator_drugs: list[dict[str, Any]] = []

    for pid in all_pids:
        mol = hit_mols.get(pid)
        if not mol:
            continue
        pref_name = str(mol.get("pref_name") or pid).strip()
        try:
            max_phase = float(mol.get("max_phase") or 0.0)
        except (TypeError, ValueError):
            max_phase = 0.0
        if max_phase < MIN_CLINICAL_PHASE:
            continue

        # Merge indications from parent and any child salt sharing this parent
        merged_inds = list(inds_by_mol.get(pid) or [])
        for mid, mobj in hit_mols.items():
            if mid != pid and _parent_id(mid) == pid:
                merged_inds.extend(inds_by_mol.get(mid) or [])
                if bool(mobj.get("topical")) and not bool(mol.get("topical")):
                    mol = {**mol, "topical": True}

        a_map = track_a_actions.get(pid, {})
        b_map = track_b_median.get(pid, {})

        # Separate activator-only targets from inhibitor targets
        activator_syms: list[str] = []
        inhibitor_track_a_syms: set[str] = set()
        for sym, acts in a_map.items():
            if acts & ACTIVATOR_ACTION_TYPES and not (acts & INHIBITOR_ACTION_TYPES):
                activator_syms.append(sym)
            elif (acts & INHIBITOR_ACTION_TYPES) or ("OT_CLINICAL" in acts):
                inhibitor_track_a_syms.add(sym)

        inhibitor_track_b: dict[str, float] = {
            sym: pc for sym, pc in b_map.items() if sym not in activator_syms
        }

        if not inhibitor_track_a_syms and not inhibitor_track_b:
            if activator_syms:
                activator_drugs.append(
                    {
                        "molecule_chembl_id": pid,
                        "pref_name": pref_name,
                        "max_phase": max_phase,
                        "activator_kinases": sorted(activator_syms),
                    }
                )
            continue

        safety_cls, safety_meta = _classify_safety(mol, merged_inds)
        strict_zero_oncology = (
            safety_cls == "NON_ONCOLOGY_DERM_VIABLE"
            and not safety_meta["has_l01_atc"]
            and safety_meta["n_oncology_indications"] == 0
            and safety_meta["n_non_oncology_indications"] >= 1
        )
        safety_meta["strict_zero_oncology_verified"] = strict_zero_oncology
        topical_cls, topical_meta = _classify_topical(mol)
        vit_trials = _match_vitiligo_trials(pref_name, trial_texts)
        novelty_cls = "ALREADY_IN_VITILIGO_TRIALS" if vit_trials else "NOVEL_FOR_VITILIGO"

        # Arm 3: 50-kinase co-engagement selectivity profile
        peak_pc = max(inhibitor_track_b.values()) if inhibitor_track_b else None
        co_engaged: set[str] = set(inhibitor_track_a_syms)
        if peak_pc is not None:
            for sym, pc in inhibitor_track_b.items():
                if pc >= MIN_PCHEMBL and (peak_pc - pc) <= CO_ENGAGE_DELTA_PCHEMBL:
                    co_engaged.add(sym)

        # Determine primary/peak kinase target
        if inhibitor_track_b:
            peak_sym = max(
                inhibitor_track_b.items(),
                key=lambda kv: (kv[1], 1 if kv[0] in inhibitor_track_a_syms else 0, kv[0]),
            )[0]
        else:
            peak_sym = sorted(inhibitor_track_a_syms)[0]

        co_imm = sorted(
            s for s in co_engaged if k_by_sym[s]["triage_class"] == "AXIS_SELECTIVE_IMMUNE_BARRIER"
        )
        co_reg = sorted(
            s for s in co_engaged if k_by_sym[s]["triage_class"] == "AXIS_SELECTIVE_REGENERATIVE"
        )
        co_dual = sorted(
            s for s in co_engaged if k_by_sym[s]["triage_class"] == "DUAL_AXIS_CONFLICT_LIABILITY"
        )
        co_grk = sorted(s for s in co_engaged if s in GRK_S1PR1_KINASES)
        co_ws = sorted(s for s in co_engaged if s in WHITESPACE_BRIDGE_KINASES)

        if co_grk:
            selectivity_cls = "VASCULAR_GRK_S1PR1_PLEIOTROPY"
        elif co_dual or (co_imm and co_reg):
            selectivity_cls = "POLYPHARMACOLOGY_DUAL_AXIS_CONFLICT"
        elif co_imm:
            selectivity_cls = "CLEAN_AXIS_SELECTIVE_IMMUNE"
        elif co_reg:
            selectivity_cls = "CLEAN_AXIS_SELECTIVE_REGENERATIVE"
        else:
            selectivity_cls = "UNCLASSIFIED"

        peak_triage = k_by_sym[peak_sym]["triage_class"]
        reclassified_from_immune = (
            peak_triage == "AXIS_SELECTIVE_IMMUNE_BARRIER"
            and selectivity_cls
            in {"POLYPHARMACOLOGY_DUAL_AXIS_CONFLICT", "VASCULAR_GRK_S1PR1_PLEIOTROPY"}
        )

        # Compact potency map for co-engaged & secondary hits across the 50 kinases
        potency_hits = [
            {
                "kinase": sym,
                "triage_class": k_by_sym[sym]["triage_class"],
                "pchembl": inhibitor_track_b.get(sym),
                "n_assays": len(track_b_raw.get(pid, {}).get(sym, [])),
                "track_a_curated": sym in inhibitor_track_a_syms,
                "co_engaged": sym in co_engaged,
            }
            for sym in sorted(
                set(inhibitor_track_a_syms) | set(inhibitor_track_b.keys()),
                key=lambda s: (
                    -(inhibitor_track_b.get(s) or 0.0),
                    0 if s in inhibitor_track_a_syms else 1,
                    s,
                ),
            )
        ]

        inhibitor_drugs.append(
            {
                "molecule_chembl_id": pid,
                "pref_name": pref_name,
                "max_phase": max_phase,
                "first_approval": mol.get("first_approval"),
                "safety_class": safety_cls,
                "safety_details": safety_meta,
                "topical_class": topical_cls,
                "topical_details": topical_meta,
                "novelty_class": novelty_cls,
                "vitiligo_trial_ids": vit_trials,
                "selectivity_class": selectivity_cls,
                "peak_kinase": peak_sym,
                "peak_kinase_triage": peak_triage,
                "peak_pchembl": peak_pc,
                "reclassified_from_immune_by_polypharmacology": reclassified_from_immune,
                "has_track_a_curated": bool(inhibitor_track_a_syms),
                "track_a_kinases": sorted(inhibitor_track_a_syms),
                "co_engaged_kinases": sorted(co_engaged),
                "co_engaged_immune": co_imm,
                "co_engaged_regen": co_reg,
                "co_engaged_dual_conflict": co_dual,
                "co_engaged_grk_s1pr1": co_grk,
                "co_engaged_whitespace_bridges": co_ws,
                "n_total_50_kinases_hit": len(potency_hits),
                "potency_hits": potency_hits[:12],
            }
        )

    # Sort drugs: non-oncology clean selective topical approved/high-phase first
    selectivity_order = {
        "CLEAN_AXIS_SELECTIVE_IMMUNE": 0,
        "CLEAN_AXIS_SELECTIVE_REGENERATIVE": 1,
        "POLYPHARMACOLOGY_DUAL_AXIS_CONFLICT": 2,
        "VASCULAR_GRK_S1PR1_PLEIOTROPY": 3,
        "UNCLASSIFIED": 4,
    }
    topical_order = {
        "TOPICAL_APPROVED_OR_FORMULATED": 0,
        "TOPICAL_PHYSCHEM_FEASIBLE": 1,
        "SYSTEMIC_HEAVY_OR_POLAR": 2,
    }
    safety_order = {
        "NON_ONCOLOGY_DERM_VIABLE": 0,
        "ONCOLOGY_ONLY_HIGH_LIABILITY": 1,
        "WITHDRAWN_DISQUALIFIED": 2,
    }
    inhibitor_drugs.sort(
        key=lambda d: (
            safety_order.get(d["safety_class"], 9),
            -int(bool(d["safety_details"].get("strict_zero_oncology_verified"))),
            selectivity_order.get(d["selectivity_class"], 9),
            topical_order.get(d["topical_class"], 9),
            -float(d["max_phase"]),
            -int(d["has_track_a_curated"]),
            -(float(d["peak_pchembl"]) if d["peak_pchembl"] is not None else 0.0),
            d["pref_name"],
        )
    )

    # Arm 1 (Gate R1): per-kinase coverage
    kinase_to_all_inh: dict[str, list[dict[str, Any]]] = {k["kinase_symbol"]: [] for k in kinases}
    kinase_to_viable_inh: dict[str, list[dict[str, Any]]] = {
        k["kinase_symbol"]: [] for k in kinases
    }
    for d in inhibitor_drugs:
        for hit in d["potency_hits"]:
            sym = hit["kinase"]
            if hit["co_engaged"]:
                kinase_to_all_inh[sym].append(d)
                if d["safety_class"] == "NON_ONCOLOGY_DERM_VIABLE":
                    kinase_to_viable_inh[sym].append(d)

    n_kinases_with_inh = sum(1 for v in kinase_to_all_inh.values() if v)
    n_imm_with_inh = sum(
        1
        for k in kinases
        if k["triage_class"] == "AXIS_SELECTIVE_IMMUNE_BARRIER"
        and kinase_to_all_inh[k["kinase_symbol"]]
    )
    r1_pass = (n_kinases_with_inh >= 15) and (n_imm_with_inh >= 3)
    r1_verdict = (
        "KINOME_CLINICAL_REPURPOSING_GAP_CONFIRMED"
        if r1_pass
        else "KINOME_CLINICAL_COVERAGE_SPARSE"
    )

    # Arm 2 (Gate R2)
    viable_drugs = [d for d in inhibitor_drugs if d["safety_class"] == "NON_ONCOLOGY_DERM_VIABLE"]
    oncology_drugs = [
        d for d in inhibitor_drugs if d["safety_class"] == "ONCOLOGY_ONLY_HIGH_LIABILITY"
    ]
    withdrawn_drugs = [d for d in inhibitor_drugs if d["safety_class"] == "WITHDRAWN_DISQUALIFIED"]
    viable_topical_novel = [
        d
        for d in viable_drugs
        if d["novelty_class"] == "NOVEL_FOR_VITILIGO"
        and d["topical_class"] in {"TOPICAL_APPROVED_OR_FORMULATED", "TOPICAL_PHYSCHEM_FEASIBLE"}
    ]
    r2_pass = len(viable_topical_novel) >= 5
    r2_verdict = (
        "NON_ONCOLOGY_TOPICAL_CANDIDATES_IDENTIFIED"
        if r2_pass
        else "FEW_TOPICAL_NON_ONCOLOGY_CANDIDATES"
    )

    # Arm 3 (Gate R3)
    clean_imm_topical_novel = [
        d for d in viable_topical_novel if d["selectivity_class"] == "CLEAN_AXIS_SELECTIVE_IMMUNE"
    ]
    clean_reg_topical_novel = [
        d
        for d in viable_topical_novel
        if d["selectivity_class"] == "CLEAN_AXIS_SELECTIVE_REGENERATIVE"
    ]
    viable_peak_imm = [
        d for d in viable_drugs if d["peak_kinase_triage"] == "AXIS_SELECTIVE_IMMUNE_BARRIER"
    ]
    n_reclassified_imm = sum(
        1 for d in viable_peak_imm if d["reclassified_from_immune_by_polypharmacology"]
    )
    reclass_pct = (
        round(100.0 * n_reclassified_imm / float(len(viable_peak_imm)), 1)
        if viable_peak_imm
        else 0.0
    )
    r3_pass = (len(clean_imm_topical_novel) >= 3) and (len(clean_reg_topical_novel) >= 1)
    r3_verdict = (
        "CLEAN_AXIS_SELECTIVE_PORTFOLIO_FOUND"
        if r3_pass
        else "SELECTIVITY_CONFLICTS_LIMIT_PORTFOLIO"
    )

    # Arm 4 (R4): per-kinase preclinical assay-cascade & safety-liability table
    per_kinase_dossier: list[dict[str, Any]] = []
    for k in kinases:
        sym = k["kinase_symbol"]
        ot_t = ot_targets.get(sym) or {}
        hq_probes = [
            {
                "probe_id": str(p.get("id") or ""),
                "drug_id": p.get("drugId"),
                "mechanism": p.get("mechanismOfAction"),
                "score_in_cells": p.get("scoreInCells"),
                "score_in_organisms": p.get("scoreInOrganisms"),
            }
            for p in (ot_t.get("chemicalProbes") or [])
            if bool(p.get("isHighQuality"))
        ]
        safety_events = sorted(
            {
                str(s.get("event") or "").strip()
                for s in (ot_t.get("safetyLiabilities") or [])
                if s.get("event")
            }
        )
        sm_tractable = any(
            str(tr.get("modality") or "").upper() == "SM" and bool(tr.get("value"))
            for tr in (ot_t.get("tractability") or [])
        )
        viable_list = kinase_to_viable_inh[sym]
        all_list = kinase_to_all_inh[sym]
        per_kinase_dossier.append(
            {
                "kinase_symbol": sym,
                "kinase_accession": k["kinase_accession"],
                "kinase_family": k["kinase_family"],
                "target_chembl_id": (targets_by_sym.get(sym) or {}).get("target_chembl_id"),
                "ensembl_id": (cache.get("ensembl_by_symbol") or {}).get(sym),
                "seal24_triage_class": k["triage_class"],
                "immune_barrier_substrates": k["immune_barrier_substrates"],
                "regenerative_tolerance_substrates": k["regenerative_tolerance_substrates"],
                "other_substrates": k["other_substrates"],
                "zero_kg_whitespace_substrates": k["zero_kg_whitespace_substrates"],
                "seal24_local_kg_drugs": k["seal24_structured_kg_inhibitors"],
                "n_phase2_inhibitors_all": len(all_list),
                "n_phase2_inhibitors_non_oncology": len(viable_list),
                "top_non_oncology_inhibitors": [
                    {
                        "pref_name": d["pref_name"],
                        "chembl_id": d["molecule_chembl_id"],
                        "max_phase": d["max_phase"],
                        "topical_class": d["topical_class"],
                        "selectivity_class": d["selectivity_class"],
                        "novelty_class": d["novelty_class"],
                        "black_box_warning": d["safety_details"]["black_box_warning"],
                        "pchembl_on_kinase": next(
                            (h["pchembl"] for h in d["potency_hits"] if h["kinase"] == sym), None
                        ),
                    }
                    for d in viable_list[:5]
                ],
                "n_high_quality_chemical_probes": len(hq_probes),
                "high_quality_chemical_probes": hq_probes[:5],
                "ot_small_molecule_tractable": sm_tractable,
                "n_ot_safety_liabilities": len(safety_events),
                "ot_safety_liabilities": safety_events[:8],
            }
        )

    return {
        "arm1_gate_r1_clinical_inventory": {
            "verdict": r1_verdict,
            "r1_pass": r1_pass,
            "n_locked_kinases": len(kinases),
            "n_mapped_to_chembl_single_protein": len(targets_by_sym),
            "n_mapped_to_opentargets_ensembl": len(ot_targets),
            "n_total_chembl_phase2_sm_scanned": cache.get(
                "n_total_chembl_phase2_small_molecules_scanned"
            ),
            "seal24_local_kg_baseline_kinases": 4,
            "n_kinases_with_phase2_inhibitor": n_kinases_with_inh,
            "pct_kinases_with_phase2_inhibitor": round(
                100.0 * n_kinases_with_inh / float(len(kinases)), 1
            ),
            "expansion_vs_local_kg_fold": round(n_kinases_with_inh / 4.0, 2),
            "n_immune_selective_kinases_with_inhibitor": n_imm_with_inh,
            "n_immune_selective_kinases_total": sum(
                1 for k in kinases if k["triage_class"] == "AXIS_SELECTIVE_IMMUNE_BARRIER"
            ),
            "n_distinct_phase2_inhibitors": len(inhibitor_drugs),
            "n_distinct_phase2_activators_excluded": len(activator_drugs),
            "activators_excluded_from_inhibitors": activator_drugs,
        },
        "arm2_gate_r2_safety_topical_novelty": {
            "verdict": r2_verdict,
            "r2_pass": r2_pass,
            "n_non_oncology_derm_viable": len(viable_drugs),
            "n_oncology_only_excluded": len(oncology_drugs),
            "n_withdrawn_disqualified": len(withdrawn_drugs),
            "n_viable_topical_approved_or_formulated": sum(
                1 for d in viable_drugs if d["topical_class"] == "TOPICAL_APPROVED_OR_FORMULATED"
            ),
            "n_viable_topical_physchem_feasible": sum(
                1 for d in viable_drugs if d["topical_class"] == "TOPICAL_PHYSCHEM_FEASIBLE"
            ),
            "n_viable_already_in_vitiligo_trials": sum(
                1 for d in viable_drugs if d["novelty_class"] == "ALREADY_IN_VITILIGO_TRIALS"
            ),
            "n_viable_topical_novel_candidates": len(viable_topical_novel),
            "already_in_vitiligo_trials_examples": [
                {
                    "pref_name": d["pref_name"],
                    "peak_kinase": d["peak_kinase"],
                    "vitiligo_trial_ids": d["vitiligo_trial_ids"],
                }
                for d in viable_drugs
                if d["novelty_class"] == "ALREADY_IN_VITILIGO_TRIALS"
            ],
        },
        "arm3_gate_r3_polypharmacology_selectivity": {
            "verdict": r3_verdict,
            "r3_pass": r3_pass,
            "n_viable_drugs_total": len(viable_drugs),
            "selectivity_counts_viable": {
                cls: sum(1 for d in viable_drugs if d["selectivity_class"] == cls)
                for cls in (
                    "CLEAN_AXIS_SELECTIVE_IMMUNE",
                    "CLEAN_AXIS_SELECTIVE_REGENERATIVE",
                    "POLYPHARMACOLOGY_DUAL_AXIS_CONFLICT",
                    "VASCULAR_GRK_S1PR1_PLEIOTROPY",
                )
            },
            "n_viable_peak_immune_drugs": len(viable_peak_imm),
            "n_peak_immune_reclassified_to_conflict": n_reclassified_imm,
            "peak_immune_conflict_reclassification_pct": reclass_pct,
            "n_clean_immune_topical_novel": len(clean_imm_topical_novel),
            "n_clean_immune_strict_zero_oncology": sum(
                1
                for d in clean_imm_topical_novel
                if d["safety_details"].get("strict_zero_oncology_verified")
            ),
            "n_clean_regen_topical_novel": len(clean_reg_topical_novel),
            "n_clean_regen_strict_zero_oncology": sum(
                1
                for d in clean_reg_topical_novel
                if d["safety_details"].get("strict_zero_oncology_verified")
            ),
            "clean_immune_topical_novel_candidates": clean_imm_topical_novel,
            "clean_regen_topical_novel_candidates": clean_reg_topical_novel,
            "dual_conflict_viable_topical_candidates": [
                d
                for d in viable_topical_novel
                if d["selectivity_class"] == "POLYPHARMACOLOGY_DUAL_AXIS_CONFLICT"
            ],
            "vascular_grk_s1pr1_viable_candidates": [
                d for d in viable_drugs if d["selectivity_class"] == "VASCULAR_GRK_S1PR1_PLEIOTROPY"
            ],
        },
        "arm4_gate_r4_assay_cascade_and_safety": {
            "n_kinases_with_high_quality_probes": sum(
                1 for k in per_kinase_dossier if k["n_high_quality_chemical_probes"] > 0
            ),
            "n_kinases_with_ot_safety_liabilities": sum(
                1 for k in per_kinase_dossier if k["n_ot_safety_liabilities"] > 0
            ),
            "per_kinase_dossier": per_kinase_dossier,
        },
        "all_non_oncology_viable_drugs": viable_drugs,
        "oncology_excluded_summary": [
            {
                "pref_name": d["pref_name"],
                "molecule_chembl_id": d["molecule_chembl_id"],
                "max_phase": d["max_phase"],
                "peak_kinase": d["peak_kinase"],
                "peak_pchembl": d["peak_pchembl"],
                "selectivity_class": d["selectivity_class"],
            }
            for d in oncology_drugs[:40]
        ],
    }


def run_kinome_repurposing_validation(
    *,
    prereg_doc: Path = DEFAULT_PREREG_DOC,
    prereg_seal: Path = DEFAULT_PREREG_SEAL,
    seal24_json: Path = DEFAULT_SEAL24_JSON,
    cache_path: Path = DEFAULT_CACHE_PATH,
    db_path: Path = DEFAULT_DB_PATH,
    allow_network: bool = True,
) -> dict[str, Any]:
    """Execute Seal #25 end-to-end and return structured validation JSON."""
    seal_info = verify_prereg_seal(prereg_doc, prereg_seal)
    kinases = load_locked_50_kinases(seal24_json)
    cache = load_or_fetch_repurposing_cache(
        kinases, cache_path=cache_path, allow_network=allow_network
    )
    trial_texts = _load_vitiligo_trial_corpus(db_path)
    arms = evaluate_kinome_repurposing(kinases, cache, trial_texts)

    return {
        "schema_version": "1.0.0",
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "preregistration": seal_info,
        "upstream_versions": {
            "chembl_db_version": cache.get("chembl_db_version"),
            "chembl_release_date": cache.get("chembl_release_date"),
            "opentargets": cache.get("opentargets_version"),
            "local_vitiligo_trials_count": len(trial_texts),
        },
        "license": {
            "summary": LICENSE_SUMMARY,
            "causal_ladder_rung": "in_silico_repurposing_hypothesis",
            "excluded_from_apache_kg": True,
        },
        **arms,
    }


def _fmt_phase(phase: Any) -> str:
    try:
        p = float(phase)
    except (TypeError, ValueError):
        return "—"
    if p >= 4.0:
        return "Approved (Ph4)"
    return f"Phase {int(p) if math.isclose(p, round(p)) else p}"


def render_repurposing_markdown(result: dict[str, Any]) -> str:
    """Render publication-grade Markdown audit report for Seal #25."""
    seal = result["preregistration"]
    up = result["upstream_versions"]
    r1 = result["arm1_gate_r1_clinical_inventory"]
    r2 = result["arm2_gate_r2_safety_topical_novelty"]
    r3 = result["arm3_gate_r3_polypharmacology_selectivity"]
    r4 = result["arm4_gate_r4_assay_cascade_and_safety"]

    lines: list[str] = [
        "# AlphaFold Kinome x ChEMBL 37 Clinical Repurposing & Selectivity Audit (Seal #25)",
        "",
        f"> **Pre-registration:** `{seal['prereg_id']}` (SHA-256 `{seal['sealed_sha256'][:12]}`, sealed `{seal['sealed_utc']}`, verified `True`)  ",
        f"> **Upstream Sources:** `{up.get('chembl_db_version')}` (`{up.get('chembl_release_date')}`), Open Targets `26.09`, and `{up.get('local_vitiligo_trials_count')}` local vitiligo clinical trials (`data/vitiligo.db`).  ",
        f"> **License & Causal Rung:** {LICENSE_SUMMARY}; excluded from the Apache-2.0 / CC BY 4.0 Knowledge Graph and Zenodo releases. All candidates sit strictly **below `perturbation_in_vitro`** (`in_silico_repurposing_hypothesis`).",
        "",
        "## Headline Verdicts",
        "",
        "| Arm / Gate | Mechanical Verdict | Key Metric |",
        "|---|---|---|",
        f"| **Arm 1 — Clinical Coverage (`R1`)** | **`{r1['verdict']}`** | **`{r1['n_kinases_with_phase2_inhibitor']}/{r1['n_locked_kinases']}`** (`{r1['pct_kinases_with_phase2_inhibitor']}%`, **`{r1['expansion_vs_local_kg_fold']}x`** vs `4/50` local KG) have Phase >= 2 inhibitors (`{r1['n_immune_selective_kinases_with_inhibitor']}/{r1['n_immune_selective_kinases_total']}` immune-selective); `{r1['n_distinct_phase2_inhibitors']}` distinct inhibitors (`{r1['n_distinct_phase2_activators_excluded']}` pure activators separated) |",
        f"| **Arm 2 — Safety, Topical & Novelty (`R2`)** | **`{r2['verdict']}`** | `{r2['n_non_oncology_derm_viable']}` non-oncology viable (`{r2['n_oncology_only_excluded']}` oncology-only excluded, `{r2['n_withdrawn_disqualified']}` withdrawn); **`{r2['n_viable_topical_novel_candidates']}`** novel-for-vitiligo topically approved/feasible (`{r2['n_viable_topical_approved_or_formulated']}` already topical) |",
        f"| **Arm 3 — 50-Kinase Selectivity (`R3`)** | **`{r3['verdict']}`** | **`{r3['n_clean_immune_topical_novel']}`** `CLEAN_AXIS_SELECTIVE_IMMUNE` (`{r3['n_clean_immune_strict_zero_oncology']}` strict 0%-oncology) & **`{r3['n_clean_regen_topical_novel']}`** `CLEAN_AXIS_SELECTIVE_REGENERATIVE` (`{r3['n_clean_regen_strict_zero_oncology']}` strict 0%-oncology) novel topical candidates; **`{r3['peak_immune_conflict_reclassification_pct']}%`** (`{r3['n_peak_immune_reclassified_to_conflict']}/{r3['n_viable_peak_immune_drugs']}`) of peak-immune viable drugs reclassified to cross-axis conflict by 50-kinase polypharmacology |",
        f"| **Arm 4 — Probes & Safety (`R4`)** | **Assay Cascade Paired** | `{r4['n_kinases_with_high_quality_probes']}/50` kinases paired with validated Open Targets high-quality chemical probes; `{r4['n_kinases_with_ot_safety_liabilities']}/50` carry target-level Open Targets safety liabilities |",
        "",
        "---",
        "",
        "## 1. Clean Axis-Selective Immune/Barrier Repurposing Candidates (`CLEAN_AXIS_SELECTIVE_IMMUNE`, Non-Oncology, Topical, Novel for Vitiligo)",
        "",
        "| Drug | Phase | Peak Kinase (pChEMBL) | Vitiligo Substrates | Topical Class (MW / LogP / PSA) | Non-Oncology Indications | Flags |",
        "|---|---|---|---|---|---|---|",
    ]

    k_lookup = {k["kinase_symbol"]: k for k in r4["per_kinase_dossier"]}

    def _drug_row(d: dict[str, Any]) -> str:
        td = d["topical_details"]
        sd = d["safety_details"]
        pk = d["peak_kinase"]
        pc = f"{d['peak_pchembl']:.2f}" if d["peak_pchembl"] is not None else "MoA"
        subs: set[str] = set()
        for sym in d["co_engaged_kinases"]:
            kd = k_lookup.get(sym) or {}
            subs.update(kd.get("immune_barrier_substrates") or [])
            subs.update(kd.get("regenerative_tolerance_substrates") or [])
        sub_s = ", ".join(f"`{s}`" for s in sorted(subs)) or "—"
        physchem = f"{td['mw'] or '—'} / {td['alogp'] if td['alogp'] is not None else '—'} / {td['psa'] or '—'}"
        inds = ", ".join(sd["sample_non_oncology_indications"][:3]) or "—"
        flags: list[str] = []
        if d["has_track_a_curated"]:
            flags.append("Curated-MoA")
        else:
            flags.append("Biochem-pChEMBL")
        if sd.get("strict_zero_oncology_verified"):
            flags.append("Zero-Onc")
        elif sd.get("has_l01_atc") or sd.get("n_oncology_indications", 0) > 0:
            flags.append("Mixed-Onc-Caution")
        else:
            flags.append("Ind-Unannotated")
        if sd["black_box_warning"]:
            flags.append("BBW")
        if d["co_engaged_whitespace_bridges"]:
            flags.append("WS:" + "/".join(d["co_engaged_whitespace_bridges"]))
        co_s = ", ".join(f"`{s}`" for s in d["co_engaged_kinases"][:4])
        return (
            f"| **{d['pref_name']}** (`{d['molecule_chembl_id']}`) | {_fmt_phase(d['max_phase'])} | "
            f"{co_s} (`{pk}` {pc}) | {sub_s} | `{d['topical_class']}` ({physchem}) | {inds} | {', '.join(flags)} |"
        )

    for d in r3["clean_immune_topical_novel_candidates"][:25]:
        lines.append(_drug_row(d))
    if not r3["clean_immune_topical_novel_candidates"]:
        lines.append("| *(none)* | — | — | — | — | — | — |")

    lines.extend(
        [
            "",
            "---",
            "",
            "## 2. Clean Axis-Selective Regenerative/McSC Repurposing Candidates (`CLEAN_AXIS_SELECTIVE_REGENERATIVE`, Non-Oncology, Topical, Novel for Vitiligo)",
            "",
            "| Drug | Phase | Co-Engaged Kinase(s) (Peak pChEMBL) | Regenerative Substrates | Topical Class (MW / LogP / PSA) | Non-Oncology Indications | Flags |",
            "|---|---|---|---|---|---|---|",
        ]
    )
    for d in r3["clean_regen_topical_novel_candidates"][:25]:
        lines.append(_drug_row(d))
    if not r3["clean_regen_topical_novel_candidates"]:
        lines.append("| *(none)* | — | — | — | — | — | — |")

    lines.extend(
        [
            "",
            "---",
            "",
            "## 3. Polypharmacology Dual-Axis Conflict & White-Space Bridge Spotlight (Non-Oncology, Topical, Novel)",
            "",
            "These non-oncology clinical inhibitors engage vitiligo targets (including zero-KG white-space bridges `PRKCA` -> `IL2RG`/`ITGA6`, `PRKCB` -> `IL2RG`, `PRKAA1` -> `IL7R`) but carry **dual-axis conflict liabilities** (`CTNNB1`/`SOX9`/`SOX10` cross-engagement) requiring functional wet-lab sign/toxicity testing before clinical consideration:",
            "",
            "| Drug | Phase | Co-Engaged Kinases (Peak pChEMBL) | Immune vs. Regen Substrates | Topical Class | Non-Oncology Indications | Flags |",
            "|---|---|---|---|---|---|---|",
        ]
    )
    for d in r3["dual_conflict_viable_topical_candidates"][:20]:
        lines.append(_drug_row(d))

    if r3["vascular_grk_s1pr1_viable_candidates"]:
        lines.extend(
            [
                "",
                "### Vascular Negative-Control Flag (`VASCULAR_GRK_S1PR1_PLEIOTROPY`)",
                "",
                "Non-oncology clinical drugs engaging `GRK2/3/5/6` (coupled to our 16-context vascular negative control `S1PR1` and `EDNRB` in Seal #24):",
                "",
                "| Drug | Phase | GRK / Co-Engaged Kinases | Peak pChEMBL | Topical Class | Non-Oncology Indications |",
                "|---|---|---|---:|---|---|",
            ]
        )
        for d in r3["vascular_grk_s1pr1_viable_candidates"][:10]:
            pc = f"{d['peak_pchembl']:.2f}" if d["peak_pchembl"] is not None else "MoA"
            inds = ", ".join(d["safety_details"]["sample_non_oncology_indications"][:3]) or "—"
            lines.append(
                f"| **{d['pref_name']}** (`{d['molecule_chembl_id']}`) | {_fmt_phase(d['max_phase'])} | "
                f"{', '.join(f'`{s}`' for s in d['co_engaged_kinases'][:4])} | {pc} | `{d['topical_class']}` | {inds} |"
            )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 4. Arm 4: Priority Kinase Preclinical Assay-Cascade & Chemical-Probe Matrix",
            "",
            "All `9` `AXIS_SELECTIVE_IMMUNE_BARRIER` kinases, `3` zero-KG white-space bridge kinases (`PRKCA`, `PRKCB`, `PRKAA1`), and key melanocyte regenerative hubs (`CSNK1A1/D/E`, `GSK3B`, `ROCK1/2`, `GRK2`):",
            "",
            "| Kinase | Seal #24 Triage | Vitiligo Substrates | Non-Oncology Clinical Inhibitors (Top 3) | High-Quality Chemical Probes (Open Targets) | Open Targets Safety Liabilities |",
            "|---|---|---|---|---|---|",
        ]
    )
    priority_syms = {
        k["kinase_symbol"]
        for k in r4["per_kinase_dossier"]
        if k["seal24_triage_class"] == "AXIS_SELECTIVE_IMMUNE_BARRIER"
        or k["kinase_symbol"] in WHITESPACE_BRIDGE_KINASES
        or k["kinase_symbol"] in PRIORITY_REGEN_HUBS
    }
    priority_rows = [k for k in r4["per_kinase_dossier"] if k["kinase_symbol"] in priority_syms]
    priority_rows.sort(
        key=lambda x: (
            0
            if x["seal24_triage_class"] == "AXIS_SELECTIVE_IMMUNE_BARRIER"
            else (1 if x["kinase_symbol"] in WHITESPACE_BRIDGE_KINASES else 2),
            x["kinase_symbol"],
        )
    )
    for kd in priority_rows:
        subs = ", ".join(
            f"`{s}`"
            for s in (
                kd["immune_barrier_substrates"]
                + kd["regenerative_tolerance_substrates"]
                + kd["other_substrates"]
            )
        )
        drugs_s = (
            ", ".join(
                f"**{d['pref_name']}** ({_fmt_phase(d['max_phase'])}"
                + (f", pChEMBL {d['pchembl_on_kinase']:.1f}" if d["pchembl_on_kinase"] else "")
                + ")"
                for d in kd["top_non_oncology_inhibitors"][:3]
            )
            or "None (clinical white space)"
        )
        probes_s = (
            ", ".join(f"`{p['probe_id']}`" for p in kd["high_quality_chemical_probes"][:3])
            or "None in OT"
        )
        safe_s = ", ".join(kd["ot_safety_liabilities"][:3]) or "None listed in OT"
        lines.append(
            f"| **`{kd['kinase_symbol']}`** | `{kd['seal24_triage_class']}` | {subs} | {drugs_s} | {probes_s} | {safe_s} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 5. Governance, Limitations & Next Wet-Lab Gates",
            "",
            f"- **Oncology exclusion transparency:** `{r2['n_oncology_only_excluded']}` Phase >= 2 oncology-only kinase inhibitors and `{r2['n_withdrawn_disqualified']}` withdrawn drugs were mechanically excluded from vitiligo repurposing recommendations, and `{r1['n_distinct_phase2_activators_excluded']}` pure kinase activators (e.g., AMPK activators) were separated from inhibitors.",
            "- **Phosphosite & assay-direction uncertainty:** AlphaFold Kinome identifies structural kinase-substrate pairing (`< perturbation_in_vitro`), not phosphosite sign; likewise, ChEMBL/Open Targets rows can occasionally include pathway or allosteric modulators (for example, `PYRVINIUM` is a literature-established allosteric *activator* of `CSNK1A1`, `ACADESINE` [AICAR] is a canonical `PRKAA1`/AMPK *activator* via Open Targets clinical mapping, and `DEXAMETHASONE` modulates NF-kappaB via glucocorticoid receptor signaling rather than direct ATP-competitive `IKBKB` blockade). Furthermore, candidates flagged `Mixed-Onc-Caution` (e.g., `L01` antineoplastics with isolated non-oncology Phase 2 trials such as `DASATINIB`, `MIRDAMETINIB`, `ELRAGLUSIB`, `DOVITINIB`) or `Ind-Unannotated` (`0` ChEMBL indication rows) require manual oncology clearance; prioritize **`Zero-Onc`** candidates (`0%` oncology indications, non-`L01` ATC, >= 1 non-oncology Phase >= 2 indication) for vitiligo translation.",
            "- **Preclinical assay gate (`VAL-DOSSIER-2026-V1`):** Every shortlisted non-oncology inhibitor and chemical probe must first pass IFN-gamma-challenged primary human melanocytes (`GSE129921` assay analog: rescuing `MEL_DIFF` while suppressing `PDE4B`/`ITGA6`) and *ex vivo* human skin explants (`GSE234070` assay analog) before any clinical proposal.",
            f"- **License boundary:** {LICENSE_SUMMARY}; strictly segregated from the Apache-2.0 / CC BY 4.0 Knowledge Graph and Zenodo releases.",
            "",
        ]
    )
    return "\n".join(lines)
