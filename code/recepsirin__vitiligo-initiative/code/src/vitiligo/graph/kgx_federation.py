"""Biolink Model 4.2 / KGX federation exporter and Monarch/Bioregistry/KG-Hub audit builder.

Exports the Vitiligo Initiative SQLite knowledge graph (``data/vitiligo.db``) into
standards-compliant **KGX TSV** tables (``nodes.tsv`` and ``edges.tsv``) aligned to:

- **Monarch Initiative / Mondo Disease Ontology:** anchors Vitiligo to canonical
  ``MONDO:0008661`` with exact cross-references ``EFO:0004208`` and ``MESH:D014820``.
- **Bioregistry canonical prefixes:** ``MONDO``, ``EFO``, ``MESH``, ``NCBIGene``,
  ``ENSEMBL``, ``UniProtKB``, ``CHEMBL.COMPOUND``, ``GO``, ``wikipathways``,
  ``REACT``, ``CL``, ``clinicaltrials``, ``euctr``, ``isrctn``, ``PMID``.
- **Biolink Model 4.2:** official ``category``, ``predicate``, qualified regulation
  slots (``qualified_predicate``, ``object_aspect_qualifier``,
  ``object_direction_qualifier``), ``KnowledgeLevelEnum``, ``AgentTypeEnum``, and
  ``infores:*`` provenance slots.
- **Strict license hygiene (matching ``vitiligo.graph.export.export_release``):**
  - Default permissive core (``cc-by-4.0``) strictly excludes DrugBank (non-redistributable),
    WHO ICTRP (non-commercial), and ChEMBL/DrugCentral (CC BY-SA).
  - Optional ``share-alike`` add-on exports ChEMBL/DrugCentral edges into a separate
    ``share-alike/`` folder under CC BY-SA 4.0 while still excluding DrugBank and WHO ICTRP.
  - Never copies raw third-party copyrighted article snippets into KGX tables.
"""

from __future__ import annotations

import csv
import json
import re
import sqlite3
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from vitiligo import __version__

DEFAULT_DB_PATH = Path("data/vitiligo.db")
BIOLINK_VERSION = "4.2.0"
VITILIGO_MONDO_CURIE = "MONDO:0008661"
VITILIGO_INFORES = "infores:vitiligo-initiative"

KGX_NODE_COLUMNS: tuple[str, ...] = (
    "id",
    "category",
    "name",
    "synonym",
    "xref",
    "provided_by",
    "vitiligo_kind",
    "vitiligo_entity_ids",
)

KGX_EDGE_COLUMNS: tuple[str, ...] = (
    "id",
    "subject",
    "predicate",
    "object",
    "qualified_predicate",
    "object_aspect_qualifier",
    "object_direction_qualifier",
    "knowledge_level",
    "agent_type",
    "primary_knowledge_source",
    "aggregator_knowledge_source",
    "publications",
    "confidence",
    "claim",
    "causal_level",
    "original_predicate",
    "extraction_method",
    "license_tier",
)

VALID_BIOLINK_CATEGORIES: frozenset[str] = frozenset(
    {
        "biolink:Disease",
        "biolink:Gene",
        "biolink:Drug",
        "biolink:ChemicalEntity",
        "biolink:MolecularEntity",
        "biolink:Pathway",
        "biolink:BiologicalProcess",
        "biolink:Cell",
        "biolink:ClinicalTrial",
        "biolink:Publication",
        "biolink:Procedure",
        "biolink:ClinicalAttribute",
        "biolink:PathologicalProcess",
        "biolink:PhenotypicFeature",
    }
)

VALID_BIOLINK_PREDICATES: frozenset[str] = frozenset(
    {
        "biolink:treats",
        "biolink:causes",
        "biolink:regulates",
        "biolink:directly_physically_interacts_with",
        "biolink:associated_with",
        "biolink:participates_in",
        "biolink:coexpressed_with",
        "biolink:expressed_in",
        "biolink:active_in",
        "biolink:affects",
        "biolink:related_to",
        "biolink:coexists_with",
        "biolink:occurs_in",
    }
)

VALID_KNOWLEDGE_LEVELS: frozenset[str] = frozenset(
    {
        "knowledge_assertion",
        "logical_entailment",
        "prediction",
        "statistical_association",
        "text_co_occurrence",
        "observation",
        "not_provided",
    }
)

VALID_AGENT_TYPES: frozenset[str] = frozenset(
    {
        "manual_agent",
        "automated_agent",
        "computational_model",
        "text_mining_agent",
    }
)

# Priority ranking when two internal entities normalize to the same authoritative CURIE
_CATEGORY_PRIORITY: dict[str, int] = {
    "biolink:Disease": 100,
    "biolink:Gene": 95,
    "biolink:Drug": 90,
    "biolink:Cell": 85,
    "biolink:BiologicalProcess": 80,
    "biolink:Pathway": 75,
    "biolink:ChemicalEntity": 70,
    "biolink:ClinicalTrial": 65,
    "biolink:Publication": 60,
    "biolink:MolecularEntity": 55,
    "biolink:PathologicalProcess": 50,
    "biolink:PhenotypicFeature": 45,
    "biolink:ClinicalAttribute": 40,
    "biolink:Procedure": 35,
}

_SAFE_SLUG_RE = re.compile(r"[^a-z0-9._-]+")
_PMID_NUM_RE = re.compile(r"^\d+$")
_OLD_BIOMEDBERT = "biored-BiomedNLP-BiomedBERT-base-uncased-abstract-fulltext"


def _slug(val: str) -> str:
    cleaned = _SAFE_SLUG_RE.sub("_", val.strip().lower()).strip("_")
    return cleaned or "unknown"


def _evidence_license_tier(item: dict[str, Any]) -> str:
    """Classify one evidence item into ``cc-by-4.0``, ``share-alike``, ``ictrp``, or ``excluded``."""
    sid = str(item.get("source_id", "")).strip()
    low_sid = sid.lower()
    st = str(item.get("source_type", "")).strip().lower()
    if low_sid.startswith("drugbank:") or st == "drugbank":
        return "excluded"
    if low_sid.startswith("ictrp:") or st == "ictrp":
        return "ictrp"
    if st in {"chembl", "drugcentral"} or low_sid.startswith(("chembl:", "drugcentral:")):
        return "share-alike"
    return "cc-by-4.0"


def _normalize_entity_curie(
    entity_id: int,
    kind: str,
    key: str,
    ext: dict[str, Any],
) -> tuple[str, str, list[str]]:
    """Return ``(canonical_curie, biolink_category, xrefs)`` with Bioregistry-normalized prefixes.

    Strictly omits ``drugbank`` (non-redistributable), ``ictrp`` (NC), and non-equivalence
    association keys (``disease_id``, ``gwas_variant`` on genes/drugs).
    """
    xrefs: list[str] = []

    def _add_xref(curie: str) -> None:
        if curie and curie not in xrefs:
            xrefs.append(curie)

    if kind == "DISEASE":
        if key == "vitiligo":
            if ext.get("efo"):
                efo_num = str(ext["efo"]).replace("EFO_", "").replace("EFO:", "").strip()
                _add_xref(f"EFO:{efo_num}")
            else:
                _add_xref("EFO:0004208")
            if ext.get("mesh"):
                _add_xref(f"MESH:{str(ext['mesh']).strip()}")
            else:
                _add_xref("MESH:D014820")
            return (VITILIGO_MONDO_CURIE, "biolink:Disease", xrefs)
        canonical = ""
        if ext.get("efo"):
            efo_num = str(ext["efo"]).replace("EFO_", "").replace("EFO:", "").strip()
            canonical = f"EFO:{efo_num}"
        if ext.get("mesh"):
            mc = f"MESH:{str(ext['mesh']).strip()}"
            if not canonical:
                canonical = mc
            else:
                _add_xref(mc)
        if not canonical:
            canonical = f"vitiligo.entity:disease.{_slug(key)}"
        return (canonical, "biolink:Disease", xrefs)

    if kind == "TARGET":
        candidates: list[str] = []
        if ext.get("entrez"):
            candidates.append(f"NCBIGene:{str(ext['entrez']).strip()}")
        ens = str(ext.get("ensembl") or "").strip()
        if not ens and str(ext.get("opentargets") or "").strip().startswith("ENSG"):
            ens = str(ext["opentargets"]).strip()
        if ens:
            candidates.append(f"ENSEMBL:{ens}")
        if ext.get("uniprot"):
            candidates.append(f"UniProtKB:{str(ext['uniprot']).strip()}")
        if candidates:
            canonical = candidates[0]
            for extra in candidates[1:]:
                _add_xref(extra)
            return (canonical, "biolink:Gene", xrefs)
        return (f"vitiligo.entity:gene.{_slug(key)}", "biolink:Gene", xrefs)

    if kind == "DRUG":
        candidates = []
        chembl_val = str(ext.get("chembl") or "").strip()
        if not chembl_val and str(ext.get("opentargets") or "").strip().startswith("CHEMBL"):
            chembl_val = str(ext["opentargets"]).strip()
        if chembl_val:
            candidates.append(f"CHEMBL.COMPOUND:{chembl_val}")
        if ext.get("mesh"):
            candidates.append(f"MESH:{str(ext['mesh']).strip()}")
        if candidates:
            canonical = candidates[0]
            for extra in candidates[1:]:
                _add_xref(extra)
            return (canonical, "biolink:Drug", xrefs)
        return (f"vitiligo.entity:drug.{_slug(key)}", "biolink:Drug", xrefs)

    if kind == "BIOMARKER":
        if ext.get("mesh"):
            return (f"MESH:{str(ext['mesh']).strip()}", "biolink:ChemicalEntity", xrefs)
        return (f"vitiligo.entity:biomarker.{_slug(key)}", "biolink:MolecularEntity", xrefs)

    if kind == "PATHWAY":
        if ext.get("go"):
            gv = str(ext["go"]).strip()
            g_curie = gv if gv.startswith("GO:") else f"GO:{gv}"
            return (g_curie, "biolink:BiologicalProcess", xrefs)
        if ext.get("wikipathways"):
            wp = str(ext["wikipathways"]).strip()
            return (f"wikipathways:{wp}", "biolink:Pathway", xrefs)
        if ext.get("reactome"):
            rc = str(ext["reactome"]).strip()
            return (f"REACT:{rc}", "biolink:Pathway", xrefs)
        if ext.get("mesh"):
            return (f"MESH:{str(ext['mesh']).strip()}", "biolink:Pathway", xrefs)
        return (f"vitiligo.entity:pathway.{_slug(key)}", "biolink:Pathway", xrefs)

    if kind == "CELL_TYPE":
        if ext.get("cell_ontology"):
            cl = str(ext["cell_ontology"]).strip()
            cl_curie = cl if cl.startswith("CL:") else f"CL:{cl}"
            if ext.get("mesh"):
                _add_xref(f"MESH:{str(ext['mesh']).strip()}")
            return (cl_curie, "biolink:Cell", xrefs)
        if ext.get("mesh"):
            return (f"MESH:{str(ext['mesh']).strip()}", "biolink:Cell", xrefs)
        return (f"vitiligo.entity:cell_type.{_slug(key)}", "biolink:Cell", xrefs)

    if kind == "TRIAL":
        if ext.get("ctgov"):
            return (f"clinicaltrials:{str(ext['ctgov']).strip()}", "biolink:ClinicalTrial", xrefs)
        if ext.get("euctr"):
            return (f"euctr:{str(ext['euctr']).strip()}", "biolink:ClinicalTrial", xrefs)
        if ext.get("isrctn"):
            return (f"isrctn:{str(ext['isrctn']).strip()}", "biolink:ClinicalTrial", xrefs)
        if ext.get("publication"):
            pub = str(ext["publication"]).strip()
            if _PMID_NUM_RE.match(pub):
                return (f"PMID:{pub}", "biolink:Publication", xrefs)
        return (
            f"vitiligo.entity:trial.{_slug(key or str(entity_id))}",
            "biolink:ClinicalTrial",
            xrefs,
        )

    if kind == "INTERVENTION":
        return (f"vitiligo.entity:intervention.{_slug(key)}", "biolink:Procedure", xrefs)
    if kind == "OUTCOME":
        return (f"vitiligo.entity:outcome.{_slug(key)}", "biolink:ClinicalAttribute", xrefs)
    if kind == "MECHANISM":
        mech_id = str(ext.get("mechanism_id") or _slug(key)).strip()
        return (f"vitiligo.mechanism:{_slug(mech_id)}", "biolink:PathologicalProcess", xrefs)
    if kind == "PHENOTYPE":
        return (f"vitiligo.entity:phenotype.{_slug(key)}", "biolink:PhenotypicFeature", xrefs)

    return (
        f"vitiligo.entity:{_slug(kind)}.{_slug(key or str(entity_id))}",
        "biolink:MolecularEntity",
        xrefs,
    )


def _map_biolink_predicate(
    predicate: str,
    object_kind: str,
) -> tuple[str, str, str, str]:
    """Return ``(biolink_predicate, qualified_predicate, object_aspect_qualifier, object_direction_qualifier)``."""
    if predicate == "TREATS":
        return ("biolink:treats", "", "", "")
    if predicate == "CAUSES":
        return ("biolink:causes", "", "", "")
    if predicate == "INHIBITS":
        return ("biolink:regulates", "biolink:causes", "activity_or_abundance", "decreased")
    if predicate == "ACTIVATES":
        return ("biolink:regulates", "biolink:causes", "activity_or_abundance", "increased")
    if predicate == "TARGETS":
        return ("biolink:directly_physically_interacts_with", "", "", "")
    if predicate == "ASSOCIATED_WITH":
        return ("biolink:associated_with", "", "", "")
    if predicate == "PARTICIPATES_IN":
        return ("biolink:participates_in", "", "", "")
    if predicate == "CO_EXPRESSED_WITH":
        return ("biolink:coexpressed_with", "", "", "")
    if predicate == "EXPRESSED_IN":
        if object_kind == "MECHANISM":
            return ("biolink:active_in", "", "", "")
        return ("biolink:expressed_in", "", "", "")
    if predicate == "CHANGES":
        if object_kind == "OUTCOME":
            return ("biolink:affects", "", "clinical_outcome", "")
        return ("biolink:affects", "", "", "")
    if predicate == "COMBINED_WITH":
        return ("biolink:coexists_with", "", "", "")
    if predicate == "OCCURS_IN":
        return ("biolink:occurs_in", "", "", "")
    if predicate in {"TESTED_IN", "INVESTIGATES"}:
        return ("biolink:related_to", "", "", "")
    return ("biolink:related_to", "", "", "")


def _map_provenance(
    extraction_method: str,
    claim: str,
    causal_level: str | None,
    kept_evidence: list[dict[str, Any]],
    *,
    home_tier: str,
) -> tuple[str, str, str, str]:
    """Map edge provenance strictly to Biolink 4.2 ``(knowledge_level, agent_type, primary_knowledge_source, effective_method)``.

    When an edge entered ``cc-by-4.0`` via independent permissive evidence while its original
    ``chembl_mechanism`` / ``drugcentral_bioactivity`` evidence was excluded to ``share-alike``,
    provenance is derived strictly from the retained CC BY 4.0 evidence rows.
    """
    method = extraction_method.strip()
    source_prefixes = {
        str(x.get("source_id", "")).split(":", 1)[0].strip().lower() for x in kept_evidence
    }
    source_types = {str(x.get("source_type", "")).strip().lower() for x in kept_evidence}

    if home_tier == "cc-by-4.0" and method in {"chembl_mechanism", "drugcentral_bioactivity"}:
        if "opentargets" in source_prefixes:
            return ("knowledge_assertion", "automated_agent", "infores:opentargets", "structured")
        if "ctgov" in source_prefixes or "trial" in source_types:
            return (
                "knowledge_assertion",
                "automated_agent",
                "infores:clinicaltrials",
                "structured",
            )
        if "pubtator3" in source_types:
            return ("text_co_occurrence", "text_mining_agent", "infores:pubtator3", "pubtator3")
        if any("biored" in st for st in source_types):
            return ("prediction", "text_mining_agent", VITILIGO_INFORES, "relation_extractor")
        return ("knowledge_assertion", "automated_agent", VITILIGO_INFORES, "structured")

    method_norm = "relation_extractor" if method == _OLD_BIOMEDBERT else method

    if method in {"posted_result", "curated_result", "trial_result"}:
        src = "infores:clinicaltrials" if "ctgov" in source_prefixes else VITILIGO_INFORES
        return ("observation", "manual_agent", src, method_norm)
    if method in {"geo_punch_biopsies_gse311770", "sc_rnaseq_gse298871", "expression"}:
        return ("statistical_association", "automated_agent", "infores:geo", method_norm)
    if method == "gwas":
        return ("statistical_association", "automated_agent", "infores:gwas-catalog", method_norm)
    if method == "wikipathways":
        return ("knowledge_assertion", "manual_agent", "infores:wikipathways", method_norm)
    if method == "gene_ontology_experimental":
        return ("knowledge_assertion", "manual_agent", "infores:goa", method_norm)
    if method == "curated_pathway":
        src = "infores:reactome" if "reactome" in source_prefixes else VITILIGO_INFORES
        return ("knowledge_assertion", "manual_agent", src, method_norm)
    if method == "cell_ontology":
        return ("knowledge_assertion", "manual_agent", "infores:cl", method_norm)
    if method == "chembl_mechanism":
        return ("knowledge_assertion", "manual_agent", "infores:chembl", method_norm)
    if method == "drugcentral_bioactivity":
        return ("observation", "manual_agent", "infores:drugcentral", method_norm)
    if method == "pubtator3":
        return ("text_co_occurrence", "text_mining_agent", "infores:pubtator3", method_norm)
    if method in {"biored-biomedbert-silver-gold", _OLD_BIOMEDBERT, "relation_extractor"}:
        return ("prediction", "text_mining_agent", VITILIGO_INFORES, method_norm)
    if method == "mechanism_record":
        return ("knowledge_assertion", "manual_agent", VITILIGO_INFORES, method_norm)
    if method == "structured":
        if "opentargets" in source_prefixes:
            return ("knowledge_assertion", "automated_agent", "infores:opentargets", method_norm)
        if "ctgov" in source_prefixes or "trial" in source_types:
            return ("knowledge_assertion", "automated_agent", "infores:clinicaltrials", method_norm)
        if "euctr" in source_prefixes:
            return ("knowledge_assertion", "automated_agent", "infores:euctr", method_norm)
        return ("knowledge_assertion", "automated_agent", VITILIGO_INFORES, method_norm)

    kl = (
        "observation"
        if claim.upper() == "OBSERVED" or causal_level == "perturbation_in_human"
        else "knowledge_assertion"
    )
    return (kl, "automated_agent", VITILIGO_INFORES, method_norm)


def _extract_pmids(evidence: list[dict[str, Any]], *, limit: int = 25) -> list[str]:
    pmids: list[str] = []
    seen: set[str] = set()
    for item in evidence:
        sid = str(item.get("source_id", "")).strip()
        if sid.lower().startswith("pmid:"):
            num = sid.split(":", 1)[1].strip()
            if _PMID_NUM_RE.match(num):
                curie = f"PMID:{num}"
                if curie not in seen:
                    seen.add(curie)
                    pmids.append(curie)
                    if len(pmids) >= limit:
                        break
    return pmids


@dataclass(frozen=True)
class KgxExportSummary:
    license_tier: str
    nodes: int
    edges: int
    merged_curie_synonyms: int
    skipped_self_loops: int
    excluded_drugbank_evidence: int
    excluded_ictrp_edges: int
    excluded_share_alike_edges: int
    external_curie_nodes: int
    external_curie_rate: float


def export_kgx_federation(
    db_path: Path = DEFAULT_DB_PATH,
    *,
    out_dir: Path,
    include_share_alike_addon: bool = True,
) -> dict[str, Any]:
    """Export permissive ``cc-by-4.0`` KGX TSVs (plus optional ``share-alike`` add-on) and return full bridge audit.

    Writes:
    - ``<out_dir>/vitiligo_kg_cc_by_4_0_nodes.tsv``
    - ``<out_dir>/vitiligo_kg_cc_by_4_0_edges.tsv``
    - (when ``include_share_alike_addon=True``) ``<out_dir>/share-alike/vitiligo_kg_cc_by_sa_4_0_{nodes,edges}.tsv``
    """
    con = sqlite3.connect(db_path)
    cur = con.cursor()
    raw_entities = cur.execute(
        "SELECT id, kind, key, name, aliases, external_ids FROM graph_entities ORDER BY id"
    ).fetchall()
    raw_edges = cur.execute(
        """
        SELECT id, subject_id, predicate, object_id, confidence, extraction_method,
               evidence, claim, causal_level
        FROM graph_edges
        ORDER BY id
        """
    ).fetchall()
    con.close()

    # 1. Assign normalized Bioregistry CURIEs per raw entity and merge synonym collisions cleanly
    ent_by_id: dict[int, dict[str, Any]] = {}
    curie_groups: dict[str, list[int]] = defaultdict(list)

    for eid, kind, key, name, aliases_raw, ext_raw in raw_entities:
        aliases = json.loads(aliases_raw) if aliases_raw else []
        ext = json.loads(ext_raw) if ext_raw else {}
        curie, category, xrefs = _normalize_entity_curie(int(eid), str(kind), str(key), ext)
        # Strip WHO ICTRP trial aliases from CC BY 4.0 entities (matches export.py)
        is_ictrp_only = set(ext.keys()) == {"ictrp"}
        ent_by_id[int(eid)] = {
            "id": int(eid),
            "kind": str(kind),
            "key": str(key),
            "name": str(name),
            "aliases": [] if is_ictrp_only else [str(a) for a in aliases if a],
            "curie": curie,
            "category": category,
            "xrefs": xrefs,
            "is_external_curie": not curie.startswith("vitiligo."),
        }
        curie_groups[curie].append(int(eid))

    merged_nodes_all: dict[str, dict[str, Any]] = {}
    merged_synonym_count = 0
    for curie, eids in curie_groups.items():
        if len(eids) > 1:
            merged_synonym_count += len(eids) - 1
        members = [ent_by_id[i] for i in sorted(eids)]
        # Pick highest-priority Biolink category (then earliest entity ID)
        primary = max(members, key=lambda m: (_CATEGORY_PRIORITY.get(m["category"], 0), -m["id"]))
        syns: list[str] = []
        seen_syns: set[str] = {primary["name"].lower()}
        merged_xrefs: list[str] = []
        seen_xrefs: set[str] = {curie}
        kinds: list[str] = []
        for m in members:
            if m["kind"] not in kinds:
                kinds.append(m["kind"])
            for cand in [m["name"], *m["aliases"]]:
                c_str = cand.strip()
                if c_str and c_str.lower() not in seen_syns:
                    seen_syns.add(c_str.lower())
                    syns.append(c_str)
            for xr in m["xrefs"]:
                if xr and xr not in seen_xrefs:
                    seen_xrefs.add(xr)
                    merged_xrefs.append(xr)
        merged_nodes_all[curie] = {
            "id": curie,
            "category": primary["category"],
            "name": primary["name"],
            "synonym": "|".join(syns[:20]),
            "xref": "|".join(merged_xrefs),
            "provided_by": VITILIGO_INFORES,
            "vitiligo_kind": "|".join(kinds),
            "vitiligo_entity_ids": "|".join(str(m["id"]) for m in members),
            "is_external_curie": primary["is_external_curie"],
            "primary_kind": primary["kind"],
        }

    # 2. Partition edges strictly by license tier (matching export_release rules)
    cc_by_edges: list[dict[str, str]] = []
    share_alike_edges: list[dict[str, str]] = []
    excluded_drugbank_ev = 0
    excluded_ictrp_edges = 0
    skipped_self_loops_cc = 0
    skipped_self_loops_sa = 0

    for (
        edge_id,
        subject_id,
        predicate,
        object_id,
        confidence,
        extraction_method,
        evidence_raw,
        claim,
        causal_level,
    ) in raw_edges:
        ev_list = json.loads(evidence_raw) if evidence_raw else []
        by_tier: dict[str, list[dict[str, Any]]] = {"cc-by-4.0": [], "share-alike": [], "ictrp": []}
        for item in ev_list:
            tier = _evidence_license_tier(item)
            if tier == "excluded":
                excluded_drugbank_ev += 1
            else:
                by_tier[tier].append(item)

        if by_tier["cc-by-4.0"]:
            home_tier = "cc-by-4.0"
            kept_ev = by_tier["cc-by-4.0"]
        elif by_tier["share-alike"]:
            home_tier = "share-alike"
            kept_ev = by_tier["share-alike"]
        else:
            excluded_ictrp_edges += 1
            continue

        sub_ent = ent_by_id[int(subject_id)]
        obj_ent = ent_by_id[int(object_id)]
        sub_curie = sub_ent["curie"]
        obj_curie = obj_ent["curie"]
        if sub_curie == obj_curie:
            if home_tier == "cc-by-4.0":
                skipped_self_loops_cc += 1
            else:
                skipped_self_loops_sa += 1
            continue

        bl_pred, qual_pred, obj_aspect, obj_dir = _map_biolink_predicate(
            str(predicate), obj_ent["kind"]
        )
        kl, agent_t, primary_src, method_norm = _map_provenance(
            str(extraction_method),
            str(claim or "ASSERTED"),
            causal_level,
            kept_ev,
            home_tier=home_tier,
        )
        pmids = _extract_pmids(kept_ev)
        edge_row = {
            "id": f"vitiligo.edge:{edge_id}",
            "subject": sub_curie,
            "predicate": bl_pred,
            "object": obj_curie,
            "qualified_predicate": qual_pred,
            "object_aspect_qualifier": obj_aspect,
            "object_direction_qualifier": obj_dir,
            "knowledge_level": kl,
            "agent_type": agent_t,
            "primary_knowledge_source": primary_src,
            "aggregator_knowledge_source": VITILIGO_INFORES,
            "publications": "|".join(pmids),
            "confidence": f"{float(confidence or 0.0):.4f}",
            "claim": str(claim or "ASSERTED"),
            "causal_level": str(causal_level or ""),
            "original_predicate": str(predicate),
            "extraction_method": method_norm,
            "license_tier": home_tier,
        }
        if home_tier == "cc-by-4.0":
            cc_by_edges.append(edge_row)
        else:
            share_alike_edges.append(edge_row)

    def _write_kgx_pair(
        folder: Path, prefix: str, edges: list[dict[str, str]]
    ) -> tuple[list[dict[str, Any]], Path, Path]:
        folder.mkdir(parents=True, exist_ok=True)
        used_curies = {e["subject"] for e in edges} | {e["object"] for e in edges}
        nodes = [merged_nodes_all[c] for c in sorted(used_curies)]
        nodes_path = folder / f"{prefix}_nodes.tsv"
        edges_path = folder / f"{prefix}_edges.tsv"
        with nodes_path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(
                fh,
                fieldnames=KGX_NODE_COLUMNS,
                delimiter="\t",
                lineterminator="\n",
                extrasaction="ignore",
            )
            w.writeheader()
            w.writerows(nodes)
        with edges_path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(
                fh,
                fieldnames=KGX_EDGE_COLUMNS,
                delimiter="\t",
                lineterminator="\n",
                extrasaction="ignore",
            )
            w.writeheader()
            w.writerows(edges)
        return nodes, nodes_path, edges_path

    cc_nodes, cc_nodes_path, cc_edges_path = _write_kgx_pair(
        out_dir, "vitiligo_kg_cc_by_4_0", cc_by_edges
    )

    sa_summary: dict[str, Any] | None = None
    if include_share_alike_addon and share_alike_edges:
        sa_nodes, sa_nodes_path, sa_edges_path = _write_kgx_pair(
            out_dir / "share-alike", "vitiligo_kg_cc_by_sa_4_0", share_alike_edges
        )
        sa_summary = {
            "license": "CC-BY-SA-4.0",
            "nodes": len(sa_nodes),
            "edges": len(share_alike_edges),
            "skipped_self_loops": skipped_self_loops_sa,
            "nodes_file": str(sa_nodes_path.name),
            "edges_file": str(sa_edges_path.name),
        }

    # 3. Compute exact Biolink / Monarch / CURIE bridge coverage audit on the CC BY 4.0 core
    curie_prefix_counts: Counter[str] = Counter()
    category_counts: Counter[str] = Counter()
    by_kind_coverage: dict[str, dict[str, int]] = defaultdict(
        lambda: {"nodes": 0, "external_curie": 0}
    )
    for n in cc_nodes:
        prefix = n["id"].split(":", 1)[0]
        curie_prefix_counts[prefix] += 1
        category_counts[n["category"]] += 1
        pk = n["primary_kind"]
        by_kind_coverage[pk]["nodes"] += 1
        if n["is_external_curie"]:
            by_kind_coverage[pk]["external_curie"] += 1

    pred_counts = Counter(e["predicate"] for e in cc_by_edges)
    kl_counts = Counter(e["knowledge_level"] for e in cc_by_edges)
    at_counts = Counter(e["agent_type"] for e in cc_by_edges)
    src_counts = Counter(e["primary_knowledge_source"] for e in cc_by_edges)

    # Monarch MONDO:0008661 1-hop neighborhood summary
    mondo_neighbors: dict[str, set[str]] = defaultdict(set)
    mondo_edge_predicates: Counter[str] = Counter()
    mondo_edges_total = 0
    for e in cc_by_edges:
        if e["subject"] == VITILIGO_MONDO_CURIE or e["object"] == VITILIGO_MONDO_CURIE:
            mondo_edges_total += 1
            mondo_edge_predicates[e["predicate"]] += 1
            other = e["object"] if e["subject"] == VITILIGO_MONDO_CURIE else e["subject"]
            mondo_neighbors[merged_nodes_all[other]["category"]].add(other)

    ext_nodes = sum(1 for n in cc_nodes if n["is_external_curie"])
    audit: dict[str, Any] = {
        "schema_version": "1.0",
        "generated_at": datetime.now(UTC).isoformat(),
        "engine_version": __version__,
        "biolink_model_version": BIOLINK_VERSION,
        "disease_anchor": {
            "id": VITILIGO_MONDO_CURIE,
            "name": "Vitiligo",
            "category": "biolink:Disease",
            "xrefs": ["EFO:0004208", "MESH:D014820"],
            "monarch_url": f"https://monarchinitiative.org/{VITILIGO_MONDO_CURIE}",
            "direct_cc_by_edges": mondo_edges_total,
            "direct_edges_by_biolink_predicate": dict(mondo_edge_predicates.most_common()),
            "direct_neighbors_by_biolink_category": {
                cat: len(ids)
                for cat, ids in sorted(mondo_neighbors.items(), key=lambda x: -len(x[1]))
            },
        },
        "source_database_totals": {
            "raw_entities": len(raw_entities),
            "raw_edges": len(raw_edges),
        },
        "cc_by_4_0_core": {
            "license": "CC-BY-4.0",
            "nodes": len(cc_nodes),
            "edges": len(cc_by_edges),
            "merged_curie_synonyms": merged_synonym_count,
            "skipped_self_loops": skipped_self_loops_cc,
            "excluded_drugbank_evidence_rows": excluded_drugbank_ev,
            "excluded_ictrp_only_edges": excluded_ictrp_edges,
            "deferred_share_alike_edges": len(share_alike_edges),
            "external_curie_nodes": ext_nodes,
            "external_curie_rate": round(ext_nodes / max(len(cc_nodes), 1), 4),
            "nodes_file": str(cc_nodes_path.name),
            "edges_file": str(cc_edges_path.name),
        },
        "share_alike_addon": sa_summary,
        "curie_prefix_distribution": dict(curie_prefix_counts.most_common()),
        "biolink_category_distribution": dict(category_counts.most_common()),
        "external_curie_coverage_by_kind": {
            k: {
                "nodes": v["nodes"],
                "external_curie": v["external_curie"],
                "coverage_rate": round(v["external_curie"] / max(v["nodes"], 1), 4),
            }
            for k, v in sorted(by_kind_coverage.items(), key=lambda x: -x[1]["nodes"])
        },
        "biolink_predicate_distribution": dict(pred_counts.most_common()),
        "knowledge_level_distribution": dict(kl_counts.most_common()),
        "agent_type_distribution": dict(at_counts.most_common()),
        "primary_knowledge_source_distribution": dict(src_counts.most_common()),
    }
    return audit


def validate_kgx_tsv_pair(
    nodes_tsv: Path,
    edges_tsv: Path,
    *,
    expect_cc_by_clean: bool = True,
    require_mondo_anchor: bool = True,
) -> dict[str, Any]:
    """Validate structural, Biolink 4.2 enum, CURIE, and license-boundary integrity of a KGX TSV pair."""
    node_ids: set[str] = set()
    dup_node_ids: list[str] = []
    bad_categories: list[str] = []
    forbidden_curies: list[str] = []
    has_mondo_vitiligo = False

    with nodes_tsv.open("r", encoding="utf-8", newline="") as fh:
        n_reader = csv.DictReader(fh, delimiter="\t")
        if tuple(n_reader.fieldnames or ()) != KGX_NODE_COLUMNS:
            raise ValueError(f"Unexpected KGX node headers: {n_reader.fieldnames}")
        for row in n_reader:
            nid = row["id"]
            if nid in node_ids:
                dup_node_ids.append(nid)
            node_ids.add(nid)
            if nid == VITILIGO_MONDO_CURIE:
                has_mondo_vitiligo = True
            if row["category"] not in VALID_BIOLINK_CATEGORIES:
                bad_categories.append(row["category"])
            low_id = nid.lower()
            low_xref = (row.get("xref") or "").lower()
            if "drugbank:" in low_id or "drugbank:" in low_xref:
                forbidden_curies.append(nid)
            if expect_cc_by_clean and ("ictrp:" in low_id or "ictrp:" in low_xref):
                forbidden_curies.append(nid)

    edge_count = 0
    dangling_endpoints = 0
    self_loops = 0
    bad_predicates: list[str] = []
    bad_kl: list[str] = []
    bad_at: list[str] = []
    forbidden_edge_sources: list[str] = []

    with edges_tsv.open("r", encoding="utf-8", newline="") as fh:
        e_reader = csv.DictReader(fh, delimiter="\t")
        if tuple(e_reader.fieldnames or ()) != KGX_EDGE_COLUMNS:
            raise ValueError(f"Unexpected KGX edge headers: {e_reader.fieldnames}")
        for row in e_reader:
            edge_count += 1
            if row["subject"] not in node_ids or row["object"] not in node_ids:
                dangling_endpoints += 1
            if row["subject"] == row["object"]:
                self_loops += 1
            if row["predicate"] not in VALID_BIOLINK_PREDICATES:
                bad_predicates.append(row["predicate"])
            if row["knowledge_level"] not in VALID_KNOWLEDGE_LEVELS:
                bad_kl.append(row["knowledge_level"])
            if row["agent_type"] not in VALID_AGENT_TYPES:
                bad_at.append(row["agent_type"])
            src = row["primary_knowledge_source"]
            if expect_cc_by_clean and src in {
                "infores:chembl",
                "infores:drugcentral",
                "infores:drugbank",
            }:
                forbidden_edge_sources.append(src)

    passed = (
        len(node_ids) > 0
        and edge_count > 0
        and (has_mondo_vitiligo or not require_mondo_anchor)
        and not dup_node_ids
        and not bad_categories
        and not forbidden_curies
        and dangling_endpoints == 0
        and self_loops == 0
        and not bad_predicates
        and not bad_kl
        and not bad_at
        and not forbidden_edge_sources
    )
    return {
        "passed": passed,
        "nodes": len(node_ids),
        "edges": edge_count,
        "has_mondo_0008661_anchor": has_mondo_vitiligo,
        "duplicate_node_ids": len(dup_node_ids),
        "dangling_endpoints": dangling_endpoints,
        "self_loops": self_loops,
        "invalid_categories": sorted(set(bad_categories)),
        "invalid_predicates": sorted(set(bad_predicates)),
        "invalid_knowledge_levels": sorted(set(bad_kl)),
        "invalid_agent_types": sorted(set(bad_at)),
        "forbidden_curies": forbidden_curies[:10],
        "forbidden_edge_sources": sorted(set(forbidden_edge_sources)),
    }
