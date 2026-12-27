"""Unit and artifact integrity tests for Biolink 4.2 / KGX federation exports and manifests."""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import yaml

from vitiligo.graph.kgx_federation import (
    VITILIGO_MONDO_CURIE,
    export_kgx_federation,
    validate_kgx_tsv_pair,
)

ROOT = Path(__file__).resolve().parent.parent.parent
FED_DIR = ROOT / "docs" / "federation"
AUDIT_JSON = FED_DIR / "monarch-bridge-audit.json"
BIOREGISTRY_JSON = FED_DIR / "bioregistry-entry.json"
KGHUB_YAML = FED_DIR / "kghub-manifest.yaml"
FED_README = FED_DIR / "README.md"


def _create_synthetic_kg_db(db_path: Path) -> None:
    con = sqlite3.connect(db_path)
    cur = con.cursor()
    cur.execute(
        """
        CREATE TABLE graph_entities (
            id INTEGER PRIMARY KEY,
            kind TEXT,
            key TEXT,
            name TEXT,
            aliases TEXT,
            external_ids TEXT
        )
        """
    )
    cur.execute(
        """
        CREATE TABLE graph_edges (
            id INTEGER PRIMARY KEY,
            subject_id INTEGER,
            predicate TEXT,
            object_id INTEGER,
            confidence REAL,
            extraction_method TEXT,
            evidence TEXT,
            claim TEXT,
            causal_level TEXT
        )
        """
    )
    entities = [
        (
            1,
            "DISEASE",
            "vitiligo",
            "Vitiligo",
            '["leukoderma"]',
            '{"efo": "EFO_0004208", "mesh": "D014820"}',
        ),
        (
            2,
            "TARGET",
            "tnf",
            "TNF",
            '["TNF-alpha"]',
            '{"entrez": "7124", "uniprot": "P01375", "disease_id": "EFO_0004208", "drugbank": "P01375"}',
        ),
        (
            3,
            "TARGET",
            "tnfa",
            "tnfa",
            '["TNFA"]',
            '{"entrez": "7124"}',
        ),  # synonym collision -> merges with id=2
        (
            4,
            "DRUG",
            "ruxolitinib",
            "Ruxolitinib",
            '["INCB018424"]',
            '{"chembl": "CHEMBL1789941", "mesh": "C540792", "drugbank": "DB08877"}',
        ),
        (
            5,
            "TRIAL",
            "ictrp_only",
            "CTRI/2026/01",
            '["Secret WHO Title"]',
            '{"ictrp": "CTRI/2026/01"}',
        ),
        (6, "TARGET", "jak1", "JAK1", "[]", '{"entrez": "3716"}'),
        (7, "OUTCOME", "f_vasi75", "F-VASI75", "[]", "{}"),
    ]
    cur.executemany("INSERT INTO graph_entities VALUES (?, ?, ?, ?, ?, ?)", entities)

    edges = [
        # Permissive CC-BY-4.0 TREATS edge anchored to MONDO:0008661
        (
            1,
            4,
            "TREATS",
            1,
            0.95,
            "structured",
            json.dumps(
                [
                    {"source_type": "trial", "source_id": "ctgov:NCT04052425"},
                    {"source_type": "drugbank", "source_id": "drugbank:DB08877"},
                ]
            ),
            "ASSERTED",
            "perturbation_in_human",
        ),
        # Mixed chembl + pubtator3 edge -> stays CC-BY-4.0 with pubtator3 provenance (NOT infores:chembl)
        (
            2,
            4,
            "INHIBITS",
            6,
            0.92,
            "chembl_mechanism",
            json.dumps(
                [
                    {"source_type": "chembl", "source_id": "chembl:CHEMBL1789941"},
                    {"source_type": "pubtator3", "source_id": "pmid:35000001"},
                ]
            ),
            "ASSERTED",
            "perturbation_in_vitro",
        ),
        # Pure ChEMBL share-alike edge -> routed to share-alike/
        (
            3,
            4,
            "ACTIVATES",
            2,
            0.80,
            "chembl_mechanism",
            json.dumps([{"source_type": "chembl", "source_id": "chembl:CHEMBL1789941"}]),
            "ASSERTED",
            None,
        ),
        # Pure WHO ICTRP edge -> excluded from both CC-BY-4.0 and share-alike
        (
            4,
            5,
            "INVESTIGATES",
            1,
            0.70,
            "structured",
            json.dumps([{"source_type": "ictrp", "source_id": "ictrp:CTRI/2026/01"}]),
            "ASSERTED",
            None,
        ),
        # Edge referencing merged synonym (id=3 -> NCBIGene:7124)
        (
            5,
            3,
            "ASSOCIATED_WITH",
            1,
            0.88,
            "gwas",
            json.dumps([{"source_type": "gwas", "source_id": "pmid:31000001"}]),
            "OBSERVED",
            "human_genetics",
        ),
        # Outcome CHANGES edge -> biolink:affects + clinical_outcome qualifier
        (
            6,
            4,
            "CHANGES",
            7,
            0.91,
            "trial_result",
            json.dumps([{"source_type": "trial_result", "source_id": "ctgov:NCT04052425"}]),
            "OBSERVED",
            "perturbation_in_human",
        ),
    ]
    cur.executemany("INSERT INTO graph_edges VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)", edges)
    con.commit()
    con.close()


def test_kgx_federation_export_enforces_biolink_curie_merge_and_license_hygiene(
    tmp_path: Path,
) -> None:
    """KGX exporter merges CURIE synonyms, anchors MONDO:0008661, isolates share-alike, and strips DrugBank/ICTRP."""
    db_path = tmp_path / "mini.db"
    out_dir = tmp_path / "kgx"
    _create_synthetic_kg_db(db_path)

    audit = export_kgx_federation(db_path=db_path, out_dir=out_dir, include_share_alike_addon=True)

    cc_nodes = out_dir / "vitiligo_kg_cc_by_4_0_nodes.tsv"
    cc_edges = out_dir / "vitiligo_kg_cc_by_4_0_edges.tsv"
    sa_nodes = out_dir / "share-alike" / "vitiligo_kg_cc_by_sa_4_0_nodes.tsv"
    sa_edges = out_dir / "share-alike" / "vitiligo_kg_cc_by_sa_4_0_edges.tsv"

    # Unix LF line endings (no CRLF)
    assert b"\r\n" not in cc_nodes.read_bytes()
    assert b"\r\n" not in cc_edges.read_bytes()

    cc_val = validate_kgx_tsv_pair(cc_nodes, cc_edges, expect_cc_by_clean=True)
    sa_val = validate_kgx_tsv_pair(
        sa_nodes, sa_edges, expect_cc_by_clean=False, require_mondo_anchor=False
    )
    assert cc_val["passed"] is True
    assert sa_val["passed"] is True

    # Exact edge counts: 4 CC-BY-4.0 edges, 1 share-alike edge, 1 excluded ICTRP edge, 1 excluded DrugBank row
    assert audit["cc_by_4_0_core"]["edges"] == 4
    assert audit["cc_by_4_0_core"]["merged_curie_synonyms"] == 1
    assert audit["cc_by_4_0_core"]["excluded_drugbank_evidence_rows"] == 1
    assert audit["cc_by_4_0_core"]["excluded_ictrp_only_edges"] == 1
    assert audit["share_alike_addon"]["edges"] == 1
    assert audit["disease_anchor"]["id"] == VITILIGO_MONDO_CURIE

    # Non-equivalence disease_id must NOT leak into NCBIGene:7124 xrefs, nor drugbank
    nodes_txt = cc_nodes.read_text(encoding="utf-8")
    assert "MONDO:0008661" in nodes_txt
    assert "NCBIGene:7124" in nodes_txt
    assert "DB08877" not in nodes_txt
    assert "CTRI/2026/01" not in nodes_txt
    tnf_line = next(line for line in nodes_txt.splitlines() if line.startswith("NCBIGene:7124\t"))
    assert "EFO:0004208" not in tnf_line
    assert "tnfa" in tnf_line

    # Mixed chembl + pubtator3 edge in CC-BY-4.0 must use infores:pubtator3, never infores:chembl
    edges_txt = cc_edges.read_text(encoding="utf-8")
    assert "infores:chembl" not in edges_txt
    assert "infores:pubtator3" in edges_txt
    assert "activity_or_abundance\tdecreased" in edges_txt
    assert "clinical_outcome" in edges_txt


def test_committed_federation_manifests_and_bridge_audit_integrity() -> None:
    """Committed Monarch bridge audit, Bioregistry entry, KG-Hub manifest, and README are consistent."""
    for p in (AUDIT_JSON, BIOREGISTRY_JSON, KGHUB_YAML, FED_README):
        assert p.exists(), f"Missing committed federation file: {p}"
        assert "/Users/" not in p.read_text(encoding="utf-8")

    audit = json.loads(AUDIT_JSON.read_text(encoding="utf-8"))
    assert audit["disease_anchor"]["id"] == VITILIGO_MONDO_CURIE
    assert audit["kgx_validation"]["cc_by_4_0_core"]["passed"] is True
    assert audit["kgx_validation"]["share_alike_addon"]["passed"] is True
    assert audit["cc_by_4_0_core"]["edges"] == 92_816
    assert audit["disease_anchor"]["direct_cc_by_edges"] > 6_000

    bioreg = json.loads(BIOREGISTRY_JSON.read_text(encoding="utf-8"))
    assert bioreg["infores_proposal"]["id"] == "infores:vitiligo-initiative"
    assert bioreg["bioregistry_entries"]["vitiligo.mechanism"]["license"] == "CC-BY-4.0"

    kghub = yaml.safe_load(KGHUB_YAML.read_text(encoding="utf-8"))
    assert kghub["license"] == "CC-BY-4.0"
    assert kghub["biolink_model_version"] == "4.2.0"
    assert (
        kghub["artifacts"]["permissive_core"]["expected_nodes"] == audit["cc_by_4_0_core"]["nodes"]
    )
    assert (
        kghub["artifacts"]["permissive_core"]["expected_edges"] == audit["cc_by_4_0_core"]["edges"]
    )
    assert kghub["disease_focus"][0]["id"] == VITILIGO_MONDO_CURIE
