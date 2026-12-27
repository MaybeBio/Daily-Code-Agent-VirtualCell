"""Web API validation and error-path tests.

422/400/503 responses and degraded-mode behavior without the full corpus.
"""

from __future__ import annotations

import pytest
from fastapi.testclient import TestClient


@pytest.mark.parametrize(
    ("path", "body"),
    [
        ("/api/search", {}),
        ("/api/search", {"query": ""}),
        ("/api/search", {"query": "vitiligo", "top_k": 0}),
        ("/api/search", {"query": "vitiligo", "mode": "unknown"}),
        ("/api/trials/search", {"limit": 0}),
        ("/api/trials/search", {"offset": -1}),
    ],
)
def test_post_endpoints_reject_invalid_payload(
    api_client_errors: TestClient,
    path: str,
    body: dict,
) -> None:
    resp = api_client_errors.post(path, json=body)
    assert resp.status_code == 422


def test_trials_search_rejects_unknown_source(api_client_seeded: TestClient) -> None:
    resp = api_client_seeded.post(
        "/api/trials/search",
        json={"query": "vitiligo", "source": "clinicaltrials.gov", "limit": 5},
    )
    assert resp.status_code == 400
    assert "Unknown source" in resp.json()["detail"]


@pytest.mark.parametrize("bad_top_n", [0, 21, 100])
def test_report_candidates_rejects_out_of_range_top_n(
    api_client_errors: TestClient,
    bad_top_n: int,
) -> None:
    resp = api_client_errors.get(f"/api/report/candidates?top_n={bad_top_n}")
    assert resp.status_code == 400
    assert "top_n" in resp.json()["detail"]


@pytest.mark.parametrize(
    ("path", "params"),
    [
        ("/api/graph/search", {"q": ""}),
        ("/api/graph/search", {"q": "   "}),
        ("/api/graph/neighbors", {"name": ""}),
        ("/api/graph/neighbors", {"name": "  "}),
        ("/api/graph/export", {"edge_limit": 0}),
    ],
)
def test_graph_endpoints_reject_invalid_params(
    api_client_errors: TestClient,
    path: str,
    params: dict,
) -> None:
    resp = api_client_errors.get(path, params=params)
    assert resp.status_code == 400


@pytest.mark.parametrize("path", ["/api/ask", "/api/hypothesize"])
def test_no_generative_route_is_served(api_client_errors: TestClient, path: str) -> None:
    """The engine calls no model API, and these paths are the ones it used to.

    Kept as a regression guard: the modules behind them are gone, so a 200 here
    would mean someone reintroduced a generative endpoint rather than merely
    renamed something.
    """
    assert api_client_errors.post(path, json={"question": "x", "intent": "x"}).status_code == 404


def test_health_reports_degraded_on_empty_db(api_client: TestClient) -> None:
    resp = api_client.get("/api/health")
    assert resp.status_code == 200
    data = resp.json()
    assert data["status"] == "degraded"
    assert data["ready"] is False
    assert data["corpus"]["documents"] == 0


def test_search_returns_empty_results_when_corpus_not_indexed(api_client: TestClient) -> None:
    """Semantic search degrades gracefully: an empty list, not an error."""
    resp = api_client.post("/api/search", json={"query": "vitiligo JAK", "top_k": 5})
    assert resp.status_code == 200
    data = resp.json()
    assert data["query"] == "vitiligo JAK"
    assert data["mode"] == "dense"
    assert data["results"] == []


@pytest.mark.parametrize("mode", ["bm25", "hybrid"])
def test_search_supports_bm25_and_hybrid_modes_without_embeddings(
    api_client: TestClient,
    mode: str,
) -> None:
    """BM25 and hybrid modes return exact identifier matches even when embeddings are absent."""
    from vitiligo.storage import Document, SourceKind, session_scope

    with session_scope() as session:
        session.add(
            Document(
                source=SourceKind.PUBMED,
                source_id="99900001",
                title="Phase 2b study of PF-06651600 in active vitiligo",
                abstract="Ritlecitinib (PF-06651600) clinical trial NCT03715829.",
                publication_types=["Randomized Controlled Trial"],
                mesh_terms=["Humans", "Vitiligo"],
            )
        )
        session.commit()

    resp = api_client.post("/api/search", json={"query": "PF-06651600", "top_k": 5, "mode": mode})
    assert resp.status_code == 200
    body = resp.json()
    assert body["mode"] == mode
    assert body["results"]
    assert body["results"][0]["source_id"] == "99900001"


def test_evidence_endpoint_serves_week_24_results(api_client_seeded: TestClient) -> None:
    """The clinician view reports the primary endpoint, with the rules it applied."""
    resp = api_client_seeded.get("/api/evidence")
    assert resp.status_code == 200
    body = resp.json()
    assert body["week"] == 24
    assert body["count"] == len(body["rows"])
    assert "which patients its figure counted" in body["note"]
    for row in body["rows"]:
        assert row["week"] == 24
        assert row["analysed"] >= 20, f"{row['agent']}: arm too small to state a rate"
        assert row["endpoint"].startswith(("F-VASI", "T-VASI"))
        if row["later"] is not None:
            assert row["later"]["week"] > 24
            assert row["later"]["started"] >= row["later"]["analysed"]


def test_served_responses_name_no_licensed_source(api_client_seeded: TestClient) -> None:
    """DrugBank's terms do not permit redistributing what an operator imported.

    NOTICE states the same rule for the repository, and a real corpus carries
    four such priors. The entity is seeded here so the assertion has something
    to find: a new graph endpoint that forgets the filter fails here rather than
    in someone's licence review.
    """
    from vitiligo.graph.store import upsert_edge, upsert_entity
    from vitiligo.storage import session_scope
    from vitiligo.storage.models import ClaimKind, EntityKind, RelationKind

    with session_scope() as session:
        drug = upsert_entity(
            session,
            kind=EntityKind.DRUG,
            name="Ruxolitinib",
            external_ids={"drugbank": "DB08877", "chembl": "CHEMBL1789941"},
        )
        disease = upsert_entity(session, kind=EntityKind.DISEASE, name="Vitiligo")
        upsert_edge(
            session,
            subject=drug,
            predicate=RelationKind.TREATS,
            obj=disease,
            confidence=0.9,
            extraction_method="structured",
            evidence={"source_type": "prior", "source_id": "drugbank:DB08877"},
            claim=ClaimKind.ASSERTED,
        )
        session.commit()

    for path in (
        "/api/graph/export",
        "/api/graph/search?q=ruxolitinib",
        "/api/graph/neighbors?name=vitiligo",
    ):
        resp = api_client_seeded.get(path)
        assert resp.status_code == 200, path
        assert "drugbank" not in resp.text.lower(), f"{path} redistributes a licensed source"

    # The filter drops one cross-reference, not every cross-reference.
    assert "CHEMBL1789941" in api_client_seeded.get("/api/graph/search?q=ruxolitinib").text


def test_licensed_filters_keep_redistributable_sources() -> None:
    """Open Targets is CC0 and ChEMBL CC-BY-SA: filtering those would lose real data."""
    from vitiligo.web.app import public_evidence, public_external_ids

    assert public_external_ids(
        {"drugbank": "DB08877", "chembl": "CHEMBL1789941", "ensembl": "ENSG00000162434"}
    ) == {"chembl": "CHEMBL1789941", "ensembl": "ENSG00000162434"}
    assert public_evidence(
        [{"source_id": "drugbank:DB08877"}, {"source_id": "opentargets:EFO_0004208"}]
    ) == [{"source_id": "opentargets:EFO_0004208"}]


def test_gnn_discovery_endpoint(api_client) -> None:
    """GET /api/gnn/discovery validates top_k and returns structured GNN + Stage-2 reranker payload."""
    bad = api_client.get("/api/gnn/discovery?top_k=0")
    assert bad.status_code == 400

    resp = api_client.get("/api/gnn/discovery?top_k=5")
    assert resp.status_code == 200
    body = resp.json()
    assert "benchmark_metrics" in body
    assert "stage2_reranker" in body
    assert "functional_screen" in body


def test_gnn_predict_endpoint(api_client) -> None:
    """GET /api/gnn/predict validates parameters and handles predictions."""
    bad_head = api_client.get("/api/gnn/predict?relation=TREATS")
    assert bad_head.status_code == 400

    bad_k = api_client.get("/api/gnn/predict?head=tofacitinib&relation=TREATS&top_k=0")
    assert bad_k.status_code == 400

    # 1. Forward query: (tofacitinib, TREATS, ?)
    resp = api_client.get("/api/gnn/predict?head=tofacitinib&relation=TREATS&top_k=3&kind=DISEASE")
    assert resp.status_code == 200
    body = resp.json()
    assert body["head"] == "tofacitinib"
    assert body["relation"] == "TREATS"
    assert body["query_mode"] == "forward"
    assert "predictions" in body

    # 2. Reverse query: (?, INHIBITS, PDE4B)
    resp_rev = api_client.get("/api/gnn/predict?tail=PDE4B&relation=INHIBITS&top_k=3&kind=DRUG")
    assert resp_rev.status_code == 200
    body_rev = resp_rev.json()
    assert body_rev["tail"] == "PDE4B"
    assert body_rev["query_mode"] == "reverse"
    assert "predictions" in body_rev

    # 3. Triple query: (tofacitinib, TREATS, Vitiligo)
    resp_triple = api_client.get("/api/gnn/predict?head=tofacitinib&tail=Vitiligo&relation=TREATS")
    assert resp_triple.status_code == 200
    body_triple = resp_triple.json()
    assert body_triple["head"] == "tofacitinib"
    assert body_triple["tail"] == "Vitiligo"
    assert body_triple["relation"] == "TREATS"
    assert body_triple["query_mode"] == "triple"
    assert "predictions" in body_triple
    if not body_triple.get("error"):
        assert len(body_triple["predictions"]) == 1
        assert "probability" in body_triple["predictions"][0]


def test_the_discovery_view_counts_the_graph_its_screen_ran_on(
    api_client, tmp_path, monkeypatch
) -> None:
    """The view typed in 96,073 relations and 18,730 entities, the counts of a graph since replaced."""
    import json

    (tmp_path / "exports").mkdir()
    (tmp_path / "exports" / "gnn_candidate_report.json").write_text(
        json.dumps({"num_entities": 18309, "num_edges": 95238}), encoding="utf-8"
    )
    monkeypatch.chdir(tmp_path)
    body = api_client.get("/api/gnn/discovery?top_k=5").json()
    assert body["graph"] == {"entities": 18309, "relations": 95238}


def test_validations_endpoint_serves_verified_seals_and_audits(api_client: TestClient) -> None:
    """GET /api/validations serves live SHA-256 seal checks, mechanisms, and audit summaries."""
    resp = api_client.get("/api/validations")
    assert resp.status_code == 200
    body = resp.json()
    assert body["seals"]["total"] == 34
    assert body["seals"]["verified"] == 34
    assert body["seals"]["all_verified"] is True
    assert body["mechanisms"]["total"] == 6
    assert len(body["biomarker_and_perturbation_audits"]) == 23
    assert body["outcome1_activity_audit"]["all_registries"]["activity_trials_interventional"] == 83
    assert body["outcome4_safety_audit"]["n_trials_with_posted_ae"] == 30


def test_synthesis_endpoint_serves_cross_seal_evidence_ledger(api_client: TestClient) -> None:
    """GET /api/synthesis serves deterministic 57-GEO, 16-S1PR1-context cross-seal synthesis."""
    resp = api_client.get("/api/synthesis")
    assert resp.status_code == 200
    body = resp.json()
    assert body["preregistration_seals"]["verified"] == 34
    assert body["corpus_completion"]["n_total_audited_viable_geos"] == 40
    assert body["corpus_completion"]["n_total_corpus_geos_accounted"] == 57
    assert len(body["s1pr1_16_context_ledger"]) == 16
    assert len(body["endothelium_free_strm_proofs"]) == 4


def test_target_matrix_endpoint_serves_6_layer_convergence(api_client: TestClient) -> None:
    """GET /api/targets/matrix serves the deterministic 33-target x 6-layer evidence matrix."""
    resp = api_client.get("/api/targets/matrix")
    assert resp.status_code == 200
    body = resp.json()
    assert body["preregistration_seals"]["verified"] == 34
    assert body["summary"]["n_targets"] == 33
    assert body["summary"]["n_axes"] == 6
    assert set(body["summary"]["clinically_validated_targets"]) == {"JAK1", "JAK2", "JAK3", "TYK2"}
    assert "IL7R" in body["summary"]["zero_kg_drug_white_space_targets"]
    assert "IL15RA" in body["summary"]["zero_kg_drug_white_space_targets"]
    assert len(body["targets"]) == 33


def test_kinome_endpoint_serves_segregated_cc_by_nc_summary(api_client: TestClient) -> None:
    """GET /api/kinome and /api/kinome/figure.svg serve segregated CC BY-NC 4.0 kinome audit."""
    resp = api_client.get("/api/kinome")
    assert resp.status_code == 200
    body = resp.json()
    assert body["license"]["non_commercial_only"] is True
    assert body["license"]["excluded_from_apache_kg"] is True
    assert body["headline"]["primary_accessible"] == 17
    assert body["headline"]["sensitivity_accessible"] == 111
    assert body["headline"]["self_assignment_verdict"] == "ZERO_SELF_ASSIGNMENT_LEAKAGE"
    assert len(body["zero_onc_leads"]) == 22

    fig = api_client.get("/api/kinome/figure.svg")
    assert fig.status_code == 200
    assert "image/svg+xml" in fig.headers["content-type"]
    assert "<svg" in fig.text

    fig27 = api_client.get("/api/kinome/structure-genetics-figure.svg")
    assert fig27.status_code == 200
    assert "image/svg+xml" in fig27.headers["content-type"]
    assert "<svg" in fig27.text
