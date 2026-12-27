"""FastAPI application serving the corpus as evidence, with no model in the loop.

This is intentionally small: JSON endpoints + one static HTML page.
The HTML page (`static/index.html`) is the Evidence Engine UI.

Every endpoint here answers from stored records. Nothing is generated: the
served page states what a trial reported and where to read it, so a reader can
check any number against its registry entry. There is no model API client in
the engine at all, which is why that holds without a caveat.

For public deployment (Docker / Render / VPS), configure:
- ``VITILIGO_DB_PATH`` pointing at a persistent volume with the corpus DB
- ``VITILIGO_RATE_LIMIT_POST_PER_MINUTE`` (default 30) for basic abuse protection
"""

from __future__ import annotations

import asyncio
import json
import logging
import threading
from collections.abc import AsyncIterator
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Any

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from vitiligo import __version__
from vitiligo.config import get_settings
from vitiligo.corpus_stats import get_corpus_stats
from vitiligo.embed import SearchMode, semantic_search
from vitiligo.evidence import classify_document, evidence_level_label
from vitiligo.graph import export_graph_snapshot, get_neighbors, search_entities, summarize_graph
from vitiligo.reports import build_candidate_report
from vitiligo.reports import report_to_dict as candidate_report_to_dict
from vitiligo.reports.clinical import build_evidence_rows, evidence_to_dict
from vitiligo.reports.cross_seal_synthesis import build_cross_seal_synthesis
from vitiligo.reports.target_convergence import load_or_build_target_convergence_matrix
from vitiligo.reports.validation_ledger import build_validation_ledger
from vitiligo.storage import TrialSourceKind, init_db
from vitiligo.trials import TrialFilter, list_trials, summarize_trials
from vitiligo.trials.query import count_trials
from vitiligo.web.proxy import ForwardedProtoMiddleware
from vitiligo.web.ratelimit import RateLimitMiddleware

STATIC_DIR = Path(__file__).resolve().parent / "static"
REPO_ROOT = Path(__file__).resolve().parent.parent.parent.parent
logger = logging.getLogger(__name__)


class SearchRequest(BaseModel):
    query: str = Field(..., min_length=1, description="Free-text search query.")
    top_k: int = Field(10, ge=1, le=50)
    mode: SearchMode = Field(
        "dense",
        description="Retrieval mode: dense (BGE cosine), bm25 (lexical), or hybrid (BM25 + dense RRF).",
    )


class TrialsSearchRequest(BaseModel):
    query: str | None = Field(None, description="Free-text term over title / summary / conditions.")
    status: str | None = Field(None, description="Overall status (e.g. RECRUITING, COMPLETED).")
    phase: str | None = Field(None, description="Phase (e.g. PHASE2).")
    country: str | None = Field(None, description="Location country.")
    source: str | None = Field(None, description="Restrict to a registry: ctgov | euctr | ictrp.")
    has_results: bool | None = Field(None, description="Restrict to trials with reported results.")
    limit: int = Field(25, ge=1, le=100)
    offset: int = Field(0, ge=0)


def _trial_to_dict(trial: Any) -> dict[str, Any]:
    src = trial.source
    return {
        "source": src.value if hasattr(src, "value") else str(src),
        "source_id": trial.source_id,
        "brief_title": trial.brief_title,
        "official_title": trial.official_title,
        "status": trial.status,
        "phases": trial.phases,
        "study_type": trial.study_type,
        "summary": trial.summary,
        "conditions": trial.conditions,
        "interventions": trial.interventions,
        "sponsors": trial.sponsors,
        "countries": trial.countries,
        "enrollment_count": trial.enrollment_count,
        "enrollment_type": trial.enrollment_type,
        "primary_outcomes": trial.primary_outcomes,
        "secondary_outcomes": trial.secondary_outcomes,
        "start_date": trial.start_date,
        "completion_date": trial.completion_date,
        "last_update_date": trial.last_update_date,
        "has_results": trial.has_results,
    }


# Candidate reports are deterministic for a given corpus, but each build runs
# several semantic searches. Cache per (top_n, DB file, DB mtime) so repeated
# GETs are cheap; any DB write invalidates.
_candidate_report_cache: dict[tuple[int, str, int], dict[str, Any]] = {}
_candidate_report_lock = threading.Lock()


def _cached_candidate_report(top_n: int) -> dict[str, Any]:
    db_path = get_settings().resolved_db_path
    mtime = db_path.stat().st_mtime_ns if db_path.is_file() else 0
    key = (top_n, str(db_path), mtime)
    with _candidate_report_lock:
        cached = _candidate_report_cache.get(key)
        if cached is None:
            cached = candidate_report_to_dict(build_candidate_report(top_n=top_n))
            stale = [k for k in _candidate_report_cache if k[1:] != key[1:]]
            for k in stale:
                del _candidate_report_cache[k]
            _candidate_report_cache[key] = cached
        return cached


_evidence_cache: dict[tuple[str, int], dict[str, Any]] = {}
_evidence_lock = threading.Lock()


def _cached_evidence() -> dict[str, Any]:
    """Posted trial results for the clinician view, rebuilt when the corpus changes.

    JAK trials and the non-JAK trials that post a threshold responder rate.
    The scenario model is built from the JAK atlas alone and does not come
    through here, which is what keeps AMG 714's F-VASI rows out of a fit whose
    pre-registration describes a JAK-only dataset.
    """
    from vitiligo.reports import build_jak_atlas
    from vitiligo.reports.jak_arms import harmonize_arms
    from vitiligo.reports.non_jak import non_jak_arm_rows

    db_path = get_settings().resolved_db_path
    key = (str(db_path), db_path.stat().st_mtime_ns if db_path.is_file() else 0)
    with _evidence_lock:
        cached = _evidence_cache.get(key)
        if cached is None:
            rows = harmonize_arms(build_jak_atlas()) + non_jak_arm_rows()
            cached = evidence_to_dict(build_evidence_rows(rows))
            _evidence_cache.clear()
            _evidence_cache[key] = cached
        return cached


def _prewarm_evidence() -> None:
    logger.info("Prewarming posted trial results...")
    payload = _cached_evidence()
    logger.info("Trial results ready (%d rows).", payload.get("count", 0))


def _prewarm_embeddings() -> None:
    from vitiligo.embed.cache import warm_embedding_index
    from vitiligo.embed.encoder import get_encoder

    logger.info("Prewarming embedding model...")
    get_encoder().encode(["vitiligo evidence engine warmup"])
    count = warm_embedding_index()
    logger.info("Embedding model ready (index vectors=%d).", count)


@asynccontextmanager
async def _lifespan(app: FastAPI) -> AsyncIterator[None]:
    settings = get_settings()
    if settings.prewarm_embeddings:
        try:
            await asyncio.to_thread(_prewarm_embeddings)
        except Exception:
            logger.exception("Embedding prewarm failed; first search may be slow.")
    # The landing page reads /api/evidence, and building it from the atlas takes
    # about ten seconds, against under two milliseconds once cached. Doing it
    # here rather than on first request means a restart costs a slower deploy
    # instead of one visitor waiting: a health check gates traffic on this
    # having finished. Unconditional because there is no deployment in which
    # the page a clinician lands on should be the slow one.
    try:
        await asyncio.to_thread(_prewarm_evidence)
    except Exception:
        logger.exception("Evidence prewarm failed; the first page load will be slow.")
    yield


# DrugBank is ingested from the operator's own licensed export. Its academic
# licence does not permit redistribution, so nothing derived from it may leave a
# public endpoint, even as a provenance note on a graph edge.
# Sources whose terms do not permit redistributing what we imported. The
# operator may hold a licence for them; a visitor to this page does not.
# NOTICE states the same rule for the repository.
LICENSED_SOURCES = ("drugbank",)
LICENSED_SOURCE_PREFIXES = tuple(f"{name}:" for name in LICENSED_SOURCES)


def public_evidence(items: list[dict[str, Any]] | None) -> list[dict[str, Any]]:
    """Evidence entries that may be served publicly."""
    return [
        item
        for item in (items or [])
        if not str(item.get("source_id", "")).startswith(LICENSED_SOURCE_PREFIXES)
    ]


def public_external_ids(ids: dict[str, str] | None) -> dict[str, str]:
    """Cross-references that may be served publicly.

    A bare accession is arguably a pointer rather than content, but the licence
    is not ours to interpret on an operator's behalf, and dropping one
    cross-reference costs nothing.
    """
    return {k: v for k, v in (ids or {}).items() if k.lower() not in LICENSED_SOURCES}


def create_app() -> FastAPI:
    init_db()
    settings = get_settings()

    app = FastAPI(
        title="Vitiligo Initiative — Evidence Engine",
        version=__version__,
        description=(
            "Open, verifiable evidence for stopping vitiligo spread and driving "
            "repigmentation. Answers from stored records; calls no model API."
        ),
        lifespan=_lifespan,
    )

    if settings.rate_limit_post_per_minute > 0:
        app.add_middleware(
            RateLimitMiddleware,
            post_limit_per_minute=settings.rate_limit_post_per_minute,
            trusted_proxy_hops=settings.trusted_proxy_hops,
        )

    if settings.trusted_proxy_hops > 0:
        app.add_middleware(
            ForwardedProtoMiddleware,
            trusted_proxy_hops=settings.trusted_proxy_hops,
        )

    app.add_middleware(
        CORSMiddleware,
        allow_origins=["*"],
        allow_credentials=False,
        allow_methods=["GET", "POST"],
        allow_headers=["*"],
    )

    @app.get("/api/health")
    def health() -> dict[str, Any]:
        stats = get_corpus_stats()
        ready = stats["database"]["exists"] and stats["documents"] > 0
        return {
            "status": "ok" if ready else "degraded",
            "version": __version__,
            "ready": ready,
            "corpus": stats,
        }

    @app.get("/api/stats")
    def stats() -> dict[str, Any]:
        corpus = get_corpus_stats()
        trial_summary = summarize_trials()
        return {
            "corpus": corpus,
            "trials": {
                "total": trial_summary["total"][0].count if trial_summary["total"] else 0,
                "by_source": [
                    {"label": r.label, "count": r.count} for r in trial_summary.get("by_source", [])
                ],
            },
        }

    @app.post("/api/search")
    def search(req: SearchRequest) -> dict[str, Any]:
        """Document search supporting dense, lexical BM25, and hybrid RRF modes."""
        hits = semantic_search(query=req.query, top_k=req.top_k, mode=req.mode)
        results = []
        for rank, hit in enumerate(hits, start=1):
            level = classify_document(hit.document)
            results.append(
                {
                    "rank": rank,
                    "score": hit.score,
                    "source": hit.document.source.value,
                    "source_id": hit.document.source_id,
                    "title": hit.document.title,
                    "journal": hit.document.journal,
                    "year": hit.document.year,
                    "doi": hit.document.doi,
                    "abstract": hit.document.abstract,
                    "mesh_terms": hit.document.mesh_terms,
                    "evidence_level": level.value,
                    "evidence_level_label": evidence_level_label(level),
                }
            )
        return {"query": req.query, "mode": req.mode, "results": results}

    # There is no generative endpoint here, and no module behind one: a page
    # aimed at clinicians should show what the evidence says, not what a model
    # infers from it. The 404s are covered by a test, so re-adding one is a
    # deliberate act rather than an accident.

    @app.get("/api/evidence")
    async def evidence() -> dict[str, Any]:
        """What each drug and dose reported at the primary endpoint, with its control."""
        return await asyncio.to_thread(_cached_evidence)

    @app.get("/api/report/candidates")
    async def report_candidates(top_n: int = 10) -> dict[str, Any]:
        """Evidence-scored candidate rankings, computed from stored records."""
        if top_n < 1 or top_n > 20:
            raise HTTPException(status_code=400, detail="top_n must be between 1 and 20.")
        return await asyncio.to_thread(_cached_candidate_report, top_n)

    @app.post("/api/trials/search")
    def trials_search(req: TrialsSearchRequest) -> dict[str, Any]:
        if req.source:
            try:
                sources = (TrialSourceKind(req.source.lower()),)
            except ValueError as exc:
                raise HTTPException(
                    status_code=400,
                    detail=f"Unknown source '{req.source}'. Allowed: ctgov, euctr, ictrp, isrctn.",
                ) from exc
        else:
            sources = tuple(TrialSourceKind)  # type: ignore[assignment]

        filt = TrialFilter(
            query=req.query,
            status=req.status,
            phase=req.phase,
            country=req.country,
            sources=sources,
            has_results=req.has_results,
            limit=req.limit,
            offset=req.offset,
        )
        trials = list_trials(filt)
        total = count_trials(filt)
        return {
            "total": total,
            "limit": req.limit,
            "offset": req.offset,
            "results": [_trial_to_dict(t) for t in trials],
        }

    @app.get("/api/trials/stats")
    def trials_stats() -> dict[str, Any]:
        summary = summarize_trials()
        return {
            "total": summary["total"][0].count if summary["total"] else 0,
            "by_source": [
                {"label": r.label, "count": r.count} for r in summary.get("by_source", [])
            ],
            "by_status": [{"label": r.label, "count": r.count} for r in summary["by_status"]],
            "by_results": [{"label": r.label, "count": r.count} for r in summary["by_results"]],
        }

    @app.get("/api/graph/stats")
    def graph_stats() -> dict[str, Any]:
        summary = summarize_graph()
        return {
            "total": [{"label": r.label, "count": r.count} for r in summary["total"]],
            "by_kind": [{"label": r.label, "count": r.count} for r in summary["by_kind"]],
            "by_predicate": [{"label": r.label, "count": r.count} for r in summary["by_predicate"]],
            "by_method": [{"label": r.label, "count": r.count} for r in summary["by_method"]],
        }

    @app.get("/api/graph/search")
    def graph_search(q: str, limit: int = 25) -> dict[str, Any]:
        if not q.strip():
            raise HTTPException(status_code=400, detail="Query parameter q is required.")
        entities = search_entities(q.strip(), limit=min(limit, 100))
        return {
            "query": q,
            "results": [
                {
                    "kind": e.kind.value if hasattr(e.kind, "value") else str(e.kind),
                    "key": e.key,
                    "name": e.name,
                    "aliases": e.aliases,
                    "external_ids": public_external_ids(e.external_ids),
                }
                for e in entities
            ],
        }

    @app.get("/api/graph/neighbors")
    def graph_neighbors(
        name: str,
        hops: int = 1,
        limit: int = 50,
    ) -> dict[str, Any]:
        if not name.strip():
            raise HTTPException(status_code=400, detail="Query parameter name is required.")
        edges = get_neighbors(name.strip(), hops=hops, limit=min(limit, 200))
        return {
            "name": name,
            "hops": hops,
            "results": [
                {
                    "subject_kind": e.subject_kind,
                    "subject_name": e.subject_name,
                    "predicate": e.predicate,
                    "object_kind": e.object_kind,
                    "object_name": e.object_name,
                    "confidence": e.confidence,
                    "extraction_method": e.extraction_method,
                    "evidence_count": e.evidence_count,
                }
                for e in edges
            ],
        }

    @app.get("/api/graph/export")
    def graph_export(edge_limit: int | None = None) -> dict[str, Any]:
        if edge_limit is not None and edge_limit < 1:
            raise HTTPException(status_code=400, detail="edge_limit must be >= 1.")
        snapshot = export_graph_snapshot(
            edge_limit=min(edge_limit, 10_000) if edge_limit is not None else None
        )
        # The snapshot carries each edge's provenance and each entity's
        # cross-references, either of which can name a licensed source the
        # operator may hold but may not redistribute.
        for edge in snapshot.get("edges", []):
            edge["evidence"] = public_evidence(edge.get("evidence"))
        for entity in snapshot.get("entities", []):
            entity["external_ids"] = public_external_ids(entity.get("external_ids"))
        return snapshot

    @app.get("/api/gnn/discovery")
    def gnn_discovery(top_k: int = 20) -> dict[str, Any]:
        """Serve precomputed RGAT-4H + ComplEx GNN link prediction metrics, Stage-1 functional screen, and Stage-2 translational reranker results."""
        if top_k < 1 or top_k > 50:
            raise HTTPException(status_code=400, detail="top_k must be between 1 and 50.")

        def _read_json(path: Path) -> dict[str, Any]:
            if not path.is_file():
                return {}
            try:
                parsed: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
                return parsed
            except Exception:
                return {}

        train_res = _read_json(Path("exports/gnn_train_results.json"))
        rerank_res = _read_json(Path("exports/gnn_reranked_candidates.json"))
        screen_res = _read_json(Path("exports/gnn_candidate_report.json"))

        return {
            # The graph the screen ran on, as its output records it.
            "graph": {
                "entities": screen_res.get("num_entities"),
                "relations": screen_res.get("num_edges"),
            },
            "benchmark_metrics": train_res.get("test_metrics", {}),
            "stage2_reranker": {
                "architecture": rerank_res.get("architecture", ""),
                "cv_oof_auroc": rerank_res.get("cv_oof_auroc", 0.0),
                "cv_oof_accuracy": rerank_res.get("cv_oof_accuracy", 0.0),
                "candidates": rerank_res.get("candidates", [])[:top_k],
            },
            "functional_screen": {
                "durability_top_k": screen_res.get("durability_top_k", [])[:top_k],
                "regeneration_top_k": screen_res.get("regeneration_top_k", [])[:top_k],
                "synergistic_combinations_top_k": screen_res.get(
                    "synergistic_combinations_top_k", []
                )[:top_k],
            },
        }

    @app.get("/api/gnn/predict")
    def gnn_predict_endpoint(
        head: str | None = None,
        tail: str | None = None,
        relation: str = "TREATS",
        top_k: int = 10,
        kind: str | None = None,
        canonical: bool = True,
    ) -> dict[str, Any]:
        """Predict top entities or score a link across forward, reverse, or triple queries:
        1. Forward: (head, rel, ?) -> predicts top tails.
        2. Reverse: (?, rel, tail) -> predicts top heads.
        3. Triple: (head, rel, tail) -> scores the exact edge.
        """
        clean_head = head.strip() if head and head.strip() else None
        clean_tail = tail.strip() if tail and tail.strip() else None
        clean_rel = relation.strip() if relation and relation.strip() else "TREATS"

        if not clean_head and not clean_tail:
            raise HTTPException(status_code=400, detail="Either head or tail must be provided.")
        if top_k < 1 or top_k > 50:
            raise HTTPException(status_code=400, detail="top_k must be between 1 and 50.")
        query_mode = (
            "triple" if (clean_head and clean_tail) else ("forward" if clean_head else "reverse")
        )

        try:
            from vitiligo.gnn.dataset import load_graph_dataset
            from vitiligo.gnn.train import load_trained_gnn

            dataset = load_graph_dataset()
            model = load_trained_gnn()
            results = model.predict_top_k(
                head_name=clean_head,
                tail_name=clean_tail,
                rel_name=clean_rel,
                dataset=dataset,
                top_k=top_k,
                target_kind=kind.strip() if kind else None,
                canonical_only=canonical,
            )
            return {
                "head": clean_head,
                "tail": clean_tail,
                "relation": clean_rel,
                "query_mode": query_mode,
                "predictions": results,
            }
        except Exception as exc:
            logger.warning("GNN predict endpoint warning: %s", exc)
            return {
                "head": clean_head,
                "tail": clean_tail,
                "relation": clean_rel,
                "query_mode": query_mode,
                "predictions": [],
                "error": str(exc),
            }

    @app.get("/api/validations")
    def validations_endpoint() -> dict[str, Any]:
        """Return live SHA-256 pre-registration seals, mechanisms, biomarker, and safety audits."""
        return build_validation_ledger()

    @app.get("/api/synthesis")
    def synthesis_endpoint() -> dict[str, Any]:
        """Return deterministic cross-seal synthesis across all 12 omics/proteomics seals (57 GEOs)."""
        return build_cross_seal_synthesis()

    @app.get("/api/targets/matrix")
    def target_matrix_endpoint() -> dict[str, Any]:
        """Return the deterministic 6-layer translational target evidence convergence matrix."""
        return load_or_build_target_convergence_matrix()

    @app.get("/api/kinome")
    def kinome_audit_endpoint() -> dict[str, Any]:
        """Return segregated CC BY-NC 4.0 / CC BY-SA 3.0 AlphaFold Kinome x ChEMBL 37 audit."""
        summary_path = REPO_ROOT / "docs" / "kinome" / "data" / "kinome-space-summary.json"
        if not summary_path.is_file():
            raise HTTPException(status_code=404, detail="Kinome audit summary not present.")
        payload: dict[str, Any] = json.loads(summary_path.read_text(encoding="utf-8"))
        return payload

    @app.get("/api/kinome/figure.svg")
    def kinome_figure_endpoint() -> FileResponse:
        """Serve the 3-panel CC BY-NC 4.0 AlphaFold Kinome x ChEMBL 37 summary SVG."""
        fig_path = (
            REPO_ROOT / "docs" / "kinome" / "figures" / "fig_kinome_signaling_and_repurposing.svg"
        )
        if not fig_path.is_file():
            raise HTTPException(status_code=404, detail="Kinome summary SVG not present.")
        return FileResponse(fig_path, media_type="image/svg+xml")

    @app.get("/api/kinome/singlecell-spatial-figure.svg")
    def kinome_sc_spatial_figure_endpoint() -> FileResponse:
        """Serve the Seal #26 single-cell & 8 um Visium HD spatial Kinome co-residency SVG."""
        fig_path = REPO_ROOT / "docs" / "kinome" / "figures" / "fig_kinome_singlecell_spatial.svg"
        if not fig_path.is_file():
            raise HTTPException(status_code=404, detail="Kinome Seal #26 SVG not present.")
        return FileResponse(fig_path, media_type="image/svg+xml")

    @app.get("/api/kinome/structure-genetics-figure.svg")
    def kinome_sge_figure_endpoint() -> FileResponse:
        """Serve the Seal #27 3D AFDB, gnomAD/MGI genetics, & JAK1-escape SVG."""
        fig_path = (
            REPO_ROOT / "docs" / "kinome" / "figures" / "fig_kinome_structure_genetics_escape.svg"
        )
        if not fig_path.is_file():
            raise HTTPException(status_code=404, detail="Kinome Seal #27 SVG not present.")
        return FileResponse(fig_path, media_type="image/svg+xml")

    app.mount(
        "/static",
        StaticFiles(directory=str(STATIC_DIR)),
        name="static",
    )

    @app.get("/")
    def index() -> FileResponse:
        return FileResponse(STATIC_DIR / "index.html")

    @app.get("/privacy")
    def privacy() -> FileResponse:
        return FileResponse(STATIC_DIR / "privacy.html")

    @app.get("/terms")
    def terms() -> FileResponse:
        return FileResponse(STATIC_DIR / "terms.html")

    return app


app = create_app()
