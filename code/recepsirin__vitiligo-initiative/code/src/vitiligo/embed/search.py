"""Semantic, lexical (BM25), and hybrid (RRF) search over the local document store.

Brute-force cosine similarity is fine at our scale (tens of thousands of
docs). Vectors are stored normalized, so cosine reduces to a single
dense matmul. The embedding matrix is cached in-process (see
``vitiligo.embed.cache``) and invalidated when the SQLite file changes.

Hybrid mode fuses dense BGE cosine rankings with an in-process biomedical
Okapi BM25 lexical index (``vitiligo.embed.bm25``) via Reciprocal Rank
Fusion (Cormack et al., SIGIR 2009; k = 60), recovering exact matches on
drug codes, rare gene symbols, trial IDs, and GEO accessions while retaining
semantic generalization and evidence-level weighting.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from sqlmodel import select

from vitiligo.embed.bm25 import get_bm25_index
from vitiligo.embed.cache import get_chunk_index, get_embedding_index
from vitiligo.embed.chunking import snippet as make_snippet
from vitiligo.embed.encoder import DEFAULT_MODEL, get_encoder
from vitiligo.evidence import EvidenceLevel, classify_document
from vitiligo.logging import get_logger
from vitiligo.storage import Document, init_db, session_scope

logger = get_logger(__name__)

SearchMode = Literal["dense", "bm25", "hybrid"]

# Subtracted from cosine similarity so preclinical hits rank below human clinical
# evidence when embeddings are similarly relevant.
_EVIDENCE_SCORE_PENALTY: dict[EvidenceLevel, float] = {
    EvidenceLevel.MOUSE: 0.08,
    EvidenceLevel.IN_VITRO: 0.05,
}

# Multiplicative damping applied to BM25 and fused RRF scores so preclinical
# animal/in-vitro records remain ranked below comparable human clinical evidence
# while preserving exact single-identifier matches.
_EVIDENCE_MULTIPLIER: dict[EvidenceLevel, float] = {
    EvidenceLevel.MOUSE: 0.75,
    EvidenceLevel.IN_VITRO: 0.85,
}

DEFAULT_RRF_K = 60


MAX_EVIDENCE_PENALTY = max(_EVIDENCE_SCORE_PENALTY.values())


def evidence_adjusted_score(cosine: float, document: Document) -> float:
    """Apply a small penalty for animal/in-vitro papers after cosine similarity."""
    level = classify_document(document)
    return cosine - _EVIDENCE_SCORE_PENALTY.get(level, 0.0)


def evidence_multiplied_score(raw_score: float, document: Document) -> float:
    """Apply multiplicative preclinical damping to scale-free scores (BM25 / RRF)."""
    level = classify_document(document)
    return raw_score * _EVIDENCE_MULTIPLIER.get(level, 1.0)


def shortlist(scores: np.ndarray, top_k: int) -> np.ndarray:
    """Positions that could still reach the top ``top_k`` once the penalty is applied.

    The penalty only ever lowers a score, and never by more than
    ``MAX_EVIDENCE_PENALTY``. So anything scoring below the ``top_k``-th raw
    score minus that penalty cannot overtake it, whatever the penalties turn
    out to be. Ranking the shortlist therefore gives the same answer as
    ranking everything, while loading a handful of documents instead of the
    whole corpus.
    """
    if scores.size == 0:
        return np.empty(0, dtype=np.intp)
    keep = min(top_k, scores.size)
    leaders = np.argpartition(-scores, keep - 1)[:keep]
    cutoff = float(scores[leaders].min()) - MAX_EVIDENCE_PENALTY
    return np.flatnonzero(scores >= cutoff)


@dataclass
class SearchHit:
    document: Document
    score: float
    # Set when the hit came from a passage of the body rather than the abstract.
    section: str | None = None
    snippet: str | None = None


def reciprocal_rank_fusion(
    ranked_lists: list[tuple[list[int], float]],
    *,
    rrf_k: int = DEFAULT_RRF_K,
) -> list[tuple[int, float]]:
    """Fuse ranked document-ID lists using weighted Reciprocal Rank Fusion.

    Args:
        ranked_lists: Sequence of ``(ordered_doc_ids, weight)`` pairs, each ordered
            from rank 1 (best) downward.
        rrf_k: Smoothing constant (standard default ``60``).

    Returns:
        List of ``(doc_id, fused_score)`` sorted descending by score, then doc_id.
    """
    fused: dict[int, float] = {}
    for doc_ids, weight in ranked_lists:
        if weight <= 0.0:
            continue
        for rank, doc_id in enumerate(doc_ids, start=1):
            fused[doc_id] = fused.get(doc_id, 0.0) + weight / float(rrf_k + rank)
    return sorted(fused.items(), key=lambda item: (-item[1], item[0]))


def _dense_search(
    query: str,
    top_k: int = 10,
    model_name: str = DEFAULT_MODEL,
    scope: str = "title_abstract",
) -> list[SearchHit]:
    """Return the top-k documents matching ``query`` by dense cosine similarity."""
    init_db()

    index = get_embedding_index(model_name=model_name, scope=scope)
    if index is None:
        logger.warning(
            "No embeddings stored for model=%s scope=%s. Run `vitiligo embed run` first.",
            model_name,
            scope,
        )
        return []

    encoder = get_encoder(model_name=model_name)
    query_vec = encoder.encode([query])[0]
    scores = index.matrix @ query_vec

    candidates = shortlist(scores, top_k)
    candidate_ids = {index.doc_ids[int(i)] for i in candidates}

    with session_scope() as session:
        documents = {
            d.id: d
            for d in session.exec(
                select(Document).where(Document.id.in_(candidate_ids))  # type: ignore[union-attr]
            ).all()
        }

        ranked: list[tuple[float, float, int]] = []
        for position in candidates:
            i = int(position)
            doc = documents.get(index.doc_ids[i])
            if doc is None:
                continue
            raw = float(scores[i])
            adjusted = evidence_adjusted_score(raw, doc)
            ranked.append((adjusted, raw, i))

        ranked.sort(key=lambda item: (-item[0], -item[1]))
        top_ranked = ranked[:top_k]

        hits: list[SearchHit] = []
        for adjusted, _raw, i in top_ranked:
            doc = documents.get(index.doc_ids[i])
            if doc is None:
                continue
            hits.append(SearchHit(document=doc, score=adjusted))
        return hits


def bm25_search(
    query: str,
    top_k: int = 10,
    *,
    apply_evidence_weighting: bool = True,
) -> list[SearchHit]:
    """Return the top-k documents matching ``query`` by biomedical Okapi BM25."""
    init_db()
    index = get_bm25_index()
    if index is None or not index.doc_ids:
        return []

    scores = index.score_query(query)
    positive = np.flatnonzero(scores > 0.0)
    if positive.size == 0:
        return []

    # Because minimum evidence multiplier is 0.75, keeping candidates within
    # a generous pool guarantees no top-k clinical hit is lost before reranking.
    pool_size = min(positive.size, max(top_k * 4, 60))
    pos_scores = scores[positive]
    if positive.size > pool_size:
        top_idx = np.argpartition(-pos_scores, pool_size - 1)[:pool_size]
        candidates = positive[top_idx]
    else:
        candidates = positive

    candidate_ids = {index.doc_ids[int(i)] for i in candidates}
    with session_scope() as session:
        documents = {
            d.id: d
            for d in session.exec(
                select(Document).where(Document.id.in_(candidate_ids))  # type: ignore[union-attr]
            ).all()
        }

        ranked: list[tuple[float, float, int]] = []
        for position in candidates:
            i = int(position)
            doc = documents.get(index.doc_ids[i])
            if doc is None:
                continue
            raw = float(scores[i])
            adjusted = evidence_multiplied_score(raw, doc) if apply_evidence_weighting else raw
            ranked.append((adjusted, raw, i))

        ranked.sort(key=lambda item: (-item[0], -item[1]))
        hits: list[SearchHit] = []
        for adjusted, _raw, i in ranked[:top_k]:
            doc = documents.get(index.doc_ids[i])
            if doc is not None:
                hits.append(SearchHit(document=doc, score=adjusted))
        return hits


def _adaptive_bm25_weight(query: str, idf: dict[str, float]) -> float:
    """Increase lexical RRF weight smoothly when the query contains a rare identifier.

    Standard conceptual queries (max IDF <= 6.0, appearing in >= ~0.25% of docs)
    receive balanced 1:1 fusion. Rare biomedical identifiers (drug codes, trial IDs,
    GEO accessions, rare gene symbols with IDF > 6.0) smoothly ramp BM25 weight
    so exact lexical hits are not drowned out by dense-only generic neighbors.
    """
    from vitiligo.embed.bm25 import tokenize_biomedical

    tokens = dict.fromkeys(tokenize_biomedical(query))
    max_idf = max((idf[t] for t in tokens if t in idf), default=0.0)
    if max_idf <= 6.0:
        return 1.0
    return 1.0 + (max_idf - 6.0)


def hybrid_search(
    query: str,
    top_k: int = 10,
    model_name: str = DEFAULT_MODEL,
    scope: str = "title_abstract",
    *,
    rrf_k: int = DEFAULT_RRF_K,
    dense_weight: float = 1.0,
    bm25_weight: float | None = None,
) -> list[SearchHit]:
    """Fuse dense semantic and lexical BM25 rankings via Reciprocal Rank Fusion.

    Builds a compact candidate union (top ``pool_k`` from dense cosine and top
    ``pool_k`` from BM25) and hydrates only those documents in a single SQLite
    query, giving every candidate its exact dense and BM25 rank before RRF fusion.
    When ``bm25_weight`` is omitted, uses information-theoretic IDF-adaptive
    weighting (1.0 for broad conceptual queries, ramped above IDF 6.0 for rare
    biomedical identifiers).
    """
    init_db()
    emb_index = get_embedding_index(model_name=model_name, scope=scope)
    bm25_index = get_bm25_index()

    if emb_index is None:
        return bm25_search(query=query, top_k=top_k, apply_evidence_weighting=True)
    if bm25_index is None or not bm25_index.doc_ids:
        return _dense_search(query=query, top_k=top_k, model_name=model_name, scope=scope)

    pool_k = max(top_k * 10, 100)

    encoder = get_encoder(model_name=model_name)
    query_vec = encoder.encode([query])[0]
    dense_scores = emb_index.matrix @ query_vec
    bm25_scores = bm25_index.score_query(query)

    # Top dense candidates (fast argpartition, no ORM over-hydration)
    n_dense = dense_scores.size
    if n_dense > pool_k:
        dense_top_pos = np.argpartition(-dense_scores, pool_k - 1)[:pool_k]
    else:
        dense_top_pos = np.arange(n_dense, dtype=np.intp)
    dense_pool_ids = {emb_index.doc_ids[int(p)] for p in dense_top_pos}

    # Top positive BM25 candidates
    pos_bm25 = np.flatnonzero(bm25_scores > 0.0)
    if pos_bm25.size > pool_k:
        top_local = np.argpartition(-bm25_scores[pos_bm25], pool_k - 1)[:pool_k]
        bm25_top_pos = pos_bm25[top_local]
    else:
        bm25_top_pos = pos_bm25
    bm25_pool_ids = {bm25_index.doc_ids[int(p)] for p in bm25_top_pos}

    if not bm25_pool_ids:
        return _dense_search(query=query, top_k=top_k, model_name=model_name, scope=scope)

    candidate_ids = dense_pool_ids | bm25_pool_ids

    # Map candidate doc_ids to their exact dense and BM25 scores across the union
    emb_pos_by_id = {
        doc_id: pos for pos, doc_id in enumerate(emb_index.doc_ids) if doc_id in candidate_ids
    }
    bm25_pos_by_id = {
        doc_id: pos for pos, doc_id in enumerate(bm25_index.doc_ids) if doc_id in candidate_ids
    }

    with session_scope() as session:
        docs_by_id = {
            d.id: d
            for d in session.exec(
                select(Document).where(Document.id.in_(candidate_ids))  # type: ignore[union-attr]
            ).all()
            if d.id is not None
        }

    # Evidence-adjusted dense ranking across the candidate union
    dense_ranked: list[tuple[float, float, int]] = []
    for doc_id, pos in emb_pos_by_id.items():
        doc = docs_by_id.get(doc_id)
        if doc is None:
            continue
        raw = float(dense_scores[pos])
        dense_ranked.append((evidence_adjusted_score(raw, doc), raw, doc_id))
    dense_ranked.sort(key=lambda item: (-item[0], -item[1], item[2]))
    dense_ids = [doc_id for _, _, doc_id in dense_ranked]
    dense_adj_map = {doc_id: adj for adj, _, doc_id in dense_ranked}

    # Evidence-adjusted BM25 ranking across positive-BM25 candidates in the union
    bm25_ranked: list[tuple[float, float, int]] = []
    for doc_id, pos in bm25_pos_by_id.items():
        raw = float(bm25_scores[pos])
        if raw <= 0.0:
            continue
        doc = docs_by_id.get(doc_id)
        if doc is None:
            continue
        bm25_ranked.append((evidence_multiplied_score(raw, doc), raw, doc_id))
    bm25_ranked.sort(key=lambda item: (-item[0], -item[1], item[2]))
    bm25_ids = [doc_id for _, _, doc_id in bm25_ranked]
    bm25_adj_map = {doc_id: adj for adj, _, doc_id in bm25_ranked}

    eff_bm25_weight = (
        _adaptive_bm25_weight(query, bm25_index.idf) if bm25_weight is None else bm25_weight
    )
    fused = reciprocal_rank_fusion(
        [(dense_ids, dense_weight), (bm25_ids, eff_bm25_weight)],
        rrf_k=rrf_k,
    )

    reranked: list[tuple[float, float, float, int]] = []
    for doc_id, rrf_score in fused:
        if doc_id not in docs_by_id:
            continue
        reranked.append(
            (
                rrf_score,
                bm25_adj_map.get(doc_id, 0.0),
                dense_adj_map.get(doc_id, -1.0),
                doc_id,
            )
        )

    reranked.sort(key=lambda item: (-item[0], -item[1], -item[2], item[3]))
    return [
        SearchHit(document=docs_by_id[doc_id], score=rrf)
        for rrf, _b, _d, doc_id in reranked[:top_k]
    ]


def semantic_search(
    query: str,
    top_k: int = 10,
    model_name: str = DEFAULT_MODEL,
    scope: str = "title_abstract",
    *,
    mode: SearchMode = "dense",
    rrf_k: int = DEFAULT_RRF_K,
) -> list[SearchHit]:
    """Return the top-k documents matching ``query`` under dense, BM25, or hybrid RRF mode."""
    if mode == "dense":
        return _dense_search(query=query, top_k=top_k, model_name=model_name, scope=scope)
    if mode == "bm25":
        return bm25_search(query=query, top_k=top_k)
    if mode == "hybrid":
        return hybrid_search(
            query=query,
            top_k=top_k,
            model_name=model_name,
            scope=scope,
            rrf_k=rrf_k,
        )
    raise ValueError(f"Unsupported search mode: {mode!r} (expected 'dense', 'bm25', or 'hybrid')")


def search_full_text(
    query: str,
    top_k: int = 10,
    model_name: str = DEFAULT_MODEL,
) -> list[SearchHit]:
    """Search the body of full-text papers, returning one hit per document.

    Each passage is scored, and a document takes the score of its best
    passage. Summing or averaging would reward long papers for their length
    rather than their relevance, and a single telling paragraph is exactly
    what this search exists to find. The passage that won is returned with
    the hit, so an answer can quote it.
    """
    init_db()
    index = get_chunk_index(model_name=model_name)
    if index is None:
        logger.warning(
            "No full-text passages stored for model=%s. Run `vitiligo embed full-text` first.",
            model_name,
        )
        return []

    encoder = get_encoder(model_name=model_name)
    scores = index.matrix @ encoder.encode([query])[0]

    best: dict[int, tuple[float, int]] = {}
    for position, doc_id in enumerate(index.doc_ids):
        score = float(scores[position])
        if doc_id not in best or score > best[doc_id][0]:
            best[doc_id] = (score, position)

    # Same reasoning as semantic_search: rank the few documents that could
    # still place, rather than loading one row per paper in the corpus.
    doc_ids = list(best)
    leaders = shortlist(np.array([best[d][0] for d in doc_ids], dtype=np.float32), top_k)
    best = {doc_ids[int(i)]: best[doc_ids[int(i)]] for i in leaders}

    with session_scope() as session:
        documents = {
            d.id: d
            for d in session.exec(
                select(Document).where(Document.id.in_(list(best)))  # type: ignore[union-attr]
            ).all()
        }

        ranked = []
        for doc_id, (raw, position) in best.items():
            document = documents.get(doc_id)
            if document is None:
                continue
            ranked.append((evidence_adjusted_score(raw, document), raw, doc_id, position))
        ranked.sort(key=lambda item: (-item[0], -item[1]))

        hits: list[SearchHit] = []
        for adjusted, _raw, doc_id, position in ranked[:top_k]:
            document = documents[doc_id]
            section, start, end = index.spans[position]
            body = str((document.raw_metadata or {}).get("full_text") or "")
            hits.append(
                SearchHit(
                    document=document,
                    score=adjusted,
                    section=section,
                    snippet=make_snippet(body, start, end) if body else None,
                )
            )
        return hits
