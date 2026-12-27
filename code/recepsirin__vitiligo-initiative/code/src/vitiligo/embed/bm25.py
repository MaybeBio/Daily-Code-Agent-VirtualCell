"""In-process Okapi BM25 lexical index for exact biomedical identifier and keyword search.

Complements dense neural embeddings (BGE) via Reciprocal Rank Fusion (RRF),
preserving exact matches on drug codes (e.g., ``PF-06651600``, ``AMG 714``),
gene symbols (``PDE4B``, ``CD122``, ``CXCR6``), trial IDs (``NCT04052425``),
and GEO accessions (``GSE311770``) without mutating the SQLite schema.

The index is cached in-process keyed by ``(db_path, db_mtime_ns)`` and cleared
automatically alongside the embedding cache.
"""

from __future__ import annotations

import math
import re
import threading
from collections import Counter
from dataclasses import dataclass

import numpy as np
from sqlmodel import select

from vitiligo.config import get_settings
from vitiligo.logging import get_logger
from vitiligo.storage import Document, init_db, session_scope

logger = get_logger(__name__)

# Matches alphanumeric tokens and hyphenated biomedical codes/terms (e.g. pf-06651600,
# f-vasi75, nb-uvb, il-15, 5-ht1a, nct04052425).
_TOKEN_RE = re.compile(r"[a-z0-9]+(?:-[a-z0-9]+)*")

_STOPWORDS: frozenset[str] = frozenset(
    {
        "a",
        "an",
        "and",
        "are",
        "as",
        "at",
        "be",
        "by",
        "for",
        "from",
        "in",
        "is",
        "it",
        "of",
        "on",
        "or",
        "that",
        "the",
        "this",
        "to",
        "was",
        "were",
        "with",
    }
)


def tokenize_biomedical(text: str) -> list[str]:
    """Tokenize biomedical text while preserving exact codes and hyphenated variants.

    For a hyphenated token such as ``PF-06651600`` or ``IL-15`` or ``F-VASI75``,
    emits:
    - the exact lowercased hyphenated form (``pf-06651600``),
    - the hyphen-stripped concatenated form (``pf06651600``), and
    - each component sub-token of length >= 2 (``pf``, ``06651600``).

    This lets queries match regardless of hyphenation while keeping exact
    alphanumeric identifiers distinct.
    """
    if not text:
        return []
    tokens: list[str] = []
    for raw in _TOKEN_RE.findall(text.lower()):
        if "-" in raw:
            tokens.append(raw)
            joined = raw.replace("-", "")
            if len(joined) >= 2 and joined != raw:
                tokens.append(joined)
            for part in raw.split("-"):
                if len(part) >= 2 and part not in _STOPWORDS:
                    tokens.append(part)
        elif len(raw) >= 2 and raw not in _STOPWORDS:
            tokens.append(raw)
    return tokens


@dataclass(frozen=True)
class BM25Index:
    """In-memory Okapi BM25 inverted index over local ``Document`` rows."""

    db_path: str
    db_mtime_ns: int
    doc_ids: list[int]
    doc_lengths: np.ndarray
    avgdl: float
    idf: dict[str, float]
    postings: dict[str, tuple[np.ndarray, np.ndarray]]
    k1: float = 1.5
    b: float = 0.75

    def score_query(self, query: str) -> np.ndarray:
        """Return Okapi BM25 scores for every indexed document (shape ``(n_docs,)``)."""
        n_docs = len(self.doc_ids)
        scores = np.zeros(n_docs, dtype=np.float32)
        if n_docs == 0 or self.avgdl <= 0.0:
            return scores

        q_tokens = tokenize_biomedical(query)
        if not q_tokens:
            return scores

        # Use unique query tokens so hyphen expansion does not over-weight one term,
        # while still rewarding distinct matched forms across the query.
        unique_terms = list(dict.fromkeys(q_tokens))
        k1 = self.k1
        b = self.b
        avgdl = self.avgdl
        dl = self.doc_lengths

        for term in unique_terms:
            posting = self.postings.get(term)
            if posting is None:
                continue
            idf_val = self.idf[term]
            doc_idx, tf = posting
            denom = tf + k1 * (1.0 - b + b * (dl[doc_idx] / avgdl))
            scores[doc_idx] += np.float32(idf_val) * (tf * np.float32(k1 + 1.0)) / denom

        return scores


_bm25_cache: BM25Index | None = None
_bm25_lock = threading.Lock()


def _db_fingerprint() -> tuple[str, int]:
    path = get_settings().resolved_db_path
    if not path.is_file():
        return str(path), 0
    return str(path), path.stat().st_mtime_ns


def _document_term_counts(doc: Document) -> Counter[str]:
    """Compute field-weighted term counts (source_id 3x, title 2x, body/meta 1x)."""
    counts: Counter[str] = Counter()

    if doc.source_id:
        for tok in tokenize_biomedical(doc.source_id):
            counts[tok] += 3

    if doc.title:
        for tok in tokenize_biomedical(doc.title):
            counts[tok] += 2

    if doc.abstract:
        counts.update(tokenize_biomedical(doc.abstract))

    if doc.keywords:
        counts.update(tokenize_biomedical(" ".join(doc.keywords)))

    if doc.mesh_terms:
        counts.update(tokenize_biomedical(" ".join(doc.mesh_terms)))

    return counts


def build_bm25_index_from_documents(
    docs: list[Document],
    *,
    db_path: str = "",
    db_mtime_ns: int = 0,
    k1: float = 1.5,
    b: float = 0.75,
) -> BM25Index:
    """Build an in-memory BM25Index from a list of Document instances."""
    n_docs = len(docs)
    if n_docs == 0:
        return BM25Index(
            db_path=db_path,
            db_mtime_ns=db_mtime_ns,
            doc_ids=[],
            doc_lengths=np.empty(0, dtype=np.float32),
            avgdl=0.0,
            idf={},
            postings={},
            k1=k1,
            b=b,
        )

    doc_ids: list[int] = []
    doc_lengths = np.zeros(n_docs, dtype=np.float32)
    raw_postings_idx: dict[str, list[int]] = {}
    raw_postings_tf: dict[str, list[float]] = {}

    for doc in docs:
        if doc.id is None:
            continue
        doc_ids.append(doc.id)
        tf_map = _document_term_counts(doc)
        doc_lengths[len(doc_ids) - 1] = float(sum(tf_map.values()))
        actual_pos = len(doc_ids) - 1
        for term, tf in tf_map.items():
            if term not in raw_postings_idx:
                raw_postings_idx[term] = [actual_pos]
                raw_postings_tf[term] = [float(tf)]
            else:
                raw_postings_idx[term].append(actual_pos)
                raw_postings_tf[term].append(float(tf))

    actual_n = len(doc_ids)
    doc_lengths = doc_lengths[:actual_n]
    avgdl = float(np.mean(doc_lengths)) if actual_n > 0 else 0.0

    idf: dict[str, float] = {}
    postings: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for term, idx_list in raw_postings_idx.items():
        df = len(idx_list)
        idf[term] = math.log(1.0 + (actual_n - df + 0.5) / (df + 0.5))
        postings[term] = (
            np.asarray(idx_list, dtype=np.int32),
            np.asarray(raw_postings_tf[term], dtype=np.float32),
        )

    return BM25Index(
        db_path=db_path,
        db_mtime_ns=db_mtime_ns,
        doc_ids=doc_ids,
        doc_lengths=doc_lengths,
        avgdl=avgdl,
        idf=idf,
        postings=postings,
        k1=k1,
        b=b,
    )


def _load_bm25_index(*, db_path: str, db_mtime_ns: int) -> BM25Index | None:
    """Load every document from SQLite and build a BM25 inverted index."""
    init_db()
    with session_scope() as session:
        docs = list(session.exec(select(Document)).all())
    if not docs:
        return None
    return build_bm25_index_from_documents(docs, db_path=db_path, db_mtime_ns=db_mtime_ns)


def get_bm25_index() -> BM25Index | None:
    """Return a cached BM25Index, reloading automatically when vitiligo.db changes."""
    db_path, db_mtime_ns = _db_fingerprint()
    global _bm25_cache
    with _bm25_lock:
        if (
            _bm25_cache is not None
            and _bm25_cache.db_path == db_path
            and _bm25_cache.db_mtime_ns == db_mtime_ns
        ):
            return _bm25_cache
        index = _load_bm25_index(db_path=db_path, db_mtime_ns=db_mtime_ns)
        _bm25_cache = index
        if index is not None:
            logger.debug(
                "BM25 index loaded: %d documents, %d unique terms",
                len(index.doc_ids),
                len(index.postings),
            )
        return index


def clear_bm25_index_cache() -> None:
    """Drop the in-process BM25 index (tests, DB path changes)."""
    global _bm25_cache
    with _bm25_lock:
        _bm25_cache = None
