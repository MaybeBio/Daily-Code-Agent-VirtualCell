"""Embedding generation and semantic search over the document store."""

from vitiligo.embed.bm25 import BM25Index, clear_bm25_index_cache, get_bm25_index
from vitiligo.embed.cache import clear_embedding_index_cache, warm_embedding_index
from vitiligo.embed.encoder import DEFAULT_MODEL, Encoder, get_encoder
from vitiligo.embed.pipeline import EmbeddingStats, embed_documents
from vitiligo.embed.search import (
    SearchHit,
    SearchMode,
    bm25_search,
    hybrid_search,
    reciprocal_rank_fusion,
    semantic_search,
)

__all__ = [
    "DEFAULT_MODEL",
    "BM25Index",
    "EmbeddingStats",
    "Encoder",
    "SearchHit",
    "SearchMode",
    "bm25_search",
    "clear_bm25_index_cache",
    "clear_embedding_index_cache",
    "embed_documents",
    "get_bm25_index",
    "get_encoder",
    "hybrid_search",
    "reciprocal_rank_fusion",
    "semantic_search",
    "warm_embedding_index",
]
