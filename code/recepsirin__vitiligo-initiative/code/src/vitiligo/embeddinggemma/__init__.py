"""Pre-registered EmbeddingGemma for Biomedicine & EmbeddingGemma 2 vitiligo audit (Seal #28).

License notice: ``google/embeddinggemma-biomed`` is governed by Google's Health AI Developer
Foundations (HAI-DEF) Terms of Use, whereas ``google/embeddinggemma-2`` is Apache-2.0.
All ``docs/embeddinggemma/`` benchmark outputs carry explicit HAI-DEF attribution and are
segregated from the Apache-2.0 Zenodo archival snapshot.
"""

from vitiligo.embeddinggemma.encoder import (
    BASE_MODEL_ID,
    BIOMED_MODEL_ID,
    EmbeddingGemma2Encoder,
    format_document_text,
    format_query_text,
    load_canonical_genes,
    serialize_single_cell_profile,
    truncate_and_renormalize,
)

__all__ = [
    "BASE_MODEL_ID",
    "BIOMED_MODEL_ID",
    "EmbeddingGemma2Encoder",
    "format_document_text",
    "format_query_text",
    "load_canonical_genes",
    "serialize_single_cell_profile",
    "truncate_and_renormalize",
]
