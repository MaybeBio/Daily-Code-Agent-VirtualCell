"""Unit tests for biomedical Okapi BM25 indexing and hybrid RRF retrieval."""

from __future__ import annotations

import pytest
from sqlmodel import Session

from vitiligo.embed import (
    bm25_search,
    clear_embedding_index_cache,
    get_bm25_index,
    hybrid_search,
    reciprocal_rank_fusion,
    semantic_search,
)
from vitiligo.embed.bm25 import build_bm25_index_from_documents, tokenize_biomedical
from vitiligo.embed.encoder import DEFAULT_MODEL, Encoder
from vitiligo.storage import Document, Embedding, SourceKind, get_engine, init_db


def test_tokenize_biomedical_preserves_codes_and_variants() -> None:
    toks = tokenize_biomedical("PF-06651600 achieved F-VASI75 in NCT04052425 (IL-15 / 5-HT1A)")
    assert "pf-06651600" in toks
    assert "pf06651600" in toks
    assert "06651600" in toks
    assert "f-vasi75" in toks
    assert "fvasi75" in toks
    assert "vasi75" in toks
    assert "nct04052425" in toks
    assert "il-15" in toks
    assert "il15" in toks
    assert "5-ht1a" in toks
    assert "the" not in tokenize_biomedical("the and of in")
    assert tokenize_biomedical("") == []


def test_bm25_index_exact_code_and_field_boost() -> None:
    docs = [
        Document(
            id=1,
            source=SourceKind.PUBMED,
            source_id="38000001",
            title="General review of vitiligo repigmentation therapies",
            abstract="Reviews phototherapy and topical therapies for vitiligo.",
        ),
        Document(
            id=2,
            source=SourceKind.PUBMED,
            source_id="38000002",
            title="Phase 2b study of PF-06651600 in active nonsegmental vitiligo",
            abstract="Ritlecitinib (PF-06651600) JAK3/TEC inhibitor trial NCT03715829.",
        ),
        Document(
            id=3,
            source=SourceKind.GEO,
            source_id="GSE311770",
            title="Minimally invasive 1 mm skin biopsies capture regional transcriptomics",
            abstract="RNA sequencing of lesional, perilesional, and unaffected vitiligo skin.",
        ),
    ]
    idx = build_bm25_index_from_documents(docs)

    scores_drug = idx.score_query("PF-06651600")
    assert scores_drug[1] > scores_drug[0] == 0.0
    assert scores_drug[1] > scores_drug[2] == 0.0

    # Hyphenless query still matches hyphenated document token
    scores_no_hyphen = idx.score_query("PF06651600")
    assert scores_no_hyphen[1] > 0.0

    # Exact GEO source_id match ranks #1
    scores_geo = idx.score_query("GSE311770")
    assert scores_geo[2] > scores_geo[0] == 0.0
    assert scores_geo[2] > scores_geo[1] == 0.0

    # Unseen term produces all zeros
    assert float(idx.score_query("zzzzunseenxyz").sum()) == 0.0


def test_reciprocal_rank_fusion_combines_rankings() -> None:
    # Doc 2 appears in both rankings (#2 dense, #1 bm25) -> should beat doc 1 (#1 dense only)
    fused = reciprocal_rank_fusion([([1, 2, 3], 1.0), ([2, 4, 5], 1.0)], rrf_k=60)
    assert fused[0][0] == 2
    assert fused[0][1] == pytest.approx(1.0 / 62.0 + 1.0 / 61.0)
    assert fused[1][0] in {1, 4}
    assert reciprocal_rank_fusion([([1, 2], 0.0)], rrf_k=60) == []


def _seed_hybrid_corpus(test_db_path, *, with_embeddings: bool = True) -> None:
    init_db()
    rows = [
        (
            "pmid_pf",
            "Phase 2b trial of PF-06651600 in vitiligo",
            "Randomized clinical trial of PF-06651600 (ritlecitinib) in patients with active vitiligo.",
            ["Randomized Controlled Trial"],
            ["Humans", "Vitiligo"],
        ),
        (
            "pmid_human_jak",
            "Topical ruxolitinib cream clinical trial in vitiligo",
            "Double-blind vehicle-controlled phase 3 trial NCT04052425 in nonsegmental vitiligo.",
            ["Randomized Controlled Trial", "Clinical Trial"],
            ["Humans", "Vitiligo"],
        ),
        (
            "pmid_mouse",
            "Topical ruxolitinib in a vitiligo mouse model",
            "C57BL/6 mice with depigmentation treated with ruxolitinib in an animal model.",
            [],
            ["Mice", "Animals", "Vitiligo"],
        ),
        (
            "GSE311770",
            "Minimally invasive 1 mm biopsies in human vitiligo",
            "Bulk RNA-seq of 105 punch biopsies capturing PDE4B and regional skin signatures.",
            [],
            ["Humans", "Vitiligo"],
        ),
    ]
    encoder = Encoder()
    vectors = encoder.encode([f"{r[1]} {r[2]}" for r in rows]) if with_embeddings else None

    with Session(get_engine(), expire_on_commit=False) as session:
        for idx, (sid, title, abstract, pub_types, mesh) in enumerate(rows):
            doc = Document(
                source=SourceKind.GEO if sid.startswith("GSE") else SourceKind.PUBMED,
                source_id=sid,
                title=title,
                abstract=abstract,
                publication_types=pub_types,
                mesh_terms=mesh,
            )
            session.add(doc)
            session.flush()
            if vectors is not None:
                session.add(
                    Embedding(
                        document_id=doc.id,  # type: ignore[arg-type]
                        model=DEFAULT_MODEL,
                        scope="title_abstract",
                        dim=encoder.dim,
                        vector=Encoder.vector_to_bytes(vectors[idx]),
                    )
                )
        session.commit()


def test_bm25_and_hybrid_search_exact_ids_and_evidence_damping(test_db_path) -> None:
    _seed_hybrid_corpus(test_db_path, with_embeddings=True)

    # Exact drug code surfaces #1 under both BM25 and hybrid
    bm25_hits = bm25_search("PF-06651600", top_k=3)
    assert bm25_hits and bm25_hits[0].document.source_id == "pmid_pf"

    hyb_hits = hybrid_search("PF-06651600", top_k=3)
    assert hyb_hits and hyb_hits[0].document.source_id == "pmid_pf"

    # Exact GEO accession surfaces #1
    geo_hits = semantic_search("GSE311770", top_k=3, mode="hybrid")
    assert geo_hits and geo_hits[0].document.source_id == "GSE311770"

    # Human clinical trial outranks mouse paper on clinical ruxolitinib query
    clin_hits = semantic_search("topical ruxolitinib vitiligo", top_k=3, mode="hybrid")
    assert clin_hits and clin_hits[0].document.source_id == "pmid_human_jak"

    # Invalid mode raises cleanly
    with pytest.raises(ValueError, match="Unsupported search mode"):
        semantic_search("vitiligo", top_k=3, mode="invalid")  # type: ignore[arg-type]


def test_hybrid_search_falls_back_to_bm25_without_embeddings(test_db_path) -> None:
    _seed_hybrid_corpus(test_db_path, with_embeddings=False)
    # Dense returns empty without embeddings (preserves existing contract)
    assert semantic_search("PF-06651600", top_k=3, mode="dense") == []
    # Hybrid gracefully falls back to BM25
    hits = semantic_search("PF-06651600", top_k=3, mode="hybrid")
    assert hits and hits[0].document.source_id == "pmid_pf"


def test_bm25_cache_clears_with_embedding_cache(test_db_path) -> None:
    _seed_hybrid_corpus(test_db_path, with_embeddings=False)
    idx1 = get_bm25_index()
    assert idx1 is not None and len(idx1.doc_ids) == 4
    clear_embedding_index_cache()
    idx2 = get_bm25_index()
    assert idx2 is not None and idx2 is not idx1


def test_adaptive_bm25_weight_ramps_only_for_rare_identifiers() -> None:
    from vitiligo.embed.search import _adaptive_bm25_weight

    idf = {"vitiligo": 1.2, "ruxolitinib": 4.1, "pf-06651600": 7.4, "gse311770": 9.2}
    assert _adaptive_bm25_weight("ruxolitinib vitiligo", idf) == pytest.approx(1.0)
    assert _adaptive_bm25_weight("PF-06651600 vitiligo", idf) == pytest.approx(2.4)
    assert _adaptive_bm25_weight("GSE311770", idf) == pytest.approx(4.2)
