"""Benchmark dense (BGE) vs lexical (BM25) vs hybrid RRF retrieval on the local corpus.

Evaluates three complementary suites against data/vitiligo.db:
1. Exact Biomedical Identifier Suite (20 real corpus queries: drug codes, rare gene
   symbols, ClinicalTrials.gov NCT IDs, and GEO dataset accessions): Hit@1, Hit@5,
   Recall@5, Recall@10, MRR@10.
2. Conceptual & Clinical Suite (all 20 queries from docs/eval-queries.json):
   evidence-level distribution (human/clinical vs mouse/in-vitro), dense-hybrid
   top-5 overlap, and latency.
3. Negative Mouse-Decoy Guard (regression_expectations.json mouse decoy 42100987):
   verifies zero mouse-decoy leakage into top-3 under dense, bm25, and hybrid.

Usage:
    python scripts/review/benchmark_hybrid_retrieval.py
"""

from __future__ import annotations

import json
import sqlite3
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from vitiligo.embed import SearchMode, get_bm25_index, semantic_search
from vitiligo.embed.cache import get_embedding_index
from vitiligo.evidence import EvidenceLevel, classify_document

OUT_JSON = Path("docs/hybrid-retrieval-benchmark.json")
EVAL_QUERIES_PATH = Path("docs/eval-queries.json")
MANIFEST_PATH = Path("tests/fixtures/regression_expectations.json")

# 20 exact-identifier queries covering drug codes, rare gene targets, NCT IDs, and GEO series
EXACT_IDENTIFIER_QUERIES: tuple[tuple[str, str, str], ...] = (
    # (category, query, exact_substring_ground_truth)
    ("drug_code", "PF-06651600", "pf-06651600"),
    ("drug_code", "AMG 714 vitiligo", "amg 714"),
    ("gene_symbol", "PDE4B vitiligo", "pde4b"),
    ("gene_symbol", "CD122 vitiligo IL-15", "cd122"),
    ("gene_symbol", "CXCR6 resident memory vitiligo", "cxcr6"),
    ("gene_symbol", "EDNRB melanocyte vitiligo", "ednrb"),
    ("gene_symbol", "CTNNB1 hair follicle vitiligo", "ctnnb1"),
    ("gene_symbol", "HTR1A melanocyte stem cells", "htr1a"),
    ("gene_symbol", "CD103 vitiligo resident memory", "cd103"),
    ("gene_symbol", "XBP1 vitiligo oxidative stress", "xbp1"),
    ("gene_symbol", "NLRP1 inflammasome vitiligo", "nlrp1"),
    ("trial_id", "NCT04052425", "nct04052425"),
    ("trial_id", "NCT04057573", "nct04057573"),
    ("trial_id", "NCT03715829", "nct03715829"),
    ("trial_id", "NCT04818346", "nct04818346"),
    ("trial_id", "NCT04530344", "nct04530344"),
    ("geo_accession", "GSE311770", "gse311770"),
    ("geo_accession", "GSE203262", "gse203262"),
    ("geo_accession", "GSE150954", "gse150954"),
    ("geo_accession", "GSE256271", "gse256271"),
)


def _relevant_doc_ids(conn: sqlite3.Connection, needle: str) -> set[int]:
    rows = conn.execute(
        """
        SELECT id FROM documents
        WHERE lower(coalesce(source_id, '') || ' ' || coalesce(title, '') || ' ' || coalesce(abstract, ''))
              LIKE ?
        """,
        (f"%{needle.lower()}%",),
    ).fetchall()
    return {int(r[0]) for r in rows}


def main() -> None:
    # Warm both indexes so query latency excludes cold load
    t0 = time.perf_counter()
    emb_idx = get_embedding_index()
    t_emb_load = time.perf_counter() - t0

    t1 = time.perf_counter()
    bm25_idx = get_bm25_index()
    t_bm25_load = time.perf_counter() - t1

    assert emb_idx is not None and bm25_idx is not None
    print(
        f"Loaded indexes: dense={len(emb_idx.doc_ids)} vecs ({t_emb_load:.2f}s), "
        f"bm25={len(bm25_idx.doc_ids)} docs / {len(bm25_idx.postings)} terms ({t_bm25_load:.2f}s)"
    )

    conn = sqlite3.connect("data/vitiligo.db")
    modes: tuple[SearchMode, ...] = ("dense", "bm25", "hybrid")

    # 1. Exact biomedical identifier benchmark
    exact_summary: dict[str, Any] = {}
    exact_per_query: list[dict[str, Any]] = []
    ground_truth: dict[str, set[int]] = {
        q: _relevant_doc_ids(conn, needle) for _cat, q, needle in EXACT_IDENTIFIER_QUERIES
    }

    for mode in modes:
        hit1_list: list[float] = []
        hit5_list: list[float] = []
        rec5_list: list[float] = []
        rec10_list: list[float] = []
        mrr10_list: list[float] = []
        lat_ms: list[float] = []

        for idx_q, (cat, query, needle) in enumerate(EXACT_IDENTIFIER_QUERIES):
            rel = ground_truth[query]
            ts = time.perf_counter()
            hits = semantic_search(query=query, top_k=10, mode=mode)
            lat_ms.append((time.perf_counter() - ts) * 1000.0)

            hit_ids = [h.document.id for h in hits if h.document.id is not None]
            h1 = 1.0 if (hit_ids and hit_ids[0] in rel) else 0.0
            top5_rel = sum(1 for d in hit_ids[:5] if d in rel)
            top10_rel = sum(1 for d in hit_ids[:10] if d in rel)
            h5 = 1.0 if top5_rel > 0 else 0.0
            rec5 = top5_rel / min(5, len(rel))
            rec10 = top10_rel / min(10, len(rel))
            rr = 0.0
            for rank, d in enumerate(hit_ids[:10], start=1):
                if d in rel:
                    rr = 1.0 / rank
                    break

            hit1_list.append(h1)
            hit5_list.append(h5)
            rec5_list.append(rec5)
            rec10_list.append(rec10)
            mrr10_list.append(rr)

            if len(exact_per_query) <= idx_q:
                exact_per_query.append(
                    {
                        "category": cat,
                        "query": query,
                        "needle": needle,
                        "n_relevant_in_corpus": len(rel),
                        "modes": {},
                    }
                )
            exact_per_query[idx_q]["modes"][mode] = {
                "hit_at_1": bool(h1),
                "hit_at_5": bool(h5),
                "recall_at_5": round(rec5, 4),
                "recall_at_10": round(rec10, 4),
                "mrr_at_10": round(rr, 4),
                "top1_source_id": hits[0].document.source_id if hits else None,
            }

        n = len(EXACT_IDENTIFIER_QUERIES)
        exact_summary[mode] = {
            "n_queries": n,
            "hit_at_1": round(sum(hit1_list) / n, 4),
            "hit_at_5": round(sum(hit5_list) / n, 4),
            "recall_at_5": round(sum(rec5_list) / n, 4),
            "recall_at_10": round(sum(rec10_list) / n, 4),
            "mrr_at_10": round(sum(mrr10_list) / n, 4),
            "mean_latency_ms": round(sum(lat_ms) / n, 2),
        }

    # 2. Conceptual & clinical suite (docs/eval-queries.json)
    eval_spec = json.loads(EVAL_QUERIES_PATH.read_text())
    eval_top_k = int(eval_spec.get("top_k", 5))
    eval_summary: dict[str, Any] = {}
    eval_hits_by_mode: dict[str, list[list[str]]] = {m: [] for m in modes}

    for mode in modes:
        mouse_hits = 0
        invitro_hits = 0
        total_hits = 0
        lat_ms = []
        for item in eval_spec["queries"]:
            ts = time.perf_counter()
            hits = semantic_search(query=item["query"], top_k=eval_top_k, mode=mode)
            lat_ms.append((time.perf_counter() - ts) * 1000.0)
            eval_hits_by_mode[mode].append([h.document.source_id for h in hits])
            for h in hits:
                total_hits += 1
                lvl = classify_document(h.document)
                if lvl == EvidenceLevel.MOUSE:
                    mouse_hits += 1
                elif lvl == EvidenceLevel.IN_VITRO:
                    invitro_hits += 1
        eval_summary[mode] = {
            "n_queries": len(eval_spec["queries"]),
            "top_k": eval_top_k,
            "total_hits": total_hits,
            "mouse_hits_in_top_k": mouse_hits,
            "in_vitro_hits_in_top_k": invitro_hits,
            "human_or_clinical_share": round(
                (total_hits - mouse_hits - invitro_hits) / max(total_hits, 1), 4
            ),
            "mean_latency_ms": round(sum(lat_ms) / len(lat_ms), 2),
        }

    # Mean Jaccard overlap between dense and hybrid on conceptual queries
    overlaps = []
    for d_ids, h_ids in zip(eval_hits_by_mode["dense"], eval_hits_by_mode["hybrid"], strict=True):
        sd, sh = set(d_ids), set(h_ids)
        overlaps.append(len(sd & sh) / max(len(sd | sh), 1))
    eval_summary["dense_vs_hybrid_mean_jaccard_at_5"] = round(sum(overlaps) / len(overlaps), 4)

    # 3. Negative mouse-decoy check on full corpus
    manifest = json.loads(MANIFEST_PATH.read_text())
    decoy_cases = [
        c
        for c in manifest.get("retrieval_negative", [])
        if c.get("must_not_include_source_ids") and "42100987" in c["must_not_include_source_ids"]
    ]
    decoy_guard: dict[str, Any] = {}
    for mode in modes:
        leaked = []
        for c in decoy_cases:
            top_n = int(c.get("top_n", 3))
            hits = semantic_search(query=c["query"], top_k=max(int(c["top_k"]), top_n), mode=mode)
            found = set(c["must_not_include_source_ids"]) & {
                h.document.source_id for h in hits[:top_n]
            }
            if found:
                leaked.append({"case": c["id"], "found": sorted(found)})
        decoy_guard[mode] = {
            "cases_checked": len(decoy_cases),
            "leaks": len(leaked),
            "passed": len(leaked) == 0,
        }

    payload = {
        "generated_at": datetime.now(UTC).isoformat(),
        "corpus": {
            "n_documents_bm25": len(bm25_idx.doc_ids),
            "n_unique_bm25_terms": len(bm25_idx.postings),
            "n_embeddings_dense": len(emb_idx.doc_ids),
            "dense_index_load_s": round(t_emb_load, 3),
            "bm25_index_build_s": round(t_bm25_load, 3),
        },
        "exact_identifier_benchmark": {
            "summary": exact_summary,
            "per_query": exact_per_query,
        },
        "eval_queries_benchmark": eval_summary,
        "mouse_decoy_guard": decoy_guard,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print("\n=== Suite 1: Exact Biomedical Identifier Benchmark (20 queries) ===")
    for mode in modes:
        s = exact_summary[mode]
        print(
            f"  {mode:7s} | Hit@1={s['hit_at_1'] * 100:5.1f}% | Hit@5={s['hit_at_5'] * 100:5.1f}% "
            f"| Rec@5={s['recall_at_5'] * 100:5.1f}% | Rec@10={s['recall_at_10'] * 100:5.1f}% "
            f"| MRR@10={s['mrr_at_10']:.4f} | {s['mean_latency_ms']:.1f} ms/q"
        )

    print("\n=== Suite 2: Conceptual & Clinical Queries (docs/eval-queries.json, 20 queries) ===")
    for mode in modes:
        s = eval_summary[mode]
        print(
            f"  {mode:7s} | human/clin={s['human_or_clinical_share'] * 100:5.1f}% "
            f"(mouse={s['mouse_hits_in_top_k']}, in_vitro={s['in_vitro_hits_in_top_k']}) "
            f"| {s['mean_latency_ms']:.1f} ms/q"
        )
    print(
        f"  Dense vs Hybrid top-5 Jaccard overlap: {eval_summary['dense_vs_hybrid_mean_jaccard_at_5']:.3f}"
    )

    print("\n=== Suite 3: Mouse Decoy Guard (42100987) ===")
    for mode in modes:
        print(f"  {mode:7s} -> {decoy_guard[mode]}")

    print(f"\nWrote benchmark report to {OUT_JSON}")


if __name__ == "__main__":
    main()
