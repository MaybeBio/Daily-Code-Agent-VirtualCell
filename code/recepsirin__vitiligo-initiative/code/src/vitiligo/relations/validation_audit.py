"""Structural audit, blinded 400-relation validation pack, and dual-annotator IAA scorer.

Audits the ``biored-biomedbert-silver-gold`` relation extractor
(``vitiligo-initiative/vitiligo-relation-extractor``) across all extracted edges in
``data/vitiligo.db`` along two strictly separated tracks:

1. **Automated structural & cross-database audit (full corpus):** Evaluates all
   ``biored-biomedbert-silver-gold`` edges and quoted snippets for independent
   corroboration against curated pharmacology/clinical/pathway databases and
   ``PubTator 3.0``, polarity conflicts (``TREATS`` vs. ``CAUSES``, ``INHIBITS`` vs.
   ``ACTIVATES``), document-section provenance skew, confidence-score calibration
   against independent corroboration, and deterministic snippet linguistic flags
   (entity grounding, negation cues, hedging/speculation cues, co-administration).
   All automated metrics are labeled strictly as structural/corroboration signals,
   never as human ground-truth precision.

2. **Blinded dual-annotator validation pack & scoring harness (``N = 400``):**
   Deterministically samples ``400`` unique extracted edges stratified across all 6
   predicates (100% census of rare ``TARGETS``, 70-71 each of the 5 major predicates),
   confidence tiers, and document sections, writing a strictly blinded CSV sheet for
   independent Annotator A & Annotator B review plus a deterministic scorer computing
   exact Wilson 95% CIs, unweighted/weighted/binary Cohen's kappa, section-stratified
   precision, confidence calibration, and error-taxonomy breakdown.
"""

from __future__ import annotations

import csv
import json
import math
import random
import re
import sqlite3
from collections import Counter, defaultdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

DEFAULT_DB_PATH = Path("data/vitiligo.db")
EXTRACTOR_SOURCE_TYPE = "biored-biomedbert-silver-gold"

CURATED_SOURCE_TAGS = frozenset(
    {
        "chembl",
        "drugcentral",
        "trial",
        "posted_result",
        "curated_result",
        "wikipathways",
        "go",
        "gwas",
        "expression",
        "geo",
        "opentargets",
        "ctgov",
        "euctr",
        "ictrp",
        "isrctn",
    }
)

PRIMARY_SECTIONS = frozenset({"RESULTS", "ABSTRACT", "CASE", "REGISTRY", "abstract", "title"})
OPPOSITE_PREDICATE: dict[str, str] = {
    "TREATS": "CAUSES",
    "CAUSES": "TREATS",
    "INHIBITS": "ACTIVATES",
    "ACTIVATES": "INHIBITS",
}

VALID_LABELS = (
    "CORRECT",
    "NEGATED_OR_HEDGED",
    "DIRECTION_OR_POLARITY_ERROR",
    "FALSE_POSITIVE_UNRELATED",
)
VALID_ERROR_CODES = (
    "NONE",
    "NEGATION",
    "SPECULATION",
    "CO_ADMINISTRATION",
    "WRONG_DIRECTION",
    "ENTITY_MISMATCH",
    "TABLE_OR_NOISE",
)

# Deterministic quota per predicate summing to exactly 400 unique edges
STRATIFIED_QUOTAS: dict[str, int] = {
    "TARGETS": 49,  # 100% census of all 49 TARGETS edges
    "TREATS": 71,
    "INHIBITS": 70,
    "CAUSES": 70,
    "ACTIVATES": 70,
    "ASSOCIATED_WITH": 70,
}

_NEGATION_RE = re.compile(
    r"\b("
    r"no\s+(?:significant|statistically\s+significant|clear|obvious|direct|evidence\s+of|"
    r"association|correlation|effect|difference|improvement|benefit|efficacy)|"
    r"not\s+(?:associated|correlated|effective|efficacious|significantly|linked|induced|inhibited)|"
    r"did\s+not|does\s+not|do\s+not|failed\s+to|lack\s+of|without\s+(?:any|significant|improving)|"
    r"neither\b.{0,40}\bnor\b|ineffective|unresponsive"
    r")\b",
    re.IGNORECASE,
)
_HEDGING_RE = re.compile(
    r"\b(may|might|could|potential(?:ly)?|hypothesi[sz](?:e|ed|ing)?|"
    r"whether|suggest(?:s|ed|ing)?|possibly|putative|speculat(?:e|ed|ive))\b",
    re.IGNORECASE,
)
_COADMIN_RE = re.compile(
    r"\b(combined\s+with|in\s+combination\s+with|combination\s+therapy|"
    r"plus|alongside|adjunct(?:ive)?|co-?administ(?:ered|ration)|concomitant(?:ly)?)\b",
    re.IGNORECASE,
)


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Compute exact two-sided Wilson score 95% confidence interval for proportion k / n."""
    if n <= 0:
        return (0.0, 0.0)
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)) / denom
    return (round(max(0.0, center - half), 4), round(min(1.0, center + half), 4))


def cohens_kappa(
    labels_a: list[str],
    labels_b: list[str],
    categories: tuple[str, ...] | list[str] | None = None,
    *,
    linear_weights: bool = False,
) -> dict[str, Any]:
    """Compute unweighted or linear-weighted Cohen's kappa and observed agreement."""
    if len(labels_a) != len(labels_b):
        raise ValueError("Annotator label sequences must have identical length")
    n = len(labels_a)
    if n == 0:
        return {
            "n": 0,
            "observed_agreement": 0.0,
            "expected_agreement": 0.0,
            "kappa": 0.0,
        }
    cats = list(categories) if categories is not None else sorted(set(labels_a) | set(labels_b))
    idx = {c: i for i, c in enumerate(cats)}
    k = len(cats)
    mat = [[0] * k for _ in range(k)]
    for a, b in zip(labels_a, labels_b, strict=True):
        if a not in idx or b not in idx:
            raise ValueError(f"Unknown category in ({a!r}, {b!r}); valid={cats}")
        mat[idx[a]][idx[b]] += 1

    row_sums = [sum(mat[i]) for i in range(k)]
    col_sums = [sum(mat[i][j] for i in range(k)) for j in range(k)]

    if not linear_weights or k <= 1:
        p_o = sum(mat[i][i] for i in range(k)) / n
        p_e = sum((row_sums[i] / n) * (col_sums[i] / n) for i in range(k))
    else:
        p_o = 0.0
        p_e = 0.0
        for i in range(k):
            for j in range(k):
                w = 1.0 - abs(i - j) / (k - 1)
                p_o += w * (mat[i][j] / n)
                p_e += w * (row_sums[i] / n) * (col_sums[j] / n)

    if abs(1.0 - p_e) < 1e-12:
        kappa = 1.0 if abs(1.0 - p_o) < 1e-12 else 0.0
    else:
        kappa = (p_o - p_e) / (1.0 - p_e)

    return {
        "n": n,
        "observed_agreement": round(p_o, 4),
        "expected_agreement": round(p_e, 4),
        "kappa": round(kappa, 4),
        "categories": cats,
        "confusion_matrix": mat,
    }


def analyze_snippet_flags(
    snippet: str,
    subject_terms: list[str],
    object_terms: list[str],
) -> dict[str, bool]:
    """Compute deterministic linguistic & entity-grounding flags on one quoted snippet."""
    low = snippet.lower()
    sub_found = any(t and len(t) >= 2 and t.lower() in low for t in subject_terms)
    obj_found = any(t and len(t) >= 2 and t.lower() in low for t in object_terms)
    return {
        "subject_in_snippet": sub_found,
        "object_in_snippet": obj_found,
        "both_entities_in_snippet": sub_found and obj_found,
        "negation_cue": bool(_NEGATION_RE.search(snippet)),
        "hedging_cue": bool(_HEDGING_RE.search(snippet)),
        "coadmin_cue": bool(_COADMIN_RE.search(snippet)),
    }


def _score_bin(score: float) -> str:
    if score >= 0.99:
        return "[0.99, 1.00]"
    if score >= 0.95:
        return "[0.95, 0.99)"
    if score >= 0.90:
        return "[0.90, 0.95)"
    return "[0.80, 0.90)"


def _confidence_tier(score: float) -> str:
    if score >= 0.98:
        return "high"
    if score >= 0.92:
        return "mid"
    return "low"


def _section_tier(section: str) -> str:
    return "primary" if section in PRIMARY_SECTIONS else "secondary"


def _load_extractor_records(
    db_path: Path = DEFAULT_DB_PATH,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Load all ``biored-biomedbert-silver-gold`` edges with cross-DB corroboration metadata."""
    con = sqlite3.connect(db_path)
    cur = con.cursor()
    ent_aliases: dict[int, list[str]] = {}
    for eid, name, aliases_raw in cur.execute(
        "SELECT id, name, aliases FROM graph_entities"
    ).fetchall():
        terms = [str(name)]
        if aliases_raw:
            try:
                parsed = json.loads(aliases_raw)
                if isinstance(parsed, list):
                    terms.extend(str(a) for a in parsed if a)
            except Exception:
                pass
        ent_aliases[int(eid)] = terms

    rows = cur.execute(
        """
        SELECT e.id, s.id, s.kind, s.name, e.predicate, o.id, o.kind, o.name, e.confidence, e.evidence
        FROM graph_edges e
        JOIN graph_entities s ON s.id = e.subject_id
        JOIN graph_entities o ON o.id = e.object_id
        ORDER BY e.id
        """
    ).fetchall()
    con.close()

    curated_triples: set[tuple[str, str, str]] = set()
    all_edge_count = len(rows)

    parsed_rows: list[tuple[Any, ...]] = []
    for row in rows:
        eid, sid_e, sk, sn, pred, oid_e, ok, on, conf, ev_raw = row
        ev = json.loads(ev_raw) if ev_raw else []
        sts = {str(x.get("source_type", "")).lower() for x in ev}
        prefs = {str(x.get("source_id", "")).split(":")[0].lower() for x in ev}
        tags = sts | prefs
        if tags & CURATED_SOURCE_TAGS:
            curated_triples.add((str(sn).lower(), str(pred), str(on).lower()))
        ext_items = [x for x in ev if x.get("source_type") == EXTRACTOR_SOURCE_TYPE]
        if ext_items:
            parsed_rows.append(
                (
                    int(eid),
                    int(sid_e),
                    str(sk),
                    str(sn),
                    str(pred),
                    int(oid_e),
                    str(ok),
                    str(on),
                    float(conf or 0.0),
                    ext_items,
                    tags,
                )
            )

    records: list[dict[str, Any]] = []
    for eid, sid_e, sk, sn, pred, oid_e, ok, on, conf, ext_items, tags in parsed_rows:
        cur_tags = sorted(tags & CURATED_SOURCE_TAGS)
        has_cur = bool(cur_tags)
        has_pt3 = "pubtator3" in tags
        opp = OPPOSITE_PREDICATE.get(pred)
        has_conflict = bool(opp and (sn.lower(), opp, on.lower()) in curated_triples)
        vit_anchored = ("vitiligo" in sn.lower()) or ("vitiligo" in on.lower())

        sub_terms = ent_aliases.get(sid_e, [sn])
        obj_terms = ent_aliases.get(oid_e, [on])

        enriched_items: list[dict[str, Any]] = []
        for item in ext_items:
            snippet = str(item.get("snippet", "") or "").strip()
            section = str(item.get("section", "") or "UNKNOWN").strip()
            score = float(item.get("score") if item.get("score") is not None else conf)
            flags = (
                analyze_snippet_flags(snippet, sub_terms, obj_terms)
                if snippet
                else {
                    "subject_in_snippet": False,
                    "object_in_snippet": False,
                    "both_entities_in_snippet": False,
                    "negation_cue": False,
                    "hedging_cue": False,
                    "coadmin_cue": False,
                }
            )
            enriched_items.append(
                {
                    "source_id": str(item.get("source_id", "")),
                    "section": section,
                    "section_tier": _section_tier(section),
                    "score": round(score, 4),
                    "score_bin": _score_bin(score),
                    "confidence_tier": _confidence_tier(score),
                    "raw_biored_relation": str(item.get("relation", "")),
                    "snippet": snippet,
                    "flags": flags,
                }
            )

        records.append(
            {
                "edge_id": eid,
                "subject_kind": sk,
                "subject_name": sn,
                "predicate": pred,
                "object_kind": ok,
                "object_name": on,
                "edge_confidence": round(conf, 4),
                "max_extractor_score": max(x["score"] for x in enriched_items),
                "vitiligo_anchored": vit_anchored,
                "corroborated_curated": has_cur,
                "corroboration_curated_sources": cur_tags,
                "corroborated_pubtator3": has_pt3,
                "corroborated_any_independent": has_cur or has_pt3,
                "curated_polarity_conflict": has_conflict,
                "items": enriched_items,
            }
        )

    meta = {
        "total_kg_edges": all_edge_count,
        "extractor_source_type": EXTRACTOR_SOURCE_TYPE,
        "extractor_edges": len(records),
        "extractor_snippets": sum(len(r["items"]) for r in records),
    }
    return records, meta


def run_structural_extractor_audit(
    db_path: Path = DEFAULT_DB_PATH,
    *,
    sample_seed: int = 2026,
    quotas: dict[str, int] | None = None,
) -> tuple[dict[str, Any], list[dict[str, Any]], dict[str, Any]]:
    """Run the full structural audit and construct the blinded 400-relation validation pack.

    Returns ``(audit_report_json, blind_sheet_rows, validation_key_json)``.
    """
    records, meta = _load_extractor_records(db_path)

    # 1. Per-predicate summary
    by_pred_edges: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in records:
        by_pred_edges[r["predicate"]].append(r)

    predicate_summary: dict[str, dict[str, Any]] = {}
    polarity_conflicts: list[dict[str, Any]] = []
    for pred, recs in sorted(by_pred_edges.items(), key=lambda x: -len(x[1])):
        n_e = len(recs)
        all_items = [it for r in recs for it in r["items"]]
        n_i = len(all_items)
        n_cur = sum(1 for r in recs if r["corroborated_curated"])
        n_pt3 = sum(1 for r in recs if r["corroborated_pubtator3"])
        n_any = sum(1 for r in recs if r["corroborated_any_independent"])
        n_vit = sum(1 for r in recs if r["vitiligo_anchored"])
        n_conf = sum(1 for r in recs if r["curated_polarity_conflict"])
        for r in recs:
            if r["curated_polarity_conflict"]:
                polarity_conflicts.append(
                    {
                        "edge_id": r["edge_id"],
                        "subject": r["subject_name"],
                        "extracted_predicate": r["predicate"],
                        "curated_opposite": OPPOSITE_PREDICATE[r["predicate"]],
                        "object": r["object_name"],
                        "max_score": r["max_extractor_score"],
                        "sample_source_id": r["items"][0]["source_id"],
                    }
                )
        n_both = sum(1 for it in all_items if it["flags"]["both_entities_in_snippet"])
        n_neg = sum(1 for it in all_items if it["flags"]["negation_cue"])
        n_hed = sum(1 for it in all_items if it["flags"]["hedging_cue"])
        n_coad = sum(1 for it in all_items if it["flags"]["coadmin_cue"])
        n_prim = sum(1 for it in all_items if it["section_tier"] == "primary")
        predicate_summary[pred] = {
            "edges": n_e,
            "snippets": n_i,
            "vitiligo_anchored_edges": n_vit,
            "curated_corroborated_edges": n_cur,
            "curated_corroboration_rate": round(n_cur / max(n_e, 1), 4),
            "pubtator3_corroborated_edges": n_pt3,
            "pubtator3_corroboration_rate": round(n_pt3 / max(n_e, 1), 4),
            "any_independent_corroborated_edges": n_any,
            "any_independent_corroboration_rate": round(n_any / max(n_e, 1), 4),
            "any_independent_corroboration_ci95": list(wilson_ci(n_any, n_e)),
            "curated_polarity_conflicts": n_conf,
            "primary_section_snippet_rate": round(n_prim / max(n_i, 1), 4),
            "both_entities_in_snippet_rate": round(n_both / max(n_i, 1), 4),
            "negation_cue_rate": round(n_neg / max(n_i, 1), 4),
            "hedging_cue_rate": round(n_hed / max(n_i, 1), 4),
            "coadmin_cue_rate": round(n_coad / max(n_i, 1), 4),
        }

    # 2. Confidence calibration vs. independent corroboration (edge level)
    bin_order = ("[0.80, 0.90)", "[0.90, 0.95)", "[0.95, 0.99)", "[0.99, 1.00]")
    cal_by_bin: dict[str, dict[str, Any]] = {}
    for b in bin_order:
        b_recs = [r for r in records if _score_bin(r["max_extractor_score"]) == b]
        n_b = len(b_recs)
        n_cur = sum(1 for r in b_recs if r["corroborated_curated"])
        n_any = sum(1 for r in b_recs if r["corroborated_any_independent"])
        cal_by_bin[b] = {
            "edges": n_b,
            "curated_corroborated": n_cur,
            "curated_rate": round(n_cur / max(n_b, 1), 4),
            "any_independent_corroborated": n_any,
            "any_independent_rate": round(n_any / max(n_b, 1), 4),
            "any_independent_ci95": list(wilson_ci(n_any, n_b)),
        }

    # 3. Document-section provenance distribution (snippet level + independent corroboration)
    sec_counts: Counter[str] = Counter()
    sec_indep: Counter[str] = Counter()
    sec_neg: Counter[str] = Counter()
    sec_hed: Counter[str] = Counter()
    total_snippets = 0
    total_primary_snippets = 0
    for r in records:
        for it in r["items"]:
            total_snippets += 1
            sec = it["section"]
            sec_counts[sec] += 1
            if it["section_tier"] == "primary":
                total_primary_snippets += 1
            if r["corroborated_any_independent"]:
                sec_indep[sec] += 1
            if it["flags"]["negation_cue"]:
                sec_neg[sec] += 1
            if it["flags"]["hedging_cue"]:
                sec_hed[sec] += 1

    section_summary = {
        sec: {
            "snippets": cnt,
            "share": round(cnt / max(total_snippets, 1), 4),
            "section_tier": _section_tier(sec),
            "edge_indep_corrob_rate": round(sec_indep[sec] / max(cnt, 1), 4),
            "negation_cue_rate": round(sec_neg[sec] / max(cnt, 1), 4),
            "hedging_cue_rate": round(sec_hed[sec] / max(cnt, 1), 4),
        }
        for sec, cnt in sec_counts.most_common()
    }

    # 4. Overall corpus structural totals
    tot_e = len(records)
    tot_cur = sum(1 for r in records if r["corroborated_curated"])
    tot_pt3 = sum(1 for r in records if r["corroborated_pubtator3"])
    tot_any = sum(1 for r in records if r["corroborated_any_independent"])
    all_snips = [it for r in records for it in r["items"]]
    tot_both = sum(1 for it in all_snips if it["flags"]["both_entities_in_snippet"])
    tot_neg = sum(1 for it in all_snips if it["flags"]["negation_cue"])
    tot_hed = sum(1 for it in all_snips if it["flags"]["hedging_cue"])
    tot_coad = sum(1 for it in all_snips if it["flags"]["coadmin_cue"])

    # 5. Deterministic Stratified Blinded Sample (N = 400 unique edges)
    target_quotas = quotas or STRATIFIED_QUOTAS
    rng = random.Random(sample_seed)
    selected_entries: list[tuple[dict[str, Any], dict[str, Any]]] = []

    for pred, q in target_quotas.items():
        # Eligible edges must have at least one non-empty quoted snippet
        pool = [r for r in by_pred_edges.get(pred, []) if any(it["snippet"] for it in r["items"])]
        if len(pool) <= q:
            chosen_recs = sorted(pool, key=lambda r: r["edge_id"])
            for r in chosen_recs:
                best_it = max(
                    (it for it in r["items"] if it["snippet"]),
                    key=lambda it: (it["section_tier"] == "primary", it["score"], it["source_id"]),
                )
                selected_entries.append((r, best_it))
            continue

        # Stratify by (confidence_tier, section_tier) buckets with balanced round-robin allocation
        buckets: dict[tuple[str, str], list[tuple[dict[str, Any], dict[str, Any]]]] = defaultdict(
            list
        )
        for r in pool:
            valid_its = [it for it in r["items"] if it["snippet"]]
            # Pick representative snippet deterministically favoring primary section when present, else max score
            rep_it = max(
                valid_its,
                key=lambda it: (it["score"], it["section_tier"] == "primary", it["source_id"]),
            )
            buckets[(rep_it["confidence_tier"], rep_it["section_tier"])].append((r, rep_it))

        for b_key in sorted(buckets):
            buckets[b_key].sort(key=lambda x: x[0]["edge_id"])
            rng.shuffle(buckets[b_key])

        chosen: list[tuple[dict[str, Any], dict[str, Any]]] = []
        bucket_keys = sorted(buckets.keys())
        while len(chosen) < q:
            progressed = False
            for bk in bucket_keys:
                if buckets[bk] and len(chosen) < q:
                    chosen.append(buckets[bk].pop())
                    progressed = True
            if not progressed:
                break
        selected_entries.extend(chosen)

    # Shuffle final 400 items deterministically so annotators are blinded to predicate blocks
    rng.shuffle(selected_entries)

    blind_rows: list[dict[str, str]] = []
    key_items: dict[str, dict[str, Any]] = {}
    sample_pred_counts: Counter[str] = Counter()
    sample_sec_counts: Counter[str] = Counter()
    sample_conf_counts: Counter[str] = Counter()

    for idx_i, (r, it) in enumerate(selected_entries, start=1):
        item_id = f"EXT-{idx_i:03d}"
        sample_pred_counts[r["predicate"]] += 1
        sample_sec_counts[it["section_tier"]] += 1
        sample_conf_counts[it["confidence_tier"]] += 1
        blind_rows.append(
            {
                "item_id": item_id,
                "subject_name": r["subject_name"],
                "subject_kind": r["subject_kind"],
                "predicate": r["predicate"],
                "object_name": r["object_name"],
                "object_kind": r["object_kind"],
                "section": it["section"],
                "source_id": it["source_id"],
                "snippet": it["snippet"],
                "label": "",
                "error_code": "",
                "notes": "",
            }
        )
        key_items[item_id] = {
            "edge_id": r["edge_id"],
            "predicate": r["predicate"],
            "subject_name": r["subject_name"],
            "object_name": r["object_name"],
            "model_score": it["score"],
            "score_bin": it["score_bin"],
            "confidence_tier": it["confidence_tier"],
            "section": it["section"],
            "section_tier": it["section_tier"],
            "source_id": it["source_id"],
            "raw_biored_relation": it["raw_biored_relation"],
            "vitiligo_anchored": r["vitiligo_anchored"],
            "corroborated_curated": r["corroborated_curated"],
            "corroborated_pubtator3": r["corroborated_pubtator3"],
            "corroborated_any_independent": r["corroborated_any_independent"],
            "curated_polarity_conflict": r["curated_polarity_conflict"],
            "linguistic_flags": it["flags"],
        }

    # Include prior 60-relation human spotcheck with exact Wilson 95% CIs for completeness
    prior_spotcheck = {
        "overall": {
            "correct": 45,
            "total": 60,
            "precision": 0.75,
            "wilson_ci95": list(wilson_ci(45, 60)),
            "note": "Initial single-annotator v1 spotcheck reported on HF KG card; underpowered per predicate.",
        },
        "vitiligo_anchored": {
            "correct": 15,
            "total": 17,
            "precision": round(15 / 17, 4),
            "wilson_ci95": list(wilson_ci(15, 17)),
        },
    }

    audit_report = {
        "schema_version": "1.0",
        "title": "Automated Structural, Cross-Database, and Linguistic Audit of vitiligo-relation-extractor",
        "generated_at": datetime.now(UTC).isoformat(),
        "license": "Apache-2.0",
        "audit_scope": "automated_structural_and_corroboration_audit_not_human_precision",
        "corpus_summary": {
            **meta,
            "curated_corroborated_edges": tot_cur,
            "curated_corroboration_rate": round(tot_cur / max(tot_e, 1), 4),
            "pubtator3_corroborated_edges": tot_pt3,
            "pubtator3_corroboration_rate": round(tot_pt3 / max(tot_e, 1), 4),
            "any_independent_corroborated_edges": tot_any,
            "any_independent_corroboration_rate": round(tot_any / max(tot_e, 1), 4),
            "any_independent_corroboration_ci95": list(wilson_ci(tot_any, tot_e)),
            "curated_polarity_conflict_count": len(polarity_conflicts),
            "primary_section_snippets": total_primary_snippets,
            "primary_section_share": round(total_primary_snippets / max(total_snippets, 1), 4),
            "secondary_section_share": round(
                (total_snippets - total_primary_snippets) / max(total_snippets, 1), 4
            ),
            "both_entities_in_snippet_rate": round(tot_both / max(total_snippets, 1), 4),
            "negation_cue_rate": round(tot_neg / max(total_snippets, 1), 4),
            "hedging_cue_rate": round(tot_hed / max(total_snippets, 1), 4),
            "coadmin_cue_rate": round(tot_coad / max(total_snippets, 1), 4),
        },
        "by_predicate": predicate_summary,
        "confidence_calibration_vs_independent_corroboration": cal_by_bin,
        "by_section": section_summary,
        "curated_polarity_conflicts": polarity_conflicts,
        "prior_v1_spotcheck_wilson": prior_spotcheck,
        "blinded_validation_pack_summary": {
            "sample_seed": sample_seed,
            "total_items": len(blind_rows),
            "by_predicate": dict(sorted(sample_pred_counts.items())),
            "by_section_tier": dict(sorted(sample_sec_counts.items())),
            "by_confidence_tier": dict(sorted(sample_conf_counts.items())),
            "blinding_fields_withheld": [
                "model_score",
                "score_bin",
                "raw_biored_relation",
                "corroborated_curated",
                "corroborated_pubtator3",
                "curated_polarity_conflict",
                "linguistic_flags",
            ],
            "status": "awaiting_independent_human_annotators_a_and_b",
        },
    }

    validation_key = {
        "schema_version": "1.0",
        "sample_seed": sample_seed,
        "total_items": len(key_items),
        "valid_labels": list(VALID_LABELS),
        "valid_error_codes": list(VALID_ERROR_CODES),
        "items": key_items,
    }
    return audit_report, blind_rows, validation_key


def write_blind_sheet_csv(rows: list[dict[str, str]], out_path: Path) -> None:
    """Write the blinded dual-annotator CSV with deterministic UTF-8 columns."""
    fieldnames = [
        "item_id",
        "subject_name",
        "subject_kind",
        "predicate",
        "object_name",
        "object_kind",
        "section",
        "source_id",
        "snippet",
        "label",
        "error_code",
        "notes",
    ]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _load_annotator_csv(csv_path: Path) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            iid = row["item_id"].strip()
            lbl = row.get("label", "").strip().upper()
            err = (row.get("error_code", "") or "NONE").strip().upper() or "NONE"
            if lbl not in VALID_LABELS:
                raise ValueError(
                    f"{csv_path}: item {iid} has invalid label {lbl!r}; valid={VALID_LABELS}"
                )
            if err not in VALID_ERROR_CODES:
                raise ValueError(
                    f"{csv_path}: item {iid} has invalid error_code {err!r}; valid={VALID_ERROR_CODES}"
                )
            out[iid] = {"label": lbl, "error_code": err, "notes": row.get("notes", "").strip()}
    return out


def validate_annotator_csv(
    csv_path: Path,
    blind_csv_path: Path | None = None,
) -> dict[str, Any]:
    """Validate an annotator or adjudicated CSV for completeness and label/error consistency.

    Never reads the withheld key file, so annotators can run this check safely while blinded.
    """
    expected_ids: list[str] = []
    if blind_csv_path is not None and blind_csv_path.exists():
        with blind_csv_path.open("r", encoding="utf-8", newline="") as fh:
            expected_ids = [
                (r.get("item_id") or "").strip()
                for r in csv.DictReader(fh)
                if (r.get("item_id") or "").strip()
            ]

    seen_counts: Counter[str] = Counter()
    unlabeled_ids: list[str] = []
    invalid_labels: list[dict[str, str]] = []
    invalid_error_codes: list[dict[str, str]] = []
    consistency_errors: list[dict[str, str]] = []
    label_distribution: Counter[str] = Counter()
    error_distribution: Counter[str] = Counter()
    total_rows = 0

    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        cols = set(reader.fieldnames or [])
        for req in ("item_id", "label", "error_code"):
            if req not in cols:
                raise ValueError(f"{csv_path}: missing required column {req!r}")
        for row in reader:
            total_rows += 1
            iid = (row.get("item_id") or "").strip()
            if not iid:
                continue
            seen_counts[iid] += 1
            lbl = (row.get("label") or "").strip().upper()
            err = (row.get("error_code") or "").strip().upper()
            if not lbl:
                unlabeled_ids.append(iid)
                continue
            if lbl not in VALID_LABELS:
                invalid_labels.append({"item_id": iid, "label": lbl})
                continue
            label_distribution[lbl] += 1
            norm_err = err or ("NONE" if lbl == "CORRECT" else "")
            if norm_err and norm_err not in VALID_ERROR_CODES:
                invalid_error_codes.append({"item_id": iid, "error_code": norm_err})
                continue
            if lbl == "CORRECT" and norm_err != "NONE":
                consistency_errors.append(
                    {
                        "item_id": iid,
                        "issue": f"CORRECT row must have error_code=NONE (got {norm_err!r})",
                    }
                )
            elif lbl != "CORRECT" and (not norm_err or norm_err == "NONE"):
                consistency_errors.append(
                    {
                        "item_id": iid,
                        "issue": f"{lbl} row requires a non-NONE error_code (got {norm_err or 'EMPTY'!r})",
                    }
                )
            elif norm_err != "NONE":
                error_distribution[norm_err] += 1

    duplicates = sorted(iid for iid, c in seen_counts.items() if c > 1)
    missing_ids = sorted(set(expected_ids) - set(seen_counts)) if expected_ids else []
    extra_ids = sorted(set(seen_counts) - set(expected_ids)) if expected_ids else []

    labeled_count = sum(label_distribution.values())
    expected_total = len(expected_ids) if expected_ids else total_rows
    is_ready = (
        expected_total > 0
        and labeled_count == expected_total
        and not unlabeled_ids
        and not invalid_labels
        and not invalid_error_codes
        and not consistency_errors
        and not duplicates
        and not missing_ids
    )
    return {
        "csv_path": str(csv_path.name),
        "expected_rows": expected_total,
        "rows_in_file": total_rows,
        "labeled_rows": labeled_count,
        "completion_rate": round(labeled_count / max(expected_total, 1), 4),
        "is_ready_for_scoring": is_ready,
        "unlabeled_count": len(unlabeled_ids),
        "unlabeled_item_ids_preview": unlabeled_ids[:20],
        "duplicate_item_ids": duplicates,
        "missing_item_ids": missing_ids[:20],
        "extra_item_ids": extra_ids[:20],
        "invalid_labels": invalid_labels,
        "invalid_error_codes": invalid_error_codes,
        "consistency_errors": consistency_errors,
        "label_distribution": dict(label_distribution),
        "error_code_distribution": dict(error_distribution),
    }


def _compute_corpus_weighted_precision(
    by_pred_summary: dict[str, dict[str, Any]],
    corpus_pred_counts: dict[str, int],
    z: float = 1.959963984540054,
) -> dict[str, Any] | None:
    """Compute post-stratified Horvitz-Thompson corpus-weighted precision with FPC 95% CI."""
    covered_preds = [
        p
        for p, n_pop in corpus_pred_counts.items()
        if n_pop > 0 and p in by_pred_summary and by_pred_summary[p]["n"] > 0
    ]
    total_pop = sum(corpus_pred_counts[p] for p in covered_preds)
    if total_pop <= 0:
        return None

    est = 0.0
    var = 0.0
    stratum_weights: dict[str, float] = {}
    for p in sorted(covered_preds):
        n_pop = corpus_pred_counts[p]
        w = n_pop / total_pop
        stratum_weights[p] = round(w, 4)
        n_h = int(by_pred_summary[p]["n"])
        p_h = float(by_pred_summary[p]["precision"])
        est += w * p_h
        # Finite population correction: vanishes to 0 when n_h == n_pop (e.g. 49/49 TARGETS census)
        fpc = max(0.0, (n_pop - n_h) / max(n_pop - 1, 1)) if n_pop > 1 else 0.0
        s2_h = (p_h * (1.0 - p_h)) / max(n_h - 1, 1) if n_h > 1 else 0.0
        var += (w * w) * fpc * s2_h

    se = math.sqrt(max(var, 0.0))
    lo = max(0.0, est - z * se)
    hi = min(1.0, est + z * se)
    return {
        "corpus_edges_covered": total_pop,
        "weighted_precision": round(est, 4),
        "se": round(se, 4),
        "ci95": [round(lo, 4), round(hi, 4)],
        "stratum_weights": stratum_weights,
        "method": "post_stratified_horvitz_thompson_with_fpc",
    }


def score_dual_annotations(
    annotator_a_csv: Path,
    annotator_b_csv: Path,
    key_json_path: Path,
    *,
    adjudicated_csv: Path | None = None,
    audit_json_path: Path | None = None,
) -> dict[str, Any]:
    """Compute Cohen's kappa, per-predicate Wilson 95% CIs, corpus-weighted precision, and error taxonomy."""
    key_data = json.loads(key_json_path.read_text(encoding="utf-8"))
    key_items: dict[str, dict[str, Any]] = key_data["items"]

    ann_a = _load_annotator_csv(annotator_a_csv)
    ann_b = _load_annotator_csv(annotator_b_csv)

    shared_ids = sorted(set(ann_a) & set(ann_b) & set(key_items))
    if not shared_ids:
        raise ValueError("No overlapping annotated item_ids found across A, B, and key")

    labels_a = [ann_a[i]["label"] for i in shared_ids]
    labels_b = [ann_b[i]["label"] for i in shared_ids]
    bin_a = ["CORRECT" if x == "CORRECT" else "NOT_CORRECT" for x in labels_a]
    bin_b = ["CORRECT" if x == "CORRECT" else "NOT_CORRECT" for x in labels_b]

    iaa_4way = cohens_kappa(labels_a, labels_b, VALID_LABELS, linear_weights=False)
    iaa_weighted = cohens_kappa(labels_a, labels_b, VALID_LABELS, linear_weights=True)
    iaa_binary = cohens_kappa(bin_a, bin_b, ("CORRECT", "NOT_CORRECT"), linear_weights=False)

    # Adjudicated gold if provided, otherwise consensus-only subset where A == B
    gold_labels: dict[str, str]
    gold_errors: dict[str, str]
    if adjudicated_csv is not None:
        adj = _load_annotator_csv(adjudicated_csv)
        gold_ids = sorted(set(adj) & set(key_items))
        gold_labels = {i: adj[i]["label"] for i in gold_ids}
        gold_errors = {i: adj[i]["error_code"] for i in gold_ids}
        gold_mode = "adjudicated_gold"
    else:
        gold_ids = [i for i in shared_ids if ann_a[i]["label"] == ann_b[i]["label"]]
        gold_labels = {i: ann_a[i]["label"] for i in gold_ids}
        gold_errors = {i: ann_a[i]["error_code"] for i in gold_ids}
        gold_mode = "dual_consensus_subset"

    def _summarize_group(ids: list[str]) -> dict[str, Any]:
        n = len(ids)
        k = sum(1 for i in ids if gold_labels[i] == "CORRECT")
        return {
            "n": n,
            "correct": k,
            "precision": round(k / max(n, 1), 4),
            "wilson_ci95": list(wilson_ci(k, n)),
        }

    by_pred_ids: dict[str, list[str]] = defaultdict(list)
    by_sec_ids: dict[str, list[str]] = defaultdict(list)
    by_bin_ids: dict[str, list[str]] = defaultdict(list)
    vit_ids: list[str] = []
    non_vit_ids: list[str] = []
    corrob_yes_ids: list[str] = []
    corrob_no_ids: list[str] = []
    conflict_yes_ids: list[str] = []
    error_counts: Counter[str] = Counter()
    label_counts: Counter[str] = Counter()

    for iid in gold_ids:
        meta = key_items[iid]
        by_pred_ids[meta["predicate"]].append(iid)
        by_sec_ids[meta["section_tier"]].append(iid)
        by_bin_ids[meta["score_bin"]].append(iid)
        if meta.get("vitiligo_anchored"):
            vit_ids.append(iid)
        else:
            non_vit_ids.append(iid)
        if meta.get("corroborated_any_independent"):
            corrob_yes_ids.append(iid)
        else:
            corrob_no_ids.append(iid)
        if meta.get("curated_polarity_conflict"):
            conflict_yes_ids.append(iid)
        label_counts[gold_labels[iid]] += 1
        if gold_labels[iid] != "CORRECT":
            error_counts[gold_errors[iid]] += 1

    disagreements = [
        {
            "item_id": iid,
            "predicate": key_items[iid]["predicate"],
            "annotator_a": ann_a[iid]["label"],
            "annotator_b": ann_b[iid]["label"],
            "annotator_a_error": ann_a[iid]["error_code"],
            "annotator_b_error": ann_b[iid]["error_code"],
            "annotator_a_notes": ann_a[iid]["notes"],
            "annotator_b_notes": ann_b[iid]["notes"],
        }
        for iid in shared_ids
        if ann_a[iid]["label"] != ann_b[iid]["label"]
    ]
    error_code_only_disagreements = sum(
        1
        for iid in shared_ids
        if ann_a[iid]["label"] == ann_b[iid]["label"]
        and ann_a[iid]["error_code"] != ann_b[iid]["error_code"]
    )

    by_predicate = {p: _summarize_group(ids) for p, ids in sorted(by_pred_ids.items())}
    corpus_weighted = None
    if audit_json_path is not None and audit_json_path.exists():
        audit_data = json.loads(audit_json_path.read_text(encoding="utf-8"))
        corpus_counts = {p: int(m["edges"]) for p, m in audit_data.get("by_predicate", {}).items()}
        corpus_weighted = _compute_corpus_weighted_precision(by_predicate, corpus_counts)

    return {
        "schema_version": "1.1",
        "scored_at": datetime.now(UTC).isoformat(),
        "n_shared_items": len(shared_ids),
        "n_disagreements": len(disagreements),
        "n_error_code_only_disagreements": error_code_only_disagreements,
        "gold_evaluation_mode": gold_mode,
        "inter_annotator_agreement": {
            "four_way_unweighted": iaa_4way,
            "four_way_linear_weighted": iaa_weighted,
            "binary_correct_vs_error": iaa_binary,
        },
        "overall_precision": _summarize_group(gold_ids),
        "corpus_weighted_precision": corpus_weighted,
        "label_distribution": dict(label_counts.most_common()),
        "by_predicate": by_predicate,
        "by_section_tier": {s: _summarize_group(ids) for s, ids in sorted(by_sec_ids.items())},
        "by_confidence_bin": {b: _summarize_group(ids) for b, ids in sorted(by_bin_ids.items())},
        "by_vitiligo_anchor": {
            "vitiligo_anchored": _summarize_group(vit_ids),
            "general_biomedical": _summarize_group(non_vit_ids),
        },
        "by_independent_corroboration": {
            "corroborated_any_independent": _summarize_group(corrob_yes_ids),
            "uncorroborated_extractor_only": _summarize_group(corrob_no_ids),
            "curated_polarity_conflict": _summarize_group(conflict_yes_ids),
        },
        "error_taxonomy_counts": dict(error_counts.most_common()),
        "disagreements_to_adjudicate": disagreements,
    }


def render_human_validation_markdown(result: dict[str, Any]) -> str:
    """Format scored dual-annotator results into a manuscript-ready Markdown report."""
    iaa = result["inter_annotator_agreement"]
    ov = result["overall_precision"]
    cw = result.get("corpus_weighted_precision")

    def _pct(val: float) -> str:
        return f"{100.0 * val:.1f}%"

    def _ci(ci: list[float]) -> str:
        return f"[{100.0 * ci[0]:.1f}%, {100.0 * ci[1]:.1f}%]"

    lines: list[str] = [
        "# Relation-Extractor Blinded Dual-Annotator Human Validation Report",
        "",
        f"**Evaluation mode:** `{result['gold_evaluation_mode']}`  ",
        f"**Shared annotated items:** `{result['n_shared_items']}`  ",
        f"**Pre-adjudication label disagreements:** `{result['n_disagreements']}` "
        f"(`{result.get('n_error_code_only_disagreements', 0)}` error-code-only diffs)  ",
        "",
        "## 1. Inter-Annotator Agreement (Pre-Adjudication)",
        "",
        "| Agreement Metric | N | Observed Agreement | Expected Agreement | Cohen's $\\kappa$ |",
        "|---|---:|---:|---:|---:|",
    ]
    for label_txt, key in (
        ("4-way unweighted", "four_way_unweighted"),
        ("4-way linear-weighted", "four_way_linear_weighted"),
        ("Binary (`CORRECT` vs. error)", "binary_correct_vs_error"),
    ):
        m = iaa[key]
        lines.append(
            f"| {label_txt} | `{m['n']}` | `{_pct(m['observed_agreement'])}` | "
            f"`{_pct(m['expected_agreement'])}` | **`{m['kappa']:.4f}`** |"
        )

    lines.extend(
        [
            "",
            "## 2. Overall & Corpus-Weighted Human Precision",
            "",
            f"- **Stratified sample precision (unweighted, `n = {ov['n']}`):** "
            f"**`{_pct(ov['precision'])}`** (`{ov['correct']}/{ov['n']}`, Wilson 95% CI `{_ci(ov['wilson_ci95'])}`)",
        ]
    )
    if cw is not None:
        lines.append(
            f"- **Post-stratified corpus-weighted precision (`{cw['corpus_edges_covered']:,}` edges, FPC):** "
            f"**`{_pct(cw['weighted_precision'])}`** (95% CI `{_ci(cw['ci95'])}`, SE `{100.0 * cw['se']:.2f}` pp)"
        )

    lines.extend(
        [
            "",
            "## 3. Per-Predicate Human Precision (Wilson 95% CI)",
            "",
            "| Predicate | Correct / N | Precision | Wilson 95% CI |",
            "|---|---:|---:|---|",
        ]
    )
    for pred, m in result["by_predicate"].items():
        lines.append(
            f"| **`{pred}`** | `{m['correct']} / {m['n']}` | **`{_pct(m['precision'])}`** | `{_ci(m['wilson_ci95'])}` |"
        )

    lines.extend(
        [
            "",
            "## 4. Section Provenance, Confidence Calibration & Corroboration Concordance",
            "",
            "| Stratification Slice | Correct / N | Precision | Wilson 95% CI |",
            "|---|---:|---:|---|",
        ]
    )
    for sec, m in result["by_section_tier"].items():
        lines.append(
            f"| Section: `{sec}` | `{m['correct']} / {m['n']}` | `{_pct(m['precision'])}` | `{_ci(m['wilson_ci95'])}` |"
        )
    for b in ("[0.80, 0.90)", "[0.90, 0.95)", "[0.95, 0.99)", "[0.99, 1.00]"):
        if b in result["by_confidence_bin"]:
            m = result["by_confidence_bin"][b]
            lines.append(
                f"| Model score `{b}` | `{m['correct']} / {m['n']}` | `{_pct(m['precision'])}` | `{_ci(m['wilson_ci95'])}` |"
            )
    for anchor_key, label_txt in (
        ("vitiligo_anchored", "Vitiligo-anchored edges"),
        ("general_biomedical", "General biomedical edges"),
    ):
        m = result["by_vitiligo_anchor"][anchor_key]
        lines.append(
            f"| {label_txt} | `{m['correct']} / {m['n']}` | `{_pct(m['precision'])}` | `{_ci(m['wilson_ci95'])}` |"
        )
    corrob = result.get("by_independent_corroboration", {})
    for ckey, label_txt in (
        ("corroborated_any_independent", "Independently corroborated (DB/PubTator3)"),
        ("uncorroborated_extractor_only", "Extractor-only (uncorroborated)"),
        ("curated_polarity_conflict", "Flagged curated polarity conflict"),
    ):
        if ckey in corrob and corrob[ckey]["n"] > 0:
            m = corrob[ckey]
            lines.append(
                f"| {label_txt} | `{m['correct']} / {m['n']}` | `{_pct(m['precision'])}` | `{_ci(m['wilson_ci95'])}` |"
            )

    lines.extend(
        [
            "",
            "## 5. Error Taxonomy Breakdown (Non-`CORRECT` Gold Items)",
            "",
            "| Primary Error Code | Count | Share of Errors |",
            "|---|---:|---:|",
        ]
    )
    tot_err = sum(result["error_taxonomy_counts"].values())
    if tot_err == 0:
        lines.append("| `NONE` (0 errors) | `0` | `0.0%` |")
    else:
        for code, cnt in result["error_taxonomy_counts"].items():
            lines.append(f"| `{code}` | `{cnt}` | `{100.0 * cnt / tot_err:.1f}%` |")

    return "\n".join(lines) + "\n"
