#!/usr/bin/env python3
"""VirtualCellAtHome — User-Side Compressed Block Packer (`vcah-logit-screen-v1`).

Standalone zero-GPU CPU compressor & uploader for fast 2-step logit-screen
perturbation datasets.

Given raw 2-step logit scores (`log_p_up`, `log_p_down` over ~19,720 genes) OR
a generic CSV/TSV/JSON/JSONL dump from an external screen (e.g. CC BY 4.0):
  1. Computes the 12-gauge Canonical Biological Pathway Fingerprint locally on CPU
     (matching `worker/src/pathways.ts` exactly).
  2. Strips ~19,400 background genes, keeping ONLY:
       - `top_up`: top 50 `[gene, score]`
       - `top_down`: top 50 `[gene, score]`
       - `pathway_markers`: `[gene, score]` for all 179 canonical pathway markers
  3. Writes a compact gzipped JSONL block (`*.vcah-block.jsonl.gz`, ~600-900 B/drug)
     in the open `vcah-logit-screen-v1` interchange format.
  4. Optionally uploads directly to `POST /api/blocks/submit`.

Maintained by @advancedsuperintelligence.
License: 0BSD (code).
"""

from __future__ import annotations

import argparse
import base64
import csv
import gzip
import hashlib
import io
import json
import math
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

FORMAT_ID = "vcah-logit-screen-v1"
SCHEMA_VERSION = 1
CLIENT_VERSION = "1.0"
USER_AGENT = f"VirtualCellAtHome-Packer/{CLIENT_VERSION}"
DEFAULT_API_URL = "https://virtualcellathome.advancedsuperintelligence.workers.dev"
DEFAULT_MODEL_ID = "google/cellgemma-e4b"
DEFAULT_TOP_K = 50
DEFAULT_PRECISION = 2
MAX_ENTRIES_PER_SUBMIT = 1000
DEFAULT_SCREEN_MODE = "logit_screen_v1"

CELL_NAME_TO_DEPMAP_ID: dict[str, str] = {
    "A549": "ACH-000681",
    "K562": "ACH-000551",
    "RPE1": "ACH-002464",
    "HEPG2": "ACH-000739",
    "JURKAT": "ACH-000995",
}


def resolve_cell_depmap_id(cell_name: str, explicit_id: str = "") -> str:
    if explicit_id and explicit_id.strip():
        return explicit_id.strip().upper()
    return CELL_NAME_TO_DEPMAP_ID.get(cell_name.strip().upper(), f"CELL-{cell_name.strip().upper() or 'A549'}")


def parse_dose_um(dose: Any, default: float = 0.5) -> float:
    """Parse numeric uM dose from float/int or strings like '0.5 uM', '10uM', '100 nM'."""
    if dose is None or dose == "":
        return default
    if isinstance(dose, (int, float)):
        val = float(dose)
        return val if math.isfinite(val) and val >= 0 else default
    s = str(dose).strip().lower()
    if not s:
        return default
    mult = 1.0
    if "nm" in s:
        mult = 1e-3
    elif "mm" in s:
        mult = 1e3
    num_chars = []
    for ch in s:
        if ch.isdigit() or ch in ".-+e":
            num_chars.append(ch)
        elif num_chars:
            break
    try:
        val = float("".join(num_chars)) * mult
        return round(val, 6) if math.isfinite(val) and val >= 0 else default
    except ValueError:
        return default


def sanitize_worker_handle(handle: str) -> str:
    """Strip leading '@' and normalize to match server HANDLE_RE."""
    h = (handle or "anonymous").strip().lstrip("@")
    cleaned = "".join(ch for ch in h if ch.isalnum() or ch in "-_")[:39]
    return cleaned if cleaned and cleaned[0].isalnum() else "anonymous"

# ---------------------------------------------------------------------------
# Canonical 12-Gauge Biological Pathway Definitions (179 unique marker genes)
# Exact match to `worker/src/pathways.ts` — embedded here so this script runs
# completely standalone without requiring the server repository.
# ---------------------------------------------------------------------------

CANONICAL_PATHWAYS: tuple[dict[str, Any], ...] = (
    {
        "id": "growth_engine",
        "name": "Growth Engine / Proliferation",
        "shortName": "Growth Engine",
        "description": "Core cell-division, DNA replication, and MYC/E2F proliferative drive.",
        "upLabel": "Growth Acceleration",
        "downLabel": "Growth Engine Shutdown",
        "genes": (
            "MYC", "MKI67", "TOP2A", "CCND1", "CDK4", "CDK2", "PCNA", "BIRC5",
            "CENPF", "UBE2C", "AURKA", "AURKB", "CCNB1", "CCNA2", "MCM2", "MCM6",
            "E2F1", "TYMS", "RRM2", "CDC20",
        ),
    },
    {
        "id": "cell_cycle_brakes",
        "name": "Cell-Cycle Brakes",
        "shortName": "Cell-Cycle Brakes",
        "description": "p53/p21 checkpoint arrest and anti-proliferative tumor-suppressor brakes.",
        "upLabel": "Cell-Cycle Arrest",
        "downLabel": "Brake Release",
        "genes": (
            "CDKN1A", "CDKN1B", "CDKN2A", "GADD45A", "GADD45B", "BTG2", "TP53",
            "RB1", "SESN1", "SESN2", "FOXO3", "CCNG1", "MDM2", "SFN", "TP53INP1",
        ),
    },
    {
        "id": "apoptosis",
        "name": "Self-Destruct / Apoptosis",
        "shortName": "Apoptosis",
        "description": "Programmed cell-death triggers, BH3-only effectors, and caspase execution.",
        "upLabel": "Apoptosis Triggered",
        "downLabel": "Survival / Anti-Apoptotic",
        "genes": (
            "BCL2L11", "BAX", "BBC3", "PMAIP1", "FAS", "TNFRSF10B", "CASP3",
            "CASP8", "APAF1", "BID", "BAK1", "BAD", "NOXA", "DDIT4", "TXNIP",
        ),
    },
    {
        "id": "er_stress",
        "name": "ER / Protein Stress (UPR)",
        "shortName": "ER Stress (UPR)",
        "description": "Unfolded protein response, chaperone overload, and ER folding stress.",
        "upLabel": "High ER / Protein Stress",
        "downLabel": "ER Stress Relief",
        "genes": (
            "HSPA5", "HSP90B1", "DDIT3", "CALR", "PDIA4", "PDIA3", "XBP1", "ATF4",
            "ATF6", "ERN1", "HERPUD1", "HYOU1", "HSP90AA1", "DNAJB9", "SDF2L1", "CANX",
        ),
    },
    {
        "id": "immune_visibility",
        "name": "Immune Visibility / MHC & CAR-T",
        "shortName": "Immune Visibility",
        "description": "MHC-I antigen presentation, T-cell adhesion ligands, and NK recognition.",
        "upLabel": "Higher Immune Visibility",
        "downLabel": "Immune Evasion",
        "genes": (
            "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "PSMB8", "PSMB9",
            "CD274", "NLRC5", "CD58", "ICAM1", "ULBP1", "MICA", "MICB",
        ),
    },
    {
        "id": "interferon",
        "name": "Interferon & Inflammation",
        "shortName": "Interferon",
        "description": "Type I/II interferon-stimulated genes, STAT1/IRF1, and NF-kB signaling.",
        "upLabel": "Interferon Surge",
        "downLabel": "Inflammation Dampened",
        "genes": (
            "STAT1", "IRF1", "ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1",
            "CXCL10", "GBP1", "GBP2", "IFI6", "IFI27", "IL6", "TNF", "NFKBIA", "NFKB1",
        ),
    },
    {
        "id": "dna_damage",
        "name": "DNA Damage Response",
        "shortName": "DNA Damage",
        "description": "Double-strand break repair, BRCA/RAD51 homologous recombination, and checkpoints.",
        "upLabel": "DNA Repair Active",
        "downLabel": "DNA Repair Suppressed",
        "genes": (
            "BRCA1", "BRCA2", "RAD51", "CHEK1", "CHEK2", "ATM", "ATR", "XRCC5",
            "XRCC6", "PARP1", "H2AX", "DDB2", "XPC", "RRM2B",
        ),
    },
    {
        "id": "mapk_signaling",
        "name": "MAPK / RAS Signaling",
        "shortName": "MAPK / RAS",
        "description": "ERK/MEK transcriptional output, DUSP feedback phosphatases, and ETS/AP-1 targets.",
        "upLabel": "MAPK Activation",
        "downLabel": "MAPK / MEK Shutdown",
        "genes": (
            "DUSP4", "DUSP6", "SPRY2", "SPRY4", "ETV4", "ETV5", "FOS", "FOSL1",
            "JUN", "EGR1", "IER3", "PHLDA1", "CCND1", "MYC", "AREG",
        ),
    },
    {
        "id": "chromatin",
        "name": "Chromatin & Histone Remodeling",
        "shortName": "Chromatin",
        "description": "Histone locus regulation, HDAC/PRC2 epigenetic modifiers, and SWI/SNF complexes.",
        "upLabel": "Chromatin Opening",
        "downLabel": "Chromatin Compaction",
        "genes": (
            "H1-0", "H3-3B", "HIST1H2BD", "H2AC6", "H2BC5", "HDAC1", "HDAC2",
            "EZH2", "KDM6A", "SMARCA4", "EP300", "CREBBP", "DHRS2", "SAT1",
        ),
    },
    {
        "id": "metabolism",
        "name": "Metabolism & Glycolysis",
        "shortName": "Metabolism",
        "description": "Warburg glycolysis, glucose transport, and de novo lipid/cholesterol synthesis.",
        "upLabel": "Metabolic Surge",
        "downLabel": "Metabolic Shutdown",
        "genes": (
            "HK2", "LDHA", "PKM", "ENO1", "GAPDH", "PGK1", "SLC2A1", "PFKP",
            "ALDOA", "TPI1", "FASN", "ACLY", "SCD", "HMGCR", "GBE1",
        ),
    },
    {
        "id": "hypoxia_angiogenesis",
        "name": "Hypoxia & Blood Vessels",
        "shortName": "Hypoxia",
        "description": "HIF-1a oxygen-starvation response, VEGF angiogenesis, and pH buffering.",
        "upLabel": "Hypoxia Response",
        "downLabel": "Hypoxia Suppressed",
        "genes": (
            "VEGFA", "HIF1A", "CA9", "CA12", "NDRG1", "BNIP3", "ADM", "SERPINE1",
            "LOX", "EGLN3", "PGF", "PDK1",
        ),
    },
    {
        "id": "autophagy",
        "name": "Autophagy & Cleanup",
        "shortName": "Autophagy",
        "description": "Lysosomal recycling, autophagosome assembly, and cellular waste clearance.",
        "upLabel": "Autophagy Activated",
        "downLabel": "Autophagy Reduced",
        "genes": (
            "SQSTM1", "MAP1LC3B", "BECN1", "ATG5", "ATG7", "ULK1", "LAMP1",
            "LAMP2", "CTSD", "PSAP", "GABARAPL1", "TFEB", "WIPI1",
        ),
    },
)

PATHWAY_IDS: tuple[str, ...] = tuple(p["id"] for p in CANONICAL_PATHWAYS)
PATHWAY_GENE_SETS: tuple[frozenset[str], ...] = tuple(
    frozenset(g.upper() for g in p["genes"]) for p in CANONICAL_PATHWAYS
)

# Deterministic sorted list of all 179 unique canonical pathway marker genes
CANONICAL_MARKER_GENES: tuple[str, ...] = tuple(
    sorted({g.upper() for p in CANONICAL_PATHWAYS for g in p["genes"]})
)
CANONICAL_MARKER_SET: frozenset[str] = frozenset(CANONICAL_MARKER_GENES)


# ---------------------------------------------------------------------------
# 12-Gauge Biological Pathway Fingerprint Engine (CPU, < 0.2 ms / drug)
# ---------------------------------------------------------------------------

def _js_round(value: float, digits: int) -> float:
    """Round float cleanly (avoiding -0.0)."""
    r = round(float(value), digits)
    return 0.0 if r == 0.0 else r


def _build_plain_english_summary(gauges: list[dict[str, Any]]) -> str:
    active = [g for g in gauges if abs(g["score"]) >= 8.0 and g["matched_genes"] > 0]
    if not active:
        return "Subtle or pathway-neutral transcriptional shift across the 12 canonical biological programs."

    top_up = sorted((g for g in active if g["score"] > 0), key=lambda g: g["score"], reverse=True)
    top_down = sorted((g for g in active if g["score"] < 0), key=lambda g: g["score"])

    parts: list[str] = []
    if top_down:
        d1 = top_down[0]
        d2 = top_down[1] if len(top_down) > 1 else None
        if d2 and abs(d2["score"]) >= 20.0:
            parts.append(f"Suppresses {d1['shortName']} ({d1['score']}) and {d2['shortName']} ({d2['score']})")
        else:
            parts.append(f"Suppresses {d1['shortName']} ({d1['score']})")
    if top_up:
        u1 = top_up[0]
        u2 = top_up[1] if len(top_up) > 1 else None
        if u2 and u2["score"] >= 20.0:
            parts.append(f"activates {u1['shortName']} (+{u1['score']}) and {u2['shortName']} (+{u2['score']})")
        else:
            parts.append(f"activates {u1['shortName']} (+{u1['score']})")

    if not parts:
        return "Mild transcriptional response across canonical pathways."
    sentence = " while ".join(parts)
    return sentence[0].upper() + sentence[1:] + "."


def score_pathway_fingerprint(gene_scores: dict[str, float]) -> dict[str, Any]:
    """Compute the 12-gauge Biological Pathway Fingerprint from `{GENE: score}`.

    Matches `scorePathwayFingerprint` in `worker/src/pathways.ts`.
    """
    by_gene: dict[str, float] = {}
    for raw_gene, raw_val in gene_scores.items():
        if not raw_gene:
            continue
        val = float(raw_val)
        if not math.isfinite(val):
            continue
        sym = str(raw_gene).strip().upper()
        # Last-write-wins matching worker/src/pathways.ts & CellGemma residual_vec[idxs] = deltas
        by_gene[sym] = val

    gauges: list[dict[str, Any]] = []
    for pw, gene_set in zip(CANONICAL_PATHWAYS, PATHWAY_GENE_SETS):
        matched: list[dict[str, Any]] = []
        lfc_sum = 0.0
        for g in gene_set:
            hit = by_gene.get(g)
            if hit is not None:
                matched.append({
                    "gene": g,
                    "predicted_lfc": _js_round(hit, 3),
                    "direction": "up" if hit >= 0.0 else "down",
                })
                lfc_sum += hit

        matched.sort(key=lambda item: abs(item["predicted_lfc"]), reverse=True)
        count = len(matched)
        mean_lfc = (lfc_sum / count) if count > 0 else 0.0
        coverage = min(1.0, math.sqrt(count / 3.0)) if count > 0 else 0.0
        raw_score = math.tanh(mean_lfc / 1.8) * coverage * 100.0 if count > 0 else 0.0
        score = _js_round(max(-100.0, min(100.0, raw_score)), 1)

        gauges.append({
            "id": pw["id"],
            "name": pw["name"],
            "shortName": pw["shortName"],
            "score": score,
            "matched_genes": count,
            "total_genes": len(pw["genes"]),
            "mean_lfc": _js_round(mean_lfc, 3),
            "top_drivers": matched[:5],
        })

    vector = [g["score"] for g in gauges]
    summary = _build_plain_english_summary(gauges)
    return {"gauges": gauges, "vector": vector, "summary": summary}


# ---------------------------------------------------------------------------
# Logit-Diff Scoring & Background Gene Stripping
# ---------------------------------------------------------------------------

def compute_logit_diff_scores(
    genes: Sequence[str],
    log_p_up: Sequence[float],
    log_p_down: Sequence[float],
) -> dict[str, float]:
    """Compute signed logit-screen score `ln P(gene | prompt, +) - ln P(gene | prompt, -)` over all genes."""
    if not (len(genes) == len(log_p_up) == len(log_p_down)):
        raise ValueError(
            f"Length mismatch: genes={len(genes)}, log_p_up={len(log_p_up)}, log_p_down={len(log_p_down)}"
        )
    scores: dict[str, float] = {}
    for g, up_v, dn_v in zip(genes, log_p_up, log_p_down):
        sym = str(g).strip().upper()
        if not sym:
            continue
        diff = float(up_v) - float(dn_v)
        if math.isfinite(diff):
            scores[sym] = diff
    return scores


def trim_drug_scores(
    gene_scores: dict[str, float],
    *,
    top_k: int = DEFAULT_TOP_K,
    precision: int = DEFAULT_PRECISION,
) -> dict[str, Any]:
    """Score the 12-gauge pathway fingerprint and strip ~19,400 background genes.

    Keeps ONLY:
      - `pathway_vector`: 12-float pathway fingerprint vector in [-100, +100]
      - `summary`: 1-sentence plain-English biological summary
      - `top_up`: top `top_k` up-regulated `[gene, score]` pairs (descending)
      - `top_down`: top `top_k` down-regulated `[gene, score]` pairs (ascending)
      - `pathway_markers`: `[gene, score]` for all matched canonical 179 markers
    """
    normalized: dict[str, float] = {}
    for raw_gene, raw_val in gene_scores.items():
        if not raw_gene:
            continue
        val = float(raw_val)
        if not math.isfinite(val):
            continue
        sym = str(raw_gene).strip().upper()
        prev = normalized.get(sym)
        if prev is None or abs(val) > abs(prev):
            normalized[sym] = val

    fp = score_pathway_fingerprint(normalized)

    pos_items = [(g, v) for g, v in normalized.items() if v > 0.0]
    neg_items = [(g, v) for g, v in normalized.items() if v < 0.0]
    pos_items.sort(key=lambda kv: (-kv[1], kv[0]))
    neg_items.sort(key=lambda kv: (kv[1], kv[0]))

    top_up = [[g, _js_round(v, precision)] for g, v in pos_items[:top_k]]
    top_down = [[g, _js_round(v, precision)] for g, v in neg_items[:top_k]]

    # Emit pathway_markers in deterministic sorted order for maximum gzip compression
    pathway_markers = [
        [g, _js_round(normalized[g], precision)]
        for g in CANONICAL_MARKER_GENES
        if g in normalized
    ]

    return {
        "pathway_vector": fp["vector"],
        "summary": fp["summary"],
        "top_up": top_up,
        "top_down": top_down,
        "pathway_markers": pathway_markers,
        "n_genes_scored": len(normalized),
    }


def pack_drug_record(
    drug: str,
    gene_scores: dict[str, float],
    *,
    smiles: str = "",
    dose: Any = "0.5 uM",
    cell_context: str = "A549",
    cell_depmap_id: str = "",
    pubchem_cid: int | None = None,
    dataset: str = "tahoe",
    drug_id: str = "",
    mode: str = DEFAULT_SCREEN_MODE,
    top_k: int = DEFAULT_TOP_K,
    precision: int = DEFAULT_PRECISION,
) -> dict[str, Any]:
    """Build a single compact `vcah-logit-screen-v1` drug record matching `worker/src/blocks.ts`."""
    trimmed = trim_drug_scores(gene_scores, top_k=top_k, precision=precision)
    cell_name = str(cell_context or "A549").strip()
    depmap_id = resolve_cell_depmap_id(cell_name, cell_depmap_id)
    dose_um = parse_dose_um(dose, default=0.5)
    rec: dict[str, Any] = {
        "cell_depmap_id": depmap_id,
        "cell_name": cell_name,
        "drug_name": str(drug).strip(),
        "dose_um": dose_um,
        "pathway_12": trimmed["pathway_vector"],
        "summary": trimmed["summary"],
        "top_up": trimmed["top_up"],
        "top_down": trimmed["top_down"],
        "pathway_markers": trimmed["pathway_markers"],
    }
    if pubchem_cid is not None:
        try:
            cid_int = int(pubchem_cid)
            if cid_int > 0:
                rec["pubchem_cid"] = cid_int
        except (TypeError, ValueError):
            pass
    if mode and mode != DEFAULT_SCREEN_MODE:
        rec["mode"] = mode
    if drug_id:
        rec["drug_id"] = str(drug_id).strip()
    if smiles:
        rec["smiles"] = str(smiles).strip()
    if dataset:
        rec["dataset"] = str(dataset).strip().lower()
    return rec


# ---------------------------------------------------------------------------
# Block Serialization & Deserialization (`*.vcah-block.jsonl.gz`)
# ---------------------------------------------------------------------------

def pack_block_jsonl_gz(
    records: list[dict[str, Any]],
    *,
    block_id: str = "",
    dataset: str = "tahoe",
    cell_context: str = "A549",
    model_id: str = DEFAULT_MODEL_ID,
    worker_handle: str = "anonymous",
    source_credit: str = "",
    source_license: str = "CC-BY-4.0",
    duration: str = "",
    compresslevel: int = 9,
) -> bytes:
    """Serialize drug records into a gzipped `vcah-logit-screen-v1` JSONL block."""
    header: dict[str, Any] = {
        "_meta": True,
        "format": FORMAT_ID,
        "schema_version": SCHEMA_VERSION,
        "block_id": block_id or f"block-{int(time.time())}",
        "dataset": str(dataset or "tahoe").strip().lower(),
        "cell_context": str(cell_context or "A549").strip(),
        "model_id": model_id,
        "worker_handle": worker_handle,
        "source_credit": source_credit or worker_handle,
        "source_license": source_license,
        "n_drugs": len(records),
        "pathway_ids": list(PATHWAY_IDS),
        "n_canonical_markers": len(CANONICAL_MARKER_GENES),
        "created_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    if duration:
        header["duration"] = duration

    buf = io.StringIO()
    buf.write(json.dumps(header, separators=(",", ":"), ensure_ascii=False))
    buf.write("\n")
    for rec in records:
        buf.write(json.dumps(rec, separators=(",", ":"), ensure_ascii=False))
        buf.write("\n")

    raw_bytes = buf.getvalue().encode("utf-8")
    return gzip.compress(raw_bytes, compresslevel=compresslevel)


def unpack_block_jsonl_gz(gz_bytes: bytes) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Exact inverse of `pack_block_jsonl_gz` — returns `(header, records)`."""
    raw = gzip.decompress(gz_bytes).decode("utf-8")
    lines = [ln for ln in raw.splitlines() if ln.strip()]
    if not lines:
        raise ValueError("Empty vcah-logit-screen-v1 block")

    first = json.loads(lines[0])
    if isinstance(first, dict) and first.get("_meta") is True:
        if first.get("format") != FORMAT_ID:
            raise ValueError(f"Unsupported block format: {first.get('format')!r} (expected {FORMAT_ID!r})")
        header = first
        record_lines = lines[1:]
    else:
        header = {"_meta": True, "format": FORMAT_ID, "schema_version": SCHEMA_VERSION}
        record_lines = lines

    records = [json.loads(ln) for ln in record_lines]
    return header, records


# ---------------------------------------------------------------------------
# Generic Input Readers (CSV / TSV / JSON / JSONL, plain or .gz)
# ---------------------------------------------------------------------------

_META_COLUMNS = frozenset({
    "drug", "drug_name", "compound", "perturbation", "name",
    "drug_id", "id", "task_id",
    "smiles", "canonical_smiles", "drug_smiles",
    "dose", "concentration",
    "cell_context", "cell_line", "cell_type",
    "dataset",
})


def _open_text_auto(path: Path) -> io.TextIOBase:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return open(path, "r", encoding="utf-8-sig", newline="")


def _extract_scores_from_json_item(item: dict[str, Any]) -> dict[str, float]:
    """Extract `{GENE: score}` from any common JSON/JSONL screen record shape."""
    # Shape 1: explicit log_p_up / log_p_down (either dicts or parallel lists with `genes`)
    if "log_p_up" in item and "log_p_down" in item:
        up_raw = item["log_p_up"]
        dn_raw = item["log_p_down"]
        if isinstance(up_raw, dict) and isinstance(dn_raw, dict):
            scores: dict[str, float] = {}
            for g, u in up_raw.items():
                if g in dn_raw:
                    diff = float(u) - float(dn_raw[g])
                    if math.isfinite(diff):
                        scores[str(g).strip().upper()] = diff
            return scores
        if isinstance(up_raw, list) and isinstance(dn_raw, list) and isinstance(item.get("genes"), list):
            return compute_logit_diff_scores(item["genes"], up_raw, dn_raw)

    # Shape 2: direct score dict (`scores`, `gene_scores`, `lfc`, `logit_diff`)
    for key in ("scores", "gene_scores", "lfc", "logit_diff", "delta"):
        raw = item.get(key)
        if isinstance(raw, dict):
            return {
                str(g).strip().upper(): float(v)
                for g, v in raw.items()
                if v is not None and math.isfinite(float(v))
            }

    # Shape 3: parallel `genes` + `scores` lists
    if isinstance(item.get("genes"), list):
        for key in ("scores", "values", "lfc", "logit_diff"):
            vals = item.get(key)
            if isinstance(vals, list) and len(vals) == len(item["genes"]):
                return {
                    str(g).strip().upper(): float(v)
                    for g, v in zip(item["genes"], vals)
                    if v is not None and math.isfinite(float(v))
                }

    # Shape 4: pre-trimmed `top_up` / `top_down` / `pathway_markers`
    if any(k in item for k in ("top_up", "top_down", "pathway_markers")):
        merged: dict[str, float] = {}
        for key in ("pathway_markers", "top_up", "top_down"):
            for pair in item.get(key) or []:
                if isinstance(pair, (list, tuple)) and len(pair) >= 2:
                    merged[str(pair[0]).strip().upper()] = float(pair[1])
        return merged

    raise ValueError(f"Could not find gene scores in JSON record for drug={item.get('drug')!r}")


def _record_from_json_item(
    item: dict[str, Any],
    *,
    default_dataset: str,
    default_context: str,
    top_k: int,
    precision: int,
) -> dict[str, Any]:
    drug = (
        item.get("drug_name")
        or item.get("drug")
        or item.get("compound")
        or item.get("perturbation")
        or item.get("name")
        or "unknown"
    )
    scores = _extract_scores_from_json_item(item)
    return pack_drug_record(
        drug=str(drug),
        gene_scores=scores,
        smiles=str(item.get("smiles") or item.get("canonical_smiles") or item.get("drug_smiles") or ""),
        dose=item.get("dose_um") if item.get("dose_um") is not None else (item.get("dose") or item.get("concentration") or "0.5 uM"),
        cell_context=str(item.get("cell_name") or item.get("cell_context") or item.get("cell_line") or default_context),
        cell_depmap_id=str(item.get("cell_depmap_id") or ""),
        pubchem_cid=item.get("pubchem_cid"),
        dataset=str(item.get("dataset") or default_dataset),
        drug_id=str(item.get("drug_id") or item.get("task_id") or item.get("id") or ""),
        top_k=top_k,
        precision=precision,
    )


def load_and_pack_file(
    input_path: Path,
    *,
    default_dataset: str = "tahoe",
    default_context: str = "A549",
    top_k: int = DEFAULT_TOP_K,
    precision: int = DEFAULT_PRECISION,
) -> list[dict[str, Any]]:
    """Load an external CSV/TSV/JSON/JSONL screen dump and pack every drug."""
    lower_name = input_path.name.lower()
    if lower_name.endswith(".jsonl") or lower_name.endswith(".jsonl.gz"):
        records: list[dict[str, Any]] = []
        with _open_text_auto(input_path) as f:
            for line in f:
                s = line.strip()
                if not s:
                    continue
                obj = json.loads(s)
                if isinstance(obj, dict) and obj.get("_meta") is True:
                    continue
                records.append(
                    _record_from_json_item(
                        obj,
                        default_dataset=default_dataset,
                        default_context=default_context,
                        top_k=top_k,
                        precision=precision,
                    )
                )
        return records

    if lower_name.endswith(".json") or lower_name.endswith(".json.gz"):
        with _open_text_auto(input_path) as f:
            data = json.load(f)
        if isinstance(data, dict):
            if isinstance(data.get("records"), list):
                items = data["records"]
            elif isinstance(data.get("drugs"), list):
                items = data["drugs"]
            else:
                items = [data]
        elif isinstance(data, list):
            items = data
        else:
            raise ValueError(f"Unsupported top-level JSON type: {type(data)}")
        return [
            _record_from_json_item(
                obj,
                default_dataset=default_dataset,
                default_context=default_context,
                top_k=top_k,
                precision=precision,
            )
            for obj in items
        ]

    # CSV / TSV (supports both long format and wide gene-matrix format)
    delimiter = "\t" if (".tsv" in lower_name) else ","
    with _open_text_auto(input_path) as f:
        reader = csv.DictReader(f, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError(f"Empty CSV/TSV file: {input_path}")
        fields_lower = {c.strip().lower(): c for c in reader.fieldnames if c}

        drug_col = next(
            (fields_lower[k] for k in ("drug", "drug_name", "compound", "perturbation", "name") if k in fields_lower),
            reader.fieldnames[0],
        )
        gene_col = fields_lower.get("gene") or fields_lower.get("gene_symbol") or fields_lower.get("symbol")

        if gene_col is not None:
            # Long format: one row per (drug, gene)
            score_col = next(
                (fields_lower[k] for k in ("score", "logit_diff", "lfc", "log2fc", "delta", "value") if k in fields_lower),
                None,
            )
            up_col = fields_lower.get("log_p_up")
            dn_col = fields_lower.get("log_p_down")
            if score_col is None and not (up_col and dn_col):
                raise ValueError(
                    f"Long-format CSV {input_path} must contain 'score'/'lfc'/'logit_diff' or 'log_p_up'+'log_p_down'."
                )
            grouped_scores: dict[str, dict[str, float]] = {}
            grouped_meta: dict[str, dict[str, str]] = {}
            for row in reader:
                dname = (row.get(drug_col) or "").strip()
                gname = (row.get(gene_col) or "").strip().upper()
                if not dname or not gname:
                    continue
                if score_col is not None:
                    raw_s = row.get(score_col)
                    if raw_s is None or raw_s == "":
                        continue
                    val = float(raw_s)
                else:
                    val = float(row[up_col]) - float(row[dn_col])  # type: ignore[index]
                if not math.isfinite(val):
                    continue
                grouped_scores.setdefault(dname, {})[gname] = val
                if dname not in grouped_meta:
                    grouped_meta[dname] = {
                        "smiles": (row.get(fields_lower.get("smiles", "")) or "").strip(),
                        "dose": (row.get(fields_lower.get("dose", "") or fields_lower.get("concentration", "")) or "").strip(),
                        "cell_context": (row.get(fields_lower.get("cell_context", "") or fields_lower.get("cell_line", "")) or default_context).strip(),
                        "dataset": (row.get(fields_lower.get("dataset", "")) or default_dataset).strip(),
                        "drug_id": (row.get(fields_lower.get("drug_id", "") or fields_lower.get("id", "")) or "").strip(),
                    }
            return [
                pack_drug_record(
                    drug=dname,
                    gene_scores=scores,
                    smiles=grouped_meta[dname]["smiles"],
                    dose=grouped_meta[dname]["dose"],
                    cell_context=grouped_meta[dname]["cell_context"],
                    dataset=grouped_meta[dname]["dataset"],
                    drug_id=grouped_meta[dname]["drug_id"],
                    top_k=top_k,
                    precision=precision,
                )
                for dname, scores in grouped_scores.items()
            ]

        # Wide matrix format: one row per drug, columns are gene symbols
        gene_cols = [c for c in reader.fieldnames if c and c.strip().lower() not in _META_COLUMNS]
        records = []
        for row in reader:
            dname = (row.get(drug_col) or "").strip()
            if not dname:
                continue
            scores = {}
            for gc in gene_cols:
                raw_v = row.get(gc)
                if raw_v is None or raw_v == "":
                    continue
                try:
                    val = float(raw_v)
                except ValueError:
                    continue
                if math.isfinite(val):
                    scores[gc.strip().upper()] = val
            records.append(
                pack_drug_record(
                    drug=dname,
                    gene_scores=scores,
                    smiles=(row.get(fields_lower.get("smiles", "")) or "").strip(),
                    dose=(row.get(fields_lower.get("dose", "") or fields_lower.get("concentration", "")) or "").strip(),
                    cell_context=(row.get(fields_lower.get("cell_context", "") or fields_lower.get("cell_line", "")) or default_context).strip(),
                    dataset=(row.get(fields_lower.get("dataset", "")) or default_dataset).strip(),
                    drug_id=(row.get(fields_lower.get("drug_id", "") or fields_lower.get("id", "")) or "").strip(),
                    top_k=top_k,
                    precision=precision,
                )
            )
        return records


# ---------------------------------------------------------------------------
# Direct Uploader (`POST /api/blocks/submit`)
# ---------------------------------------------------------------------------

def build_submit_payload(
    records: list[dict[str, Any]],
    *,
    block_id: str | None = None,
    lease_id: str | None = None,
    worker_handle: str = "anonymous",
    gpu_model: str = "cpu-packer",
    model_id: str = DEFAULT_MODEL_ID,
    model_sha: str = "",
    mode: str = DEFAULT_SCREEN_MODE,
    source_credit: str = "",
    source_license: str = "CC-BY-4.0",
    packed_bytes: int = 0,
    sha256_hex: str = "",
    elapsed_sec: float = 0.0,
    duration: str = "",
    runtime_precision: str = "",
) -> dict[str, Any]:
    """Build a server-validated `vcah-logit-screen-v1` JSON payload for `POST /api/blocks/submit`."""
    clean_handle = sanitize_worker_handle(worker_handle)
    payload: dict[str, Any] = {
        "schema": FORMAT_ID,
        "worker_handle": clean_handle,
        "gpu_model": gpu_model or "cpu-packer",
        "mode": mode or DEFAULT_SCREEN_MODE,
        "source_credit": source_credit or worker_handle,
        "source_license": source_license or "CC-BY-4.0",
        "entries": records,
        "client_version": CLIENT_VERSION,
    }
    if block_id:
        payload["block_id"] = block_id
    if lease_id:
        payload["lease_id"] = lease_id
    if model_id:
        payload["model_id"] = model_id
    if model_sha:
        payload["model_sha"] = model_sha
    if runtime_precision:
        payload["runtime_precision"] = runtime_precision
    if packed_bytes > 0:
        payload["packed_bytes"] = packed_bytes
    if sha256_hex:
        payload["sha256"] = sha256_hex
    if elapsed_sec > 0:
        payload["elapsed_sec"] = round(elapsed_sec, 2)
    if duration:
        payload["duration"] = duration
    return payload


def upload_block(
    gz_bytes: bytes,
    *,
    records: list[dict[str, Any]] | None = None,
    api_url: str = DEFAULT_API_URL,
    block_id: str | None = None,
    lease_id: str | None = None,
    worker_handle: str = "anonymous",
    gpu_model: str = "cpu-packer",
    model_id: str = DEFAULT_MODEL_ID,
    model_sha: str = "",
    mode: str = DEFAULT_SCREEN_MODE,
    n_drugs: int = 0,
    source_credit: str = "",
    source_license: str = "CC-BY-4.0",
    elapsed_sec: float = 0.0,
    duration: str = "",
    timeout: int = 60,
    max_retries: int = 3,
) -> dict[str, Any]:
    """Upload a packed `vcah-logit-screen-v1` block to `POST /api/blocks/submit`.

    Automatically chunks large external imports into batches of `<= 1,000` entries.
    """
    if records is None:
        _, records = unpack_block_jsonl_gz(gz_bytes)
    if not records:
        raise ValueError("Cannot upload an empty block (0 records).")

    url = f"{api_url.rstrip('/')}/api/blocks/submit"
    sha256_hex = hashlib.sha256(gz_bytes).hexdigest()
    headers = {
        "User-Agent": USER_AGENT,
        "Content-Type": "application/json",
        "Accept": "application/json",
    }

    last_resp: dict[str, Any] = {}
    for start in range(0, len(records), MAX_ENTRIES_PER_SUBMIT):
        chunk = records[start : start + MAX_ENTRIES_PER_SUBMIT]
        payload = build_submit_payload(
            chunk,
            block_id=block_id if start == 0 else None,
            lease_id=lease_id if start == 0 else None,
            worker_handle=worker_handle,
            gpu_model=gpu_model,
            model_id=model_id,
            model_sha=model_sha,
            mode=mode,
            source_credit=source_credit,
            source_license=source_license,
            packed_bytes=len(gz_bytes),
            sha256_hex=sha256_hex,
            elapsed_sec=elapsed_sec,
            duration=duration,
        )
        body = json.dumps(payload, separators=(",", ":"), ensure_ascii=False).encode("utf-8")

        last_err: Exception | None = None
        for attempt in range(1, max_retries + 1):
            req = urllib.request.Request(url, data=body, headers=headers, method="POST")
            try:
                with urllib.request.urlopen(req, timeout=timeout) as resp:
                    raw = resp.read().decode("utf-8")
                    last_resp = json.loads(raw) if raw.strip() else {}
                    last_err = None
                    break
            except urllib.error.HTTPError as e:
                err_body = e.read().decode("utf-8", errors="replace")[:500]
                if e.code < 500 and e.code != 429:
                    raise RuntimeError(f"HTTP {e.code} from {url}: {err_body}") from e
                last_err = RuntimeError(f"HTTP {e.code} from {url}: {err_body}")
            except (urllib.error.URLError, TimeoutError, OSError) as e:
                last_err = e

            if attempt < max_retries:
                backoff = min(30, 2 ** attempt)
                print(
                    f"[warn] POST /api/blocks/submit attempt {attempt} failed ({last_err}); retrying in {backoff}s...",
                    flush=True,
                )
                time.sleep(backoff)

        if last_err is not None:
            raise RuntimeError(f"POST {url} failed after {max_retries} attempts: {last_err}")

    return last_resp


# ---------------------------------------------------------------------------
# CLI Entrypoint
# ---------------------------------------------------------------------------

def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "VirtualCellAtHome User-Side Compressed Block Packer (vcah-logit-screen-v1). "
            "Computes 12-gauge biological pathway fingerprints on CPU, strips ~19,400 "
            "background genes, writes *.vcah-block.jsonl.gz (~600-900 B/drug), and "
            "optionally uploads to POST /api/blocks/submit."
        )
    )
    parser.add_argument("--input", required=True, help="Input CSV/TSV/JSON/JSONL file (plain or .gz).")
    parser.add_argument(
        "--output",
        default="",
        help="Output *.vcah-block.jsonl.gz path (default: <input_stem>.vcah-block.jsonl.gz).",
    )
    parser.add_argument("--block-id", default="", help="Optional block identifier.")
    parser.add_argument("--dataset", default="tahoe", help="Default dataset key (default: tahoe).")
    parser.add_argument("--cell-context", default="A549", help="Default cell context (default: A549).")
    parser.add_argument("--model-id", default=DEFAULT_MODEL_ID, help="Source model ID (default: google/cellgemma-e4b).")
    parser.add_argument("--top-k", type=int, default=DEFAULT_TOP_K, help="Top up/down genes to retain (default: 50).")
    parser.add_argument("--precision", type=int, default=DEFAULT_PRECISION, help="Score decimal precision (default: 2).")
    parser.add_argument("--upload", action="store_true", help="Upload packed block straight to POST /api/blocks/submit.")
    parser.add_argument("--api-url", default=DEFAULT_API_URL, help="VirtualCellAtHome API base URL.")
    parser.add_argument("--handle", default="anonymous", help="Public volunteer handle for credit.")
    parser.add_argument("--source-credit", default="", help="Upstream dataset/author credit (e.g. @TheMemeticist).")
    parser.add_argument("--source-license", default="CC-BY-4.0", help="Dataset license (default: CC-BY-4.0).")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    in_path = Path(args.input)
    if not in_path.exists():
        raise FileNotFoundError(f"Input file not found: {in_path}")

    t0 = time.time()
    records = load_and_pack_file(
        in_path,
        default_dataset=args.dataset,
        default_context=args.cell_context,
        top_k=args.top_k,
        precision=args.precision,
    )
    if not records:
        raise RuntimeError(f"No valid drug records found in {in_path}")

    stem = in_path.name
    for suf in (".jsonl.gz", ".json.gz", ".csv.gz", ".tsv.gz", ".jsonl", ".json", ".csv", ".tsv"):
        if stem.lower().endswith(suf):
            stem = stem[: -len(suf)]
            break

    block_id = args.block_id or stem
    gz_bytes = pack_block_jsonl_gz(
        records,
        block_id=block_id,
        dataset=args.dataset,
        cell_context=args.cell_context,
        model_id=args.model_id,
        worker_handle=args.handle,
        source_credit=args.source_credit or args.handle,
        source_license=args.source_license,
    )

    out_path = Path(args.output) if args.output else in_path.with_name(f"{stem}.vcah-block.jsonl.gz")
    out_path.write_bytes(gz_bytes)

    elapsed = time.time() - t0
    b_per_drug = len(gz_bytes) / max(1, len(records))
    print(
        f"[pack] {len(records)} drugs packed into {out_path} | "
        f"{len(gz_bytes):,} B total ({b_per_drug:.1f} B/drug) in {elapsed:.2f}s | "
        f"format={FORMAT_ID}",
        flush=True,
    )

    if args.upload:
        resp = upload_block(
            gz_bytes,
            api_url=args.api_url,
            block_id=block_id,
            worker_handle=args.handle,
            model_id=args.model_id,
            n_drugs=len(records),
            source_credit=args.source_credit or args.handle,
            source_license=args.source_license,
            elapsed_sec=elapsed,
        )
        print(f"[upload] Submitted block {block_id} to {args.api_url}/api/blocks/submit -> {resp}", flush=True)


if __name__ == "__main__":
    main()
