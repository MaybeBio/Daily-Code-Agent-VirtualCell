#!/usr/bin/env python3
"""Onboard real public baseline expression profiles from Broad DepMap 24Q4 Public.

CPU-only, zero multi-GB `.h5ad` downloads. Streams Broad DepMap 24Q4 Public
(`OmicsExpressionProteinCodingGenesTPMLogp1.csv`, DOI: 10.25452/figshare.plus.27993248.v1,
CC-BY-4.0) line-by-line over HTTP (or from a local `--csv-path`) and extracts real
measured `log2(TPM + 1)` expression profiles for:
  - HepG2  (`ACH-000739`, aligned to 18,238-gene CellGemma `hepg2` decoder vocab)
  - Jurkat (`ACH-000995`, aligned to 18,238-gene CellGemma `jurkat` decoder vocab)
  - RPE1   (`ACH-002466` / RPE1-ss* fallback if present in DepMap 24Q4, aligned to `rpe1`)
  - HCT116 (`ACH-000971`, aligned to 19,720-gene CellGemma `tahoe` decoder vocab)

HONESTY GUARANTEE:
  Only writes `<cell>_baseline_0.json` when a real measured expression row is found
  in Broad DepMap 24Q4 Public. Never fabricates or synthesizes baseline vectors.

Maintained by @advancedsuperintelligence.
License: 0BSD (code); DepMap 24Q4 Public data is CC-BY-4.0.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import time
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
from huggingface_hub import hf_hub_download

MODEL_ID = "google/cellgemma-e4b"
DEPMAP_DOI = "10.25452/figshare.plus.27993248.v1"
DEPMAP_EXPRESSION_URL = "https://ndownloader.figshare.com/files/51065489"
DEPMAP_MODEL_URL = "https://ndownloader.figshare.com/files/51065297"
DEFAULT_OUT_DIR = Path(__file__).resolve().parent.parent / "worker" / "public" / "assets" / "data"

# Target cell lines and their verified Broad DepMap 24Q4 ModelIDs (from Model.csv)
TARGET_CELLS: dict[str, dict[str, Any]] = {
    "hepg2": {
        "cell_line": "HepG2",
        "candidate_ids": ["ACH-000739"],
        "vocab_source": "k562",
        "decoder_dataset": "hepg2",
    },
    "jurkat": {
        "cell_line": "Jurkat",
        "candidate_ids": ["ACH-000995"],
        "vocab_source": "k562",
        "decoder_dataset": "jurkat",
    },
    "hct116": {
        "cell_line": "HCT116",
        "candidate_ids": ["ACH-000971"],
        "vocab_source": "tahoe",
        "decoder_dataset": "tahoe",
    },
    "rpe1": {
        "cell_line": "RPE1",
        # ACH-002466 is RPE1-ss111 (non-engineered flag in Model.csv); fall back to other RPE1-ss* clones if needed
        "candidate_ids": [
            "ACH-002466",
            "ACH-002462",
            "ACH-002463",
            "ACH-002464",
            "ACH-002465",
            "ACH-002467",
        ],
        "vocab_source": "k562",
        "decoder_dataset": "rpe1",
    },
}

_GENE_HEADER_RE = re.compile(r"^([^\s(]+)")


def parse_depmap_gene_symbol(col_name: str) -> str:
    """Extract uppercase HGNC gene symbol from DepMap column header like `MYC (4609)`."""
    m = _GENE_HEADER_RE.match(col_name.strip())
    return m.group(1).upper() if m else col_name.strip().upper()


def load_hf_json(filename: str, allow_download: bool = True) -> Any:
    try:
        path = hf_hub_download(MODEL_ID, filename, local_files_only=True)
    except Exception:
        if not allow_download:
            raise
        path = hf_hub_download(MODEL_ID, filename, local_files_only=False)
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def load_vocab_genes(vocab_source: str, out_dir: Path) -> list[str]:
    """Load canonical ordered uppercase gene list for `k562` (18,238) or `tahoe` (19,720)."""
    local_path = out_dir / f"{vocab_source}_genes.json"
    if local_path.exists():
        return [g.upper() for g in json.loads(local_path.read_text(encoding="utf-8"))]
    controls_all = load_hf_json("controls_sample.json")
    return [g.upper() for g in controls_all[vocab_source]["genes"]]


def stream_depmap_rows(
    target_model_ids: set[str],
    csv_path: Path | None = None,
    url: str = DEPMAP_EXPRESSION_URL,
) -> tuple[list[str], dict[str, list[float]]]:
    """Stream DepMap 24Q4 `OmicsExpressionProteinCodingGenesTPMLogp1.csv` and extract target rows.

    Returns `(gene_symbols, {model_id: [float, ...]})`.
    """
    found: dict[str, list[float]] = {}
    gene_symbols: list[str] = []

    def _consume_text_stream(stream: io.TextIOBase) -> None:
        nonlocal gene_symbols
        header_line = stream.readline()
        if not header_line:
            raise RuntimeError("Empty DepMap expression CSV stream")
        header_cols = next(csv.reader([header_line]))
        gene_symbols = [parse_depmap_gene_symbol(c) for c in header_cols[1:]]

        for line in stream:
            # Fast prefix check before CSV parsing (first token before comma is ModelID)
            comma_idx = line.find(",")
            if comma_idx <= 0:
                continue
            model_id = line[:comma_idx].strip().strip('"')
            if model_id not in target_model_ids:
                continue
            parts = next(csv.reader([line]))
            vals: list[float] = []
            for raw_v in parts[1:]:
                if not raw_v:
                    vals.append(0.0)
                else:
                    v = float(raw_v)
                    vals.append(v if np.isfinite(v) and v > 0.0 else 0.0)
            found[model_id] = vals
            if len(found) == len(target_model_ids):
                break

    if csv_path is not None:
        with open(csv_path, "r", encoding="utf-8-sig", newline="") as fh:
            _consume_text_stream(fh)
    else:
        req = urllib.request.Request(
            url,
            headers={"User-Agent": "VirtualCellAtHome-BaselineOnboard/1.0 (@advancedsuperintelligence)"},
        )
        with urllib.request.urlopen(req, timeout=180) as resp:
            text_stream = io.TextIOWrapper(resp, encoding="utf-8-sig", newline="")
            _consume_text_stream(text_stream)

    return gene_symbols, found


def write_compact_json(path: Path, payload: Any) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = json.dumps(payload, separators=(",", ":"), ensure_ascii=True)
    path.write_text(raw, encoding="utf-8")
    return path.stat().st_size


def onboard_baselines(
    out_dir: Path,
    csv_path: Path | None = None,
    dry_run: bool = False,
) -> dict[str, Any]:
    all_candidate_ids: set[str] = {
        cid
        for spec in TARGET_CELLS.values()
        for cid in spec["candidate_ids"]
    }

    t0 = time.perf_counter()
    print(
        f"Streaming Broad DepMap 24Q4 Public ({DEPMAP_DOI}) for {len(all_candidate_ids)} candidate ModelIDs...",
        flush=True,
    )
    depmap_genes, rows = stream_depmap_rows(all_candidate_ids, csv_path=csv_path)
    stream_sec = time.perf_counter() - t0
    print(
        f"Streamed DepMap 24Q4 in {stream_sec:.1f}s | {len(depmap_genes):,} protein-coding genes | "
        f"matched ModelIDs: {sorted(rows.keys())}",
        flush=True,
    )

    depmap_idx: dict[str, int] = {}
    for idx, sym in enumerate(depmap_genes):
        if sym and sym not in depmap_idx:
            depmap_idx[sym] = idx

    vocab_cache: dict[str, list[str]] = {}
    report: dict[str, Any] = {
        "source": "Broad DepMap 24Q4 Public (OmicsExpressionProteinCodingGenesTPMLogp1.csv)",
        "source_doi": DEPMAP_DOI,
        "source_license": "CC-BY-4.0",
        "stream_sec": round(stream_sec, 2),
        "depmap_gene_count": len(depmap_genes),
        "cells": {},
    }

    for key, spec in TARGET_CELLS.items():
        chosen_id = next((cid for cid in spec["candidate_ids"] if cid in rows), None)
        if chosen_id is None:
            print(
                f"  [{key}] NOT FOUND in DepMap 24Q4 expression matrix (checked {spec['candidate_ids']}); "
                "skipping baseline export (zero fabrication).",
                flush=True,
            )
            report["cells"][key] = {
                "status": "missing_in_depmap_24q4",
                "checked_ids": spec["candidate_ids"],
            }
            continue

        vocab_src = spec["vocab_source"]
        if vocab_src not in vocab_cache:
            vocab_cache[vocab_src] = load_vocab_genes(vocab_src, out_dir)
        genes = vocab_cache[vocab_src]

        decoder_ds = spec["decoder_dataset"]
        raw_md = load_hf_json(f"decoders/{decoder_ds}/mean_delta_global.json")
        mean_deltas = {k.upper(): float(v) for k, v in raw_md.items()}

        row_vals = rows[chosen_id]
        ctrl_expr = np.zeros(len(genes), dtype=np.float32)
        matched_genes = 0
        for i, g in enumerate(genes):
            d_idx = depmap_idx.get(g)
            if d_idx is not None and d_idx < len(row_vals):
                ctrl_expr[i] = float(row_vals[d_idx])
                matched_genes += 1

        mean_vec = np.asarray([mean_deltas.get(g, 0.0) for g in genes], dtype=np.float32)
        baseline = np.maximum(0.0, ctrl_expr + mean_vec)

        top10_idx = np.argsort(ctrl_expr)[::-1][:10]
        top10_genes = [genes[int(i)] for i in top10_idx]

        payload = {
            "dataset": key,
            "decoder_dataset": decoder_ds,
            "vocab_source": vocab_src,
            "cell_index": 0,
            "cell_id": chosen_id,
            "cell_line": spec["cell_line"],
            "depmap_id": chosen_id,
            "source": "Broad DepMap 24Q4 Public (OmicsExpressionProteinCodingGenesTPMLogp1.csv)",
            "source_doi": DEPMAP_DOI,
            "source_license": "CC-BY-4.0",
            "units": "log2(TPM+1)",
            "n_genes": len(genes),
            "matched_genes": matched_genes,
            "ctrl_expr": [round(float(v), 4) for v in ctrl_expr.tolist()],
            "baseline": [round(float(v), 4) for v in baseline.tolist()],
        }

        out_path = out_dir / f"{key}_baseline_0.json"
        written_bytes = 0
        if not dry_run:
            written_bytes = write_compact_json(out_path, payload)

        nonzero = int((ctrl_expr > 0).sum())
        print(
            f"  [{key}] {spec['cell_line']} ({chosen_id}) | matched={matched_genes}/{len(genes)} genes | "
            f"nonzero={nonzero} | max={float(ctrl_expr.max()):.4f} | top5={top10_genes[:5]} | "
            f"{'DRY-RUN' if dry_run else f'{out_path.name} ({written_bytes:,} B)'}",
            flush=True,
        )
        report["cells"][key] = {
            "status": "exported" if not dry_run else "verified_dry_run",
            "cell_line": spec["cell_line"],
            "depmap_id": chosen_id,
            "vocab_source": vocab_src,
            "decoder_dataset": decoder_ds,
            "n_genes": len(genes),
            "matched_genes": matched_genes,
            "nonzero_genes": nonzero,
            "max_expr": round(float(ctrl_expr.max()), 4),
            "top10_genes": top10_genes,
            "output_file": str(out_path) if not dry_run else None,
            "bytes": written_bytes,
        }

    return report


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Onboard real Broad DepMap 24Q4 baseline expression profiles (CPU-only, streaming)."
    )
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output directory for *_baseline_0.json.")
    parser.add_argument("--csv-path", type=Path, default=None, help="Optional local path to OmicsExpressionProteinCodingGenesTPMLogp1.csv.")
    parser.add_argument("--dry-run", action="store_true", help="Verify extraction without writing JSON files.")
    args = parser.parse_args()

    report = onboard_baselines(out_dir=args.out_dir, csv_path=args.csv_path, dry_run=args.dry_run)
    print("\nSUMMARY JSON:")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
