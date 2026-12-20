"""Verification Gate M2 checker."""

from __future__ import annotations

import json
import sys
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import pandas as pd
import yaml

from cellrank_uq.decoder import analyze_parsed_tokens
from cellrank_uq.llama_client import _has_nan_or_garbled
from cellrank_uq.paths import DATA_DIR, DEFAULT_CONFIG_PATH
from cellrank_uq.prompt_builder import load_controls_sample


def main() -> int:
    with open(DEFAULT_CONFIG_PATH, encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    cache_path = Path(cfg["cache"]["drive_jsonl_path"])
    data_dir = DATA_DIR

    track_a = pd.read_parquet(data_dir / "track_a_drugs.parquet")
    track_b = pd.read_parquet(data_dir / "track_b_fda_ood.parquet")
    ref_df = pd.read_parquet(data_dir / "tahoe_reference_drugs.parquet")
    de_path = data_dir / "tahoe_a549_de_60drugs.parquet"
    de_df = pd.read_parquet(de_path)

    # 1. Zero corrupted JSON lines in inference_cache.jsonl & 270 Track A/B records
    if not cache_path.exists():
        print(f"ERROR: Cache file missing: {cache_path}", file=sys.stderr)
        return 1

    records_by_key: dict[tuple[str, float, int], dict] = {}
    corrupted = 0
    total_lines = 0
    with open(cache_path, encoding="utf-8") as f:
        for line_no, line in enumerate(f, start=1):
            s = line.strip()
            if not s:
                continue
            total_lines += 1
            try:
                rec = json.loads(s)
            except json.JSONDecodeError as exc:
                print(f"Corrupted JSON line {line_no}: {exc}", file=sys.stderr)
                corrupted += 1
                continue
            key = (str(rec["drug_id"]), float(rec["dose_um"]), int(rec["seed"]))
            records_by_key[key] = rec

    controls = load_controls_sample(cfg["model"]["hf_base_repo"])
    genes = [g.upper() for g in controls[cfg["model"]["decoder_dataset"]]["genes"]]
    gene_to_idx = {g: i for i, g in enumerate(genes)}

    seeds = [int(s) for s in cfg["sampling"]["seeds"]]
    expected_a = [
        (str(r["drug_id"]), float(r["dose_um"]), s)
        for _, r in track_a.iterrows()
        for s in seeds
    ]
    expected_b = [
        (str(r["drug_id"]), float(r["dose_um"]), s)
        for _, r in track_b.iterrows()
        for s in seeds
    ]

    found_a = [k for k in expected_a if k in records_by_key]
    found_b = [k for k in expected_b if k in records_by_key]

    bad_records = 0
    signed_total = 0
    valid_total = 0
    for k in found_a + found_b:
        rec = records_by_key[k]
        txt = str(rec.get("response_text", ""))
        if _has_nan_or_garbled(txt):
            bad_records += 1
        st = analyze_parsed_tokens(txt, gene_to_idx)
        signed_total += st["signed_tokens"]
        valid_total += st["valid_count"]

    valid_pct = (valid_total / signed_total * 100.0) if signed_total > 0 else 0.0

    # 2. 0% exact SMILES overlap between Track B and Tahoe-100M drug_metadata
    overlap = set(track_b["smiles"]).intersection(set(ref_df["smiles"]))
    overlap_pct = (len(overlap) / len(track_b) * 100.0) if len(track_b) else 100.0

    # 3. DE table size and coverage
    de_mb = de_path.stat().st_size / (1024 * 1024)
    de_drugs = de_df["drug"].nunique()

    print(f"JSONL total lines: {total_lines}, corrupted lines: {corrupted}")
    print(f"Track A records: {len(found_a)}/{len(expected_a)}")
    print(f"Track B records: {len(found_b)}/{len(expected_b)}")
    print(f"Total Track A+B records: {len(found_a) + len(found_b)}/270")
    print(f"Bad/NaN/garbled records: {bad_records}")
    print(f"Overall valid HGNC tokens: {valid_pct:.2f}% ({valid_total}/{signed_total})")
    print(f"Track B exact SMILES overlap with Tahoe-100M: {overlap_pct:.2f}% ({len(overlap)}/{len(track_b)})")
    print(f"DE ground truth size: {de_mb:.2f} MB, unique Track A drugs: {de_drugs}/60")

    ok = (
        corrupted == 0
        and len(found_a) == 180
        and len(found_b) == 90
        and bad_records == 0
        and valid_pct >= 90.0
        and len(overlap) == 0
        and de_mb < 50.0
        and de_drugs == 60
    )
    if not ok:
        print("VERIFICATION GATE M2 FAILED!", file=sys.stderr)
        return 1
    print("VERIFICATION GATE M2 PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
