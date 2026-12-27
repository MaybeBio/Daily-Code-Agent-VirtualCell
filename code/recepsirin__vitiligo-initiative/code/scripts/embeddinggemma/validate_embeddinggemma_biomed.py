#!/usr/bin/env python3
"""Run or re-score the pre-registered 4-arm EmbeddingGemma for Biomedicine audit (Seal #28).

Usage:
    python scripts/embeddinggemma/validate_embeddinggemma_biomed.py
    python scripts/embeddinggemma/validate_embeddinggemma_biomed.py --offline
"""

from __future__ import annotations

import argparse
from pathlib import Path

from vitiligo.embeddinggemma.audit import (
    DEFAULT_CACHE_DIR,
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    run_embeddinggemma_audit,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Re-score strictly from local cached embeddings without loading Hugging Face weights.",
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=DEFAULT_CACHE_DIR,
        help="Directory holding persistent embedding caches (default: data/embeddinggemma).",
    )
    parser.add_argument("--out-json", type=Path, default=DEFAULT_OUT_JSON)
    parser.add_argument("--out-md", type=Path, default=DEFAULT_OUT_MD)
    args = parser.parse_args()

    res = run_embeddinggemma_audit(
        offline=args.offline,
        cache_dir=args.cache_dir,
        out_json=args.out_json,
        out_md=args.out_md,
    )
    s = res["summary"]
    print(
        f"Seal #28 ({res['prereg_id']}) complete: "
        f"{s['gates_passed']}/{s['gates_total']} gates PASS "
        f"(pass={s['passing_gates']}, fail={s['failing_gates']})"
    )
    print(f"Wrote {args.out_json}")
    print(f"Wrote {args.out_md}")


if __name__ == "__main__":
    main()
