#!/usr/bin/env python3
"""Run Seal #32 pre-registered topical permeation, ChEMBL 37 potency & KIT selectivity audit."""

from __future__ import annotations

import argparse
from pathlib import Path

from vitiligo.models.topical_potency_selectivity import (
    DEFAULT_CACHE_DIR,
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    run_topical_potency_selectivity_audit,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-cache", action="store_true", help="Refetch ChEMBL 37 REST responses.")
    parser.add_argument("--out-json", type=Path, default=DEFAULT_OUT_JSON)
    parser.add_argument("--out-md", type=Path, default=DEFAULT_OUT_MD)
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()

    res = run_topical_potency_selectivity_audit(
        cache_dir=args.cache_dir,
        use_cache=not args.no_cache,
        out_json=args.out_json,
        out_md=args.out_md,
    )
    s = res["summary"]
    print(
        f"Seal #32 complete: {s['gates_passed']}/{s['gates_total']} gates PASS "
        f"(PASS={s['passed_gates']}, FAIL={s['failed_gates']})"
    )
    print(
        f"  Passive topical clean leads: {s['n_passive_topical_clean_leads']} | "
        f"Verified nM clean leads: {s['n_verified_nanomolar_clean_leads']} | "
        f"Hidden KIT collisions caught: {s['newly_caught_hidden_kit_drugs']}"
    )
    print(f"  Wrote {args.out_json} and {args.out_md}")


if __name__ == "__main__":
    main()
