#!/usr/bin/env python3
"""Export license-clean Biolink 4.2 / KGX TSV tables and generate the Monarch/KG-Hub bridge audit.

Usage:
    python scripts/export_kgx_federation.py
    python scripts/export_kgx_federation.py --out-dir exports/kgx --audit-json docs/federation/monarch-bridge-audit.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from vitiligo.graph.kgx_federation import (
    DEFAULT_DB_PATH,
    export_kgx_federation,
    validate_kgx_tsv_pair,
)

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_OUT_DIR = ROOT / "exports" / "kgx"
DEFAULT_AUDIT_JSON = ROOT / "docs" / "federation" / "monarch-bridge-audit.json"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--db", type=Path, default=DEFAULT_DB_PATH)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--audit-json", type=Path, default=DEFAULT_AUDIT_JSON)
    parser.add_argument(
        "--no-share-alike",
        action="store_true",
        help="Skip writing the optional CC BY-SA 4.0 share-alike add-on folder.",
    )
    args = parser.parse_args()

    audit = export_kgx_federation(
        db_path=args.db,
        out_dir=args.out_dir,
        include_share_alike_addon=not args.no_share_alike,
    )

    cc_val = validate_kgx_tsv_pair(
        args.out_dir / "vitiligo_kg_cc_by_4_0_nodes.tsv",
        args.out_dir / "vitiligo_kg_cc_by_4_0_edges.tsv",
        expect_cc_by_clean=True,
    )
    audit["kgx_validation"] = {"cc_by_4_0_core": cc_val}

    if audit.get("share_alike_addon"):
        sa_val = validate_kgx_tsv_pair(
            args.out_dir / "share-alike" / "vitiligo_kg_cc_by_sa_4_0_nodes.tsv",
            args.out_dir / "share-alike" / "vitiligo_kg_cc_by_sa_4_0_edges.tsv",
            expect_cc_by_clean=False,
            require_mondo_anchor=False,
        )
        audit["kgx_validation"]["share_alike_addon"] = sa_val
        if not sa_val["passed"]:
            print("FAIL: share-alike KGX validation failed:", json.dumps(sa_val, indent=2))
            sys.exit(1)

    args.audit_json.parent.mkdir(parents=True, exist_ok=True)
    args.audit_json.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")

    cc = audit["cc_by_4_0_core"]
    anchor = audit["disease_anchor"]
    print(
        f"KGX CC-BY-4.0 core: {cc['nodes']:,} nodes, {cc['edges']:,} edges | "
        f"External CURIEs: {cc['external_curie_nodes']:,} ({100 * cc['external_curie_rate']:.1f}%) | "
        f"Merged CURIE synonyms: {cc['merged_curie_synonyms']} | "
        f"MONDO:0008661 1-hop edges: {anchor['direct_cc_by_edges']:,}"
    )
    print(f"Wrote {args.out_dir} and {args.audit_json}")
    if not cc_val["passed"]:
        print("FAIL: CC-BY-4.0 KGX validation failed:", json.dumps(cc_val, indent=2))
        sys.exit(1)


if __name__ == "__main__":
    main()
