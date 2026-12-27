"""Fetch the GO/KEGG gene-set libraries once and cache them to disk as JSON.

Run this manually wherever there's internet access (Mac or a login node with
egress) before running ORA offline. run_pathway_analysis.py reads these
files instead of calling gseapy.get_library() itself, so it never needs
network access.

Input: none (fetches every database in ora.GENE_SETS).

Output:
  --output_dir/<gene_set_name>.json  — {term: [gene, ...]} for each database
  in ora.GENE_SETS (currently GO_Biological_Process_2023, KEGG_2021_Human).
"""

import argparse
import json
from pathlib import Path

import gseapy

from interpret_sae.judge_feature_annotation.ora import GENE_SETS


def prefetch_gene_set_libraries(output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    for gene_set in sorted(set(GENE_SETS.values())):
        print(f"[prefetch] fetching {gene_set} ...", flush=True)
        library = gseapy.get_library(gene_set, organism="Human")
        out_path = output_dir / f"{gene_set}.json"
        out_path.write_text(json.dumps(library))
        print(f"[prefetch] saved {len(library)} terms to {out_path}", flush=True)


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Fetch GO/KEGG gene-set libraries once and cache them to disk as JSON."
    )
    parser.add_argument(
        "--output_dir", required=True, help="Directory to write <gene_set_name>.json files"
    )
    return parser


def main() -> None:
    args = _build_arg_parser().parse_args()
    prefetch_gene_set_libraries(Path(args.output_dir))


if __name__ == "__main__":
    main()
