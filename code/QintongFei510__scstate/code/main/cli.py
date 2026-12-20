
"""Command-line interface for scState state-bridge prediction."""

import argparse
from pathlib import Path

from .core import match_states, rank_bridges
from .schema import read_cell_types, read_query, read_reference


def main():
    parser = argparse.ArgumentParser(
        description="Match a 36-cell-type FC profile against reference states."
    )
    parser.add_argument("--query", required=True, help="Query CSV file")
    parser.add_argument("--cell-types", default="data/cell_types_36.csv")
    parser.add_argument("--reference", default="data/reference_states.csv")
    parser.add_argument("--all-out", default="scState_all_results.csv")
    parser.add_argument("--out", default="scState_ranked_bridges.csv")
    parser.add_argument("--mode", choices=["all", "positive", "inverse"], default="all")
    parser.add_argument("--pmax", type=float, default=0.05)
    parser.add_argument("--top", type=int, default=None)
    args = parser.parse_args()

    all_path, ranked_path = Path(args.all_out), Path(args.out)
    if all_path.resolve() == ranked_path.resolve():
        parser.error("--all-out and --out must be different files")

    try:
        cell_types = read_cell_types(args.cell_types)
        reference = read_reference(args.reference, cell_types)
        query_id, query = read_query(args.query, cell_types)

        results = match_states(query, reference, cell_types)
        ranked = rank_bridges(results, mode=args.mode, pmax=args.pmax, top=args.top)

        for path in (all_path, ranked_path):
            path.parent.mkdir(parents=True, exist_ok=True)
        results.to_csv(all_path, index=False)
        ranked.to_csv(ranked_path, index=False)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))

    print(f"Query: {query_id}")
    print(f"Reference states: {len(results)}")
    print(f"Ranked bridges: {len(ranked)}")
    print(f"All results: {all_path}")
    print(f"Ranked results: {ranked_path}")


if __name__ == "__main__":
    main()
