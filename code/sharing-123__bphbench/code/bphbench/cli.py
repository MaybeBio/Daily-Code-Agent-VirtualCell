"""Command line entry point: bphbench table.csv"""
import argparse
import json
import sys

from .core import BenchError, evaluate
from .io import read_table


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="bphbench", description="Donor-disjoint evaluation of cell embeddings.")
    ap.add_argument("table", help="CSV(.gz) with donor, study, label and one column per dimension")
    ap.add_argument("--external", default="S5", help="study held out from all fitting (default S5)")
    ap.add_argument("--out", help="write the JSON report here instead of stdout")
    args = ap.parse_args(argv)
    try:
        X, meta = read_table(args.table)
        report = evaluate(X, meta, args.external, progress=lambda s: print(s, file=sys.stderr))
    except (BenchError, FileNotFoundError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    text = json.dumps(report, indent=2)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(text)
    else:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
