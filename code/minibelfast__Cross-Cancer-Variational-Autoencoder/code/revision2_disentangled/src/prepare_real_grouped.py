"""Create and verify fixed donor-aware real-data partitions."""
import argparse
from pathlib import Path

import anndata as ad

from real_common import real_input, save_split

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
OLD = BASE / "revision1_final" / "real50k"
NEW = BASE / "revision2_disentangled" / "real"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("cohort", choices=["validation", "discovery"])
    p.add_argument("--seed", type=int, default=0)
    args = p.parse_args()
    a = ad.read_h5ad(real_input(args.cohort), backed="r")
    out = NEW / args.cohort / f"donor_split_seed_{args.seed}"
    _, assignments = save_split(a, args.cohort, out, args.seed)
    print((out / "split_summary.json").read_text())
    print(assignments.groupby(["partition", "Cancer_Type"])["Donor"].nunique().to_string())


if __name__ == "__main__":
    main()
