"""Break a predictions CSV down by sample, so one patient cannot hide another.

Cells from the same patient are not independent. A score over all cells can
be carried by one large sample; this table shows every sample on its own.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from c2s_biliary.labels import TRUTH_TO_COARSE, coarse_from_prediction
from c2s_biliary.prompts import clean_answer


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, required=True)
    args = parser.parse_args()

    table = pd.read_csv(args.predictions, keep_default_na=False, dtype=str)
    table["answer"] = table["answer"].map(clean_answer)
    table["true"] = table["cell_type"].map(TRUTH_TO_COARSE)
    table["hit"] = table["true"] == table["answer"].map(coarse_from_prediction)
    table["strict_hit"] = table["true"] == table["answer"].map(
        lambda answer: coarse_from_prediction(answer, strict=True)
    )

    keys = ["cancer_type", "sample"] + (["tissue"] if "tissue" in table else [])
    by_sample = table.groupby(keys).agg(
        cells=("hit", "size"), accuracy=("hit", "mean"), strict_accuracy=("strict_hit", "mean")
    )
    out = args.predictions.with_name(args.predictions.stem + "_by_sample.csv")
    by_sample.round(4).to_csv(out)
    print(by_sample.round(3).to_string())
    print()
    spread = by_sample.groupby("cancer_type").agg(
        samples=("cells", "size"),
        cells=("cells", "sum"),
        lowest=("accuracy", "min"),
        median=("accuracy", "median"),
        highest=("accuracy", "max"),
        strict_lowest=("strict_accuracy", "min"),
        strict_median=("strict_accuracy", "median"),
        strict_highest=("strict_accuracy", "max"),
    )
    print(spread.round(3).to_string())
    print(f"\nWrote {out}")


if __name__ == "__main__":
    main()
