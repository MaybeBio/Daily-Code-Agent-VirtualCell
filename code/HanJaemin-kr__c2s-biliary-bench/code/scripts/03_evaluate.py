"""Score a predictions CSV against the authors' cell type labels."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from c2s_biliary import metrics
from c2s_biliary.labels import OTHER, TRUTH_TO_COARSE, coarse_from_prediction
from c2s_biliary.prompts import clean_answer


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, default=Path("results/predictions.csv"))
    args = parser.parse_args()

    table = pd.read_csv(args.predictions, keep_default_na=False)
    table["answer"] = table["answer"].map(clean_answer)
    table["true_class"] = table["cell_type"].map(TRUTH_TO_COARSE)
    table["predicted_class"] = table["answer"].map(coarse_from_prediction)
    table["predicted_strict"] = table["answer"].map(lambda a: coarse_from_prediction(a, strict=True))

    out_dir = args.predictions.parent
    stem = args.predictions.stem

    for cancer_type, group in table.groupby("cancer_type"):
        scores = metrics.summary(group["true_class"], group["predicted_class"])
        print(f"== {cancer_type}: {int(scores['cells'])} cells ==")
        strict = metrics.summary(group["true_class"], group["predicted_strict"])
        print(f"accuracy  {scores['accuracy']:.3f}   (strict {strict['accuracy']:.3f})")
        print(f"macro F1  {scores['macro_f1']:.3f}   (strict {strict['macro_f1']:.3f})")
        print(metrics.per_class(group["true_class"], group["predicted_class"]).round(3))
        print()
        metrics.per_class(group["true_class"], group["predicted_class"]).to_csv(
            out_dir / f"{stem}_{cancer_type}_per_class.csv"
        )
        metrics.confusion(group["true_class"], group["predicted_class"]).to_csv(
            out_dir / f"{stem}_{cancer_type}_confusion.csv"
        )

    # Raw answers per true class: read this to see what the model actually said
    # and to extend the keyword rules in labels.py.
    raw = (
        table.groupby(["cell_type", "answer", "predicted_class"])
        .size()
        .rename("cells")
        .reset_index()
        .sort_values(["cell_type", "cells"], ascending=[True, False])
    )
    raw.to_csv(out_dir / f"{stem}_raw_answers.csv", index=False)

    unmapped = int((table["predicted_class"] == OTHER).sum())
    print(f"{unmapped} of {len(table)} answers did not match any keyword rule ('{OTHER}').")
    print(f"See {out_dir / (stem + '_raw_answers.csv')} for the raw answers.")
    print("'strict' does not credit answers that name no lineage, such as 'progenitor cell'.")


if __name__ == "__main__":
    main()
