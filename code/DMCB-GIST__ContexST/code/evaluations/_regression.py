"""
    liver_sample     within-slice 7:1:2 split                = 1
    liver_cross      2 directions (D0_DY1 <-> D0_DT2)         = 2
    liver_genepred   3 LOO slides x mask tags (grouped call)  = 6 -> HEG, HVG

Usage:
    python evaluations/_regression.py
    python evaluations/_regression.py --model cellplm_pe
    python evaluations/_regression.py --model stofm --only liver_cross
"""
from __future__ import annotations

import argparse
import os
import sys
import traceback
from typing import Callable, Dict, List, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from _common import (
    run_liver_sample,
    run_liver_cross,
    run_liver_genepred_all,
    LIVER_CROSS_TRAIN,
    LIVER_CROSS_TEST,
)


MODELS: List[str] = ["cellplm_pe", "nicheformer", "geneformer", "stofm"]

Task = Tuple[str, str, Callable[[], object]]


def build_tasks(model: str) -> List[Task]:
    tasks: List[Task] = []

    tasks.append(
        ("liver_sample", "within-slice", lambda: run_liver_sample(model=model))
    )

    for tr, te, name in (
        (LIVER_CROSS_TRAIN, LIVER_CROSS_TEST, "dy1_to_dt2"),
        (LIVER_CROSS_TEST, LIVER_CROSS_TRAIN, "dt2_to_dy1"),
    ):
        tasks.append(
            (
                "liver_cross",
                name,
                lambda tr=tr, te=te, name=name: run_liver_cross(
                    model=model,
                    train_stem=tr,
                    test_stem=te,
                    task_name=f"liver_cross_{name}",
                ),
            )
        )

    tasks.append(
        ("liver_genepred", "loo_all_masks", lambda: run_liver_genepred_all(model=model))
    )

    return tasks


def run_regression(model: str, only: List[str] | None = None) -> Dict[str, str]:
    tasks = build_tasks(model)
    if only:
        only_set = set(only)
        tasks = [t for t in tasks if t[0] in only_set]

    results: Dict[str, str] = {}
    print(f"\nregression suite | model={model} | {len(tasks)} tasks")
    for family, label, thunk in tasks:
        key = f"{family}:{label}"
        print(f"\nrunning [{key}]")
        results[key] = "SKIPPED (not yet implemented)"

    return results


def main() -> None:
    ap = argparse.ArgumentParser(description="Run the regression eval suite.")
    ap.add_argument(
        "--model",
        default=None,
        help="single model string; omit to run every model in MODELS",
    )
    ap.add_argument(
        "--only",
        default=None,
        help="comma-separated task families to keep, e.g. "
        "liver_sample,liver_cross,liver_genepred",
    )
    args = ap.parse_args()

    models = [args.model] if args.model else MODELS
    only = [f.strip() for f in args.only.split(",")] if args.only else None

    all_results: Dict[str, Dict[str, str]] = {}
    for m in models:
        all_results[m] = run_regression(m, only=only)

    for m, res in all_results.items():
        n_ok = sum(1 for v in res.values() if v == "ok")
        print(f"{m}: {n_ok}/{len(res)} ok")
        for k, v in res.items():
            if v != "ok":
                print(f"[--] {k}: {v}")


if __name__ == "__main__":
    main()
