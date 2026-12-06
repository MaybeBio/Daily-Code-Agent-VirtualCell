"""
msbrain        2 dirs x 3 levels   = 6 -> multi-granularity cell-type annotation
mouse_retina   2 directions        = 2 -> cell type annotation
mouse_iss      2 groups x 3 levels = 6 -> multi-granularity cell-type annotation
human_lung     3 test slides       = 3 -> niche-level prediction
human_bowel    2 directions        = 2 -> niche-level prediction
human_embryo   4 test sections     = 4 -> organ-level classification

Usage:
    python evaluations/_classification.py
    python evaluations/_classification.py --model cellplm_pe
    python evaluations/_classification.py --model stofm --only msbrain,mouse_retina
"""

from __future__ import annotations

import argparse
import os
import sys
import traceback
from typing import Callable, Dict, List, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from _common import (
    run_mouse_msbrain,
    run_mouse_retina,
    run_mouse_iss,
    run_human_lung,
    run_human_bowel,
    run_human_embryo,
)


MODELS: List[str] = ["cellplm_pe", "nicheformer", "geneformer", "stofm"]

LEVELS = ("easy", "medium", "hard")

HUMAN_LUNG_STEMS = (
    "nanostring_lung_annotated_Lung5_0",
    "nanostring_lung_annotated_Lung9_4",
    "nanostring_lung_annotated_Lung13",
)
HUMAN_EMBRYO_STEMS = (
    "STDS0000243_CS12-13_E2S3_HESTA",
    "STDS0000243_CS12-13_E2S4_HESTA",
    "STDS0000243_CS12-13_E2S5_HESTA",
    "STDS0000243_CS12-13_E2S6_HESTA",
)

Task = Tuple[str, str, Callable[[], object]]


def build_tasks(model: str) -> List[Task]:
    tasks: List[Task] = []

    for train_alias, test_alias in (
        ("msbrain_1_0", "msbrain_4_0"),
        ("msbrain_4_0", "msbrain_1_0"),
    ):
        for level in LEVELS:
            tasks.append(
                (
                    "msbrain",
                    f"{train_alias}->{test_alias}/{level}",
                    lambda tr=train_alias, te=test_alias, l=level: run_mouse_msbrain(
                        model=model, train_alias=tr, test_alias=te, level=l
                    ),
                )
            )

    for direction in ("tn_to_dv", "dv_to_tn"):
        tasks.append(
            (
                "mouse_retina",
                direction,
                lambda d=direction: run_mouse_retina(model=model, direction=d),
            )
        )

    for group in ("CNTRL", "EAE"):
        for level in LEVELS:
            tasks.append(
                (
                    "mouse_iss",
                    f"{group}/{level}",
                    lambda g=group, l=level: run_mouse_iss(
                        model=model, group=g, level=l
                    ),
                )
            )

    for stem in HUMAN_LUNG_STEMS:
        tasks.append(
            (
                "human_lung",
                stem,
                lambda s=stem: run_human_lung(model=model, test_stem=s),
            )
        )

    for direction in ("b_to_c", "c_to_b"):
        tasks.append(
            (
                "human_bowel",
                direction,
                lambda d=direction: run_human_bowel(model=model, direction=d),
            )
        )

    for stem in HUMAN_EMBRYO_STEMS:
        tasks.append(
            (
                "human_embryo",
                stem,
                lambda s=stem: run_human_embryo(model=model, test_stem=s),
            )
        )

    return tasks


def run_classification(model: str, only: List[str] | None = None) -> Dict[str, str]:
    tasks = build_tasks(model)
    if only:
        only_set = set(only)
        tasks = [t for t in tasks if t[0] in only_set]

    results: Dict[str, str] = {}
    print(
        f"\nclassification suite | model={model} | {len(tasks)} tasks"
    )
    for family, label, thunk in tasks:
        key = f"{family}:{label}"
        print(f"\nrunning [{key}]")
        results[key] = "SKIPPED (not yet implemented)"

    return results


def main() -> None:
    ap = argparse.ArgumentParser(description="Run the classification eval suite.")
    ap.add_argument(
        "--model",
        default=None,
        help="single model string; omit to run every model in MODELS",
    )
    ap.add_argument(
        "--only",
        default=None,
        help="comma-separated task families to keep, e.g. "
        "msbrain,mouse_retina,mouse_iss,human_lung,human_bowel,human_embryo",
    )
    args = ap.parse_args()

    models = [args.model] if args.model else MODELS
    only = [f.strip() for f in args.only.split(",")] if args.only else None

    all_results: Dict[str, Dict[str, str]] = {}
    for m in models:
        all_results[m] = run_classification(m, only=only)

    print("\nsummary")
    for m, res in all_results.items():
        n_ok = sum(1 for v in res.values() if v == "ok")
        print(f"{m}: {n_ok}/{len(res)} ok")
        for k, v in res.items():
            if v != "ok":
                print(f"[--] {k}: {v}")


if __name__ == "__main__":
    main()
