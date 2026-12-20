"""Checks for the pairs of prediction categories of the same cells in two runs
(paper/scripts/methods.py): every cell type weighs the same, whatever its number of cells.

Run with pytest, or directly in the evaluation environment:
python paper/tests/test_category_transitions.py
"""
import sys
from math import isclose
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "paper" / "scripts"))
from methods import ANSWER_TYPES, category_transitions  # noqa: E402

CELLS = ["c1", "c2", "c3", "c4"]
TRUE = ["A", "A", "A", "B"]


def _run(categories):
    return pd.DataFrame({"true_label": TRUE, "lineage": categories}, index=CELLS)


def test_each_cell_type_weighs_the_same():
    shares = category_transitions(_run(["exact", "exact", "other", "none"]),
                                  _run(["exact", "coarser", "other", "other"]))
    assert len(shares) == len(ANSWER_TYPES) ** 2
    expected = {("exact", "exact"): 1 / 6, ("exact", "coarser"): 1 / 6,
                ("other", "other"): 1 / 6, ("none", "other"): 1 / 2}
    for pair, share in shares.items():
        assert isclose(share, expected.get(pair, 0.0)), pair
    assert isclose(shares.sum(), 1.0)


def test_the_runs_must_hold_the_same_cells():
    other_cells = _run(["exact"] * 4).set_axis(["c1", "c2", "c3", "c5"])
    try:
        category_transitions(_run(["exact"] * 4), other_cells)
    except AssertionError:
        return
    raise AssertionError("runs of different cells must not be compared")


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
            print(f"ok  {name}")
