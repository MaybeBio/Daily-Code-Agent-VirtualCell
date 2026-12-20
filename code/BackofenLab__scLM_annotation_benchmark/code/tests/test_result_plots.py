"""Checks for the flows between the prediction categories (bin/aggregate.py) and the plots of a
benchmark run (bin/plot_results.py).

Run with pytest, or directly in the evaluation environment: python tests/test_result_plots.py
"""
import sys
from math import isclose
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import plot_results  # noqa: E402
from aggregate import category_flows  # noqa: E402

RUNS = {"m_unconstrained": ["coarser", "coarser", "other", "exact"],
        "m_constrained": ["exact", "coarser", "other", "exact"],
        "only_constrained": ["exact"] * 4}


def _scored(folder):
    """Per-cell tables of RUNS in ``folder``, as evaluate.py writes them, and their results."""
    runs = []
    for model, categories in RUNS.items():
        path = folder / f"{model}.json"
        pd.DataFrame({"cell_id": list("abcd"), "true_label": ["A", "A", "B", "B"],
                      "lineage": categories}).to_csv(folder / f"{model}_cells.csv", index=False)
        runs.append((path, {"dataset": "toy", "model": model, "subset_size": 4}))
    return runs


def test_flows_cover_the_methods_with_both_settings(tmp_path):
    flows = category_flows(_scored(tmp_path))
    assert set(flows["method"]) == {"m"}
    share = flows.set_index(["without_list", "with_list"])["share"]
    assert isclose(share.sum(), 1.0)
    assert isclose(share["coarser", "exact"], 0.25) and isclose(share["exact", "exact"], 0.25)


def test_method_with_different_cells_per_setting_has_no_flows(tmp_path):
    runs = _scored(tmp_path)
    cells = pd.read_csv(tmp_path / "m_constrained_cells.csv")
    cells.iloc[:3].to_csv(tmp_path / "m_constrained_cells.csv", index=False)
    assert category_flows(runs) is None


def test_plots_are_written(tmp_path, monkeypatch):
    category_flows(_scored(tmp_path)).to_csv(tmp_path / "category_flows.csv", index=False)
    pd.DataFrame({"dataset": "toy", "subset_size": 4, "model": [*RUNS, "random_stratified"],
                  "balanced_accuracy": [0.5, 0.75, 1.0, 0.25]}).to_csv(
        tmp_path / "benchmark_metrics.csv", index=False)
    pd.DataFrame({"model": ["m_constrained", "only_constrained"], "category": [1, "NA"]}).to_csv(
        tmp_path / "run_categories.csv", index=False)
    monkeypatch.setattr(sys, "argv", ["plot_results.py", "--input",
                                      str(tmp_path / "benchmark_metrics.csv"), "--output",
                                      str(tmp_path / "plots")])
    plot_results.main()
    for name in ("runs_balanced_accuracy", "list_effect_balanced_accuracy", "category_flows"):
        assert (tmp_path / "plots" / f"{name}_sub4.pdf").exists()


if __name__ == "__main__":
    import pytest
    raise SystemExit(pytest.main([__file__, "-q"]))
