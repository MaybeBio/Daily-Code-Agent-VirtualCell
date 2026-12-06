"""Checks that the stored result tables give the numbers printed in the report.

Needs only results/ and results_bmmc/ (no data, embeddings or GPU). Run from scfm_probe/:
    .venv/bin/python tests/test_report_numbers.py        (or: python -m pytest tests, if pytest is installed)
"""
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)

# every result table that make_tables.py and make_figures.py read
REPORT_INPUTS = [
    "results/probe_results.csv", "results_bmmc/probe_results.csv", "results/lodo_tuned.csv", "results/lodo_tuned_tests.csv",
    "results/protein_lodo.csv", "results/protein_lodo_tests.csv", "results/protein_lodo_by_type.csv",
    "results/strong_baselines.csv", "results/strong_baselines_diffs.csv", "results_bmmc/strong_baselines.csv",
    "results_bmmc/strong_baselines_diffs.csv", "results/embedding_table.csv", "results/ablation_probes.csv",
    "results/label_efficiency.csv", "results_bmmc/label_efficiency.csv", "results/cross_model_refs.csv",
    "results/cross_model_layers.csv", "results/protein_per_marker.csv", "results/protein_clone_reliability.csv",
    "results/hierarchy_saturation.csv", "results/thinning.csv", "results/erasure.csv", "results/thin_projection.csv",
    "results/token_alignment.csv", "results/exit_policy_curves.csv", "results/exit_risk_control.csv",
    "results/input_length_probes.csv", "results/speed.csv", "results/fidelity.csv", "results/scgpt_seeds_probes.csv",
]
# text: last layer minus PCA-768+D on within-type protein r, fixed split, linear probes
TEXT_D = {"results": {"geneformer": .027, "uce33": .017, "scgpt": -.015},
          "results_bmmc": {"geneformer": .031, "scgpt": .019, "uce33": .015}}


def close(value, printed):
    """A stored value matches a printed one if it rounds to it (3 decimals); ties may round either way."""
    return abs(value - printed) <= 0.0005 + 1e-9


def test_scripts_compile():
    files = [p for d in ["src", "tests"] for p in Path(d).glob("*.py")]
    assert files
    for p in files:
        compile(p.read_text(), str(p), "exec")  # syntax only, nothing is imported or run


def test_report_inputs_exist():
    missing = [f for f in REPORT_INPUTS if not Path(f).exists()]
    assert not missing, missing


def test_tables():
    """report/tables/*.tex and the interval extents in the captions are what the stored results give."""
    r = subprocess.run([sys.executable, "src/make_tables.py", "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr


def test_text_numbers():
    for root, printed in TEXT_D.items():
        d = pd.read_csv(f"{root}/strong_baselines_diffs.csv")
        d = d[(d.versus == "pca768_all+D (linear)") & (d.metric == "protein_resid_r")].set_index("model")
        for m, v in printed.items():
            assert close(d.loc[m, "diff"], v), (root, m)
            if root == "results_bmmc":  # report: all lower interval limits above 0.01
                assert d.loc[m, "ci_lo"] > 0.01, m
    t = pd.read_csv("results/protein_lodo_tests.csv")
    t = t[t.target == "resid_l2"].set_index(["model", "versus"])
    for m in ["geneformer", "uce33"]:  # report: positive in all eight donors against PCA-768+D
        assert t.loc[(m, "pca768_all+rnacov"), "n_donors_positive"] == 8, m
    w = pd.read_csv("results/protein_per_marker.csv").pivot(index="protein", columns="rep", values="r")
    assert len(w) == 224 and round(100 * (w.geneformer_last > w.pca50).mean()) == 83  # "83% of the 224 proteins"


if __name__ == "__main__":
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    failed = 0
    for name, f in tests:
        try:
            f()
            print("PASS", name)
        except Exception as e:  # report every failure, not only the first
            failed += 1
            print("FAIL", name, repr(e))
    print(f"{len(tests) - failed} passed, {failed} failed")
    sys.exit(1 if failed else 0)
