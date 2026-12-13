"""Checks that the stored result tables give the tables, figures and numbers printed in the report.

Needs only the repository (no data, embeddings or GPU). Run from the repository root:
    .venv/bin/python tests/test_report_numbers.py        (or: python -m pytest tests, if pytest is installed)
"""
import filecmp
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)

# every result table that the report reads, through make_tables.py, make_figures.py or a number in the text
RESULT_TABLES = [
    "results/probe_results.csv", "results_bmmc/probe_results.csv", "results/lodo_layers.csv", "results/lodo_layers_tests.csv",
    "results/lodo_protein.csv", "results/lodo_protein_tests.csv", "results/lodo_protein_by_type.csv",
    "results/strong_baselines.csv", "results/strong_baselines_diffs.csv", "results_bmmc/strong_baselines.csv",
    "results_bmmc/strong_baselines_diffs.csv", "results/embedding_table.csv", "results/ablation_probes.csv",
    "results/label_efficiency.csv", "results_bmmc/label_efficiency.csv", "results/cross_model_refs.csv",
    "results/cross_model_layers.csv", "results/protein_per_marker.csv", "results/protein_clone_reliability.csv",
    "results/hierarchy_saturation.csv", "results/thinning.csv", "results/erasure.csv", "results/thin_projection.csv",
    "results/token_alignment.csv", "results/exit_policy_curves.csv", "results/exit_risk_control.csv",
    "results/input_length_probes.csv", "results/speed.csv", "results/fidelity.csv", "results/scgpt_seeds_probes.csv",
    "results/paired_bootstrap.csv", "results/data_summary.csv",
]
# text: last layer minus PCA-768+D on within-type protein r, fixed split, linear probes
TEXT_D = {"results": {"geneformer": .027, "uce33": .017, "scgpt": -.015},
          "results_bmmc": {"geneformer": .031, "scgpt": .019, "uce33": .015}}
# text: paired bootstrap differences on the fixed split, cell-type macro-F1 (dataset, compared representations, printed)
TEXT_PAIRED = [("results", "scgpt_mean_L12", "base_pca50", (-.077, -.099, -.053)),
               ("results", "base_scvi30_donor", "base_scvi30", (.012, -.014, .045)),
               ("results", "geneformer_mean_L12", "base_scvi30", (.035, .006, .077)),
               ("results", "geneformer_mean_L12", "base_scvi30_donor", (.023, -.010, .058)),
               ("results_bmmc", "scgpt_mean_L12", "base_scvi30", (-.022, -.056, -.007)),
               ("results_bmmc", "scgpt_mean_L12", "base_scvi30_donor", (-.018, -.042, .008))]


def close(value, printed, digits=3):
    """A stored value matches a printed one if it rounds to it; ties may round either way."""
    return abs(value - printed) <= 0.5 * 10 ** -digits + 1e-9


def test_scripts_compile():
    files = [p for d in ["src", "tests"] for p in Path(d).glob("*.py")]
    assert files
    for p in files:
        compile(p.read_text(), str(p), "exec")  # syntax only, nothing is imported or run


def test_result_tables_exist():
    missing = [f for f in RESULT_TABLES if not Path(f).exists()]
    assert not missing, missing


def test_tables():
    """report/tables/*.tex and the interval extents in the captions are what the stored results give."""
    r = subprocess.run([sys.executable, "src/make_tables.py", "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr


def test_figures():
    """make_figures.py redraws every figure of report/figs byte for byte from the stored results."""
    with tempfile.TemporaryDirectory() as out:
        r = subprocess.run([sys.executable, "src/make_figures.py", "--outdir", out], capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        figs = sorted(Path("report/figs").glob("fig_*.pdf"))
        assert len(figs) == 8 and sorted(Path(out).glob("fig_*.pdf"))
        differ = [f.name for f in figs if not filecmp.cmp(f, Path(out) / f.name, shallow=False)]
        assert not differ, differ


def test_text_numbers():
    for root, printed in TEXT_D.items():
        d = pd.read_csv(f"{root}/strong_baselines_diffs.csv")
        d = d[(d.versus == "pca768_all+D (linear)") & (d.metric == "protein_resid_r")].set_index("model")
        for m, v in printed.items():
            assert close(d.loc[m, "diff"], v), (root, m)
            if root == "results_bmmc":  # report: all lower interval limits above 0.01
                assert d.loc[m, "ci_lo"] > 0.01, m
    t = pd.read_csv("results/lodo_protein_tests.csv")
    t = t[t.target == "resid_l2"].set_index(["model", "versus"])
    for m in ["geneformer", "uce33"]:  # report: positive in all eight donors against PCA-768+D
        assert t.loc[(m, "pca768_all+rnacov"), "n_donors_positive"] == 8, m
    w = pd.read_csv("results/protein_per_marker.csv").pivot(index="protein", columns="rep", values="r")
    assert len(w) == 224 and round(100 * (w.geneformer_last > w.pca50).mean()) == 83  # "83% of the 224 proteins"
    # the two cross-validation runs share folds and probes: "scores computed by both runs agree to within 1e-6"
    a = pd.read_csv("results/lodo_layers.csv")
    a = a[a.layer == a.groupby("model").layer.transform("max")].set_index(["model", "donor"]).protein_resid_r
    b = pd.read_csv("results/lodo_protein.csv").query("target == 'resid_l2'").set_index(["rep", "donor"]).r
    shared = a.index.intersection(b.index)
    assert len(shared) == 8 * 5 and (a[shared] - b[shared]).abs().max() < 1e-6


def test_paired_bootstrap_claims():
    d = pd.read_csv("results/paired_bootstrap.csv")
    cell = d[(d.task == "celltype_l2")]
    for root, a, b, printed in TEXT_PAIRED:
        q = cell[(cell.dataset == root) & (cell.a == a) & (cell.b == b)].iloc[0]
        assert all(close(v, p) for v, p in zip([q["diff"], q.ci_lo, q.ci_hi], printed)), (root, a, b)
    # "no layer of any model is significantly above the strongest standard baseline of each dataset"
    assert (cell[cell.comparison == "layer - strongest baseline"].ci_lo <= 0).all()
    # "in bone marrow Geneformer's last layer is not significantly above its layer 0"
    q = cell[(cell.dataset == "results_bmmc") & (cell.a == "geneformer_mean_L12") & (cell.b == "geneformer_mean_L0")].iloc[0]
    assert q.ci_lo <= 0
    # the layer chosen on validation cells: never significantly better by over 0.006 on biological targets (mean
    # pooling); in blood better than the last by 0.018 to 0.027 for donor identity and at most 0.006 on Table 1 targets
    best = d[(d.comparison == "best layer - last layer") & (d.pooling == "mean")]
    bio = best[best.task.isin(["celltype_l2", "protein_resid"])]
    assert bio[bio.ci_lo > 0]["diff"].max() <= 0.006
    blood = best[best.dataset == "results"]
    donor = blood[blood.task == "donor"]["diff"]
    assert close(donor.min(), .018) and close(donor.max(), .027) and (blood[blood.task == "donor"].ci_lo > 0).all()
    assert blood[blood.task != "donor"]["diff"].max() <= 0.006
    # "every protein and depth comparison [with scVI] keeps its sign and significance in both datasets"
    q = d[(d.pooling == "mean") & d.task.isin(["protein_resid", "log_ncounts"])
          & d.comparison.isin(["last layer - scvi30", "last layer - scvi30_donor"])]
    sig = (q.ci_lo > 0) | (q.ci_hi < 0)
    assert sig.all() and (q.groupby(["dataset", "model", "task"])["diff"].apply(lambda x: (x > 0).nunique()) == 1).all()


def test_data_summary():
    s = pd.read_csv("results/data_summary.csv").set_index(["dataset", "quantity"]).value
    assert (s[("blood", "cells, train")], s[("blood", "cells, val")], s[("blood", "cells, test_id")],
            s[("blood", "cells, test_ood")]) == (30072, 3740, 3688, 12500)
    assert (s[("bone marrow", "cells, train")], s[("bone marrow", "cells, val")], s[("bone marrow", "cells, test_id")]) \
        == (24042, 3007, 2951)
    assert [s[("blood", f"cell types, celltype.{l}")] for l in ["l1", "l2", "l3"]] == [8, 31, 58]
    assert s[("bone marrow", "cell types, celltype.l2")] == 45 and s[("bone marrow", "cell types, celltype.l2, held-out cells")] == 40
    assert close(s[("blood", "donor majority-class rate, test_id")], .18, 2)
    assert close(s[("bone marrow", "donor majority-class rate, test_id")], .16, 2)
    knockout = s[[q for q in s.index if q[1].startswith("knockout")]]
    assert len(knockout) == 12 and (knockout > 0.9999).all()  # "the cosine ... is above 0.9999"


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
