"""Regression checks for global and per-drug attribution gene selection."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from scripts.graph_gen import plot_moa_shap_heatmap as heatmap


def test_selection_preserves_drug_specific_genes_and_deduplicates():
    absolute = {
        # Gene 0 is consistently high; genes 1 and 2 are drug-specific peaks.
        "A549": np.array([[8.0, 10.0, 0.0], [8.0, 0.0, 10.0], [8.0, 0.0, 10.0]]),
        "K562": np.array([[1.0, 0.0, 20.0], [1.0, 0.0, 20.0], [np.nan] * 3]),
    }
    global_genes = heatmap.select_genes(absolute, 1)
    per_drug_genes = heatmap.select_genes(absolute, 1, "per_drug")
    np.testing.assert_array_equal(global_genes["A549"], [0])
    np.testing.assert_array_equal(per_drug_genes["A549"], [1, 2])
    np.testing.assert_array_equal(per_drug_genes["K562"], [2])
    # Missing groups add no genes; requesting more than available adds no duplicates.
    selected = heatmap.select_genes(absolute, 10, "per_drug")
    assert set(selected["A549"]) == {0, 1, 2}
    assert len(selected["A549"]) == 3


def test_selection_flags_are_exclusive_and_default_to_global():
    assert heatmap.parse_args([]).gene_selection == "global"
    assert heatmap.parse_args(["--global-drug-selection"]).gene_selection == "global"
    assert heatmap.parse_args(["--per-drug-selection"]).gene_selection == "per_drug"
    with pytest.raises(SystemExit):
        heatmap.parse_args(["--global-drug-selection", "--per-drug-selection"])
    with pytest.raises(SystemExit):
        heatmap.parse_args(["--top-n", "0"])


def test_per_drug_output_separates_cell_lines_and_keeps_other_drugs_values(
    tmp_path, monkeypatch
):
    genes = np.array(["shared", "specific_a", "specific_b"])
    # A549 selects two distinct genes. K562 selects the same gene for both drugs.
    for name, scores in [
        ("Drug A", [[8.0, 10.0, 0.0], [1.0, 0.0, 20.0]]),
        ("Drug B", [[8.0, 2.0, 10.0], [1.0, 0.0, 20.0]]),
    ]:
        np.savez(
            tmp_path / f"shap_{name}.npz",
            perturbation=np.array([name] * 2),
            ig_scores=np.array(scores),
            gene_names=genes,
            cell_line=["A549", "K562"],
        )
    moa = tmp_path / "moa.csv"
    pd.DataFrame(
        {
            "drug": ["Drug A", "Drug B"],
            "moa_class": ["other"] * 2,
            "moa_subclass": ["other"] * 2,
            "primary_target": ["unknown"] * 2,
        }
    ).to_csv(moa, index=False)
    saved = []

    def check_plot(fig, output_dir, stem):
        panels = {
            ax.get_title(): ax for ax in fig.axes if ax.get_title() in {"A549", "K562"}
        }
        expected = {
            "moa_shap_heatmap": {"A549": 1, "K562": 1},
            "moa_shap_heatmap_per_drug_A549": {"A549": 2},
            "moa_shap_heatmap_per_drug_K562": {"K562": 1},
        }[stem]
        assert set(panels) == set(expected)
        for line, n_genes in expected.items():
            assert panels[line].images[0].get_array().shape == (2, n_genes)
            assert len(panels[line].get_xticklabels()) == n_genes
            np.testing.assert_allclose(panels[line].get_xlim(), [-0.5, n_genes - 0.5])
        fig.canvas.draw()
        saved.append(stem)
        plt.close(fig)

    monkeypatch.setattr(heatmap, "save_fig", check_plot)
    base_args = ["--shap-dir", str(tmp_path), "--moa-csv", str(moa), "--top-n", "1"]
    original_parse = heatmap.parse_args
    for flag in ["--global-drug-selection", "--per-drug-selection"]:
        monkeypatch.setattr(
            heatmap, "parse_args", lambda flag=flag: original_parse(base_args + [flag])
        )
        heatmap.main()

    assert saved == [
        "moa_shap_heatmap",
        "moa_shap_heatmap_per_drug_A549",
        "moa_shap_heatmap_per_drug_K562",
    ]
    assert (tmp_path / "moa_shap_values.csv").exists()
    plotted = pd.read_csv(tmp_path / "moa_shap_values_per_drug.csv")
    assert len(plotted) == 6  # two drugs * (two A549 genes + one K562 gene)
    other_drug_value = plotted[
        (plotted.drug == "Drug B")
        & (plotted.cell_line == "A549")
        & (plotted.gene == "specific_a")
    ].iloc[0]
    assert other_drug_value.mean_ig == 2
    assert other_drug_value.mean_ig_plotted == 0.1
    # Normalisation uses the strongest score across ALL genes and both cell lines.
    peak = plotted[
        (plotted.drug == "Drug A")
        & (plotted.cell_line == "A549")
        & (plotted.gene == "specific_a")
    ].iloc[0]
    assert peak.mean_ig_plotted == 0.5  # 10 / 20, not 10 / 10
