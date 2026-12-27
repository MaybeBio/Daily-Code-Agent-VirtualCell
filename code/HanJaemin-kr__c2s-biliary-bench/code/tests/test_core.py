import gzip

import numpy as np
import pandas as pd
import pytest
from scipy import io, sparse

from c2s_biliary import geo, labels, metrics
from c2s_biliary.prompts import ANSWER_PREFIX, cell_type_prompt, clean_answer
from c2s_biliary.select import select_cells
from c2s_biliary.sentences import cell_sentences

GENES = ["A", "B", "C", "D"]


def test_sentence_orders_by_expression_and_drops_zeros():
    X = np.array([[1, 5, 0, 3], [0, 0, 0, 0]])
    assert cell_sentences(X, GENES) == [["B", "D", "A"], []]


def test_sentence_is_the_same_for_sparse_input_and_after_log1p():
    X = np.array([[1.0, 5.0, 0.0, 3.0], [7.0, 0.0, 2.0, 9.0]])
    expected = cell_sentences(X, GENES)
    assert cell_sentences(sparse.csr_matrix(X), GENES) == expected
    assert cell_sentences(np.log1p(X / X.sum(axis=1, keepdims=True) * 1e4), GENES) == expected


def test_sentence_truncates_and_breaks_ties_by_column_order():
    X = np.array([[2, 2, 2, 9]])
    assert cell_sentences(X, GENES, n_genes=3) == [["D", "A", "B"]]


def test_sentence_rejects_wrong_gene_count():
    with pytest.raises(ValueError):
        cell_sentences(np.ones((1, 3)), GENES)


def test_prompt_matches_model_card_format():
    prompt = cell_type_prompt(["MALAT1", "B2M", "ACTB"])
    assert prompt == (
        "The following is a list of 3 gene names ordered by descending expression level "
        "in a Homo sapiens cell. Your task is to give the cell type which this cell "
        "belongs to based on its gene expression.\n"
        "Cell sentence: MALAT1 B2M ACTB.\n"
        "The cell type corresponding to these genes is:"
    )
    assert prompt.endswith(ANSWER_PREFIX)


def test_prompt_rejects_empty_cell():
    with pytest.raises(ValueError):
        cell_type_prompt([])


@pytest.mark.parametrize(
    "raw, cleaned",
    [
        (" T cell.\nextra text", "T cell"),
        ("macrophage", "macrophage"),
        ("", ""),
        ("endothelial cell of vascular tree.<ctrl100>", "endothelial cell of vascular tree"),
        ("B cell.<ctrl100>\nmore", "B cell"),
    ],
)
def test_clean_answer(raw, cleaned):
    assert clean_answer(raw) == cleaned


@pytest.mark.parametrize(
    "answer, expected",
    [
        ("CD8-positive, alpha-beta T cell", labels.T_NK),
        ("natural killer cell", labels.T_NK),
        ("B cell", labels.B_CELL),
        ("plasma cell", labels.B_CELL),
        ("plasmacytoid dendritic cell", labels.MYELOID),
        ("Kupffer cell", labels.MYELOID),
        ("hepatic stellate cell", labels.STROMAL),
        ("fibroblast", labels.STROMAL),
        ("endothelial cell of hepatic sinusoid", labels.ENDOTHELIAL),
        ("epithelial cell", labels.EPITHELIAL),
        ("malignant cell", labels.EPITHELIAL),
        ("cholangiocyte", labels.EPITHELIAL),
        ("hepatocyte", labels.EPITHELIAL),
        ("enterocyte", labels.EPITHELIAL),
        ("basal cell", labels.EPITHELIAL),
        ("progenitor cell", labels.EPITHELIAL),
        ("mononuclear phagocyte", labels.MYELOID),
        ("mural cell", labels.STROMAL),
        ("stem cell", labels.OTHER),
        ("erythrocyte", labels.OTHER),
        ("", labels.OTHER),
    ],
)
def test_coarse_from_prediction(answer, expected):
    assert labels.coarse_from_prediction(answer) == expected


def test_strict_scoring_does_not_credit_answers_without_a_lineage():
    assert labels.coarse_from_prediction("progenitor cell", strict=True) == labels.OTHER
    assert labels.coarse_from_prediction("Progenitor cell ", strict=True) == labels.OTHER
    assert labels.coarse_from_prediction("hepatocyte", strict=True) == labels.EPITHELIAL


def test_every_dataset_label_maps_to_a_coarse_class():
    assert set(labels.GSE125449_TO_COARSE.values()) == set(labels.COARSE_CLASSES)


def test_metrics_on_a_hand_checked_example():
    truth = ["a", "a", "a", "b"]
    pred = ["a", "a", "b", "b"]
    scores = metrics.summary(truth, pred)
    assert scores["accuracy"] == pytest.approx(0.75)
    table = metrics.per_class(truth, pred)
    assert table.loc["a", "recall"] == pytest.approx(2 / 3)
    assert table.loc["a", "precision"] == pytest.approx(1.0)
    assert table.loc["b", "precision"] == pytest.approx(0.5)
    assert scores["macro_f1"] == pytest.approx((0.8 + 2 / 3) / 2)
    assert metrics.confusion(truth, pred).loc["a", "b"] == 1


def test_metrics_score_zero_for_a_class_never_predicted():
    table = metrics.per_class(["a", "b"], ["a", "other"])
    assert table.loc["b", "f1"] == 0.0


def _write_fake_set(directory, set_name, sample):
    """Three cells x two genes in the GEO file layout (matrix is genes x cells)."""
    genes_by_cells = sparse.coo_matrix(np.array([[1, 0, 4], [0, 2, 5]]))
    prefix = directory / f"GSE125449_{set_name}_"
    with gzip.open(f"{prefix}matrix.mtx.gz", "wb") as handle:
        io.mmwrite(handle, genes_by_cells)
    pd.DataFrame([["ENSG1", "G1"], ["ENSG2", "G2"]]).to_csv(
        f"{prefix}genes.tsv.gz", sep="\t", header=False, index=False
    )
    pd.DataFrame(["AAA-1", "CCC-1", "GGG-1"]).to_csv(
        f"{prefix}barcodes.tsv.gz", sep="\t", header=False, index=False
    )
    # deliberately in a different order from barcodes.tsv
    pd.DataFrame(
        {
            "Sample": [sample] * 3,
            "Cell Barcode": ["GGG-1", "AAA-1", "CCC-1"],
            "Type": ["TAM", "CAF", "T cell"],
        }
    ).to_csv(f"{prefix}samples.txt.gz", sep="\t", index=False)


def test_geo_load_aligns_labels_and_orientation(tmp_path):
    _write_fake_set(tmp_path, "Set1", "S09_P04_LCP25")
    _write_fake_set(tmp_path, "Set2", "S16_P10_LCP18")

    adata = geo.load(tmp_path)

    assert adata.shape == (6, 2)
    assert adata.obs.loc["Set1_AAA-1", "cell_type"] == "CAF"
    assert adata.obs.loc["Set1_GGG-1", "cell_type"] == "TAM"
    assert adata.obs.loc["Set1_AAA-1", "cancer_type"] == geo.ICCA
    assert adata.obs.loc["Set2_AAA-1", "cancer_type"] == geo.HCC
    assert adata.var["symbol"].tolist() == ["G1", "G2"]
    assert adata["Set1_GGG-1"].X.toarray().tolist() == [[4, 5]]
    assert cell_sentences(adata["Set1_GGG-1"].X, adata.var["symbol"].tolist()) == [["G2", "G1"]]


def test_geo_load_rejects_unknown_sample(tmp_path):
    _write_fake_set(tmp_path, "Set1", "not_a_real_sample")
    with pytest.raises(ValueError, match="known cancer type"):
        geo.load_set(tmp_path, "Set1")


def _obs():
    rows = []
    for cancer in ("iCCA", "HCC"):
        for cell_type, count in (("T cell", 5), ("CAF", 2), ("unclassified", 3)):
            for i in range(count):
                rows.append({"cancer_type": cancer, "cell_type": cell_type, "sample": "s"})
    table = pd.DataFrame(rows)
    table.index = [f"cell{i:02d}" for i in range(len(table))]
    table["cell_type"] = table["cell_type"].astype("category")  # as read from .h5ad
    return table


def test_select_cells_caps_each_type_and_keeps_all_columns():
    picked = select_cells(_obs(), cancer_type="iCCA", max_per_type=3, seed=0)
    assert list(picked.columns) == ["cancer_type", "cell_type", "sample"]
    assert picked["cell_type"].value_counts().to_dict().get("T cell") == 3
    assert (picked["cell_type"] == "CAF").sum() == 2
    assert "unclassified" not in set(picked["cell_type"])
    assert set(picked["cancer_type"]) == {"iCCA"}
    assert picked.loc[picked.index[0], "cell_type"] in ("T cell", "CAF")


def test_select_cells_is_repeatable_and_zero_keeps_everything():
    first = select_cells(_obs(), max_per_type=3, seed=1)
    again = select_cells(_obs(), max_per_type=3, seed=1)
    assert list(first.index) == list(again.index)
    assert len(select_cells(_obs(), cancer_type="all", max_per_type=0)) == 14


def test_select_cells_per_sample_keeps_every_sample():
    obs = _obs()
    obs["sample"] = ["a", "b"] * (len(obs) // 2)
    picked = select_cells(obs, cancer_type="all", max_per_type=1, per_sample=True)
    assert set(picked["sample"]) == {"a", "b"}
    assert picked.groupby(["sample", "cell_type"], observed=True).size().max() == 1


def test_coarse_class_names_are_valid_truth_labels():
    for name in labels.COARSE_CLASSES:
        assert labels.TRUTH_TO_COARSE[name] == name
    assert labels.TRUTH_TO_COARSE["TAM"] == labels.MYELOID
    assert "unassigned" not in labels.TRUTH_TO_COARSE


def _write_fake_gse201425(directory):
    from c2s_biliary import gse201425

    genes_by_cells = sparse.coo_matrix(np.array([[1, 0, 4], [0, 2, 5]]))
    for gsm, prefix, *_ in gse201425.SAMPLES:
        base = directory / f"{gsm}_{prefix}_"
        with gzip.open(f"{base}matrix.mtx.gz", "wb") as handle:
            io.mmwrite(handle, genes_by_cells)
        pd.DataFrame([["ENSG1", "G1", "Gene Expression"], ["ENSG2", "G2", "Gene Expression"]]).to_csv(
            f"{base}features.tsv.gz", sep="\t", header=False, index=False
        )
        pd.DataFrame(["AAA-1", "CCC-1", "GGG-1"]).to_csv(
            f"{base}barcodes.tsv.gz", sep="\t", header=False, index=False
        )


def test_gse201425_load_has_sixteen_samples_and_patient_metadata(tmp_path):
    from c2s_biliary import gse201425

    _write_fake_gse201425(tmp_path)
    adata = gse201425.load(tmp_path)

    assert adata.shape == (48, 2)
    assert adata.obs["sample"].nunique() == 16
    assert adata.obs.groupby("cancer_type")["patient"].nunique().to_dict() == {
        "GBC": 2,
        "dCCA": 1,
        "iCCA": 2,
    }
    cell = adata.obs.loc["GSM6063524_GGG-1"]
    assert (cell["cancer_type"], cell["tissue"], cell["patient"]) == ("GBC", "primary tumour", "230723")
    assert adata["GSM6063524_GGG-1"].X.toarray().tolist() == [[4, 5]]
    assert adata.var["symbol"].tolist() == ["G1", "G2"]


def test_assign_clusters_needs_a_clear_winner():
    from c2s_biliary import reference

    names = [name for group in reference.SIGNATURES.values() for name in group]
    rows = {
        "clear T": {"T cell": 2.0},
        "plasma": {"plasma cell": 1.5, "B cell": 0.1},
        "tie": {"T cell": 1.0, "monocyte/macrophage": 0.9},
        "weak": {"endothelial cell": 0.1},
        "blood": {"red blood cell": 3.0},
    }
    table = pd.DataFrame(
        [{"cells": 10, **{name: rows[key].get(name, -0.2) for name in names}} for key in rows],
        index=list(rows),
    )
    assigned = reference.assign_clusters(table)["label"].to_dict()
    assert assigned == {
        "clear T": labels.T_NK,
        "plasma": labels.B_CELL,
        "tie": reference.UNASSIGNED,
        "weak": reference.UNASSIGNED,
        "blood": reference.NOT_SCORED,
    }


def test_quality_filter_drops_empty_and_mitochondrial_cells():
    import anndata as ad

    from c2s_biliary import reference

    n_genes = 300
    X = np.zeros((3, n_genes))
    X[0, :250] = 1  # good cell
    X[1, :50] = 1  # too few genes
    X[2, :250] = 1
    X[2, 299] = 500  # mostly mitochondrial
    var = pd.DataFrame({"symbol": [f"G{i}" for i in range(n_genes - 1)] + ["MT-CO1"]})
    var.index = var["symbol"]
    adata = ad.AnnData(X=sparse.csr_matrix(X), var=var, obs=pd.DataFrame(index=["good", "few", "mito"]))
    assert list(reference.quality_filter(adata).obs_names) == ["good"]


def test_pancreatic_and_tuft_answers_are_epithelial():
    assert labels.coarse_from_prediction("pancreatic acinar cell") == labels.EPITHELIAL
    assert labels.coarse_from_prediction("intestinal tuft cell") == labels.EPITHELIAL
