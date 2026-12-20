"""Prediction categories: where a prediction sits in the Cell Ontology relative to the true cell
type (``CellTaxonomy.lineage``)."""
import pandas as pd

# Label and colour of every category, in the order of the plots.
CATEGORY_STYLE = {
    "exact": ("exact type", "#1b7837"),
    "coarser": ("coarser, specific\n(e.g. T cell)", "#7fbf7b"),
    "broad": ("coarser, broad\n(e.g. neuron)", "#d9f0d3"),
    "finer": ("finer", "#c2a5cf"),
    "other": ("another cell type", "#bababa"),
    "none": ("no usable prediction", "#ffffff"),
}
CATEGORIES = list(CATEGORY_STYLE)


def cell_categories(tables):
    """Per cell of a run that ``evaluate.score_run`` scored (its ``tables``): the true and the
    predicted cell type after the curated mapping and the prediction category (``lineage``)."""
    cells = tables["frame"].rename(columns={"true_labels": "true_label",
                                            "predicted_labels": "predicted_label"})
    return cells[["cell_id", "true_label", "predicted_label"]].merge(
        tables["pairs"][["true_label", "predicted_label", "lineage"]], how="left",
        validate="many_to_one")


def category_transitions(a, b):
    """Shares of the cells per pair of prediction categories in runs ``a`` and ``b`` of the same
    cells (``cell_categories`` indexed by cell), averaged over true types."""
    j = a.join(b, lsuffix="_a", rsuffix="_b", how="inner")
    assert len(j) == len(a) == len(b) and (j["true_label_a"] == j["true_label_b"]).all()
    weight = 1 / (j.groupby("true_label_a")["true_label_a"].transform("size")
                  * j["true_label_a"].nunique())
    full = pd.MultiIndex.from_product([CATEGORIES, CATEGORIES],
                                      names=["category_a", "category_b"])
    return weight.groupby([j["lineage_a"], j["lineage_b"]]).sum().reindex(full, fill_value=0.0)
