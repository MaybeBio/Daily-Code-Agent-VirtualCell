"""Z11: slim, committable export of the pseudobulk for Finn's circuit channel (src/70_circuit.py).

Inputs (gitignored, from src/20_pseudobulk.py):
  data/pseudobulk_logcpm.parquet  rows = group|sample (>= 10 cells), cols = Ensembl IDs, ln(CPM + 1)
  data/pseudobulk_meta.csv        pb_id, cell_type, condition, ...
  data/pct_expressing.parquet     rows = group, cols = Ensembl IDs (fraction of all cells of the group)

Outputs (committed):
  ref/pseudobulk_group_means.csv  one row per (cell_type group x condition), 12 x 3 = 36 rows.
                                  Columns: group, condition, n_samples, then one column per Ensembl ID.
                                  Value = mean ln(CPM + 1) across that group's samples in that condition.
  ref/pct_expressing_group.csv    12 rows (group), then one column per Ensembl ID: fraction of the
                                  group's cells (all conditions pooled) with >= 1 UMI.

Usage: python3 src/21_export_slim.py
"""
import pandas as pd

CONDITIONS = ["Healthy", "CD_uninflamed", "CD_inflamed"]


def main():
    logcpm = pd.read_parquet("data/pseudobulk_logcpm.parquet")
    meta = pd.read_csv("data/pseudobulk_meta.csv")
    pct = pd.read_parquet("data/pct_expressing.parquet")
    assert (logcpm.index == meta.pb_id).all(), "pseudobulk rows and meta out of order"
    assert (logcpm.columns == pct.columns).all(), "gene columns differ between parquets"

    key = [meta.cell_type.values, meta.condition.values]
    means = logcpm.groupby(key).mean()
    means.index.names = ["group", "condition"]
    n = meta.groupby(["cell_type", "condition"]).size().rename("n_samples")
    n.index.names = ["group", "condition"]
    means.insert(0, "n_samples", n.reindex(means.index).values)
    means = means.reset_index()
    means["condition"] = pd.Categorical(means.condition, CONDITIONS, ordered=True)
    means = means.sort_values(["group", "condition"]).reset_index(drop=True)

    groups = sorted(meta.cell_type.unique())
    assert len(groups) == 12, f"expected 12 groups, got {len(groups)}"
    assert len(means) == 36, f"expected 36 group x condition rows, got {len(means)}"
    assert sorted(pct.index) == groups, "pct_expressing groups differ from pseudobulk groups"

    means.to_csv("ref/pseudobulk_group_means.csv", index=False, float_format="%.5g")
    pct.loc[groups].rename_axis("group").to_csv("ref/pct_expressing_group.csv", float_format="%.5g")

    print(f"ref/pseudobulk_group_means.csv: {means.shape[0]} rows x {logcpm.shape[1]:,} genes")
    print(means.pivot(index="group", columns="condition", values="n_samples").to_string())
    print(f"ref/pct_expressing_group.csv: {len(groups)} rows x {pct.shape[1]:,} genes")


if __name__ == "__main__":
    main()
