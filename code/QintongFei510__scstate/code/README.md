# scState

scState matches a user-provided 36-cell-type fold-change (FC) profile against 614 reference biological states using Spearman correlation, cosine similarity, and Fisher's exact test. This version requires precomputed FC values; it does not annotate raw single-cell data.

## 1. Installation

```bash
python -m pip install -r requirements.txt
```

Run all commands from the project root (containing `main/`, `data/`, and `examples/`).

## 2. Preparing input data

Use the 36 cell-type names in `data/cell_types_36.csv`. For each sample, calculate the proportion of each cell type; then average proportions separately for the case and matched-control groups and calculate:

$$
FC_i = \frac{\overline{p}_{\mathrm{case},i}+10^{-6}}{\overline{p}_{\mathrm{control},i}+10^{-6}}
$$

Provide **FC values** in `examples/example_query.csv`: one `query_id` column and 36 cell-type columns, with one query row. Names must match the canonical names. FC values must be finite and greater than zero.

The reference file `data/reference_states.csv` contains 10 metadata columns followed by 36 cell-type FC columns. Use matched controls within the same dataset when preparing FCs.

## 3. Running scState

```bash
# Default analysis
python -m main.cli --query examples/example_query.csv

# Top 20 inverse bridges with Spearman P <= 0.05
python -m main.cli --query examples/example_query.csv --mode inverse --pmax 0.05 --top 20
```

The program writes `scState_all_results.csv` (all reference comparisons) and `scState_ranked_bridges.csv` (filtered, ranked results). Results include Spearman rho and P value, cosine similarity of log2FC, Fisher odds ratio and P value, and bridge direction.

## 4. Parameters and customization

| Parameter | Default | Description |
|---|---|---|
| `--query` | Required | Input CSV with one 36-cell-type FC profile |
| `--cell-types` | `data/cell_types_36.csv` | Canonical cell-type names |
| `--reference` | `data/reference_states.csv` | Reference FC matrix |
| `--mode` | `all` | `all`, `positive`, or `inverse` |
| `--pmax` | `0.05` | Maximum unadjusted Spearman P value for ranked results (`<=`) |
| `--top` | No limit | Maximum number of ranked results |
| `--all-out` | `scState_all_results.csv` | Full results file |
| `--out` | `scState_ranked_bridges.csv` | Ranked results file |

The Fisher FC threshold is fixed at `1.3` in the current CLI workflow.

## Web server

http://www.cuilab.cn/scstate/

## Citation

Fei et al. Deciphering state bridges via a
single-cell large language model.
