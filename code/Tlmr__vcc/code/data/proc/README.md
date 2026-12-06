# data/proc — processed matrices

Not versioned (gitignored). Regenerate with `python -m src.stage0`.

## `{K562,RPE1}_replogle2022.npz`

Source: Replogle et al. 2022 pseudobulk h5ad (`data/raw/replogle2022/`),
gene axis canonicalized to `data/raw/context_A.h5ad`'s 18,533-gene
`var_names` order (unmeasured/unmatched genes are `NaN`, not zero — check
`expressed_mask` before using a column). See `src/stage0.py` and
`reports/gates.md` / `reports/id_mapping.md` for construction details and
caveats (notably: pseudobulk is per guide/target, not per gem_group).

| key | shape | meaning |
|---|---|---|
| `gene_ids` | `(18533,)` str | canonical gene axis, same order as `context_{A,B,C}.h5ad` |
| `Y_pert` | `(n_pert, 18533)` float32 | log2((mean UMI/cell + 1) / (NTC-train-baseline + 1)) per real knockdown perturbation; `NaN` where gene unmatched |
| `pert_target_gene` | `(n_pert,)` str | knocked-down gene symbol for each `Y_pert` row |
| `n_cells` | `(n_pert,)` float32 | filtered cell count backing each pseudobulk row — feed into `row_weights()` |
| `kd_efficiency` | `(n_pert,)` float32 | `clip(1 - residual_fraction, 0, 1)` — feed into `row_weights()` |
| `residual_fraction` | `(n_pert,)` float32 | raw `fold_expr` from Replogle (fraction of target gene's own expression remaining after knockdown; not clipped, can exceed 1 for noisy/failed knockdowns) |
| `target_silent` | `(n_pert,)` bool | target gene not expressed in this line (`control_expr < 0.05`) -- true response is zero, so these rows are an empirical noise floor for Stage 1's analytic ridge lambda, not excluded from `Y_pert` |
| `ntc_var` | `(18533,)` float32 | per-gene variance across the NTC *train* pool (raw expression space, not logFC) — feed into `col_weights()` |
| `expressed_mask` | `(18533,)` bool | gene both present in the challenge panel and marked `in_matrix` by Replogle's own QC |
| `Y_ntc_heldout` | `(n_ntc_heldout, 18533)` float32 | same logFC transform applied to NTC rows *not* used to build the baseline — reserved for GATE 0 / leakage checks, never for training |

## `network/`

Regenerate with `python -m src.stage1`.

- `omnipath_signalling.parquet`, `dorothea.parquet`, `enzsub.parquet`,
  `complexes.parquet` — the four OmniPath layers, kept separate exactly as
  the plan specifies (never merged on disk). Directed/signed columns
  (`is_directed`, `consensus_stimulation`, `consensus_inhibition`, etc.) are
  preserved here for Stage 4's reweighting even though Stage 1's combined
  graph treats every layer as plain unsigned/undirected edges.
- `heat_kernel_p300_t1.npz` — `X` `(17100, 300)` float32 (leading heat-kernel
  eigenvectors, `p=300`, `t=1`, L2-row-normalised) and `gene_ids` (matching
  node order), computed on the largest connected component of the combined
  graph. Load through `src/features/network_diffusion.py`'s `build(gene_ids)`
  rather than directly — it aligns to an arbitrary gene list and zero-fills
  genes absent from the graph (or from the giant component — a node can
  exist in the full graph but still get a zero row here if it sits in a
  small disconnected fragment; see `reports/gates.md` Stage 1 for the one
  observed case).
