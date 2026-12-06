# CS-CORE

Cell-type-specific co-expression estimated directly from each dataset's UMI counts; the non-foundation-model baseline.
Nothing is downloaded or stored here: CS-CORE is computed on the fly by `eval/pert_val.py`.

**Package:** <https://github.com/ChangSuBiostats/CS-CORE_python> (commit `a0ff49d`), installed by `environment.yml`
(`from CSCORE import CSCORE`).

**Input cells:** raw UMI counts on the dataset's HVG panel, with sequencing depth as a covariate.
- Default: the dataset's non-targeting control cells (every cell for GO-only datasets).
- Datasets without an in-memory adapter: control cells read from `data/<ds>/sceptre_input/`, with the
  full-transcriptome depth `response_depth_user`.
- `--subsample=<N>`: the control cells of `data/<ds>/subsample_<N>/`, i.e. the cells the contextual models saw.

**Output:** `CSCORE(adata, genes)` returns three gene x gene matrices: the co-expression estimate, its test
statistic and p-value. Genes whose estimates are all NaN are dropped.

**Sources in `eval/pert_val.py`:**

| Source | Edge score | Arm |
|---|---|---|
| `CSCORE` | co-expression estimate, used directly | both (in the glasso arm its rows are the gene vectors) |
| `CSCORE_cos` | cosine between two genes' co-expression profiles | `--coexpression` |
| `CSCORE_stat` | test statistic (signed), used directly | `--coexpression` |
| `CSCORE_p` | 1 − p-value (unsigned) | `--coexpression` |

Results are written to `CSCORE*/results1/` at the repo root.
