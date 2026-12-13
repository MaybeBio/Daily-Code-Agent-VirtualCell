

This page documents the residual genetic-interaction (GI) evaluation layer of EMBER — the machinery in `ember/eval/gi_residual.py` that converts raw signed-qGI regression predictions from the gene-pair MLP probe into main-effect-corrected, hub-robust ranking metrics. It explains *why* the residual correction exists, how the two-way additive decomposition is computed, how the three scoring arms are labeled, how the degree-matched balanced AUROC controls for degree confounds, and how everything wires into the evaluation pipeline. The upstream probe architecture itself is covered in [Gene-Pair MLP Probes](13-gene-pair-mlp-probes); the fold/split design it operates on is covered in [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits).

Sources: [gi_residual.py](ember/eval/gi_residual.py#L1-L31), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L1-L28)

## Why Raw Predictions Fail: The Main-Effect Confound

The genetic-interaction task trains the MLP probe on **signed quantitative genetic interaction (qGI)** with MSE loss over `[library || query]` concatenated embeddings: negative qGI means synthetic lethality, positive qGI means buffering. The structural problem is that a regression model which can only capture additive per-gene effects will still achieve low MSE by memorizing each gene's main effect — and when those raw predictions (`y_prob` in `*_mlp_preds.csv`) are ranked, a "hub" library gene with a large main effect appears to interact with *everything*, inflating apparent performance without any real interaction signal. The GI residual layer exists precisely to strip these main effects out of the predictions before ranking, so the metric isolates the *interaction component* the model has actually learned.

Sources: [gi_residual.py](ember/eval/gi_residual.py#L1-L12), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L1-L7)

## The Two-Way Additive Residual

The correction is a classic two-way additive decomposition applied **within each fold's test set**. For predictions `y_prob(i, j)` over library gene `i` and query gene `j`:

```
r_lib[i]   = mean_j y_prob(i, j)
r_query[j] = mean_i y_prob(i, j)
R_ij       = y_prob(i, j) - r_lib[i] - r_query[j] + grand_mean
```

Conceptually, `r_lib` absorbs the library gene's average predicted effect across all its query partners, `r_query` absorbs the query gene's, and adding the grand mean back re-centers the residual so `R` is a pure second-order (interaction) deviation. Computing this **per fold** on the test predictions — rather than globally — keeps the correction consistent with the fold's own held-out library genes and avoids cross-fold distribution mixing. The implementation is a three-line `groupby.transform('mean')` in `two_way_residual()`, so the decomposition is exact and differentiable-free, requiring no model access.

```mermaid
flowchart TB
    subgraph IN["Per-fold test predictions"]
        P["y_prob(i, j) — signed qGI prediction for pair (library i, query j)"]
    end
    subgraph DECOMP["Two-way additive decomposition (within the fold)"]
        RL["r_lib(i) = mean over queries"]
        RQ["r_query(j) = mean over libraries"]
        GM["grand mean"]
        R["R(i,j) = y_prob − r_lib − r_query + grand_mean"]
    end
    subgraph ARMS["Arm scores derived from R"]
        ANY["ANY → |R|"]
        NEG["NEG → −R"]
        POS["POS → +R"]
    end
    P --> RL --> R
    P --> RQ --> R
    P --> GM --> R
    R --> ANY & NEG & POS
```

Sources: [gi_residual.py](ember/eval/gi_residual.py#L75-L81), [gi_residual.py](ember/eval/gi_residual.py#L207-L219)

## Label Arms and Scoring Subsets

Ground-truth labels are built from the task CSV's `qGI` (signed interaction score) and `FDR` (significance) columns using thresholds shared with the probe trainer: **`POS_QGI = 0.3`**, **`POS_FDR = 0.1`**, **`NEG_QGI = 0.05`**, **`NEG_FDR = 0.5`**. Three scoring arms are evaluated, all against the same pool of **confident-zero negatives** (`|qGI| < 0.05` *and* `FDR > 0.5`). Pairs that are neither significant positives nor confident zeros — the ambiguous middle ground — are excluded from the primary AUPRC/AUROC computation entirely, which prevents noisy labels from contaminating the ranking comparison.

| Arm | Positives | Score (residual) | Score (raw ablation) | Biological meaning |
|---|---|---|---|---|
| `any` | any significant GI: `|qGI| > 0.3` & `FDR < 0.1` | `|R|` | `|y_prob|` | interaction of either sign |
| `neg` | synthetic lethal: `qGI < −0.3` & `FDR < 0.1` | `−R` | `−y_prob` | deleterious combination |
| `pos` | buffering: `qGI > +0.3` & `FDR < 0.1` | `+R` | `+y_prob` | compensatory combination |
| negatives (all arms) | confident zero: `|qGI| < 0.05` & `FDR > 0.5` | — | — | no interaction, high-confidence |

Note the deliberate symmetry: the negative arm reuses the `POS_QGI` magnitude threshold (`qgi < -POS_QGI`), so `any` is exactly the union of `neg` and `pos`. For each arm, `analyze_fold()` reports residual AUPRC/AUROC at natural prevalence (`{arm}_auprc`, `{arm}_auroc`) **and** the identical metrics on the raw uncorrected prediction (`{arm}_raw_auprc`, `{arm}_raw_auroc`). The raw pair is not redundancy — it is a built-in ablation that quantifies, per fold, how much of the probe's apparent ranking skill is genuine interaction signal versus main-effect leakage.

| Metric family | Input score | Answers the question | Read it as |
|---|---|---|---|
| `{arm}_auprc` / `{arm}_auroc` | residual `R` (or sign-flipped/abs) | Can the model rank *interactions* after main-effect removal? | headline metric |
| `{arm}_raw_auprc` / `{arm}_raw_auroc` | raw `y_prob` | How much score was pure per-gene main effect? | ablation / diagnostic |
| `{arm}_bal_auroc` / `{arm}_bal_raw_auroc` | both | Are results robust to prevalence and gene-degree confounds? | robustness check |

Sources: [gi_residual.py](ember/eval/gi_residual.py#L42-L55), [gi_residual.py](ember/eval/gi_residual.py#L62-L72), [gi_residual.py](ember/eval/gi_residual.py#L218-L231)

## Degree-Matched Balanced AUROC

Natural-prevalence AUPRC on an imbalanced GI atlas is dominated by class imbalance, and AUROC can be silently inflated by gene "hubness": a high-degree library gene has more chances to produce true positives, and predictions anchored on popular queries are easier to rank. The balanced AUROC addresses both. It is **query-anchored** — every positive is paired with a negative of the *same* query gene, which cancels query hubness by construction — and **library-degree-matched** — the chosen negative's library gene has the closest number of significant partners (its atlas degree) to the positive's, removing the remaining library-hub confound.

The library degree itself is computed by `arm_library_degree()` from the *full ground-truth atlas* (`qGI`/`FDR` over the whole task CSV, not just the fold's test rows) as the per-arm count of significant partners per library gene. The docstring is explicit that this is a **design quantity used only to build fair evaluation negatives — it is never fed to the model**, so there is no label leakage into training or prediction.

The matching procedure (`balanced_auroc()` + `_match_negatives_one_draw()`) runs a greedy 1:1 assignment without replacement: positives are visited in random order, each takes the available confident-zero partner of its query with minimum `|degree gap|`, ties are broken randomly, and used negatives are removed from the pool. Because there are typically more matchings than one fair draw, the procedure repeats **`N_BAL_DRAWS = 20` times** with the fixed seed `BAL_SEED = 12345` and reports the mean AUROC over draws — averaging de-noises the tie-breaking noise. If a query has fewer zero candidates than positives, positives are subsampled to match (a rare branch); arms with no positives or no negatives return `NaN` rather than a fabricated score.

```mermaid
flowchart TB
    S["For each query gene q"] --> A["positives of q under the arm's label mask"]
    S --> B["confident-zero negatives of q"]
    A --> D["Repeat N_BAL_DRAWS = 20 times (seed 12345)"]
    B --> D
    D --> M["Greedy 1:1 degree match, no replacement:<br/>positive ↔ nearest-atlas-degree zero<br/>(random positive order, random tie-break)"]
    M --> AU["AUROC on matched 1:1 labels<br/>residual score and raw score both recorded"]
    AU --> AVG["nanmean across draws → {arm}_bal_auroc, {arm}_bal_raw_auroc"]
```

Sources: [gi_residual.py](ember/eval/gi_residual.py#L101-L114), [gi_residual.py](ember/eval/gi_residual.py#L123-L138), [gi_residual.py](ember/eval/gi_residual.py#L141-L200)

## Validation-Time Residual Criterion: `residual_auprc_any`

The residual idea is not only a post-hoc metric — it also drives **model selection**. When `val_selection_criteria: residual_auprc_any` is set (as it is for this task), the sweep and early-stopping loop inside `train_model()` scores each epoch's validation predictions with `residual_auprc_any()` from `ember/eval/pairs.py`: the same two-way additive residual is computed on the val predictions via a vectorized `np.bincount` group-mean, then `|R|` is scored with `average_precision_score` against the ANY-arm labels. Because this runs every epoch of every sweep combination, the numpy reimplementation avoids pandas `groupby` overhead.

Two integration details matter for advanced users. First, `run_fold()` constructs a `val_residual_ctx` dict — library ids, query ids, qGI, FDR — **aligned to `df_val` row order, which equals `X_val` order, which equals the unshuffled val loader order**; if `residual_fdr_col` (default `'FDR'`) or any required column is missing from the dataframe, the fold fails fast with an explicit error. Second, if either label class is empty on the val split, the criterion returns `NaN`, and the trainer's strict `val_score > best + tol` comparison treats `NaN` as "never an improvement" — so a degenerate val split silently degrades to no early stopping rather than crashing.

| Concern | Validation side (`pairs.py`) | Test side (`gi_residual.py`) |
|---|---|---|
| Function | `residual_auprc_any()` | `two_way_residual()` + `analyze_fold()` |
| Implementation | vectorized `np.bincount` group means | pandas `groupby.transform('mean')` |
| Scope | ANY arm only, AUPRC only | all three arms, AUPRC + AUROC + raw + balanced |
| Frequency | every epoch, every sweep combo | once per fold after testing |
| Failure mode | returns `NaN` → no improvement | `NaN` per metric, run continues |

> [!TIP]
> The threshold constants are duplicated by design: `RESID_*` in `pairs.py` and `POS_*`/`NEG_*` in `gi_residual.py` carry a source-level comment requiring them to match ("MUST match"). If you ever change one, change both — a mismatch would make model selection optimize a different labeling scheme than the one the reported test metrics use, silently degrading comparability.

Sources: [pairs.py](ember/eval/pairs.py#L132-L170), [pairs.py](ember/eval/pairs.py#L201-L208), [pairs.py](ember/eval/pairs.py#L248-L270), [pairs.py](ember/eval/pairs.py#L363-L380), [gi_residual.py](ember/eval/gi_residual.py#L42-L46)

## Pipeline Integration and Module Interaction

The full flow is orchestrated by `evaluate.py`, which dispatches configs with `evaluator: pairs` to `ember.eval.run_pairs.run()`. Per fold, `run_pairs` filters rows whose genes lack embeddings, trains/sweeps the MLP via `run_fold()` (using the residual validation criterion above), and appends test predictions to `*_mlp_preds.csv` with a `source` column: `'model'` for genuinely predicted rows and `'imputed'` for test pairs re-scored at the training base rate so every embedding is evaluated on the same test set. After summary and preds are saved, the residual metrics run conditionally: `task_type == 'regression' and cfg.residual_metrics` triggers an import of `ember.eval.gi_residual.run`, passing the full preds frame, the task dataframe, and `lib_col=gene_columns[0]`, `query_col=gene_columns[1]` (i.e., `library_gene`, `query_gene` for this task).

```mermaid
flowchart LR
    CFG["configs/eval/genetic_interaction.yaml<br/>(evaluator: pairs, residual_metrics: true)"] --> EV["evaluate.py"]
    EV --> RP["ember.eval.run_pairs.run()"]
    RP -->|"per fold × sweep"| PF["ember.eval.pairs.run_fold()"]
    PF -->|"val_residual_ctx every epoch"| RC["residual_auprc_any()<br/>(model selection + early stop)"]
    PF --> PR["{embed}_mlp_preds.csv<br/>source ∈ {model, imputed}"]
    DS["gi_dataset.csv<br/>qGI, FDR (library, query)"] --> GR
    PR --> GR["ember.eval.gi_residual.run()"]
    GR --> OUT["{embed}_mlp_residual_metrics.csv<br/>per-fold rows + mean/std"]
```

A critical hygiene rule lives in `gi_residual.run()`: **base-rate-imputed rows are dropped before anything else** — rows with `source != 'model'` (or, for legacy preds without a `source` column, pairs whose genes are absent from an optional `--embed-path` pickle; if neither signal exists the run warns and proceeds unfiltered). The module docstring states the invariant plainly: *"a constant must never enter r_lib / r_query"* — an imputed row is a constant equal to the training mean, and feeding it into the group means would bias the additive decomposition toward that constant and distort every residual downstream. After filtering, predictions are joined to `qGI`/`FDR` on the unique `(library, query)` key, rows without labels are dropped, and `analyze_fold()` runs per fold with folds iterated in numeric order. Results accumulate into a per-fold metrics frame plus `mean` and `std` rows (population std, `ddof=0`), written to `{embed_name}_mlp_residual_metrics.csv` and echoed to stdout via the canonical `METRIC_COLS` ordering.

> [!TIP]
> The residual metrics are fully recomputable offline from any preds file — `python -m ember.eval.gi_residual --preds results/<embed>_mlp_preds.csv --dataset tasks/genetic-interaction/gi_dataset.csv` — with no model or GPU required. This is the intended workflow for re-scoring baseline embeddings or auditing older runs; the default output path is derived by rewriting `_preds.csv` → `_residual_metrics.csv` next to the input.

Sources: [run_pairs.py](ember/eval/run_pairs.py#L218-L229), [run_pairs.py](ember/eval/run_pairs.py#L291-L297), [gi_residual.py](ember/eval/gi_residual.py#L253-L325), [gi_residual.py](ember/eval/gi_residual.py#L328-L342), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L20-L21)

## Output Contract: `*_mlp_residual_metrics.csv`

One row per fold plus `mean`/`std` aggregate rows. Beyond the arm metrics, each fold row also carries `resid_mean` and `resid_std` (mean and spread of the residual itself — a useful sanity check that the decomposition is centered) and per-arm row counts (`{arm}_n`, `{arm}_n_pos`, `{arm}_bal_n_pos`) documenting how many test pairs entered each comparison.

| Column(s) | Meaning |
|---|---|
| `pearson`, `spearman`, `mse` | raw regression quality of `y_prob` vs `qGI` (uncorrected) |
| `{arm}_auprc` / `{arm}_auroc` | main-effect-corrected ranking at natural prevalence |
| `{arm}_raw_auprc` / `{arm}_raw_auroc` | same scoring on raw `y_prob` (no residual) |
| `{arm}_bal_auroc` / `{arm}_bal_raw_auroc` | degree-matched, query-anchored balanced AUROC (mean of 20 draws) |
| `resid_mean`, `resid_std` | centering/spread of the residual within the fold |
| `{arm}_n`, `{arm}_n_pos`, `{arm}_bal_n_pos` | row counts: labeled subset size, positives, matched positives |

The console summary mirrors exactly the `METRIC_COLS` tuple (`pearson, spearman, mse` + 18 arm metrics), so a log grep gives you the mean ± std table without opening the CSV. Both `binary_metrics()` and the balanced scorer return `NaN` when a class is absent, and the constant-prediction guard in `regression_metrics()` returns `NaN` Pearson/Spearman but still reports MSE when prediction variance collapses below `1e-12` — degenerate embeddings therefore produce visible, interpretable `NaN`s instead of crashing the batch comparison across embeddings.

Sources: [gi_residual.py](ember/eval/gi_residual.py#L53-L55), [gi_residual.py](ember/eval/gi_residual.py#L83-L94), [gi_residual.py](ember/eval/gi_residual.py#L207-L238), [gi_residual.py](ember/eval/gi_residual.py#L319-L325)

## Configuration Reference

Everything is controlled from `configs/eval/genetic_interaction.yaml` (task directory `tasks/genetic-interaction`, dataset `gi_dataset.csv`, HAP1 cell-line-specific embeddings via `ct_specific: true`). Splits `split_1..split_10` hold out **library genes** per fold — every library gene is in exactly one of train/val/test, so each test pair involves a library gene the model never saw; the query gene may be seen. The architecture is `MLPConcat` with `hidden_dim: 256`, `n_layers: 4`, concat fusion, trained up to 200 epochs with patience 10 — and deliberately **no `optimizer` key**, meaning Adam (unlike the pert-response tasks which use AdamW).

| Config key | Value | Effect on residual metrics |
|---|---|---|
| `task_type: regression` + `label_col: qGI` | — | enables the signed-qGI path; classification tasks never trigger it |
| `gene_columns: [library_gene, query_gene]` | order matters | column 0 → `lib_col`, column 1 → `query_col`; `MLPConcat` flattens to `[lib ‖ query]` |
| `val_selection_criteria: residual_auprc_any` | — | sweep/early-stopping maximize ANY-arm residual AUPRC on val |
| `residual_fdr_col: FDR` | default `'FDR'` | significance column used for arm labels at both val and test time |
| `residual_metrics: true` | — | triggers `gi_residual.run()` after preds are saved |
| `missing_gene_strategy: filter` | — | missing-gene test rows get base-rate `y_prob` with `source: imputed`, then are dropped by the residual layer |
| `sweep` | lr `{1e-3, 1e-4}` × wd `{0.0, 0.01}` | 4 combinations per fold, each selected on residual AUPRC |

The companion shell script `scripts/run_genetic_interaction.sh` wraps multi-embedding runs with resume support (an embedding is skipped once its summary contains `split_10`) and notes that residual GI metrics land next to the summary as `<embed_name>_mlp_residual_metrics.csv`.

Sources: [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L8-L23), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L38-L68), [run_genetic_interaction.sh](scripts/run_genetic_interaction.sh#L16-L24), [run_pairs.py](ember/eval/run_pairs.py#L119-L132)

## Invariants and Testing

The system is pinned by an end-to-end regression test, `test_regression_with_residual_metrics` in `tests/test_eval_pairs.py`. The fixture constructs a synthetic GI dataset with a clean bimodal label structure — strong interactions (`|qGI| ∈ [0.35, 1.0]` with `FDR ∈ [0, 0.05]`) versus confident zeros (`|qGI| ≤ 0.04` with `FDR ∈ [0.6, 1.0]`) — deliberately straddling the residual thresholds, then runs the *entire* `run_pairs` pipeline (nested embeddings, two folds, sweep, `residual_auprc_any` selection, `residual_metrics: true`). The assertions check the output contract directly: the residual CSV contains exactly the fold rows `split_1, split_2, mean, std`; the key columns (`any_auprc`, `any_auroc`, `neg_auprc`, `pos_auprc`, `any_bal_auroc`, `any_raw_auprc`) are present; and the mean-row `any_auprc` is non-null, proving the residual computation produced a finite AUPRC on both folds.

For behavioral invariants worth keeping in mind when extending this code: (1) the constants-in-sync rule between `pairs.py` and `gi_residual.py`; (2) imputed-row exclusion from the decomposition; (3) within-fold computation of `r_lib`/`r_query`; (4) fixed `BAL_SEED` so balanced AUROCs are comparable across embeddings and runs; and (5) `NaN`-safe degradation at every scoring boundary (empty classes, constant predictions, unlabeled rows). Together these make the residual layer safe to run unattended over many embeddings — the failure modes surface as `NaN` cells and warning lines rather than exceptions, and the broader reproducibility story is covered in [Testing and Reproducibility](19-testing-and-reproducibility).

Sources: [tests/test_eval_pairs.py](tests/test_eval_pairs.py#L55-L64), [tests/test_eval_pairs.py](tests/test_eval_pairs.py#L109-L133), [gi_residual.py](ember/eval/gi_residual.py#L26-L31), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L42-L62)

## Where to Go Next

To understand the MLP probe that produces the `y_prob` column these metrics correct — including `MLPConcat`, the sweep mechanics, and the `source` column contract — read [Gene-Pair MLP Probes](13-gene-pair-mlp-probes). For how the library-gene hold-out splits in `gi_dataset.csv` are constructed and why unseen-library evaluation is the hard-but-honest setting, see [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits). The sibling evaluation pattern for single-perturbation response (DeepSet regression over drug embeddings, sharing the same `run_pairs`-style orchestration) is documented in [Drug Response DeepSet Regression](14-drug-response-deepset-regression), and the pickle format your custom embeddings must satisfy before entering this pipeline is specified in [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models).