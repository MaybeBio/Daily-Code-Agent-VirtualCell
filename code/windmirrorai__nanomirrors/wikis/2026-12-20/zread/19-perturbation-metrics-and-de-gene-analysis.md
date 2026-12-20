

Evaluation is where a perturbation response prediction (PRP) model proves or disproves its scientific value. This page documents nanomirrors' evaluation subsystem — a single, highly cohesive module at `src/nanomirrors/evaluation/perturbation_eval.py` (~820 lines) that reduces model predictions to **three orthogonal metric families**: *expression fidelity* (are per-gene values accurate?), *differential expression quality* (are biological signals recovered?), and *perturbation structure* (is the geometry of the perturbation landscape preserved?). Everything is orchestrated by one public entry point, `compute_perturbation_metrics`, exported from the package's `__init__`.

A key architectural constraint shapes the whole design: **metrics are computed per condition** — a condition being the combination of one perturbation and its covariates (e.g., batch, cell line) — then macro-averaged across conditions. This avoids the classic pitfall of averaging over highly imbalanced perturbation groups where popular perturbations dominate the score.

Sources: [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L1-L11), [__init__.py](/src/nanomirrors/evaluation/__init__.py#L1-L5)

## Evaluation Pipeline Architecture

The public API `compute_perturbation_metrics(preds, gts, perturbations, covariates, ctrl_adata, ...)` takes flat, cell-aligned arrays: predictions and ground truth of shape `(n_cells, n_genes)`, a perturbation label per cell, a dict of covariate lists per cell, and the control-cell `AnnData` that anchors every delta computation. Internally it follows a strict five-stage flow, visualized below:

```mermaid
flowchart TD
    A["preds, gts, perturbations, covariates"] --> B["_group_results_by_condition<br/>dict condition -> cell matrix"]
    B --> C["Remove control-labeled conditions"]
    C --> D["compute_expression_fidelity_metrics_by_group<br/>mse_all_genes, pearson_delta_*, energy_distance"]
    C --> E["compute_differential_expression_metrics_by_group<br/>deg_overlap, logfc_spearman, direction_agreement"]
    C --> F["compute_structure_metrics<br/>cds, global_distance_spearman, mAP@k"]
    D --> G["NaN-safe macro-average per family"]
    E --> G
    F --> H["Structure metrics returned as scalars"]
    G --> I["return {expression, differential_expression, perturbation_discrimination}"]
    H --> I
```

The first stage is **condition grouping**: `_group_results_by_condition` builds a string key of the form `perturbation:{value};{cov_k}:{cov_v};...` for every cell, then stacks cell matrices per key. Note that the docstring in the code describes `_` separators, but the implementation uses semicolons and colons — the implementation is authoritative, because downstream DE lookups parse exactly this `key:value;...` format. Control-labeled conditions are then explicitly dropped (anything containing the substring `"control"`), so control cells participate only as the reference baseline, never as evaluated targets.

Sources: [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L737-L763), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L13-L62), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L755-L757)

## The Condition-Key Contract and Control Anchoring

Because all three metric families need to (a) find ground-truth DE results for a condition and (b) select the matching control cells, the condition string is treated as a **structured contract**, not an opaque label. Two helper functions decode it:

`get_de_results_by_condition` reads pre-computed ground-truth DE results from `adata.uns["de"]["results"]` — a DataFrame with per-condition rows produced upstream in the published `processed.h5ad` datasets (e.g., `adamson2016` from the `windmirror/perturb_datasets` Hub repo). It splits the condition string on `;` and `:`, builds a boolean mask over all DE rows by conjunction (`&`) of `key == value` equality tests, then splits the result into *all* DE genes and *significant* DE genes at `pvals_adj < fdr` (default 0.05).

`get_ctrl_adata_by_covariates_in_condition` performs the analogous lookup against `ctrl_adata.obs`, but deliberately **skips the `perturbation` key** — control cells by definition carry no perturbation, so only covariates (batch, cell line, …) are used to filter the baseline population. This is the mechanism that makes delta computations covariate-aware rather than assuming one global control pool.

Sources: [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L64-L100), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L143-L172), [load.py](/src/nanomirrors/data/load.py#L7-L12)

> [!TIP]
> The `perturbation` key exclusion in `get_ctrl_adata_by_covariates_in_condition` is what allows combinatorial perturbations (e.g., `geneA+geneB`, per the `COMBO_SEP` convention in the schema) to reuse covariate-matched control cells. If you extend evaluation to datasets with per-perturbation matched controls stored differently, this is the single function to modify.

Sources: [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L160-L170), [schema.py](/src/nanomirrors/data/schema.py#L14-L16)

## Family 1: Expression Fidelity Metrics

`compute_expression_fidelity_metrics_by_group` answers the question: *how accurately are expression values themselves reproduced?* Per condition, it first computes matched control means (`ctrl_mean_by_condition`), then forms **delta vectors** — `preds_delta = preds.mean(axis=0) − ctrl_mean` and the same for ground truth. Deltas, not absolute expression, are the biologically meaningful quantity: a model that copies the control profile scores high on absolute correlation but zero on delta correlation, so the delta formulation is deliberately discriminating.

| Metric | Scope | Computation | Interpretation |
|---|---|---|---|
| `mse_all_genes` | all genes | cell-wise MSE, then mean | raw reconstruction accuracy |
| `pearson_delta_all_genes` | all genes | Pearson of predicted vs. true mean deltas | genome-wide directional fidelity |
| `mse_de_genes` | significant DE genes (FDR < `fdr`) | MSE restricted via gene mask | accuracy where biology happens |
| `pearson_delta_de_genes` | significant DE genes | Pearson of deltas on DE subset | response-direction fidelity |
| `mse_top_de_genes` / `pearson_delta_top_de_genes` | top `top_deg` DE genes by adjusted p-value | as above on top-N subset | precision on strongest signals |
| `energy_distance` | full distributions | bias-corrected E-distance between predicted and true cell clouds | distributional, not just mean, fidelity |

Two edge-case behaviors matter for correctness. Conditions with **fewer than 2 significant DE genes** are skipped entirely with a printed warning (the delta-Pearson on a singleton gene set is degenerate), and `energy_distance` returns `NaN` for groups with fewer than 2 cells since pairwise-distance statistics are undefined — these NaNs are filtered during the final averaging stage rather than poisoning the aggregate.

Sources: [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L174-L270), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L103-L141)

## Family 2: DE Gene Analysis — Running DE on Predictions

This is the most scientifically interesting part of the module. Instead of trusting that ground-truth DE results suffice, the evaluator **re-runs a differential expression analysis on the model's own predictions** and compares the derived gene sets against the ground truth. The `compute_DEG` function implements a four-step procedure:

1. **Assemble the test population** — covariate-matched control cells are selected from `ctrl_adata` (with assertions that the input gene count matches and that the control object truly contains only control-labeled cells).
2. **Concatenate** predicted expression as a synthetic `"pert"` group alongside controls, wrapping predictions into a minimal `AnnData` with the control object's `var` (gene order preserved) and categorical perturbation labels.
3. **Run Wilcoxon rank-sum DE** via `sc.tl.rank_genes_groups` with `groups=["pert"], reference="control"` and `n_genes = n_vars`, i.e., ranking *every* gene.
4. **Extract and threshold** the result table as a DataFrame (renaming `names→gene`, `scores→score`), splitting at `pvals_adj < fdr`.

The comparison against ground truth then uses three metrics, each testing a different failure mode:

| Metric | Formula / Mechanism | Failure mode detected |
|---|---|---|
| `deg_overlap` | DEG Recall@N: predicted DEGs sorted by `logfoldchanges` descending, truncated to N = \|GT DEGs\|, then \|intersection\| / \|GT DEGs\| | missed perturbation targets |
| `logfc_spearman` | Spearman correlation of log-fold-changes over genes present in both sets | magnitude ranking errors |
| `direction_agreement` | fraction of shared genes with matching logFC sign | sign inversions (up/down flipped) |

The Recall@N construction in `deg_set_overlap` is worth internalizing: because the prediction-side Wilcoxon may flag far more (or fewer) genes than ground truth, truncating predictions by logFC to exactly N genes converts an ill-defined set comparison into a calibrated recall measure — an empty predicted set scores 0.0 by explicit guard, and an empty ground-truth set raises an assertion.

Sources: [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L272-L335), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L337-L364), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L366-L442)

`compute_differential_expression_metrics_by_group` wraps this pipeline per condition with defensive checks: **negative predictions are clipped to zero** before DE (Wilcoxon rank-sum and logFC estimates assume count-like, non-negative expression — relevant for models emitting arbitrary continuous values), conditions lacking significant ground-truth DE genes are skipped, and conditions with a single predicted cell cannot support a rank-sum test and are skipped as well. The orchestrator then macro-averages `deg_overlap`, `logfc_spearman`, and `direction_agreement` across conditions with NaN-skipping.

Sources: [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L445-L508), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L796-L808)

> [!TIP]
> When benchmarking models that emit normalized/log-scaled outputs against count-derived ground-truth DE baselines, the `np.clip(preds, 0)` step (L475–478) silently changes rank ordering of small negative values — all become tied at zero. If your model's output space legitimately contains negative values (e.g., z-scored deltas), transform before calling `compute_perturbation_metrics`, or your DE metrics will measure the clip, not the model.

## Family 3: Perturbation Structure Metrics

The third family evaluates whether the **geometry between perturbation conditions** survives prediction — a question the per-condition metrics cannot answer. All three structure metrics operate on an `n × n` pairwise distance matrix over conditions, computed by `_compute_group_pairwise_distances` under a pluggable `distance_measure`:

| Distance measure | Mechanism | Complexity | Notes |
|---|---|---|---|
| `pseudo_bulk` | Euclidean distance between per-condition mean vectors | O(n²·G) | fast default in function signatures |
| `energy_distance` | bias-corrected E-distance between full cell distributions | O(n²·N²·G) | distribution-aware; requires ≥2 cells per group |
| `sinkhorn` | optimal transport | — | raises `NotImplementedError` |

Three complementary scores are then derived:

- **CDS — Condition Discrimination Score** (`condition_discrimination_score`): for each condition, count incorrect conditions *closer* to the prediction than the correct one (`r_t`), then score `1 − r_t/(T−1)`. CDS = 1 means every condition is nearest its own ground truth; CDS degrades linearly with each ranking mistake. The result is averaged over conditions.
- **Global distance correlation** (`global_distance_spearman`): flattens the upper triangle of predicted vs. ground-truth pairwise distance matrices and computes both Spearman and Pearson correlations (with p-values). High values mean *relative* perturbation strengths — which perturbations are similar or dissimilar — are preserved even if absolute distances drift.
- **mAP@k** (`local_neighborhood_precision`): an asymmetric radius-precision check. For each condition, find its k nearest neighbors in **ground-truth** space, take the predicted-space distance to the farthest of those neighbors as a radius, and compute `k / n_inside` — the fraction of predicted neighbors inside that radius that are genuinely relevant. This penalizes "crowding" (predictions collapsing distinct perturbations together) while tolerating benign distance scaling.

`compute_structure_metrics` assembles all of these into a scalar dict (`cds`, `global_distance_spearman`, `global_distance_spearman_pval`, `global_distance_pearson`, `global_distance_pearson_pval`, `mAP@k`). When `energy_distance` is selected, groups with fewer than 2 cells are pruned from *both* prediction and ground-truth dicts before distance computation — and if nothing survives, a `ValueError` is raised rather than returning silently empty results. Note the asymmetry of defaults: helper functions default to `pseudo_bulk`, but `compute_perturbation_metrics` explicitly passes `distance_measure="energy_distance"` for the production path.

Sources: [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L510-L608), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L610-L734), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L810-L816)

```mermaid
flowchart LR
    subgraph Structure["compute_structure_metrics"]
        D[("pairwise distance matrix<br/>pseudo_bulk / energy_distance")]
        D --> CDS["CDS<br/>1 - r_t/(T-1)"]
        D --> GDC["Spearman + Pearson<br/>on flattened distances"]
        D --> MAP["mAP@k<br/>GT-neighborhood radius precision"]
    end
```

## Integration with the PRP Task Pipeline

Evaluation is not invoked ad hoc — it is a fixed stage of every model's test loop. Each model trainer imports `compute_perturbation_metrics` directly (e.g., `StateTrainerForPerturbationResponsePrediction`), and its `test()` method returns the five-element contract `(test_loss, test_eval_results, preds, gts, perturbations, covariates)` consumed by the task script. The task entry point persists both the raw arrays and the metric dict: `eval_results.npz` (predictions, ground truth, labels, plus metric values as extra keys) and `eval_metrics.json` (metrics plus dataset-split statistics like `num_test_perturbations`), giving you both reproducibility and a machine-readable benchmark record.

| `compute_perturbation_metrics` parameter | Default | Role |
|---|---|---|
| `preds`, `gts` | required | `(n_cells, n_genes)` aligned matrices |
| `perturbations` | required | per-cell perturbation labels |
| `covariates` | required | `Dict[str, List]` per-cell covariate values |
| `ctrl_adata` | required | control `AnnData` with `uns["de"]["results"]` pre-populated |
| `fdr` | 0.05 | adjusted p-value threshold for significance |
| `neighborhood_k` | 5 | k for mAP@k |
| `top_deg` | 100 | size of the top-DE gene subset |
| `debug` | False | verbose per-condition diagnostics |

The prerequisite for this whole system is the data contract validated by `validate_adata`: `obs["perturbation"]`, `obs["is_control"]` (consistent with the `"control"` label), and the pre-computed `uns["de"]["results"]` shipped inside the processed Hub datasets — the evaluator consumes ground-truth DE rather than recomputing it, keeping prediction-side and truth-side DE derived by an identical Wilcoxon recipe for a fair comparison.

Sources: [training_state.py](/src/nanomirrors/models/state/training_state.py#L16-L19), [perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L176-L197), [schema.py](/src/nanomirrors/data/schema.py#L22-L78)

## Metric Summary: What Each Score Tells You

Reading an `eval_metrics.json` output, the three families form a diagnostic triangle — a model can fail any leg independently:

```mermaid
flowchart TD
    Q1{"Are gene values right?"} -->|"No"| FIX1["Improve decoder / loss"]
    Q2{"Is the biological signal right?"} -->|"No"| FIX2["Check perturbation encoding"]
    Q3{"Is the perturbation landscape right?"} -->|"No"| FIX3["Check contrastive/distributional loss"]
    Q1 -->|"expression metrics"| OK1["mse_*, pearson_delta_*, energy_distance"]
    Q2 -->|"differential_expression metrics"| OK2["deg_overlap, logfc_spearman, direction_agreement"]
    Q3 -->|"perturbation_discrimination metrics"| OK3["cds, global_distance_*, mAP@k"]
```

A high `pearson_delta_all_genes` with low `deg_overlap` describes a model that regresses expression well but fails to reproduce *which* genes responded — typically a sign the perturbation conditioning is weak. Conversely, good structure metrics with poor expression fidelity suggest the model learned relative perturbation geometry but not calibrated magnitudes. This separation of concerns is precisely why the module resists collapsing everything into one scalar.

Sources: [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L818-L822), [perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L260-L268)

## Where to Go Next

This page sits within the *Training and Evaluation* deep dive. To understand how the predictions entering `compute_perturbation_metrics` are produced during the test loop (including AMP and early stopping in validation), continue with [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping); to see how these metric implementations are cross-validated against reference implementations, see [Numerical Equivalence Verification Methodology](20-numerical-equivalence-verification-methodology). For the upstream stages feeding evaluation, review [Control-Cell Pairing Strategies](17-control-cell-pairing-strategies) (how test batches are paired against controls) and the downstream consumers of these metrics in the end-to-end [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow).