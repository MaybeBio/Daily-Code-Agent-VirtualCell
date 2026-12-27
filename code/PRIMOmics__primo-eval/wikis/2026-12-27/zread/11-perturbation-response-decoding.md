

On every other PRIMO task, the probe maps an embedding to **one** target: a class probability, a clinical score. Perturbation tasks break that shape — the probe must decode a **hidden response matrix**: per sample, a vector of gene-expression deltas spanning hundreds of genes. This page explains how `primo` and the leaderboard decode those responses, how the folds prevent leakage, and how the sample-wise Spearman metric turns predictions into a score. Everything here is methodology; for the mechanics of running it, see [Local Scoring of Public Tasks](4-local-scoring-of-public-tasks) and [Submitting Embeddings to the Leaderboard](5-submitting-embeddings-to-the-leaderboard).

Sources: [evaluate.py](src/primomics/evaluate.py#L1-L8), [metrics.py](src/primomics/metrics.py#L1-L5)

## What Makes a Perturbation Task Different

A perturbation task is declared in the task registry with `task_type: perturbation`. Instead of a `label` column, its `labels.csv` carries a `pair_id` column — the presence of `pair_id` is what `load_labels` uses to detect a perturbation task and switch its required-column set from `{sample_id, subject_id, label}` to `{sample_id, subject_id, pair_id}`. The hidden ground truth lives in a separate `targets.npz` file holding the `delta` response matrix and its aligned `gene_ids`. Two public tasks currently use this protocol, `t047` (dataset `d035`) and `t049` (dataset `d037`), both bulk RNA, both Oncology, both `pairing: paired` with `n_top_de_genes: 600`.

| Field | Example (`t047`) | Role in decoding |
| --- | --- | --- |
| `task_type` | `perturbation` | Dispatches to `_score_perturbation_task` in `score_task` |
| `category` | `perturbation_prediction` | Roll-up key for family means |
| `metric` | `centered_spearman` | Must be `centered_spearman` or `residual_spearman`, or the task is rejected |
| `pairing` | `paired` | Frozen CV partitioning; the only pairing the package accepts |
| `n_top_de_genes` | `600` | How many response genes the probe trains on per fold |

Sources: [tasks.py](src/primomics/tasks.py#L15-L26), [public_tasks.yaml](src/primomics/public_tasks.yaml#L93-L110), [evaluate.py](src/primomics/evaluate.py#L105-L126), [evaluate.py](src/primomics/evaluate.py#L602-L618)

## The Data Contract: labels.csv and targets.npz

The evaluator is deliberately storage-agnostic: `score_all` receives *functions* that return a task's labels and responses, so the module never knows where files live. For local public scoring, `local_fetchers` in `data.py` supplies closures that read `public_tasks/<task_id>/labels.csv` and `targets.npz` from the downloaded data folder; on the leaderboard, an equivalent fetcher pulls the hidden targets from the private labels repository. `load_targets` validates the `.npz` strictly: it must contain exactly the `delta` and `gene_ids` arrays (opened with `allow_pickle=False`), `delta` must be 2-D and finite, and `gene_ids` must be a 1-D array whose length equals `delta`'s column count. A frozen `PerturbationTargets` dataclass carries the pair into scoring.

```mermaid
flowchart LR
    A["submission file<br/>(embeddings per dataset_id + sample_id)"] --> D["_align: rows in labels order"]
    B["labels.csv<br/>sample_id · subject_id · pair_id<br/>+ fold_1..N or split"] --> D
    C["targets.npz<br/>delta (n_samples × n_genes)<br/>gene_ids (n_genes)"] --> E
    D --> F["_score_perturbation_task"]
    E --> F
    F --> G["TaskScore<br/>score = mean over repeats"]
```

Three invariants bind the two files together: `len(labels)` must equal `len(targets.delta)` (row-for-row correspondence), every labelled `sample_id` must exist in the submission (`_align` raises a `SubmissionError` otherwise, and rejects non-finite embeddings), and the labels must carry **exactly one** evaluation assignment — repeated fold columns or a `split` column, never both. A missing `targets.npz` for a perturbation task is an `EvaluatorError` ("our side"), not a submitter fault.

Sources: [evaluate.py](src/primomics/evaluate.py#L752-L773), [data.py](src/primomics/data.py#L391-L399), [evaluate.py](src/primomics/evaluate.py#L128-L142), [evaluate.py](src/primomics/evaluate.py#L82-L89), [evaluate.py](src/primomics/evaluate.py#L207-L220), [evaluate.py](src/primomics/evaluate.py#L705-L749)

## Inside One Fold: The Decoding Pipeline

Each fold of `_perturbation_fold` runs a five-stage, leakage-safe pipeline. The order of stages is the security model: everything that could leak test information — gene selection, scaling statistics, the training-fold mean used for centering — is computed on the train side before the test side is touched.

```mermaid
flowchart TB
    S1["1. Select DEGs<br/>top n_top_de_genes genes by mean |delta|<br/>on training rows ONLY"] --> S2
    S2["2. Slice response matrix<br/>y_train = delta[train][:, genes]<br/>y_test = delta[test][:, genes]"] --> S3
    S3["3. Standardize embeddings<br/>StandardScaler fit on train;<br/>test z-scores clipped to ±20"] --> S4
    S4["4. Multi-output ridge<br/>alpha by subject-grouped inner CV<br/>(exact spectral search)"] --> S5
    S5["5. Score sample-wise Spearman<br/>residual (CV) or target-centered (transfer),<br/>clip to [-1, 1]"]
```

The gene filter in stage 1 is `_select_degs`: it ranks genes by the **mean absolute response over training rows** and keeps the strongest `n_top_de_genes` via a stable `argsort`. Because the ranking uses only `delta[train]`, a model cannot be rewarded for memorizing test-set response patterns through gene selection. A filter of zero available genes raises an `EvaluatorError`. Stage 3's `PERTURBATION_TEST_Z_CLIP = 20.0` guards the fit from extreme outliers on the test side — a submission with a pathological sample cannot blow up the ridge coefficients; the clip applies only to test rows, so the scaler's own statistics stay untouched.

> [!TIP]
> The train/test asymmetry is intentional and worth internalizing: scaling parameters, DEG selection, and the residual centering vector all come from the training partition, while the test side receives a z-score clip. Reproducing the protocol outside `primo` means reproducing this asymmetry exactly — a symmetric standardize-both-sides implementation will drift from leaderboard scores.

Sources: [evaluate.py](src/primomics/evaluate.py#L437-L443), [evaluate.py](src/primomics/evaluate.py#L452-L484), [evaluate.py](src/primomics/evaluate.py#L61-L66)

## The Fixed Probe: Multi-Output Ridge with Spectral Alpha Search

The decoder is a **multi-output ridge** — one linear map from the standardized embedding to all selected genes simultaneously — fit by `ridge_predict` from the fixed probe module. Its penalty search is exact rather than iterative: `_ridge_alpha` performs a single SVD of the centered training matrix and derives validation MSE for **all 25 ridge alphas** (`np.logspace(-6.0, 6.0, 25)`) from that one factorization, using the closed-form shrinkage `s / (s² + α)` on the singular values. Because the loss is per-target MSE averaged after the SVD, every gene shares one factorization — the search cost is independent of the response width, which is what makes decoding a 600-gene matrix affordable.

The inner cross-validation that picks the alpha is grouped by subject (`GroupKFold`, up to `INNER_CV = 5` folds, with fewer folds if a training fold has fewer subjects), so the paired samples of one subject never sit on both sides of an inner split. The Space evaluator names this exact configuration in its checkpoint protocol string, `grouped-inner-cv-spectral-ridge-v2`, and pins the same constants — a checkpointed task result is only reused if the alpha grid and CV settings match. This is the same fixed-probe philosophy as classification and regression tasks: the model family, hyperparameter grid, and search procedure are frozen benchmark property, so the score measures the embedding, not the submitter's tuning.

Sources: [probe.py](src/primomics/probe.py#L14-L32), [probe.py](src/primomics/probe.py#L35-L91), [probe.py](src/primomics/probe.py#L1-L6), [space/evaluator.py](space/evaluator.py#L87-L98)

## Scoring Variants: Residual vs Target-Centered Spearman

Predictions are scored per **sample**: `_mean_sample_spearman` ranks truth and prediction vectors gene-wise (stable average ranks, deterministic tie handling), computes Pearson on the ranks per row, and scores degenerate rows — constant vectors, where Spearman is undefined — at zero instead of NaN. Two centering variants decide *which* signal counts as success:

| Variant | Centering subtracts | Used when | Answers the question |
| --- | --- | --- | --- |
| `residual_spearman` | The **training-fold mean response**, from both truth and prediction (`y − mean(y_train)`) | Every paired CV fold (hard-coded `target_centered=False`) | Can the embedding predict how a sample *deviates* from the cohort's average response? |
| `centered_spearman` | The **target-cohort mean**, computed separately on truth and prediction | A transfer split when the task sets `target_centered: true` | Can the embedding rank genes consistently *within* each held-out sample? |

The distinction matters because a ridge trained on one cohort predicts mostly that cohort's average response; without centering, a model could score well by outputting the mean shape and never distinguishing samples. Both variants end the same way: the fold correlation is clipped to `[-1, 1]`, and a non-finite result raises `SubmissionError` ("a perturbation fold has a degenerate Spearman score") so a constant-prediction submission is invalidated rather than silently ranked. The `metric` recorded on the `TaskScore` is whatever the task spec declares (defaulting to `residual_spearman` if absent), while the actual computation follows the rules above — which is why the public paired tasks can record `centered_spearman` as their family metric while their folds compute the residual variant.

> [!TIP]
> When implementing a model for PRIMO, optimize for post-centering rank agreement, not raw expression reconstruction. A predictor that nails the cohort-average response but fails to separate samples will score near zero on every fold, because centering strips exactly the component it captured.

Sources: [metrics.py](src/primomics/metrics.py#L54-L78), [metrics.py](src/primomics/metrics.py#L81-L97), [evaluate.py](src/primomics/evaluate.py#L475-L484), [evaluate.py](src/primomics/evaluate.py#L487-L500), [evaluate.py](src/primomics/evaluate.py#L591-L599)

## Two Evaluation Assignments: Paired CV and Transfer Split

`_score_perturbation_task` branches on the labels' evaluation assignment. Both paths produce one score per repeat, then the final task score is the plain mean over repeats, exposed alongside the per-repeat tuple in `TaskScore.repeat_scores`.

| Aspect | Paired CV (`_paired_perturbation_scores`) | Transfer split (`_transfer_perturbation_scores`) |
| --- | --- | --- |
| Labels carry | Ordered `fold` / `fold_1..N` columns | A `split` column (`train` / `test`) |
| Partitions | Every fold held out once per repeat, subject-grouped by construction | One fixed split: fit on the source cohort, score the test cohort |
| Scoring variant | Always `residual_spearman` | `target_centered` flag in the task spec selects centered vs residual |
| `n_samples` | All labelled samples | Number of test-cohort samples |
| Parallelism | Repeats run across `min(10, cpu_count())` loky workers when `len(matrix) ≥ 30`, else serial | Single fold, serial |

The repeat-level machinery is shared: `_perturbation_repeat` averages the finite fold scores of one repeat, and `_parallel_perturbation_repeats` fans repeats out to workers with `inner_max_num_threads=1`, so nested parallelism cannot oversubscribe the machine. Anything other than `pairing: paired` under CV — or a transfer split missing a train or test side — is rejected with an `EvaluatorError`, keeping the protocol surface small and identical on both the package and the Space.

Sources: [evaluate.py](src/primomics/evaluate.py#L564-L599), [evaluate.py](src/primomics/evaluate.py#L530-L561), [evaluate.py](src/primomics/evaluate.py#L487-L527), [evaluate.py](src/primomics/evaluate.py#L446-L449)

## How the Modules Interact

The decoding path crosses four modules, with a clean ownership split: `data.py` knows where files are, `evaluate.py` knows the protocol, `probe.py` knows the estimator, `metrics.py` knows the scoring arithmetic.

```mermaid
sequenceDiagram
    participant D as data.py
    participant E as evaluate.py (score_all → _task_outcome)
    participant T as tasks.py (registry)
    participant P as probe.py
    participant M as metrics.py
    T->>E: task dict (type, pairing, n_top_de_genes, metric)
    E->>D: fetch_labels(task_id) → labels.csv
    E->>D: fetch_targets(task_id) → PerturbationTargets
    E->>E: _align + row-count + fold/split validation
    loop each repeat × each fold
        E->>P: ridge_predict(x_train, y_train, x_test, groups)
        P-->>E: predictions (n_test × n_genes)
        E->>M: residual / target-centered sample Spearman
        M-->>E: fold correlation ∈ [-1, 1]
    end
    E-->>E: TaskScore(score = mean over repeats)
```

Failure classification follows the repo-wide convention: `SubmissionError` marks the submitter's fault (missing samples, non-finite embeddings, degenerate fold score) and is recorded as an `invalid` task outcome with a reason; `EvaluatorError` marks the benchmark's fault (bad registry, missing `targets.npz`, unpublishable data) and propagates instead of costing the submitter coverage. A scored task whose final mean is non-finite is also downgraded to `invalid` ("degenerate score").

Sources: [evaluate.py](src/primomics/evaluate.py#L705-L749), [evaluate.py](src/primomics/evaluate.py#L1-L8), [data.py](src/primomics/data.py#L205-L210), [metrics.py](src/primomics/metrics.py#L106-L117)

## Package and Space: One Protocol, Two Copies

The leaderboard Space runs a standalone copy of the evaluator (`space/evaluator.py`) that must work inside a public Hugging Face Space with only the packages of `requirements.txt`. It holds the **hidden** perturbation `targets.npz` matrices from the private labels repository, alongside private `tasks.yaml` and per-task `labels.csv`, all read at the board version's pinned commit. Its decoding constants mirror the package exactly — the same 25-alpha grid, the same `PERTURBATION_TEST_Z_CLIP = 20.0`, the same inner-CV and subject thresholds — and it additionally defines `cartesian` pairing alongside `paired`, plus `control_id` / `perturbed_id` label columns for Space-side pair bookkeeping. This is the code-parity discipline documented in [Code Parity Between Package and Space](25-code-parity-between-package-and-space): a score you compute locally on a public perturbation task is computed by the same protocol the leaderboard applies to its hidden ones, differing only in which targets file is opened.

Sources: [space/evaluator.py](space/evaluator.py#L1-L27), [space/evaluator.py](space/evaluator.py#L68-L98), [evaluate.py](src/primomics/evaluate.py#L61-L66), [probe.py](src/primomics/probe.py#L14-L21)

## Where to Go Next

Perturbation decoding is one branch of a shared evaluation trunk. To go deeper on the parts this page assumed: the probe's penalty selection and why it is fixed for every model is covered in [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol); the frozen fold columns and transfer splits it consumes are detailed in [Cross-Validation Folds and Transfer Splits](9-cross-validation-folds-and-transfer-splits); the leave-pair-out escape hatch used by *other* small binary tasks is contrasted in [Leave-Pair-Out Evaluation for Small Cohorts](10-leave-pair-out-evaluation-for-small-cohorts); the rank mathematics of Spearman and how task scores roll up into family means continue in [Metric Reference: AUROC, Pearson, Spearman](12-metric-reference-auroc-pearson-spearman); and to actually run this protocol on the public perturbation tasks, follow [Local Scoring of Public Tasks](4-local-scoring-of-public-tasks).
