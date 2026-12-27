

Every PRIMO task is scored under exactly one evaluation assignment, and that assignment is **frozen upstream of any submission**: either a set of subject-grouped cross-validation partitions, or a single fixed transfer split. The evaluator never generates its own folds — it reads them from a task's `labels.csv`, scores the probe under each partition, and aggregates. This page explains the partition contract, the dispatch that selects a mode, the mechanics of each mode, and the failure ownership rules that keep protocol defects from being charged to submitters.

The core invariant comes straight from the evaluator's contract: *"A task is scored over its frozen CV folds, or over a fixed transfer split. Binary tasks with fewer than 30 subjects use leave-pair-out over subject pairs instead. A perturbation task decodes a hidden response matrix instead of one label."*

Sources: [evaluate.py](src/primomics/evaluate.py#L1-L8), [about.md](space/pages/about.md#L23-L32)

## The Frozen Partition Contract

A task's `labels.csv` carries one of two mutually exclusive assignments alongside its labels: repeated CV fold columns, or a `split` column. The loader `load_labels` enforces that **exactly one** is present — a file with both, or with neither, raises `EvaluatorError` with the message *"labels.csv needs exactly one evaluation assignment: folds or a transfer split."* Before that check, it verifies the required columns (`sample_id`, `subject_id`, `label`, or `pair_id` for perturbation tasks) and validates every `subject_id` via `_subject_groups`, which normalizes ids and rejects missing or empty values — because subject identity is what the grouping guarantees rest on.

The fold columns have a defined ordering: the plain `fold` column comes first (if present), followed by every `fold_N` column sorted numerically by `N`. Columns like `fold_x` that fail the numeric-suffix check are rejected outright as invalid. Each fold column is one complete **external repeat**: a full partition of all samples into `K` disjoint test folds. In the shipped benchmark this means 3 folds per repeat, 10 repeats per task — "three folds ten times over" in the leaderboard's own description. The plain-`fold`-plus-`fold_1..fold_9` layout is exactly what the protocol-pinning test fixtures construct.

| Column form | Meaning | Cardinality | Consumed by |
|---|---|---|---|
| `fold` | Repeat 1 of the CV partition | Exactly one column if CV mode | `_fold_columns` (ordered first) |
| `fold_1` … `fold_N` | Repeats 2…N+1; integer fold index per sample | Zero or more, numeric suffix required | `_fold_columns` (sorted by N) |
| `split` | Transfer assignment: `train` or `test` per sample | Exactly one column if split mode | `_transfer_predict` |

The `fold`/`split` XOR is a hard gate: `sum((has_folds, has_split)) != 1` is an error, tested in both directions (`both` and `neither` fixtures).

Sources: [evaluate.py](src/primomics/evaluate.py#L105-L125), [evaluate.py](src/primomics/evaluate.py#L90-L102), [evaluate.py](src/primomics/evaluate.py#L145-L154), [test_evaluate.py](tests/test_evaluate.py#L314-L344), [about.md](space/pages/about.md#L23-L25)

## Dispatch: How score_task Chooses a Mode

`score_task` is the single entry point for one task's scoring, and its branch order encodes the methodology's precedence. Perturbation tasks divert first (they consume a hidden response matrix rather than a label column). Then a `split` column **wins over everything**: a transfer task is never routed to CV even if it has ≥30 subjects. The leave-pair-out gate applies only to the residual binary-AUROC-small-cohort population, and everything else falls through to repeated CV.

```mermaid
flowchart TD
    A["score_task(task, labels, emb, targets)"] --> B{"task_type ==\nperturbation?"}
    B -- "yes" --> C["Score over partitions\nor split, decoding\ntargets.npz"]
    B -- "no" --> D{"split column\nin labels?"}
    D -- "yes" --> E["Transfer split:\nfit on train cohort,\nmetric on test cohort"]
    D -- "no" --> F{"AUROC, binary,\n< 30 subjects,\none label per subject?"}
    F -- "yes" --> G["Leave-pair-out\n(see next page)"]
    F -- "no" --> H["Repeated CV:\none mean per fold\ncolumn, mean of means"]
    E --> I["TaskScore\nscore, repeat_scores,\nn_samples"]
    H --> I
    G --> I
    C --> I
```

The result is a `TaskScore` carrying `score` (the headline number), `repeat_scores` (a tuple with one entry per repeat — length 1 for transfer tasks, which is why they show no ± on the board), and `n_samples` (the number of evaluated samples: all samples for CV, the test cohort only for transfer).

Sources: [evaluate.py](src/primomics/evaluate.py#L602-L664), [evaluate.py](src/primomics/evaluate.py#L330-L340)

## Repeated Subject-Grouped Cross-Validation

For a CV task, `_repeated_cv_scores` iterates the ordered fold columns and scores each repeat independently, then averages. Per repeat, `_fold_score` walks the sorted unique fold values: samples whose fold equals the value form the test set, all others form the training set, and the fixed probe (`fit_predict`) is fitted on train and asked for predictions on test. Each fold's native metric is computed on the test predictions only, and the repeat's score is the mean across its `K` folds. The task's headline score is the mean across repeats — "one mean fold metric for every external CV repeat."

Two guards run inside `_fold_score`, and both are protocol-side failures. If a test fold contains a single label value, the fold is unscoreable by construction and the evaluator raises `EvaluatorError` with *"the folds are ours to fix"* — fold construction is the benchmark's responsibility, never the submitter's. If the probe produces predictions that make a metric degenerate (e.g., constant embeddings yield constant ridge predictions, so Pearson is undefined), that is a `SubmissionError`, the submitter's side.

```mermaid
flowchart LR
    subgraph Outer["Outer: frozen partitions (fold, fold_1..fold_9)"]
        direction TB
        R1["Repeat 1 → mean of K fold metrics"]
        R2["Repeat 2 → mean of K fold metrics"]
        R3["…"]
        R10["Repeat 10 → mean of K fold metrics"]
    end
    subgraph Inner["Inner: penalty search inside every outer train set"]
        ICV["Subject-grouped CV\nfor hyperparameter selection"]
    end
    R1 --> ICV
    R2 --> ICV
    R10 --> ICV
    R1 & R2 & R10 --> M["TaskScore.score = mean(repeat_scores)"]
```

The grouping contract is the point of the design: because folds are frozen per subject, samples from one patient never sit on both sides of an outer split, and the probe's *inner* hyperparameter search is also subject-grouped, so the same holds within training folds (that inner machinery is the subject of [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol)). Repeats are parallelized across workers with `min(OUTER_CV_JOBS, len(columns))` processes; each outer worker disables nested parallelism (`inner_max_num_threads=1`), and a test asserts the parallel and sequential paths agree to `1e-12`.

Sources: [evaluate.py](src/primomics/evaluate.py#L287-L327), [evaluate.py](src/primomics/evaluate.py#L223-L260), [probe.py](src/primomics/probe.py#L1-L6), [test_evaluate.py](tests/test_evaluate.py#L209-L215)

> [!TIP]
> Because repeats are read from columns rather than regenerated, changing the number of folds or repeats is a data change, not a code change — but it is still a protocol change. The pinning test (next section) exists precisely so that any accidental alteration to the scoring path moves fixed expected scores and fails CI.

## The Fixed Transfer Split

Transfer tasks replace resampling with a single, fixed cohort boundary: `split == "train"` rows form the source cohort, `split == "test"` rows form the target cohort. `_transfer_predict` fits the probe **once** on the train cohort and predicts the test cohort — explicitly "no pooling." There are no repeats, no fold averaging, and no variance estimate: the metric is computed once on the test cohort, `repeat_scores` is a one-element tuple, and `n_samples` counts only the test cohort (in the pinning fixture, 20 of 60 samples).

Both sides are validated before any fitting: an empty train or test side raises `EvaluatorError` (*"transfer labels.csv has an empty train or test side"*), and a test cohort holding a single label value is likewise protocol-side (*"the split is ours to fix"*). A training fold with a single class also fails as an evaluator-side error before the probe runs.

| Property | Repeated CV | Transfer split |
|---|---|---|
| Partition source | `fold` + `fold_1..fold_N` columns | `split` column (`train`/`test`) |
| Boundary semantics | Same cohort, subjects resampled | Source cohort → target cohort |
| Fits per task | K fits × N repeats | Exactly 1 |
| `repeat_scores` length | N (one per repeat) | 1 |
| `n_samples` | All labelled samples | Test cohort only |
| Score aggregation | Mean of per-repeat means | Single metric value |
| Cohort imbalance errors | Single-label test fold → `EvaluatorError` | Empty side or single-label side → `EvaluatorError` |

Sources: [evaluate.py](src/primomics/evaluate.py#L409-L434), [evaluate.py](src/primomics/evaluate.py#L628-L641), [test_evaluate.py](tests/test_evaluate.py#L160-L207), [test_evaluate.py](tests/test_evaluate.py#L286-L311)

## The Same Contract Under Perturbation Tasks

Perturbation tasks reuse the identical partition contract, but the target is a hidden response matrix (`targets.npz`) instead of a label column, so `labels.csv` carries `pair_id` rather than `label`. In `_score_perturbation_task`, the same precedence applies: a `split` column routes to `_transfer_perturbation_scores` (train every component on the source cohort, score once on the target), a `pairing: paired` task without a split routes to `_paired_perturbation_scores`, which materializes train/test masks from every fold column — each repeat becoming the list of `(train_mask, test_mask)` pairs over its folds.

The leakage-safety rules are partition-relative rather than global. `_perturbation_fold` selects the top-DE genes using **training rows only** (`_select_degs` takes `delta[train]`), fits the scaler on the outer training set, and clips test-side z-scores to ±20 before predicting. The full response-decoding mechanics live in [Perturbation Response Decoding](11-perturbation-response-decoding); the relevant point here is that the frozen partitions and splits are the *only* boundary definition — nothing about the perturbation path invents its own resampling.

Sources: [evaluate.py](src/primomics/evaluate.py#L564-L599), [evaluate.py](src/primomics/evaluate.py#L530-L561), [evaluate.py](src/primomics/evaluate.py#L452-L484), [evaluate.py](src/primomics/evaluate.py#L437-L443)

## Failure Ownership: Whose Defect Is It?

The evaluator's error taxonomy maps directly onto partition validation, and the test suite pins the split deliberately: defects in **our** frozen folds and splits must never cost a submitter points, while defects caused by a bad submission must. This is why a single-class test fold raises `EvaluatorError` (protocol, retried/escalated on our side) while a constant-prediction degenerate score raises `SubmissionError` (invalid, charged to the submitter).

| Trigger | Raised as | Owner | Source of truth |
|---|---|---|---|
| Both `fold` and `split` columns, or neither | `EvaluatorError` | Benchmark (labels file is ours) | [test_evaluate.py](tests/test_evaluate.py#L328-L344) |
| Invalid non-numeric `fold_N` column | `EvaluatorError` | Benchmark | [evaluate.py](src/primomics/evaluate.py#L90-L102) |
| Missing/empty `subject_id` values | `EvaluatorError` | Benchmark | [evaluate.py](src/primomics/evaluate.py#L145-L154) |
| Test fold with one label value | `EvaluatorError` — "the folds are ours to fix" | Benchmark | [test_evaluate.py](tests/test_evaluate.py#L252-L264) |
| Transfer split with empty train/test side, or single-class test cohort | `EvaluatorError` — "the split is ours to fix" | Benchmark | [test_evaluate.py](tests/test_evaluate.py#L267-L311) |
| Labelled sample missing from the submission / NaN embeddings | `SubmissionError` | Submitter | [evaluate.py](src/primomics/evaluate.py#L207-L220) |
| Metric degenerate on valid data (e.g., constant embeddings) | `SubmissionError` — "non-finite" | Submitter | [test_evaluate.py](tests/test_evaluate.py#L278-L283) |

Sources: [evaluate.py](src/primomics/evaluate.py#L694-L749), [errors.py](src/primomics/errors.py#L1-L27)

## Reproducibility Guarantees

Three mechanisms together make a partition-driven score deterministic and traceable. First, the partitions themselves are published artifacts: public task labels — including their evaluation folds — ship under `public_tasks/<task_id>/labels.csv` in the pinned Hub dataset repo, downloaded at a fixed `DATA_REVISION` and hash-recorded in `primo-lock.json`, so a local score reads the same files the leaderboard scores (detailed in [Dataset Manifest and Hub Downloads](15-dataset-manifest-and-hub-downloads)). Second, the leaderboard discloses this openly: public tasks expose "labels, evaluation folds" as part of their disclosure table, which is what makes them honestly re-scoreable.

Third, the protocol itself is pinned by a golden test: `test_matches_the_live_evaluator_on_fixed_tasks` asserts exact expected scores (`abs=1e-9`) for a classification CV task, a regression CV task, and a transfer task on synthetic 30-subject/60-sample data — the docstring is explicit that *"a changed protocol moves them."* The Space-side evaluator duplicates the same constants and the same partition logic standalone (`CHECKPOINT_PROTOCOL = "grouped-inner-cv-spectral-ridge-v2"`), so the leaderboard and the package agree on partition semantics by construction, as covered in [Code Parity Between Package and Space](25-code-parity-between-package-and-space).

```mermaid
flowchart TD
    Y["public_tasks.yaml task specs"] --> L["public_tasks/&lt;task_id&gt;/labels.csv\non Hub, pinned at DATA_REVISION"]
    L --> V["load_labels:\ncolumn checks, subject ids,\nfolds XOR split"]
    V --> D{"fold columns\nor split?"}
    D -- "folds" --> CV["Mean over repeats\nof mean over folds"]
    D -- "split" --> TS["Single fit, single metric"]
    CV & TS --> S["TaskScore →\nleaderboard aggregate"]
    P["Protocol pinning test\n(fixed scores @ 1e-9)"] -.guards.-> CV
    P -.guards.-> TS
```

Sources: [data.py](src/primomics/data.py#L46-L53), [data.py](src/primomics/data.py#L205-L210), [about.md](space/pages/about.md#L109-L118), [test_evaluate.py](tests/test_evaluate.py#L160-L207), [space/evaluator.py](space/evaluator.py#L57-L98)

## Where This Fits

The partitions defined here are the outer boundary that the fixed probe trains and predicts within — the probe's own inner subject-grouped cross-validation is covered in [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol). Small binary cohorts that fail the 30-subject gate switch from folds to exhaustive subject-pair holdout in [Leave-Pair-Out Evaluation for Small Cohorts](10-leave-pair-out-evaluation-for-small-cohorts), and the response-matrix targets used by perturbation tasks under the same partitions are detailed in [Perturbation Response Decoding](11-perturbation-response-decoding). How the resulting per-task scores and their `repeat_scores` feed ranking is the subject of [Metric Reference: AUROC, Pearson, Spearman](12-metric-reference-auroc-pearson-spearman) and [Bradley-Terry Elo Ranking](13-bradley-terry-elo-ranking).
