

The classification tier is the supervised "top half" of the scfm-benchscope evaluation stack: after an embedding is extracted from a single-cell foundation model, this layer answers the question *"does the representation actually carry task-relevant signal?"* This page explains the three aggregation strategies used for patient-level outcome prediction, the cell-level classification path, the cross-validation machinery, the metric suite, and the Geneformer full-finetuning branch — all driven by the same YAML `classification` section consumed by the `Experiment` runner.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L488-L503), [classify.py](src/scfm_cancer_eval/models/classify.py#L104-L136)

## Position in the Experiment Pipeline

Every evaluation run flows through `Experiment.run()`, a fixed sequence of stages. Classification is the **terminal stage** — it receives the fitted `DataLoader` (whose `adata` now carries embeddings in `.obsm`) and trains task-specific heads on top. The runner composes five config sections (`dataset`, `qc`, `preprocessing`, `embedding`, `classification`) plus optional `hvg` and `task` blocks, and the classification block is resolved last, inheriting context from everything upstream.

```mermaid
flowchart LR
    A[load_data] --> B[qc_data] --> C[preprocess_data] --> D[filter_hvg] --> E[extract_embeddings]
    E --> F[visualize / evaluate embedding]
    F --> G[train_classifier]
    subgraph G["train_classifier (run_exp.py)"]
        G1[resolve label_map<br/>from task/dataset config] --> G2[dynamic class import<br/>via load_class] --> G3[clf.train&#40;loader&#41;] --> G4[collect metrics CSVs]
    end
```

The dynamic dispatch is worth noting: `load_class(module_path, class_name)` imports any class by dotted path, and `_resolve_experiment_module` maps legacy roots like `models` → `scfm_cancer_eval.models`. This means swapping the entire classification backend (sklearn pipeline vs. MIL vs. Geneformer finetuning) is a **YAML-level decision**, not a code change.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L343-L355), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L654-L685), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L505-L517), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L117-L138)

## Two Granularities: Patient-Level vs. Cell-Level

The `ClassifierPipeline.train()` method branches on `cls_level`:

- **`patient`** → routes to `train_sample()`, the primary benchmark path, where multiple cells from the same patient must be **aggregated into a single prediction**. This is where the three strategies (`vote`, `avg`, `mil`) live.
- **`cell`** → routes to a single-split cell-level classifier (`__train_cell`), appropriate when the label is defined per cell (e.g., cell-type classification with Geneformer finetuning).

Labels are not learned via `LabelEncoder.fit` — they are **explicitly mapped** through `label_map` (e.g., `{'Pre': 0, 'Post': 1}`) passed in config, and inherited by the runner from the `task` block or `dataset.label_map` if absent from the classifier params. This design guarantees consistent class ordering across models and folds, which is essential when results are aggregated later.

Sources: [classify.py](src/scfm_cancer_eval/models/classify.py#L360-L371), [classify.py](src/scfm_cancer_eval/models/classify.py#L373-L404), [classify.py](src/scfm_cancer_eval/models/classify.py#L292-L298), [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L662-L674)

## Patient-Level Aggregation Strategies

For patient-level tasks, `train_sample` builds a function map and iterates over any subset of strategies configured in `train_funcs`:

```mermaid
flowchart TB
    P[Patient bag:<br/>N cells with embeddings]
    P --> V["vote<br/> Majority vote over per-cell predictions"]
    P --> A["avg<br/> Mean-pool embeddings per patient,<br/>then one classifier per patient"]
    P --> M["mil<br/> AttentionMIL learns<br/>attention weights over cells"]
    V --> O[Patient-level metrics]
    A --> O
    M --> O
```

The **`avg`** strategy mean-pools cell embeddings within `sample_id` groups, reducing the problem to a flat sklearn classification on one vector per patient ([classify.py](src/scfm_cancer_eval/models/classify.py#L490-L519)). The **`mil`** strategy treats each patient as a *bag of instances* and trains an `AttentionMIL` network — a two-layer feature extractor, a temperature-scaled softmax attention over cells, weighted pooling, and a scalar classification head producing a bag-level logit plus interpretable attention weights ([mil_experiment.py](src/scfm_cancer_eval/models/mil_experiment.py#L20-L85)). `MILExperiment` ships with paper-aligned defaults: `hidden_dim=128`, `attention_dim=64`, `epochs=500`, `lr=1e-4`, `weight_decay=1e-5`, `dropout=0.3` ([mil_experiment.py](src/scfm_cancer_eval/models/mil_experiment.py#L101-L120)).

The pipeline also handles two practical MIL concerns: **class imbalance** via a patient-derived `pos_weight` (count of negative / positive patients) and **early stopping holdout**, where `mil.holdout_fraction` stratifies patients into train/validation so `monitor: val_loss` has something honest to watch ([classify.py](src/scfm_cancer_eval/models/classify.py#L138-L167)).

> [!TIP]
> MIL knobs are injected through a dedicated `classification.params.mil` dict — the parser pops `debug`, `top_k`, and `holdout_fraction` and forwards the remaining keys directly as `MILExperiment` constructor kwargs. Any typo'd key silently becomes a constructor argument, so validate against `MILExperiment`'s signature when debugging.

Sources: [classify.py](src/scfm_cancer_eval/models/classify.py#L125-L136), [mil_experiment.py](src/scfm_cancer_eval/models/mil_experiment.py#L20-L85), [mil_experiment.py](src/scfm_cancer_eval/models/mil_experiment.py#L101-L120), [classify.py](src/scfm_cancer_eval/models/classify.py#L138-L167)

## Split Strategies and Cross-Validation

The split machinery supports three regimes, all keyed on an **ID column** in `adata.obs` (typically the patient identifier):

| Regime | Trigger | Source of splits | Behavior |
|---|---|---|---|
| Single split | `onesplit: true` | `data_loader.train_test_split_dict` | One train/test pass per strategy |
| K-fold CV | `cv: true` (or integer) | `data_loader.cv_split_dict` (`n_splits`, `fold_i/train_ids/test_ids`) | Per-fold training, concatenated metrics |
| LOOCV | `cv: "loocv"` | Derived from CV fold IDs, flattened to unique IDs | Leave-one-patient-out via index rotation |

Sources: [classify.py](src/scfm_cancer_eval/models/classify.py#L300-L334), [classify.py](src/scfm_cancer_eval/models/classify.py#L342-L350)

The CV orchestrator (`__train_cv`) runs each fold through the chosen strategy, tags every prediction and metric row with a `fold` column, and persists artifacts under `save_dir/cv/`: `{prefix}_cv_predictions.csv`, `{prefix}_cv_metrics.csv` (plus `_train` variants), and seaborn boxplots of the per-fold metric distribution. Because folds are patient-disjoint, this yields an **honest estimate of generalization to unseen patients** — the central methodological claim of the benchmark.

Sources: [classify.py](src/scfm_cancer_eval/models/classify.py#L406-L488)

## The Frozen-Model Classifier Registry

For frozen embeddings, the head is a standard sklearn estimator chosen from a small registry:

| Registry key | Estimator | Fixed construction |
|---|---|---|
| `random_forest` | `RandomForestClassifier` | `random_state` only |
| `logistic_regression` | `LogisticRegression` | `max_iter=5000`, `random_state` |
| `svc` | `SVC` | `probability=True` (required for ROC/PR scores), `random_state` |

Sources: [classify.py](src/scfm_cancer_eval/models/classify.py#L43-L48), [classify.py](src/scfm_cancer_eval/models/classify.py#L71-L80)

`train_classifier` fits on train, then returns predictions *and* probability scores for **both** train and test — the train-side outputs feed overfitting diagnostics. `SVC`'s `probability=True` is not cosmetic: the metric suite consumes `predict_proba` scores, and without it AUC/AUPRC would be undefined ([classify.py](src/scfm_cancer_eval/models/classify.py#L83-L102)).

Sources: [classify.py](src/scfm_cancer_eval/models/classify.py#L83-L102)

## Metrics Suite for Classification

The metrics contract is centralized in `eval_classifier`, shared by all three strategies and the finetuning branch:

| Metric | Binary | Multiclass | Notes |
|---|---|---|---|
| `AUC` | ROC AUC on positive-class score | Macro OVR `roc_auc_score` | NaN when a fold is single-class |
| `AUPRC` | `average_precision_score` | Macro-averaged on binarized labels | Robust to imbalance |
| `F1` / `Precision` / `Recall` | Macro | Macro | `zero_division=0` for degenerate folds |
| `Accuracy` | Scalar | Scalar | Straight comparison |
| per-class report | `classification_report` | Forced full label space | Rows for all classes even if absent in a fold |

The "forced full label space" detail matters in CV: an early-stopping holdout or a small fold may contain only one class; the implementation returns NaN for ranking metrics but still emits a complete report with `zero_division=0` rather than crashing ([eval.py](src/scfm_cancer_eval/evaluation/eval.py#L857-L942)). Visualization complements this with `plot_classifier`, a 2×2 figure: raw + normalized confusion matrices, per-class ROC curves, and per-class precision-recall curves ([eval.py](src/scfm_cancer_eval/evaluation/eval.py#L731-L802)).

Sources: [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L857-L942), [eval.py](src/scfm_cancer_eval/evaluation/eval.py#L731-L802)

## The Geneformer Finetuning Branch

Frozen-embedding classification treats the foundation model as a fixed feature extractor. The finetuning branch inverts this: `GFFineTuneModel` updates the **pretrained transformer weights themselves** for the classification objective, using HuggingFace's `BertForSequenceClassification` + `Trainer` with Geneformer's `DataCollatorForCellClassification` and `TranscriptomeTokenizer`. The training loop itself is delegated to shared utilities in `models/train_utils.py` (`train_classifier_cell`, `train_patient_classifier`, `save_results`, `get_splits_cv`), keeping the CV and saving semantics identical to the sklearn path ([gf_finetune.py](src/scfm_cancer_eval/models/gf_finetune.py#L26-L33)).

The config surface exposes the knobs that matter for finetune-vs-frozen comparisons:

| Parameter | Default | Purpose |
|---|---|---|
| `learning_rate` | `2e-5` | Standard BERT-class finetune LR |
| `weight_decay` | `0.01` | AdamW L2 regularization |
| `warmup_ratio` | `0.0` | LR warmup fraction |
| `freeze_layers` | `0` | Partial freezing — hybrid between frozen and full finetune |
| `max_number_genes` | `512` | Gene tokens per cell |
| `max_cells_per_bag` / `max_cells_per_patient` | `500` / `1000` | MIL-over-cells bagging limits |
| `mil_chunk_size` | `128` | Chunked MIL forward (memory control) |
| `gradient_checkpointing` | `true` | Activation recomputation trade-off |
| `checkpoint_chunks` | `false` | Optional per-chunk checkpointing |

Sources: [gf_finetune.py](src/scfm_cancer_eval/models/gf_finetune.py#L51-L100)

> [!TIP]
> Finetuning memory scales with cells-per-patient, not cells-per-dataset. Defaults (512 genes × 500-cell bags, fp32, chunked at 128, gradient checkpointing on) match the paper configuration — deviate only if you understand the VRAM interaction between `mil_chunk_size`, `checkpoint_chunks`, and `gradient_checkpointing`.

The repository ships dedicated run scripts for this branch (`run/eval_geneformer_V1-10M-i2048_finetune.sh`, `run/eval_geneformer_V2-104M-i4096_finetune.sh`) plus a hyperparameter sweep harness (`run/grid_search_finetune.py`), and the analysis layer (Paper Figure Notebooks) builds Fig 4 directly from the resulting metrics — finetune-vs-frozen, aggregation strategy, and parameter-count comparisons.

Sources: [gf_finetune.py](src/scfm_cancer_eval/models/gf_finetune.py#L26-L33), [run/grid_search_finetune.py](src/scfm_cancer_eval/run/grid_search_finetune.py), [eval_geneformer_V1-10M-i2048_finetune.sh](run/eval_geneformer_V1-10M-i2048_finetune.sh)

## Reproducibility Guarantees

Determinism is enforced at three levels: the runner seeds `random`/`numpy`/`torch` (with optional `torch.use_deterministic_algorithms`) before any model code executes ([run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L300-L323)); the classifier inherits that seed as `random_state` unless overridden in YAML ([run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L664-L665)); and every sklearn estimator is constructed with an explicit fixed seed via `make_classifier_estimator` ([classify.py](src/scfm_cancer_eval/models/classify.py#L71-L80)). Sklearn models have no epochs, so the diagnostic layer substitutes a **log-loss vs. training-size learning curve** with internal stratified CV, persisted alongside a `_history.csv` so the training dynamics of head models can be compared epoch-for-epoch against MIL's BCE curves ([classify.py](src/scfm_cancer_eval/models/classify.py#L180-L290)).

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L300-L323), [classify.py](src/scfm_cancer_eval/models/classify.py#L71-L80), [classify.py](src/scfm_cancer_eval/models/classify.py#L180-L290)

## Configuration Anatomy

A complete `classification` section, as consumed by `train_classifier`, looks like:

```yaml
classification:
  module: models.classify      # resolved to scfm_cancer_eval.models.classify
  class: ClassifierPipeline    # or GFFineTuneModel for finetuning
  viz: true
  eval: true
  params:
    model: random_forest       # registry key (frozen path)
    train_funcs: [avg, vote, mil]   # patient-level strategies
    cls_level: patient         # "patient" | "cell"
    embedding_col: X_geneformer     # injected from embedding stage
    label_map: {Pre: 0, Post: 1}    # or inherited from task/dataset
    cv: true                   # true | false | "loocv"
    onesplit: false
    random_state: 42
    mil:
      holdout_fraction: 0.2
      monitor: val_loss
      hidden_dim: 128
      epochs: 500
```

Note that `save_dir`, `embedding_col`, and `random_state` are **injected by the runner**, not authored — the config author only declares the strategy knobs. Results land as `cls_predictions_*.csv`, `cls_metrics_*.csv`, and `cls_report_*.csv` in the run's output directory ([classify.py](src/scfm_cancer_eval/models/classify.py#L50-L69)), which downstream tooling then aggregates.

Sources: [run_exp.py](src/scfm_cancer_eval/run/run_exp.py#L654-L685), [classify.py](src/scfm_cancer_eval/models/classify.py#L50-L69), [classify.py](src/scfm_cancer_eval/models/classify.py#L43-L48)

## Where This Fits in the Catalog

The classification tier depends conceptually on several siblings: the embedding it consumes is produced by the [Embedding Extractor Interface](10-embedding-extractor-interface), the metric definitions are formalized in [Benchmark Metrics Suite](11-benchmark-metrics-suite), the YAML structure shown above is composed by the [YAML Composition System](8-yaml-composition-system), and the split dictionaries come from [Data Loading and Preprocessing](9-data-loading-and-preprocessing). To see how finetuning runs are executed in isolated environments, continue to [Per-Model Docker Images](17-per-model-docker-images); to understand how these CSVs roll up into paper figures, see [Paper Figure Notebooks](24-paper-figure-notebooks).