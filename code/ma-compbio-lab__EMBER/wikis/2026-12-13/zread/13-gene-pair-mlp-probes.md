

The gene-pair MLP probe is the evaluation head Ember uses to convert frozen gene embeddings into predictions for **pairwise benchmark tasks**: does a perturbation change a gene's expression (perturbation response), and what is the signed quantitative interaction between two CRISPR knockouts (genetic interaction). The probe itself is deliberately tiny — a few-layer MLP over **concatenated pair embeddings** — so that benchmark scores reflect the quality of the embeddings being tested, not the capacity of the probe. This page explains the probe architecture, the data assembly rules, the training/selection protocol, and the metrics it reports.

Sources: [pairs.py](ember/eval/pairs.py#L1-L12), [run_pairs.py](ember/eval/run_pairs.py#L1-L23)

## Position in the Evaluation Framework

The probe is one of three evaluation drivers, selected by the `evaluator` key in a Hydra config under `configs/eval/`. When a config sets `evaluator: pairs`, the single entry point `evaluate.py` dispatches to `ember.eval.run_pairs`; the drug-response driver is a separate page ([Drug Response DeepSet Regression](14-drug-response-deepset-regression)) and the residual scoring it can call into is covered by [Genetic Interaction Residual Metrics](15-genetic-interaction-residual-metrics). Four benchmark families route through this probe: `pert_response_*` and `genetic_interaction`.

```mermaid
flowchart LR
    A["evaluate.py<br/>Hydra entry point"] -->|evaluator: pairs| B["ember.eval.run_pairs.run"]
    A -->|evaluator: drug| C["ember.eval.run_drug<br/>(separate page)"]
    B --> D["ember.eval.pairs<br/>model + training + metrics"]
    D --> E["MLPConcat probe"]
    D --> F["train_model + sweep"]
    D --> G["residual_auprc_any<br/>(regression only)"]
    B --> H["configs/eval/*.yaml<br/>task + sweep + criteria"]
    B -.->|"residual_metrics: true"| I["ember.eval.gi_residual"]
```

Sources: [evaluate.py](evaluate.py#L24-L39), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L29), [pert_response_unseen_pert.yaml](configs/eval/pert_response_unseen_pert.yaml#L21)

The input contract is a **task CSV** with one row per gene pair (columns named by `gene_columns`, defaulting to `['pert', 'gene']`), a label column, and one or more `split_N` columns holding `train` / `val` / `test` assignments (any other value, e.g. `exclude`, drops the row for that fold). The split semantics — which genes are held out and why — are the domain of [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits); this page covers what the probe does with them. Embeddings arrive via a pickle, either flat `{gene: vector}` or nested `{cell_line: {gene: vector}}`; the pickle format itself is documented in [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models).

Sources: [run_pairs.py](ember/eval/run_pairs.py#L1-L8), [pairs.py](ember/eval/pairs.py#L1-L12)

## End-to-End Flow per Fold

The driver iterates over every `split_N` / `foldN` column found in the task CSV (optionally capped to the first N via `max_folds`). For each fold it independently filters, trains, selects, and scores:

```mermaid
flowchart TD
    S["Task CSV rows for fold_N"] --> F["filter_missing_rows<br/>drop pairs whose genes lack embeddings"]
    F --> P["prepare_data<br/>X: (N, 2, D), y: (N,)"]
    P --> SW["Hyperparameter sweep<br/>cartesian product of lr × bs × wd × dropout × hidden × layers"]
    SW --> T["train_model<br/>Adam/AdamW + BCE/MSE + early stopping"]
    T --> SEL["Keep best-val model<br/>(strict ties: earlier combo wins)"]
    SEL --> EV["evaluate_model on test<br/>sigmoid probs or raw outputs"]
    EV --> IMP["Re-attach missing-gene test rows<br/>scored at train base rate (source='imputed')"]
    IMP --> M["Metrics: per-cell-line + pooled<br/>+ macro per-gene (classification)"]
    M --> OUT["{embed_name}_mlp_summary.csv<br/>{embed_name}_mlp_preds.csv"]
```

Sources: [run_pairs.py](ember/eval/run_pairs.py#L107-L158), [pairs.py](ember/eval/pairs.py#L338-L353)

## The MLPConcat Architecture

The probe model is a single class, `MLPConcat`, whose forward pass flattens a `(batch, 2, dim)` input into `(batch, 2*dim)` and pushes it through `n_layers` blocks of `Linear → ReLU (→ Dropout if p > 0)`, ending with `Linear(hidden, 1)`. The concatenation is order-sensitive: `gene_columns` order defines the layout, e.g. `[library_gene, query_gene]` becomes `[lib || query]`. This is the only fusion strategy supported — `run()` rejects any config that sets `model_type` or `fusion_strat` to anything other than `mlp` / `concat`, and `missing_gene_strategy` other than `filter`.

Sources: [pairs.py](ember/eval/pairs.py#L103-L125), [run_pairs.py](ember/eval/run_pairs.py#L61-L64), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L40-L41)

One subtle but deliberate detail: dropout layers are **only inserted when `p > 0`**, so a `dropout=0.0` model has an identical parameter layout — and therefore an identical RNG stream at initialization — to the no-dropout case. Combined with `seed_everything` (which seeds `random`, `numpy`, `torch`, and CUDA, and sets `cudnn.deterministic=True` / `benchmark=False`), this makes runs bit-for-bit reproducible across sweep arms.

Sources: [pairs.py](ember/eval/pairs.py#L33-L42), [pairs.py](ember/eval/pairs.py#L104-L108)

| Component | Detail |
|---|---|
| Input shape | `(batch, 2, dim)`, flattened to `(batch, 2·dim)` |
| Hidden blocks | `n_layers × [Linear → ReLU (→ Dropout if p > 0)]` |
| Output | Single logit (`Linear(hidden, 1)`, squeezed) |
| Classification loss | `BCEWithLogitsLoss` |
| Regression loss | `MSELoss` |
| Optimizers | `adam` (default) or `adamw`, both with `weight_decay` |

Sources: [pairs.py](ember/eval/pairs.py#L110-L125), [pairs.py](ember/eval/pairs.py#L191-L199)

## Pair Tensor Assembly and Contextual Lookup

`prepare_data` converts dataframe rows into tensors in **dataframe row order**, stacking each row's gene vectors into an `(N, 2, D)` float32 array. The lookup honors the two embedding pickle shapes: flat pickles index `embeds[gene]`; nested (cell-line-specific) pickles index `embeds[cell_type][gene]` using each row's `ct_column` value, so every cell line is evaluated against its **own contextual embeddings** rather than a shared one. This cell-line-aware behavior is what the `ct_specific: true` + `ct_column: cell_line` config keys trigger; nested pickles are auto-detected at load time by checking whether the first value is itself a dict.

Sources: [pairs.py](ember/eval/pairs.py#L45-L55), [pairs.py](ember/eval/pairs.py#L80-L90), [run_pairs.py](ember/eval/run_pairs.py#L79-L91)

Missing-gene handling differs by split, and this asymmetry is the most important fairness rule in the pipeline. Train and val rows whose genes are absent from the embedding are simply filtered out, but **test rows with missing genes are kept and scored at the training base rate** (the train mean label). Because every embedding is imputed at its own base rate on the same full test set, embeddings with different gene coverage remain directly comparable — an embedding that knows more genes cannot gain an artificial edge from simply dropping harder test rows. The predictions CSV tags each row's provenance as `source='model'` or `source='imputed'`. With nested embeddings the filtering is per-cell-line: a row is kept only if its genes exist in *its own* cell line's gene set.

Sources: [run_pairs.py](ember/eval/run_pairs.py#L144-L153), [run_pairs.py](ember/eval/run_pairs.py#L163-L172), [run_pairs.py](ember/eval/run_pairs.py#L218-L228), [pairs.py](ember/eval/pairs.py#L58-L77)

> [!TIP]
> The base-rate imputation is why the train base rate is printed per fold — it is also the exact score assigned to imputed test pairs. When auditing summary CSVs, remember that reported test metrics are computed over *all* test rows, model-scored and imputed alike; per-row provenance is only available in the `*_mlp_preds.csv` file.

## Training Protocol: Early Stopping and Model Selection

`train_model` runs full-batch-style epochs over DataLoaders with early stopping driven by a pluggable **validation selection criterion**. Each epoch trains on all train batches, evaluates on the validation set, and compares the criterion score against the best so far with tolerance `tol`; on improvement it snapshots the model weights (cloned to CPU) and resets the patience counter, stopping after `patience` non-improving epochs. At the end the model is restored to its best epoch. A `nan` criterion score never counts as an improvement, so a degenerate validation configuration cannot hijack early stopping.

Sources: [pairs.py](ember/eval/pairs.py#L177-L287), [pairs.py](ember/eval/pairs.py#L266-L287)

Three selection criteria are supported, and the direction of comparison flips accordingly:

| Criterion | Task type | Score | Direction | Notes |
|---|---|---|---|---|
| `loss` (default) | both | validation loss | lower is better | Plain early stopping |
| `auroc` / `auprc` | classification | metric on sigmoid probs | higher is better | Only honored for classification |
| `residual_auprc_any` | regression | residual AUPRC (below) | higher is better | Requires `val_residual_ctx` arrays |

Sources: [pairs.py](ember/eval/pairs.py#L183-L206), [pairs.py](ember/eval/pairs.py#L242-L258)

## Residual-Based Selection for Signed GI Regression

For the genetic-interaction task, raw validation loss is a poor selector: qGI scores carry strong per-library and per-query main effects that dominate MSE while being biologically uninteresting. `residual_auprc_any` addresses this by computing, within the validation set, a **two-way additive residual** of the probe's own predictions:

```
R = pred − mean_lib(pred) − mean_query(pred) + grand_mean
```

and then scoring `|R|` against a binarized ANY-interaction label: positives are significant interactions (`|qGI| > 0.3` **and** `FDR < 0.1`), negatives are confident zeros (`|qGI| < 0.05` **and** `FDR > 0.5`), and ambiguous rows are excluded. The model that best recovers *interaction* signal after main-effect correction wins the sweep — not the model that best fits raw qGI. The four thresholds are module-level constants that **must stay in sync** with `ember/eval/gi_residual.py`, which applies the identical binarization to test-time predictions when `residual_metrics: true`.

```mermaid
flowchart LR
    P["val predictions"] --> R["Two-way residual<br/>remove lib + query main effects"]
    Q["val qGI + FDR columns"] --> B["Binarize: pos = |qGI|>0.3 & FDR<0.1<br/>neg = |qGI|<0.05 & FDR>0.5<br/>ambiguous excluded"]
    R --> A["AUPRC of |R| vs ANY label"]
    B --> A
    A --> S["Sweep selection + early stopping"]
```

Sources: [pairs.py](ember/eval/pairs.py#L129-L170), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L12-L21)

The criterion is wired up in `run_fold`, which validates that `gene_columns` has exactly `[library, query]` ordering, verifies the required columns exist in the validation dataframe (including the FDR column, configurable via `residual_fdr_col`, defaulting to `FDR`), and passes library/query IDs plus qGI/FDR arrays aligned to the unshuffled validation loader order. If every sweep arm produces a `nan` score, `run_fold` raises rather than silently selecting a model.

Sources: [pairs.py](ember/eval/pairs.py#L356-L380), [pairs.py](ember/eval/pairs.py#L425-L430)

## Per-Fold Hyperparameter Sweep

Each fold runs an independent **cartesian-product sweep** over up to six dimensions (`lr`, `batch_size`, `weight_decay`, `dropout`, `hidden_dim`, `n_layers`; the last two may fall back to the config's top-level `hidden_dim` / `n_layers`). Every combination trains a fresh `MLPConcat` with the fold's early-stopping protocol, and the combination with the best validation criterion wins. Tie-breaking is strict — a later combination must strictly beat the incumbent, so ties keep the earlier arm and the RNG stream stays deterministic given the seed.

Sources: [pairs.py](ember/eval/pairs.py#L386-L423)

| Sweep dimension | pert_response_unseen_pert | genetic_interaction |
|---|---|---|
| `lr` | [1e-2, 1e-3, 1e-4] | [1e-3, 1e-4] |
| `batch_size` | [256, 512] | [256] |
| `weight_decay` | [0.0, 0.01] | [0.0, 0.01] |
| `dropout` | [0.0, 0.1] | [0.0] |
| `hidden_dim` / `n_layers` (defaults) | 128 / 2 | 256 / 4 |
| Combinations per fold | 24 | 4 |

Sources: [pert_response_unseen_pert.yaml](configs/eval/pert_response_unseen_pert.yaml#L41-L61), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L48-L69)

The two shipped configs also diverge in optimizer and selection criterion, illustrating the two configuration families:

| Setting | Pert-response (classification) | Genetic interaction (regression) |
|---|---|---|
| `gene_columns` | `[pert, gene]` | `[library_gene, query_gene]` |
| `label_col` | `label` (binary) | `qGI` (signed float) |
| `optimizer` | `adamw` | unset → `adam` (intentional, per config note) |
| `val_selection_criteria` | `auroc` | `residual_auprc_any` |
| `residual_metrics` | not set | `true` (adds test-time residual scoring) |
| `ct_specific` / `ct_column` | `true` / `cell_line` | `true` / `cell_line` (HAP1 only) |

Sources: [pert_response_unseen_pert.yaml](configs/eval/pert_response_unseen_pert.yaml#L31-L54), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L23-L62)

## Module Interaction Map

The responsibilities are split cleanly between an orchestration module and a library module:

```mermaid
classDiagram
    class run_pairs {
        +run(cfg) evaluate.py dispatch target
        +load_embeddings(path) pickle -> dict
        -fold loop / base-rate imputation
        -summary + preds CSV output
    }
    class pairs {
        +MLPConcat probe model
        +prepare_data / filter_missing_rows
        +train_model early stopping
        +run_fold sweep per fold
        +residual_auprc_any selection
        +compute_metrics / compute_regression_metrics
        +compute_macro_metrics(_pooled)
    }
    class evaluate_py {
        +main(cfg) Hydra entry
    }
    class gi_residual {
        +run() test-time residual AUPRC/AUROC
    }
    evaluate_py --> run_pairs : evaluator=pairs
    run_pairs --> pairs : training + metrics helpers
    run_pairs --> gi_residual : residual_metrics=true
```

Sources: [evaluate.py](evaluate.py#L24-L39), [run_pairs.py](ember/eval/run_pairs.py#L33-L40), [run_pairs.py](ember/eval/run_pairs.py#L291-L297)

## Metrics and Reporting

Metric computation branches on `task_type`. Classification converts logits to sigmoid probabilities (at evaluation *and* inside the training loop's criterion scoring) and reports six metrics with hard decisions thresholded at 0.5; regression reports Pearson, Spearman, MSE, and RMSE on raw outputs. After re-attaching imputed test rows, metrics are recomputed so every reported number covers the identical full test set.

Sources: [pairs.py](ember/eval/pairs.py#L290-L335), [run_pairs.py](ember/eval/run_pairs.py#L163-L179)

| Metric group | Classification | Regression |
|---|---|---|
| Standard | AUROC, AUPRC, F1, precision, recall, accuracy (τ = 0.5) | Pearson, Spearman, MSE, RMSE |
| Macro per-column | Mean AUROC/AUPRC over unique values of each gene column | — |
| Macro pooled | Mean AUROC/AUPRC over genes gathered across *all* gene columns | — |
| Granularity | One row per (fold, cell line) plus a pooled `all` row | Same |

Sources: [pairs.py](ember/eval/pairs.py#L439-L492), [run_pairs.py](ember/eval/run_pairs.py#L181-L212)

Two reporting details matter for interpretation. First, macro metrics exist **only for classification**, and each gene's sub-metric is skipped when its rows contain a single class (`len(np.unique(y_true)) < 2`), so `n_{col}_evaluated` reflects how many genes actually contributed. Second, with `ct_specific` enabled the summary contains per-cell-line rows that inherit the winning sweep hyperparameters, and the final console summary prints mean ± std across folds per cell line.

Sources: [run_pairs.py](ember/eval/run_pairs.py#L231-L253), [run_pairs.py](ember/eval/run_pairs.py#L255-L276), [pairs.py](ember/eval/pairs.py#L450-L457)

## Running a Probe Evaluation

Both variants below work because `embed_path` falls back to `${root}/embeddings/${embed_name}.pkl`, and sweep dimensions can be overridden per-run via Hydra dot-notation:

```bash
# Classification on one cell line
python evaluate.py --config-name pert_response_unseen_pert cell_line=k562 \
    embed_name=ember_base_pert_response

# Regression with an explicit pickle
python evaluate.py --config-name genetic_interaction embed_path=embeddings/my.pkl embed_name=my

# Shrink the sweep / limit folds while iterating
python evaluate.py --config-name pert_response_cross_cellline cell_line=hepg2 \
    embed_name=ember_base_pert_response sweep.lr=[1e-3] max_folds=2
```

Outputs land in the config's `output_dir` as `{embed_name}{name_suffix}_mlp_summary.csv` (one row per fold/cell line) and `{embed_name}{name_suffix}_mlp_preds.csv` (one row per test pair, including imputed ones). If you need to build an embedding pickle for a custom model first, follow the contract in [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models), then the hands-on steps in [Extracting Contextual Gene Embeddings](4-extracting-contextual-gene-embeddings).

Sources: [run_pairs.py](ember/eval/run_pairs.py#L10-L23), [run_pairs.py](ember/eval/run_pairs.py#L278-L289)

> [!TIP]
> The probe trains a fresh model for *every* (fold × sweep combination). With the default pert-response sweep that is 10 folds × 24 arms = 240 training runs per embedding, each up to 200 epochs — so `sweep.lr=[1e-3] max_folds=2` is the idiomatic smoke-test override before committing to a full evaluation.

## Verifying the Contract

`tests/test_eval_pairs.py` exercises the whole pipeline synthetically: it builds a nested two-cell-line pickle with two genes deliberately dropped from one cell line (forcing the per-cell-line filter and base-rate imputation paths), generates classification and regression CSVs with two folds each, runs `run()` end to end with `max_epochs=2`, and asserts on the output CSVs. It also constructs regression rows with the same strong-interaction / confident-zero structure the residual criterion expects, keeping the GI path covered. Run it with `pytest tests/test_eval_pairs.py`; the broader reproducibility story is in [Testing and Reproducibility](19-testing-and-reproducibility).

Sources: [tests/test_eval_pairs.py](tests/test_eval_pairs.py#L1-L75)

**Where to go next**: for how the `split_N` folds are constructed and what is held out, see [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits); for how the residual thresholds connect to signed-GI scoring at test time, see [Genetic Interaction Residual Metrics](15-genetic-interaction-residual-metrics); for the sibling evaluator over single-gene drug tasks, see [Drug Response DeepSet Regression](14-drug-response-deepset-regression).