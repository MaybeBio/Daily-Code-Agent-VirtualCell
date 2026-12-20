
![nanomirrors](https://github.com/windmirrorai/nanomirrors/blob/main/assets/nanomirrors.png?raw=true)

# Perturbation Response Prediction Workflow

Perturbation response prediction (PRP) is the task of forecasting how a cell's gene-expression profile will change under a genetic perturbation — given only its baseline (control) expression and the identity of the perturbation. This page walks through nanomirrors' complete PRP workflow: loading a validated perturbation dataset, assembling a model and trainer through the `Auto` facade, running the set-based training loop, and producing the quantitative evaluation reports. Everything here is grounded in two runnable entry points: the ~10-line Python example and the full command-line pipeline script.

If you have not yet run a nanomirrors model, read [Quick Start](2-quick-start) first; this page assumes you can install the package and have a GPU- or MPS-capable environment.

Sources: [README.md](/README.md#L33-L52), [example_perturbation_response_prediction.py](/example_perturbation_response_prediction.py#L1-L19)

## Workflow at a Glance

The entire workflow decomposes into four stages. Note the deliberate symmetry in the data contract: every split (train, val, test) retains the control cells, because the dataset samples covariate-matched controls on the fly at every step.

```mermaid
flowchart TD
    A["load_dataset<br/>Hub .h5ad or local file"] --> B["validate_adata<br/>schema check"]
    B --> C["split cells<br/>train / val / test + control"]
    C --> D["AutoTrainerForPerturbationResponsePrediction<br/>.from_model"]
    D --> E["PairedSetPerturbationDataset<br/>covariate-matched cell sets"]
    E --> F["train loop<br/>energy-distance loss"]
    F --> G{"validate every<br/>val_every steps"}
    G -->|"pearson_delta_all_genes improved"| H["save best_model.pt"]
    G -->|"patience exhausted"| I["early stop"]
    H --> J["load best checkpoint"]
    I --> J
    J --> K["trainer.test<br/>compute_perturbation_metrics"]
    K --> L["eval_results.npz +<br/>eval_metrics.json"]
```

Sources: [tasks/perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L107-L186), [models/state/training_state.py](/src/nanomirrors/models/state/training_state.py#L211-L365)

## The Minimal Entry Point

The tutorial script in the repository root is the fastest way to see the whole workflow. Three calls do all the work: `load_dataset` fetches a preprocessed perturbation dataset from Hugging Face, `AutoTrainerForPerturbationResponsePrediction.from_model` builds the model, its configuration, and the trainer in one shot, and `trainer.train` runs the optimization loop. Device selection follows a CUDA → MPS → CPU preference order.

```python
import torch
from nanomirrors.data import load_dataset
from nanomirrors.auto import AutoTrainerForPerturbationResponsePrediction

data = load_dataset("adamson2016")

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
if torch.backends.mps.is_available():
    device = torch.device("mps")

trainer = AutoTrainerForPerturbationResponsePrediction.from_model(
    model_name="State",
    n_genes=data.shape[1],
    device=device
)

history = trainer.train(train_data=data, val_data=None, checkpoint_path="./run")
```

Swapping models is a one-string change: `"State"` can become `"scGPT_human"`, `"Geneformer-V2-104M"`, or `"Geneformer-V1-10M"` — the facade resolves everything downstream from that name.

Sources: [example_perturbation_response_prediction.py](/example_perturbation_response_prediction.py#L1-L19), [tasks/perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L20-L26)

## Stage 1: Load, Validate, and Split

### Data sources and schema validation

`load_dataset` pulls a preprocessed perturbation dataset (e.g., `adamson2016`) from the Hub; the CLI additionally accepts a local `.h5ad` path (`--input`) or a remote URL (`--input_url`). Before anything touches the model, `validate_adata(data, type="perturbation")` enforces the PRP data contract:

| AnnData Slot | Key | Constraint |
|---|---|---|
| `obs` | `perturbation` | Non-null labels; baseline cells must be the token `"control"`; combinations joined with `"+"` |
| `obs` | `is_control` | Must be exactly consistent with `perturbation == "control"` |
| `uns` | `perturbation_method` | One of CRISPRi, CRISPRa, CRISPR-Cas9 |
| `uns` | `covariates` | List of `obs` columns used to group cells into matched sets during training |
| `uns` | `organism` | Organism identifier |
| `var` | `gene_symbol` | Gene symbols column |
| `var` | `gene_ensembl` | Ensembl ID column |

Validation also rejects degenerate datasets: at least two unique perturbation labels are required, and at least one cell must carry the `control` token.

Sources: [data/schema.py](/src/nanomirrors/data/schema.py#L24-L81), [tasks/perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L107-L115)

### Train/val/test splitting semantics

`get_train_val_test_data` reads the `split` column in `adata.obs`, which must contain the values `train`, `val`, `test`, and `control`. If the column is absent, the script assigns a random 70/10/20 split to the perturbed cells only, and labels all control cells `control`. Crucially, control cells are unioned into *every* split (`train_data = train ∪ control`, and likewise for val and test) — this guarantees the set-sampling layer can always draw matched controls, at training, validation, and test time.

Sources: [tasks/perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L28-L47), [tasks/perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L117-L127)

## Stage 2: One-Line Facade Assembly

`AutoTrainerForPerturbationResponsePrediction.from_model` is a composition root. It performs three registry lookups for the given `model_name` and wires the resolved pieces together: the trainer config class, the model class (instantiated via `from_pretrained` with your overrides), and the trainer class that binds model + config + device + logger + save directory.

```mermaid
flowchart LR
    U["from_model(model_name, n_genes)"] --> R["resolve_class<br/>registry dispatch"]
    R -->|"model"| M["StateForPerturbationResponsePrediction<br/>.from_pretrained"]
    R -->|"trainer_config"| TC["StateTrainerConfig"]
    R -->|"trainer"| T["StateTrainerForPerturbationResponsePrediction"]
    M --> T
    TC --> T
    T --> OUT["ready-to-train trainer"]
```

| `from_model` Parameter | Type | Purpose |
|---|---|---|
| `model_name` | `str` | Registry key; drives all three class resolutions |
| `n_genes` | `int` | Number of genes; becomes the model's input/output dimension |
| `trainer_config_params` | `dict` | Overrides trainer defaults, e.g. `{"batch_size": 64}` |
| `model_config_params` | `dict` | Overrides model defaults, e.g. `{"cell_set_size": 64, "use_multi_hot": True}` |
| `device` | `str`/`torch.device` | Target device (`cpu`, `cuda`, `mps`) |
| `logger` | `logging.Logger` | Optional logger for step-level messages |
| `save_dir` | `str` | Directory for checkpoints and logs |

> [!TIP]
> Despite the Hugging Face-style name, `from_pretrained` for the PRP State model **builds the model from scratch from its config** — it prints "No pretrained weights are loaded." The `n_genes` you pass directly sizes the input/output projection (`pert_dim` defaults to 5120 for ESM2-derived perturbation embeddings).

Sources: [auto/training_auto.py](/src/nanomirrors/auto/training_auto.py#L11-L51), [models/state/modeling_state.py](/src/nanomirrors/models/state/modeling_state.py#L216-L231), [tasks/perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L134-L152)

## Stage 3: Set-Based Training Loop

### How a training batch is built

Training does not operate on individual cells. `PairedSetPerturbationDataset` groups cells that share the same covariate values (taken from `data.uns['covariates']`, always including the `perturbation` column), shuffles each group, and chunks it into sets of `cell_set_size`, padding short groups by resampling from within the group. For each set, it then samples another `set_size` control cells **from the same covariate group**. Sampling happens on the fly, so pairings differ across epochs — a cheap, built-in augmentation.

```mermaid
flowchart TD
    A["group cells by set_covariates<br/>perturbation + covariates from uns"] --> B["shuffle and chunk into sets<br/>of cell_set_size, pad by resampling"]
    B --> C["sample set_size control cells<br/>from the same covariate group"]
    C --> D["exprs: S x G target set<br/>ctrl_exprs: S x G matched control set"]
    D --> E["input encoder builds model inputs"]
```

Sources: [data/perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L138-L306), [models/state/training_state.py](/src/nanomirrors/models/state/training_state.py#L221-L240)

### From batch to model inputs — and the target inversion

`StateInputEncoderForPerturbation` maps the generic batch to model tensors: `ctrl_exprs` becomes `basal_exprs` (the model input), `exprs` becomes `targets` (the training target), and the perturbation string is encoded either as a mean-pooled ESM2 embedding vector per perturbation (combinatorial perturbations split on `"+"` and averaged) or, with `use_multi_hot=True`, as a multi-hot vector over a perturbation vocabulary.

> [!TIP]
> Read the `input_key`/`target_key` defaults carefully: the model's *input* is the **control** expression and its *target* is the **post-perturbation** expression. The model is learning a control → perturbed transformation conditioned on the perturbation embedding, not denoising or reconstruction.

The training loss is an **energy distance** between the predicted and true perturbed expression distributions (`SamplesLoss(loss="energy")` from `geomloss`), which matches set-level distributions rather than individual cells. The trainer wraps each step in AMP autocast (bf16 preferred; fp16 with a `GradScaler` on CUDA) with gradient-norm clipping.

Sources: [models/state/input_encoding_state.py](/src/nanomirrors/models/state/input_encoding_state.py#L57-L109), [models/state/training_state.py](/src/nanomirrors/models/state/training_state.py#L15-L126)

### Trainer configuration and checkpoint policy

| Parameter | Default | Role |
|---|---|---|
| `lr` | `1e-3` | Adam learning rate |
| `max_steps` | `20000` | Hard optimization budget (step-based, not epoch-based) |
| `batch_size` | `32` | Number of cell sets per step |
| `amp` | `False` | Automatic mixed precision |
| `gradient_clip_norm` | `10.0` | Gradient clipping threshold |
| `val_every` | `100` | Steps between validation evaluations |
| `log_every` | `20` | Steps between logged train losses |
| `early_stopping_patience` | `40` | Consecutive validations without improvement before stopping |

Checkpoint selection and early stopping are driven by a single validation metric: **`pearson_delta_all_genes`** — the Pearson correlation between predicted and true *delta* expression (perturbed mean minus control mean) across all genes. When a validation run improves this metric, the best checkpoint is saved; 40 non-improving validations trigger early stopping. If `val_data=None` (as in the minimal example), a warning is logged and **no checkpoint is saved**.

Sources: [models/state/training_state.py](/src/nanomirrors/models/state/training_state.py#L15-L24), [models/state/training_state.py](/src/nanomirrors/models/state/training_state.py#L232-L291), [models/state/training_state.py](/src/nanomirrors/models/state/training_state.py#L366-L384)

## Stage 4: Test-Time Evaluation and Metrics

`trainer.test` rebuilds the dataset with `include_ctrl_ctrl_pairs=False`, so only genuinely perturbed cells are scored (control–control pairs would inflate metrics). Evaluation flattens all set outputs to per-cell predictions, groups them by *condition* — the combination of perturbation label and covariate values, formatted as `perturbation:X;covariate1:v1;...` — and then computes three metric families in `compute_perturbation_metrics`:

| Metric Family | Metrics | Interpretation |
|---|---|---|
| `expression` | `mse_all_genes`, `pearson_delta_all_genes`, `mse_de_genes`, `pearson_delta_de_genes`, `mse_top_de_genes`, `pearson_delta_top_de_genes`, `energy_distance` | Per-condition expression fidelity, computed against the covariate-matched control mean; DE gene subsets come from stored differential-expression results at FDR < 0.05 |
| `differential_expression` | DEG set overlap (`deg_set_overlap`, a Recall@N against ground-truth DE genes), `logfc_spearman`, `direction_agreement` | Whether the model reproduces the *identity, ranking, and sign* of the perturbation's gene program (Wilcoxon DE via scanpy) |
| `perturbation_discrimination` | `cds`, `global_distance_spearman` (+ p-value), `global_distance_pearson` (+ p-value), `mAP@k` | Whether perturbations remain separable in predicted space — the global geometry of the perturbation landscape |

Per-condition metrics are averaged across conditions (skipping NaNs) into the three top-level keys returned by the evaluation, and the same structure is reused for validation metrics during training.

Sources: [evaluation/perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L756-L823), [evaluation/perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L163-L262), [evaluation/perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L716-L754), [models/state/training_state.py](/src/nanomirrors/models/state/training_state.py#L346-L365)

## The Full CLI Pipeline

For reproducible experiments with logging, seeding, and artifact persistence, use the unified task script instead of the minimal example. It adds deterministic seeding (`seed_everything`, default seed 42), structured logging, a `train`/`test` mode switch, and writes all artifacts to `{save_root}/{input_name}/{model}/`:

| Artifact | Content |
|---|---|
| `run.log` | Arguments and step-level training/validation logs |
| `training_history.json` | `train_losses`, `val_losses`, `metrics_history` |
| `best_model.pt` | Model and optimizer state, `global_step`, both configs (for exact reload) |
| `eval_results.npz` | `preds`, `gts`, `perturbations`, `covariates`, plus all test metrics |
| `eval_metrics.json` | Aggregated test metrics and perturbation counts per split |

```bash
python src/nanomirrors/tasks/perturbation_response_prediction.py \
    --input_name adamson2016 --model State --mode train
```

| CLI Flag | Default | Notes |
|---|---|---|
| `--input` / `--input_url` | `None` | Local `.h5ad` path or download URL (local takes precedence) |
| `--input_name` | `adamson2016` | Registered Hub dataset name |
| `--split_col` | `split` | Must contain `train`, `val`, `test`, `control` |
| `--model` | `State` | Any registry model (`list_models()`) |
| `--batch_size` | `None` | Trainer config override |
| `--cell_set_size` | `None` | Model config override |
| `--use_multi_hot` | flag | Switch perturbation encoding from ESM2 features to multi-hot |
| `--mode` | `train` | `train` or `test` |
| `--save_root` | `./prp_run` | Output directory root |
| `--seed` | `42` | Seeds Python, NumPy, and PyTorch |
| `--no_logging` / `--debug` | flags | Disable file logging / enable per-step prints |

The Python API and the CLI are two front doors to the same pipeline:

| Aspect | Python API (example script) | CLI task script |
|---|---|---|
| Splits | You supply `train_data`/`val_data` yourself | Automatic from `split` column (or random 70/10/20) |
| Checkpointing | Only if you pass `val_data` | Automatic, best-on-`pearson_delta_all_genes` |
| Seeding | Manual (call `seed_everything` if needed) | Automatic, `--seed` |
| Evaluation | Separate `trainer.test` call | Built in after training, artifacts written |
| Best for | Notebooks, custom loops, experimentation | Reproducible benchmark runs |

Sources: [tasks/perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L64-L84), [tasks/perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L141-L198), [models/state/training_state.py](/src/nanomirrors/models/state/training_state.py#L366-L384)

## Troubleshooting

| Symptom (error message) | Root Cause | Fix |
|---|---|---|
| `Covariates not found in data.uns['covariates']` | `train()`/`test()` require the covariate list in `uns` | Ensure your AnnData carries `uns['covariates']` (validated upstream by `validate_adata`) |
| `Split column 'split' not found in adata.obs` | No split annotations | Harmless — a random 70/10/20 split is assigned to perturbed cells, control labeled `control` |
| `is_control inconsistent with perturbation` | `is_control` disagrees with the `control` token | Set `is_control = (obs['perturbation'] == 'control')` |
| `No control perturbations found...` | Baseline cells not labeled `control` | Relabel baseline condition as `control` |
| `Only one unique perturbation found` | Degenerate dataset | Provide at least two distinct perturbation labels |
| `[Warning] Validation loader is not provided. No checkpoint will be saved.` | `val_data=None` passed to `train` | Pass a validation split to enable checkpointing and early stopping |
| `Not enough significant DE genes found for condition ...` | Condition has ≤ 1 significant DE gene at the FDR threshold | DE-gene metrics are skipped for that condition; expression metrics still computed |
| `[Warning] Using multi-hot encoding ... is not ideal` | `use_multi_hot=True` | Prefer ESM2 pretrained perturbation features for unseen-perturbation generalization |

Sources: [data/schema.py](/src/nanomirrors/data/schema.py#L24-L81), [models/state/training_state.py](/src/nanomirrors/models/state/training_state.py#L221-L244), [evaluation/perturbation_eval.py](/src/nanomirrors/evaluation/perturbation_eval.py#L163-L262), [models/state/input_encoding_state.py](/src/nanomirrors/models/state/input_encoding_state.py#L26-L31)

## Suggested Reading Path

This page showed the workflow end-to-end at the *how-to* level. To go deeper, follow the catalog: the registry mechanics behind `resolve_class` are dissected in [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution) and [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer); the AnnData contract in full detail in [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions) and [Hub Dataset Loading and Caching](15-hub-dataset-loading-and-caching); the pairing math in [Control-Cell Pairing Strategies](17-control-cell-pairing-strategies); the loop internals (AMP, early stopping) in [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping); the metric definitions in [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis); and the model behind this workflow in [State Bidirectional Set Transformer](12-state-bidirectional-set-transformer). For operating the CLI beyond this task, see [CLI Commands Reference](5-cli-commands-reference).
