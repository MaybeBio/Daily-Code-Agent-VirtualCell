

![nanomirrors](https://github.com/windmirrorai/nanomirrors/blob/main/assets/nanomirrors.png?raw=true)

This page is the complete reference for every command-line entry point in nanomirrors: what each command does, every argument it accepts, its defaults, and the artifacts it produces. nanomirrors takes a distinctive approach to its CLI — there is no installed `nanomirrors` shell command. Instead, the "CLI" is a set of standalone `argparse` scripts living in `src/nanomirrors/tasks/`, which you invoke directly with `python`. Once you finish this page, you will be able to run embedding inference, perturbation response prediction training, and baseline evaluations entirely from the terminal.

Sources: [README.md](README.md#L86-L105), [pyproject.toml](pyproject.toml#L1-L24)

## How the nanomirrors CLI Works

Before memorizing flags, it helps to understand the design. The project ships no console-script entry points — `pyproject.toml` defines only package metadata and dependencies, with no `[project.scripts]` section — and the root `main.py` is a placeholder that simply prints a hello message. All real command-line behavior lives in six self-contained scripts under `src/nanomirrors/tasks/`, each built with Python's standard `argparse` module. To run any command, first install the package (see [Quick Start](2-quick-start)), then `cd` into `src/nanomirrors` and execute `python tasks/<script>.py` with flags of the form `--flag value`; boolean flags like `--debug` are set simply by including them. Every script also supports `-h` to print its own help text.

Architecturally, these scripts are thin command-line shells over the library's unified API layer: the embedding script calls `AutoModel` and `AutoInputEncoder`, while the perturbation scripts call `AutoTrainerForPerturbationResponsePrediction` or concrete trainer classes. The diagram below shows this layering — commands on top, the auto facades in the middle, and the registry/data layer underneath.

```mermaid
flowchart TD
    subgraph CLI["CLI scripts (src/nanomirrors/tasks/)"]
        E["embedding.py"]
        P["perturbation_response_prediction.py"]
        SP["state_prp.py"]
        SG["scgpt_prp.py"]
        G["geneformer_prp.py"]
        B["baselines_prp.py"]
    end
    subgraph API["Unified API layer (nanomirrors.auto)"]
        AM["AutoModel"]
        AIE["AutoInputEncoder"]
        AT["AutoTrainerForPerturbationResponsePrediction"]
    end
    R["registry.py — _CHECKPOINTS"]
    D["data/load.py — _DATASETS (Hugging Face Hub)"]

    E --> AM
    E --> AIE
    P --> AT
    SP & SG & G --> AT
    AM --> R
    AIE --> R
    AT --> R
    AT --> D
    P --> D
```

Sources: [main.py](main.py#L1-L7), [pyproject.toml](pyproject.toml#L1-L24), [src/nanomirrors/tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L84-L92), [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L148-L156)

## Command Map at a Glance

The six scripts divide into three functional groups: **embedding** (one script), **perturbation response prediction (PRP)** (four scripts), and **baselines** (one script). The table below is your index — pick a row, and the corresponding section below gives you the full argument reference.

| Script | Purpose | Default model | Custom local/URL data? |
|---|---|---|:---:|
| `tasks/embedding.py` | Compute cell or gene embeddings from an `.h5ad` file | `scGPT_human` | ✅ |
| `tasks/perturbation_response_prediction.py` | Unified PRP training + evaluation for any supported model | `State` | ✅ |
| `tasks/state_prp.py` | PRP for the State model only | `State` | ❌ |
| `tasks/scgpt_prp.py` | PRP for scGPT only | `scGPT_human` | ❌ |
| `tasks/geneformer_prp.py` | PRP for Geneformer only | `Geneformer-V2-104M` | ❌ |
| `tasks/baselines_prp.py` | Trivial reference baselines to compare against | `train-mean` | ❌ |

If you are unsure which command to run, follow the decision flow:

```mermaid
flowchart TD
    A["What do you want to do?"] --> B{"Task?"}
    B -->|"Cell / gene embeddings"| C["tasks/embedding.py"]
    B -->|"Perturbation response prediction"| D{"Entry point?"}
    D -->|"Recommended (unified, most options)"| E["tasks/perturbation_response_prediction.py"]
    D -->|"Inspect model-specific script"| F["state_prp.py / scgpt_prp.py / geneformer_prp.py"]
    B -->|"Reference lower bound"| G["tasks/baselines_prp.py"]
```

Sources: [src/nanomirrors/tasks/baselines_prp.py](src/nanomirrors/tasks/baselines_prp.py#L17-L18), [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L20-L24)

## `tasks/embedding.py` — Compute Cell or Gene Embeddings

This command loads an `.h5ad` dataset, runs it through a pretrained model, and saves an L2-normalized embedding matrix to a `.npy` file. If you pass no input at all, it automatically downloads a demo dataset (Tabula Sapiens lung data from CellxGene) to `downloaded_data/tmp.h5ad`. The three most common invocations, straight from the README:

```bash
# From src/nanomirrors — demo data, downloaded automatically
python tasks/embedding.py \
    --model scGPT_human \
    --output embeddings.npy

# A local .h5ad file
python tasks/embedding.py \
    --model Geneformer-V2-104M \
    --input /path/to/local.h5ad \
    --output /path/to/embeddings.npy

# A remote .h5ad file
python tasks/embedding.py \
    --model scGPT_human \
    --input_url https://example.com/data.h5ad \
    --output embeddings.npy
```

Sources: [README.md](README.md#L86-L105), [src/nanomirrors/tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L13-L14)

### Embedding parameters

| Flag | Type | Default | Description |
|---|---|---|---|
| `--input` | str | *none* | Path to a local `.h5ad` file. When set, it takes precedence over `--input_url`. |
| `--input_url` | str | CellxGene demo URL | URL of a remote `.h5ad` file; downloaded to `downloaded_data/tmp.h5ad`. Ignored if `--input` is given. |
| `--output` | str | `embeddings.npy` | Where to save the `.npy` embedding matrix. |
| `--batch_size` | int | `32` | Batch size for the inference DataLoader. |
| `--model` | str | `scGPT_human` | One of: `scGPT_human`, `StateTransition`, `Geneformer-V2-104M`, `Geneformer-V1-10M`. |
| `--mode` | str | `cell` | `cell` produces one vector per cell, shape `(N, D)`; `gene` produces per-gene embeddings, shape `(N, G, D)`. |

Sources: [src/nanomirrors/tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L28-L39)

### What happens when you run it

The execution pipeline is fixed — you control it only through the flags above. Data is loaded from `--input` or downloaded from `--input_url`; gene identifiers are normalized automatically via `add_gene_symbol_and_ensembl`; the model and its input encoder are resolved from the registry; inference runs in mixed precision on the best available device (CUDA → Apple MPS → CPU); and results are L2-normalized along the last dimension before being saved.

```mermaid
flowchart LR
    A["--input or --input_url"] --> B["Load AnnData"]
    B --> C["Gene ID normalization"]
    C --> D["CellDataset + DataLoader"]
    D --> E["AutoModel + AutoInputEncoder"]
    E --> F["AMP inference loop"]
    F --> G["L2 normalize"]
    G --> H["--output .npy"]
```

Note the model-to-gene-format mapping built into the script: `scGPT_human` and `StateTransition` consume gene symbols, while both Geneformer checkpoints consume Ensembl IDs — this selection is automatic, so you never need to specify it.

> [!TIP]
> The `--model` choices include `StateTransition`, but the model registry (`registry.py`) registers only `scGPT_human`, `Geneformer-V2-104M`, `Geneformer-V1-10M`, and `State`. Passing `StateTransition` will pass argparse validation yet fail at load time with `ValueError: Unsupported checkpoint`. Stick to the four registry names.

Sources: [src/nanomirrors/tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L44-L92), [src/nanomirrors/tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L118-L129), [src/nanomirrors/tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L21-L26), [src/nanomirrors/auto/registry.py](src/nanomirrors/auto/registry.py#L25-L30)

## `tasks/perturbation_response_prediction.py` — Unified PRP Training and Evaluation

This is the recommended, feature-complete entry point for perturbation response prediction. It trains a chosen model on a perturbation dataset, then loads the best checkpoint and evaluates it on the held-out test split — all in one invocation. It can pull a preprocessed dataset from the Hugging Face Hub by name, or consume your own local/remote `.h5ad` file (the required AnnData schema is covered in [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions)).

```bash
# From src/nanomirrors — the canonical example
python tasks/perturbation_response_prediction.py \
    --input_name adamson2016 \
    --model State \
    --mode train

# Train on your own local dataset
python tasks/perturbation_response_prediction.py \
    --input /path/to/custom.h5ad \
    --model State

# Evaluate a previously trained checkpoint
python tasks/perturbation_response_prediction.py \
    --input_name adamson2016 \
    --model State \
    --mode test
```

Sources: [README.md](README.md#L130-L153), [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L61-L81)

### PRP parameters

| Group | Flag | Type | Default | Description |
|---|---|---|---|---|
| Data | `--input` | str | *none* | Local `.h5ad` path; highest data precedence. |
| Data | `--input_url` | str | *none* | Remote `.h5ad` URL; used only if `--input` is absent. |
| Data | `--input_name` | str | `adamson2016` | Hub dataset name; valid choices are `adamson2016`, `arc_replogle_nadig`, `norman2019`. Used only when neither `--input` nor `--input_url` is set. |
| Data | `--split_col` | str | `split` | `.obs` column holding `train`/`val`/`test`/`control` labels. If missing, cells are randomly split 70/10/20 while control cells are preserved as `control`. |
| Model | `--model` | str | `State` | Generated at runtime from the model registry: `scGPT_human`, `Geneformer-V2-104M`, `Geneformer-V1-10M`, `State`. |
| Model | `--batch_size` | int | *trainer default* | Overrides the trainer config only when supplied. |
| Model | `--cell_set_size` | int | *model default* | Overrides the model config only when supplied (relevant to State-style cell-set models). |
| Model | `--use_multi_hot` | flag | off | Enables multi-hot perturbation encoding. |
| Run | `--mode` | str | `train` | `train` trains then evaluates; `test` skips training and evaluates an existing checkpoint. |
| Run | `--seed` | int | `42` | Seeds Python, NumPy, and PyTorch (including cuDNN deterministic mode). |
| Run | `--debug` | flag | off | Enables debug mode in the trainer loop. |
| Output | `--save_root` | str | `./prp_run` | Root directory for all run artifacts. |
| Output | `--no_logging` | flag | off | Disables writing `run.log`. |

Sources: [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L62-L81), [src/nanomirrors/data/load.py](src/nanomirrors/data/load.py#L7-L11), [src/nanomirrors/data/load.py](src/nanomirrors/data/load.py#L35-L36), [src/nanomirrors/auto/registry.py](src/nanomirrors/auto/registry.py#L25-L30)

### Output artifacts

Everything lands in a deterministic directory layout — `<save_root>/<input_name>/<model>/` — so runs are reproducible and easy to compare. After evaluation, per-perturbation metrics are written as JSON and full prediction arrays as a compressed NumPy archive; the metrics themselves are explained in [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis).

| File | Produced | Contents |
|---|---|---|
| `run.log` | Unless `--no_logging` | Timestamped log including the full argument dump. |
| `best_model.pt` | `--mode train` | Best checkpoint selected during training. |
| `training_history.json` | `--mode train` | Per-epoch training/validation metrics. |
| `eval_results.npz` | Always | Prediction arrays: `preds`, `gts`, `perturbations`, `covariates`, plus metric arrays. |
| `eval_metrics.json` | Always | Aggregate test metrics and per-split perturbation counts. |

Sources: [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L88-L103), [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L162-L197)

## Model-Specific PRP Scripts: `state_prp.py`, `scgpt_prp.py`, `geneformer_prp.py`

Alongside the unified entry point, the repo ships one script per model family. These bypass the auto facades and import concrete classes directly (e.g., `StateForPerturbationResponsePrediction`, `StateTrainerForPerturbationResponsePrediction`), which makes them useful as readable templates for how each model is wired — but they are otherwise narrower than the unified script. They accept the same core data, run, and output flags, with three notable differences summarized below.

| Property | `state_prp.py` | `scgpt_prp.py` | `geneformer_prp.py` |
|---|---|---|---|
| Default `--model` | `State` | `scGPT_human` | `Geneformer-V2-104M` |
| Default `--batch_size` | 32 | 64 | 32 |
| `--cell_set_size` | ✅ (default 64) | ❌ | ❌ |
| `--eval_train` (extra evaluation on the training split) | ✅ | ✅ | ✅ |
| Honors `--input` / `--input_url` | ❌ (always loads via `--input_name`) | ❌ | ❌ |
| Dataset choices | `adamson2016`, `arc_replogle_nadig` | `adamson2016`, `arc_replogle_nadig` | `adamson2016`, `arc_replogle_nadig` |

A typical State run looks like:

```bash
python tasks/state_prp.py \
    --input_name adamson2016 \
    --model State \
    --batch_size 32 \
    --cell_set_size 64 \
    --mode train
```

Note the flags the unified script has but these lack (`--split_col`, `--use_multi_hot`) and vice versa (`--eval_train`). If you need custom data splits or your own `.h5ad`, use the unified script; the model-specific scripts always load from the Hub by `--input_name`.

Sources: [src/nanomirrors/tasks/state_prp.py](src/nanomirrors/tasks/state_prp.py#L50-L66), [src/nanomirrors/tasks/scgpt_prp.py](src/nanomirrors/tasks/scgpt_prp.py#L55-L68), [src/nanomirrors/tasks/geneformer_prp.py](src/nanomirrors/tasks/geneformer_prp.py#L43-L56), [src/nanomirrors/tasks/state_prp.py](src/nanomirrors/tasks/state_prp.py#L95-L97)

## `tasks/baselines_prp.py` — Trivial Reference Baselines

Before judging a model, establish a floor. This script computes three deliberately simple predictors on a perturbation dataset and evaluates them with the same metric pipeline, giving you the numbers any real model should beat. Its flag set mirrors the model-specific PRP scripts, with a distinct `--model` vocabulary:

| `--model` value | Predictor semantics |
|---|---|
| `train-mean` | Predicts the global mean expression vector computed over all training conditions. |
| `no-change` | Predicts the matched control cell's expression — i.e., "the perturbation does nothing." |
| `split-half` | Same control-expression predictor, evaluated with a split-half protocol over conditions. |

```bash
python tasks/baselines_prp.py \
    --input_name adamson2016 \
    --model no-change \
    --batch_size 32
```

Two behaviors to know: `--cell_covariates` accepts a Python-style list (e.g., `"['cell_type']"`) used when pairing conditions, and data is always loaded from the external `perturb_datasets` package via `--input_name` — the `--input` and `--input_url` flags exist in the parser but are not consulted.

> [!TIP]
> Running `--model train-mean` currently crashes with an `AttributeError`: the script references `args.output_dir`, which argparse never defines, when saving the computed means. Use `--model no-change` or `--model split-half` until this is patched, or expect the failure at the mean-saving step.

Sources: [src/nanomirrors/tasks/baselines_prp.py](src/nanomirrors/tasks/baselines_prp.py#L45-L58), [src/nanomirrors/tasks/baselines_prp.py](src/nanomirrors/tasks/baselines_prp.py#L87), [src/nanomirrors/tasks/baselines_prp.py](src/nanomirrors/tasks/baselines_prp.py#L164-L169), [src/nanomirrors/tasks/baselines_prp.py](src/nanomirrors/tasks/baselines_prp.py#L145)

## Shared Conventions Across All Commands

Three conventions repeat everywhere, and knowing them means you only learn them once. **Data source precedence** is uniform: a local `--input` beats a remote `--input_url`, which beats a named `--input_name` Hub dataset. **Reproducibility** is one flag: every script seeds Python, NumPy, PyTorch, and CUDA (with deterministic cuDNN) via `--seed`, defaulting to 42. **Output discipline** is the same layout everywhere: `<save_root>/<input_name>/<model>/`, defaulting to `./prp_run/...` for PRP runs. Device selection is likewise automatic and identical in all scripts: CUDA if available, otherwise Apple MPS, otherwise CPU — GPU users additionally get mixed-precision inference (and `torch.compile` in the embedding path).

| Convention | Embedding scripts | PRP scripts | Baselines |
|---|---|---|---|
| Data precedence | `--input` > `--input_url` (URL has a demo default) | `--input` > `--input_url` > `--input_name` | `--input_name` only |
| Save root default | `--output` file path (`embeddings.npy`) | `./prp_run/<input_name>/<model>/` | `./prp_run/<input_name>/<model>/` |
| Seed flag `--seed` (default 42) | ❌ | ✅ | ✅ |
| Auto device (cuda → mps → cpu) | ✅ | ✅ | ✅ |

Sources: [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L108-L125), [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L45-L53), [src/nanomirrors/tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L44-L51), [src/nanomirrors/tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L80-L88), [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L136-L138)

## Common Pitfalls and Troubleshooting

Beginners hit a small, predictable set of issues with these commands. The table below maps each symptom to its cause and fix — most are naming or working-directory problems rather than deep failures.

| Symptom | Cause | Fix |
|---|---|---|
| `python: can't open file 'tasks/embedding.py'` | Running from the repository root. | `cd src/nanomirrors` first, or use the full path `python src/nanomirrors/tasks/embedding.py`. |
| `ValueError: Unsupported checkpoint: StateTransition` | `embedding.py` accepts the string, but the registry does not register it. | Use `scGPT_human`, `Geneformer-V2-104M`, `Geneformer-V1-10M`, or `State`. |
| `FileNotFoundError` loading `best_model.pt` with `--mode test` | Test mode always loads a checkpoint from a prior run; none exists yet. | Run `--mode train` once first, then re-run with `--mode test`. |
| README command `finetune_perturbation.py` not found | The README example references an old script name. | The actual unified command is `tasks/perturbation_response_prediction.py`. |
| `AttributeError` in `baselines_prp.py` with `--model train-mean` | Undefined `args.output_dir` reference in the script. | Use `no-change` or `split-half` for now. |
| `ValueError` on `--input_name` | Name not in the Hub dataset registry. | Choose `adamson2016`, `arc_replogle_nadig`, or `norman2019`. |

Sources: [src/nanomirrors/auto/registry.py](src/nanomirrors/auto/registry.py#L76-L80), [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L162-L173), [README.md](README.md#L142-L145), [src/nanomirrors/data/load.py](src/nanomirrors/data/load.py#L19-L23)

## Where to Go Next

You now have every command, flag, default, and artifact at your fingertips. The natural progression through the catalog: if you came here from the command examples and want the underlying concepts, work through [Cell Embedding Workflow](3-cell-embedding-workflow) and [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow) next. To understand what the `AutoModel`/`AutoTrainer` calls your commands make under the hood, read [Architecture Overview](6-architecture-overview) followed by [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer). When you're ready to point `--input` at your own data, study [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions) and [Hub Dataset Loading and Caching](15-hub-dataset-loading-and-caching). And once your first PRP run finishes, [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis) will help you interpret the `eval_metrics.json` it produced.
