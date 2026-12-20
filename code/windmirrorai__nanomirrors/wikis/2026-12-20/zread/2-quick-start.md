

**nanomirrors** gives you clean PyTorch implementations of state-of-the-art bio cell foundation models — scGPT, Geneformer, and State — behind **one unified API**. This page gets you from a fresh clone to your first cell embeddings and your first trained perturbation-response model in minutes, using only ~10 lines of Python or a single CLI command. Everything below runs on the two bundled example scripts, so you can verify your setup end-to-end before exploring deeper workflows.

![nanomirrors](https://github.com/windmirrorai/nanomirrors/blob/main/assets/nanomirrors.png?raw=true)

Sources: [README.md](README.md#L24-L26), [example.py](example.py#L1-L20)

The library's architecture follows a deliberate pattern: you never import a model class directly. Instead, an `Auto*` facade resolves the correct implementation from a single string identifier (like `"scGPT_human"`), downloads the checkpoint, and returns a ready-to-use object. This is the same design philosophy as Hugging Face `transformers`, applied to bio cell models.

```mermaid
flowchart LR
    A["Your code<br/>one model-name string"] --> B["Auto Facades<br/>AutoModel · AutoInputEncoder · AutoTrainer"]
    B --> C["Registry<br/>resolve_class(model_name)"]
    C --> D["Model implementations<br/>scGPT · Geneformer · State"]
    D --> E["PyTorch model<br/>+ pretrained weights"]
    F["Data Layer<br/>load_dataset · AnnData schema"] --> B
```

Sources: [src/nanomirrors/auto/__init__.py](src/nanomirrors/auto/__init__.py#L1-L15), [src/nanomirrors/auto/modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L5-L22)

## Installation

Clone the repository and set up the environment. **nanomirrors requires Python ≥ 3.10** and ships with PyTorch, scanpy, anndata, and transformers as core dependencies — the CPU build of PyTorch is sufficient for embedding inference; a CUDA GPU strongly speeds up perturbation training.

```bash
git clone https://github.com/windmirrorai/nanomirrors
cd nanomirrors
```

| Option | Command | Best for |
|---|---|---|
| **uv (recommended)** | `uv sync` then `source .venv/bin/activate` | Fastest, lockfile-pinned (`uv.lock`) |
| **pip** | `python -m venv .venv && source .venv/bin/activate` then `pip install -e .` | Standard toolchains |

Sources: [README.md](README.md#L35-L49), [pyproject.toml](pyproject.toml#L3-L13)

## Your First Cell Embedding

The repository ships a complete embedding example in `example.py` that fits in one screen. It takes 2 fake cells over 6 genes, encodes them, and produces both cell-level `(N, D)` and gene-level `(N, G, D)` embeddings. Run it directly to smoke-test your install:

```bash
python example.py
```

The script itself demonstrates the full facade pattern — note how **swapping the model is a one-string change**:

```python
import numpy as np
from nanomirrors.auto import AutoModel, AutoInputEncoder

genes = ['DUX4L30', 'USP17L16P', 'RPL7P23', 'ZZZ3', 'ZSCAN9', 'VN1R104P']
exprs = np.array([[1.0, 0.0, 23.0, 6.0, 5.0, 4.0], [0.0, 0.0, 3.0, 7.0, 2.0, 1.0]])

model_name = "scGPT_human"  # or "Geneformer-V2-104M", "Geneformer-V1-10M"

model = AutoModel.from_pretrained(model_name)
model.eval()

input_encoder = AutoInputEncoder.from_pretrained(model_name, gene_names=genes)
inputs = input_encoder.encode({"exprs": exprs})

cell_embeddings = model.encode_cell(**inputs)  # (N, D)
gene_embeddings = model.encode_gene(**inputs)  # (N, G, D)
```

Three things happen under the hood. `AutoModel.from_pretrained` resolves the concrete model class from the registry and loads pretrained weights from the Hugging Face Hub. `AutoInputEncoder` handles the model-specific tokenization — scGPT expects gene symbols while Geneformer expects Ensembl IDs, and the encoder shields you from that difference. Finally, `encode_cell` and `encode_gene` are the two inference entry points every embedding model exposes.

```mermaid
flowchart TD
    A["genes + exprs<br/>(raw numpy)"] --> B["AutoInputEncoder<br/>model-specific tokenization"]
    B --> C["inputs dict"]
    D["AutoModel.from_pretrained"] --> E["model (eval mode)"]
    C --> E
    E --> F["encode_cell → (N, D)"]
    E --> G["encode_gene → (N, G, D)"]
```

Sources: [example.py](example.py#L1-L20), [src/nanomirrors/auto/modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L5-L9), [README.md](README.md#L62-L79)

## Train Your First Perturbation-Response Model

The second bundled example, `example_perturbation_response_prediction.py`, trains a perturbation-response prediction (PRP) model end-to-end. It downloads a preprocessed CRISPR dataset, builds a trainer, and runs the full training loop:

```python
import torch
from nanomirrors.data import load_dataset
from nanomirrors.auto import AutoTrainerForPerturbationResponsePrediction

data = load_dataset("adamson2016")  # preprocessed dataset from HF Hub

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
if torch.backends.mps.is_available():
    device = torch.device("mps")

trainer = AutoTrainerForPerturbationResponsePrediction.from_model(
    model_name="State",
    n_genes=data.shape[1],   # number of genes in the data
    device=device,
)

history = trainer.train(train_data=data, val_data=None, checkpoint_path="./run")
```

The trainer facade is the third piece of the unified API: `from_model` automatically wires up the model, its configuration, and the task-specific training loop. The dataset name maps to a file that is fetched from the `windmirror/perturb_datasets` Hugging Face dataset repository and cached locally, so the first run downloads it and subsequent runs load from cache.

> [!TIP]
> On Apple Silicon, the script silently prefers MPS over CUDA when both checks pass — but note the check order in the snippet above means CUDA wins on GPU machines. If you hit device-mismatch errors, print `device` first.

Sources: [example_perturbation_response_prediction.py](example_perturbation_response_prediction.py#L1-L19), [src/nanomirrors/data/load.py](src/nanomirrors/data/load.py#L8-L37), [src/nanomirrors/auto/__init__.py](src/nanomirrors/auto/__init__.py#L3-L9)

## Command-Line Quick Start

If you prefer scripts over Python sessions, the same workflows are available as CLI tools under `src/nanomirrors/tasks/`. They add batched inference, automatic device selection, mixed-precision autocast, and normalized output — production conveniences the minimal examples omit.

**Cell embedding** — the Tabula Sapiens lung dataset is downloaded automatically if you omit `--input`:

```bash
python tasks/embedding.py \
    --model scGPT_human \
    --output embeddings.npy
```

| Argument | Default | Purpose |
|---|---|---|
| `--model` | `scGPT_human` | Model identifier (see matrix below) |
| `--input` | — | Local `.h5ad` file (overrides `--input_url`) |
| `--input_url` | Cellx Gene default | Remote `.h5ad` URL, downloaded on demand |
| `--output` | `embeddings.npy` | Where normalized embeddings are saved |
| `--mode` | `cell` | `cell` or `gene` embeddings |
| `--batch_size` | `32` | Batch size for the inference DataLoader |

Sources: [src/nanomirrors/tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L17-L35), [src/nanomirrors/tasks/embedding.py](src/nanomirrors/tasks/embedding.py#L36-L134), [README.md](README.md#L81-L98)

**Perturbation training/evaluation** — one command trains on the bundled `adamson2016` dataset, evaluates on the test split, and saves metrics:

```bash
python tasks/perturbation_response_prediction.py \
    --input_name adamson2016 \
    --model State \
    --mode train
```

The script automatically assigns a 70/10/20 train/val/test split if none exists, writes checkpoints to `./prp_run/<dataset>/<model>/`, and emits `eval_metrics.json`, `training_history.json`, and `eval_results.npz`. Key arguments:

| Argument | Default | Purpose |
|---|---|---|
| `--input_name` | `adamson2016` | Bundled dataset name (use `--input`/`--input_url` for custom data) |
| `--model` | `State` | Any supported PRP model identifier |
| `--mode` | `train` | `train` then tests, or `test`-only on an existing checkpoint |
| `--batch_size` / `--cell_set_size` | model defaults | Override trainer/model config |
| `--seed` | `42` | Full reproducibility seeding (Python/NumPy/Torch/CUDA) |
| `--save_root` | `./prp_run` | Output directory for logs, checkpoints, metrics |

Sources: [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L53-L66), [src/nanomirrors/tasks/perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L87-L153), [README.md](README.md#L119-L134)

## Supported Models and Datasets

Use these identifiers wherever a `model_name` is required — in `AutoModel.from_pretrained`, `AutoInputEncoder.from_pretrained`, the trainer facade, or the `--model` CLI flag. Model availability per task:

| Model | Identifier | Cell Embedding | Perturbation Response |
|---|---|:---:|:---:|
| **scGPT** | `"scGPT_human"` | ✅ | ✅ |
| **Geneformer V2** | `"Geneformer-V2-104M"` | ✅ | ✅ |
| **Geneformer V1** | `"Geneformer-V1-10M"` | ✅ | ✅ |
| **State** | `"State"` | — | ✅ (ST+HVG) |

You can enumerate registered identifiers programmatically with `list_models()` from `nanomirrors.auto`.

Sources: [README.md](README.md#L196-L208), [src/nanomirrors/auto/modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L21-L22)

Bundled perturbation datasets are fetched from the Hugging Face Hub and cached:

| Dataset name | CRISPR study |
|---|---|
| `adamson2016` | In vivo genome-scale CRISPR perturbations |
| `norman2019` | Combinatorial CRISPR perturbations |
| `arc_replogle_nadig` | Genome-wide Perturb-seq |

Sources: [src/nanomirrors/data/load.py](src/nanomirrors/data/load.py#L8-L12)

## Project Structure at a Glance

```
nanomirrors/
├── example.py                                  # cell embedding quick start (Python)
├── example_perturbation_response_prediction.py # PRP quick start (Python)
├── src/nanomirrors/
│   ├── auto/       # unified facades: AutoModel, AutoInputEncoder, AutoTrainer
│   ├── data/       # AnnData schema, HF Hub loading, perturbation datasets
│   ├── models/     # from-scratch implementations: scgpt/, geneformer/, state/
│   ├── tasks/      # CLI scripts: embedding.py, perturbation_response_prediction.py
│   └── evaluation/ # perturbation metrics and DE gene analysis
```

Every model lives in a single self-contained file of a few hundred lines inside `models/`, and the `auto/` facades are the only surface most users ever touch. The `tasks/` scripts are the bridge between the two: they compose facades with the data layer into runnable, argument-driven workflows.

Sources: [src/nanomirrors/__init__.py](src/nanomirrors/__init__.py#L1-L11), [src/nanomirrors/auto/__init__.py](src/nanomirrors/auto/__init__.py#L1-L15)

## Where to Go Next

You now have both workflows running. The logical progression through the rest of the documentation:

1. **[Cell Embedding Workflow](3-cell-embedding-workflow)** — go beyond the toy example: real AnnData inputs, batched inference, and gene-embedding use cases.
2. **[Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow)** — the full PRP pipeline: splits, checkpoints, and evaluation in depth.
3. **[CLI Commands Reference](5-cli-commands-reference)** — every flag, default, and output artifact for both task scripts.
4. **[Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer)** — how the `Auto*` layer resolves and configures models, if you want to understand the machinery behind `from_pretrained`.
5. **[AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions)** — required gene/perturbation annotations when bringing your own dataset.