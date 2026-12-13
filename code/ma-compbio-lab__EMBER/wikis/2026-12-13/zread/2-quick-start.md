

This page takes you from a fresh clone to a verified, working EMBER environment — and your first end-to-end artifacts — in roughly five minutes. You will install the pinned dependency stack, run a bundled 10-cell smoke test that validates the entire training stack on CPU, download only the data components your workflow needs, and produce your first embedding pickle and benchmark results. No prior familiarity with the codebase is assumed; every command below is copy-paste ready.

EMBER is a gene-centric foundation model that learns context-dependent gene representations from single-cell RNA-seq, and this repository ships the pretraining recipe, embedding extraction, and six benchmark evaluations as three simple entry points: `pretrain.py`, `extract_embeddings.py`, and `evaluate.py`.

![EMBER overview](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/overview.png?raw=true)

Sources: [README.md](README.md#L1-L7), [README.md](README.md#L9-L17)

## The Five-Minute Path

The quick start follows a linear path: install, verify with the smoke test, download data, then optionally produce embeddings and evaluate. The smoke test requires **zero downloads** — the 10-cell input file `data/cxg_overfit.h5ad` is tracked in git, so you can validate your environment before committing to any large data transfer.

```mermaid
flowchart LR
    A["git clone"] --> B["./install.sh<br/>uv sync --extra dev --extra plot"]
    B --> C["python pretrain.py<br/>--config-name overfit_smoke"]
    C --> D["pytest tests/"]
    D --> E{"Path choice"}
    E -->|"Skip extraction<br/>(use paper embeddings)"| F["./scripts/download_data.sh<br/>checkpoint controls tasks embeddings"]
    E -->|"Full pipeline"| G["./scripts/download_data.sh<br/>checkpoint controls tasks"]
    F --> H["python evaluate.py<br/>--config-name ..."]
    G --> I["python extract_embeddings.py<br/>--checkpoint ..."]
    I --> H
```

Sources: [README.md](README.md#L19-L41), [data/README.md](data/README.md#L1-L5)

## Prerequisites

Check these before running the install script. Note that CUDA is only mandatory for *pretraining* — evaluation and extraction run comfortably on CPU.

| Requirement | Needed for | How to verify |
|---|---|---|
| [uv](https://docs.astral.sh/uv/) | Creating the pinned virtualenv | `uv --version` |
| Python 3.12 | Installed automatically by `uv sync` from `uv.lock` | Handled by `install.sh` |
| CUDA 12.6-capable GPU | Pretraining only (`pretrain.py`) | `nvidia-smi` |
| git | Cloning the repo (splits, graph, smoke data are tracked) | `git --version` |

Sources: [README.md](README.md#L19-L22), [pyproject.toml](pyproject.toml#L1-L11), [install.sh](install.sh#L5-L8)

## Step 1 — Install the Environment

A single script builds everything. `install.sh` checks for `uv` (and exits with a pointer to the installation docs if missing), then runs `uv sync --extra dev --extra plot`, which creates `.venv/` with Python 3.12, PyTorch 2.9.1 (CUDA 12.6 wheels), the pinned dependencies from `uv.lock`, and installs `ember` in editable mode.

```bash
git clone <repository-url> && cd Ember
./install.sh                     # = uv sync --extra dev --extra plot
source .venv/bin/activate
```

> [!TIP]
> On a CPU-only machine, remove the `[tool.uv.index]` and `[tool.uv.sources]` blocks at the bottom of `pyproject.toml` **before** running `./install.sh`. Those two blocks redirect torch to the cu126 wheel index; deleting them makes `uv` install the default CPU/PyPI torch build instead.

Sources: [install.sh](install.sh#L1-L17), [pyproject.toml](pyproject.toml#L12-L44), [README.md](README.md#L24-L33)

## Step 2 — Verify with the Bundled Smoke Test

Two commands prove the whole stack works before you touch any downloaded data. The first overfits the released training recipe on the 10 bundled CELLxGENE cells; the second runs the pytest suite covering dataset construction, a model forward pass with backward, and checkpoint save/load determinism.

```bash
python pretrain.py --config-name overfit_smoke
pytest tests/
```

Success looks like this:

| Check | Expected behavior | Where it's defined |
|---|---|---|
| Smoke pretraining | Training loss falls steadily on CPU in ~1 minute | `training.epochs: 30`, `overfit: true` |
| `test_dataset_shapes_and_graph` | Context length 256, 128 mask positions, PPI edges kept only between expressed genes | `SCDataset` construction |
| `test_model_train_step_and_checkpoint_roundtrip` | Finite loss, backward succeeds, reloaded model reproduces embeddings exactly | Checkpoint roundtrip |

> [!TIP]
> The smoke config inherits everything from `ember_base.yaml` and only overrides the essentials: batch size 2, zero workers, dropout disabled, and 30 epochs. If you later wonder why your smoke run differs from a real run, diff `configs/pretrain/overfit_smoke.yaml` against `configs/pretrain/ember_base.yaml` — the smoke file is deliberately tiny.

Sources: [README.md](README.md#L35-L41), [configs/pretrain/overfit_smoke.yaml](configs/pretrain/overfit_smoke.yaml#L1-L32), [tests/test_pretrain_smoke.py](tests/test_pretrain_smoke.py#L1-L55)

## Step 3 — Download the Data You Need

Everything not tracked in git lives in the `NickDST/EMBER-data` release on the Hugging Face Hub, and `scripts/download_data.sh` fetches it by component so you never pull more than you need. The default invocation (`checkpoint controls tasks`) covers the standard extraction-plus-evaluation workflow; add `embeddings` if you want to evaluate without extracting anything yourself, or `pretrain` only if you plan to train from scratch.

```bash
./scripts/download_data.sh checkpoint controls tasks   # default: everything but pretraining data
./scripts/download_data.sh pretrain                    # cxg_250K_{train,val}.h5ad (~4 GB)
./scripts/download_data.sh embeddings                  # precomputed embeddings from the paper (~1 GB)
```

| Component | Contents | Needed for |
|---|---|---|
| `checkpoint` | `checkpoints/ember_base/ember_base.pt` + `config.yaml` — the released model | extraction |
| `pretrain` | `data/cxg_250K_train.h5ad`, `data/cxg_250K_val.h5ad` (~4 GB) | pretraining |
| `controls` | `data/controls/*.h5ad` — control cells for each benchmark's cell lines | extraction |
| `tasks` | task CSVs / atlases under `tasks/<task>/` | evaluation |
| `embeddings` | `gene_embeddings/{ember,baselines}/*.pkl`, symlinked into `embeddings/` (~1 GB) | evaluation without extraction |

Sources: [scripts/download_data.sh](scripts/download_data.sh#L1-L32), [README.md](README.md#L42-L60), [data/README.md](data/README.md#L7-L18)

## Step 4 — Extract Your First Embeddings

With the `checkpoint` and `controls` components downloaded, turn the released model into a gene-embedding pickle. Every control cell is tokenized exactly as during pretraining (same context length, zero-gene slots, log1p normalization — but no masking), and per-gene output embeddings are averaged over all cells of a group and over `--n-samples` context re-samplings.

```bash
python extract_embeddings.py \
    --checkpoint checkpoints/ember_base/ember_base.pt \
    --h5ad data/controls/tahoe_controls.h5ad --group-col cell_line \
    --n-samples 2 --out embeddings/ember_base_tahoe.pkl
```

The output is a pickle of nested dicts — `embeds[group][gene_symbol] -> float32[embed_dim]` — which is exactly the format `evaluate.py` consumes. The flags you'll touch most often:

| Flag | Purpose |
|---|---|
| `--checkpoint` | Path to a model checkpoint (e.g. the released `ember_base.pt`) |
| `--h5ad` | One or more control-cell files; `.X` must hold **raw counts** |
| `--group-col` | `obs` column whose values become group keys (e.g. `cell_line`) |
| `--group-const` | Assign one fixed group label per `--h5ad` file instead |
| `--gene-col` | `var` column holding gene symbols (default: `var_names`) |
| `--n-samples` | Number of context re-samplings averaged per cell |
| `--out` | Destination pickle path |

Note that genes outside the model vocabulary are dropped before tokenization, and a housekeeping-gene alignment check (`ember/alignment.py`) refuses matrices whose gene labels look scrambled — this protects you from silently evaluating meaningless embeddings.

Sources: [extract_embeddings.py](extract_embeddings.py#L1-L26), [README.md](README.md#L82-L103)

## Step 5 — Run Your First Evaluation

`evaluate.py` is a single entry point for all six benchmarks; each Hydra config in `configs/eval/` carries a task definition in its header comment, and its `evaluator` key (`pairs` or `drug`) selects the internal driver. Embeddings are read from `embeddings/<embed_name>.pkl`, and results land in `tasks/<task>/results[/<cell_line>]/<embed_name>_*.csv`.

```bash
# gene-pair task: one cell line per run
python evaluate.py --config-name pert_response_unseen_pert cell_line=k562 embed_name=ember_base_pert_response

# drug task
python evaluate.py --config-name lincs_unseen_drugs cell_line=a549 embed_name=ember_base_lincs
```

| Config | Task | `evaluator` |
|---|---|---|
| `pert_response_unseen_pert` | Perturb-seq response, unseen perturbations | `pairs` |
| `genetic_interaction` | Genetic interaction | `pairs` |
| `lincs_unseen_drugs` | LINCS unseen-drug log2FC | `drug` |
| `tahoe_unseen_drugs` | Tahoe unseen-drug log2FC | `drug` |

Each run writes a `*_summary.csv` (one row per fold with test metrics and selected hyperparameters) and a `*_preds.csv` (one row per test pair). If you'd rather see results immediately without extracting anything, `./scripts/download_data.sh embeddings` provides every Ember and baseline embedding from the paper under the exact names the configs expect (e.g. `ember_base_lincs`).

Sources: [evaluate.py](evaluate.py#L1-L24), [README.md](README.md#L105-L145)

## How the Pieces Fit Together

The three entry points form a strict pipeline: pretraining consumes an h5ad of raw counts plus a `gene1,gene2` PPI edge list and writes a checkpoint; extraction turns checkpoint + control cells into a `{group: {gene: vector}}` pickle; evaluation reads that pickle plus task splits and writes metric CSVs. Each stage's output is exactly the next stage's input, which is why the smoke test, the download components, and the evaluation configs all line up with the same file layout.

```mermaid
flowchart LR
    subgraph Stage1["1 — Pretraining"]
        H5["h5ad raw counts<br/>data/*.h5ad"] --> PT["pretrain.py<br/>configs/pretrain/*.yaml"]
        PPI["PPI edge list<br/>graphs/*.csv"] --> PT
    end
    PT --> CKPT["checkpoints/&lt;name&gt;/<br/>ember_base.pt"]
    subgraph Stage2["2 — Extraction"]
        CTRL["control cells<br/>data/controls/*.h5ad"] --> EX["extract_embeddings.py"]
        CKPT --> EX
    end
    EX --> PKL["embeddings/&lt;name&gt;.pkl<br/>{group: {gene: vector}}"]
    subgraph Stage3["3 — Evaluation"]
        SPLITS["task splits<br/>tasks/&lt;task&gt;/"] --> EV["evaluate.py<br/>configs/eval/*.yaml"]
        PKL --> EV
    end
    EV --> RES["tasks/&lt;task&gt;/results/<br/>*_summary.csv, *_preds.csv"]
```

Sources: [README.md](README.md#L9-L17), [pretrain.py](pretrain.py#L1-L14), [extract_embeddings.py](extract_embeddings.py#L1-L14), [evaluate.py](evaluate.py#L1-L16)

## Project Map

Keep this annotated tree handy while following the steps above — it shows where every command reads from and writes to.

```
Ember/
├── pretrain.py                 # (1) pretraining            configs/pretrain/*.yaml
├── extract_embeddings.py       # (2) checkpoint -> embeddings pickle
├── evaluate.py                 # (3) evaluation             configs/eval/*.yaml (evaluator: pairs | drug)
├── ember/                      # model, data, trainer, checkpoint loading, eval library
├── scripts/                    # download_data.sh, run_*.sh drivers
├── tasks/<task>/               # split definitions (+ downloaded task data)
├── graphs/                     # STRING PPI edge list used for pretraining
└── data/                       # smoke-test cells; downloaded pretraining / control data
```

Sources: [README.md](README.md#L9-L17), [data/README.md](data/README.md#L1-L6)

## Troubleshooting

Beginners hit the same handful of walls; here they are with verified fixes drawn directly from the repo's own guidance.

| Symptom | Cause | Fix |
|---|---|---|
| `ERROR: uv is not installed` | `uv` missing from PATH | Install per [uv getting-started](https://docs.astral.sh/uv/getting-started/installation/), rerun `./install.sh` |
| No GPU / CUDA errors during pretraining | GPU is required for `pretrain.py` only | Run extraction/evaluation on CPU, or install CPU torch (see next row) |
| CPU-only machine | cu126 torch wheels from `[tool.uv.sources]` | Remove the `[tool.uv.index]` and `[tool.uv.sources]` blocks from `pyproject.toml`, rerun `./install.sh` |
| `evaluate.py` can't find `embeddings/<name>.pkl` | Embeddings not yet produced or downloaded | `./scripts/download_data.sh embeddings`, or run Step 4 yourself |
| Alignment check rejects your h5ad | Gene labels scrambled or not raw counts | Ensure `.X` holds raw UMI counts and the correct symbol column via `--gene-col` |

Sources: [install.sh](install.sh#L9-L11), [README.md](README.md#L30-L33), [README.md](README.md#L95-L101), [scripts/download_data.sh](scripts/download_data.sh#L24-L27)

## Where to Go Next

You now have a verified environment and know the three-command pipeline. Continue the Get Started track to go deeper on the two stages Quick Start compressed, then branch into the Deep Dive material that matches your goal:

- Revisit the big picture first: [Overview](1-overview)
- Full download details, sizes, and component semantics: [Downloading Data and Checkpoints](3-downloading-data-and-checkpoints)
- Everything extraction flags, grouping strategies, and the pickle contract: [Extracting Contextual Gene Embeddings](4-extracting-contextual-gene-embeddings)
- How the transformer actually works inside: [Architecture Overview](5-architecture-overview)
- Every pretraining config key explained: [Hydra Configuration Reference](10-hydra-configuration-reference)
- What the six benchmarks measure and how splits are built: [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits)
