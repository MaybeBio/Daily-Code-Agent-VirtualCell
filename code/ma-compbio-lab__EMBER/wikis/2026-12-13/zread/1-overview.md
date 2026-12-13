

EMBER is a **gene-centric foundation model** that learns *context-dependent* representations of genes from single-cell RNA-seq data. Instead of assigning each gene one static vector, EMBER produces an embedding for every gene *in the context of a specific cell*, capturing how genes behave differently across cell types and perturbations. This repository contains everything needed to use the model: the pretraining recipe, an embedding extraction tool, and the six benchmark evaluations from the paper — all orchestrated by three top-level entry-point scripts.

![EMBER Overview](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/overview.png?raw=true)

The core library lives in the `ember/` package (model, data pipeline, trainer, checkpointing, and evaluation library), while configuration is managed by [Hydra](https://hydra.cc) YAML files under `configs/`. The stack is deliberately lean: Python 3.12, PyTorch 2.9.1 (CUDA 12.6 wheels for training, CPU works for evaluation), `anndata` for h5ad single-cell files, and `accelerate`.

Sources: [README.md](README.md#L1-L21), [ember/\_\_init\_\_.py](ember/__init__.py#L1-L8), [pyproject.toml](pyproject.toml#L9-L24)

## The Three-Stage Workflow

Everything in this repository follows one linear pipeline. Each stage is a single script, each consumes the previous stage's output, and each is driven by a Hydra config:

```mermaid
flowchart LR
    A["Raw single-cell RNA-seq<br/>(h5ad counts + STRING PPI graph)"] --> B["pretrain.py<br/>configs/pretrain/*.yaml"]
    B --> C["Checkpoint<br/>.pt + config + gene vocab"]
    C --> D["extract_embeddings.py<br/>tokenise control cells, average"]
    D --> E[("embeddings/*.pkl<br/>{group: {gene: vector}}")]
    E --> F["evaluate.py<br/>evaluator: pairs | drug"]
    F --> G["Benchmark results<br/>CSVs under tasks/&lt;task&gt;/"]
```

1. **Pretrain** — `pretrain.py` trains the transformer on ~250K CELLxGENE cells using a masked-expression reconstruction loss plus a graph-based contrastive loss, producing checkpoints in `checkpoints/<name>/`.
2. **Extract** — `extract_embeddings.py` runs control cells through the checkpoint (no masking) and averages per-gene outputs over each group (e.g. a cell line), yielding a pickle of gene vectors.
3. **Evaluate** — `evaluate.py` scores those frozen embeddings on six benchmark tasks; a config's `evaluator` key (`pairs` or `drug`) selects the driver inside the library.

Sources: [README.md](README.md#L9-L21), [pretrain.py](pretrain.py#L1-L11), [extract_embeddings.py](extract_embeddings.py#L1-L27), [evaluate.py](evaluate.py#L1-L26)

## Architecture at a Glance

At the heart of EMBER is a pre-norm transformer encoder over *gene tokens*. Each token combines a learned **gene identity embedding** with an **expression embedding** (a small MLP mapping the cell's expression value of that gene into vector space). Six transformer blocks let genes attend to each other, and the final LayerNorm output *is* the contextual gene embedding — 128 dimensions per gene by default.

![EMBER architecture and pretraining](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/architecture_pretraining.png?raw=true)

```mermaid
flowchart TD
    subgraph Token["One token per gene"]
        G["Gene ID"] --> GE["gene_embedding lookup"]
        X["Expression value<br/>(CP10K + log1p)"] --> EE["ExpressionEncoder MLP"]
        GE --> ADD((+))
        EE --> ADD
    end
    ADD --> TB["6 × TransformerBlock<br/>(pre-norm attention + MLP)"]
    TB --> LN["Final LayerNorm"]
    LN --> OUT["Contextual gene embeddings<br/>128-d per gene"]
    LN --> DEC["ExpressionDecoder MLP"]
    DEC --> L1["Reconstruction loss<br/>MSE on masked positions"]
    LN --> GP["Graph projection MLP"]
    GP --> L2["InfoNCE link prediction<br/>on PPI edges"]
    L1 --> TOT["Total loss<br/>recon + 3.0 × graph"]
    L2 --> TOT
```

Two objectives train this network simultaneously:

| Objective | What it teaches | Loss | Weight |
|---|---|---|---|
| **Masked expression reconstruction** | Predict a gene's expression from its context (50% of context positions masked with a learned token) | MSE on log1p-normalised values | 1.0 |
| **PPI link prediction** | Distinguish true protein-interaction edges from sampled negatives among the cell's expressed genes | InfoNCE over cosine scores (5 negatives per edge) | 3.0 |

> [!TIP]
> Module creation order inside `EmberModel.__init__` is deliberately fixed because it determines the parameter-initialisation RNG stream — this guarantees released checkpoints load with `strict=True` even after code refactors.

Sources: [ember/model.py](ember/model.py#L1-L5), [ember/model.py](ember/model.py#L106-L125), [ember/model.py](ember/model.py#L170-L258), [configs/pretrain/ember_base.yaml](configs/pretrain/ember_base.yaml#L1-L29)

## Repository Layout

The project tree maps one-to-one onto the workflow. Top-level scripts are the pipeline stages; the `ember/` package holds the reusable internals; `tasks/` and `graphs/` hold benchmark splits and the PPI edge list that ship with git:

```
Ember/
├── pretrain.py                 # (1) pretraining            configs/pretrain/*.yaml
├── extract_embeddings.py       # (2) checkpoint -> embeddings pickle
├── evaluate.py                 # (3) evaluation             configs/eval/*.yaml (evaluator: pairs | drug)
├── ember/                      # model, data, trainer, checkpoint loading, eval library
│   ├── model.py                # EmberModel, transformer blocks, encoder/decoder MLPs
│   ├── data.py / trainer.py    # dataset + collation, training loop
│   ├── checkpoint.py / alignment.py
│   └── eval/                   # run_pairs, run_drug, probes, metrics
├── configs/
│   ├── pretrain/               # ember_base.yaml, ember_nograph.yaml, overfit_smoke.yaml, paths.yaml
│   └── eval/                   # one Hydra config per benchmark task
├── scripts/                    # download_data.sh + run_*.sh drivers
├── tasks/<task>/               # split definitions (+ downloaded task data)
├── graphs/                     # STRING PPI edge list used for pretraining
├── tests/                      # smoke tests for pretraining and both evaluators
└── data/                       # smoke-test cells; downloaded pretraining / control data
```

Anything not tracked in git — the released checkpoint, the 4 GB pretraining corpora, per-benchmark control cells, and precomputed paper embeddings — lives in the `NickDST/EMBER-data` release on the Hugging Face Hub and is fetched by `scripts/download_data.sh`:

| Download component | Contents | Needed for |
|---|---|---|
| `checkpoint` | `ember_base.pt` + `config.yaml` (the released model) | extraction |
| `pretrain` | `cxg_250K_{train,val}.h5ad` (~4 GB) | pretraining |
| `controls` | control cells per benchmark cell line | extraction |
| `tasks` | task CSVs / atlases under `tasks/<task>/` | evaluation |
| `embeddings` | Ember + baseline paper embeddings (~1 GB) | evaluation without extraction |

Sources: [README.md](README.md#L9-L21), [README.md](README.md#L50-L66)

## Configuration Quick Reference

The base pretraining recipe (`ember_base.yaml`) doubles as a documentation of the model's scale and sampling strategy. Each cell is tokenised into a **1280-gene context** — 1024 randomly sampled nonzero-expression genes plus 256 reserved zero-expression slots — with half the positions masked during training:

| Parameter | Default | Meaning |
|---|---|---|
| `data.context_length` | 1280 | Genes sampled per cell (1024 nonzero + 256 zero slots) |
| `data.mask_ratio` | 0.5 | Fraction of context positions masked for reconstruction |
| `data.log1p` | `true` | CP10K + log1p normalisation of raw counts |
| `model.embed_dim` | 128 | Token / output embedding dimension |
| `model.num_layers` / `num_heads` | 6 / 4 | Transformer depth and attention heads |
| `model.use_graph_loss` | `true` | Enable the PPI InfoNCE loss |
| `model.graph_loss_weight` | 3.0 | Weight of graph loss in the total loss |
| `model.graph_neg_ratio` | 5 | Negative PPI edges sampled per positive edge |
| `training.epochs` | 100 | With early stopping (patience 25) |
| `optimizer` / `scheduler` | AdamW (lr 1e-3) / 1500 warmup steps then cosine decay to 1e-6 | Optimisation schedule |

All values are overridable on the command line with dot-notation, e.g. `python pretrain.py name=my-run data.batch_size=128`.

Sources: [configs/pretrain/ember_base.yaml](configs/pretrain/ember_base.yaml#L1-L74), [pretrain.py](pretrain.py#L26-L32), [README.md](README.md#L70-L75)

## Six Benchmark Tasks, One Entry Point

EMBER ships with six benchmark evaluations that test whether contextual embeddings support **compositional prediction** — reasoning about gene combinations under perturbations. All six run through the same `evaluate.py` script; each Hydra config's `evaluator` key dispatches to one of two drivers in the `ember.eval` library:

![Compositional interface for downstream tasks](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/compositional_interface.png?raw=true)

| Task | Config | `evaluator` | Embedding key |
|---|---|---|---|
| `pert-response-unseen-pert` | `pert_response_unseen_pert` | `pairs` | `HepG2`, `Jurkat`, `K562`, `RPE1` |
| `pert-response-cross-cellline` | `pert_response_cross_cellline` | `pairs` | " |
| `pert-response-cross-cellline-unseen-pert` | `pert_response_cross_cellline_unseen_pert` | `pairs` | " |
| `genetic-interaction` | `genetic_interaction` | `pairs` | `HAP1` |
| `lincs-unseen-drugs` | `lincs_unseen_drugs` | `drug` | DepMap id (`ACH-…`) |
| `tahoe-unseen-drugs` | `tahoe_unseen_drugs` | `drug` | Cellosaurus id (`CVCL_…`) |

The **`pairs`** driver trains lightweight gene-pair MLP probes over frozen embeddings (perturbation-response and genetic-interaction tasks); the **`drug`** driver performs unseen-drug log2FC regression with a DeepSet-style model (LINCS and Tahoe tasks). The evaluation protocol is identical for every embedding — same splits, per-fold hyperparameter sweep selected on validation, same test set — so any model can compete fairly by writing a pickle in the same format.

> [!TIP]
> The embedding pickle contract is intentionally simple: a nested dict `{group_key: {gene_symbol: float32[128]}}` built on each cell line's own control cells; a flat `{gene_symbol: vector}` dict is accepted for context-free baselines like static gene2vec-style embeddings.

Sources: [evaluate.py](evaluate.py#L1-L26), [README.md](README.md#L108-L120), [README.md](README.md#L140-L152)

## Sanity Check in One Minute

Before diving deep, you can verify the whole stack works with a CPU-only smoke test on 10 cells — the training loss should fall steadily:

```bash
python pretrain.py --config-name overfit_smoke
pytest tests/
```

The test suite covers pretraining, both evaluator drivers (`test_eval_drug.py`, `test_eval_pairs.py`), making this the fastest end-to-end confirmation that your installation is correct.

Sources: [README.md](README.md#L41-L48), [tests/test_pretrain_smoke.py](tests/test_pretrain_smoke.py#L1-L10)

## Where to Go Next

The catalog is structured as a Get Started path followed by a Deep Dive. Recommended reading order for newcomers:

1. **[Quick Start](2-quick-start)** — install the environment and run your first commands end-to-end.
2. **[Downloading Data and Checkpoints](3-downloading-data-and-checkpoints)** — fetch the released model and benchmark data from the Hugging Face Hub.
3. **[Extracting Contextual Gene Embeddings](4-extracting-contextual-gene-embeddings)** — produce your own embedding pickles from control cells.
4. **[Architecture Overview](5-architecture-overview)** — a deeper tour of the transformer design introduced above.

When you're ready to go deeper, the *Model Internals* pages (**[Gene Tokenization and Context Construction](6-gene-tokenization-and-context-construction)**, **[Masked Expression Reconstruction Objective](7-masked-expression-reconstruction-objective)**, **[InfoNCE Link Prediction on PPI Graph](8-infonce-link-prediction-on-pci-graph)**) unpack each mechanism summarised in the architecture diagram, and **[Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models)** details how to plug in your own model's embeddings.
