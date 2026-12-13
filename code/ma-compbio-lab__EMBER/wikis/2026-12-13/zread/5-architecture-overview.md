

This page maps EMBER end-to-end at the **system level**: the three-stage pipeline (pretraining → embedding extraction → benchmark evaluation), the modules that implement each stage inside `ember/`, and the contracts that connect them. It deliberately stops where the deep dives begin — every subsystem introduced here has a dedicated page in the Deep Dive section, linked at the end.

Sources: [README.md](README.md#L1-L17), [model.py](ember/model.py#L1-L6)

## The Big Picture: A Gene-Centric Foundation Model

EMBER is a gene-centric foundation model that learns **context-dependent gene representations** from single-cell RNA-seq: for a given cellular context (typically a cell line's control cells), each gene is compressed into a single 128-dimensional vector that encodes its identity, expression state, and functional relationships. The repository is organized as a linear research pipeline with exactly one entry-point script per stage, plus one shared library (`ember/`) that all stages import.

![Overview](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/overview.png?raw=true)

Sources: [README.md](README.md#L1-L6), [extract_embeddings.py](extract_embeddings.py#L1-L11)

## End-to-End Data Flow

The three stages are chained by two explicit artifacts — a **checkpoint** and an **embedding pickle** — which makes every stage independently re-runnable and makes third-party models swappable at stage 2. Raw count matrices and a STRING PPI edge list flow into pretraining; the checkpoint plus control-cell matrices flow into extraction; the resulting pickle plus task split definitions flow into evaluation.

```mermaid
flowchart LR
    subgraph S1["Stage 1 · Pretraining"]
        A["h5ad raw counts<br/>data/cxg_250K_*.h5ad"] --> P["pretrain.py<br/>(Hydra: configs/pretrain)"]
        G["STRING PPI edges<br/>graphs/*.csv"] --> P
        P --> C["checkpoints/name/<br/>checkpoint_epoch_N.pt · config.yaml<br/>gene_vocab.tsv · log_*.csv"]
    end
    subgraph S2["Stage 2 · Extraction"]
        C --> X["extract_embeddings.py<br/>+ alignment check"]
        H["control-cell h5ad<br/>data/controls/*.h5ad"] --> X
        X --> E["embeddings/*.pkl<br/>group → gene → float32&#91;128&#93;"]
    end
    subgraph S3["Stage 3 · Evaluation"]
        E --> V["evaluate.py<br/>(Hydra: configs/eval)"]
        T["task splits<br/>tasks/&lt;task&gt;/"] --> V
        V --> R["*_summary.csv · *_preds.csv<br/>(+ *_residual_metrics.csv)"]
    end
```

| Stage | Script | Inputs | Outputs |
|---|---|---|---|
| Pretraining | `pretrain.py` | h5ad raw counts, optional val h5ad, PPI edge CSV | `checkpoints/<name>/` (`.pt`, `config.yaml`, `gene_vocab.tsv`, `log_train/val.csv`) |
| Extraction | `extract_embeddings.py` | checkpoint, control-cell h5ad(s) | `embeddings/<name>.pkl` |
| Evaluation | `evaluate.py` | embedding pickle, `tasks/<task>/` splits | `tasks/<task>/results[/<cell_line>]/<embed_name>_*.csv` |

Sources: [README.md](README.md#L65-L116), [pretrain.py](pretrain.py#L39-L58), [ember_base.yaml](configs/pretrain/ember_base.yaml#L14-L18)

## Repository Anatomy: Three Entry Points, One Library

Each stage script is a thin orchestration shell; all substantive logic lives in the `ember/` package. This separation means the same `SCDataset` powers both masked pretraining and extraction, and the same evaluation protocol scores every embedding identically.

```
pretrain.py            (1) pretraining            configs/pretrain/*.yaml
extract_embeddings.py  (2) checkpoint → embeddings pickle
evaluate.py            (3) evaluation             configs/eval/*.yaml (evaluator: pairs | drug)
ember/                 model, data, trainer, checkpoint loading, eval library
scripts/               download_data.sh, run_*.sh drivers
tasks/<task>/          split definitions (+ downloaded task data)
graphs/                STRING PPI edge list used for pretraining
data/                  smoke-test cells; downloaded pretraining / control data
```

| Concern | Location | Key symbols |
|---|---|---|
| Configuration | `configs/{pretrain,eval}/*.yaml` | Hydra groups: `paths`, `data`, `model`, `training`, `optimizer`, `scheduler` |
| Data pipeline | `ember/data.py` | `SCDataset`, `create_dataloader`, `collate_fn` |
| Model | `ember/model.py` | `EmberModel`, `TransformerBlock`, `ExpressionEncoder/Decoder` |
| Training | `pretrain.py` + `ember/trainer.py` | `PretrainTrainer` (accelerate-based) |
| Artifact loading | `ember/checkpoint.py` | `load_checkpoint`, `model_kwargs_from_checkpoint` |
| Input safety | `ember/alignment.py` | `check_gene_alignment` |
| Extraction | `extract_embeddings.py` | `accumulate_embeddings` |
| Eval dispatch | `evaluate.py` | `EVALUATORS = {"pairs": run_pairs, "drug": run_drug}` |
| Probes & metrics | `ember/eval/{run_pairs,pairs,run_drug,drug_lfc,gi_residual}.py` | MLP probes, DeepSet regression, residual metrics |
| Utilities | `ember/utils.py` | `set_seed`, `count_parameters` |

Sources: [README.md](README.md#L7-L17), [evaluate.py](evaluate.py#L24-L27), [data.py](ember/data.py#L1-L16)

## Inside the Model: A Transformer over Gene Tokens

![EMBER architecture and pretraining](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/architecture_pretraining.png?raw=true)

The `EmberModel` is a pre-norm Transformer operating on a fixed-length context of gene tokens per cell. Each token is the **sum of two embeddings**: a learned gene-identity embedding and a continuous expression embedding produced by a 2-layer MLP from the (CP10K + log1p) value. At masked positions the expression embedding is replaced by a learned `mask_token`, so the identity of the gene remains visible while its expression state is hidden. After the transformer blocks, the per-gene outputs of the final LayerNorm *are* the contextual gene embeddings; two training heads hang off them.

```mermaid
flowchart TB
    GI["gene_ids (B, N)"] --> GE["gene_embedding<br/>Embedding(num_genes, 128)"]
    EX["expression (B, N)<br/>CP10K + log1p"] --> EE["ExpressionEncoder<br/>MLP 1 → 64 → 128"]
    GE --> SUM(("+"))
    EE --> SUM
    MP["mask_positions"] --> MT["mask_token<br/>replaces masked expr embeddings"]
    MT --> SUM
    SUM --> B1["TransformerBlock × 6<br/>pre-norm MHSA + GELU MLP"]
    B1 --> LN["final LayerNorm<br/>= contextual gene embeddings"]
    LN --> DEC["ExpressionDecoder<br/>MLP 128 → 64 → 1"]
    DEC --> MSE["MSE @ masked positions"]
    LN --> GP["graph_proj MLP<br/>128 → 128, L2-normalized"]
    EI["per-cell PPI edges (2, E)"] --> INFO["InfoNCE<br/>(1 + 5)-way cross-entropy"]
    GP --> INFO
    MSE --> TOT["total = recon + 3.0 × graph"]
    INFO --> TOT
```

Key architecture hyperparameters of the released `ember_base` recipe:

| Parameter | Value | Role |
|---|---|---|
| `embed_dim` | 128 | Token / output embedding dimension |
| `num_layers` / `num_heads` / `mlp_ratio` | 6 / 4 / 4.0 | Transformer depth and width |
| `context_length` | 1280 (1024 nonzero + 256 zero genes) | Genes per cell context |
| `mask_ratio` | 0.5 | Fraction of context masked for reconstruction |
| `use_graph_loss` / `graph_loss_weight` | true / 3.0 | PPI InfoNCE head and its weight |
| `graph_neg_ratio` / `graph_logit_scale` | 5 / 5.0 | Negatives per edge; inverse temperature |
| `graph_loss_batch_size` | 1024 | Max positive edges sampled per cell |
| `neg_samp_strat` | `per_pos_head` | Negatives resampled to exclude known edges/self-loops |

> [!TIP]
> Module creation order in `EmberModel.__init__` is deliberately fixed because it determines the parameter-init RNG stream — this is what allows released checkpoints to load with `strict=True` and reproduce the research implementation bit-for-bit ([model.py](ember/model.py#L179-L199)).

> [!TIP]
> The final LayerNorm output `x` is the product; the `ExpressionDecoder` and `graph_proj` are **training-only scaffolding** discarded at inference — extraction runs the model with zero mask positions and reads only the `embeddings` key of the output dict ([model.py](ember/model.py#L234-L259), [extract_embeddings.py](extract_embeddings.py#L51-L55)).

Sources: [model.py](ember/model.py#L117-L129), [model.py](ember/model.py#L201-L259), [ember_base.yaml](configs/pretrain/ember_base.yaml#L1-L47), [data.py](ember/data.py#L1-L16)

## The Training System

`pretrain.py` wires a Hydra config into the four collaborating objects: it loads the h5ad files, builds the gene vocabulary (rejecting duplicates and validating that the validation set has identical genes in identical order), loads the PPI edge list when `use_graph_loss=true`, and hands everything to `PretrainTrainer`. The trainer wraps the model with Hugging Face **accelerate** for gradient accumulation and device management, applies a linear-warmup + cosine-decay LR schedule, and writes checkpoints that include the full RNG state, the gene vocabulary, and both CSV loss logs (with optional W&B). Resume is driven by a `milestone.txt` marker in the results directory.

Sources: [pretrain.py](pretrain.py#L29-L77), [trainer.py](ember/trainer.py#L1-L2), [trainer.py](ember/trainer.py#L19-L98), [ember_base.yaml](configs/pretrain/ember_base.yaml#L49-L67)

## The Inference Path: From Checkpoint to Embedding Pickle

`extract_embeddings.py` reuses the pretraining data pipeline *unchanged* — same context length, zero-gene slots and normalization — but with `mask_ratio=0`, so a checkpoint sees exactly the context statistics it was trained on. Per-gene outputs are averaged over all cells of a group (e.g. a cell line) and over `--n-samples` independent context re-samplings, producing the pickle contract `embeds[group][gene_symbol] -> float32[128]` that evaluation consumes. Two guards run before inference: genes outside the model vocabulary are dropped, and `ember/alignment.py` runs a housekeeping-gene sanity check that refuses matrices whose gene labels look scrambled.

Sources: [extract_embeddings.py](extract_embeddings.py#L1-L11), [data.py](ember/data.py#L13-L15), [README.md](README.md#L91-L103), [alignment.py](ember/alignment.py#L1-L18)

## The Evaluation Framework: Frozen Embeddings, Lightweight Probes

![Compositional interface for downstream tasks](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/compositional_interface.png?raw=true)

Evaluation is **compositional by design**: embeddings are frozen, and each benchmark trains only a lightweight probe on top. A single `evaluate.py` entry point dispatches on the config's `evaluator` key — `pairs` routes to gene-pair MLP probes over concatenated embedding pairs, `drug` routes to DeepSet regression predicting unseen-drug log2FC. The protocol (per-fold hyperparameter sweep selected on validation, identical splits and test sets) is identical for every embedding, including third-party ones written to the same pickle format.

| Task | Config | `evaluator` | Embedding key |
|---|---|---|---|
| `pert-response-unseen-pert` | `pert_response_unseen_pert` | `pairs` | `HepG2`, `Jurkat`, `K562`, `RPE1` |
| `pert-response-cross-cellline` | `pert_response_cross_cellline` | `pairs` | " |
| `pert-response-cross-cellline-unseen-pert` | `pert_response_cross_cellline_unseen_pert` | `pairs` | " |
| `genetic-interaction` | `genetic_interaction` | `pairs` | `HAP1` |
| `lincs-unseen-drugs` | `lincs_unseen_drugs` | `drug` | DepMap id (`ACH-…`) |
| `tahoe-unseen-drugs` | `tahoe_unseen_drugs` | `drug` | Cellosaurus id (`CVCL_…`) |

Sources: [evaluate.py](evaluate.py#L1-L27), [run_pairs.py](ember/eval/run_pairs.py#L1-L10), [run_drug.py](ember/eval/run_drug.py#L1-L30), [README.md](README.md#L109-L125)

## Design Invariants Worth Knowing

Three cross-cutting decisions shape everything else in the codebase. First, **checkpoint compatibility is enforced loudly**: `ember/checkpoint.py` hard-codes the legacy research-codebase feature flags and refuses any checkpoint that deviates from the released recipe, rather than silently mis-loading it. Second, **train/extract symmetry** is a contract, not a convention — `SCDataset` is the single context-construction implementation for both stages. Third, the **graph signal is context-dependent**: the PPI edge list is subset per cell to genes present in that cell's context (by default only nonzero-expression genes), so the InfoNCE loss sees edges relevant to the observed expression state.

Sources: [checkpoint.py](ember/checkpoint.py#L11-L28), [data.py](ember/data.py#L13-L15), [data.py](ember/data.py#L79-L101), [ember_base.yaml](configs/pretrain/ember_base.yaml#L27)

## Suggested Reading Path

With the system map in place, the recommended progression follows the data flow through pretraining first, then evaluation. Continue with the model internals — [Gene Tokenization and Context Construction](6-gene-tokenization-and-context-construction), then the two objectives: [Masked Expression Reconstruction Objective](7-masked-expression-reconstruction-objective) and [InfoNCE Link Prediction on PPI Graph](8-infonce-link-prediction-on-ppi-graph). For the operational side, proceed to [Training Loop and Trainer Design](9-training-loop-and-trainer-design), [Hydra Configuration Reference](10-hydra-configuration-reference), and [Checkpointing and Resume Workflow](11-checkpointing-and-resume-workflow). On the downstream side, read [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits) followed by the probe pages — [Gene-Pair MLP Probes](13-gene-pair-mlp-probes), [Drug Response DeepSet Regression](14-drug-response-deepset-regression), and [Genetic Interaction Residual Metrics](15-genetic-interaction-residual-metrics) — and close with the integration contracts: [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models), [Alignment Checks and Data Validation](17-alignment-checks-and-data-validation), and [Testing and Reproducibility](19-testing-and-reproducibility). If you have not yet run the pipeline hands-on, revisit [Quick Start](2-quick-start) and [Extracting Contextual Gene Embeddings](4-extracting-contextual-gene-embeddings) first.
