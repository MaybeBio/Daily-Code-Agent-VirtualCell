

This page maps the **verified downstream task surface** of the helical framework onto its codebase. Helical's foundation models are pre-trained encoders; the value for a developer materializes in what you build on top of them: embeddings, zero-shot analyses, supervised fine-tuning, and perturbation prediction. Here we document the two architectural paradigms the repository actually implements — **embedding-based tasks** (consumed via `get_embeddings`) and **task-model tasks** (consumed via the fine-tuning composition layer) — with the notebooks, scripts, and classes that support each.

![Helical Logo](https://github.com/helicalAI/helical/blob/release/docs/assets/logo_and_text_v2.png?raw=true)

## The Downstream Task Taxonomy

The framework's design separates *representation* from *prediction*, and this separation is the root of its downstream task model. Every foundation model exposes two primitives — `process_data(AnnData) -> Dataset` and `get_embeddings(Dataset) -> ndarray` — codified in the runtime-checkable `BaseModelProtocol` [base_models.py](helical/models/base_models.py#L22-L26). Everything downstream falls into one of three lanes:

1. **Zero-shot embedding analysis** — cluster, visualize, map, or interpret embeddings with no additional training.
2. **Probing / lightweight heads** — train a small external neural network on frozen embeddings.
3. **End-to-end fine-tuning** — compose a backbone with a task head and train jointly via the fine-tuning framework.

The repository states this intent explicitly: "Run example notebooks on key downstream tasks from examples" [index.md](docs/index.md#L5-L10), and the example catalog is organized around exactly these lanes [README.md](README.md#L178-L192).

```mermaid
graph TB
    subgraph FM["Foundation Models (backbone)"]
        RNA["RNA: Geneformer, scGPT, UCE,<br/>TranscriptFormer, Tahoe-x1, Helix-mRNA,<br/>Mamba2-mRNA"]
        DNA["DNA: HyenaDNA, Caduceus, Evo 2"]
        LLM["LLM-backed: Cell2Sen (Gemma)"]
    end

    FM -->|"process_data() → get_embeddings()"| E["Embeddings (ndarray)"]
    FM -->|"composition"| FT["Fine-Tuning Model<br/>(backbone + head)"]

    E --> ZS["Zero-shot analysis<br/>clustering · reference mapping<br/>attention interpretability"]
    E --> PB["Probing<br/>frozen embeddings + small NN"]
    FT --> CLS["Classification<br/>cell-type / sequence tasks"]
    FT --> REG["Regression<br/>continuous targets"]

    LLM --> PERT["Perturbation prediction<br/>(C2S / Geneformer series)"]
    ZS --> OUT["Biological conclusions"]
    PB --> OUT
    CLS --> OUT
    REG --> OUT
    PERT --> OUT
```

Sources: [base_models.py](helical/models/base_models.py#L22-L56), [index.md](docs/index.md#L5-L10), [README.md](README.md#L178-L192)

## Paradigm 1 — Zero-Shot Embedding-Based Tasks

The lowest-friction downstream application requires **no training at all**: call `process_data`, then `get_embeddings`, and hand the resulting matrix to any analysis stack (scanpy, scikit-learn). The `HelicalBaseFoundationModel` contract makes this uniform across all fourteen model implementations, so the same downstream script swaps backbones by changing one class name [base_models.py](helical/models/base_models.py#L28-L56). The verified zero-shot applications in the example catalog are:

| Task | Example asset | What it demonstrates |
|---|---|---|
| Zero-shot reference mapping | `Geneformer-vs-TranscriptFormer.ipynb` | Map query cells to a reference atlas and compare two backbones |
| Drug perturbation prediction (zero-shot comparison) | `Geneformer-Series-Comparison.ipynb` | Compare Geneformer model scaling on perturbation outcomes |
| Embedding-mode exploration | `Cell-Gene-Cls-embedding-generation.ipynb` | Cell vs. gene vs. `CLS` embedding extraction modes |
| Attention interpretability | `Tahoe-x1-Tutorial.ipynb` | Cell/gene embeddings plus attention-weight visualization |

Sources: [README.md](README.md#L178-L192), [base_models.py](helical/models/base_models.py#L28-L56)

The Tahoe-x1 integration additionally supports extracting **both cell and gene embeddings from raw counts** with attention weight extraction "for interpretability" [README.md](README.md#L36-L40), while the Cell2Sentence-Scale models expose "embeddings and perturbation prediction" on Gemma 2B/27B backbones [README.md](README.md#L41-L43). For the mechanics of how `AnnData` becomes a `Dataset` before embedding, see [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings).

> [!TIP]
> Because zero-shot tasks depend only on the `BaseModelProtocol` interface, you can benchmark N backbones against the same downstream analysis script — this is exactly how the Geneformer-vs-TranscriptFormer comparison notebook is constructed.

## Paradigm 2 — Probing Frozen Embeddings

Probing keeps the backbone frozen and trains an external, lightweight predictor on top of its output. Two notebooks in the catalog follow this pattern explicitly: **Cell-Type-Annotation.ipynb** — "probing with scGPT by training a neural network to predict cell type annotations" — and **Hyena-DNA-Inference.ipynb** — "training a neural network on 18 downstream classification tasks" [README.md](README.md#L184-L186). The probing lane is deliberately outside helical's own abstraction: the framework hands you the `ndarray` from `get_embeddings` [base_models.py](helical/models/base_models.py#L22-L26), and your probe lives in ordinary PyTorch/sklearn code. Choose this paradigm when inference cost must stay low (embed once, probe many times) or when you need experiment isolation between representation and classifier.

## Paradigm 3 — End-to-End Fine-Tuning for Supervised Tasks

Helical's native supervised path is the fine-tuning composition layer. The `HelicalBaseFineTuningModel` base class accepts a `fine_tuning_head` that is either the string `"classification"` / `"regression"` or any custom `HelicalBaseFineTuningHead` subclass, with `output_size` derived from your label space [base_models.py](helical/models/base_models.py#L220-L269). String heads are instantiated internally — `ClassificationHead(output_size)` and `RegressionHead(output_size)` — and invalid task names raise `NotImplementedError` at construction time, not at training time [base_models.py](helical/models/base_models.py#L242-L260).

Both stock heads share the same minimal architecture — dropout (default `0.02`) followed by a single linear projection — differing only in the semantic of `output_size` (number of classes vs. number of continuous outputs) [fine_tuning_heads.py](helical/models/fine_tune/fine_tuning_heads.py#L23-L121). Custom task types are supported by subclassing the abstract head and implementing `forward()` and `set_dim_size()`; the backbone calls `set_dim_size` with its embedding dimension to wire the linear layer lazily [fine_tuning_heads.py](helical/models/fine_tune/fine_tuning_heads.py#L6-L21). For head internals and composition patterns, see [Fine-Tuning Heads](11-fine-tuning-heads) and [Fine-Tuning Model Composition](12-fine-tuning-model-composition).

### Reference Workflow: Cell-Type Classification

The repository's canonical fine-tuning script (`examples/fine_tune_models/fine_tune_geneformer.py`) demonstrates the complete downstream classification loop. The workflow is:

```mermaid
flowchart LR
    A["Load AnnData<br/>(h5ad or HF dataset)"] --> B["Derive label set<br/>from obs column"]
    B --> C["Instantiate FineTuningModel<br/>head='classification',<br/>output_size=len(labels)"]
    C --> D["process_data(adata)"]
    D --> E["Add label column +<br/>map classes → ids"]
    E --> F["train(train_dataset,<br/>label='cell_types')"]
    F --> G["get_outputs(dataset)"]
    G --> H["save_model / load_model"]
```

The concrete implementation: labels are pulled from `ann_data.obs["LVL1"]`, the model is constructed with `fine_tuning_head="classification"` and `output_size=len(label_set)`, a `cell_types` column is attached to the processed dataset, classes are mapped to integer ids via `dataset.map`, then `train` → `get_outputs` → `save_model` → `load_model` execute in sequence [fine_tune_geneformer.py](examples/fine_tune_models/fine_tune_geneformer.py#L21-L53). The same script loads labels from HuggingFace data via `get_anndata_from_hf_dataset` as an alternative entry point [fine_tune_geneformer.py](examples/fine_tune_models/fine_tune_geneformer.py#L16-L18).

Sources: [fine_tune_geneformer.py](examples/fine_tune_models/fine_tune_geneformer.py#L9-L53), [base_models.py](helical/models/base_models.py#L220-L269)

### Task-Model Lifecycle Contract

Beyond the fine-tuning layer, helical defines a dedicated abstraction for models "trained for a specific task (such as classification)" — the `BaseTaskModel` class mandates the full lifecycle: `compile`, `train`, `predict`, `save`, and `load` as abstract methods [base_models.py](helical/models/base_models.py#L190-L217). This is the contract that keeps downstream task models interchangeable once trained, and it pairs with the persistence layer: `save_model` persists **both backbone and head state dicts**, so a fine-tuned checkpoint restores completely via `load_model` [base_models.py](helical/models/base_models.py#L283-L297). Checkpoint portability details — including the three accepted legacy formats — are documented in [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading).

> [!TIP]
> The `load_model` path deliberately preserves the fine-tuning head when loading backbone-only or legacy-pickle checkpoints from pre-v2.0.0 releases — re-instantiate with the same head configuration, then call `load_model`, and partial checkpoints won't silently destroy your trained head weights.

Sources: [base_models.py](helical/models/base_models.py#L190-L217), [base_models.py](helical/models/base_models.py#L283-L319)

## Which Models Support Which Tasks

| Model family | Fine-tuning support | Verified downstream assets |
|---|---|---|
| Geneformer | `GeneformerFineTuningModel` | Classification tutorial, zero-shot perturbation comparison |
| scGPT | `scgpt/fine_tuning_model.py` present | Cell-type annotation probing notebook |
| UCE | `uce/fine_tuning_model.py` present | Embedding-based analyses |
| Caduceus, Helix-mRNA, Mamba2-mRNA, HyenaDNA | dedicated `fine_tuning_model.py` per model | HyenaDNA fine-tuning on downstream benchmarks; Helix-mRNA mRNA-therapy use cases |
| Cell2Sen (Gemma-based) | LLM-backed, no head composition | Embeddings + perturbation prediction |
| Tahoe-x1 | Embedding + attention extraction | Cell/gene embeddings, attention visualization |
| TranscriptFormer | Zero-shot reference mapping focus | Geneformer-vs-TranscriptFormer comparison |

Every documented fine-tunable model ships its own `fine_tuning_model.py` under `helical/models/<model>/` — confirmed for geneformer, uce, and scgpt above, and mirrored by the docs pages for caduceus, helix_mrna, hyenadna, mamba2_mrna [geneformer_fine_tune.md](docs/fine_tuning_models/geneformer_fine_tune.md#L1-L8). Model-by-model task suitability is covered in [Model Catalog and Selection Guide](4-model-catalog-and-selection-guide) and the implementation deep dives ([14-single-cell-rna-foundation-models](14-single-cell-rna-foundation-models), [15-dna-sequence-models](15-dna-sequence-models), [16-state-space-and-mrna-models](16-state-space-and-mrna-models), [17-llm-backed-cell-models](17-llm-backed-cell-models)).

Sources: [README.md](README.md#L178-L192), [geneformer_fine_tune.md](docs/fine_tuning_models/geneformer_fine_tune.md#L1-L8)

## Data Validity Guardrails for Downstream Work

Downstream quality is bounded upstream by input validity, and helical enforces this per modality. RNA models inherit `ensure_rna_data_validity`, which verifies the gene-name column exists in `adata.var`, that gene identifiers are strings when using the `"index"` key, and that raw counts are integers (sums stored in `adata.obs["total_counts"]` with a `% 1 == 0` check) [base_models.py](helical/models/base_models.py#L58-L101). DNA models inherit `get_valid_dna_sequence`, which rejects any sequence containing characters outside `ACTGN` [base_models.py](helical/models/base_models.py#L146-L187); RNA sequence models analogously enforce `ACUGNE` [base_models.py](helical/models/base_models.py#L103-L143). These guards run before any downstream task can consume the data, meaning classification or perturbation failures caused by malformed inputs surface at `process_data` time with explicit error messages. Gene-identifier preparation is detailed in [Gene ID Mapping and Validation](19-gene-id-mapping-and-validation).

Sources: [base_models.py](helical/models/base_models.py#L58-L101), [base_models.py](helical/models/base_models.py#L146-L187)

## Choosing a Task Strategy

| Criterion | Zero-shot embeddings | Probing | End-to-end fine-tuning |
|---|---|---|---|
| Training cost | None | Low (small NN only) | Highest (backbone + head) |
| Code surface in helical | `process_data` + `get_embeddings` | Same, plus external probe | `FineTuningModel` + head + `train` |
| Best for | Atlas mapping, clustering, exploratory perturbation readouts | Fast iteration, frozen-backbone benchmarks | Label-rich supervised prediction |
| Checkpoint artifacts | None | Probe only | Full state dict (backbone + head) |
| Framework support | Universal protocol | Embedding hand-off | Native `BaseTaskModel` lifecycle |

Sources: [base_models.py](helical/models/base_models.py#L22-L56), [base_models.py](helical/models/base_models.py#L190-L297), [fine_tune_geneformer.py](examples/fine_tune_models/fine_tune_geneformer.py#L21-L53)

## Recommended Reading Progression

You are at the final page of the Deep Dive catalog. To operationalize downstream tasks:

1. Generate embeddings first — [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings)
2. Build supervised heads — [Fine-Tuning Heads](11-fine-tuning-heads) → [Fine-Tuning Model Composition](12-fine-tuning-model-composition) → [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading)
3. Run the end-to-end notebooks — [Hands-On Tutorial Notebooks](5-hands-on-tutorial-notebooks), starting from `Quick-Start-Tutorial.ipynb` as recommended by the repository [README.md](README.md#L176-L192)