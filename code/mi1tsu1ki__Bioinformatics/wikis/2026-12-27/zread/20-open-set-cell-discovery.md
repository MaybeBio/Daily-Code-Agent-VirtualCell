

Open-Set Cell Discovery is the third capability of scBridge-FM's biological interpretability suite: it detects cells whose types were **never shown to the classifier**, quantifies detection quality with AUROC/AUPRC, and characterizes the discovered population through statistically validated differential expression. Unlike the closed-set benchmarks (where test labels are filtered to known classes), this feature answers a different scientific question — "which cells in this query cohort do not belong to any type the model was trained on, and what genes define them?" The entire mechanism lives in one pure-NumPy evaluator, `evaluate_open_set_novelty_and_deg`, plus one architectural hook in the classifier head, and is exercised end-to-end by the held-out `delta` protocol in the master experiment suite.

Sources: [interpret.py](src/scbridge_fm/interpret.py#L1), [data.py](src/scbridge_fm/data.py#L303-L311), [run_experiments.py](scripts/run_experiments.py#L6)

## Concept Map: From Latent Space to Novel-Type Naming

The feature is a pipeline of four stages, each decoupled from the others: embedding extraction (GPU, done once), novelty scoring (CPU, re-runnable), statistical characterization, and downstream naming. This decoupling means you can re-score a checkpoint or re-rank DEGs without touching the model. The concept relationship below shows how the cosine prototypical head, the dual-channel score, and the LLM naming path connect:

```mermaid
graph TD
    subgraph Encoder["Fine-Tuned Encoder (held-out checkpoint)"]
        ZT["z_train — known cells, L2-normalized"]
        ZQ["z_query — full test set, L2-normalized"]
    end

    subgraph Score["evaluate_open_set_novelty_and_deg (pure NumPy)"]
        P["Known-class prototypes<br/>(normalized mean latents)"]
        COS["Cosine novelty<br/>1 − max cos(z_q, protos)"]
        MAHA["Mahalanobis distance<br/>tied covariance + 0.05·I shrinkage"]
        FUSE["Fused score<br/>0.6·z(cos) + 0.4·z(maha)"]
        THR["Percentile threshold<br/>3% detection floor"]
    end

    subgraph Out["Artifacts"]
        MET["auroc_cosine / auroc_mahalanobis<br/>auroc_combined / auprc_combined"]
        DEG["top_degs — Top-15<br/>Mann-Whitney validated"]
        SUM["experiment_summary.json<br/>→ open_set_discovery"]
    end

    LLM["gptcelltype_name_cluster<br/>(Ollama 32B ↔ offline marker KB)"]
    FIG["fig7_openset_and_gptcelltype_32b.png"]

    ZT --> P
    P --> COS
    P --> MAHA
    ZQ --> COS
    ZQ --> MAHA
    COS --> FUSE
    MAHA --> FUSE
    FUSE --> THR
    THR --> MET
    THR --> DEG
    MET --> SUM
    DEG --> SUM
    SUM --> FIG
    DEG -.->|"gene list"| LLM
```

Sources: [interpret.py](src/scbridge_fm/interpret.py#L311-L399), [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L85-L94), [generate_figures.py](scripts/generate_figures.py#L1)

## Architectural Enabler: The Cosine Prototypical Head

Open-set scoring is only meaningful because the classifier head exposes raw geometry. `CosinePrototypicalHead` normalizes both cell embeddings and learnable prototypes, and returns **two** tensors: the scaled logits used for closed-set training (`cos_sim × scale`, with the learnable scale clamped to [2, 64]) and the **unscaled cosine similarity matrix** — the exact quantity the novelty detector consumes conceptually. This is why the head is the default classifier: any model built with `n_classes > 0` automatically instantiates the prototypical head (`prototypical=True`), so every checkpoint in the repo is open-set-ready by construction. The closed-set counterpart of this head is documented in [LoRA Adapters and Prototype Head](9-lora-adapters-and-prototype-head).

Sources: [model.py](src/scbridge_fm/model.py#L296-L310), [model.py](src/scbridge_fm/model.py#L346-L348), [model.py](src/scbridge_fm/model.py#L370-L377)

## The Dual-Channel Novelty Score

The evaluator builds one prototype per known class as the L2-normalized mean of that class's training latents, then scores every query cell with two complementary geometric signals. The **cosine channel** measures angular distance to the nearest prototype — sensitive to a cell pointing in an untrained direction, but blind to within-class spread. The **Mahalanobis channel** inverts a **tied covariance** estimated from pooled per-class residuals (`z_c − proto_c`, only classes with more than one cell contribute), regularized with `0.05·I` shrinkage for numerical stability with a 256-dimensional latent, and takes the minimum distance over known classes — sensitive to density but requires the covariance estimate to be trustworthy. The fusion standardizes both signals over the query batch and combines them as `0.6·z(cosine_novelty) + 0.4·z(mahalanobis)`; each channel's standalone AUROC is reported alongside the fused score so you can diagnose which geometry carries the signal on your data.

| Property | Cosine novelty channel | Mahalanobis channel |
|---|---|---|
| Geometry | Angular distance to nearest prototype | Whitened distance to nearest prototype |
| Covariance handling | None — direction only | Tied covariance from pooled residuals + `0.05·I` |
| Failure mode | Blind to spread; fooled by shifted-but-parallel classes | Degrades when a known class has ≤1 training cell |
| Fusion weight (standardized) | 0.6 | 0.4 |
| Reported metric | `auroc_cosine` | `auroc_mahalanobis` |

Sources: [interpret.py](src/scbridge_fm/interpret.py#L321-L337), [interpret.py](src/scbridge_fm/interpret.py#L339-L362)

> [!TIP]
> The entire evaluator is pure NumPy/SciPy operating on **precomputed embeddings** — there is no `torch.no_grad` wrapper and no GPU dependency. This is deliberate: novelty scoring is a post-hoc operation you can iterate on (different fusion weights, different thresholds) in seconds, completely decoupled from the 10-epoch held-out fine-tuning that produces the embeddings.

## Detection Thresholding and DEG Extraction

Threshold selection is empirical rather than fixed: the detector flags the top percentile of the fused score corresponding to the **true unseen fraction** in the query set, with a hard floor of 3% so a near-pure-known query set still yields a usable detection set. The statistical characterization then contrasts detected cells against the known background: the top 40 genes by mean log-fold-change are tested with one-sided Mann-Whitney U (`alternative="greater"`), and the final list is sorted by `(p_value, −logfc)` and truncated to 15. Note that ground truth is passed as a separate `is_unseen_true` boolean array — not `y_test`, which the protocol deliberately fills with dummy zeros.

| Output key | Meaning |
|---|---|
| `n_query_cells` / `n_true_unseen` | Scored population size and ground-truth unseen count |
| `auroc_cosine` / `auroc_mahalanobis` / `auroc_combined` | Per-channel and fused detection AUROC |
| `auprc_combined` | Precision-recall area of the fused score (robust to unseen-fraction skew) |
| `detected_novel_cells` | Cells above the percentile threshold |
| `top_degs[i]` | `{gene, logfc, mean_novel, mean_bg, p_value}` — 15 entries |

Sources: [interpret.py](src/scbridge_fm/interpret.py#L359-L399)

## The Held-Out Delta Protocol

The experiment suite validates the detector by constructing a genuine open-set problem: pancreatic **`delta` cells are removed entirely from training and validation**, so the model has never seen the class it must later discover. The protocol re-maps remaining labels through an `old_to_new` index (so prototype construction sees a contiguous 0..C−1 known-class space), keeps the full test set intact with dummy labels, and packages everything as a `BenchmarkSplit` named `hpancreas_openset_delta` — reusing the closed-set split's gene vocabulary, batches, and co-expression prior. Fine-tuning starts from the pan-organ pretrained weights with CORAL alignment, exactly matching the closed-set base recipe, which makes the open-set AUROC a fair statement about the detector rather than about a differently-trained model. This contrasts with `build_benchmark_split`, which filters test cells to known classes precisely to *avoid* open-set contamination in the closed-set benchmarks.

```mermaid
flowchart TD
    A["split_pan_1024<br/>closed-set hPancreas split"] --> B{"delta in<br/>class_names?"}
    B -->|yes| C["Mask delta out of<br/>train + validation"]
    C --> D["Remap labels old→new<br/>(known_names minus delta)"]
    D --> E["Test set kept intact<br/>y_test ← dummy zeros"]
    E --> F["BenchmarkSplit<br/>hpancreas_openset_delta"]
    F --> G["finetune_cross_platform<br/>sd_pan_base init + CORAL"]
    G --> H["predict_embeddings_and_logits<br/>→ z_train, z_query"]
    H --> I["evaluate_open_set_novelty_and_deg<br/>ground truth: y_test == delta"]
    I --> J["summary.open_set_discovery<br/>.hpancreas_holdout_delta"]
    B -->|no| K["Skip (resume guard)"]
```

| Protocol parameter | Value | Rationale |
|---|---|---|
| Held-out class | `delta` | Rare endocrine subtype — realistic discovery target |
| Initialization | `sd_pan_base` (pan-organ pretrained) | Same transfer recipe as the closed-set winner |
| Alignment mode | `coral` | Matches base benchmark configuration |
| Epochs / batch / lr | 10 / 64 / 3.5e-4 | Identical to closed-set base fine-tuning |
| Checkpoint | `scbridge_hpancreas_openset_delta.pt` | Resumable artifact |
| Summary key | `hpancreas_holdout_delta` | Doubles as the resume guard |

Sources: [run_experiments.py](scripts/run_experiments.py#L720-L778), [data.py](src/scbridge_fm/data.py#L272-L287), [data.py](src/scbridge_fm/data.py#L303-L311), [run_experiments.py](scripts/run_experiments.py#L49-L53)

> [!TIP]
> The label-remap step (`old_to_new`) is load-bearing: prototypes are indexed by class id 0..C−1, so without remapping, the removed `delta` id would leave a gap and silently misalign prototypes with training labels. The dummy-zero `y_test` is equally deliberate — it prevents any downstream consumer from accidentally treating the open-set split as a closed-set classification benchmark.

## Consuming Open-Set Artifacts

Results persist to `outputs/summary/experiment_summary.json` under `open_set_discovery` (initialized as an empty dict and saved atomically after each stage, so the run is interruptible like every other suite stage — see [Resumable Budget Training](14-resumable-budget-training) and [Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline)). The figure generator reads that same JSON and renders `fig7_opets_and_gptcelltype_32b` alongside the LLM naming benchmark; the web workbench surfaces both through `GET /api/summary` and `GET /figures/{filename}`. There is **no live open-set endpoint** in the FastAPI server — correctly so, because genuine open-set evaluation requires held-out retraining, not an inference-time toggle. The interactive path for a *discovered* population is different: feed its `top_degs` gene list to `POST /api/gptcelltype`, which routes through `gptcelltype_name_cluster` for zero-shot naming via local Ollama 32B models with graceful fallback to the offline canonical marker knowledge base (covered in [Ollama GPTCelltype Integration](22-ollama-gptcelltype-integration) and [Canonical Marker Knowledge Base](21-canonical-marker-knowledge-base)).

![Open-set discovery and GPTCelltype 32B benchmark](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig7_openset_and_gptcelltype_32b.png?raw=true)

| Artifact | Location | Access path |
|---|---|---|
| Measured AUROC/AUPRC + DEGs | `experiment_summary.json → open_set_discovery` | `GET /api/summary` |
| Publication figure | `outputs/figures/fig7_opets_and_gptcelltype_32b.png` | `GET /figures/{filename}` |
| Novel-type naming | `top_degs` gene symbols | `POST /api/gptcelltype` |

Sources: [run_experiments.py](scripts/run_experiments.py#L63-L84), [server.py](app/server.py#L137-L148), [server.py](app/server.py#L244-L255), [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L1-L7), [generate_figures.py](scripts/generate_figures.py#L1)

## Reading Path

Within the Biological Interpretability track, the natural progression is [Integrated Gradients Attribution](18-integrated-gradients-attribution) → [In-Silico Knockout Engine](19-in-silico-knockout-engine) → this page, since the knockout screen and the open-set DEG extractor share the same `markers` knowledge base and statistical machinery. To see how the discovered DEGs get biological names, continue to [Ollama GPTCelltype Integration](22-ollama-gptcelltype-integration); for how `fig7` is rendered from the persisted JSON, see [Figures and Measured Results](29-figures-and-measured-results).