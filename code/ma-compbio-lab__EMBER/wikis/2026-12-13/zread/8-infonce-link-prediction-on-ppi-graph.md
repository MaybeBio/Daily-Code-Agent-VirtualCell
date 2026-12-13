

This page documents EMBER's second pretraining objective: an InfoNCE contrastive loss that teaches the transformer which gene pairs interact, using a STRING protein–protein interaction (PPI) graph as ground truth. It complements the masked-expression reconstruction objective covered in [Masked Expression Reconstruction Objective](7-masked-expression-reconstruction-objective): reconstruction constrains each gene token to a scalar target, while link prediction constrains the *geometry* between pairs of contextual embeddings. We trace the objective end-to-end — graph ingestion in `ember/data.py`, the projection head and loss in `ember/model.py`, and its observability in `ember/trainer.py` — then show how to disable it via the `ember_nograph` ablation config.

![EMBER architecture and pretraining](https://github.com/ma-compbio-lab/EMBER/blob/main/docs/figures/architecture_pretraining.png?raw=true)

## Why a Relational Objective Alongside Reconstruction

The reconstruction loss trains each token independently: predict the masked scalar expression from surrounding context. It says nothing explicit about *pairwise* gene relationships. The graph loss fills exactly this gap by pulling embeddings of interacting genes together in a projected cosine space and pushing non-interacting pairs apart — an objective the model class docstring describes as "InfoNCE over PPI edges in the context, scored in a projected, L2-normalised space". Because it is a *ranking* loss rather than a binary classifier, its docstring notes a key robustness property: it "tolerates unrecorded positive edges", i.e., a negative sample that happens to be an unannotated true interaction only softens the loss rather than producing a hard wrong label.

Both losses are computed on the **same transformer output** — the post-LayerNorm contextual embeddings — with the total loss combining them as `loss = recon_loss + graph_loss_weight × graph_loss`. The two objectives therefore shape one shared representation space, with the graph branch acting through its own dedicated projection head rather than the shared decoder.

```mermaid
flowchart TB
    subgraph Input["Cell context: 1280 gene tokens"]
        GI["gene_embedding&#91;gene_ids&#93;"]
        EE["expression_encoder(expression)"]
        MT["mask_token at masked positions"]
    end
    GI --> SUM["x = gene_emb + expr_emb_masked"]
    EE --> SUM
    MT --> SUM
    SUM --> TB["Transformer encoder (6 layers, pre-norm)"]
    TB --> LN["Final LayerNorm → contextual gene embeddings"]
    LN --> DEC["ExpressionDecoder (2-layer MLP)"]
    DEC --> MSE["MSE on masked positions"]
    LN --> GP["graph_proj (2-layer MLP, graph-only head)"]
    GP --> L2N["L2-normalise → cosine space"]
    L2N --> NCE["InfoNCE over PPI edges"]
    MSE --> TOTAL["loss = recon + 3.0 × graph"]
    NCE --> TOTAL
```

Sources: [model.py](ember/model.py#L117-L129), [model.py](ember/model.py#L273-L279), [model.py](ember/model.py#L247-L249)

## PPI Graph Ingestion and Per-Cell Edge Subsetting

The graph ships as a two-column edge list — `graphs/9606.filtered_800_adaptive_gene_symbols.csv` with header `gene1,gene2` and roughly 336K STRING edges — wired in via `paths.graph_path` in the pretraining config. `SCDataset.__init__` loads it once at dataset construction: both endpoints of every edge are mapped from gene symbols to AnnData column indices through `gene_name_to_col`, edges with either endpoint missing from the dataset's gene set are dropped, and the surviving edges are stored as a global `self.edge_index` tensor of shape `(2, E)`. The constructor also prints a coverage report (genes in AnnData vs. in graph, edges retained) so you can immediately see how much of the PPI your gene panel supports.

Edges are then **re-derived per cell**, because each cell sees a different 1280-gene context (1024 sampled nonzero-expression genes + 256 zero-expression genes). `subset_graph` builds a boolean mask over vocabulary indices, keeps only edges whose both endpoints were selected, and remaps them from global column IDs to local context positions `[0, N)` — this local indexing is what the model consumes. Finally, when `graph_on_nonzero: true` (the default in `ember_base.yaml`), edges touching a zero-expression gene are discarded, so link prediction is supervised only between genes that were actually expressed in that cell.

```mermaid
flowchart TD
    CSV["graphs/9606.filtered_800_...csv<br/>gene1,gene2 ≈ 336K STRING edges"] --> MAP["SCDataset.__init__:<br/>symbols → AnnData column indices<br/>+ coverage report"]
    MAP --> EI["edge_index (2, E), global column IDs"]
    TOK["tokenize(): select 1280 context genes<br/>(1024 nonzero + 256 zero slots)"] --> SUB
    EI --> SUB["subset_graph(): edges with both endpoints<br/>in context → local positions &#91;0, N&#41;"]
    SUB --> NZ{"graph_on_nonzero?"}
    NZ -- "true (default)" --> KEEP["drop edges touching zero-expression genes"]
    NZ -- false --> OUT
    KEEP --> OUT["batch['edge_index'] = list of per-cell (2, E_i) tensors"]
```

Sources: [data.py](ember/data.py#L11-L12), [data.py](ember/data.py#L79-L101), [data.py](ember/data.py#L159-L173), [data.py](ember/data.py#L190-L194), [ember_base.yaml](configs/pretrain/ember_base.yaml#L17-L27), [9606.filtered_800_adaptive_gene_symbols.csv](graphs/9606.filtered_800_adaptive_gene_symbols.csv#L1-L5), [README.md](README.md#L15-L16)

## The Graph Projection Head

When `use_graph_loss` is enabled, `EmberModel.__init__` creates `graph_proj`, a private two-layer MLP: `Linear(embed_dim, proj_dim) → GELU → Dropout(graph_proj_dropout) → Linear(proj_dim, proj_dim)`. With the base config (`embed_dim: 128`, `graph_proj_dim: 128`, `graph_proj_dropout: 0.1`) this is a 128→128→128 projection. Its purpose is architectural separation: the contrastive geometry lives in a dedicated head, so the InfoNCE gradients reshape a *learned metric space* on top of the shared embeddings without directly distorting the reconstruction pathway through the decoder. If `use_graph_loss` is false, `graph_proj` is set to `None` and the attribute simply does not exist in the state dict — relevant when loading the `ember_nograph` checkpoints with `strict=True`.

The head is applied per cell inside `forward`: after the transformer and final LayerNorm produce `x` of shape `(B, N, D)`, the graph loss is computed independently for each cell's `x[i]` against its own edge list, and the per-cell losses are averaged over the cells that have at least one edge. Cells with empty edge lists are skipped entirely rather than contributing a zero — a meaningful distinction for sparse contexts, since averaging only over edge-bearing cells keeps the loss scale stable.

Sources: [model.py](ember/model.py#L190-L199), [model.py](ember/model.py#L237-L245), [ember_base.yaml](configs/pretrain/ember_base.yaml#L42-L43)

## InfoNCE Mechanics: Cosine Logits and (1+R)-way Classification

`_compute_graph_loss_infonce` implements the loss for one cell in five steps. First, contextual embeddings are projected through `graph_proj` and L2-normalised, so all similarity scores are cosine similarities. Second, if the cell has more than `graph_loss_batch_size` (1024) edges, a random permutation subsamples them — bounding per-cell compute without biasing toward any particular genes. Third, each positive edge `(u, v)` is scored as `cos(z[u], z[v]) × graph_logit_scale`, where `graph_logit_scale = 5.0` acts as the inverse temperature of the contrastive softmax. Fourth, for every positive, `graph_neg_ratio = 5` negative destination embeddings are gathered and scored the same way against the source. Fifth, positive and negative scores are concatenated into `(K, 1+R)` logits with the positive at index 0, and a standard cross-entropy against an all-zeros label vector turns link prediction into a 6-way classification per edge.

Formally, for a positive edge `(u, v)` with negative destinations `n₁..n_R`:

$$\mathcal{L}_{(u,v)} = -\log \frac{\exp(s \cdot \cos(z_u, z_v))}{\exp(s \cdot \cos(z_u, z_v)) + \sum_{k=1}^{R} \exp(s \cdot \cos(z_u, z_{n_k}))}$$

| Hyperparameter | Base value | Role |
|---|---|---|
| `use_graph_loss` | `true` | Gates the loss and the `graph_proj` head |
| `graph_loss_weight` | `3.0` | Multiplier in the total loss (graph term dominates reconstruction weighting) |
| `graph_proj_dim` | `128` | Output dim of the projection MLP (defaults to `embed_dim` if `None`) |
| `graph_proj_dropout` | `0.1` | Dropout inside the projection MLP |
| `graph_loss_batch_size` | `1024` | Max positive edges scored per cell |
| `graph_neg_ratio` | `5` | Negatives per positive → 6-way classification |
| `neg_samp_strat` | `"per_pos_head"` | Negative sampling strategy (see next section) |
| `graph_logit_scale` | `5.0` | Inverse temperature on cosine scores |

Sources: [model.py](ember/model.py#L273-L297), [model.py](ember/model.py#L316-L321), [model.py](ember/model.py#L286-L293), [ember_base.yaml](configs/pretrain/ember_base.yaml#L40-L47)

## Negative Sampling: `random` vs `per_pos_head`

The negative strategy is a constructor-validated choice between two modes. In `random` mode, negative destinations are drawn uniformly with `torch.randint(num_nodes, (num_pos, R))` — cheap, but will occasionally sample known interaction partners (false negatives) or the source node itself.

The default `per_pos_head` mode is more careful: it builds a boolean exclusion matrix of shape `(num_nodes, num_nodes)` marking every *known edge in the cell's full context edge list* plus the diagonal (self-loops), then repeatedly resamples any drawn negative that landed on an excluded entry — up to three correction rounds, exiting early once no invalid samples remain. Because the exclusion matrix is built from the complete `edge_index` (not merely the ≤1024-edge subsample being scored), negatives can never collide with an annotated edge that simply wasn't selected for scoring.

| | `random` | `per_pos_head` (default) |
|---|---|---|
| Negative draw | Uniform over all `num_nodes` | Uniform, with up to 3 rejection-resampling rounds |
| Excludes annotated edges | No | Yes — full context edge set, not just the sampled subset |
| Excludes self-loops | No | Yes (matrix diagonal) |
| False-negative rate | Non-zero, tolerated by ranking loss | Near zero |
| Extra cost | None | O(N²) bool matrix per cell (N = 1280 → ~1.6M entries, GPU-trivial) |

> [!TIP]
> The exclusion matrix in `per_pos_head` is built from the **entire per-cell context edge list** (`edge_index`), not the randomly capped positive sample (`pos_edge_index`). This subtlety matters: with `graph_loss_batch_size=1024` subsampling, a naive implementation would let negatives collide with real edges that were merely unsampled — EMBER avoids this class of false negatives entirely.

Sources: [model.py](ember/model.py#L146-L148), [model.py](ember/model.py#L162-L168), [model.py](ember/model.py#L299-L313)

## Interaction with Masking, Ragged Batches, and the Trainer

A critical detail: the InfoNCE loss is computed on the **masked forward pass**. In `forward`, 50% of context positions (per `mask_ratio`) have their expression embeddings replaced by the learned `mask_token` before the transformer runs, and it is these masked-contextual embeddings `x` — not clean embeddings — that feed `graph_proj`. The model therefore must judge whether two genes interact while half the expression evidence (including, for many edges, one endpoint's expression) is hidden, inferring interaction likelihood from gene identity and remaining context. This is a stronger training signal than contrastive learning on raw expression profiles.

Batch plumbing reflects the variable-structure graph: because edge counts differ per cell, `collate_fn` passes `edge_index` through as a plain Python **list** of per-cell tensors rather than stacking it, and `forward` accepts it as `Optional[list]`. The trainer forwards this list untouched into the model and reads `outputs["graph_loss"]` for observability: every optimizer step appends `graph_loss` to `log_train.csv` (columns: `step, epoch, loss, recon_loss, graph_loss, lr, grad_norm`) and to W&B as `train/graph_loss` when enabled. Validation mirrors this: `evaluate()` accumulates `val_graph_loss` over batches that produced a graph loss, and early stopping triggers on the combined `val_loss` — so a diverging graph objective can stop training even when reconstruction improves.

```mermaid
flowchart LR
    DS["SCDataset.__getitem__"] -->|"edge_index (2, E_i)"| COLL["collate_fn<br/>keeps edge_index as list"]
    COLL -->|"batch['edge_index'] list"| FWD["EmberModel.forward<br/>loops cells, skips empty edge lists"]
    FWD -->|"outputs['graph_loss']"| TR["PretrainTrainer.train_epoch<br/>backward on loss = recon + 3.0 × graph"]
    TR --> LOG["log_train.csv / W&B<br/>train_graph_loss per step"]
    TR --> VAL["evaluate()<br/>val_graph_loss + early stopping"]
```

Sources: [model.py](ember/model.py#L224-L243), [data.py](ember/data.py#L202-L217), [trainer.py](ember/trainer.py#L84-L88), [trainer.py](ember/trainer.py#L199-L237), [trainer.py](ember/trainer.py#L261-L268), [trainer.py](ember/trainer.py#L320-L323)

> [!TIP]
> When reading training curves, interpret `graph_loss` against its theoretical floor: ln(6) ≈ 1.79 for the base recipe's 6-way classification (random guessing among 1 positive + 5 negatives), not 0 or ln(2). A graph loss plateauing near 1.79 means the projection head has learned nothing discriminative.

## Disabling the Objective: The `ember_nograph` Ablation

The graph objective is fully removable without touching model code. `configs/pretrain/ember_nograph.yaml` inherits everything from `ember_base` via Hydra defaults and overrides three things: `model.use_graph_loss: false`, `paths.graph_path: null`, and `paths.val_anndata_path: null` (falling back to a random 1% train split via `data.train_ratio`). With `use_graph_loss: false`, the constructor skips `graph_proj` entirely — the released `ember_nograph` checkpoints contain no graph-head parameters, and no edge list is loaded at dataset construction. Note the ablation runs a longer schedule (250 epochs, `early_stopping_patience: 99999`) versus the base recipe's 100 epochs, so it is not a pure drop-in comparison at equal compute.

| Override | `ember_base` | `ember_nograph` |
|---|---|---|
| `model.use_graph_loss` | `true` | `false` |
| `paths.graph_path` | `graphs/9606.filtered_800_...csv` | `null` |
| Validation source | Held-out donor h5ad | Random 1% of training cells |
| Epochs / early stopping | 100 / patience 25 | 250 / patience 99999 |

Run it with: `python pretrain.py --config-name ember_nograph paths.anndata_path=/path/to/cells.h5ad` (documented in the config header). Hyperparameter semantics for all remaining knobs are catalogued in [Hydra Configuration Reference](10-hydra-configuration-reference), and how these losses flow through checkpointing is covered in [Checkpointing and Resume Workflow](11-checkpointing-and-resume-workflow).

Sources: [ember_nograph.yaml](configs/pretrain/ember_nograph.yaml#L1-L26), [ember_base.yaml](configs/pretrain/ember_base.yaml#L8-L9), [model.py](ember/model.py#L190-L199)

## Where This Fits in the System

The InfoNCE objective is one of two gradients shaping EMBER's contextual embeddings during pretraining; the reconstruction objective and its masking mechanics are detailed in [Masked Expression Reconstruction Objective](7-masked-expression-reconstruction-objective), and the surrounding optimizer, scheduling, and logging machinery is unpacked in [Training Loop and Trainer Design](9-training-loop-and-trainer-design). For the higher-level role of this loss within the model, start from [Architecture Overview](5-architecture-overview); to see how the learned pairwise geometry is probed downstream, continue to [Gene-Pair MLP Probes](13-gene-pair-mlp-probes).
