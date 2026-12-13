

The masked expression reconstruction objective is the primary self-supervised signal that trains EMBER's transformer. Unlike BERT-style masked language modeling over discretized tokens, EMBER treats gene expression as a **continuous regression target**: a random half of each cell's 1280-gene context has its expression value erased behind a learned mask token, and the model must recover the original CP10K + log1p-transformed value with an MSE loss restricted to exactly those positions. This page dissects the complete mechanism — what gets masked, how mask positions are sampled, how the loss is computed, and how the objective composes with the auxiliary PPI graph loss. Context construction and the graph objective each have dedicated pages: [Gene Tokenization and Context Construction](6-gene-tokenization-and-context-construction) and [InfoNCE Link Prediction on PPI Graph](8-infonce-link-prediction-on-ppi-graph).

Sources: [model.py](ember/model.py#L1-L6), [ember_base.yaml](configs/pretrain/ember_base.yaml#L1-L5)

## The Objective at a Glance

The full pipeline spans two modules: `ember/data.py` builds the context and decides *where* to mask, while `ember/model.py` decides *how* masking affects the network input and computes the loss. The diagram below traces one cell from raw counts to the reconstruction loss term:

```mermaid
flowchart TD
    A["Cell .X — raw counts"] --> B["transform_expr<br/>CP10K normalize + log1p"]
    B --> C["tokenize<br/>1024 nonzero + 256 zero genes<br/>→ context of 1280 positions"]
    C --> D["Mask sampling<br/>n_mask = max(1, int(1280 × 0.5)) = 640<br/>uniform, without replacement"]
    D --> E{"Token composition<br/>per position"}
    E -->|"unmasked (640)"| F["gene_emb + expr_enc(value)"]
    E -->|"masked (640)"| G["gene_emb + mask_token"]
    F --> H["6 × TransformerBlock<br/>+ final LayerNorm"]
    G --> H
    H --> I["ExpressionDecoder<br/>(B, N, D) → (B, N) scalars"]
    I --> J["MSE — masked positions only<br/>targets = original log1p values"]
    J --> K["total loss = recon + 3.0 × graph"]
```

The base recipe masks exactly **50% of the context** — a deliberately aggressive ratio compared to the ~15% of BERT — and the loss only ever backpropagates through the masked subset. The final LayerNorm output at every position (`embeddings`, shape `(B, N, embed_dim)`) is what downstream extraction consumes as the *contextual gene embedding*, so the same forward pass that supervises reconstruction also produces the pretrained representation.

Sources: [model.py](ember/model.py#L201-L259), [data.py](ember/data.py#L149-L200), [ember_base.yaml](configs/pretrain/ember_base.yaml#L10-L19)

## Token Composition: What the Transformer Actually Sees

Each context position becomes a token by summing two embeddings: a per-gene identity embedding from `nn.Embedding(num_genes, embed_dim)` and a value embedding produced by `ExpressionEncoder`, a two-layer MLP that lifts the scalar expression value (`1 → embed_dim/2 → embed_dim`, GELU activation) into embedding space. The masking operation is surgical — only the *value* half is erased:

```python
expr_emb = self.expression_encoder(expression)      # full tensor encoded first
expr_emb_masked = expr_emb.clone()
if mask_positions.numel() > 0:
    for i in range(B):
        expr_emb_masked[i, mask_positions[i]] = self.mask_token   # learned parameter
x = gene_emb + expr_emb_masked
```

Three properties follow directly from this construction. First, the **gene identity is never masked**: the transformer always knows *which* gene sits at each position, so the task is "predict the expression *level* of a known gene given its neighborhood," not "guess the missing gene." Second, the `mask_token` is a single learned `nn.Parameter` of shape `(embed_dim,)` — one vector shared by all masked positions, initialized from `torch.randn`. Third, there is **no target leakage**: the encoder does see the full expression tensor, but the masked rows are overwritten *before* the addition with `gene_emb`, so the true values never reach any attention layer. On the decode side, `ExpressionDecoder` mirrors the encoder (`embed_dim → embed_dim/2 → 1`) and emits one scalar per position — predictions exist at all `N` positions, but only the masked ones are ever scored.

Sources: [model.py](ember/model.py#L87-L110), [model.py](ember/model.py#L117-L129), [model.py](ember/model.py#L179-L188), [model.py](ember/model.py#L221-L234)

> [!TIP]
> Because masking replaces only the expression half of the token, the model is architecturally prevented from learning a shortcut where unmasked context positions "copy" their own values — every position must integrate neighbor information, which is precisely the inductive bias you want for contextual embeddings.

The interaction between the trainer, dataset, and the model's internal components proceeds as follows on every training step:

```mermaid
sequenceDiagram
    participant T as PretrainTrainer
    participant M as EmberModel.forward
    participant EE as ExpressionEncoder
    participant MT as mask_token
    participant D as ExpressionDecoder
    participant L as _compute_recon_loss
    T->>M: gene_ids, expression, mask_positions, edge_index
    M->>EE: expression (B, N) — full tensor
    EE-->>M: expr_emb (B, N, D)
    M->>MT: clone + overwrite masked rows
    MT-->>M: expr_emb_masked
    M->>M: gene_emb + expr_emb_masked → 6 blocks → LayerNorm
    M->>D: normalized embeddings
    D-->>M: predictions (B, N)
    M->>L: predictions, targets, mask_positions
    L-->>M: MSE on masked subset
    M-->>T: {loss, reconstruction_loss, predictions, embeddings}
```

Sources: [trainer.py](ember/trainer.py#L199-L204), [model.py](ember/model.py#L201-L259)

## Mask Position Sampling in the Data Pipeline

Mask selection happens inside `SCDataset.__getitem__`, entirely upstream of the model. For every cell, the dataset draws `n_mask = max(1, int(n_genes * mask_ratio))` positions uniformly **without replacement** across all `context_length` positions — the draw makes no distinction between the 1024 nonzero-expression slots and the 256 zero-expression slots, so roughly 20% of masked targets are exact zeros. With the base config (`mask_ratio: 0.5`, `context_length: 1280`) this yields 640 masked positions per cell, and because every cell masks the same count, `mask_positions` stacks cleanly into a `(B, num_masked)` tensor in `collate_fn` — no padding or ragged batches.

Sources: [data.py](ember/data.py#L197-L207), [data.py](ember/data.py#L210-L217), [ember_base.yaml](configs/pretrain/ember_base.yaml#L10-L19)

One subtlety in the sampling code has a reproducibility payoff: `max(1, ...)` guarantees at least one position is *drawn* even when `mask_ratio=0.0`, and the in-code comment explains why — "so the sampler state is identical across settings." The `SCDataset` consumes a seeded `np.random.RandomState` for context gene selection, and if mask draws consumed zero RNG values at ratio 0, the context samples themselves would diverge between training and extraction runs. The extraction script then discards the forced draw by passing an empty tensor — `mask_positions=torch.zeros((B, 0), dtype=torch.long)` — to the model, which triggers the `mask_positions.numel() > 0` guard and leaves every token's value embedding intact. The result: extraction runs through the identical masking-aware architecture with zero positions masked, so a checkpoint sees exactly the context statistics it was trained on, minus the corruption.

Sources: [data.py](ember/data.py#L1-L16), [extract_embeddings.py](extract_embeddings.py#L86-L96)

> [!TIP]
> The model's mask handling is count-based, not boolean — the `(B, num_masked)` index tensor means masked positions are communicated as explicit indices rather than a `(B, N)` mask matrix. If you adapt the pipeline for variable mask ratios per cell, remember `collate_fn` stacks `mask_positions` unconditionally and will fail on ragged counts.

## The Reconstruction Loss: MSE on Masked Positions

The loss is a static method `_compute_recon_loss` that restricts MSE to the masked subset using advanced indexing: a `(B, num_masked)` batch-index tensor is expanded to pair every cell with its mask positions, both `predictions` and `targets` are gathered at those coordinates, and `F.mse_loss` reduces over the flattened gathered set. The targets are the **original** CP10K + log1p-normalized expression values that were passed into the model — not model outputs, not denormalized counts — so the loss operates entirely in log-space. When no positions are masked (the extraction path), the method short-circuits and returns a zero tensor on the correct device, keeping the total loss well-defined.

```python
batch_idx = torch.arange(B).unsqueeze(1).expand(-1, num_masked)
pred_masked = predictions[batch_idx, mask_positions]
target_masked = targets[batch_idx, mask_positions]
return F.mse_loss(pred_masked, target_masked)
```

Sources: [model.py](ember/model.py#L261-L271)

Because the mask draw spans both nonzero and zero-expression slots, the target distribution is a mixture of continuous positive values and a spike at exactly 0.0 (log1p of zero counts). The MSE objective therefore pulls the decoder toward two regimes simultaneously: precise magnitude estimation for expressed genes and exact zero suppression for the reserved zero-gene slots — the model cannot "cheat" by predicting a global mean, since half the context is hidden every step.

Sources: [data.py](ember/data.py#L197-L207), [model.py](ember/model.py#L261-L271)

## Loss Composition and Training Integration

The reconstruction term never trains alone in the base recipe. `EmberModel.forward` returns `total_loss = recon_loss + graph_loss_weight * graph_loss`, with `graph_loss_weight` defaulting to **3.0** — the PPI-based InfoNCE term is weighted three times heavier than reconstruction. When `use_graph_loss=True` but a cell contributes no in-context PPI edges, the graph term is simply skipped for that cell; when `edge_index` is absent entirely, `total_loss` reduces to the pure reconstruction MSE. The graph objective's internals are out of scope here and are covered in [InfoNCE Link Prediction on PPI Graph](8-infonce-link-prediction-on-ppi-graph).

Sources: [model.py](ember/model.py#L235-L249), [ember_base.yaml](configs/pretrain/ember_base.yaml#L29-L43)

The trainer keeps the two signals separately observable throughout: `log_train.csv` records `recon_loss` and `graph_loss` as distinct columns alongside total loss and learning rate, W&B receives `train/recon_loss` as its own metric, and validation reports `val_recon_loss` independently — so you can diagnose reconstruction degradation even when the heavily-weighted graph term dominates the total. For isolating the reconstruction signal experimentally, the repository ships a dedicated ablation config, `ember_nograph.yaml`, which inherits everything from `ember_base` but sets `use_graph_loss: false` (removing the graph projection head and the edge-list requirement) and trains a longer 250-epoch schedule with early stopping effectively disabled — a pure masked-expression run under otherwise identical model, data, and optimization settings.

Sources: [trainer.py](ember/trainer.py#L218-L237), [trainer.py](ember/trainer.py#L245-L274), [ember_nograph.yaml](configs/pretrain/ember_nograph.yaml#L1-L14)

## Configuration Reference

Every knob that shapes the reconstruction objective lives in the `data` and `model` sections of the pretrain config. All values below are the `ember_base` defaults:

| Parameter | Default | Effect on the objective |
|---|---|---|
| `data.mask_ratio` | `0.5` | Fraction of the 1280 context positions masked per cell (`max(1, ...)` floor) |
| `data.context_length` | `1280` | Context size; masked count = `int(context_length × mask_ratio)` |
| `data.zero_genes` | `256` | Reserved zero-expression slots — a masked slot here has target exactly `0.0` |
| `data.log1p` | `true` | CP10K + log1p normalization — defines the loss's target space |
| `data.prioritize_high_expr` | `false` | `false`: nonzero genes sampled uniformly; `true`: top-expressed genes fill the context |
| `model.encoder_dropout` | `0.0` | Dropout inside `ExpressionEncoder` (value pathway only) |
| `model.decoder_dropout` | `0.0` | Dropout inside `ExpressionDecoder` (reconstruction head) |
| `model.use_graph_loss` | `true` | Whether reconstruction is composed with the PPI InfoNCE term |
| `model.graph_loss_weight` | `3.0` | Multiplier on the graph term in the total loss |

Sources: [ember_base.yaml](configs/pretrain/ember_base.yaml#L10-L43), [data.py](ember/data.py#L220-L252)

## Design Rationale: Continuous Regression vs. Discrete Binning

EMBER's choice of value-erasure with MSE is one of two dominant patterns for masked single-cell modeling. The alternative — following the BERT/scGPT lineage — discretizes expression into bins and trains a classifier over them. The trade-offs are structural, not incidental:

| Aspect | EMBER: value masking + MSE | Discrete-bin MLM (scGPT-style) |
|---|---|---|
| Prediction type | Continuous scalar regression | Classification over value bins |
| Loss function | MSE on masked positions | Cross-entropy over bin classes |
| What is hidden | Expression embedding only; gene ID always visible | Full input token (typically incl. gene identity) |
| Target space | CP10K + log1p, continuous | Quantized bins, cluster IDs |
| Gradient signal | Dense, magnitude-sensitive | Coarse, bin-quantized |
| Zero-expression handling | Exact-zero targets in the same loss | Usually a dedicated bin |
| Head cost | 2-layer MLP scalar decoder | Classifier head over bins |

The regression formulation preserves full magnitude information — the decoder is penalized proportionally to how far off its estimate is, not merely for landing in the wrong bin — at the cost of sensitivity to outliers in heavily-expressed genes, since MSE squares large errors. Masking the value but not the gene identity trades task difficulty toward *value estimation given identity*, which aligns well with downstream use: evaluation probes consume per-gene contextual embeddings where knowing the gene is a given and the *context* is the signal. A full empirical comparison of EMBER against scGPT and Geneformer lives in [Comparison with scGPT and Geneformer](18-comparison-with-scgpt-and-geneformer).

Sources: [model.py](ember/model.py#L117-L129), [model.py](ember/model.py#L87-L110)

## Summary and Reading Path

The masked expression reconstruction objective reduces to a compact contract: the dataset samples 640 of 1280 context positions uniformly, the model replaces those positions' expression embeddings with a shared learned mask vector while keeping gene identities visible, a weight-tied two-layer MLP decoder regresses the log1p expression at exactly those positions under MSE, and the term enters the total loss alongside a triple-weighted PPI InfoNCE objective. Every design element — the count-based mask interface, the `max(1, ...)` RNG-preserving draw, the zero-valued short-circuit loss — exists to keep training and extraction statistically identical for the checkpoint.

To continue through the model internals in order, read [InfoNCE Link Prediction on PPI Graph](8-infonce-link-prediction-on-ppi-graph) next for the other half of the total loss, then [Training Loop and Trainer Design](9-training-loop-and-trainer-design) for how the composed loss drives optimization, [Hydra Configuration Reference](10-hydra-configuration-reference) for every knob in context, and [Checkpointing and Resume Workflow](11-checkpointing-and-resume-workflow) to see how the RNG-state preservation mentioned above is extended to full-resume reproducibility.
