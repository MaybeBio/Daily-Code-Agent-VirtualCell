

`nanomirrors` ships a complete, self-contained reimplementation of the scGPT foundation-model transformer in pure PyTorch — no dependency on the original `scgpt` package. The entire implementation lives in four files under `src/nanomirrors/models/scgpt/`: a dataclass configuration, a tokenizer/input-encoder module, the transformer model itself, and a task-specific trainer. This page dissects that implementation for advanced developers: the transformer anatomy, the two distinct input-encoding regimes that feed it, the affine expression decoder for perturbation tasks, and the training loop that fine-tunes everything. Mechanics of the registry and facade layer are covered in [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution); data-pairing conventions live in [Control-Cell Pairing Strategies](17-control-cell-pairing-strategies).

Sources: [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L1-L10), [__init__.py](src/nanomirrors/models/scgpt/__init__.py#L1-L11)

## Module Layout and Design Philosophy

The scGPT package follows the same four-file convention as its siblings (`geneformer/`, `state/`): `configuration_scgpt.py` defines a plain dataclass of hyperparameters, `input_encoding_scgpt.py` converts AnnData-style matrices into model-ready tensors, `modeling_scgpt.py` contains the transformer and task heads (~321 lines total), and `training_scgpt.py` provides the fine-tuning loop. The package's `__init__.py` exports five public symbols — two configs, two models, one trainer — which is the exact surface the `AutoModel` / `AutoTrainer` facades resolve against. "From scratch" here has a concrete meaning: a single-file transformer built only from `torch.nn` primitives, numerically faithful to published scGPT checkpoints, with weights fetched from the Hugging Face Hub rather than bundled in the repository.

```
src/nanomirrors/models/scgpt/
├── __init__.py                  # public exports
├── configuration_scgpt.py       # scGPTConfig dataclass
├── input_encoding_scgpt.py      # tokenizer + 2 input encoders
├── modeling_scgpt.py            # attention, blocks, encoders, task heads
└── training_scgpt.py            # PRP trainer
```

Sources: [__init__.py](src/nanomirrors/models/scgpt/__init__.py#L1-L11), [modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L1-L22), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L1-L10)

## Model Configuration

`scGPTConfig` is a dataclass whose defaults encode the published `scGPT_human` checkpoint geometry. Two deliberate divergences from a vanilla GPT are worth flagging: the MLP hidden width equals the embedding width (`n_hidden: 512`, not the conventional `4 × n_embd`), and the default normalization placement is **post-norm** (`pre_norm: False`). The vocabulary counts 60,697 entries — 60,694 human genes plus three special tokens (`<cls>`, `<pad>`, `<eoc>`) — with the pad token occupying ID 60694 and serving as the embedding's `padding_idx`.

| Parameter | Default | Role |
|---|---|---|
| `vocab_size` | 60697 | 60694 genes + `<cls>`, `<pad>`, `<eoc>` |
| `n_positions` / `max_length` | 1200 | Maximum token sequence length |
| `n_embd` | 512 | Model dimension |
| `n_hidden` | 512 | MLP width — intentionally **not** `4 × n_embd` |
| `n_layer` / `n_head` | 12 / 8 | Depth / heads (head_dim = 64) |
| `dropout` | 0.2 | Applied in attention, MLP, and value encoder |
| `pre_norm` | `False` | Post-norm transformer blocks by default |
| `attention_imp` | `"flash"` | `"flash"`, `"regular"`, or `"linear"` |
| `activation_fn` | `"relu"` | GPT-style blocks default to ReLU |
| `pad_token_id` / `pad_value` | 60694 / -2.0 | Token ID and numeric fill for padding |
| `input_embd` | `"continuous"` | Only supported value expression encoding |
| `input_continuous_max_value` | 512.0 | Clamp ceiling for raw expression values |

Sources: [configuration_scgpt.py](src/nanomirrors/models/scgpt/configuration_scgpt.py#L9-L31)

## Transformer Stack Anatomy

The model is a composition of five module classes: two token/value encoders, a perturbation embedding, an attention module, a block, and the top-level `scGPTModel`. The relationship structure is flat and readable — every component takes the shared `scGPTConfig` at construction time.

```mermaid
classDiagram
    class scGPTConfig {
        vocab_size = 60697
        n_embd = 512
        n_layer = 12
        pre_norm = False
    }
    class scGPTModel {
        encoder: scGPTGeneEncoder
        value_encoder: scGPTContinuousValueEncoder
        pert_encoder: Embedding(3)
        transformer_encoder: 12 x scGPTBlock
        +forward() h
        +encode_cell() CLS vector
        +encode_gene() full sequence
    }
    class scGPTBlock {
        self_attn: scGPTAttnention
        norm1, norm2
        MLP(512 to 512 to 512)
    }
    class scGPTAttnention {
        in_proj: fused QKV Linear
        out_proj: Linear
        +flash or regular path
    }
    scGPTConfig --> scGPTModel : shapes every module
    scGPTModel *-- scGPTGeneEncoder
    scGPTModel *-- scGPTContinuousValueEncoder
    scGPTModel *-- "12" scGPTBlock
    scGPTBlock *-- scGPTAttnention
```

Sources: [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L146-L158)

### Attention: Fused QKV with a Flash Path

`scGPTAttnention` (the class name's missing "t" is a genuine quirk of the codebase — grep accordingly) implements multi-head self-attention with a single fused `in_proj` producing Q, K, V in one matrix multiply. It is strictly non-causal (`is_causal=False`), reflecting the set-like nature of a gene panel. The module selects between two execution paths at construction: if `config.attention_imp == "flash"` and PyTorch ≥ 2.0 exposes `scaled_dot_product_attention`, padding masks are inverted into a boolean `attn_mask` and the fused kernel handles everything, including attention dropout; otherwise it falls back to a manual path that materializes the `T × T` score matrix, adds a `-inf` bias at padded key positions, applies softmax and explicit dropout.

| Property | Flash path | Regular path |
|---|---|---|
| Kernel | `F.scaled_dot_product_attention` | Explicit `q @ kᵀ / √d` |
| Padding mask | Inverted boolean `attn_mask` | Additive `-inf` bias tensor `(B, 1, 1, T)` |
| Attention dropout | Passed to kernel, gated by `self.training` | Explicit `nn.Dropout` on weights |
| Memory | Fused, never materializes scores | `O(B · heads · T²)` score tensor |
| Fallback condition | PyTorch < 2.0 prints a warning and reverts | `"linear"` requested but unimplemented → warns, uses regular |

Sources: [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L25-L33), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L45-L62)

### Block: Configurable Norm Placement

`scGPTBlock` branches on `norm_first` to implement either post-norm (`x = norm1(x + attn(x))`, the default and the original scGPT checkpoint's layout) or pre-norm (`x = x + attn(norm1(x))`). The MLP is a two-linear sandwich — `n_embd → n_hidden → n_embd` with ReLU (or GELU if `activation_fn` says so) — with dropout applied both inside the MLP and on its output. This is where the `n_hidden = n_embd` quirk matters: parameter-wise each block is far leaner than a standard GPT block of the same dimension.

Sources: [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L70-L102), [configuration_scgpt.py](src/nanomirrors/models/scgpt/configuration_scgpt.py#L13-L14)

### The Three Encoders

Three parallel encoders project each token's three facets — its identity, its expression level, and its perturbation flag — into the same 512-dimensional space for summation.

| Encoder | Input | Architecture | Output |
|---|---|---|---|
| `scGPTGeneEncoder` | Gene token IDs `[B, T]` | `nn.Embedding(60697, 512, padding_idx=60694)` + LayerNorm | `[B, T, 512]` |
| `scGPTContinuousValueEncoder` | Expression values `[B, T]` | Clamp at 512 → `Linear(1→512)` → ReLU → `Linear(512→512)` → LayerNorm → Dropout | `[B, T, 512]` |
| `pert_encoder` | Perturbation flags `[B, T]` | `nn.Embedding(3, 512, padding_idx=0)` — ID 0 means unperturbed | `[B, T, 512]` |

The value encoder's clamp at `input_continuous_max_value = 512.0` bounds the dynamic range of binned expression values before they enter the MLP. The config retains `"categorical"` and `"scaling"` input modes as declared options, but the forward path raises `NotImplementedError` for anything other than `"continuous"` — the code comments note all published scGPT checkpoints use the continuous path.

Sources: [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L105-L143), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L174-L184), [configuration_scgpt.py](src/nanomirrors/models/scgpt/configuration_scgpt.py#L26-L28)

## Forward Pass and Readout Heads

The forward pass is a three-way embedding summation followed by the transformer stack. Gene embeddings, value embeddings, and (optionally) perturbation embeddings are added element-wise — not concatenated — then processed by 12 blocks. Two readout methods interpret the resulting sequence: `encode_cell` extracts position 0 (the `<cls>` token slot) for cell-level embeddings, while `encode_gene` returns the full `[B, T, D]` sequence for per-gene analysis or downstream decoders.

```mermaid
flowchart TD
    GT["gene_tokens [B,T]"] --> GE["scGPTGeneEncoder<br/>Embedding + LayerNorm"]
    EX["exprs [B,T]"] --> VE["scGPTContinuousValueEncoder<br/>clamp 512 → MLP → LayerNorm"]
    PL["pert_labels [B,T] (optional)"] --> PE["pert_encoder<br/>Embedding(3)"]
    GE --> SUM(("+"))
    VE --> SUM
    PE --> SUM
    SUM --> TB["12 × scGPTBlock<br/>post-norm · flash attention"]
    TB --> H["h [B,T,512]"]
    H --> CELL["encode_cell → h[:, 0, :]"]
    H --> GENE["encode_gene → h (full)"]
    H --> DEC["AffineExprDecoder<br/>coeff · exprs + bias"]
```

Sources: [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L166-L209)

## Loading Published Checkpoints

`scGPTModel.from_pretrained` instantiates the default config, then downloads `model.safetensors` from the Hugging Face repository `paradoxdan/nano-scGPT` via `hf_hub_download` and loads it with `strict=False`. The non-strict load is a deliberate design choice: the state dict contains exactly the base transformer's parameters, and any wrapper constructed around it (like the perturbation model below) can add fresh sub-modules without key collisions. Caching, revision pinning, and the general hub-loading machinery are described in [Checkpoint Loading from Hugging Face Hub](9-checkpoint-loading-from-hugging-face-hub).

Sources: [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L211-L222)

## Input Encoding: Two Regimes, One Model

A subtle but critical architectural fact: the same transformer is fed by **two different preprocessing pipelines**, selected by task. Confusing them silently degrades checkpoint fidelity.

> [!TIP]
> The embedding path and the perturbation path are *not* interchangeable preprocessing. The embedding path reproduces scGPT's pretraining-style tokenization (zero-gene filtering, `<cls>` prepend, 51-bin quantile binning, dynamic per-batch length); the perturbation path feeds the full fixed gene panel raw, un-binned, with no `<cls>` token. Using the wrong encoder for a task changes the input distribution the published weights were trained on.

### The Embedding-Path Tokenizer

`scGPTTokenizer` performs scGPT's canonical tokenization per cell. First, `encode` aligns the input gene panel against the model vocabulary, discarding genes absent from the 60,697-entry vocab and raising an error if nothing survives. Then it computes a dynamic sequence length `T = min(max_expressed + 1, 1200)` for the whole batch — one plus the maximum number of positive-expression genes across the batch. Each cell's `_encode` then: (1) drops zero-expression genes, (2) prepends `<cls>` with the sentinel value `-2.0`, (3) rewrites expression values into 51 quantile bins (the `<cls>` token is exempt via `keep_first_n_tokens=1`), and (4) pads or subsamples to `T` — with random sampling of excess genes when `sampling=True`, truncation otherwise. Binning is stochastic at bin edges by default: `_digitize` randomly assigns boundary values between their left and right bins, an implicit data augmentation inherited from the original scGPT.

```mermaid
flowchart LR
    A["exprs [B,G]"] --> B["vocab alignment<br/>drop unknown genes"]
    B --> C["batch T = min(max_expressed + 1, 1200)"]
    C --> D["per cell: drop zero-expression genes"]
    D --> E["prepend <cls> value -2.0"]
    E --> F["51-bin quantile binning<br/>stochastic at edges"]
    F --> G["pad to T with <pad> / -2.0<br/>or random-sample subsample"]
```

Sources: [input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L7-L18), [input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L46-L87), [input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L89-L144)

### The Perturbation-Path Encoder

`scGPTInputEncoderForPerturbation` serves the fine-tuning and prediction tasks and makes opposite choices: the gene panel is fixed for every cell (OOV genes map to `<pad>`'s token ID but stay attended, since the padding mask is all-False), expression values pass through raw with no binning and no `<cls>` prepend, and a `pert_labels` tensor is constructed via `np.isin` — a 1 at every panel position matching the perturbed gene(s) parsed from strings like `"GENE1+GENE2"`. Because panels can exceed `max_length = 1200`, it implements two truncation strategies.

| Strategy | Mechanism | Consequence |
|---|---|---|
| `keep_per_cell=True` (nanomirrors default) | Always retain the cell's perturbed genes; sample the remainder from its non-perturbed genes | Perturbed genes are never dropped — the pair's label stays truthful |
| `keep_per_cell=False` (original scGPT behavior) | Uniform random gene subsample of size T | Perturbed genes are dropped with probability `(n_genes − T)/n_genes`, silently flagging genuinely perturbed pairs as unperturbed |

The source explicitly documents this divergence in a `![NOTE]` comment, framing the nanomirrors strategy as a correctness fix. At validation and test time truncation is disabled entirely (`truncate_to_max_length=False`), so evaluation always sees the full panel.

Sources: [input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L193-L236), [input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L250-L284)

### Side-by-Side Summary

| Dimension | Embedding path (`scGPTInputEncoder`) | Perturbation path (`scGPTInputEncoderForPerturbation`) |
|---|---|---|
| Gene set per cell | Dynamic — only positive-expression genes | Fixed full panel for every cell |
| `<cls>` token | Prepended at position 0 | Absent |
| Value transformation | 51-bin quantile binning (stochastic edges) | Raw, clamped only inside the value encoder |
| Sequence length | Per-batch, min(batch max, 1200) | Fixed panel width, optional training-time truncation |
| Extra tensors | — | `pert_labels` `[B, G]`, `targets` |
| Padding mask | True at padded tail positions | All-False (every position attended) |
| Primary consumer | Cell embedding workflow | PRP fine-tuning and prediction |

Sources: [input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L163-L190), [input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L238-L296)

## Perturbation Task Model and the Affine Decoder

`scGPTForPerturbationResponsePrediction` composes the base transformer with `AffineExprDecoder`, the task head specialized for perturbation response prediction (PRP). Its forward pass runs the transformer with `pert_labels`, then feeds the hidden states *and the control expression values* into the decoder. The decoder's prediction rule is intentionally simple: two parallel three-layer MLP towers (LeakyReLU activations) regress a per-token coefficient and bias, and the prediction is an affine transform of the input expression — `pred = coeff · exprs + bias`. Anchoring predictions to the observed control expression makes the task a relative-response prediction rather than absolute expression regression, which matches how the scGPT perturbation tutorial frames the problem. The head family is compared in depth in [Perturbation Prediction Heads and Decoders](13-perturbation-prediction-heads-and-decoders).

For zero-shot-style inference, `predict()` implements a Monte-Carlo average: it samples `n_samples = 64` control cells with replacement, tiles the gene IDs and per-gene perturbation flags accordingly, runs a `no_grad` forward, and returns the mean prediction `[G]` across samples. Genes absent from the vocabulary map to the `<pad>` token ID but remain fully attended (the mask is all-False), and the method asserts the requested perturbation string matches at least one gene in the panel.

Sources: [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L224-L274), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L291-L321)

> [!TIP]
> `scGPTForPerturbationResponsePrediction.from_pretrained` loads the base transformer's published weights but initializes the decoder **randomly** — the printed log reports both parameter counts explicitly. Fine-tuning is therefore mandatory before `predict()` produces meaningful responses; the affine decoder has no pretrained counterpart in the downloaded checkpoint. Relatedly, the underlying `load_state_dict(..., strict=False)` will not error on key mismatches, so corrupted or partial checkpoints can load silently.

Sources: [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L276-L287), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L218-L220)

## Training for Perturbation Response

`scGPTTrainerForPerturbationResponsePrediction` fine-tunes the composed model with MSE loss computed **only on valid (non-padding) positions** — a detail that matters because the embedding path can produce padded tails, though the PRP path's all-False mask makes the filter a no-op there. Mixed precision is automatic and device-aware: bfloat16 on CPU or bf16-capable CUDA, float16 elsewhere, with a `GradScaler` instantiated only for the fp16-on-CUDA case (bf16 needs no loss scaling). Learning rate decays by `scheduler_gamma = 0.9` per epoch via `StepLR` with `step_size = len(train_loader)`.

The loop trains until `max_steps = 10000` or early stopping, validating every `val_every = 50` steps and keeping the checkpoint that maximizes the `expression.pearson_delta_all_genes` metric; `early_stopping_patience = 20` consecutive non-improving validations terminate training. Checkpoints bundle model and optimizer state, the global step, and both config dataclasses as dicts, with a warning emitted on config mismatch at load time. The trainer's internal wiring — two separate input encoders (train-time truncation on, eval-time off) constructed from the training panel, `PairedPerturbationDataset` loaders with and without ctrl–ctrl pairs — mirrors the loop-design principles detailed in [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping), while the metric it selects on is unpacked in [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis).

| Trainer parameter | Default | Effect |
|---|---|---|
| `lr` | 1e-4 | Adam learning rate |
| `max_steps` | 10000 | Hard step budget |
| `batch_size` | 64 | DataLoader batch size |
| `amp` | `True` | Autocast with bf16 preference |
| `scheduler_gamma` | 0.9 | Per-epoch LR multiplier |
| `val_every` / `log_every` | 50 / 20 | Validation and logging cadence |
| `early_stopping_patience` | 20 | Non-improving validations before stop |
| `gradient_clip_norm` | 1.0 | Applied after explicit `unscale_` |

Sources: [training_scgpt.py](src/nanomirrors/models/scgpt/training_scgpt.py#L19-L29), [training_scgpt.py](src/nanomirrors/models/scgpt/training_scgpt.py#L44-L74), [training_scgpt.py](src/nanomirrors/models/scgpt/training_scgpt.py#L100-L144), [training_scgpt.py](src/nanomirrors/models/scgpt/training_scgpt.py#L222-L294), [training_scgpt.py](src/nanomirrors/models/scgpt/training_scgpt.py#L365-L387)

## Positioning and Next Steps

This implementation demonstrates the repository's central thesis — that published single-cell foundation models can be reproduced from scratch in a few hundred readable lines while remaining numerically compatible with the original checkpoints. The same pattern repeats across the model zoo: [Geneformer Rank-Value Tokenization](11-geneformer-rank-value-tokenization) shows the analogous rank-value preprocessing regime, and [State Bidirectional Set Transformer](12-state-bidirectional-set-transformer) covers the bidirectional variant. To verify this implementation against the reference rather than take parity on faith, continue to [Numerical Equivalence Verification Methodology](20-numerical-equivalence-verification-methodology); to add your own model following this four-file blueprint, see [Extending with New Models](21-extending-with-new-models).
