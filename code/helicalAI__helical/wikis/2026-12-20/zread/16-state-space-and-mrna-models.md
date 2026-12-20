

This page dissects the two state-space-model (SSM)-driven mRNA encoders shipped in Helical: **Helix-mRNA**, a custom hybrid architecture that interleaves Mamba2 blocks with grouped-query attention (GQA) layers, and **Mamba2-mRNA**, a wrapper around the stock HuggingFace `Mamba2Model`. Both models share the `HelicalRNAModel` contract — raw RNA sequences in, embeddings out — but diverge sharply in architecture, embedding granularity, and runtime behavior. This page explains those divergences at implementation depth; for breadth-first model selection see the [Model Catalog and Selection Guide](4-model-catalog-and-selection-guide), and for the DNA-side SSM siblings see [DNA Sequence Models](15-dna-sequence-models).

Sources: [model.py](/helical/models/helix_mrna/model.py#L21-L55), [model.py](/helical/models/mamba2_mrna/model.py#L18-L48)

## Why State-Space Models for mRNA

mRNA transcripts are long — commonly thousands of nucleotides — which makes quadratic-cost self-attention expensive at inference. Selective state-space models (Mamba2 family) replace attention with a discretized linear recurrence, scaling linearly in sequence length while retaining an input-dependent "selectivity" mechanism. Helical exploits this with generous default context windows: `max_length=12288` for Helix-mRNA and `max_length=8192` for Mamba2-mRNA, both truncating any longer input at tokenization time.

Sources: [helix_mrna_config.py](/helical/models/helix_mrna/helix_mrna_config.py#L16-L17), [mamba2_mrna_config.py](/helical/models/mamba2_mrna/mamba2_mrna_config.py#L16-L17)

The concept map below shows how both models route data through the same interface contract into very different backbones. Every stage shown is exercised by the concrete code paths linked in subsequent sections:

```mermaid
flowchart TB
    A["Raw mRNA sequences<br/>list[str] or DataFrame('Sequence')"] --> B["Validation<br/>get_valid_rna_sequence"]
    B --> C["CharTokenizer<br/>character-level, T→U folding"]
    C --> D["HF Dataset<br/>input_ids + special_tokens_mask"]
    D --> E["DataLoader<br/>attention_mask = 1 − special_tokens_mask"]
    E --> F["HelixmRNA path:<br/>Hybrid Mamba2 + GQA backbone"]
    E --> G["Mamba2mRNA path:<br/>stock transformers Mamba2Model"]
    F --> H["Token-level embeddings<br/>(batch, seq_len, hidden)"]
    G --> I["Pooled sequence embeddings<br/>(batch, hidden)"]
```

Sources: [model.py](/helical/models/helix_mrna/model.py#L92-L120), [model.py](/helical/models/mamba2_mrna/model.py#L73-L101)

## Shared Contract: The HelicalRNAModel Pipeline

Both classes inherit from `HelicalRNAModel` and expose the same two-phase API. `process_data` first routes sequences through `get_valid_rna_sequence` (which normalizes `list[str]` or a DataFrame with a `'Sequence'` column), then applies the model's character tokenizer with truncation and padding, returning a HuggingFace `Dataset` of `input_ids` and `special_tokens_mask`. `get_embeddings` then batches that dataset through a `DataLoader` with a custom `_collate_fn`, runs a `torch.no_grad()` loop on the configured device, and concatenates per-batch hidden states into a single `np.ndarray`.

Sources: [model.py](/helical/models/helix_mrna/model.py#L92-L190), [model.py](/helical/models/mamba2_mrna/model.py#L73-L182)

One detail unifies both pipelines and is easy to miss: **neither model ever builds an attention mask directly**. The tokenizer appends a `[SEP]` token to each sequence, and `[SEP]` and `[PAD]` share token id `1`, so the collate function derives the mask arithmetically as `attention_mask = 1 - special_tokens_mask`. Special tokens and padding are therefore masked out of every forward pass in one step.

> [!TIP]
> The `special_tokens_mask`-derived attention mask is load-bearing: because the tokenizer folds `[SEP]` and `[PAD]` onto the same id, any code that constructs its own attention mask from `input_ids == pad_token_id` alone will silently mask the real end-of-sequence token too. Always reuse the mask produced by `_collate_fn`.

Sources: [helix_mrna_tokenizer.py](/helical/models/helix_mrna/helix_mrna_tokenizer.py#L43-L58), [model.py](/helical/models/helix_mrna/model.py#L164-L168), [helix_mrna_tokenizer.py](/helical/models/helix_mrna/helix_mrna_tokenizer.py#L105-L118), [model.py](/helical/models/mamba2_mrna/model.py#L184-L199)

## Helix-mRNA: A Hybrid Mamba2 and GQA Architecture

Helix-mRNA is not a vanilla Mamba2. Its backbone is a fully custom implementation in `modeling_helix_mrna.py` (Apache-2.0, derived from the HuggingFace Mamba2 port and state-spaces/mamba), orchestrated by the `layers_block_type` configuration string: `"M+M+M+M*+M+M+M+M+M+M+M+M*+M+M+M+M"`. In this grammar, `"M"` denotes a `Mamba2Block`, `"*"` a `HelixmRNAAttentionDecoderLayer`, and `"+"` a standalone `HelixmRNAMLP` — so the 16-layer default layout places two GQA attention islands (at layers 4 and 12) inside a predominantly SSM stack, with SwiGLU-style MLPs injected via the `"+"` slots. The `layers_block_type` property parses this string into a per-layer list at load time.

Sources: [helix_mrna_pretrained_config.py](/helical/models/helix_mrna/helix_mrna_pretrained_config.py#L36-L105), [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L15-L15), [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L1187-L1201), [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L1204-L1275), [helix_mrna_pretrained_config.py](/helical/models/helix_mrna/helix_mrna_pretrained_config.py#L197-L200)

```mermaid
flowchart TB
    E["Token embeddings"] --> B1["Mamba2Block ×3"]
    B1 --> A1["HelixmRNAAttentionDecoderLayer<br/>GQA: 32 query / 8 KV heads"]
    A1 --> B2["Mamba2Block ×8"]
    B2 --> A2["HelixmRNAAttentionDecoderLayer"]
    A2 --> B3["Mamba2Block ×4"]
    B3 --> O["Last hidden states<br/>(batch, seq_len, hidden)"]
```

Sources: [helix_mrna_pretrained_config.py](/helical/models/helix_mrna/helix_mrna_pretrained_config.py#L99-L105)

The Mamba2 blocks follow the canonical pre-norm pattern — RMSNorm, mixer, residual with `residual_in_fp32=True` — while the attention decoder layers are full transformer blocks: input layernorm → GQA self-attention → residual → pre-FF layernorm → MLP → residual, and they are the only layers that can emit attention weights (`output_attentions`).

Sources: [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L1236-L1275), [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L1278-L1360)

### Key architecture parameters

These values are the configuration *defaults*; the published checkpoint overrides them from its stored `HelixmRNAPretrainedConfig` at load time:

| Parameter | Default | Role |
|---|---|---|
| `hidden_size` | 4096 | Embedding / hidden-state dimensionality |
| `num_hidden_layers` | 64 | Total blocks (per `layers_block_type`) |
| `state_size` | 128 | SSM latent dimension |
| `num_heads` / `head_dim` | 128 / 64 | SSM evolution-matrix heads |
| `num_attention_heads` / `num_key_value_heads` | 32 / 8 | GQA ratio of 4:1 in attention layers |
| `expand` | 2 | Mamba2 intermediate expansion factor |
| `n_groups` | 8 | Groups shared by B/C input projections |
| `conv_kernel` | 4 | Causal conv1d kernel inside the mixer |
| `chunk_size` | 256 | SSD chunked-scan chunk length |
| `vocab_size` | 32768 | Config default; tokenizer vocabulary is far smaller |

Sources: [helix_mrna_pretrained_config.py](/helical/models/helix_mrna/helix_mrna_pretrained_config.py#L36-L106), [helix_mrna_pretrained_config.py](/helical/models/helix_mrna/helix_mrna_pretrained_config.py#L108-L143)

### Inside the Mamba2 mixer: chunked SSD

The mixer (`Mamba2Mixer`) implements Mamba2's State-Space Duality (SSD) algorithm. The projection splits hidden states into `x`, `B`, and `C` streams, applies `softplus(dt + dt_bias)` clamped by `time_step_min`, then processes the sequence in chunks of `chunk_size=256`. Within each chunk it builds a lower-triangular decay matrix via `segment_sum` of cumulative `A` values, computes an attention-weights-like contraction `G = C·B`, and produces intra-chunk outputs (`Y_diag`); cross-chunk information flows through per-chunk recurrent states combined with chunk-level decay (`decay_chunk`), yielding the off-diagonal term `Y_off`. The final output is `Y_diag + Y_off` plus a `D` skip-connection residual, passed through a gated norm and the `out_proj` projection.

Sources: [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L1057-L1142), [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L112-L139)

### Hybrid caching and fast paths

Because attention layers and SSM layers need fundamentally different state, Helix defines `HybridMambaAttentionDynamicCache`, which stores `key_cache`/`value_cache` tensors of shape `(batch, num_heads, seq_len, head_dim)` for attention layers and fixed-shape `conv_states` `(batch, d_inner, d_conv)` / `ssm_states` `(batch, d_inner, d_state)` for Mamba layers. At dispatch time, the mixer's `forward` routes to Triton kernels from `mamba_ssm` (`selective_state_update`, `mamba_chunk_scan_combined`) and `causal_conv1d` when all are available and the weights live on CUDA (`is_fast_path_available`); otherwise it falls back to `torch_forward`, which additionally zeroes hidden states at padding positions to work around upstream padding behavior.

Sources: [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L157-L206), [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L47-L66), [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L1145-L1167)

The `HelixmRNAPreTrainedModel` base class declares the full capability set: gradient checkpointing, flash-attention-2, flash-attention, SDPA, and the hybrid cache class, with `_no_split_modules` covering both block types for device-map sharding. At instantiation, `HelixmRNA` delegates the concrete backend choice to `select_attn_backend(device, output_attentions, supports_fa2=True)` — selecting flash-attention-2 on CUDA (forcing a bfloat16 cast, logged as a warning), SDPA otherwise, and coercing to eager attention when `output_attentions=True` is requested in the config, since attention extraction requires materializing the full O(seq²) matrix.

Sources: [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L1363-L1378), [model.py](/helical/models/helix_mrna/model.py#L64-L77), [helix_mrna_config.py](/helical/models/helix_mrna/helix_mrna_config.py#L20-L25)

### Tokenization and the codon-separator convention

Helix-mRNA ships a `CharTokenizer` (adapted from the HyenaDNA tokenizer) over the alphabet `A, C, G, U, N, E, T`, with `T` aliased onto `U` so DNA-style input is silently normalized, and every token upper-cased before encoding. Special tokens occupy ids 0–6 (`[BOS]`=0, `[SEP]`/`[PAD]`=1, `[CLS]`=2, `[MASK]`=3, `[RESERVED]`=5, `[UNK]`=6), and `build_inputs_with_special_tokens` appends a single `[SEP]` to each sequence.

Sources: [helix_mrna_tokenizer.py](/helical/models/helix_mrna/helix_mrna_tokenizer.py#L40-L58), [helix_mrna_tokenizer.py](/helical/models/helix_mrna/helix_mrna_tokenizer.py#L78-L79), [helix_mrna_tokenizer.py](/helical/models/helix_mrna/helix_mrna_tokenizer.py#L110-L118)

The model card note embedded in the class docstring matters in practice: Helix-mRNA was trained with a separator character interleaved between codons, so although standard RNA strings are accepted, pre-spacing each codon with `E` (e.g. `"EACU EACU ..."` → `"EACUEACU..."`) produces measurably better embeddings. The tokenizer treats `E` as a regular vocabulary character, so this requires no API change.

Sources: [model.py](/helical/models/helix_mrna/model.py#L50-L55), [helix_mrna_tokenizer.py](/helical/models/helix_mrna/helix_mrna_tokenizer.py#L40-L40)

## Mamba2-mRNA: The Stock Mamba2 Encoder

`Mamba2mRNA` takes the opposite design approach: it instantiates `transformers.Mamba2Model.from_pretrained("helical-ai/mamba2-mRNA")` directly, with no custom modeling code. Its config surface is deliberately minimal — `batch_size=10`, `device` (strictly `"cpu"` or `"cuda"`), `max_length=8192`, `nproc=1` — and the configuration docstring recommends setting `max_length` to the longest sequence in your dataset because this model pads to `max_length` on every batch.

Sources: [model.py](/helical/models/mamba2_mrna/model.py#L52-L71), [mamba2_mrna_config.py](/helical/models/mamba2_mrna/mamba2_mrna_config.py#L7-L39), [model.py](/helical/models/mamba2_mrna/model.py#L89-L96)

The critical behavioral difference is in `get_embeddings`: whereas Helix-mRNA returns the full `last_hidden_states` tensor (token-level embeddings), Mamba2-mRNA **pools to one embedding per sequence** by indexing the hidden state at the last non-padding position — computed via `argmax` over `input_ids == pad_token_id` with modulo fallback for ONNX compatibility — and emits shape `(batch, hidden_size)`. It also passes `special_tokens_mask` explicitly into the model call (leveraging the upstream padding workaround) and offers no attention-weight extraction, since stock `Mamba2Model` layers have no attention to expose.

Sources: [model.py](/helical/models/mamba2_mrna/model.py#L135-L176), [model.py](/helical/models/mamba2_mrna/model.py#L156-L176)

> [!TIP]
> Plan downstream code around embedding granularity: Helix-mRNA yields `(batch, seq_len, hidden)` token-level arrays while Mamba2-mRNA yields `(batch, hidden)` pooled arrays. Swapping models silently changes the rank of the returned `np.ndarray`, which will break anything expecting per-token embeddings (e.g. positional downstream analyses) or vice versa.

Sources: [model.py](/helical/models/helix_mrna/model.py#L176-L177), [model.py](/helical/models/mamba2_mrna/model.py#L170-L176)

## Interface and Behavior Comparison

| Dimension | Helix-mRNA | Mamba2-mRNA |
|---|---|---|
| Backbone | Custom hybrid: Mamba2 blocks + GQA attention + MLP | Stock `transformers.Mamba2Model` |
| Hub checkpoint | `helical-ai/Helix-mRNA` | `helical-ai/mamba2-mRNA` |
| Default `max_length` | 12288 | 8192 |
| Padding strategy | `padding="longest"` (batch-adaptive) | `padding="max_length"` (fixed-width) |
| Embedding output | Token-level `(batch, seq_len, hidden)` | Sequence-level pooled `(batch, hidden)` |
| `output_attentions` | Supported (requires eager attention at load) | Not supported |
| Attention backend | `select_attn_backend`: FA2 (bf16) → SDPA → eager | Default transformers loading |
| Custom fast paths | `mamba_ssm` Triton SSD kernels + `causal_conv1d` | None (upstream kernels only) |
| Input convention | Codons separated by `E` recommended | Standard RNA (e.g. `"ACUG"`) |

Sources: [model.py](/helical/models/helix_mrna/model.py#L64-L77), [model.py](/helical/models/mamba2_mrna/model.py#L52-L71), [helix_mrna_config.py](/helical/models/helix_mrna/helix_mrna_config.py#L28-L46), [mamba2_mrna_config.py](/helical/models/mamba2_mrna/mamba2_mrna_config.py#L22-L38)

## Fine-Tuning Composition

Both models attach to the fine-tuning framework via cooperative multiple inheritance: `HelixmRNAFineTuningModel(HelicalBaseFineTuningModel, HelixmRNA)` and `Mamba2mRNAFineTuningModel(HelicalBaseFineTuningModel, Mamba2mRNA)` initialize the head machinery and the base model independently in `__init__`. The head contract, `train()` signature, layer-freezing strategy, and optimizer defaults are shared with all Helical fine-tuning models — covered in [Fine-Tuning Heads](11-fine-tuning-heads) and [Fine-Tuning Model Composition](12-fine-tuning-model-composition).

Sources: [fine_tuning_model.py](/helical/models/helix_mrna/fine_tuning_model.py#L21-L75), [fine_tuning_model.py](/helical/models/mamba2_mrna/fine_tuning_model.py#L21-L75)

```mermaid
classDiagram
    class HelicalRNAModel
    class HelicalBaseFineTuningModel {
        +fine_tuning_head
        +set_dim_size(dim)
        +_add_data_column()
    }
    class HelixmRNA {
        +HelixmRNAPretrainedModel model
        +process_data()
        +get_embeddings()
        +_collate_fn()
    }
    class Mamba2mRNA {
        +Mamba2Model model
        +process_data()
        +get_embeddings()
        +_collate_fn()
    }
    class HelixmRNAFineTuningModel {
        +_forward(input_ids, special_tokens_mask)
        +train()
        +get_outputs()
    }
    class Mamba2mRNAFineTuningModel {
        +_forward(input_ids, special_tokens_mask, attention_mask)
        +train()
        +get_outputs()
    }
    HelixmRNA --|> HelicalRNAModel
    Mamba2mRNA --|> HelicalRNAModel
    HelixmRNAFineTuningModel --|> HelicalBaseFineTuningModel
    HelixmRNAFineTuningModel --|> HelixmRNA
    Mamba2mRNAFineTuningModel --|> HelicalBaseFineTuningModel
    Mamba2mRNAFineTuningModel --|> Mamba2mRNA
```

Sources: [fine_tuning_model.py](/helical/models/helix_mrna/fine_tuning_model.py#L21-L21), [fine_tuning_model.py](/helical/models/mamba2_mrna/fine_tuning_model.py#L21-L21)

The pooling strategy inside each `_forward` is where the models diverge again, and it directly determines the head input dimension set via `set_dim_size`. Helix concatenates **two** pooled views — the hidden state at the last real token plus a masked mean over the sequence interior — so its head receives `hidden_size × 2` features. Mamba2 uses only the **masked mean** over positions before the final token, feeding `hidden_size` features. Consequently a classification head built on the same `"classification"` head type consumes different input widths per model.

Sources: [fine_tuning_model.py](/helical/models/helix_mrna/fine_tuning_model.py#L75-L121), [fine_tuning_model.py](/helical/models/mamba2_mrna/fine_tuning_model.py#L75-L135)

| Fine-tuning parameter | Default | Applies to |
|---|---|---|
| `optimizer` / `optimizer_params` | `AdamW` / `{"lr": 1e-4}` | Both |
| `loss_function` | `CrossEntropyLoss()` | Both |
| `epochs` | 1 | Both |
| `trainable_layers` | 2 (last `n` backbone layers unfrozen) | Both |
| `shuffle` | `True` | Mamba2 only |
| `validation_dataset` / `validation_labels` | `None` (skips per-epoch validation) | Both |
| `lr_scheduler_params` | `None` (passed to `transformers.get_scheduler`) | Both |

Sources: [fine_tuning_model.py](/helical/models/helix_mrna/fine_tuning_model.py#L123-L163), [fine_tuning_model.py](/helical/models/mamba2_mrna/fine_tuning_model.py#L137-L177)

Layer freezing is implemented identically in both: all backbone parameters get `requires_grad = False`, then `self.model.layers[-trainable_layers:]` are unfrozen — which works uniformly because both the hybrid stack and the stock Mamba2 expose a `.layers` module list.

Sources: [fine_tuning_model.py](/helical/models/helix_mrna/fine_tuning_model.py#L176-L199), [fine_tuning_model.py](/helical/models/mamba2_mrna/fine_tuning_model.py#L190-L200)

## Runtime Paths and Performance Notes

Three capability axes determine real-world throughput. First, the SSD fast path: Helix's mixer dispatches to fused Triton kernels only when `mamba_ssm` and `causal_conv1d` are installed and weights are on CUDA; without them it silently falls back to the pure-PyTorch chunked scan, which is functionally equivalent but slower. Second, the attention backend: flash-attention-2 support is gated on the attention layers and forces bfloat16 precision, while SDPA is the non-CUDA-compatible default and eager attention is reserved for `output_attentions=True` runs that can OOM on long sequences. Third, memory hygiene: both `get_embeddings` loops delete batch and output references per iteration to cap peak memory during large-batch inference.

Sources: [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L50-L66), [modeling_helix_mrna.py](/helical/models/helix_mrna/modeling_helix_mrna.py#L1152-L1167), [model.py](/helical/models/helix_mrna/model.py#L64-L77), [model.py](/helical/models/helix_mrna/model.py#L184-L185), [model.py](/helical/models/mamba2_mrna/model.py#L178-L179)

For GPU installation of these optional acceleration packages, see [Installation and GPU Setup](3-installation-and-gpu-setup) and the backend selection logic in [Attention Backends and GPU Acceleration](20-attention-backends-and-gpu-acceleration).

Sources: [attn_backend.py](/helical/utils/attn_backend.py#L14-L14)

## Where to Go Next

To see both models end-to-end, run the `Helix-mRNA.ipynb` tutorial notebook; for programmatic entry points consult `examples/run_models/run_helix_mrna.py` and `run_mamba2_mrna.py`, plus fine-tuning scripts under `examples/fine_tune_models/`. Logical continuations from this page: [Fine-Tuning Heads](11-fine-tuning-heads) to build custom pooling heads on top of these backbones, [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading) for checkpoint workflows, [DNA Sequence Models](15-dna-sequence-models) for the HyenaDNA/Caduceus SSM relatives, and [LLM-Backed Cell Models](17-llm-backed-cell-models) for the remaining implementation family. To wire a new state-space model into the framework yourself, follow [Adding a New Model](21-adding-a-new-model) and validate it against the patterns in [Testing and CI Practices](22-testing-and-ci-practices).
