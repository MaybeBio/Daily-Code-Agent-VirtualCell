

This page documents the nanomirrors implementation of **State**, a perturbation response prediction (PRP) model that treats a *set of cells* — rather than a sequence of gene tokens — as its fundamental input unit. Unlike the gene-token models in this repository ([scGPT Transformer From Scratch](10-scgpt-transformer-from-scratch), [Geneformer Rank-Value Tokenization](11-geneformer-rank-value-tokenization)), State encodes each cell's expression vector directly with an MLP, broadcasts a single perturbation embedding across the set, and refines the set with a **bidirectional** transformer whose positional information has been deliberately stripped. It is PRP-only ("ST+HVG" mode; SE-based weights are not yet loaded) and always trained from scratch.

The implementation follows the repository's four-module convention in `src/nanomirrors/models/state/`: `configuration_state.py`, `input_encoding_state.py`, `modeling_state.py`, and `training_state.py`, re-exported through the package `__init__`.

Sources: [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L1-L231), [__init__.py](src/nanomirrors/models/state/__init__.py#L1-L12), [README.md](README.md#L195)

## Design Rationale: Cells as a Permutation-Invariant Set

State reformulates perturbation prediction as a set-to-set translation problem. A training sample is a *cell set* of `cell_set_size` cells (default 64) that all share the same perturbation and covariates, paired with a control set sampled from the same covariate groups. The model must map the control-expression set to the perturbed-expression set. Because cells in a set have no inherent order, the architecture enforces **permutation invariance** at three levels: attention is bidirectional (no causal mask), learned/rotary positional embeddings are neutralized, and each cell is embedded as a whole vector rather than tokenized per gene. This is the defining difference from the token-per-gene designs covered in [scGPT Transformer From Scratch](10-scgpt-transformer-from-scratch) and [Geneformer Rank-Value Tokenization](11-geneformer-rank-value-tokenization).

The output is also a set: the model predicts the post-perturbation expression of every cell in the input set, and training optimizes a **distribution-matching loss over the whole set** rather than a per-cell regression error.

Sources: [configuration_state.py](src/nanomirrors/models/state/configuration_state.py#L28-L31), [input_encoding_state.py](src/nanomirrors/models/state/input_encoding_state.py#L26-L40), [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L159-L186)

## End-to-End Architecture

The diagram below traces data flow from the raw paired-set batch to the training loss. The forward pass is compact: two parallel MLP encoders produce cell and perturbation embeddings, the perturbation embedding is broadcast-added onto every cell, the bidirectional transformer refines the fused representation, and a linear projection with a skip connection back to the cell encoding reconstructs expression space.

```mermaid
flowchart TB
    subgraph Inputs["Paired-set batch (PairedSetPerturbationDataset)"]
        CE["ctrl_exprs<br/>B × S × G (control set)"]
        TG["exprs<br/>B × S × G (target set)"]
        PL["perturbations<br/>list[str], len B"]
    end
    subgraph ENC["StateInputEncoderForPerturbation"]
        B1["basal_exprs<br/>B × S × G"]
        P1["perts<br/>B × 5120 (ESM2 mean-pooled)"]
    end
    CE --> B1
    PL --> P1
    subgraph MODEL["StateForPerturbationResponsePrediction"]
        BE["basal_encoder (StateMLP)<br/>G → 768"]
        PE["pert_encoder (StateMLP)<br/>5120 → 768"]
        SUM(("h_cell + h_pert<br/>broadcast over S"))
        BB["StateBidirectionalLlama<br/>8 layers · 12 heads · bidirectional · NoRoPE"]
        OUT["project_out + ReLU<br/>+ residual from h_cell"]
        GD["gene_decoder<br/>only if output_space='embedding'"]
    end
    B1 --> BE --> SUM
    P1 --> PE --> SUM
    SUM --> BB --> OUT
    OUT -->|output_space='gene'| PRED["output<br/>B × S × G"]
    OUT -.-> GD
    PRED --> LOSS["SamplesLoss(loss='energy')<br/>geomloss"]
    TG --> LOSS
```

**Tensor shape contract** for a batch of `B` sets, set size `S`, gene count `G`, perturbation embedding dim `P`, and hidden dim `H=768`:

| Stage | Tensor | Shape |
|---|---|---|
| Input cell encoding | `h_cell` | `[B, S, H]` |
| Input perturbation encoding | `h_pert` | `[B, H]` |
| Fused transformer input | `h = h_cell + h_pert[:, None, :]` | `[B, S, H]` |
| Backbone output | `z` | `[B, S, H]` |
| Decoded output (gene space) | `ReLU(project_out(z + h_cell))` | `[B, S, G]` |
| Optional embedding-space output | `output` (latent) | `[B, S, G]` → `gene_expr` via decoder |

Sources: [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L182-L202), [input_encoding_state.py](src/nanomirrors/models/state/input_encoding_state.py#L77-L108), [training_state.py](src/nanomirrors/models/state/training_state.py#L110-L129)

## StateConfig Reference

`StateConfig` is a plain dataclass; only `input_dim`/`output_dim` are dataset-dependent and are set at construction time from the number of genes. Defaults reflect a small, trainable configuration: a single-layer MLP encoder stack, an 8-layer/12-head Llama backbone at hidden width 768, and cell sets of 64.

| Field | Default | Role |
|---|---|---|
| `model_type` | `"state"` | Family identifier |
| `input_dim` / `output_dim` | `None` | Gene dimension, set from data (`n_genes`) |
| `pert_dim` | `5120` | Perturbation embedding width (ESM2 feature size) or multi-hot vocab size |
| `use_multi_hot` | `False` | Switch perturbation encoding to vocabulary multi-hot |
| `output_space` | `"gene"` | `"gene"`, `"embedding"`, or `"all"`; controls whether the latent-to-gene decoder exists |
| `n_encoder_layers` / `n_decoder_layers` | `1` / `1` | Encoder MLP depth / decoder depth declaration |
| `activation_fn`, `mlp_dropout` | `"gelu"`, `0.0` | Declared options (see wiring notes below) |
| `latent_decoder_dropout`, `latent_decoder_layernorm_eps` | `0.1`, `1e-5` | `StateLatentToGeneDecoder` regularization |
| `cell_set_size` | `64` | Cells per set (256 suggested for larger datasets); also bounds `n_positions` for GPT-2 variant |
| `hidden_dim` | `768` | Transformer width |
| `transformer_backbone` | `"llama"` | `"llama"` or `"gpt2"` |
| `n_transformer_layers` | `8` | Backbone depth |
| `n_attention_heads` | `12` | Must divide `hidden_dim` |
| `transformer_intermediate_dim` | `3072` | FFN width (4×hidden) |
| `transformer_attention_dropout` / `transformer_norm_eps` | `0.0` / `1e-6` | Attention dropout; LayerNorm (GPT-2) or RMSNorm (Llama) epsilon |
| `bidirectional_attention` | `True` | Documentation flag; bidirectionality is hardcoded |
| `use_position_embeddings` | `False` | Documentation flag; positions are hardcoded off |
| `use_batch_encoder`, `n_batches` | `False`, `None` | Experimental batch-covariate embedding |
| `loss`, `blur` | `"energy"`, `0.05` | Objective declaration (`"energy"` or `"sinkhorn"`) |

Sources: [configuration_state.py](src/nanomirrors/models/state/configuration_state.py#L5-L47), [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L208-L216)

## The Bidirectional Backbone: Llama and GPT-2 Variants

`modeling_state.py` provides two set-transformer backbones that reuse Hugging Face `transformers` implementations (`LlamaModel`, `GPT2Model`) as *embedding-to-embedding* stacks. Both disable causal masking, freeze and zero the unused token-embedding tables, and disable the KV cache. `StateBidirectionalLlama` is the default and is what `StateForPerturbationResponsePrediction` instantiates unconditionally; `StateBidirectionalGPT2` is retained as an alternative implementation.

| Aspect | `StateBidirectionalLlama` (default) | `StateBidirectionalGPT2` |
|---|---|---|
| Causality disabled | `llama_config.is_causal = False` plus per-layer `self_attn.is_causal = False` | `gpt_config.is_causal = False` plus per-block `attn.is_causal = False` |
| Positional handling | `rotary_emb` replaced by `NoRoPE` | Learned `wpe` frozen and zeroed |
| Unused token embedding | `embed_tokens` frozen and zeroed | `wte` frozen and zeroed |
| Padding support | `forward(x, attention_mask)` accepts a `[B, S]` mask | `forward(x)` only, no mask |
| Normalization / activation | RMSNorm (eps from config), SiLU | LayerNorm, GELU |
| Position bound | `max_position_embeddings = cell_set_size` | `n_positions = cell_set_size` |
| KV cache | `use_cache=False` | `use_cache=False` |

> [!TIP]
> `NoRoPE` is the elegant core of the Llama variant: by returning **cos = 1 and sin = 0**, every rotary rotation becomes the identity transform. The stock Llama attention kernel runs unmodified, yet no positional information enters the attention logits — exactly the permutation invariance a set transformer requires, without patching attention internals.

A related consequence: because the input encoder supplies pure `inputs_embeds`, the vocabulary embedding tables are dead weight. The implementation keeps them (HF modules require the attributes) but zeroes the weights *and* disables gradients, so they contribute nothing to the forward pass or to optimization.

Sources: [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L8-L114), [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L173)

## Encoders, Residual Decode, and Output Spaces

`StateMLP` is a generic encoder: `(Linear → LayerNorm → GELU)` repeated `n_layers - 1` times followed by a final `Linear`. It is instantiated twice — once for control expression (`input_dim → hidden_dim`) and once for perturbation features (`pert_dim → hidden_dim`). The GELU activation is hardcoded here; the `activation_fn` config field is declared but not consumed by this module.

`StateForPerturbationResponsePrediction.forward` implements the fusion-decode pattern: perturbation embedding `h_pert` is broadcast-added to every cell (`h_cell + h_pert[:, None, :]`), the transformer refines `h`, and the decoder applies **`project_out` on `z + h_cell`** — a residual from the pre-transformer cell encoding that anchors reconstruction to the input baseline — followed by ReLU to produce non-negative expression-like outputs. An optional `batch_encoder` (`nn.Embedding`) exists for batch covariates, but the standard data path never supplies a batch tensor, so it stays inert (the trainer passes `batch=None`).

When `output_space == "embedding"`, forward returns a tuple: the latent `output` plus a `gene_expr` produced by `StateLatentToGeneDecoder` — a 4-layer MLP ending in `Linear → ReLU` with per-block dropout 0.1 and configurable LayerNorm epsilon. In the default `"gene"` configuration, the decoder is never constructed and forward returns only `output`.

`from_pretrained(n_genes, model_name="State", **kwargs)` constructs the model **from scratch only** — no weights are downloaded (the docstring notes SE pretrained weights are unsupported), it prints the parameter count, and accepts overrides for `use_multi_hot`, `cell_set_size`, and `pert_dim`. `output_dim` is set here but is not consumed by the module tree; the decoder width tracks `input_dim`.

Sources: [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L117-L160), [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L165-L206), [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L208-L229)

## Perturbation Input Encoding

`StateInputEncoderForPerturbation` converts a generic paired-set batch (`exprs`, `ctrl_exprs`, `perturbations`) into State's tensor contract. Two mutually exclusive perturbation representations are supported:

| | ESM2 features (default, `use_multi_hot=False`) | Multi-hot (`use_multi_hot=True`) |
|---|---|---|
| Representation | Pretrained 5120-dim protein embeddings looked up per perturbation | `scatter_add_`-built binary vector over `all_perturbation_vocab` |
| Combination (`"TP53+MDM2"`) | Mean-pool of member embeddings after splitting on `"+"` | Multi-hot accumulates all member indices |
| Unknown perturbation | Falls back to a zero vector | Raises `KeyError` (vocabulary lookup) |
| Generalization | Supports unseen perturbations via embedding space | Code explicitly warns this is "not ideal" for unseen perturbations |
| Provision | Features downloaded from HF Hub (`windmirror/pretrained_embeddings`, `ESM2_pert_features.pt`) by the trainer | Vocabulary supplied at encoder construction |

The variable-index multi-hot builder pads index lists with `-1`, clamps to 0, and uses a validity mask so `scatter_add_` only counts real members. A construction-time validation enforces that exactly one of `perturbation_features` / `all_perturbation_vocab` is usable for the chosen mode.

> [!TIP]
> Read the defaults carefully: `input_key="ctrl_exprs"` and `target_key="exprs"` mean `basal_exprs` is the **control** set and `targets` is the **perturbed** set. The model is trained to translate control state → perturbed state; it never sees perturbed expression as input. Combined with the `z + h_cell` residual, this makes the architecture a controlled counterfactual generator, not a denoiser.

Sources: [input_encoding_state.py](src/nanomirrors/models/state/input_encoding_state.py#L5-L108), [training_state.py](src/nanomirrors/models/state/training_state.py#L52-L67)

## Set Construction and Control Pairing

State's training samples come from `PairedSetPerturbationDataset`, which groups cells by `set_covariates` (always including `perturbation`, optionally e.g. `cell_type`), shuffles within each group, and chunks into sets of `set_size`; incomplete final sets are padded by **resampling real cells with replacement**, which is why the model can operate without an attention mask. For each set, a control set of equal size is sampled on the fly from the same covariate group (excluding perturbation), so pairings change across epochs and act as implicit augmentation. During training/validation `include_ctrl_ctrl_pairs=True` adds control-control sets as identity-mapping samples; test-time datasets exclude them. The pairing mechanics are shared with other PRP models and are covered in depth in [Control-Cell Pairing Strategies](17-control-cell-pairing-strategies); the AnnData annotation requirements are defined in [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions).

Sources: [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L229-L263), [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L281-L305), [training_state.py](src/nanomirrors/models/state/training_state.py#L219-L232)

## Training Objective: Energy Distance over Sets

Training optimizes a set-level **energy distance** via `geomloss.SamplesLoss(loss="energy")`, averaged over the batch — comparing predicted and ground-truth sets as point clouds rather than penalizing per-cell coordinate error. This matches the permutation-invariant design: the model is free to redistribute predictions within the set as long as the set-level distribution matches the target. The config declares `loss: "energy" | "sinkhorn"` and `blur`, but the trainer currently hardcodes the energy loss, so the Sinkhorn option is configuration surface only.

Sources: [training_state.py](src/nanomirrors/models/state/training_state.py#L72-L108), [configuration_state.py](src/nanomirrors/models/state/configuration_state.py#L46-L47)

## Trainer Loop: AMP, Early Stopping, and Checkpointing

`StateTrainerForPerturbationResponsePrediction` wires dataset, encoder, model, loss, optimizer (Adam), and AMP into one object. `StateTrainerConfig` defaults: `lr=1e-3`, `max_steps=20000`, `batch_size=32`, `gradient_clip_norm=10.0`, validation every `val_every=100` steps, `early_stopping_patience=40` validation checks, `log_every=20`, `amp=False`.

AMP selects bfloat16 on CPU or bf16-capable CUDA, otherwise float16 with a `GradScaler` enabled only for the fp16-on-CUDA case. Every training step runs under `torch.amp.autocast`, performs gradient clipping after `unscale_`, and tolerates non-finite gradients only while the scaler is active.

Model selection is **metric-driven, not loss-driven**: the best checkpoint maximizes `val_results["expression"]["pearson_delta_all_genes"]`, and the patience counter advances only when validation runs (every 100 steps) without improvement. Checkpoints store the model state, optimizer state, `global_step`, and both configs as dicts; loading warns if the serialized `model_config` differs from the live model. Evaluation flattens `[B, S, G]` predictions to `(B·S, G)`, expands per-set perturbation/covariate labels per cell, and calls `compute_perturbation_metrics` with the dataset's control cells (metric definitions in [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis); AMP/early-stopping mechanics shared across trainers in [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping)).

```mermaid
stateDiagram-v2
    [*] --> TrainStep
    TrainStep --> ValStep : global_step % 100 == 0
    TrainStep --> TrainStep : otherwise
    ValStep --> Checkpoint : pearson_delta_all_genes improves
    ValStep --> Patience++ : no improvement
    Checkpoint --> TrainStep
    Patience++ --> TrainStep : patience < 40
    Patience++ --> Stop : patience >= 40
    TrainStep --> Stop : global_step >= max_steps
    Stop --> [*]
```

Sources: [training_state.py](src/nanomirrors/models/state/training_state.py#L22-L108), [training_state.py](src/nanomirrors/models/state/training_state.py#L207-L300), [training_state.py](src/nanomirrors/models/state/training_state.py#L302-L382)

## Component Interaction Map

The training stack composes five State-specific components with shared data-layer utilities. Note two wiring details visible here: the State trainer builds its own input encoder directly (the PRP task registry maps input encoders only for scgpt/geneformer), and ESM2 features are fetched from the Hub at trainer construction unless multi-hot mode is configured.

```mermaid
flowchart LR
    CLI["tasks/state_prp.py"] --> M["StateForPerturbationResponsePrediction<br/>(from_pretrained, scratch)"]
    CLI --> T["StateTrainerForPerturbation<br/>ResponsePrediction"]
    DATA["load_dataset → AnnData"] --> DS["PairedSetPerturbationDataset"]
    DS --> DL["DataLoader"] --> T
    HUB["HF Hub<br/>ESM2_pert_features.pt"] --> IE["StateInputEncoderFor<br/>Perturbation"]
    IE --> T
    T --> M
    M --> L["geomloss SamplesLoss<br/>(energy)"]
    T --> EV["compute_perturbation_metrics"]
    T --> CKPT[("best_model.pt<br/>model + optimizer + configs")]
    REG["auto/registry.py<br/>'State' → state family"] -.-> M
    REG -.-> T
```

Sources: [training_state.py](src/nanomirrors/models/state/training_state.py#L35-L97), [registry.py](src/nanomirrors/auto/registry.py#L36-L70), [registry.py](src/nanomirrors/auto/registry.py#L44-L54)

## Task Entrypoint: `tasks/state_prp.py`

The CLI task demonstrates the canonical training flow: seed everything, load a benchmark dataset (`adamson2016` or `arc_replogle_nadig`), split into train/val/test while **overlaying control cells into every split**, instantiate the model via `from_pretrained(n_genes, cell_set_size)`, train with checkpointing to `best_model.pt`, then evaluate on test and persist predictions/ground truth/metrics as `.npz` plus summary JSON. `--mode train|test`, `--eval_train`, `--cell_set_size`, and `--seed` control the run; results land under `./prp_run/<dataset>/State/`.

Sources: [state_prp.py](src/nanomirrors/tasks/state_prp.py#L31-L46), [state_prp.py](src/nanomirrors/tasks/state_prp.py#L95-L122), [state_prp.py](src/nanomirrors/tasks/state_prp.py#L123-L184)

## Configuration Surface vs. Wiring: Precision Notes

For advanced users modifying State, several `StateConfig` fields are declared but not consumed by the current implementation. Knowing the difference between declared surface and active wiring prevents silent misconfiguration:

| Config field | Declared | Actual behavior |
|---|---|---|
| `transformer_backbone` | `"llama"` \| `"gpt2"` | `StateBidirectionalLlama` is hardcoded in the model constructor; the GPT-2 variant is not config-selectable |
| `bidirectional_attention` | `True` | Bidirectionality is hardcoded by disabling causal masks |
| `use_position_embeddings` | `False` | Positions are hardcoded off (zeroed `wpe` / `NoRoPE`) |
| `activation_fn`, `mlp_dropout` | `"gelu"`, `0.0` | `StateMLP` hardcodes GELU and contains no dropout |
| `n_decoder_layers` | `1` | `StateLatentToGeneDecoder` uses its own default of 4 |
| `loss`, `blur` | `"energy"`, `0.05` | Trainer instantiates `SamplesLoss(loss="energy")` unconditionally |
| `use_batch_encoder`, `n_batches` | wired into the model | Input encoder never emits a `batch` key, so it stays inert in the standard path |
| `output_dim` | set by `from_pretrained` | Not consumed; decode width tracks `input_dim` |

Sources: [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L126-L139), [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L171-L180), [training_state.py](src/nanomirrors/models/state/training_state.py#L72-L72), [training_state.py](src/nanomirrors/models/state/training_state.py#L127-L127)

## Design Trade-offs

| Decision | Mechanism | Advantage | Cost |
|---|---|---|---|
| Set-level prediction | Cell sets of 64 processed jointly | Captures population-level response distributions | Fixed `cell_set_size`; memory scales with set size |
| Broadcast perturbation conditioning | One embedding added to all cells | Guarantees set-wide perturbation consistency; tiny parameter cost | Cannot represent per-cell perturbation heterogeneity |
| Distribution matching loss | Energy distance over sets | Permutation-robust, distribution-aware | No direct per-cell likelihood; metric chosen at validation is Pearson-based instead |
| From-scratch training | No pretrained weights loaded | Dataset-adapted; no license/weight dependency in the loop | Slower convergence; SE checkpoint loading pending |
| ESM2 perturbation features | Lookup + mean-pooling | Generalizes to unseen perturbations through protein space | Requires Hub download at trainer init; multi-hot fallback warns against it |

Sources: [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L190-L197), [training_state.py](src/nanomirrors/models/state/training_state.py#L52-L72), [input_encoding_state.py](src/nanomirrors/models/state/input_encoding_state.py#L63-L70)

## Where to Go Next

To see State exercised through the unified facade and registry covered in [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution) and [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer), follow the runnable walkthrough in [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow). To place State's decode stage among the repository's prediction heads, read [Perturbation Prediction Heads and Decoders](13-perturbation-prediction-heads-and-decoders); for the control-set sampling semantics referenced above, see [Control-Cell Pairing Strategies](17-control-cell-pairing-strategies); and to learn how this implementation was validated against the original ArcInstitute reference, consult [Numerical Equivalence Verification Methodology](20-numerical-equivalence-verification-methodology). The README's reference table ties State to its original publication and the upstream [ArcInstitute/state](https://github.com/ArcInstitute/state) license.
