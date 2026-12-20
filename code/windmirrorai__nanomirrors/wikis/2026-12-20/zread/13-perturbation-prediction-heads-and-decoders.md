

Perturbation Response Prediction (PRP) in `nanomirrors` is implemented not as a separate model family, but as a **task-specific head grafted onto each foundation-model backbone**. This page dissects the three PRP head architectures — scGPT's gene-level affine decoder, Geneformer's delta head over paired embeddings, and State's set-level reconstruction head — along with the decoders, perturbation conditioning pathways, and the data plumbing that feeds them. For the end-to-end workflow that invokes these heads, see [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow); for backbone internals, see [State Bidirectional Set Transformer](12-state-bidirectional-set-transformer).

## The Backbone–Head Composition Pattern

Every PRP model in the codebase follows one compositional convention: a `XForPerturbationResponsePrediction` class wraps a backbone plus a task head, and its `from_pretrained` factory loads pretrained backbone weights while leaving the head **randomly initialized**. scGPT composes `scGPTModel` with `AffineExprDecoder` and reports the decoder's fresh parameter count at construction time; Geneformer composes `GeneformerModel` (a `BertForMaskedLM`) with a delta head; State builds its full stack from scratch because pretrained State-Embedding weights are not yet supported. This pattern means checkpoint transferability is structurally guaranteed — base weights and head weights never collide in the state dict.

```mermaid
flowchart TD
    subgraph SC["scGPTForPerturbationResponsePrediction"]
        direction TB
        S1["gene + value + pert embeddings, summed per token"] --> S2["scGPT transformer blocks"]
        S2 --> S3["AffineExprDecoder: pred = coeff * x + bias"]
    end
    subgraph GF["GeneformerForPerturbationResponsePrediction"]
        direction TB
        G1["ctrl + edited mean-pooled cell embeddings"] --> G2["delta_head MLP on concat"]
        G2 --> G3["output_head Linear H to n_genes, residual add ctrl"]
    end
    subgraph ST["StateForPerturbationResponsePrediction"]
        direction TB
        T1["basal MLP + pert MLP + optional batch emb"] --> T2["bidirectional Llama over cell set"]
        T2 --> T3["project_out + ReLU with residual z + h_cell"]
        T3 --> T4["optional StateLatentToGeneDecoder"]
    end
```

The three heads also share a uniform trainer interface: `trainer.train(train_data, val_data, checkpoint_path)` and `trainer.test(data)` returning a 6-tuple of `(loss, metrics, preds, gts, perturbations, covariates)`, which the CLI orchestrator and the `AutoTrainerForPerturbationResponsePrediction` facade both consume.

Sources: [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L224-L287), [modeling_geneformer.py](src/nanomirrors/models/geneformer/modeling_geneformer.py#L67-L111), [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L208-L229), [perturbation_response_prediction.py](src/nanomirrors/tasks/perturbation_response_prediction.py#L148-L156)

## scGPT: Gene-Level Affine Decoder

The scGPT head operates **per gene token**. In the backbone, each gene token's embedding is the sum of a gene-ID embedding, a continuous-value embedding of its expression level, and — during PRP — a perturbation embedding from `nn.Embedding(3, n_embd, padding_idx=0)`, where index 0 encodes "unperturbed" and the remaining rows cover the CRISPR perturbation classes (the `PERTURBATION_METHODS` list: CRISPRi, CRISPRa, CRISPR-Cas9). The transformer processes these summed tokens with bidirectional attention, producing hidden states of shape `[B, T, n_embd]` where `T` equals the number of genes.

The `AffineExprDecoder` then maps each token's hidden state through **two parallel MLP towers** — `coeff_decoder` and `bias_decoder`, each a `Linear → LeakyReLU → Linear → LeakyReLU → Linear(d, 1)` stack — producing scalar `coeff` and `bias` per gene. The prediction is `coeff * input_values + bias`, an affine function of the cell's input expression vector. The forward pass squeezes the result to `[B, T]`, one predicted post-perturbation value per input gene.

> [!TIP]
> Anchoring the output to `coeff * x + bias` means the decoder learns a per-token affine correction relative to the expression actually fed in, rather than regressing free-form expression. This is why the head can be randomly initialized on top of a pretrained backbone and still train stably: at initialization the output stays within a linear neighborhood of the input values.

For inference on arbitrary perturbations, the head exposes a `predict()` convenience method: it samples `n_samples` control cells with replacement, builds a binary indicator tensor marking which genes the perturbation targets (splitting combination perturbations on `"+"` and dropping the `"ctrl"` token), runs the forward pass under `torch.no_grad()`, and returns the **mean prediction across sampled control cells** as a single `[G]` vector. Out-of-vocabulary genes fall back to the tokenizer's `<pad>` id.

Sources: [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L152-L190), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L291-L320), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L243-L274), [scgpt_prp.py](src/nanomirrors/tasks/scgpt_prp.py#L24-L28)

## Geneformer: Delta Head on Paired Embeddings

The Geneformer head works at the **cell level** and encodes perturbation implicitly through a second tokenized sequence. Its forward pass receives both `ctrl_input_ids` and `edited_input_ids` (rank-value tokens for the control cell and the in-silico edited cell — for how edited sequences are constructed, see [Geneformer Rank-Value Tokenization](11-geneformer-rank-value-tokenization)). Each sequence passes through the same `GeneformerModel.encode_cell`, which mean-pools the **second-to-last hidden layer** into a single `[B, H]` cell embedding.

The head then concatenates the two embeddings into `[B, 2H]` and passes them through `delta_head`: `Linear(2H, H) → GELU → Dropout(0.1) → Linear(H, H)`. Finally, `output_head` (`Linear(H, n_genes)`) projects `delta_hidden + ctrl_embeddings` — note the residual re-injection of the control embedding — into per-gene expression predictions of shape `[B, n_genes]`. The architecture answers the question "how does this perturbation change the cell?" via the delta path, while the output is anchored on the unperturbed state.

Sources: [modeling_geneformer.py](src/nanomirrors/models/geneformer/modeling_geneformer.py#L86-L98), [modeling_geneformer.py](src/nanomirrors/models/geneformer/modeling_geneformer.py#L30-L45), [modeling_geneformer.py](src/nanomirrors/models/geneformer/modeling_geneformer.py#L78-L84)

## State: Set-Level Reconstruction Head

The State head is the architecturally most distinctive: it predicts a **whole cell set at once** rather than individual cells. Three encoders produce hidden states: `basal_encoder` (a `StateMLP` mapping control expression `[B, S, G]` to `[B, S, hidden_dim]`), `pert_encoder` (a `StateMLP` mapping the perturbation vector `[B, pert_dim]` to `[B, hidden_dim]`), and an optional `batch_encoder` (`nn.Embedding`) for batch covariate conditioning. The perturbation vector is broadcast across the set via `h = h_cell + h_pert[:, None, :]`, then processed by the bidirectional Llama backbone (causal masking disabled, positional information removed via `NoRoPE` — details in [State Bidirectional Set Transformer](12-state-bidirectional-set-transformer)).

The reconstruction step mirrors a residual autoencoder: `output = ReLU(project_out(z + h_cell))`, adding the backbone's contextual output to the pre-perturbation cell encoding before projecting back to gene space `[B, S, input_dim]`. The `output_space` config selects between `"gene"` (direct expression output, the default) and `"embedding"` (the projected output stays in embedding space and an additional `StateLatentToGeneDecoder` — a 4-layer `Linear → LayerNorm → GELU → Dropout` stack terminating in `Linear → ReLU` — maps embeddings to genes, returning both tensors).

`StateForPerturbationResponsePrediction.from_pretrained` is a misnomer in current form: it **constructs the model from scratch** from `StateConfig(input_dim=n_genes, output_dim=n_genes, pert_dim=5120)`, allowing `use_multi_hot`, `cell_set_size`, and `pert_dim` overrides, and explicitly logs that no pretrained weights are loaded. Core dimensions come from [configuration_state.py](src/nanomirrors/models/state/configuration_state.py#L6-L47): `hidden_dim=768`, `cell_set_size=64` (256 recommended for larger datasets), 8 transformer layers, 12 heads, intermediate dim 3072, and `loss="energy"`.

Sources: [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L165-L202), [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L117-L160), [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L63-L114), [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L208-L229), [configuration_state.py](src/nanomirrors/models/state/configuration_state.py#L6-L47)

## Perturbation Conditioning Pathways

The three heads take fundamentally different perturbation inputs, reflecting different generalization strategies:

| Model | Conditioning input | Shape | Mechanism | Unseen-perturbation behavior |
|---|---|---|---|---|
| scGPT | Per-gene CRISPR class id | `[B, T]` (int64) | 3-row embedding summed into gene tokens; `predict()` builds binary gene indicators | None — vocabulary is fixed at 3 classes |
| Geneformer | Implicit (edited token sequence) | `[B, L]` tokens | No perturbation embedding; perturbation encoded by re-ranked tokens in `edited_input_ids` | Works if edited genes are in the rank vocabulary |
| State | Global perturbation vector | `[B, 5120]` or `[B, vocab]` | `StateInputEncoderForPerturbation` merges pretrained ESM2 feature vectors (default) or multi-hot indices | ESM2 features generalize via protein embeddings; unknown keys map to a zero vector |

The State input encoder is the most sophisticated piece of conditioning machinery. Given a batch's perturbation strings, it splits combination perturbations on the `"+"` separator, then either (a) maps each gene name through a perturbation vocabulary to indices and emits a multi-hot vector via scatter-add, or (b) — the default — looks up each gene's pretrained ESM2 feature vector and **averages the vectors of combined perturbations** into a single `[B, pert_dim]` tensor. The codebase explicitly warns that multi-hot encoding "is not ideal" for unseen-perturbation generalization and recommends pretrained features.

```mermaid
flowchart LR
    A["perturbation label string, e.g. geneA+geneB"] --> B{"encoding mode"}
    B -->|"use_multi_hot"| C["split on +, map vocab indices, multi-hot scatter"]
    B -->|"ESM2 features, default"| D["split on +, lookup 5120-dim vectors, mean-merge, zeros if unknown"]
    C --> E["perts: B x vocab"]
    D --> F["perts: B x 5120"]
    G["PairedSetPerturbationDataset"] --> H["basal_exprs / targets: B x S x G"]
    E --> I["StateForPerturbationResponsePrediction"]
    F --> I
    H --> I
```

Sources: [input_encoding_state.py](src/nanomirrors/models/state/input_encoding_state.py#L26-L108), [input_encoding_state.py](src/nanomirrors/models/state/input_encoding_state.py#L5-L24), [training_state.py](src/nanomirrors/models/state/training_state.py#L52-L67), [configuration_state.py](src/nanomirrors/models/state/configuration_state.py#L13-L14)

## Data Feeding: Paired Cells and Cell Sets

Head architecture dictates data granularity, and the data layer provides two pairing datasets for exactly this purpose. `PairedPerturbationDataset` serves **single target cells** — each item carries `exprs [n_ctrl, n_genes]`... correction: `exprs (n_genes,)` target expression alongside `ctrl_exprs (n_ctrl, n_genes)` sampled controls — pairing is random, performed on the fly (so pairings change across epochs), and can be restricted to covariate-matched control pools via `pair_covariates`. This granularity suits scGPT and Geneformer, whose heads process individual cells.

`PairedSetPerturbationDataset` serves the State head. It groups perturbed cells by `set_covariates` (perturbation is always included as a grouping key), shuffles each group, and slices it into fixed-size sets of `set_size` cells, **pad-resampling the final partial set with replacement** to guarantee uniform shape. Each set is paired with a randomly sampled control set from the same covariate group. The trainer sets `set_size=self.cell_set_size` (model config) and uses `include_ctrl_ctrl_pairs=True` during training — control-control sets teach the model the identity map — while excluding them at test time. Covariates propagation is mandatory: the trainer raises if `data.uns['covariates']` is missing. For deeper pairing-strategy analysis, see [Control-Cell Pairing Strategies](17-control-cell-pairing-strategies) and [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions).

Sources: [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L45-L157), [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L159-L305), [perturbation_dataset.py](src/nanomirrors/data/perturbation_dataset.py#L229-L253), [training_state.py](src/nanomirrors/models/state/training_state.py#L207-L232), [training_state.py](src/nanomirrors/models/state/training_state.py#L348-L351)

## Training Objectives and Evaluation Flow

The heads train under different objectives. The State head is trained with **Energy Distance distribution matching**: `geomloss.SamplesLoss(loss="energy")` compares the predicted cell set `[B, S, G]` against the target set `[B, S, G]` as point clouds, averaging over the batch — a set-level objective consistent with the set-level head (the config also declares a `"sinkhorn"` option with `blur=0.05` for future use). Training runs to `max_steps=20000` (lr `1e-3`, Adam), validating every `val_every=100` steps, with gradient clipping at norm 10 and optional AMP whose precision auto-selects bfloat16 where supported and applies `GradScaler` only for float16 on CUDA. Checkpoint selection tracks `pearson_delta_all_genes` under the `"expression"` metric category, with early stopping after `early_stopping_patience=40` non-improving validations — the trainer loop mechanics are detailed in [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping).

At evaluation, the set-level shape collapses to the cell level: `evaluate()` flattens outputs and targets from `[B, S, G]` to `[B·S, G]` and tiles each set's perturbation label and covariates across its `cell_set_size` member positions, then calls `compute_perturbation_metrics(preds, gts, perturbations, covariates, ctrl_adata)` using the dataset's control cells as the delta baseline. Metric definitions live in [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis).

> [!TIP]
> The flatten-and-tile trick in `StateTrainerForPerturbationResponsePrediction.evaluate` is what lets a set-level head feed per-cell metrics with no pooling or averaging step: because `PairedSetPerturbationDataset` pads the last set by resampling rather than masking, every position in the flattened tensor is a valid (if duplicated) cell, and label alignment is preserved by construction.

For calibration of head quality, the repo ships trivial reference predictors in `baselines_prp.py`: `train-mean` (per-condition mean expression vectors, covariate-keyed), `no-change` (echo control expression), and `split-half` (self-prediction sanity check). Any learned head must beat these to justify its complexity.

Sources: [training_state.py](src/nanomirrors/models/state/training_state.py#L72-L108), [training_state.py](src/nanomirrors/models/state/training_state.py#L22-L33), [training_state.py](src/nanomirrors/models/state/training_state.py#L238-L289), [training_state.py](src/nanomirrors/models/state/training_state.py#L302-L346), [baselines_prp.py](src/nanomirrors/tasks/baselines_prp.py#L17-L24)

## Head Comparison at a Glance

| Dimension | scGPT PRP head | Geneformer PRP head | State PRP head |
|---|---|---|---|
| Operating unit | Per gene token | Per cell pair | Per cell set |
| Input contract | `gene_tokens, exprs, pert_labels` | `ctrl_input_ids, edited_input_ids` | `basal_exprs [B,S,G], perts [B,pert_dim]` |
| Output shape | `[B, n_genes]` | `[B, n_genes]` | `[B, S, n_genes]` (+ embedding if `output_space="embedding"`) |
| Decoder type | AffineExprDecoder (dual-tower coeff/bias MLP) | delta_head MLP + Linear output head | project_out Linear + ReLU, optional LatentToGeneDecoder |
| Residual anchor | `coeff · input_values + bias` | `delta_hidden + ctrl_embeddings` | `project_out(z + h_cell)` |
| Perturbation conditioning | 3-class gene-token embedding | Edited rank tokens (implicit) | Global vector: ESM2 5120-dim or multi-hot |
| Backbone init | HF hub `paradoxdan/nano-scGPT` safetensors | HF hub `ctheodoris/Geneformer` | From scratch (SE weights unsupported) |
| Training objective | Supervised per-token regression | Supervised regression | Energy Distance over sets |

All three heads are reachable through one entry point: `AutoTrainerForPerturbationResponsePrediction.from_model(model_name=..., n_genes=...)` in the auto layer resolves the correct head/trainer pair dynamically — see [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer) and [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution). To extend the pattern with your own head, follow the composition contract described above in [Extending with New Models](21-extending-with-new-models).
