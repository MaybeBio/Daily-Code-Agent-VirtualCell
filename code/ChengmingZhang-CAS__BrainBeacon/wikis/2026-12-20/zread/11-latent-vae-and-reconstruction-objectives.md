

This page documents how BrainBeacon's Stage 2 model (`OmicsFormer`) compresses transformer encoder outputs into a structured latent space and how that latent space is trained through reconstruction objectives. It covers the `LatentModel` container, the Gaussian `VAELatentLayer` used in the released configuration, the alternative latent backends (`ae`, `gmvae`, `split`, `none`) plus adversarial/contrastive plugin layers, the `NBMLPDecoder` reconstruction head, and the full family of reconstruction losses. Masking mechanics, encoder internals, and downstream embedding extraction are covered on their own catalog pages.

Sources: [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L54-L92), [stage2_config.py](brainbeacon/configs/stage2_config.py#L7-L13)

## Position in the Stage 2 Pipeline

Within Stage 2, everything downstream of the Flowformer encoder funnels through a three-stage contract: **normalize → variational compression → reconstruct**. The encoder produces hidden states `h` of width `enc_hid=1024`; a `PreLatentNorm` stabilizes them; the latent stack converts `h` into a stochastic code `z` (width `post_latent_dim=512`) while emitting a variational loss term; and an `NBMLPDecoder` maps `z` back to gene-space parameters (`mean`, `disp`) that are scored against the ground-truth count matrix. The final training signal is the sum of the latent (KL) loss and the reconstruction loss, so the latent space is shaped jointly by information compression and expression fidelity.

```mermaid
flowchart TB
    H["Encoder hidden states h<br/>B x G x 1024"] --> PLN["PreLatentNorm<br/>LayerNorm because dsbn=False"]
    PLN --> VAE["VAELatentLayer<br/>hid_2mu and hid_2sigma linear heads<br/>latent_dim = 512"]
    VAE -- "reparameterization z = mu + sigma * eps" --> Z["Latent code z<br/>B x G x 512"]
    VAE -- "closed-form KL with warmup and free bits" --> KL["latent_loss"]
    Z --> DEC["NBMLPDecoder<br/>2-layer MLP with covariate embeddings"]
    DEC --> OUT["mean, disp, recon, latent"]
    GT["x_seq ground-truth counts"] --> NBL["NBReconstructionLoss<br/>size-factor normalization<br/>masked cells only"]
    M["input_mask"] --> NBL
    OUT --> NBL
    NBL --> TL["target_loss"]
    KL --> TOTAL["total loss = latent_loss + target_loss"]
    TL --> TOTAL
```

Sources: [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L150-L171), [stage2_config.py](brainbeacon/configs/stage2_config.py#L5-L14)

The class-level wiring makes the composition explicit: `OmicsFormer` owns a `LatentModel` (a sequential stack that accumulates per-layer losses), a decoder selected by `setup_decoder`, and an `Objectives` registry selected by `setup`-style dispatch. When a `head_type` is configured instead of a decoder, the reconstruction objective is bypassed entirely and the head's own loss is used — the latent stack still applies.

```mermaid
classDiagram
    class OmicsFormer {
        +LatentModel latent
        +NBMLPDecoder decoder
        +Objectives objective
        +forward x_dict input_gene_list
    }
    class LatentModel {
        +ModuleList layers
        +add_layer config
        +forward returns h and total_loss
        +d_train x_dict
    }
    class VAELatentLayer {
        -Linear hid_2mu
        -Linear hid_2sigma
        +kl_schedule_step
    }
    class Objectives {
        +ModuleList layers
        +add_layer config
    }
    class NBReconstructionLoss {
        +bool dae
    }
    class NBMLPDecoder {
        +forward returns mean disp recon latent
    }
    class NB {
        +MeanAct dec_mean
        +DispAct dec_disp_act
    }
    OmicsFormer *-- LatentModel
    LatentModel *-- VAELatentLayer
    OmicsFormer *-- Objectives
    Objectives *-- NBReconstructionLoss
    OmicsFormer *-- NBMLPDecoder
    NBMLPDecoder *-- NB
```

Sources: [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L44-L92), [latent/__init__.py](brainbeacon/bbcellformer/latent/__init__.py#L43-L74)

## The Latent Stack: LatentModel and PreLatentNorm

`LatentModel` is a minimal sequential container: every registered layer receives `x_dict['h']`, replaces it with its transformed output, and returns a scalar loss that is summed across layers. This design is what makes the optional plugin layers composable — the factory `create_latent_layer` maps string types (`adversarial`, `vae`, `split`, `merge`, `gmvae`, `vqvae`, `ecs`) to modules, and `add_layer` appends them in order. The `d_train` method exists purely for adversarial plugins: it runs a discriminator update step on every adversarial layer during a dedicated training iteration.

Sources: [latent/__init__.py](brainbeacon/bbcellformer/latent/__init__.py#L19-L33), [latent/__init__.py](brainbeacon/bbcellformer/latent/__init__.py#L43-L74)

Immediately before the latent stack, `PreLatentNorm` normalizes encoder output. With `dsbn=False` (the Stage 2 default) it is a plain `LayerNorm(enc_hid)`; with `dsbn=True` it becomes a domain-specific batch norm (`DSBNNorm`) keyed by dataset index, which matters when mixing expression platforms during multi-dataset pretraining. Note that `latent_mod='none'` leaves `LatentModel` containing only a `PlaceholderLayer` (identity forward, zero loss) and widens `post_latent_dim` to `enc_hid`, but `dar`/`ecs` plugins can still attach because the guard checks `latent_mod is not None`.

Sources: [latent/__init__.py](brainbeacon/bbcellformer/latent/__init__.py#L76-L96), [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L67-L77)

## VAELatentLayer: The Gaussian Variational Bottleneck

The released Stage 2 configuration (`latent_mod='vae'`) instantiates `VAELatentLayer`, a diagonal Gaussian VAE applied **independently to every token position** — the encoder output `h` has shape `[B, G, enc_hid]` where `G` is the number of gene tokens, and both the `mu` and `log_var` heads are single linear layers from `enc_hid` to `latent_dim`. The log-variance head is hard-clamped to `[-5, 5]`, and with the default `var_eps=True` path the standard deviation is computed as `sqrt(exp(log_var) + 1e-4)`, adding a variance floor that prevents exact-zero sigma and numerical instability in the KL term.

Sources: [latent/autoencoders.py](brainbeacon/bbcellformer/latent/autoencoders.py#L76-L93)

Sampling uses the standard reparameterization trick, `z = mu + sigma * eps` with `eps ~ N(0, I)`, only in training mode; the KL divergence against the unit-normal prior uses the closed form `-0.5 * sum(1 + log_var - mu² - exp(log_var))`, summed over latent dimensions and averaged over the batch. At evaluation time the layer is fully deterministic — `z = mu` and the KL loss is zero — which is the property that makes Stage 2 embeddings reproducible for downstream extraction.

| Mode | Latent output | KL contribution | Sampling |
|---|---|---|---|
| Training | `mu + sigma * eps` | Active, scaled by `kl_weight` | Reparameterized noise |
| Evaluation (`model.eval()`) | `mu` exactly | Zero | None — deterministic |

Sources: [latent/autoencoders.py](brainbeacon/bbcellformer/latent/autoencoders.py#L95-L115), [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L150-L151)

### KL Warmup and Free-Bits Floor

Two stabilization mechanisms control the KL term. First, a linear warmup: `kl_weight` starts at 0 (hard-coded, ignoring the constructor argument) and ramps up to `max_kl_weight` over `warmup_step` (default 10,000) optimizer steps via `kl_schedule_step()`, so early training behaves like a deterministic autoencoder before the prior begins to regularize. Second, a free-bits-style floor: after scaling, `if kl_loss < self.lamda: kl_loss = 0` — whenever the per-batch KL sits below the `lamda` threshold, it is discarded entirely, letting the decoder pull maximum information through the bottleneck until the prior pressure exceeds the floor.

> [!TIP]
> Configuration forwarding is asymmetric: `stage2_config` sets `lamda: 5.0`, but the `vae` branch of `add_layer` only passes `enc_hid` and `latent_dim` (`cellformer.py#L57`), so `VAELatentLayer` runs with its **constructor defaults** — `lamda=1.0`, `warmup_step=10000`, `max_kl_weight=1.0`. The configured `lamda=5.0` reaches only the `gmvae` branch, which explicitly forwards `lamda=lamda`.

Sources: [latent/autoencoders.py](brainbeacon/bbcellformer/latent/autoencoders.py#L88-L115), [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L56-L57), [stage2_config.py](brainbeacon/configs/stage2_config.py#L7-L9)

## Alternative Latent Backends

The `latent_mod` constructor argument selects among five backends, all consuming the same normalized `h`. The released checkpoint uses `vae`, but the ablation surface is deliberately broad:

| `latent_mod` | Implementation | Mechanism | Stochasticity | Output width |
|---|---|---|---|---|
| `vae` | `VAELatentLayer` | Diagonal Gaussian VAE with KL warmup + free bits | Train: yes / Eval: no | `post_latent_dim` (512) |
| `ae` | `MergeLatentLayer` | Single deterministic linear projection | None | `post_latent_dim` |
| `gmvae` | `GMVAELatentLayer` | Gaussian-mixture VAE: `q(y\|x)` via Gumbel-Softmax over `num_clusters`, `q(z\|y,x)` Gaussian; loss = `w_li` × Gaussian ELBO term + `w_en` × categorical entropy term, each floored by `lamda` | Train: yes / Eval: mixture means | `latent_dim` |
| `split` | `SplitLatentLayer` + `MergeLatentLayer` | Factorizes latent into a GELU continuous head and a Softmax categorical head; L1/L2 regularization on the continuous head's weights; then a merge projection back to one continuous space | None | `post_latent_dim` |
| `none` | `PlaceholderLayer` | Identity bypass, `post_latent_dim = enc_hid` | None | `enc_hid` (1024) |

Sources: [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L54-L70), [latent/autoencoders.py](brainbeacon/bbcellformer/latent/autoencoders.py#L9-L74), [latent/autoencoders.py](brainbeacon/bbcellformer/latent/autoencoders.py#L225-L339)

The GMVAE backend is the most structurally complex: its `InferenceNet` factorizes the posterior into a categorical assignment `q(y|x)` (Gumbel-Softmax with straight-through hard sampling available) and a cluster-conditioned Gaussian `q(z|y,x)`, with cluster priors `p(z|y)` parameterized by `y_mu`/`y_var` heads. Its `unlabeled_loss` floors each variational term at `lamda` (mirroring the VAE free-bits idea) and weights them by `w_li` and `w_en` — Stage 2 sets both to 5.0 with `num_clusters=16`, a configuration that encourages the latent space to organize around 16 soft cell-type clusters even though `gmvae` is not the released default.

Sources: [latent/autoencoders.py](brainbeacon/bbcellformer/latent/autoencoders.py#L119-L212), [latent/autoencoders.py](brainbeacon/bbcellformer/latent/autoencoders.py#L225-L339), [stage2_config.py](brainbeacon/configs/stage2_config.py#L27-L29)

### Plugin Layers: Adversarial and Contrastive

Two optional layers attach after the primary backend when their flags are enabled. `dar=True` appends `AdversarialLatentLayer`, which trains a small MLP discriminator to predict the batch label from latent dimensions `arange(post_latent_dim)`; the encoder receives the **negative** cross-entropy as its loss, while the discriminator is trained separately via `d_iter` on detached latents (and is excluded from the main optimizer through `nondisc_parameters`). `ecs=True` appends `ECSLatentLayer`, a pairwise cosine-similarity regularizer over the batch: positive similarities are pushed toward (not beyond) `ecs_threshold=0.6` via `mean(1 - (cos_sim - threshold)²)`, discouraging latent collapse. Both default to `False` in the released Stage 2 configuration.

Sources: [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L71-L77), [latent/adversarial.py](brainbeacon/bbcellformer/latent/adversarial.py#L48-L111), [latent/contrastive.py](brainbeacon/bbcellformer/latent/contrastive.py#L6-L26)

> [!TIP]
> Because `d_train` walks `LatentModel.layers` and calls `d_iter` on every layer with `is_adversarial=True`, the discriminator update is driven by the model's own forward call (`d_iter=True` argument), not by a separate training loop — latents reaching the discriminator are always detached, so the generator gradient flows only through the `-F.cross_entropy` term returned during the generator step.

Sources: [latent/__init__.py](brainbeacon/bbcellformer/latent/__init__.py#L69-L74), [latent/adversarial.py](brainbeacon/bbcellformer/latent/adversarial.py#L87-L111), [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L157-L158)

## The Reconstruction Decoder: NBMLPDecoder

With `dec_mod='nbmlp'`, `setup_decoder` builds an `NBMLPDecoder` that maps the 512-d latent back to gene space (`out_dim=19374`). Its trunk is `dec_layers=2` blocks of `Linear → PReLU → Dropout → GroupNorm` (the `norm` config key), each block optionally augmented with **covariate embeddings**: learned embedding tables for `slice_cov`, `dataset_cov`, and `platform_cov` (capacity 3000/300/10 in Stage 2) are added to the hidden state scaled by `alpha_cov`. When a covariate key is absent at inference, the layer substitutes the **mean embedding** over the entire table (detached, re-normed and re-activated), so the decoder degrades gracefully to covariate-agnostic prediction.

Sources: [decoder/zinb.py](brainbeacon/bbcellformer/decoder/zinb.py#L123-L188), [decoder/__init__.py](brainbeacon/bbcellformer/decoder/__init__.py#L19-L29), [stage2_config.py](brainbeacon/configs/stage2_config.py#L56-L60)

The output head is an `NB` (negative binomial) module producing two parameter tensors per cell-gene pair:

| Output | Activation | Range | Role |
|---|---|---|---|
| `mean` | `MeanAct(softmax=False)`: `clamp(exp(x), 1e-5, 1e6)` | `[1e-5, 1e6]` | NB mean rate, later rescaled by library size |
| `disp` | `DispAct`: `clamp(exp(x), 1e-4, 1e4)` applied to a **per-gene learnable parameter** (`disp='gene'`, shared across cells) | `[1e-4, 1e4]` | NB dispersion (inverse of concentration) |

The decoder returns `{mean, disp, recon: mean, latent: h}` — the `recon` alias exists so that the MSE-based `ReconstructionLoss` can consume the same decoder, and `latent` echoes `z` for inspection.

Sources: [decoder/zinb.py](brainbeacon/bbcellformer/decoder/zinb.py#L77-L120), [decoder/zinb.py](brainbeacon/bbcellformer/decoder/zinb.py#L186-L188)

## The Reconstruction Objective Family

The `Objectives` registry (`create_objective`) dispatches five loss types, all sharing the same `(out_dict, x_dict)` interface so they are swappable without touching the model:

```mermaid
flowchart LR
    REG["Objectives registry<br/>create_objective"] --> RECON["recon<br/>MSE on masked genes<br/>ReconstructionLoss"]
    REG --> ZINB["zinb<br/>Zero-inflated NB likelihood<br/>ZINBReconstructionLoss"]
    REG --> NB["nb<br/>NB likelihood + DAE branch<br/>NBReconstructionLoss"]
    REG --> DEN["denoise<br/>NBDenoisingLoss"]
    REG --> IMP["imputation<br/>NBImputationLoss"]
    SEL["Stage 2 selection"] -.-> NB
```

Sources: [objective/__init__.py](brainbeacon/bbcellformer/objective/__init__.py#L5-L17), [objective/__init__.py](brainbeacon/bbcellformer/objective/__init__.py#L19-L37)

| Type | Class | Statistical model | Cell / gene selection | Distinctive behavior |
|---|---|---|---|---|
| `recon` | `ReconstructionLoss` | MSE on size-factor-scaled values | `pred = size_factor × recon × input_mask`, indexed by `gene_mask`; cells with zero masked tokens dropped | Optional `lib_size` rescale and `log1p` on the target |
| `zinb` | `ZINBReconstructionLoss` | Zero-inflated NB with dropout probability `pi` | Boolean indexing by `input_mask` | Expects a `pi` head; optional ridge penalty `λ‖pi‖²` on dropout probability |
| `nb` | `NBReconstructionLoss` | NB log-likelihood | Only cells with `input_mask.sum(1) > 0` | **DAE branch**: when `dae=True` and training, adds an auxiliary NB term reconstructing the masked entries themselves |
| `denoise` | `NBDenoisingLoss` | NB log-likelihood | Targets `x_dict['label']` | Denoising against a clean reference tensor |
| `imputation` | `NBImputationLoss` | NB log-likelihood | Indexed by `gene_mask`, falls back to `arange` if missing | Size factor computed as `truth.sum / mean.sum` |

Sources: [objective/zinb.py](brainbeacon/bbcellformer/objective/zinb.py#L7-L57), [objective/zinb.py](brainbeacon/bbcellformer/objective/zinb.py#L122-L159), [objective/autoencoder.py](brainbeacon/bbcellformer/objective/autoencoder.py#L4-L26)

### Anatomy of NBReconstructionLoss (the Stage 2 Default)

The `nb` objective computes a full negative-binomial log-likelihood in three steps. **Step 1 — selection:** ground truth is the dense `x_seq`; the decoder's `mean`/`disp` are re-indexed to `input_gene_mask` (the gene subset present in this input context), and the loss is restricted to `masked_nodes` — cells containing at least one masked token, so unmasked cells contribute nothing. **Step 2 — library-size matching:** predicted means are rescaled per cell, `mean ← mean / mean.sum(1) × truth.sum(1)`, aligning predicted total expression with the observed library size before likelihood evaluation; the rescaled prediction is stored as `out_dict['pred']`. **Step 3 — NB likelihood:** the log-probability decomposes into gamma-function terms `t1 = lgamma(disp) + lgamma(x+1) − lgamma(x+disp)` and mean/dispersion terms `t2 = (disp+x)·log(1 + mean/disp) + x·(log disp − log mean)`, summed over genes and averaged over cells.

Sources: [objective/zinb.py](brainbeacon/bbcellformer/objective/zinb.py#L122-L159)

The **DAE (denoising autoencoder) branch** is the distinguishing feature: when `self.dae=True` during training, an identical NB likelihood is computed additionally on the masked entries themselves (`truth × input_mask` vs. `mean × input_mask`, restricted to masked cells) and added to the main term. This dual supervision teaches the decoder both to model the full expression profile and to explicitly recover the values hidden by the masking strategy — connecting this page directly to the masking design documented in [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling).

> [!TIP]
> Wiring nuance: `stage2_config` sets both `objective: 'nb'` and `dae: True`, but in `OmicsFormer.__init__` an explicit `objective` kwarg constructs `Objectives([{'type': kwargs['objective']}])` **without** forwarding `dae` (`cellformer.py#L86-L87`), so `NBReconstructionLoss` receives its class default `dae=False`. The `dae` flag is only forwarded through the fallback path that infers the objective from the decoder name (`if 'nb' in dec_mod: Objectives([{'type': 'nb', 'dae': dae}])`, `cellformer.py#L89-L90`). Confirm against your training entry point which path actually executes.

Sources: [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L84-L92), [objective/zinb.py](brainbeacon/bbcellformer/objective/zinb.py#L125-L147), [stage2_config.py](brainbeacon/configs/stage2_config.py#L13-L14)

## Total Loss Composition in OmicsFormer.forward

The forward pass assembles the training signal in a fixed order. After the encoder (and, in `hidden` mask mode, the BrainBeacon-embedding-driven hidden branch) produces `h`, it is normalized by `PreLatentNorm`, passed through `LatentModel` to obtain `z` and the accumulated `latent_loss`, then decoded. In the decoder path the total loss is simply:

```
loss = latent_loss + self.objective(out_dict, x_dict)
```

with both components reported separately for monitoring: `out_dict['latent_loss']` (KL and any plugin losses) and `out_dict['target_loss']` (reconstruction), the latter computed as `loss.item() - latent_loss`. When `head_type` is configured instead, the head's task loss replaces the reconstruction term while the latent stack (and its KL cost) still runs identically.

Sources: [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L150-L171)

The `d_iter=True` forward mode short-circuits all of the above and returns only the discriminator update loss from `LatentModel.d_train`, implementing the alternating optimization schedule for `dar` configurations: one generator step per normal forward, one discriminator step per `d_iter` forward.

Sources: [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L157-L158), [latent/__init__.py](brainbeacon/bbcellformer/latent/__init__.py#L69-L74)

## Configuration Reference

The released Stage 2 settings relevant to this page (see [Configuration System Reference](19-configuration-system-reference) for the general mechanism):

| Key | Value | Effect on latent/reconstruction |
|---|---|---|
| `latent_mod` | `vae` | Selects `VAELatentLayer` |
| `enc_hid` | `1024` | Input width to `hid_2mu` / `hid_2sigma` |
| `post_latent_dim` | `512` | Latent code width `z`; decoder input |
| `lamda` | `5.0` | Forwarded to GMVAE floor only (VAE uses default `1.0`) |
| `dec_mod` / `dec_hid` / `dec_layers` | `nbmlp` / `1024` / `2` | NB decoder trunk shape |
| `objective` | `nb` | Selects `NBReconstructionLoss` |
| `out_dim` | `19374` | Gene-space output width |
| `dae` | `True` | DAE masked-entry branch flag (see wiring nuance above) |
| `dsbn` | `False` | `PreLatentNorm` = `LayerNorm` |
| `dar` / `ecs` | `False` / `False` | Adversarial and contrastive plugins disabled |
| `norm` | `groupnorm` | Decoder trunk normalization |
| `num_clusters` / `w_li` / `w_en` | `16` / `5.0` / `5.0` | GMVAE-only mixture capacity and loss weights |
| `covariate_fields` | slice / dataset / platform | Decoder covariate embedding sources |

Sources: [stage2_config.py](brainbeacon/configs/stage2_config.py#L1-L70)

The companion JSON (`cellformer.config.json`) carries the identical latent block (`latent_mod: vae`, `post_latent_dim: 512`, `dec_mod: nbmlp`) but with the pretraining-scale covariate capacities `batch_num=12596`, `dataset_num=484`, `platform_num=5`, illustrating that latent and decoder settings are invariant across pretraining datasets while only covariate table sizes scale.

Sources: [cellformer.config.json](brainbeacon/configs/cellformer.config.json#L6-L13), [cellformer.config.json](brainbeacon/configs/cellformer.config.json#L38-L40)

## Key Takeaways

The Stage 2 latent bottleneck is a **token-wise Gaussian VAE** whose stochasticity is confined to training: warmup plus a free-bits floor mean the KL term is frequently inactive early on, making the architecture behave as a deterministic autoencoder with an optional prior pressure valve. All reconstruction signal flows through a library-size-normalized negative-binomial likelihood restricted to masked cells, with an optional DAE branch supervising masked entries directly. The backend/plugin/objective registries (`latent_mod`, `dar`/`ecs`, `objective`) are all string-dispatched, so ablations require only config edits — no model surgery.

Suggested reading order around this page: upstream context in [OmicsFormer Encoder and Flowformer Layers](10-omicsformer-encoder-and-flowformer-layers), the masking that defines which cells enter the `nb` loss in [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling), how `z = mu` is consumed downstream in [Cell and Gene Embedding Pipelines](13-cell-and-gene-embedding-pipelines) and [Pooling and Readout Strategies](14-pooling-and-readout-strategies), and how label-transfer heads reuse this latent in [Cell Label Transfer Methods](15-cell-label-transfer-methods).
