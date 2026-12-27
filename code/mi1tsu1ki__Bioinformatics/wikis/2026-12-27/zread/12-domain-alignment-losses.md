

Cross-platform single-cell data carries systematic batch effects: sequencing depth, platform chemistry, and donor-specific artifacts dominate the raw expression geometry. The scBridge-FM loss suite is designed so that the model learns a shared **latent space in which biological signal survives while platform signal is erased**. This page documents the complete loss inventory — from the Stage-1 self-supervised pair (masked reconstruction + InfoNCE) to the three Stage-2 cross-platform alignment mechanisms (Deep CORAL, multi-kernel RBF-MMD, and DANN with gradient reversal) — with exact implementation details, gradient paths, and the configuration surface that selects between them. The overall two-stage training orchestration is covered in [Two-Stage Pretraining Strategy](11-two-stage-pretraining-strategy); here we dissect the loss functions themselves.

Sources: [losses.py](src/scbridge_fm/losses.py#L1-L2), [train.py](src/scbridge_fm/train.py#L1-L1)

## Loss Taxonomy and Module Layout

All loss functions live in a single pure-functional module, `losses.py`, deliberately free of any `nn.Module` state: each function consumes tensors and returns a scalar (optionally paired with a stats dict), making them trivially composable inside AMP contexts. The suite splits cleanly by training stage — two self-supervised objectives for Stage-1 pretraining, and three interchangeable alignment objectives plus a class-balancing helper for Stage-2 fine-tuning. Only the alignment family is adversarial-or-statistical in nature; the supervised weighting helper (`build_class_weights`) is documented separately in [Rare Subtype Class Balancing](13-rare-subtype-class-balancing) and only touched here where it interacts inside the same combined loss.

```mermaid
flowchart TD
    A["scBridge-FM Loss Suite<br/>(losses.py, pure functions)"] --> B["Stage-1: Self-Supervised"]
    A --> C["Stage-2: Cross-Platform Alignment"]
    B --> B1["masked_gene_reconstruction_loss<br/>weighted MSE + 0.15·(1−Pearson r)"]
    B --> B2["info_nce_contrastive_loss<br/>symmetric NT-Xent, τ=0.15"]
    C --> D["Statistical Distribution Matching<br/>(no extra parameters)"]
    C --> E["Adversarial Alignment<br/>(learned domain critic)"]
    D --> D1["coral_alignment_loss<br/>mean + covariance vs global moments"]
    D --> D2["rbf_mmd_alignment_loss<br/>4-bandwidth RBF kernel MMD"]
    E --> E1["DANN + grad_reverse<br/>scheduled λ ramp in train loop"]
```

The three Stage-2 mechanisms are **mutually exclusive per run** — selected by a single string parameter, not combined — because they represent different trade-offs between statistical power, parameter cost, and training stability.

Sources: [losses.py](src/scbridge_fm/losses.py#L10-L124), [train.py](src/scbridge_fm/train.py#L21-L27)

## Stage-1 Objectives: Reconstruction Plus Contrastive Regularization

Stage-1 pretraining optimizes a two-term composite on unlabeled organ corpus cells. The primary term, `masked_gene_reconstruction_loss`, computes an MSE restricted to masked gene tokens with a **2× weight boost on expressed targets** (`targ_m > 1e-6` receives `nonzero_weight=2.0`), then adds a global Pearson correlation regularizer: `loss = mse + 0.15 * (1.0 − corr)`. This forces the model to recover both absolute expression magnitude (MSE) and relative within-batch expression profile shape (correlation) — the two views of a cell's transcriptome that platform normalization most often distorts.

The secondary term is `info_nce_contrastive_loss`, a **symmetric NT-Xent** objective computed between two independently masked views of the same cells. The implementation L2-normalizes both projections, builds a `bsz × bsz` cosine-similarity logits matrix scaled by `temperature=0.15`, and averages cross-entropy in both directions (`loss_12` and `loss_21`), which is what makes it *symmetric* — each cell must recognize its dropout-perturbed twin against the rest of the batch in both query/key orders. Guard clauses return a graph-connected zero (`z.sum() * 0.0`) when a batch has fewer than 2 cells or when no batch contributes ≥4 cells in the alignment losses, preserving gradient flow without contributing signal.

```python
# train.py — composite Stage-1 loss (per step)
mask1 = _sample_gene_mask(xb, mask_ratio=mask_ratio, valid_mask=vmask)
out1  = model.forward_pretrain(xb, mask=mask1)
loss_mgm, mgm_stats = masked_gene_reconstruction_loss(out1["pred_expr"], xb, mask1)
mask2  = _sample_gene_mask(xb_h, ...)          # second view, half-batch
out2   = model.forward_pretrain(xb_h, mask=mask2)
loss_c = info_nce_contrastive_loss(out1["proj"][:half], out2["proj"], temperature=0.15)
loss   = 0.65 * loss_mgm + 0.35 * loss_mgm2 + contrastive_weight * loss_c
```

Note the deliberate asymmetry: the contrastive term runs on a **half-batch** (`half = max(xb.shape[0] // 2, 2)`) to bound the quadratic cost of the similarity matrix, while full-batch reconstruction is preserved. The contrastive head itself is a dedicated 2-layer MLP (`contrastive_proj`, `d_model → d_model → 128`) distinct from the raw cell embedding — a standard practice to avoid representational collapse of the backbone toward contrastive invariance.

Sources: [losses.py](src/scbridge_fm/losses.py#L10-L50), [train.py](src/scbridge_fm/train.py#L247-L264), [model.py](src/scbridge_fm/model.py#L339-L343), [model.py](src/scbridge_fm/model.py#L421-L433)

## Deep CORAL: Moment Matching Against a Global Consensus

`coral_alignment_loss` implements a **multi-batch generalization of Deep CORAL**. Instead of pairwise source-target moment matching, it computes per-batch mean vectors and covariance matrices, then penalizes each batch's deviation from the *consensus* moments pooled across all batches:

- `mean_loss` = mean over batches of squared distance between batch mean and global mean
- `cov_loss` = mean over batches of `(C_b − C_global)` Frobenius-norm², normalized by `4·dim²`

The `4·dim²` divisor rescales the covariance term into the same magnitude regime as the mean term, keeping the composite loss scale-stable across model tiers whose `d_model` ranges from 128 (`light`) to 384 (`large`). Two robustness guards matter in practice: batches with fewer than 4 cells are skipped (an unbiased covariance estimate needs at least a handful of samples), and fewer than 2 valid batches short-circuits to a zero-valued, gradient-connected tensor. Because CORAL requires only first- and second-order moments, it adds **zero parameters** and its gradient path to the encoder is direct — the encoder simply minimizes the moment gaps.

Sources: [losses.py](src/scbridge_fm/losses.py#L53-L82), [configs.py](src/scbridge_fm/configs.py#L24-L64)

## Multi-Kernel RBF-MMD: Non-Parametric Two-Sample Testing

Where CORAL matches only moments, `rbf_mmd_alignment_loss` measures the full distributional gap via Maximum Mean Discrepancy in a reproducing kernel Hilbert space. The implementation:

1. **L2-normalizes** all embeddings to the unit hypersphere, so the RBF kernel `exp(−‖x−y‖²/2σ²)` operates on chord distances in a bounded geometry.
2. Computes squared pairwise distances (`torch.cdist(...).pow(2)`) within-source, within-target, and cross.
3. Averages MMD over **four bandwidths** — `sigmas = (0.25, 0.5, 1.0, 2.0)` — which is critical: a single bandwidth is blind to discrepancies at scales far from σ, while the multi-kernel sum detects both fine-grained local structure mismatch and coarse global shift.
4. Sums MMD over **all batch pairs** (i < j) and divides by the pair count, generalizing beyond binary source/target to any number of sequencing batches.

The trade-off against CORAL is computational: MMD is **O(n²)** in the combined batch size per kernel (×4 kernels), and the distance matrices are materialized explicitly. On the `large` tier's batch size of 32 this is negligible; the guard requiring ≥4 cells per group and the ≥2-group short-circuit mirror CORAL's robustness guards exactly.

Sources: [losses.py](src/scbridge_fm/losses.py#L85-L113)

## DANN: Adversarial Alignment via Gradient Reversal

The third mechanism is Domain-Adversarial Neural Network training, and its supporting machinery lives in `model.py` rather than `losses.py`. The core primitive is a custom autograd function whose backward pass multiplies the incoming gradient by `−λ`:

```python
class _GradReverseFn(torch.autograd.Function):
    @staticmethod
    def backward(ctx, grad_output):
        return -ctx.lambd * grad_output, None
```

When `alignment_mode == "dann"`, the fine-tune builder calls `model.set_domain_discriminator(2)` — an MLP `d_model → d_model/2 → GELU → Dropout(0.1) → n_batches` — that attempts to classify which platform a cell embedding came from. The encoder receives the **reversed** gradient of the domain-classification loss, so minimizing the combined objective makes the discriminator better at its job while making the encoder worse at being predictable: the two networks play a minimax game, and the encoder's only escape is to make embeddings platform-indistinguishable. The discriminator is auto-instantiated whenever `cfg.n_batches > 1`, but its forward output stays `None` unless both `domain_disc` exists and `grl_lambda > 0.0` — a design that keeps the adversarial branch cost-free in CORAL/MMD runs.

The **λ schedule** is the stability mechanism. GRL from step zero is notoriously unstable, so the ramp is linear:

```python
grl_lambda = min(1.0, ep / max(epochs * 0.5, 1.0)) if alignment_mode == "dann" else 0.0
```

Adversarial pressure is zero in the first half of training (letting the classifier and encoder stabilize on biological signal), then ramps to full strength exactly at the halfway point of the epoch budget.

> [!TIP]
> The domain branch is **inert by default**: `forward_classify` returns `domain_logits=None` unless `grl_lambda > 0.0` *and* the discriminator was explicitly attached. During LoRA fine-tuning (`finetune_mode="lora"`), `apply_lora_to_backbone` re-enables gradients on `domain_disc` parameters, so DANN remains usable even when the entire transformer backbone is frozen — the adversary and the classifier stay trainable alongside the rank-8 adapters.

Sources: [model.py](src/scbridge_fm/model.py#L281-L293), [model.py](src/scbridge_fm/model.py#L350-L352), [model.py](src/scbridge_fm/model.py#L379-L386), [model.py](src/scbridge_fm/model.py#L452-L454), [model.py](src/scbridge_fm/model.py#L480-L486), [train.py](src/scbridge_fm/train.py#L466-L468), [train.py](src/scbridge_fm/train.py#L579)

## Stage-2 Integration: The Combined Fine-Tuning Step

Inside `finetune_cross_platform`, every mechanism plugs into one data flow. Each step draws a labeled source batch and a separate **unlabeled target batch** from a dedicated `tgt_loader` (sized at half the source batch, floor 8, drawn from `split.x_test`). Critically, the target stream carries *no labels* — this is unsupervised domain adaptation with zero target-label leakage, and target supervision is only ever accessed later through the standard held-out test evaluation.

```mermaid
flowchart LR
    S["Source batch (x_s, y_s)<br/>labeled"] --> F1["forward_classify"]
    T["Target batch (x_t)<br/>unlabeled"] --> F2["forward_classify"]
    F1 --> LS["CE loss<br/>class weights + ls=0.03"]
    F1 --> Z1["cell_emb (source)"]
    F2 --> Z2["cell_emb (target)"]
    Z1 --> ZC["concat → z_comb<br/>dom_ids = [0…, 1…]"]
    Z2 --> ZC
    ZC --> SW{"alignment_mode"}
    SW -- "coral" --> L1["coral_alignment_loss"]
    SW -- "mmd" --> L2["rbf_mmd_alignment_loss"]
    SW -- "dann" --> L3["domain CE through GRL<br/>(discriminator logits)"]
    L1 --> W["× align_weight = 0.12"]
    L2 --> W
    L3 --> W
    LS --> TOT["(loss_cls + 0.12·loss_align) / grad_accum"]
    W --> TOT
```

The composite update rule is `loss = (loss_cls + align_weight * loss_align) / grad_accum` with `align_weight=0.12` — a deliberately conservative multiplier that keeps alignment as a *regularizer* rather than a co-equal objective, preventing the encoder from sacrificing cell-type separability for domain invariance. The domain identifiers fed to the statistical losses are synthetic (0 for source, 1 for target), constructed per-step from batch shapes rather than read from dataset metadata.

The alignment quality itself is then audited post-training: final embeddings from validation and test splits are concatenated and passed to `compute_batch_bio_metrics`, an scIB-style batch-versus-biology trade-off evaluation. When dataset metadata collapses train/test into a single batch string, the evaluation fabricates true source/target identifiers (0s for validation, 1s for test) so the mixing score always measures the actual adaptation boundary. The resulting batch-mixing and bio-conservation metrics land in the run summary alongside `alignment_mode` for cross-mode comparison in ablations.

> [!TIP]
> The target loader iterates on an **independent cycle** (`tgt_iter` re-initialized on `StopIteration`) with its own smaller batch size. This decouples source/target batch counts — source and target never need equal step counts, and the alignment loss sees fresh target cells even when the target cohort is much smaller than the reference cohort (e.g., the Multiple Sclerosis query set at ~47MB against the larger myeloid reference).

Sources: [train.py](src/scbridge_fm/train.py#L421-L441), [train.py](src/scbridge_fm/train.py#L518-L531), [train.py](src/scbridge_fm/train.py#L582-L616), [train.py](src/scbridge_fm/train.py#L695-L703), [train.py](src/scbridge_fm/train.py#L705-L724), [interpret.py](src/scbridge_fm/interpret.py#L20-L20)

## Mechanism Comparison and Configuration Surface

The three alignment modes are not interchangeable in cost or inductive bias, and the choice is a single keyword in the `finetune_cross_platform` signature (`alignment_mode: "none" | "coral" | "mmd" | "dann"`, default `"coral"`). Notably, the CLI does not surface this knob — alignment is configured programmatically at the training-engine boundary, keeping inference-time behavior (where alignment is irrelevant, as `forward_classify` runs with `grl_lambda=0.0` by default) completely mode-agnostic.

| Mode | Statistical signal | Extra parameters | Gradient path to encoder | Quadratic cost | Robustness guards |
|---|---|---|---|---|---|
| `none` | — | none | none | none | target loader disabled |
| `coral` | 1st + 2nd moments vs consensus | none | direct minimization | dim² covariance (linear in n) | skip batches <4 cells |
| `mmd` | full distribution via RKHS kernels | none | direct minimization | O(n²) × 4 kernels | skip groups <4 cells |
| `dann` | learned domain predictability | `domain_disc` MLP (D→D/2→K) | reversed via `−λ·grad`, λ ramps 0→1 | linear | needs ≥1 target cell/step |

| Hyperparameter | Default | Defined at | Role |
|---|---|---|---|
| `alignment_mode` | `"coral"` | train.py L428 | selects Stage-2 mechanism |
| `align_weight` | `0.12` | train.py L429 | alignment loss multiplier |
| `contrastive_weight` | `0.20` | train.py L134 | Stage-1 InfoNCE multiplier |
| `temperature` | `0.15` | losses.py L38 | NT-Xent logit sharpness |
| `nonzero_weight` | `2.0` | losses.py L14 | MSE boost on expressed genes |
| correlation coefficient | `0.15` | losses.py L31 | Pearson term in reconstruction |
| MMD bandwidths | `(0.25, 0.5, 1.0, 2.0)` | losses.py L96 | RBF kernel scale sweep |
| `grl_lambda` ramp | `min(1, ep / (epochs·0.5))` | train.py L579 | adversarial warm-up schedule |
| view mixing weights | `0.65 / 0.35 / 0.20` | train.py L261 | full-view MGM, half-view MGM, InfoNCE |

Every run's chosen mode and full loss configuration are serialized into the checkpoint payload (`alignment_mode`, `finetune_mode`, `use_class_balanced`, `label_fraction`), so any fine-tuned artifact carries a complete record of which alignment objective shaped its latent space — a prerequisite for the controlled re-runs documented in [Ablation and Scaling Studies](16-ablation-and-scaling-studies) and for interpreting the batch-mixing scores in [Cross-Cohort Boundary Analysis](17-cross-cohort-boundary-analysis).

Sources: [train.py](src/scbridge_fm/train.py#L426-L436), [train.py](src/scbridge_fm/train.py#L726-L743), [cli.py](src/scbridge_fm/cli.py#L24-L48), [model.py](src/scbridge_fm/model.py#L435-L441)

## Where This Fits and What to Read Next

The alignment losses sit at the pivot point of the system: they consume the `cell_emb` produced by the encoder documented in [BioGraph-ISAB Linear Attention](7-biograph-isab-linear-attention) and [Gene Tokenization and Rank Encoding](8-gene-tokenization-and-rank-encoding), they are exercised by the orchestration described in [Two-Stage Pretraining Strategy](11-two-stage-pretraining-strategy), and they co-exist in the same combined loss with the rare-subtype weighting of [Rare Subtype Class Balancing](13-rare-subtype-class-balancing). To see how these objectives perform head-to-head — including which alignment mode wins on the batch-vs-bio trade-off — continue to [Ablation and Scaling Studies](16-ablation-and-scaling-studies), then examine how the aligned embeddings are audited at cohort boundaries in [Cross-Cohort Boundary Analysis](17-cross-cohort-boundary-analysis). For the training-loop mechanics that make long alignment runs resumable mid-epoch, see [Resumable Budget Training](14-resumable-budget-training).