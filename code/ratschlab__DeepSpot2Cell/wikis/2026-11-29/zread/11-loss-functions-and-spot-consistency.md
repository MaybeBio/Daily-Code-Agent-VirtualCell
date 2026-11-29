

This page explains how DeepSpot2Cell turns spot-level expression supervision into per-cell prediction capability. It covers the four selectable main loss functions in `deepspot2cell/loss.py`, the auxiliary **spot consistency loss** that constrains the per-cell decomposition, the `predict_then_sum` aggregation variant that shares its additivity principle, and the validation metrics that expose all of these signals during training. All loss wiring is confined to two modules — `loss.py` (pure functions) and the `DeepSpot2Cell` LightningModule (`model.py`) — with no loss logic in the training script itself.

## Why Spot-Level Supervision Needs a Consistency Constraint

DeepSpot2Cell is trained on Visium patches where the only available targets are **spot-level expression vectors** — per-cell ground truth exists only in held-out Xenium test data used for evaluation. During the forward pass, the model aggregates many per-cell feature vectors into a single spot prediction, which means the mapping from cells to spot counts is **underdetermined**: infinitely many per-cell allocations sum to the same spot vector, and a standard spot-level loss alone provides no gradient signal about which allocation is correct. The auxiliary spot consistency loss closes this gap by additionally requiring that the *individual* per-cell Rho outputs — summed in linear space — reconstruct the spot target, thereby injecting an implicit decomposition prior that makes downstream single-cell inference meaningful. This is the training-side counterpart of the problem framing described in [Virtual Single-Cell ST Problem](6-virtual-single-cell-st-problem).

Sources: [loss.py](deepspot2cell/loss.py#L33-L55), [training.example.yaml](configs/training.example.yaml#L48-L56), [model.py](deepspot2cell/model.py#L488-L496)

## The Loss Function Inventory

`loss.py` defines eight callable building blocks, of which five are wired into the LightningModule, two serve auxiliary purposes, and one (`wmse`) is currently defined but not imported by `model.py` or referenced anywhere in `scripts/train.py` — it exists as an experimental weighted-MSE variant where gene `j` is weighted by `1/rank_j^power` (normalized so weights sum to `n_genes`, with `upweight_hvg=True` inverting ranks to favor highly variable genes).

| Function | Kind | Definition | Status in training |
|---|---|---|---|
| `mse` | main loss | `F.mse_loss` | Default (`loss_type: mse`) |
| `pearsonr` | correlation term | mean over genes of `1 − Pearson r` | Composed into hybrids only |
| `pearson_mse` | main loss | `pearsonr + mse` | Selectable |
| `huber` | main loss | `F.huber_loss(delta)` | Selectable |
| `pearson_huber` | main loss | `pearsonr + huber(delta)` | Selectable |
| `spot_consistency_loss` | auxiliary loss | MSE of reconstructed spot from per-cell Rho sum | Enabled via `aux_loss_weight > 0` |
| `wmse` | main loss (class) | rank-weighted MSE | **Not wired** (not imported) |
| `safe_pearson` | metric helper | torchmetrics Pearson + `nan_to_num(0)` | Validation metrics only |

Sources: [loss.py](deepspot2cell/loss.py#L1-L85), [loss.py](deepspot2cell/loss.py#L58-L76), [model.py](deepspot2cell/model.py#L12-L19)

### Correlation Loss Mechanics

The `pearsonr` term centers predictions and targets along `dim=0` — the **spot dimension** — so it computes a separate Pearson correlation *per gene* across the spots in the batch, then penalizes the mean of `1 − r` over genes. The `eps=1e-8` guard inside the standard-deviation terms prevents division blowup for genes with (near-)zero variance in a batch, but note this makes the correlation term **batch-composition dependent**: rare genes with sparse expression across a small batch receive unstable correlation gradients. Both hybrid variants (`pearson_mse`, `pearson_huber`) sum their two terms with **equal, unweighted** contribution — there is no tunable correlation weight — so choosing a hybrid implicitly doubles the pressure on distributional shape relative to point error. `Huber` variants accept a `delta` threshold (default `1.0`) bound at construction time via `functools.partial`, which is why the same `loss_fn` call site works for all four types.

Sources: [loss.py](deepspot2cell/loss.py#L9-L30), [model.py](deepspot2cell/model.py#L240-L244)

### Loss Selection Wiring

The LightningModule resolves `loss_type` once in `__init__` into a single `self.loss_fn` attribute; an unknown string raises `ValueError` immediately at model construction, not at first training step.

| Config value | Resolved callable | Extra hyperparameter |
|---|---|---|
| `"mse"` (default) | `mse` | — |
| `"pearson_mse"` | `pearson_mse` | — |
| `"huber"` | `partial(huber, delta=huber_delta)` | `huber_delta` (default `1.0`) |
| `"pearson_huber"` | `partial(pearson_huber, delta=huber_delta)` | `huber_delta` (default `1.0`) |

Sources: [model.py](deepspot2cell/model.py#L231-L248), [training.example.yaml](configs/training.example.yaml#L137-L143), [train.py](scripts/train.py#L238-L239)

## Anatomy of the Spot Consistency Loss

`spot_consistency_loss` receives the **pre-Rho per-cell features** `[B, C, concat_dim]` — the masked concatenation of cell Phi output, own-spot context Phi output, and mean neighbor context Phi output — together with the live Rho ensemble callable and the log-normalized spot target. It applies Rho **per cell independently** by flattening to `[B·C, d] → [B·C, G]`, re-masks padding cells, sums over the cell axis in **linear space** (Rho ends in `Softplus`, so outputs are non-negative counts and summation respects transcript additivity), applies `log1p` to match the normalization domain of the targets, and returns the MSE against `spot_true`. Because the input features were produced inside the autograd graph, gradients from this term flow back through the ensemble Rho *and* through Phi into the morphology-embedding processing — this is what reshapes individual cell representations, not just the aggregated output.

```mermaid
flowchart TB
    subgraph FWD["_forward_superspot (shared trunk)"]
        X["cell embeddings [B,C,D] × is_inside"] --> PHIC["Phi ensemble (cells)"]
        CTX["own spot + neighbor context"] --> PHIS["Phi ensemble (context)"]
        PHIC --> CAT["concat per-cell features<br/>[B, C, 3·phi2rho]"]
        PHIS --> CAT
        CAT --> M1["× cell mask"]
    end
    M1 -->|"standard path:<br/>pool (sum/mean) → Rho → log1p"| SPOT["spot_pred [B,G]"]
    M1 -->|"aux path:<br/>Rho per cell → Σ linear → log1p"| RECON["reconstructed_spot [B,G]"]
    ST["spot_true [B,G]<br/>log1p(CPM)"] --> MAIN["L_main: mse / pearson_mse /<br/>huber / pearson_huber"]
    ST --> AUX["L_aux: MSE"]
    SPOT --> MAIN
    RECON --> AUX
    MAIN --> TOT["total = L_main + λ · L_aux"]
    AUX --> TOT
```

Sources: [loss.py](deepspot2cell/loss.py#L33-L55), [model.py](deepspot2cell/model.py#L481-L486), [model.py](deepspot2cell/model.py#L113-L125)

> [!TIP]
> When `predict_then_sum=true` **and** `loss_type: mse` **and** `aux_loss_weight > 0` are combined, the auxiliary term computes exactly the same graph as the main loss (identical masking, ensemble, summation, and `log1p` sequence) — the total objective degenerates to `(1 + λ) · MSE` with no new constraint. This combination is only meaningful with a correlation-bearing main loss, where the two terms genuinely diverge.

## Total Objective and Gradient Flow

Both `training_step` and `validation_step` implement the same two-branch structure: when `aux_loss_weight > 0`, the forward pass is invoked with `return_cell_features=True` to obtain the masked per-cell features, and the total loss is `main_loss + aux_loss_weight * aux_loss`; otherwise the forward pass returns only the spot prediction and the main loss is used alone. Three implementation details deserve attention. First, the auxiliary branch re-applies `self._apply_rho` — the **full ensemble** (each member's output stacked and mean-averaged) — so consistency is enforced against the ensembled per-cell counts, mirroring the ensemble mean used in the main path. Second, masking is applied twice defensively: features are already zeroed by `mask.unsqueeze(-1)` before being returned, and `spot_consistency_loss` re-multiplies by the mask after per-cell prediction, making the term robust to any future refactor of the return contract. Third, the validation path clamps `spot_pred` at `min=0.0` (the training path does not), so `val_loss` is computed on non-negative predictions while `train_loss` is not — a subtle asymmetry if you compare the two curves directly. The weighting scalar `λ` (`aux_loss_weight`, default `0.0`, i.e. disabled) is passed straight from YAML through `build_model` in `train.py`, which itself contains no loss logic.

> [!TIP]
> Because `val_loss` is the *composite* `L_main + λ·L_aux`, early stopping and best-checkpoint selection (both defaulting to `monitor: val_loss`) optimize the combined objective — a decreasing `val_aux_loss` can mask a plateauing main term. If your goal is best spot prediction, switch the monitor to `val_spot_pearson` with `mode: max`, which the config explicitly suggests and the checkpoint callback inherits from the same `monitor` key.

Sources: [model.py](deepspot2cell/model.py#L526-L566), [model.py](deepspot2cell/model.py#L611-L652), [model.py](deepspot2cell/model.py#L515-L524), [training.example.yaml](configs/training.example.yaml#L173-L174), [train.py](scripts/train.py#L242-L245), [train.py](scripts/train.py#L268-L290)

## Aggregation Strategy Interaction: DeepSets Pooling vs Predict-then-Sum

The forward pass offers two aggregation strategies, and the consistency loss is deliberately **orthogonal to both** — it adds a second, additive reconstruction objective regardless of which forward path produced `spot_pred`. This design lets you keep the standard DeepSets forward (pool features *before* Rho, cheaper and more flexible) while still training the per-cell decomposition through the auxiliary branch.

| Pattern | Computation | Strengths | Trade-offs |
|---|---|---|---|
| Standard pooling (default) | pool cell features (sum/mean, optional LayerNorm) → Rho once → `log1p` | Fewer Rho evaluations per step (one call on `[B, 3·phi2rho]`); Rho sees pooled context; `mean` pooling normalizes for spot cell count | Rho output is not a per-cell count; decomposition is defined *only* through the aux loss |
| `predict_then_sum` | Rho per cell in linear space → sum → `log1p` | Physically correct transcript additivity — `log1p(Σ linear)` instead of the incorrect `log A + log B = log(A·B)`; per-cell outputs are directly interpretable counts | One Rho evaluation per cell per spot (`[B·C, G]` tensor); `pooling` and `pool_layer_norm` are ignored (a startup note is printed) |

The code comment in `_forward_superspot` makes the additivity argument explicit: because targets are `log1p`-transformed CPM counts, a per-cell-then-sum forward is the only variant whose output space matches the generative process of spot expression. When in doubt, the default `sum` pooling with an enabled aux loss approximates this behavior at lower cost, since both paths share the identical trunk up to the masking point.

Sources: [model.py](deepspot2cell/model.py#L485-L513), [model.py](deepspot2cell/model.py#L307-L314), [training.example.yaml](configs/training.example.yaml#L145-L153)

## Metrics and Monitoring Surface

Beyond the loss terms, the LightningModule accumulates predictions across epochs and logs correlation diagnostics via `safe_pearson`, which routes through `torchmetrics.functional.pearson_corrcoef` and zeroes out NaNs so that constant genes or empty spots cannot poison the batch mean. Spot-level metrics are always computed; cell-level metrics appear only when `cell_gt_available=True` (Xenium-style data), computed under `torch.no_grad()` by running `_forward_single_cell` per spot and splitting predictions into cells **inside** vs **outside** the spot boundary via `is_inside_spot`.

| Logged metric | Stage | Computation | Availability |
|---|---|---|---|
| `train_loss` / `val_loss` | per step, epoch-averaged | `L_main + λ·L_aux` | Always |
| `train_aux_loss` / `val_aux_loss` | per step, epoch-averaged | reconstruction MSE alone | Only when `λ > 0` |
| `val_spot_pearson` | epoch end | mean per-gene Pearson over all val spots | Always |
| `val_spot_spearman` | epoch end | mean per-gene Spearman, NaN-safe | Always |
| `train/val_cell_inside_pearson` | epoch end | Pearson on cells inside spots | `cell_gt_available=True` |
| `train/val_cell_outside_pearson` | epoch end | Pearson on cells outside spots | `cell_gt_available=True` |

The inside/outside split is the practical readout of whether the consistency constraint is working: with `λ > 0`, `val_cell_inside_pearson` should improve as the decomposition prior takes effect, while outside-cell behavior remains deliberately unconstrained by spot supervision.

Sources: [model.py](deepspot2cell/model.py#L696-L756), [loss.py](deepspot2cell/loss.py#L79-L85), [model.py](deepspot2cell/model.py#L569-L608)

## Configuration Reference

All loss-related knobs live under the `model:` block of the training YAML and map one-to-one onto `DeepSpot2Cell.__init__` parameters.

| Key | Default | Effect |
|---|---|---|
| `loss_type` | `mse` | Main loss selection (`mse` / `pearson_mse` / `huber` / `pearson_huber`) |
| `huber_delta` | `1.0` | Huber transition threshold; ignored by MSE variants |
| `aux_loss_weight` | `0.0` | λ for spot consistency; `0.0` disables the aux branch entirely (no `return_cell_features` overhead) |
| `pooling` | `sum` | Feature pooling before Rho (`sum`/`mean`); ignored under `predict_then_sum` |
| `pool_layer_norm` | `false` | LayerNorm after pooling, before Rho; ignored under `predict_then_sum` |
| `predict_then_sum` | `false` | Per-cell Rho → linear sum → `log1p` forward aggregation |

Sources: [training.example.yaml](configs/training.example.yaml#L137-L174), [train.py](scripts/train.py#L238-L245), [model.py](deepspot2cell/model.py#L200-L215)

## Key Takeaways and Where to Go Next

The loss system is a clean separation of concerns: `loss.py` supplies pure, stateless functions plus one stateful weighted variant, the LightningModule owns selection and composition, and the training script only forwards YAML scalars. The central design insight is that **spot consistency is an auxiliary objective layered on a shared trunk**, not a separate model — one `λ` away from spot-only training, and structurally compatible with either aggregation strategy. To understand where the per-cell features entering these losses come from, continue with [DeepSet Phi-Rho Ensemble Design](8-deepset-phi-rho-ensemble-design) and [Cell Attention and Positional Encoding](9-cell-attention-and-positional-encoding); for the target-side normalization that `log1p` reconstruction assumes, see [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence). How these losses behave across epochs, checkpointing, and early stopping is covered in [Lightning Training Workflow](17-lightning-training-workflow), and the full YAML surface in [Configuration Reference](20-configuration-reference).
