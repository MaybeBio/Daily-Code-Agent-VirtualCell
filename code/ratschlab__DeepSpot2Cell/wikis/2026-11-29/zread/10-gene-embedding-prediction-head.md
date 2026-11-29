

This page documents the gene-conditioned output head of DeepSpot2Cell — the `GeneProjectionHead` module that replaces the flat `Rho` regressor when per-gene embeddings are supplied. It covers the bilinear scoring mechanism, ensemble integration, checkpoint serialization behavior, and the panel-agnostic inference workflow it enables. We assume familiarity with the Phi–Rho ensemble from [DeepSet Phi-Rho Ensemble Design](8-deepset-phi-rho-ensemble-design).

## Position in the Output Pipeline

The prediction head is the final trainable stage of the forward pass. Upstream, per-cell Phi features are concatenated with two broadcast context vectors — the spot's own patch embedding and the mean neighbor-context embedding — producing a tensor of width `phi2rho_size * mult` where `mult = 3` is a fixed constant ([model.py](deepspot2cell/model.py#L269), [model.py](deepspot2cell/model.py#L481-L483)). The head then consumes either this per-cell tensor (predict-then-sum mode) or its pooled reduction (standard DeepSets mode), emits **linear-space** transcript counts of width `N_genes`, and the caller applies `log1p` to produce log-normalized predictions ([model.py](deepspot2cell/model.py#L488-L509)).

The following data flow shows the head's position, with tensor shapes at each hop (prerequisite: `phi2rho_size` is the hidden width of the Phi/Rho MLPs, default 512):

```mermaid
flowchart TB
    subgraph HeadInputs["Head inputs"]
        A["Pooled / per-cell state<br/>[*, 3 × phi2rho_size]"]
        B["gene_embs buffer<br/>[N_genes, gene_emb_dim]"]
    end
    subgraph GPH["GeneProjectionHead (one member)"]
        C["cell_proj MLP<br/>1536 → 256 → 256"]
        D["gene_proj Linear<br/>gene_emb_dim → 256 (no bias)"]
        E["score = cell_proj @ gene_projᵀ + bias<br/>output = softplus(score)"]
    end
    subgraph Agg["Ensemble aggregation"]
        F["mean over n_ensemble_rho members<br/>[*, N_genes] linear counts"]
    end
    G["log1p (applied by caller)"]
    A --> C
    B --> D
    C --> E
    D --> E
    E --> F
    F --> G
    G --> H["Log-space spot/cell predictions"]
```

Sources: [model.py](deepspot2cell/model.py#L269), [model.py](deepspot2cell/model.py#L481-L509), [model.py](deepspot2cell/model.py#L521-L524)

## Dual-Head Strategy: Flat Rho vs Gene-Conditioned

Head selection is a constructor-time branch keyed on a single integer: `self.use_gene_embs = gene_emb_dim > 0` ([model.py](deepspot2cell/model.py#L341-L342)). When enabled, the entire `rho` ensemble is populated with `GeneProjectionHead` instances that receive the shared `gene_embs` buffer at every call; when disabled, it is populated with flat `Rho` MLPs whose final layer maps `phi2rho_size * mult` directly to `output_size` (the number of training genes) ([model.py](deepspot2cell/model.py#L343-L366)). The `_apply_rho` dispatcher hides this choice from all downstream code paths: it passes `self.gene_embs` as a second argument to each member only in the gene-embedding branch ([model.py](deepspot2cell/model.py#L521-L524)).

The architectural consequence is significant and worth tabulating:

| Dimension | Flat `Rho` head | `GeneProjectionHead` |
|---|---|---|
| Output mapping | One dense layer `1536 → N_genes` | Bilinear: two small projections + dot product |
| Params per member | `1536² + 1536 + (1536 + 1)·N_genes` | `459,264 + 256·gene_emb_dim + 1` — **independent of N_genes** |
| Output panel | Frozen at training gene count | Determined by buffer rows at runtime |
| Panel change | Requires new output layer / retraining | Swap `gene_embs` buffer, weights untouched |
| Activation | `Softplus` (terminal) | `Softplus` on bilinear score |

For a representative 18,422-gene vocabulary, the flat head costs ≈30.7M parameters per ensemble member in its output layer alone, whereas the bilinear head costs ≈0.46M plus `256 × gene_emb_dim` — an order-of-magnitude reduction while simultaneously unlocking panel flexibility ([model.py](deepspot2cell/model.py#L128-L157), [model.py](deepspot2cell/model.py#L361-L366)).

Sources: [model.py](deepspot2cell/model.py#L341-L366), [model.py](deepspot2cell/model.py#L521-L524), [model.py](deepspot2cell/model.py#L128-L157)

## Bilinear Scoring Mechanics

The head implements a factorized scoring function: `forward` projects the cell state through a two-layer MLP (`Dropout → Linear → ReLU → Linear`, `cell_dim → proj_dim → proj_dim`) and the gene embedding through a single bias-free linear map (`gene_emb_dim → proj_dim`), then scores every (cell, gene) pair as a dot product in the shared `proj_dim` space, adds a scalar learnable `gene_bias`, and applies Softplus ([model.py](deepspot2cell/model.py#L136-L157)). Formally, for cell state $z \in \mathbb{R}^{1536}$ and gene matrix $E \in \mathbb{R}^{G \times d_g}$:

$$\hat{c}_g = \mathrm{softplus}\big(\; \mathrm{MLP}_{cell}(z) \cdot \mathrm{MLP}_{gene}(E_g)^\top + b \;\big)$$

Because the gene dimension only enters through $E$'s projection, the computation scales linearly in the number of genes requested rather than through a fixed weight matrix. The Softplus output is semantically deliberate: it produces **non-negative linear-space counts**, which is the representation needed by the count-additivity logic downstream (see below) ([model.py](deepspot2cell/model.py#L147-L157)).

A shared-skeleton observation: the flat `Rho` also terminates in Softplus ([model.py](deepspot2cell/model.py#L113-L125)), so both head strategies expose the identical output contract — non-negative counts before `log1p` — guaranteeing that loss functions, the `predict_then_sum` variant, and the auxiliary consistency loss all operate unchanged regardless of which head is active.

Sources: [model.py](deepspot2cell/model.py#L136-L157), [model.py](deepspot2cell/model.py#L113-L125)

## Ensemble Semantics and Count-Space Activation

`_apply_rho` stacks predictions from all `n_ensemble_rho` members along a new axis and averages them — the same median-of-experts style aggregation used for Phi ([model.py](deepspot2cell/model.py#L521-L524)). Every member sees the *identical* `gene_embs` buffer; diversity comes solely from independent weight initialization and dropout, so the ensemble smooths prediction noise without diluting gene identity.

The activation placement encodes a subtle modeling assumption. In standard mode, pooled features pass through the head once, then `log1p` is applied: `spot_pred = log1p(rho(pooled))` ([model.py](deepspot2cell/model.py#497-L509)). In `predict_then_sum` mode, the head runs **per cell in linear space**, the counts are masked and summed, and only then is `log1p` applied — because, as the code comment states, transcript counts are additive: `log1p(sum_of_linear_cell_counts)`, not the incorrect `log(A)+log(B)=log(A·B)` ([model.py](deepspot2cell/model.py#L488-L496)). This physical-additivity argument applies identically when the bilinear head is active, since Softplus inside the head guarantees valid counts.

Two auxiliary consumers confirm the head's drop-in compatibility. The single-cell inference path `_forward_single_cell` concatenates one cell's features with broadcast context, calls `_apply_rho`, and wraps the result in `log1p` ([model.py](deepspot2cell/model.py#L418-L428)). The auxiliary `spot_consistency_loss` applies the ensemble function per cell, sums masked outputs, `log1p`s, and compares against log-normalized spot truth — it only requires a callable `rho_fn` and is agnostic to which head backs it ([loss.py](deepspot2cell/loss.py#L33-L55)). Both paths therefore inherit panel-agnostic behavior for free.

Sources: [model.py](deepspot2cell/model.py#L521-L524), [model.py](deepspot2cell/model.py#L488-L509), [model.py](deepspot2cell/model.py#L418-L428), [loss.py](deepspot2cell/loss.py#L33-L55)

## Serialization and Configuration

The head's runtime data is split deliberately across two persistence mechanisms. The constructor calls `save_hyperparameters(ignore=["gene_embs"])`, so `gene_emb_dim`, `gene_proj_dim`, and the dropout rate are recorded as hyperparameters while the potentially large embedding matrix is excluded ([model.py](deepspot2cell/model.py#L212-L218)). The matrix itself is registered as a persistent buffer — `self.register_buffer("gene_embs", _gene_embs)` — which places it in the module `state_dict` and thus inside every Lightning checkpoint ([model.py](deepspot2cell/model.py#L343-L348)). `DeepSpot2Cell.load_from_checkpoint` then restores hparams and buffer together, as the Xenium evaluation script does with a single call ([evaluation_xenium.py](scripts/evaluation_xenium.py#L424-L427)).

> [!TIP]
> If `gene_embs=None` at construction while `gene_emb_dim > 0`, the code registers a **zeros** placeholder buffer ([model.py](deepspot2cell/model.py#L343-L347)). This is a construction-time scaffold for checkpoint restoration, not a functional mode: with zero embeddings every bilinear score collapses to `softplus(bias)`, a gene-independent constant. Meaningful inference requires a real embedding matrix in the buffer.

Configuration surface, as consumed by the `DeepSpot2Cell` constructor:

| Parameter | Type / Default | Effect |
|---|---|---|
| `gene_emb_dim` | `int`, default `0` | `0` disables the gene head (flat `Rho` used); `> 0` activates `GeneProjectionHead` ensemble ([model.py](deepspot2cell/model.py#L212-L214)) |
| `gene_proj_dim` | `int`, default `256` | Shared dot-product space width ([model.py](deepspot2cell/model.py#L213)) |
| `gene_embs` | `Optional[Tensor]`, default `None` | `[output_size, gene_emb_dim]` matrix; stored as buffer, excluded from hparams ([model.py](deepspot2cell/model.py#L214), [model.py](deepspot2cell/model.py#L218)) |
| `n_ensemble_rho` | `int`, default `10` | Number of head members, predictions averaged ([model.py](deepspot2cell/model.py#L193), [model.py](deepspot2cell/model.py#L349-L356)) |

Note for integrators: the shipped `scripts/train.py` `build_model` does not currently forward any of the three gene-embedding parameters, so the stock training entrypoint trains the flat `Rho` head; activating the bilinear head requires direct `DeepSpot2Cell` instantiation or extending `build_model` ([train.py](scripts/train.py#L223-L252)).

Sources: [model.py](deepspot2cell/model.py#L212-L218), [model.py](deepspot2cell/model.py#L343-L348), [evaluation_xenium.py](scripts/evaluation_xenium.py#L424-L427), [train.py](scripts/train.py#L223-L252)

## Panel-Agnostic Inference

The head's defining payoff: because the output width is `gene_embs.shape[0]` rather than a frozen weight dimension, a trained checkpoint can be pointed at a *different gene vocabulary* by replacing the buffer — no retraining, no architecture surgery. The Xenium evaluation pipeline exploits a conservative version of this: it loads the checkpoint (whose buffer defines the full ordered gene space), runs inference over all genes, and only afterwards slices predictions back onto the Xenium panel via indices mapped through the hybrid gene list — `preds = preds[:, xenium_gene_indices]` — while the dataset has already served panel-sized targets ([evaluation_xenium.py](scripts/evaluation_xenium.py#L462-L467)). The index mapping itself is computed by `load_xenium_gene_indices`, which intersects the ordered gene JSON with the `in_xenium` flag from the stats CSV produced by `generate_hybrid_gene_list.py` ([utils.py](deepspot2cell/utils/utils.py#L128-L149)).

> [!TIP]
> The full-gene-then-slice strategy is a correctness guard, not an inefficiency accident: normalization statistics persisted at training time are per-gene over the *full* vocabulary, and the spot-level supervised head was trained in that coordinate system. Predicting in the trained gene space and remapping afterwards preserves exactly the geometry the loss optimized, which is why panel subsetting is applied post-hoc rather than by shrinking the buffer.

Sources: [evaluation_xenium.py](scripts/evaluation_xenium.py#L462-L467), [utils.py](deepspot2cell/utils/utils.py#L128-L149), [model.py](deepspot2cell/model.py#L343-L356)

## Key Takeaways

- **Two interchangeable strategies**: `gene_emb_dim > 0` swaps the whole `Rho` ensemble from flat MLP regressors to bilinear `GeneProjectionHead`s behind the `_apply_rho` dispatcher — downstream code never changes ([model.py](deepspot2cell/model.py#L341-L366), [model.py](deepspot2cell/model.py#L521-L524)).
- **Bilinear factorization**: cell state and gene embeddings meet in a 256-dim shared space via dot product + scalar bias + Softplus; per-member cost is constant in the number of genes ([model.py](deepspot2cell/model.py#L136-L157)).
- **Count-space contract**: both heads emit non-negative linear counts; `log1p` is applied by the caller, and `predict_then_sum` relies on this to preserve transcript additivity ([model.py](deepspot2cell/model.py#L488-L509)).
- **Serialization split**: embeddings live in the `state_dict` as a buffer; dimensions live in hparams — enabling panel swaps at inference ([model.py](deepspot2cell/model.py#L218), [model.py](deepspot2cell/model.py#L343-L348)).

## Where to Go Next

- How these predictions are scored and regularized: [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency)
- How the ordered gene vocabulary and its `in_xenium` annotations are produced: [Hybrid Gene List Construction](15-hybrid-gene-list-construction)
- Upstream context vectors feeding the head: [Cell Attention and Positional Encoding](9-cell-attention-and-positional-encoding)
- End-to-end evaluation protocols that consume this head: [Benchmark Evaluation Protocols](19-benchmark-evaluation-protocols)