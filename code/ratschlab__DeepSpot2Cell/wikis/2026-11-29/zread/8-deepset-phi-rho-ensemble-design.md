

This page explains how DeepSpot2Cell implements its permutation-invariant set encoder as a **deep ensemble of Phi-Rho pairs**. It covers the internal structure of the `Phi` and `Rho` modules, why the model instantiates `n_ensemble` copies of each inside `nn.ModuleList` containers, how member outputs are stacked and averaged, and how the 3× feature concatenation determines the Rho input geometry. This page sits between the [Architecture Overview](7-architecture-overview) and the specialized pages on [Cell Attention and Positional Encoding](9-cell-attention-and-positional-encoding) and the [Gene Embedding Prediction Head](10-gene-embedding-prediction-head).

## DeepSet Foundations: Why Phi-Rho Works Here

DeepSpot2Cell predicts per-cell gene expression from an unordered set of cell tile embeddings within a Visium spot. The DeepSet formulation (φ applied elementwise to each set member, then a permutation-invariant pool, then ρ on the pooled vector) is the canonical universal architecture for set functions: it guarantees the same output regardless of cell ordering while still transforming each cell individually. In `_forward_superspot`, each cell's features flow through the elementwise φ track, are pooled via a masked sum across the cell dimension (the invariance step), and the pooled vector is decoded by ρ into a spot-level gene expression vector. The downstream `log1p` keeps outputs in the same normalized space as the CPM+log1p training targets.

Sources: [model.py](deepspot2cell/model.py#L430-L513), [model.py](deepspot2cell/model.py#L497-L509)

## The Phi Module: Elementwise Feature Lifting

The `Phi` class is a compact two-layer MLP: `Linear(input_size, input_size) → Dropout(p) → ReLU → Linear(input_size, output_size) → Dropout(p) → ReLU`. Two design details matter. First, the first layer is **square** (input→input), meaning φ first re-represents the foundation-model embedding in its own learned basis before projecting to the shared `phi2rho_size` hidden width consumed by ρ. Second, φ is strictly elementwise — it operates identically on each cell or context vector with no cross-element interaction, which is precisely what preserves permutation equivariance of the set. ReLU terminates the module, so all features handed to the pooling stage are non-negative.

Sources: [model.py](deepspot2cell/model.py#L97-L110)

## The Rho Module: Invariant Decoding with a Non-Negativity Guarantee

The `Rho` class mirrors φ's two-layer MLP shape — `Dropout(p) → Linear(input, input) → ReLU → Linear(input, output)` — but its final activation is the critical difference: **`Softplus`**. Gene expression values are physically non-negative counts (here, normalized CPM+log1p values), and Softplus guarantees the ensemble's raw output is non-negative before the caller applies `log1p`. This closes the loop with the loss functions, which compare predictions against log-normalized expression targets. Note the structural asymmetry: φ ends with ReLU and operates *before* pooling (equivariant side), while ρ ends with Softplus and operates *after* pooling (invariant side).

| Property | Phi (φ) | Rho (ρ) |
|---|---|---|
| Role | Equivariant elementwise encoder | Invariant set decoder |
| Position in dataflow | Before set pooling | After set pooling |
| Layer 1 | `Linear(input, input)` + Dropout + ReLU | `Dropout` + `Linear(input, input)` + ReLU |
| Layer 2 | `Linear(input, output)` + Dropout + ReLU | `Linear(input, output)` + **Softplus** |
| Input width | `input_size` (foundation model embedding dim) | `phi2rho_size × 3` |
| Output width | `phi2rho_size` | `output_size` (number of genes) |
| Output constraint | ≥ 0 (ReLU) | ≥ 0 (Softplus) |

Sources: [model.py](deepspot2cell/model.py#L113-L125), [model.py](deepspot2cell/model.py#L97-L110)

## Ensemble Composition: Parallel Members with Mean Aggregation

Rather than a single φ and a single ρ, the constructor builds **two φ ensembles and one ρ ensemble** as `nn.ModuleList`s: `phi_spot` (context embeddings), `phi_cell` (cell tile embeddings), and `rho` (L328–L366). Each member is an independently initialized, architecturally identical module. The aggregation happens inside three dedicated helpers, all using the same one-line idiom:

```python
def _apply_phi(self, x):
    return torch.stack([p(self.input_norm(x)) for p in self.phi_spot], 1).mean(1)

def _apply_phi_cell(self, x):
    return torch.stack([p(self.input_norm(x)) for p in self.phi_cell], 1).mean(1)

def _apply_rho(self, x):
    if self.use_gene_embs:
        return torch.stack([r(x, self.gene_embs) for r in self.rho], 1).mean(1)
    return torch.stack([r(x) for r in self.rho], 1).mean(1)
```

Member outputs are stacked along a new member dimension and **averaged**, so the ensemble's effective output is the expectation over members. Because `torch.stack` is differentiable and the mean sits inside the forward graph, gradients propagate to every member on every batch — the ensemble is trained **jointly end-to-end**, not combined post-hoc from independently trained checkpoints. This in-graph averaging smooths prediction variance (the config guide notes "More = smoother predictions, slower training") at the cost of `n_ensemble`-fold parameter count and compute per stage.

> [!TIP]
> Do not confuse this with a snapshot or bagged ensemble: members share one loss, one optimizer, and one forward pass. The stack-mean placement *inside* the graph is what makes all members co-adapt rather than diverge into redundant copies.

Sources: [model.py](deepspot2cell/model.py#L515-L524), [model.py](deepspot2cell/model.py#L328-L366), [training.example.yaml](configs/training.example.yaml#L114-L119)

## Dual Phi Tracks: phi_spot vs phi_cell Specialization

Although `phi_spot` and `phi_cell` members share the identical `Phi` architecture, they are **separate parameter sets with distinct roles**. `phi_cell` processes cell tile embeddings (segmented single-cell morphology patches), while `phi_spot` processes context embeddings: the cell's own enclosing spot tile (`context[:, 0, :]`) plus the neighboring spot tiles (`context[:, 1:, :]`). Splitting the tracks lets each ensemble specialize on different input statistics — cell tiles and 55 μm spot tiles are visually and semantically different domains — while both still project into the same `phi2rho_size` width so their outputs can be concatenated downstream. Both tracks route inputs through the shared `self.input_norm` module (an `nn.Identity` unless `input_layer_norm=True`), keeping optional input normalization consistent across all ensemble members.

Sources: [model.py](deepspot2cell/model.py#L334-L339), [model.py](deepspot2cell/model.py#L443-L464), [model.py](deepspot2cell/model.py#L301-L305)

## The 3× Concatenation Contract: Rho Input Geometry

The `mult = 3` constant defines the contract between the φ side and the ρ side. After φ processing, three feature streams of width `phi2rho_size` each are concatenated per cell: `[phi_cells, phi_context_spot_own, mean_phi_neighbors]` (the own-spot embedding broadcast across the cell axis, plus the masked mean over valid neighbor embeddings). The concatenation yields width `phi2rho_size × 3`, which is exactly the ρ input dimension (`Rho(phi2rho_size * mult, output_size, ...)`). So ρ never sees raw embeddings — it sees the ensemble-averaged, concatenated set features after pooling. This contract is preserved across both forward paths: the batched `_forward_superspot` and the single-cell `_forward_single_cell` used for per-cell training-time metrics both converge on the same `concatenated_features → _apply_rho → log1p` sequence.

Sources: [model.py](deepspot2cell/model.py#L269), [model.py](deepspot2cell/model.py#L481-L483), [model.py](deepspot2cell/model.py#L418-L428), [model.py](deepspot2cell/model.py#L360-L366)

## Ensemble Dataflow: End-to-End Diagram

The following diagram traces one batch through the ensemble machinery. Note that attention (optional, covered in [Cell Attention and Positional Encoding](9-cell-attention-and-positional-encoding)) would insert between φ_cell and concatenation; here it is omitted to isolate the Phi-Rho path.

```mermaid
flowchart TB
    X["Cell tile embeddings<br/>x: (B, C, D)"] --> IN
    CTX["Own-spot + neighbor contexts<br/>context: (B, N, D)"] --> IN["input_norm<br/>(Identity by default)"]

    IN -->|cells| PC["phi_cell ensemble<br/>(n_ensemble_phi parallel Phi MLPs)"]
    IN -->|contexts| PS["phi_spot ensemble<br/>(n_ensemble_phi parallel Phi MLPs)"]

    PC --> AVG1["stack → mean over members<br/>φ_cell: (B, C, H)"]
    PS --> AVG2["stack → mean over members<br/>φ_spot: (B, N, H)"]

    AVG2 --> NB["masked mean-pool<br/>over valid neighbors: (B, H)"]
    AVG1 --> CAT
    NB --> CAT["per-cell concat<br/>[φ_cell ‖ φ_own ‖ φ_neighbors]<br/>(B, C, 3H)"]

    CAT --> SUM["masked sum-pool over cells<br/>— permutation invariance —<br/>(B, 3H)"]

    SUM --> R["rho ensemble<br/>(n_ensemble_rho parallel Rho MLPs)"]
    R --> AVG3["stack → mean over members<br/>Softplus output"]
    AVG3 --> LOG["log1p<br/>spot_pred: (B, G)"]
```

Sources: [model.py](deepspot2cell/model.py#L443-L513), [model.py](deepspot2cell/model.py#L515-L524)

## Interaction with Set Pooling: Two Composition Modes

The ensemble's ρ composition supports two pooling modes that differ in *where* the set invariance is enforced relative to ρ. In the **default (classic DeepSets) mode**, per-cell concatenated features are masked, sum-pooled into a single `(B, 3H)` vector, and ρ is applied once — pooling happens entirely in feature space before decoding. In the **`predict_then_sum` mode**, ρ (and thus its ensemble) is applied per-cell in linear Softplus space, valid per-cell predictions are summed, and `log1p` is applied last; the code documents the rationale directly: transcript counts are additive, so `log1p(sum_of_linear_counts)` is physically correct whereas summing log-space values would implicitly multiply. Both modes reuse the same `_apply_rho` ensemble helper, so ensemble semantics are identical — only the pooling placement changes.

| Aspect | Pool-then-Rho (default) | Predict-then-Sum |
|---|---|---|
| ρ application | Once on pooled vector `(B, 3H)` | Per-cell `(B·C, 3H)` |
| Set invariance via | Sum over φ features | Sum over per-cell Softplus outputs |
| Additivity semantics | Feature-space only | Linear count space (physically correct) |
| Ensemble reuse | Same `rho` ModuleList | Same `rho` ModuleList |
| Cost | 1 ρ pass per spot | C ρ passes per spot |

Sources: [model.py](deepspot2cell/model.py#L488-L509), [training.example.yaml](configs/training.example.yaml#L145-L153)

## Reproducibility and Initialization Semantics

Ensemble member initialization is governed by the seeded constructor path: `fix_seed(random_seed)` (default `2024`) runs before any module is created, so the random initial weights of every φ and ρ member are reproducible across runs with the same seed. Independent random initialization per member is what makes the ensemble meaningful — members start as distinct functions and, under joint training, converge to diverse-but-consistent estimates whose mean is smoother than any single member. Additionally, the auxiliary spot-consistency objective consumes `self._apply_rho` as its callable (L541–L555), meaning auxiliary training signals also flow through the full ρ ensemble; the loss-side details are covered in [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency).

Sources: [model.py](deepspot2cell/model.py#L196-L219), [model.py](deepspot2cell/model.py#L541-L555)

## Configuration Surface

All ensemble knobs are exposed through the `model:` section of the training YAML and forwarded verbatim by `scripts/train.py`. The default in the model signature is `n_ensemble=10`; the shipped example config uses `8`. Independent override counts let you scale the cheap φ side differently from the wider ρ side, and per-module dropout overrides (`p_phi`, `p_rho`) resolve from the shared `p` via `self.p_phi = p_phi or p`.

| Parameter | Default (model / config) | Effect |
|---|---|---|
| `n_ensemble` | 10 / 8 | Sets both φ and ρ member counts |
| `n_ensemble_phi` | `None` → falls back to `n_ensemble` | Override φ member count (per track, applied to both `phi_spot` and `phi_cell`) |
| `n_ensemble_rho` | `None` → falls back to `n_ensemble` | Override ρ member count |
| `phi2rho_size` | 512 / 512 (2048 for hoptimus1) | Hidden width of every member; ρ input is `3 × phi2rho_size` |
| `p` / `p_phi` / `p_rho` | 0.3 | Shared or per-module member dropout |
| `input_layer_norm` | False | LayerNorm applied inside both φ ensemble helpers |

> [!TIP]
> Be aware of a documentation-versus-code nuance: the config comment describes members as "median/mean aggregated," but the implementation is strictly **mean-only** — `torch.stack(...).mean(1)` with no median branch. If you are reasoning about outlier robustness of the ensemble, model it as an average, not a median.

Sources: [training.example.yaml](configs/training.example.yaml#L109-L128), [train.py](scripts/train.py#L223-L252), [model.py](deepspot2cell/model.py#L189-L225)

## Where the Design Extends Beyond Vanilla DeepSets

Three departures from the textbook DeepSet are worth anchoring. First, the **dual φ tracks** (`phi_spot` / `phi_cell`) replace a single shared φ, decoupling context encoding from cell encoding while preserving a shared output width. Second, the **in-graph ensemble mean** at both φ and ρ stages adds a learned-ensemble smoothing layer on top of the standard φ → pool → ρ composition. Third, the ρ side is swappable: when `gene_emb_dim > 0`, each ρ slot is instantiated as a `GeneProjectionHead` instead of `Rho`, reusing the same ensemble-mean aggregation (`torch.stack([r(x, self.gene_embs) ...]).mean(1)`) to gain panel-agnostic, bilinear scoring. The head's internals are documented in [Gene Embedding Prediction Head](10-gene-embedding-prediction-head). Class-level interaction of the composition is summarized below.

```mermaid
classDiagram
    class DeepSpot2Cell {
        -ModuleList phi_spot
        -ModuleList phi_cell
        -ModuleList rho
        -Identity input_norm
        +_apply_phi(x) float
        +_apply_phi_cell(x) float
        +_apply_rho(x) float
        +_forward_superspot(x, mask, context, ...) float
        +_forward_single_cell(x, context, ...) float
    }
    class Phi {
        -Sequential model
        +forward(x) torch.Tensor
    }
    class Rho {
        -Sequential model
        +forward(x) torch.Tensor
    }
    class GeneProjectionHead {
        -Sequential cell_proj
        -Linear gene_proj
        +forward(cell_state, gene_embs) torch.Tensor
    }
    DeepSpot2Cell "1" *-- "n_ensemble_phi" Phi : phi_cell (cell tiles)
    DeepSpot2Cell "1" *-- "n_ensemble_phi" Phi : phi_spot (spot + neighbors)
    DeepSpot2Cell "1" *-- "n_ensemble_rho" Rho : default head
    DeepSpot2Cell "1" *-- "n_ensemble_rho" GeneProjectionHead : when gene_emb_dim > 0
```

Sources: [model.py](deepspot2cell/model.py#L341-L366), [model.py](deepspot2cell/model.py#L128-L157), [model.py](deepspot2cell/model.py#L515-L524)

## Summary and Reading Path

The Phi-Rho ensemble is the load-bearing core of DeepSpot2Cell: `n_ensemble` parallel φ members encode cells and contexts independently into three concatenated streams of width `phi2rho_size`, a masked sum-pool enforces permutation invariance over the cell set, and `n_ensemble` parallel ρ members decode the pooled vector through Softplus into non-negative expression space, averaged in-graph and finalized with `log1p`. Everything else in the model — attention, positional encoding, gene embeddings, auxiliary losses — attaches to this skeleton at well-defined insertion points. To continue the architectural deep dive, proceed to the optional modifications layered onto this path: [Cell Attention and Positional Encoding](9-cell-attention-and-positional-encoding) (interacts between φ_cell and pooling), [Gene Embedding Prediction Head](10-gene-embedding-prediction-head) (replaces the ρ members), and [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency) (consumes the ρ ensemble for auxiliary supervision).
