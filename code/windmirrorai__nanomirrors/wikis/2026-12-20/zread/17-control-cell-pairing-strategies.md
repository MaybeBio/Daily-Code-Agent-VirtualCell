

Perturbation response prediction is fundamentally a **conditional distribution-matching problem**: the model must learn how gene expression changes relative to a control condition. This requires a rigorous, reproducible mechanism for deciding *which* control cells serve as the counterfactual reference for *which* perturbed cells. In nanomirrors, this mechanism lives entirely in `src/nanomirrors/data/perturbation_dataset.py`, which implements three dataset classes spanning three pairing granularities — per-cell unpaired iteration, per-cell dynamic pairing, and set-level dynamic pairing. This page explains the pairing contract, the internal algorithms of each strategy, how the "random" sampling strategy behaves under edge conditions, and how each model trainer wires these datasets into its training loop.

## The Pairing Contract: Schema Prerequisites

Every pairing strategy operates on an AnnData object that must satisfy a validation contract enforced by `validate_adata`. For perturbation data, two `adata.obs` columns are mandatory: `perturbation` (the applied perturbation label) and `is_control` (a boolean flag). Additionally, `adata.uns` must carry `perturbation_method`, `covariates`, and `organism` metadata. The critical invariant is that `is_control` must be **exactly consistent** with the token equality `perturbation == "control"` — the validator compares these column-wise and raises on any mismatch, meaning the boolean column is redundant but must agree with the string labels. Validation also refuses datasets with zero control cells or fewer than two unique perturbations, since both make pairing mathematically degenerate.

The shared vocabulary of the pairing system is defined by module-level constants: `PERTURBATION_COL = "perturbation"`, `IS_CTRL_COL = "is_control"`, `CTRL_TOKEN = "control"`, and `COMBO_SEP = "+"` (for combinatorial perturbation names). These constants are duplicated across `perturbation_dataset.py` and `schema.py`, and all dataset classes expose `perturbation_col` / `is_control_col` parameters so custom annotations can be substituted without code changes.

```mermaid
flowchart LR
    A[AnnData .h5ad] --> B{validate_adata\nschema.py}
    B -->|"perturbation + is_control\nconsistency check"| C[Split assignment\ntrain / val / test / control]
    C --> D[Paired Dataset Class]
    D --> E1["Global control pool\nctrl_idx"]
    D --> E2["Covariate control pools\ncovariate_ctrl_idxs"]
    E1 --> F["Random sampling\nwith replacement"]
    E2 --> F
    F --> G["Batch dict:\nexprs + ctrl_exprs"]
    G --> H[Trainer / Input Encoder]
```

Sources: [schema.py](/src/nanomirrors/data/schema.py#L14-L33), [schema.py](/src/nanomirrors/data/schema.py#L61-L77), [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L6-L12)

## Three Pairing Granularities at a Glance

The module offers three `torch.utils.data.Dataset` implementations, each answering a different question about how perturbed cells should be contrasted against controls:

| Class | Pairing Unit | Target Cells Served | Control Cells Per Item | Covariate Constraint | Sampling Lifetime |
|---|---|---|---|---|---|
| `PerturbationDataset` | Single cell | Every cell | 0 (no pairing) | None | Static |
| `PairedPerturbationDataset` | Single cell → `n_ctrl` controls | Every cell (optional) | `n_ctrl` (default 1) | Optional via `pair_covariates` | **On-the-fly**, resampled every access |
| `PairedSetPerturbationDataset` | Cell *set* → control *set* | Covariate groups | `set_size` (default 512) | Mandatory via `set_covariates` (perturbation col force-included) | **On-the-fly** controls; sets fixed at init |

The unpaired `PerturbationDataset` serves as the simplest baseline: it yields each cell's expression, perturbation label, and an `is_ctrl` flag derived from the `CTRL_TOKEN` string comparison. It performs no pairing whatsoever — useful for baselines that only need per-cell iteration, and notably it derives the flag from the perturbation string rather than reading the `is_control` column.

The two `Paired*` classes are the workhorses of perturbation response prediction. Their defining architectural decision is **dynamic pairing**: control cells are sampled at `__getitem__` time rather than precomputed, so pairings change across epochs and effectively act as data augmentation against control-pool overfitting.
Sources: [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L21-L42), [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L45-L69), [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L159-L186)

> [!TIP]
> The paired dataset classes are **not** exported through `nanomirrors.data.__init__` — you must import them from the full module path `nanomirrors.data.perturbation_dataset`, exactly as the model trainers do.

## Per-Cell Dynamic Pairing: `PairedPerturbationDataset`

This class pairs each individual target cell with `n_ctrl` sampled control cells. During `__init__`, it precomputes two index arrays — `ctrl_idx` (all cells where `is_control` is truthy) and `pert_idx` (the complement) — via `np.flatnonzero`, so no per-item boolean scanning occurs at training time. If `pair_covariates` is supplied, the constructor additionally builds `covariate_ctrl_idxs`: a dictionary mapping each covariate-value tuple (e.g., `("Dendritic",)`) to the control-cell indices *within that covariate group*, constructed by grouping `adata.obs` and intersecting each group with the control mask.

The `__getitem__` algorithm then executes a clean decision cascade:

1. **Select the target**: either `idx` directly (when `include_ctrl_ctrl_pairs=True`, so control cells are also valid targets) or `pert_idx[idx]` (perturbed cells only, which shrinks `__len__` accordingly).
2. **Resolve the control pool**: the global `ctrl_idx` if no covariates are configured; otherwise look up `covariate_ctrl_idxs[tuple(covariate_values)]` for the target's covariates. An empty pool raises `ValueError` with the offending covariate values for diagnostics.
3. **Sample**: under `strategy == "random"`, draw `n_ctrl` indices via `np.random.choice` with `replace = n_ctrl > len(ctrl_pool_idx)`. Any other strategy value is rejected immediately with `ValueError` — the architecture anticipates future strategies (e.g., nearest-neighbor matching) but implements only random today.

The returned item pairs `exprs` (shape `(1, n_genes)`) with `ctrl_exprs` (shape `(n_ctrl, n_genes)`), plus the perturbation label, covariate dictionary, and `is_ctrl` flag — a schema designed for models that predict a *delta* relative to a control reference.

| Parameter | Default | Effect |
|---|---|---|
| `strategy` | `"random"` | Only random sampling implemented; others raise `ValueError` |
| `n_ctrl` | `1` | Number of controls sampled per target cell |
| `include_ctrl_ctrl_pairs` | `True` | When `False`, control cells are excluded from iteration (`__len__` shrinks) |
| `pair_covariates` | `None` | obs columns for covariate-matched control pools; missing columns raise at init |
| `random_seed` | `1` | Seeds a `np.random.default_rng` instance stored on the object |

Sources: [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L71-L111), [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L114-L157)

## Set-Level Dynamic Pairing: `PairedSetPerturbationDataset`

Distribution-matching architectures such as State operate on *sets* of cells rather than individuals — comparing a perturbed cell distribution against a control cell distribution. This class therefore pairs a **set** of `set_size` covariate-homogeneous cells with a **set** of `set_size` sampled controls. Its construction has two distinct phases:

**Phase 1 — Set construction (fixed at init).** Cells are grouped by `set_covariates`, which always includes the perturbation column: if the user omits it, the constructor appends `perturbation_col` automatically. Within each group, indices are shuffled with the seeded generator, then chunked into consecutive blocks of `set_size`. Undersized trailing blocks are **padded by resampling from within the same set** — never silently dropped — so every set has exactly `set_size` members. This means a set is a covariate-and-perturbation-homogeneous random sample of its group.

**Phase 2 — Control set sampling (dynamic per item).** Crucially, the control pool for each set is keyed by the *non-perturbation* covariates only (`self.covariates = [c for c in set_covariates if c != perturbation_col]`). This is the semantic heart of the strategy: controls must match the target set's context (e.g., cell type) but must *not* be filtered by perturbation — otherwise the pool would be empty by construction, since controls carry the `control` label. At `__getitem__` time, `set_size` controls are drawn from this pooled group via `self.rng.choice` with the same replacement-when-undersized rule.

| Parameter | Default | Effect |
|---|---|---|
| `set_size` | `512` | Number of cells per target set and per control set |
| `set_covariates` | `[perturbation_col]` | Grouping columns for set construction; perturbation column is force-appended |
| `include_ctrl_ctrl_pairs` | `True` | When `True`, control cells participate in set construction too |
| `perturbation_separator` | `"+"` | Separator convention for combinatorial perturbation names |
| `random_seed` | `1` | Seeds the generator used for set shuffling, padding, and control sampling |

```mermaid
flowchart TD
    A["Group obs by set_covariates\n(always incl. perturbation)"] --> B["Shuffle indices\nwith seeded rng"]
    B --> C["Chunk into blocks of set_size"]
    C --> D{"Block < set_size?"}
    D -->|Yes| E["Pad by resampling\nwithin the same block"]
    D -->|No| F["Store set"]
    E --> F
    F --> G["sets list: fixed\nacross epochs"]
    G --> H["__getitem__ idx"]
    H --> I["Key control pool by\nnon-perturbation covariates only"]
    I --> J["rng.choice set_size controls\nwith replacement if pool small"]
    J --> K["exprs (set_size, n_genes)\n+ ctrl_exprs (set_size, n_genes)"]
```

Sources: [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L188-L263), [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L266-L305)

## The Random Strategy: Replacement Semantics and Failure Modes

Both paired classes implement a single sampling strategy — `"random"` — but its edge-case behavior is carefully engineered for real-world perturbation screens where control pools can be small. The replacement flag `size > len(pool)` means: sampling **without replacement** whenever the pool can satisfy the request (maximizing diversity per item), and switching to **with-replacement** sampling only when the pool is smaller than the request. A control pool of 30 cells can therefore serve a 512-cell set by reusing cells ~17 times, rather than crashing. This asymmetric policy trades per-item diversity for total availability, which is the correct trade under the on-the-fly resampling regime — across epochs, different random subsets of the small pool appear.

Failure is explicit rather than silent: if a covariate group contains **zero** control cells, both classes raise `ValueError` naming the exact covariate values responsible. Combined with the schema-level check that at least one control exists globally, the failure surface narrows to covariate-mismatch scenarios — e.g., requesting pairing within `cell_type` when one cell type's perturbed cells have no same-type controls.

| Condition | Behavior | Rationale |
|---|---|---|
| `n_ctrl ≤ len(pool)` (or `set_size ≤ len(pool)`) | Sample **without replacement** | Maximize control diversity within a single item |
| `n_ctrl > len(pool)` (or `set_size > len(pool)`) | Sample **with replacement** | Guarantee valid shapes with small control pools |
| Covariate group has 0 controls | `ValueError` with covariate values | Fail fast on unrecoverable pairing context |
| Unknown `strategy` string | `ValueError` immediately in `__getitem__` | Extensibility hook; no silent fallback |

Sources: [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L140-L149), [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L285-L298)

> [!TIP]
> Reproducibility differs between the two paired classes: `PairedSetPerturbationDataset` samples controls exclusively through its seeded `self.rng` generator, whereas `PairedPerturbationDataset` samples via the **global** `np.random.choice` — its stored `self.rng` is constructed but unused in `__getitem__`. Per-cell pairing reproducibility therefore depends on `seed_everything`-style global seeding, not solely on the `random_seed` argument.

## Trainer Wiring Matrix: Which Model Gets Which Strategy

Pairing strategy selection is not user-configured at the task level — each model trainer hard-codes the dataset class matching its architecture, deriving covariate columns from `adata.uns["covariates"]` (missing covariates raise before dataset construction). The State trainer, built around set-level distribution matching with an energy-loss objective, uses `PairedSetPerturbationDataset` with `set_size` taken from the model config's `cell_set_size`. The scGPT and Geneformer trainers, which predict per-cell deltas with MSE loss, use `PairedPerturbationDataset`.

| Trainer | Dataset Class | Key Arguments | Train | Validation |
|---|---|---|---|---|
| `StateTrainerForPerturbationResponsePrediction` | `PairedSetPerturbationDataset` | `set_size=cell_set_size`, `set_covariates=uns["covariates"]` | `include_ctrl_ctrl_pairs=True` | `include_ctrl_ctrl_pairs=True` |
| `scGPTTrainerForPerturbationResponsePrediction` | `PairedPerturbationDataset` | `pair_covariates=uns["covariates"]` | `include_ctrl_ctrl_pairs=True` | `include_ctrl_ctrl_pairs=False` |
| `GeneformerTrainerForPerturbationResponsePrediction` | `PairedPerturbationDataset` | (per-cell pairing) | imported and used in `train()` | per-cell pairing |

A subtle but deliberate asymmetry exists in the scGPT trainer: training includes control-control pairs (teaching the model that the delta for an unperturbed cell is zero), while validation iterates **perturbed cells only** — so early-stopping metrics reflect perturbation prediction quality rather than being diluted by trivial control items. State keeps control sets in both phases because its distribution-matching loss benefits from control-control anchors throughout.

The task orchestrator guarantees this pipeline's precondition: `get_train_val_test_data` always merges all control cells into **every** split (`split == "control"` cells are included in train, val, and test alike), so each `Paired*` dataset instance — constructed independently per split — always has a non-empty control pool.
Sources: [training_state.py](/src/nanomirrors/models/state/training_state.py#L16-L16), [training_state.py](/src/nanomirrors/models/state/training_state.py#L213-L232), [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L205-L220), [training_geneformer.py](/src/nanomirrors/models/geneformer/training_geneformer.py#L14-L14), [perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L26-L43)

## Downstream Batch Schema: What Models Actually Receive

The pairing strategies define a normalized batch contract that input encoders consume. The two pairings produce different shapes, dictating different model interfaces:

| Key | `PairedPerturbationDataset` | `PairedSetPerturbationDataset` | Meaning |
|---|---|---|---|
| `exprs` | `(1, n_genes)` | `(set_size, n_genes)` | Target expression |
| `ctrl_exprs` | `(n_ctrl, n_genes)` | `(set_size, n_genes)` | Sampled control expression |
| `perturbations` | Per-cell label string | Shared set label | Perturbation annotation |
| `covariates` | Dict of covariate values (empty if unconfigured) | Dict of non-perturbation covariates | Pair context for conditioning |
| `is_ctrl` | Target-cell control flag | — | Present only in per-cell pairing |

Geneformer's trainer consumes this contract through its dual-token-pair interface (`ctrl_input_ids` vs. `edited_input_ids`), encoding control and perturbed expressions as separate token sequences — direct evidence that the pairing output shapes the model's forward signature.
Sources: [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L151-L157), [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L300-L305), [training_geneformer.py](/src/nanomirrors/models/geneformer/training_geneformer.py#L107-L114)

## Strategy Trade-Off Analysis

Choosing between the two pairing modes is an architectural decision driven by the model's unit of computation, not by data properties alone:

| Dimension | Per-Cell Pairing (`PairedPerturbationDataset`) | Set-Level Pairing (`PairedSetPerturbationDataset`) |
|---|---|---|
| Pros | Fine-grained delta supervision; cheap items; variable `n_ctrl`; direct MSE-style losses | Matches distribution-matching objectives; covariate-homogeneous sets; fixed shapes simplify batch collation |
| Cons | Single-control reference is high-variance; per-cell noise dominates loss | High memory per item (`2 × set_size × n_genes`); set membership fixed at init; padding reuses cells within a set |
| Epoch variability | Pairings resample every access — maximal augmentation | Sets are static; only control sets resample |
| Control-pool pressure | Low (`n_ctrl=1` default) | High (`set_size=512` default → replacement likely for small pools) |

The **on-the-fly resampling** philosophy shared by both strategies deserves emphasis: because controls are drawn fresh per `__getitem__`, the effective pairing space is combinatorially larger than the stored dataset, and no pairing matrix needs to be materialized in memory. The cost is that a fixed `random_seed` alone does not fully determine an epoch's pairing sequence for per-cell pairing (see the RNG nuance above), so exact bitwise replay requires global seed control.
Sources: [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L67-L69), [perturbation_dataset.py](/src/nanomirrors/data/perturbation_dataset.py#L181-L186)

## Where Pairing Ends and Evaluation Begins

It is worth delineating scope: the pairing strategies here govern **training and prediction-time inputs** — what the model sees as its control reference. The downstream scoring of perturbation predictions (Pearson correlations of expression deltas, DE gene analysis) is handled separately in the evaluation layer and does not re-pair cells. Likewise, the train/val/test split mechanics — including the `control` split value and the guarantee that controls appear in every split — belong to task orchestration, not to the dataset classes themselves. The pairing modules' responsibility ends at yielding `(target, controls)` pairs with consistent covariates.

For the broader data-loading pipeline that produces the AnnData these classes consume, see [AnnData Input Schema and Conventions](14-anndata-input-schema-and-conventions) and [Hub Dataset Loading and Caching](15-hub-dataset-loading-and-caching). For how these pairs become training signals inside the training loop, continue to [Trainer Loop Design: AMP and Early Stopping](18-trainer-loop-design-amp-and-early-stopping), and for how predictions are scored against ground-truth deltas, see [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis).