

This page documents the `candidate_effect_distillation_v1` ridge predictor: the **multi-output linear map from static knowledge descriptors (STRING, MAPKG) to a signed effect in 8248-gene coordinate space**, learned entirely inside `G_fit`. It covers feature construction, the closed-form `RidgePath` estimator, identity-level cross-validated penalty selection, and the all-missing neutralization rule. The response basis it regresses onto is documented in [Response Basis via Randomized SVD](7-response-basis-via-randomized-svd); how its predictions enter score fusion is covered in [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion).

Sources: [predictor.py](src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L1-L11), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L40-L48)

## Where the Predictor Sits in the Distillation Pipeline

To read the diagrams below, you need one prerequisite: the distillation phase separates *fitting* from *deployment*. Only `G_fit` candidates have measured responses available for training; a deployment candidate (`G_select`) contributes static knowledge alone at inference. The predictor is the bridge between those two worlds — Phase 3 of `run.py` fits it, Phase 4 applies it:

```mermaid
flowchart LR
    A["G_fit knowledge<br/>(STRING + MAPKG)"] --> B["StaticFeatures<br/>zero-fill + flags"]
    C["G_fit consensus response<br/>(2 views, 8248 genes)"] --> D["Randomized basis B<br/>(rank 256)"]
    D --> E["targets = B·r̄<br/>(256 coefficients)"]
    B --> F["RidgePath fit<br/>on training folds"]
    E --> F
    F --> G["cross_validate<br/>5 identity folds × 8 penalties"]
    G --> H["selected_penalty<br/>argmax held-out cosine"]
    F --> I["final refit on all fit rows"]
    H --> I
    J["G_select knowledge"] --> I
    I --> K["ẑ coefficients"]
    K --> L["r̂ = B·ẑ<br/>predicted signed effect"]
    L --> M["Cosine scoring /<br/>OOF fusion"]
```

Every arrow crossing into training carries only `G_fit` material; the single arrow entering from deployment carries static descriptors only. The run log makes the legality explicit in its output schema: `read_G_check: False`, and the inference contract states "the predicted effect is a function of static knowledge alone."

Sources: [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L104-L129), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L63-L76), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L1-L14)

## The Design Stance: Simplest Thing That Can Work

The module docstring states the epistemic position directly: the map is "deliberately the simplest thing that can work." If a linear map from STRING and MAPKG carries design signal, that is the finding; if it does not, a larger model would only make the negative result harder to attribute. This is why there is no neural head, no feature interactions, and no learned token embeddings here — a single ridge regression is the entire hypothesis test. Every parameter that *could* be tuned (the penalty) is tuned by identity-level cross-validation confined to `G_fit`, with a hard rule that no `G_select` quantity is ever consulted.

The legal information boundary is worth restating precisely because it shapes the API: training may read `G_fit` static knowledge together with `G_fit` measured responses; inference may read only a candidate's static knowledge; a `G_select` candidate's own measured response is used for grading and never as input. The contract encodes this as a first-class string constant so it is emitted into every run record.

Sources: [predictor.py](src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L1-L11), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L15-L24), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L73-L76)

## Feature Construction: Zero-Filled Blocks and Presence Flags

`static_features(role, modalities)` builds the design matrix from modality descriptors with a deliberate asymmetry between *values* and *availability*. Each modality contributes a descriptor block multiplied elementwise by its presence mask — so an absent modality contributes exactly zero columns of values — plus one binary presence flag per modality. The result is a `StaticFeatures` dataclass whose `fit_rows()` method returns the indices of candidates with at least one modality present; these are the only rows eligible for ridge fitting, per the frozen population contract `"G_fit candidates with at least one primary modality present"`.

```mermaid
classDiagram
    class StaticFeatures {
        +ndarray values
        +ndarray present_any
        +tuple names
        +fit_rows() ndarray
    }
    class RidgePath {
        +feature_mean
        +feature_scale
        +target_mean
        +left, singular, right
        +projected
        +weights(penalty) ndarray
        +predict(features, penalty) ndarray
    }
    class contract {
        RIDGE_FOLDS = 5
        RIDGE_FOLD_SEED = 20260918
        RIDGE_PENALTIES = 8 values
        RIDGE_CRITERION
        ALL_MISSING_SCORE = 0.0
    }
    class cross_validate {
        returns fold sizes, per-penalty
        cosine and squared error,
        selected_penalty, distribution
    }
    StaticFeatures --> RidgePath : design matrix
    contract --> cross_validate : folds, seed, penalties
    RidgePath --> cross_validate : refit per fold
    cross_validate --> RidgePath : selected penalty for final refit
```

The presence flags are not decoration: the flag columns let the linear map learn that "this modality is missing" is itself informative, while the zeroed value blocks guarantee that absent data cannot smuggle in arbitrary defaults. Protocol test `test_03` verifies the structural guarantee end-to-end — width equals descriptor widths plus one flag per modality, absent blocks are exactly zero, and `present_any` reflects the flags.

Sources: [predictor.py](src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L21-L43), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L57-L61), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L39-L50), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L110-L117)

## RidgePath: One SVD, Every Penalty for Free

The estimator class implements multi-output ridge in closed form, structured so that **the entire penalty grid is evaluated from a single matrix factorization**. The constructor standardizes features (per-column mean, standard deviation floored at `1e-8`), centers the targets, takes the thin SVD `X̂ = U S Vᵀ` of the standardized design matrix, and precomputes the projection of the centered targets onto the left singular vectors. For any penalty λ, the ridge weights are then:

```
w(λ) = V · diag(s / (s² + λ)) · Uᵀ (y − ȳ)
```

which is the standard ridge shrinkage applied as a per-component rescaling in the SVD basis. Prediction standardizes the input, applies `w(λ)`, and adds the target mean back — this additive constant is the intercept, and the contract freezes it on (`RIDGE_HAS_INTERCEPT = True`) with the comment that "the common response direction is a constant in z-space": since the uncentered basis (see [Response Basis via Randomized SVD](7-response-basis-via-randomized-svd)) makes the shared perturbation response a basis direction, removing the target mean would discard exactly the component every candidate shares.

> [!TIP]
> The class docstring "One SVD, every penalty for free" is literal, not rhetorical: because the SVD of the design matrix does not depend on λ, sweeping all eight penalties costs eight diagonal rescalings plus matrix-vector products — roughly one regression's cost total. This is what makes per-fold, per-penalty cross-validation cheap enough to run inside every CV fold rather than once on the full data.

Note the geometry of the targets: the ridge never regresses onto 8248-dimensional gene responses directly. `run.py` Phase 2 projects the consensus responses onto the rank-256 basis (`targets = basis.project(consensus)`), so the ridge maps knowledge to **basis coefficients**. Reconstruction back to gene space happens later, either at evaluation time inside the selection criterion or at deployment in Phase 4.

Sources: [predictor.py](src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L46-L63), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L57-L62), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L95-L102), [basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L16-L34)

## Choosing the Penalty Inside G_fit

Fold construction uses `identity_folds`: a seeded permutation of row indices split into `RIDGE_FOLDS = 5` disjoint, sorted blocks. The docstring explains why row folds are sufficient here — "each candidate is one identity, so this is exact" — one row per candidate in the single-context `G_fit` pool, so a candidate can never sit on both sides of a fold. Protocol test `test_04` asserts the partition is exact (concatenated folds reproduce `arange`, all pairwise intersections empty).

`cross_validate` then evaluates all eight penalties on every fold, refitting a fresh `RidgePath` from the training rows each time, and scores with two deliberately different criteria:

| Aspect | Selection criterion | Sensitivity criterion |
|---|---|---|
| Contract name | `held_out_mean_cosine_in_gene_space` | `held_out_mean_squared_error_in_basis_space` |
| Space of comparison | Gene space, after `basis.reconstruct` of predicted coefficients | Basis-coefficient space (256-dim), directly on predictions |
| Metric | Cosine to the measured consensus response | Mean squared error per row |
| Aggregation | Mean over all held rows; **maximize** | Mean over all held rows; **minimize** |
| Role in the record | `selected_penalty` | `selected_penalty_by_squared_error` (reported only) |

The rationale, frozen as a comment above the constants: the deployment use is a **direction comparison** (a cosine against a query response), and squared error "would spend the penalty on magnitude." Both criteria are computed on `G_fit` exclusively; the squared-error selection exists purely as a reported sensitivity, so a reader can see whether the choice of metric changes the selected penalty. The returned record also carries the held-out cosine distribution at the selected penalty — median, mean, p05, p95, and `fraction_non_positive` — which quantifies how often predictions are anti-aligned with truth, not just on average.

> [!TIP]
> Read the two criteria as operating in different geometries, not just different metrics: the cosine reconstructs predictions through the basis into 8248-gene space before comparing (`_gene_space_cosine` calls `basis.reconstruct`), while the squared error compares in coefficient space against `targets[held]`. Selecting on the geometry the method is actually deployed in — and reporting the other — is the pattern to copy for any pipeline whose inference metric differs from its training loss.

Sources: [predictor.py](src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L66-L77), [predictor.py](src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L80-L110), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L57-L68), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L52-L59)

## The Frozen Predictor Contract

All hyperparameters are constants in `contract.py`, declared before any number is computed. There is no grid over basis rank and no configuration surface for the ridge beyond its penalty grid:

| Constant | Value | Meaning |
|---|---|---|
| `RIDGE_FOLDS` | `5` | Number of disjoint identity folds for CV |
| `RIDGE_FOLD_SEED` | `20260918` | Permutation seed; folds are reproducible |
| `RIDGE_PENALTIES` | `(1e-2, …, 1e5)` | Eight-point log-spaced penalty grid |
| `RIDGE_FIT_POPULATION` | `"G_fit candidates with at least one primary modality present"` | Rows entering the ridge |
| `RIDGE_HAS_INTERCEPT` | `True` | Target mean added back at prediction |
| `RIDGE_CRITERION` | `held_out_mean_cosine_in_gene_space` | Selection metric (maximized) |
| `RIDGE_SENSITIVITY_CRITERION` | `held_out_mean_squared_error_in_basis_space` | Reported-only alternative |
| `ALL_MISSING_SCORE` | `0.0` | Neutral score for candidates with no modality |
| `PRIMARY_MODALITIES` | `("STRING", "MAPKG")` | TEXT is excluded under `GENE_INFORMATION_POLICY_v1` |

The modality restriction is itself a leakage decision, not a capability decision: the contract records that `GENE_INFORMATION_POLICY_v1` bars literature-derived gene descriptions from the primary model, so the ridge's input vocabulary is STRING and MAPKG only, with anything carrying TEXT relegated to a labelled legacy-comparator track.

Sources: [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L40-L44), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L57-L72), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L1-L14), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L147-L153)

## Handling All-Missing Candidates

The predictor assigns **no predicted effect** to a candidate with no static modality present: Phase 4 zeroes those rows of the reconstructed effect, and every downstream score is pinned to `ALL_MISSING_SCORE = 0.0` — a cosine's own indifference point. The contract is explicit that this is a fixed rule, not a tuned one, and explains why a learned alternative was rejected: a shared learnable token for information-free candidates is what placed 92 such genes at the top of every goal-blind ordering in the previous phase. Zero is the only value that makes information-free candidates mutually indistinguishable without granting any of them a preference.

Protocol test `test_06` enforces the correct invariant precisely: after per-query standardization in fusion, all-missing candidates must be equal **within a query row** (not across rows, since standardization rescales per query) and never carry a learned preference. The zeroed-effect mechanism lives in this module and `run.py` Phase 4; what happens to those zero effects under fusion standardization is the subject of [Missing-Knowledge Score Handling](10-missing-knowledge-score-handling).

Sources: [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L30-L36), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L70-L72), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L121-L129), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L97-L115)

## Invariants Enforced by Protocol Tests

Each protocol test names a failure that would otherwise look like a valid gain — the relevant ones for the predictor:

| Test | Invariant | Failure it prevents |
|---|---|---|
| `test_03` | Absent modality blocks are exactly zero; flags match presence | Missing data silently substituted with defaults |
| `test_04` | Identity folds partition indices exactly, disjointly | Overlapping folds inflating CV scores |
| `test_05` | Out-of-fold predictions are strictly worse than in-sample | `β` fitted for an optimistic model that does not exist at deployment |
| `test_06` | All-missing candidates equal within a row, finite after fusion | Neutral score becoming a hidden ranking signal |
| `test_09` | CV never scores a fold with its own predictor | Penalty selected on contaminated estimates |
| `test_10` | Frozen constants are the declared ones | Quiet contract drift between runs |

Sources: [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L1-L2), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L39-L169)

## Integration Points and Handoffs

Two orchestration facts complete the picture. First, `run.py` supports a declared variant `--eligible-targets` that restricts the **supervision population** to measurement-eligible `G_fit` identities — motivated by a measurement (median cross-view response cosine ≈ 0.05 means most supervision targets are noise), applied to training rows only, with nothing about the evaluation changing. Second, the same `RidgePath` and `identity_folds` machinery is reused by the fusion stage: `out_of_fold_effect` refits the ridge per fold to produce `G_fit` effect predictions that never came from a fold containing the candidate, because an in-sample prediction would distort the fused weight `β` (test `test_05` proves the in-sample optimism empirically). That fusion mechanics belongs to [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion).

```mermaid
flowchart TB
    subgraph CED["candidate_effect_distillation_v1"]
        contract["contract.py<br/>frozen constants"] --> predictor["predictor.py"]
        basis["basis.py<br/>B, project, reconstruct"] --> predictor
        predictor --> run["run.py<br/>Phases 3–4: fit, select, reconstruct"]
        predictor --> fuse["fuse.py<br/>out_of_fold_effect"]
        run --> out["candidate_effect_distillation.json<br/>+ predicted_effect_G_select.npy"]
    end
    test["test_protocol.py<br/>6 predictor invariants"] -.-> predictor
    fuse --> ninenote["→ Page 9: β fitting"]
    run --> tennote["→ Page 10: score standardization"]
    rev["revision_v1/grouped_fit.py<br/>gene-grouped folds (post-review)"] -.-> predictor
    rev --> twentyone["→ Page 21: revision history"]
```

One forward pointer closes the loop: a post-review correction (`revision_v1/grouped_fit.py`) changes *penalty selection only* for the multi-context setting, cutting folds over gene identities and rebuilding the basis inside each fold, while the single-context predictor documented here is untouched by design. The full correction rationale is documented in [Post-Review Corrections and Revision History](21-post-review-corrections-and-revision-history), and the knowledge features feeding `StaticFeatures` are described in [STRING and MAP-KG Knowledge Features](14-string-and-map-kg-knowledge-features). For the surrounding framework, return to [Architecture Overview](6-architecture-overview); for what happens immediately after this predictor, continue to [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion).
