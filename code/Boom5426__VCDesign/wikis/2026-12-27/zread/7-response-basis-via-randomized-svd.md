

This page documents **Phase 2 of the Candidate Effect Distillation (CED) pipeline**: how VCDesign compresses thousands of measured 8248-gene perturbation responses into a fixed, 256-dimensional **response basis** using a seeded randomized SVD, and why that basis is deliberately *uncentered*. The implementation lives in a single 99-line module, `candidate_effect_distillation_v1/basis.py`, governed by constants frozen in `contract.py` before any number was computed. Everything on this page concerns **`G_fit` measured responses only** — no `G_select` or `G_check` response ever shapes the basis, which is the legality contract that makes downstream deployment claims valid.

Sources: [basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L1-L9), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L14-L19)

## Where the Basis Sits in Candidate Effect Distillation

The CED module's stated purpose is to "put candidate knowledge into the transition's own coordinates" ([\_\_init\_\_.py](src/gene_open_inverse/candidate_effect_distillation_v1/__init__.py#L1-L2)). Historical responses are legally available for `G_fit` identities at training time, but a deployment candidate must be scored from static knowledge alone ([contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L14-L19)). The basis is the coordinate system that makes this transfer well-defined: static knowledge predicts **coefficients** in the basis, and the coefficients map back to a signed gene-space effect that can be compared to a goal direction `d_q` with a plain cosine — no learned comparison metric at inference. The full pipeline, with the basis at its center, is:

```mermaid
flowchart LR
    A["G_fit transitions<br/>[2 views, N, 8248]"] --> B["consensus_response<br/>mean of two views"]
    B --> C["randomized_basis<br/>(seeded sketch + power iterations)"]
    C --> D["ResponseBasis<br/>B [8248 x 256]"]
    B --> E["basis.project<br/>targets Z = R B"]
    D --> E
    F["STRING + MAPKG<br/>static features"] --> G["Ridge predictor<br/>(G_fit CV)"]
    E --> G
    G --> H["predicted coefficients<br/>z_hat"]
    H --> I["basis.reconstruct<br/>r_hat = z_hat B^T"]
    D --> I
    I --> J["cosine vs d_q<br/>PREDICTED_EFFECT_COSINE"]
```

Three files collaborate: `basis.py` owns the consensus target and the SVD machinery, `contract.py` freezes every hyperparameter, and `run.py` orchestrates six phases in which Phase 2 builds the basis, Phase 3 trains the ridge map onto its coefficients, and Phase 4 reconstructs effects ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L95-L129)). The artifact `response_basis.npy` (float32) is written next to the run record so the basis is inspectable after the fact ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L255-L263)).

| File | Responsibility | Key symbol |
| :--- | :--- | :--- |
| `basis.py` | consensus target, randomized SVD, diagnostics | `randomized_basis`, `ResponseBasis` |
| `contract.py` | frozen constants: rank, seed, oversample, iterations | `BASIS_RANK = 256` |
| `run.py` | six-phase orchestration and reporting | Phase 2 block |
| `predictor.py` | ridge map onto basis coefficients | consumes `basis.project(...)` targets |

Sources: [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L14-L19), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L95-L129), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L255-L263), [\_\_init\_\_.py](src/gene_open_inverse/candidate_effect_distillation_v1/__init__.py#L1-L2), [README.md](README.md#L110-L122)

## The Consensus Response Target

The basis is not fit on raw per-view responses but on the **consensus response** `r̄_c = 0.5(r⁰ + r¹)`, the mean of the two batch-disjoint measurement views per candidate ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L38-L43)). The function validates the exact `[2, candidates, genes]` tensor shape and rejects anything else, so a single-view array cannot silently become a target. The frozen contract records this as the definition of the response target with `RESPONSE_DIM = 8248` ([contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L46-L48)).

Because averaging two noisy views does not by itself make the target reliable, the module ships a diagnostic, `view_reliability`, that measures how reproducible each candidate's response is across the two views via per-candidate cosine statistics — median, mean, p05, p95, and the fraction of candidates whose cross-view cosine is non-positive ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L46-L55)). `run.py` reports these over both the supervision population and every `G_fit` identity; the code comments that the median `G_fit` cross-view cosine is about **0.05**, meaning that for most identities the target is mostly noise ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L64-L93), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L67-L75)). This honesty number is printed by the CLI alongside the basis summary ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L278-L285)).

A declared variant, `--eligible-targets`, restricts the supervision population to measurement-eligible `G_fit` identities via the frozen `QUERY_ELIGIBILITY_V1` instrument before the consensus (and hence the basis) is computed; the run record explicitly flags this as a declared variant rather than a hidden choice ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L67-L77), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L84-L93)).

| `view_reliability` output | Meaning |
| :--- | :--- |
| `median`, `mean` | central tendency of per-candidate cross-view cosine |
| `p05`, `p95` | spread of reproducibility across candidates |
| `fraction_non_positive` | candidates whose two views disagree in sign |

Sources: [basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L38-L55), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L46-L48), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L64-L93)

## The Randomized SVD Algorithm, Step by Step

`randomized_basis(responses, rank=256, seed=20260918)` computes the top-256 right singular vectors of the consensus matrix `R ∈ ℝ^(N×8248)` without ever forming a full SVD ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L58-L75)). The algorithm follows the classical randomized-range-finder recipe with subspace iteration:

1. **Sketch**: multiply `R` by a Gaussian matrix `Ω ∈ ℝ^(8248×288)` (`rank + BASIS_OVERSAMPLE = 256 + 32`), drawn from a seeded `default_rng` so the basis is bit-reproducible ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L65-L66)).
2. **Orthonormalize**: QR-factor the sketch to get an orthonormal subspace ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L67)).
3. **Power iterations** (`BASIS_POWER_ITERATIONS = 4`): alternate `QR(RᵀB)` and `QR(RB)`, each pass sharpening the subspace's alignment with the dominant left/right singular directions and damping the tail ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L68-L70)).
4. **Small SVD**: project `R` into the subspace, `small = BᵀR ∈ ℝ^(288×8248)`, and run an exact SVD there ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L71-L72)).
5. **Extract**: return the top-256 **right** singular vectors transposed, `B = V[:, :256]`, together with the singular values and the total Frobenius energy of `R` ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L73-L75)).

The function rejects any `rank ≥ min(rows, columns)` up front ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L63-L64)). Every hyperparameter is fixed in `contract.py` with an explicit no-tuning note: `BASIS_RANK = 256` carries the comment *"one value, fixed in advance, no grid"* ([contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L50-L55)), and `run.py` records `"selected_on": "G_fit only, no grid"` in the run record ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L98-L99)).

```mermaid
flowchart TD
    A["R [N x 8248] consensus responses"] --> B["Omega: Gaussian 8248 x 288<br/>seed = 20260918"]
    B --> C["Y = R Omega"]
    C --> D["QR(Y) -> orthonormal basis"]
    D --> E["power iterations x4:<br/>QR(R^T B), QR(R B)"]
    E --> F["small = B^T R<br/>[288 x 8248]"]
    F --> G["exact SVD of small"]
    G --> H["B = V[:, :256] -> [8248 x 256]<br/>singular_values, total_energy"]
    H --> I["ResponseBasis"]
```

The choice of the **right** factor rather than the left is what makes the object a *response* basis: the left singular vectors live in candidate space, while `V`'s columns live in the 8248-dimensional gene space, so a predicted coefficient vector `ẑ ∈ ℝ^256` reconstructs into the same coordinate system as the measured target and the deployment query direction `d_q`. > [!TIP]
> Because the SVD is taken of `basis.T @ values` after the power iterations, the returned 256 vectors are the top right singular vectors of `R` restricted to the 288-dimensional sketched subspace — the 32-dimensional oversample exists precisely so that the top-256 subspace is accurate despite the randomized sketch.

| Constant | Value | Rationale (from the code) |
| :--- | :--- | :--- |
| `BASIS_RANK` | 256 | "one value, fixed in advance, no grid" |
| `BASIS_CENTERED` | `False` | "uncentered SVD: the basis spans responses, not deviations" |
| `BASIS_SEED` | 20260918 | deterministic sketch, reproducible artifact |
| `BASIS_OVERSAMPLE` | 32 | sketch width = rank + 32, stabilizes the subspace |
| `BASIS_POWER_ITERATIONS` | 4 | alternating QR passes on `R` and `Rᵀ` |

Sources: [basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L58-L75), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L50-L55), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L95-L102)

## An Uncentered Basis: Spanning Responses, Not Deviations

The single most consequential design decision on this page is `BASIS_CENTERED = False`: the SVD is computed on the raw consensus responses, not on responses minus their mean ([contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L52)). The module docstring states the protocol's reasoning directly: `B` spans *the response space itself* rather than deviations from the mean response, which makes `r̂ = B ẑ` a **complete reconstruction** rather than an offset from one ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L1-L9)).

The cost of this choice is stated in the same breath: because the SVD is uncentered, the **leading direction is the common perturbation response** — the component every candidate shares. A predictor that learns nothing candidate-specific will therefore still emit a vector that looks like a plausible response, and a cosine against it will rank candidates almost identically for every query. The code's answer is not to hide this but to measure it: `common_direction_share` reports the fraction of total response energy lying on the unitized mean direction, plus the distribution (median/p05/p95) of per-candidate cosines to that direction ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L78-L98)). `run.py` records this as `common_response` in Phase 1 and reuses it downstream in the diagnostic `predicted_effect_cosine_to_the_G_fit_mean_response` ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L92), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L210-L212)).

| Property | Uncentered (chosen) | Centered (rejected) |
| :--- | :--- | :--- |
| What `B` spans | responses themselves | deviations from mean response |
| Reconstruction semantics | complete vector `B ẑ` | mean response + offset |
| Leading direction | common perturbation response | dominant *variation* direction |
| Risk | mean-like vector flatters weak predictors | reconstruction needs the mean at inference |
| Guard | `common_direction_share` diagnostic | not required |

The uncentered choice interacts directly with scoring: `run.py` computes `query_independent_share_of_the_score`, the fraction of score variance that is constant across queries — the quantitative test of whether the method is actually goal-conditioned or merely echoing the mean response ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L213-L217)). > [!TIP]
> When reading any CED result, interpret the MBRU numbers inside the reported `common_response` share: if most response energy sits on one shared direction, per-query ranking differences live in a small residual of the score, and the diagnostic table exists so you can see that rather than be flattered by it.

Sources: [basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L1-L9), [basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L78-L98), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L52), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L213-L217)

## The ResponseBasis Object: Project, Reconstruct, Explain

The SVD output is wrapped in a frozen dataclass with exactly three fields — `basis`, `singular_values`, `total_energy` — and three behaviors ([basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L19-L35)):

| Member | Signature / math | Verified by |
| :--- | :--- | :--- |
| `explained` | `Σ s² / total_energy` (energy fraction captured by rank 256) | recorded per run |
| `project(responses)` | `R B` → gene space to coefficients | test\_02 idempotence |
| `reconstruct(coefficients)` | `Z Bᵀ` → coefficients back to gene space | test\_02 idempotence |

Because the columns of `B` are orthonormal (they are rows of a right singular-vector factor), `project`/`reconstruct` form a proper rank-256 orthogonal projector: `test_02` asserts `BᵀB ≈ I` to 1e-8 and that `reconstruct(project(reconstruct(project(R))))` equals `reconstruct(project(R))` — projection is idempotent ([test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L40-L48)). `test_10` pins the frozen constants themselves, so a silent change to rank, centering, or seed fails the suite ([test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L154-L160)).

Downstream, the object is used exactly twice in the data path: once forward, `targets = basis.project(consensus)` produces the 256-dimensional ridge regression targets in Phase 2 ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L96-L97)), and once backward, `predicted_effect = basis.reconstruct(predicted_coefficients)` turns `G_select` ridge outputs back into 8248-dimensional signed effects in Phase 4 ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L121-L129)). The basis is also read-only in diagnostics: coefficient truth for `G_select` is obtained via `basis.project(measured)`, never by refitting ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L192-L195)). The trained map itself — how static STRING/MAP-KG features predict those coefficients — is the subject of the next page, [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor).

Sources: [basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L19-L35), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L96-L129), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L40-L48)

## Diagnostics That Keep the Basis Honest

Phase 2 does not stop at producing `B`; it records an audit trail so every claim about the basis is checkable ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L98-L102)):

| Recorded field | Content |
| :--- | :--- |
| `rank`, `centered`, `seed` | the frozen constants, echoed from the contract |
| `selected_on` | `"G_fit only, no grid"` — legality and no-tuning in one string |
| `explained_energy_fraction` | `basis.explained`, how much of the response energy rank 256 captures |
| `singular_value_first` / `singular_value_last` | dynamic range of the kept spectrum |

Two further diagnostics quantify the known failure modes of a cheap linear pipeline. First, the leading program's coefficient correlation: `run.py` correlates predicted coefficients against `basis.project(measured)` per basis direction for the first 32 components, and treats a constant predicted component as *undefined* rather than zero — reporting `undefined_components` explicitly instead of laundering the number ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L192-L209)). Second, the mean-direction echo: the median cosine between predicted effects and the `G_fit` mean response, plus the query-independent share of the score, both live under `prediction_quality_diagnostic_only` — a label that keeps prediction quality separate from ranking outcomes ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L200-L217)).

One historical note completes the picture: external review found that the *submitted* pipeline built the basis from every row before cross-validation folds were cut, so held-out responses could shape the basis that held-out predictions were reconstructed in. The revised selection machinery refits the basis inside each fold for penalty selection only, while the final predictor still uses the single full-`G_fit` basis ([grouped\_fit.py](src/gene_open_inverse/revision_v1/grouped_fit.py#L1-L16)). That correction lives in the revision module; details belong to [Post-Review Corrections and Revision History](21-post-review-corrections-and-revision-history).

Sources: [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L98-L102), [run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L192-L217), [revision\_v1/grouped\_fit.py](src/gene_open_inverse/revision_v1/grouped_fit.py#L1-L16)

## Running and Verifying It Yourself

Three self-contained entry points let you exercise the basis without downloading any biological data. The synthetic demo builds a rank-8 basis from 64 training responses, projects them to targets, and reconstructs held-out effects — the same five-line pattern the production pipeline uses ([ced\_demo.py](examples/ced_demo.py#L31-L35)). The protocol tests pin the basis's mathematical guarantees (orthonormality, idempotent projection, consensus definition, frozen constants) ([test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L33-L48), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L154-L160)). The full runner reproduces the paper's Phase 1–6 record, printing the basis's explained-energy fraction and the mean-direction share as its first output line ([run.py](src/gene_open_inverse/candidate_effect_distillation_v1/run.py#L267-L313)).

| Goal | Command | What proves it worked |
| :--- | :--- | :--- |
| Smoke-test the basis | `python examples/ced_demo.py` | ranked indices + zeroed all-missing scores printed |
| Check mathematical guarantees | `python -m pytest -q` | test\_01, test\_02, test\_10 pass |
| Reproduce the run record | `python -m gene_open_inverse.candidate_effect_distillation_v1.run --config … --eligibility … --asset … --main-table … --output …` | first line: `basis rank 256 explains … of G_fit response energy` |
| Inspect the artifact | `output/response_basis.npy` | float32 `[8248 × 256]`, orthonormal columns |

From here, the natural reading order is [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor) (how the basis coefficients are predicted from static knowledge), [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion) (how the reconstructed effect joins the base scorer), and, for the data these responses come from, [Four-Context Data Packs](13-four-context-data-packs).
