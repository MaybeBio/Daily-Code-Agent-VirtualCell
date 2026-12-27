

This page documents the integration stage of Candidate Effect Distillation: how the frozen incumbent base-scorer's ranking and the distilled effect branch are combined into a single deployable score, why the one fitted scalar in that combination (β) must be selected under an out-of-fold regime, and what the code freezes, records, and tests about both. Everything here is verifiable in `candidate_effect_distillation_v1/fuse.py`, its dependencies (`predictor.py`, `basis.py`, `contract.py`), the protocol test suite, and the two downstream fusion variants in `four_context_v1` and `final_clean_model_v1`.

Sources: [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L1-L19), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L37-L44)

## The Fusion Rule and Its Two Branches

The integrated score is defined once, in the module docstring, and implemented identically in code:

```
s(q, c) = z[ s_incumbent(q, c) ] + beta * z[ cos(d_q, r_hat_c) ]
```

where `z` is a per-query standardization across candidates (each row of the score matrix is re-centered and re-scaled to mean 0, standard deviation 1), and `beta` is the **only fitted quantity in the entire fusion**. The first branch carries the incumbent dual-encoder's scores unchanged in ordering (row standardization is monotone per row); the second branch carries a learning-free comparison: the cosine between the query's transition direction `d_q` and the candidate's predicted effect `r̂_c`, which lives in the same 8,248-gene coordinate system as `d_q` precisely so that "no learning at all" is needed at comparison time.

| Symbol | Meaning | Implementation | Fitted where |
| :--- | :--- | :--- | :--- |
| `s_incumbent(q,c)` | frozen base-scorer score matrix, one per view | `_starting_scores(config, assets, role, device)` | pretrained checkpoint |
| `d_q` | query transition direction, per view | `_unit(transitions[view])` | never fitted |
| `r̂_c` | candidate's predicted effect | `basis.reconstruct(ridge(features))` | on `G_fit` only |
| `cos(d_q, r̂_c)` | effect branch, per view | `fusion_scores` inner block | never fitted |
| `z[·]` | per-query row standardization | `_row_z` | never fitted |
| `beta` | fusion weight | grid search over `BETA_GRID` | on `G_fit` only |

Sources: [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L4-L19), [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L50-L53), [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L71-L80), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L3-L12)

## Why the Effect Branch Must Be Out-of-Fold

The design rests on two explicit honesty guarantees, stated in the module docstring as the reason the phase "respects the firewall". First, a `G_fit` candidate's effect prediction must be **out of fold**: the ridge predictor saw that candidate's measured response during training, so an in-sample prediction would make the effect branch look far better on `G_fit` than it can be on a deployment candidate — and β "would be chosen for a model that does not exist". Second, `G_select` is **never consulted while choosing β**; it is read once, afterwards, with the choice already fixed.

A third, deliberate softening accompanies these: `beta = 1` is always reported alongside the fitted choice, because a unit weight needs no fitting at all, and "a result that only survives at a fitted weight is a weaker result." The runner quantifies the first guarantee directly: it computes both the out-of-fold and the in-sample effects, then records `prediction_honesty` — the median cosine of each against the measured consensus response — so the reader can see exactly how much an in-sample β would have been misled.

Sources: [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L11-L24), [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L103-L112)

## Data Flow: From Frozen Roles to `fusion.json`

The runner (`fuse.run`) executes the selection and the single deployment read in one process, structured so the fit side and the read side cannot contaminate each other. Note that the ridge penalty is **not** re-selected here: it is loaded from the frozen distillation record written by the predictor phase, and reused as-is.

```mermaid
flowchart TB
    subgraph FIT["G_fit — beta is fitted here"]
        C["consensus_response: r̄ = mean of the two view responses"] --> B["randomized_basis: rank-256 uncentered SVD, seed 20260918"]
        B --> T["targets = basis.project(r̄)"]
        F["static_features: STRING + MAPKG + present flags"] --> OOF["out_of_fold_effect: 5 identity folds — fit ridge on 4, predict the held 1"]
        T --> OOF
        OOF --> EF["effect_fit: OOF predicted effects"]
        F --> INS["in-sample ridge over all G_fit rows"]
        INS --> H["prediction_honesty: OOF vs in-sample median cosine to measured"]
        EF --> H
        I["incumbent scores on G_fit"] --> SEL["for beta in BETA_GRID: fusion_scores → MBRU median over eligible queries"]
        EF --> SEL
        SEL --> CH["chosen beta = argmax of the selection curve"]
    end
    subgraph SELCT["G_select — read once, after the choice is fixed"]
        P["frozen ridge predicts effects from static knowledge only"] --> FB["effect branch: cos(d_q, r̂_c), all-missing columns → 0.0"]
        IB["incumbent scores on G_select"] --> FS["fusion_scores: row_z(base) + beta · row_z(cosine)"]
        FB --> FS
        CH -. "beta carried over, never re-tuned" .-> FS
        FS --> ROWS["three rows: INCUMBENT, FUSED_BETA_1, FUSED_BETA_SELECTED"]
        ROWS --> PB["paired bootstrap vs incumbent + guardrail on quarter responses"]
        PB --> OUT["fusion.json — schema VCDESIGN_..._V1_FUSION, read_G_check: false"]
    end
```

Sources: [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L83-L101), [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L93-L94), [basis.py](src/gene_open_inverse/candidate_effect_distillation_v1/basis.py#L38-L56)

## The Fusion Primitive: `fusion_scores` and Row Standardization

`fusion_scores` is four lines of substance per view. It unit-normalizes the predicted effects, computes the cosine block against the view's query directions, **overwrites all-missing candidate columns with the contract's neutral score (`ALL_MISSING_SCORE = 0.0`) before standardization**, and then returns `_row_z(incumbent[view]) + beta * _row_z(cosine)`. Missing candidates are detected structurally — a zero-norm effect row, which is exactly what the all-missing rule produces — so the flag cannot drift from the data.

The neutral insertion point matters. Because the neutral raw score is written into the cosine branch *before* `_row_z`, the per-query standardization maps it to a value that depends on the query's own score spread. The resulting invariant is **equality within a row, not equality across rows** — the correct policy guarantee, since the point is that the fusion must not be able to prefer one information-free candidate over another, not that information-free candidates get identical absolute scores for different queries.

> [!TIP]
> The all-missing neutral value 0.0 is placed into the cosine branch *before* row standardization. This is why the testable guarantee is "all-missing columns are identical within each query row" rather than "identical across all queries" — `test_06` asserts precisely the within-row form.

Sources: [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L71-L80), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L70-L72), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L30-L36)

## Computing Out-of-Fold Effects

`out_of_fold_effect` walks the identity folds produced by `predictor.identity_folds` — five disjoint blocks from a seeded permutation (`RIDGE_FOLDS = 5`, `RIDGE_FOLD_SEED = 20260918`), where "each candidate is one identity, so this is exact". For each fold it fits a fresh `RidgePath` on the remaining candidates and predicts only the held-out rows, writing coefficients into a pre-allocated matrix; the effects are then reconstructed through the response basis, and candidates outside the fit population are forced to exactly zero.

Two properties of this loop deserve attention. First, each fold builds its own `RidgePath` (its own SVD), so no held-out candidate ever influences the linear map that scores it — `test_09` verifies the same discipline for the penalty sweep, and `test_04` verifies the folds partition exactly with no overlap. Second, the penalty passed in is the already-selected one, read from the frozen distillation record; the fusion phase re-fits per fold but never re-tunes.

```mermaid
flowchart LR
    B["incumbent matrix s_inc(q,c), per view"] --> ZB["_row_z: per-query mean 0, std 1"]
    E["predicted effects r̂_c"] --> U["unit-normalize rows"]
    Q["query transitions d_q, per view"] --> COS["cos(d_q, r̂_c)"]
    COS --> M["all-missing columns → 0.0"]
    M --> ZE["_row_z"]
    ZB --> SUM["z(base) + β · z(cosine)"]
    ZE --> SUM
    SUM --> OUT["fused score matrix, one per view"]
```

Sources: [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L56-L68), [predictor.py](src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L66-L71), [predictor.py](src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L46-L63), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L57-L59)

## The Beta Selection Protocol

Selection is a closed-grid scan on `G_fit` eligible queries only. The grid is frozen at eight values — `(0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0)` — and for each value the runner fuses the `G_fit` incumbent scores with the **out-of-fold** effects, computes `MBRU` direction metrics for both views over eligible query rows, and records the median. The chosen β is the grid argmax. Because the effect branch is out-of-fold, this curve measures how the fusion behaves on candidates the ridge did not train on — the deployment condition — rather than on memorized rows.

The whole curve, not just the winner, is written to the record (`beta_selection_curve_G_fit_MBRU`), together with explicit provenance fields: `beta_selected_on: "G_fit eligible queries only"`, the out-of-fold note explaining that in-sample values are shown "only to show how much an in-sample beta would have been misled", the loaded ridge penalty, and `read_G_check: False`. The deployment read then evaluates three rows and pairs each against the incumbent with a clustered bootstrap and `fraction_query_improved`:

| Record row | β | Purpose |
| :--- | :--- | :--- |
| `INCUMBENT` | — | baseline ordering, the paired comparator |
| `FUSED_BETA_1` | 1.0 | the no-fitting fallback; survives at a unit weight or the result is weaker |
| `FUSED_BETA_SELECTED` | argmax of the `G_fit` curve | the fitted weight under test |

Sources: [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L43), [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L114-L124), [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L148-L161), [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L163-L186)

## Standardization Scope: The Post-Review Correction

The fusion's standardization semantics were the subject of an externally reported manuscript correction. The code always standardized **each branch per query row over every column of the matrix it was given** — which, in the published runs, is the whole scored pool rather than the evaluated subset of it; the submitted equation described this imprecisely. To make the alternative semantics available explicitly, `four_context_v1.evaluate.fuse(base, effect, beta=1.0, standardize_over=...)` accepts a boolean mask or index array: each branch is then standardized over those columns only, and **columns outside the subset are returned as exactly 0.0**, encoding the requirement that those columns must not be graded. With `standardize_over=None` the function is documented as "exactly the function this replaced."

The repository therefore carries three fusion implementations with one shared arithmetic but different scopes of authority. All three use the same `row_z` definition (duplicated verbatim across modules) and the same additive form:

| Implementation | β | Standardization scope | Fitted scalar | Role |
| :--- | :--- | :--- | :--- | :--- |
| `candidate_effect_distillation_v1.fuse.fusion_scores` | fitted over `BETA_GRID` on `G_fit` | every column of the matrices passed | β | design-stage integration experiment |
| `four_context_v1.evaluate.fuse` | parameter, default 1.0 | whole matrix, or `standardize_over` subset | none | stratified candidate-axis evaluation |
| `final_clean_model_v1.scoring.fuse` | `FINAL_BETA = 1.0` | every column (whole pool) | none | locked final evaluation |

The locked-evaluation variant deserves its own emphasis: `final_clean_model_v1` fixes β = 1 **before any `G_check` access**, and its contract states the reason — it is the only member of the fusion family with no fitted coefficient at all, so it cannot have been tuned on anything, and it was not chosen for performance.

> [!TIP]
> `standardize_over` returns 0.0 for every column outside the subset by construction — that is not a side effect but the contract: a ranking of a subset must not depend on what lies outside it. If you reuse this option, ensure the grader never scores those zero columns, or you will be grading a constant.

Sources: [README.md](README.md#L108-L123), [evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L57-L60), [evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L63-L76), [evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L78-L99), [scoring.py](src/gene_open_inverse/final_clean_model_v1/scoring.py#L130-L139), [contract.py](src/gene_open_inverse/final_clean_model_v1/contract.py#L42-L49)

## Contract Invariants Under Test

The protocol test suite in `candidate_effect_distillation_v1/test_protocol.py` pins each fusion invariant to a named failure mode — the module docstring states each test "names a failure that would otherwise look like a valid gain." The fusion-relevant tests are:

| Test | Invariant enforced |
| :--- | :--- |
| `test_04_identity_folds_partition_exactly` | the 5 identity folds cover every index exactly once, pairwise disjoint |
| `test_05_out_of_fold_predictions_are_not_in_sample` | on the fixture, in-sample cosine to measured exceeds the out-of-fold cosine (optimism is real); all-missing OOF effects are exactly zero |
| `test_06_all_missing_candidates_get_the_declared_neutral_score` | after fusion, all-missing columns are identical within each query row and finite |
| `test_07_beta_zero_leaves_the_incumbent_ordering_untouched` | β = 0 reproduces the incumbent `argsort` exactly in both views |
| `test_08_row_standardisation_is_per_query_and_rank_preserving` | `_row_z` yields per-row mean 0 / std 1 and preserves per-row ordering |
| `test_09_cross_validation_never_scores_a_fold_with_its_own_predictor` | fold sizes sum to the fit population; each penalty is scored only on folds whose predictors never saw those rows |
| `test_10_the_frozen_constants_are_the_declared_ones` | `RIDGE_FOLDS = 5`, `ALL_MISSING_SCORE = 0.0`, `BASIS_RANK = 256`, primary modalities exclude TEXT |

The same discipline extends downstream: `final_clean_model_v1`'s contract records `FINAL_FUSION_SELECTED_BEFORE_G_CHECK = True`, `NO_CONFIG_CHANGE_ALLOWED_AFTER_G_CHECK_ACCESS = True`, and `ALL_MISSING_CONTRIBUTION = 0.0` with an explicit no-learnable-token rule — so the neutral handling, the unit β, and the firewall all travel together into the locked evaluation. The bundled smoke test exercises the arithmetic end-to-end on synthetic data: `fused = row_z(base_score) + row_z(effect_score)` at β = 1, followed by a rank and an all-missing check.

Sources: [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L64-L93), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L96-L136), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L151-L159), [contract.py](src/gene_open_inverse/final_clean_model_v1/contract.py#L55-L61), [ced_demo.py](examples/ced_demo.py#L33-L35)

## Where to Go Next

The two branches of the fusion each have a dedicated page upstream of this one: the effect branch's predicted effects are produced by the pipeline described in [Response Basis via Randomized SVD](7-response-basis-via-randomized-svd) and [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor). The natural continuation is [Missing-Knowledge Score Handling](10-missing-knowledge-score-handling), which elaborates the all-missing neutral policy this page treated as a single line of code. To interpret the β selection curve and the three record rows, read [Budget Utility Metrics (BU@B)](15-budget-utility-metrics-buatb); for the surrounding firewall architecture that the out-of-fold protocol enforces in miniature, see [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls).