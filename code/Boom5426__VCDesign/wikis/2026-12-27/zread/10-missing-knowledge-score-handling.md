

Every predicted effect in VCDesign-CED is a function of *static knowledge alone*: a deployment candidate's effect branch exists only because STRING or MAP-KG descriptors were available for it. Real candidate pools, however, contain genes for which neither knowledge source is present — and a pipeline that silently extrapolates a ranking for information-free candidates would be manufacturing signal from nothing. This page documents the exact handling: a frozen protocol contract that (1) excludes all-missing candidates from the ridge training population, (2) forces their predicted effect to an exactly zero vector, (3) overwrites their effect-branch cosine with a neutral constant before score fusion, and (4) guarantees via protocol tests that they are indistinguishable from one another inside every query's ranking. This page completes the Candidate Effect Distillation scoring chain; it assumes the fusion formula `s(q,c) = z[s_incumbent(q,c)] + β·z[cos(d_q, r̂_c)]` from [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion).

Sources: [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L30-L36), [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L71-L80)

## Why a Knowledge-Free Candidate Gets No Learned Score

The policy is a corrective artifact, not a stylistic preference. The contract's docstring records the failure that motivated it: an earlier phase gave candidates with no static modality a **shared learnable token**, and that token put **92 information-free genes at the top of every goal-blind ordering** — the model had learned to reward the absence of information itself. The remedy is to refuse learning entirely for such candidates and assign an "exactly neutral score" instead. Neutrality is defined numerically, not rhetorically: **zero**, which is the indifference point of a cosine comparison, fixed in the protocol and explicitly never tuned.

Sources: [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L30-L36)

Because the neutral value is a frozen constant rather than a fitted quantity, the all-missing policy contributes zero degrees of freedom that could be selected on `G_fit` or `G_select`. That is what makes it a *protocol-level* decision rather than a hyperparameter: it is auditable in one line of code and pinned by a test asserting the constant equals exactly `0.0`. The companion statement — that the predicted effect is a function of static knowledge alone and no measured response of the scored candidate is read at inference — is itself recorded as a named contract string.

Sources: [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L70-L76), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L154-L160)

## The Frozen Contract in Three Constants

Three declarations in `contract.py` jointly define the policy. Note that "missing" is defined by the **primary** modalities only: TEXT is deliberately excluded from the primary track (it is quarantined as a legacy-contract comparator under `GENE_INFORMATION_POLICY_v1`), so a candidate carrying only literature-derived TEXT is all-missing by the primary contract.

| Constant | Value | Role in the policy |
| :--- | :--- | :--- |
| `PRIMARY_MODALITIES` | `("STRING", "MAPKG")` | The knowledge sources whose *joint* presence defines "missing" |
| `RIDGE_FIT_POPULATION` | `"G_fit candidates with at least one primary modality present"` | Restricts the ridge training population before any fitting occurs |
| `ALL_MISSING_SCORE` | `0.0` | The exact value written into the effect branch for all-missing candidates |

Sources: [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L40-L44), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L57-L62), [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L70-L72)

## Presence as Features: Zero-Fill, Flags, and the Training Gate

`predictor.static_features` is the single place where knowledge presence becomes representable. For each modality it appends a descriptor block **multiplied by that modality's boolean presence vector** — so an absent modality contributes an exactly-zero block — and then appends one `0/1` presence flag per modality as extra feature columns. The consequence is a three-state design: a fully-present and a partially-present candidate are both *learnable* (the ridge sees the zeroed block alongside its flag), while an all-missing candidate is excluded from training via `StaticFeatures.fit_rows`, which returns exactly the rows where `present_any` is true.

Sources: [predictor.py](src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L20-L42)

| Candidate state | Feature encoding | In ridge training? | Effect-branch value at fusion |
| :--- | :--- | :--- | :--- |
| STRING and MAP-KG both present | Full descriptor blocks, flags `(1, 1)` | Yes | `cos(d_q, r̂_c)` |
| Exactly one modality present | Absent block zero-filled, its flag `0` | Yes | `cos(d_q, r̂_c)` |
| All modalities missing | All blocks zero, flags `(0, 0)` | **No** — excluded by `fit_rows` | Overwritten to `ALL_MISSING_SCORE = 0.0` |

Protocol test `test_03` locks the structural guarantee this whole phase rests on: absent descriptors are *exactly* zero (not small, not imputed), the flags say so honestly, and the feature width is descriptor width plus one flag per modality — proving no response information can smuggle in through the feature matrix.

Sources: [predictor.py](src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L28-L29), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L51-L61)

## Enforcement Points Along the Scoring Path

The diagram below traces one candidate's effect branch from raw knowledge to its place in the fused score. The one prerequisite to read it: the fused score standardizes each branch per query row (`_row_z`), then adds them — `z(incumbent) + β·z(effect cosine)`. The zeroing of knowledge-free candidates happens at three distinct sites before that standardization, and the fusion then detects them by vector norm.

```mermaid
flowchart TB
    subgraph KNOW["Candidate knowledge at decision time"]
        S["STRING descriptor block + present flag"]
        M["MAP-KG descriptor block + present flag"]
    end
    KNOW --> SF["predictor.static_features<br/>blocks × presence, appended flags, present_any"]
    SF -- "present_any = True" --> RDG["Ridge predictor → basis coefficients → r̂_c"]
    SF -- "present_any = False (all-missing)" --> GATE["fit_rows(): excluded from ridge training"]
    GATE --> Z["effect row forced to exactly 0.0"]
    RDG --> COS["effect-branch column cos(d_q, r̂_c)"]
    Z --> MISS{"norm(r̂_c) ≤ 0 ?"}
    COS --> MISS
    MISS -- "yes" --> NEU["whole cosine column overwritten with<br/>contract.ALL_MISSING_SCORE = 0.0"]
    MISS -- "no" --> KEEP["column kept as-is"]
    NEU --> FUSE["fusion_scores<br/>s = z(incumbent) + β·z(effect branch)<br/>z is per-query row standardization"]
    KEEP --> FUSE
    INC["incumbent branch z(s_incumbent)"] --> FUSE
    FUSE --> INV["invariant: all-missing candidates tie exactly<br/>within each query row"]
```

Sources: [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L46-L80)

On the **training side**, `out_of_fold_effect` allocates ridge coefficients only for the `keep` rows and then zeroes every row outside `keep` (`effect[missing] = 0.0`) — so even the honesty diagnostics never see a fabricated effect for a knowledge-free candidate. In the run itself, the same zeroing is applied twice more: to the in-sample baseline used only to quantify how misleading in-sample β selection would be, and to the deployment predictions via `select_effect[~select_features.present_any] = 0.0`.

Sources: [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L56-L68), [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L104-L106), [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L130-L133)

On the **fusion side**, `fusion_scores` recomputes missingness from the effect vector itself — `norm(effect) ≤ 0` — and overwrites the entire cosine column for those candidates with `ced.ALL_MISSING_SCORE` *before* per-query standardization. Critically, the incumbent branch is left untouched: an all-missing candidate is not pushed to the bottom of the ranking; it is simply stripped of any effect-branch contribution and ranked on the incumbent score alone.

Sources: [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L71-L80)

> [!TIP]
> Missing detection at fusion time is **norm-based, not flag-based**: `np.linalg.norm(effect, axis=1) <= 0.0`. After basis reconstruction, "no knowledge present" and "ridge coefficients that reconstruct to exactly zero" collapse into the same vector, so the norm test is the single source of truth — and it is the *identical* rule the grading-side evaluator uses, which is what keeps scoring and grading symmetric.

| Enforcement site | Function | Mechanism | Protocol test |
| :--- | :--- | :--- | :--- |
| Training-population gate | `predictor.StaticFeatures.fit_rows` | Only `present_any` rows enter ridge CV and fitting | `test_03`, `test_09` |
| `G_fit` out-of-fold effects | `fuse.out_of_fold_effect` | Rows outside `keep` forced to `0.0` | `test_05` — `held_out[:4]` is exactly zero |
| Deployment effects | `fuse.run` | `select_effect[~present_any] = 0.0` | Same invariant as `test_05` |
| Fusion cosine branch | `fuse.fusion_scores` | `cosine[:, norm(effect) ≤ 0] = ALL_MISSING_SCORE` | `test_06` — exact within-row tie |
| Grading mirror | `four_context_v1.evaluate.effect_cosine` | Zero-effect candidates get cosine `0.0` | Convention shared with `fusion_scores` |

Sources: [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L73-L117), [four_context_v1/evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L48-L54)

## The Standardization Invariant: Tied Within a Query, Not Across Queries

Because `_row_z` standardizes each branch per query row over the whole scored pool, the declared raw `0.0` becomes, after fusion, a value that **depends on the query's own score spread**. The policy's guarantee therefore cannot be "all all-missing candidates receive the same fused number everywhere" — and the protocol test codifies the correct invariant instead: within any single query row, all all-missing candidates are *exactly* equal (agreement below `1e-9`, all values finite), so the policy is structurally unable to prefer one information-free candidate over another. Cross-query comparability of their fused values is explicitly not claimed.

Sources: [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L96-L117), [fuse.py](src/gene_open_inverse/candidate_effect_distillation_v1/fuse.py#L50-L53)

> [!TIP]
> Raw zero ≠ fused zero. `test_06` deliberately builds an all-zero incumbent matrix and still asserts only row-internal equality of the all-missing block — because `β·z(0)` shifts with the pool's mean and spread. When auditing published rankings, judge all-missing candidates by *within-query ties*, never by comparing their fused values across queries.

The design trades are worth stating explicitly, since each gain has a cost that a downstream consumer must understand:

| Design decision | What it buys | What it costs |
| :--- | :--- | :--- |
| Neutral constant `0.0` instead of a learnable missing token | Removes the mechanism that promoted 92 information-free genes in the previous phase | No learned recovery path for knowledge-free candidates; they rank on the incumbent branch alone |
| Zero = the cosine indifference point | No tuned hyperparameter; nothing to select on evaluation pools; one-line auditability | A raw zero is also a legitimate cosine outcome, so missing detection must use the vector norm, not the score value |
| Excluding all-missing rows from the ridge fit | Coefficients estimated only on rows that can carry signal | Partially-present candidates still shape the fit through zero-filled blocks and flags |
| Neutralizing *before* per-row standardization | Exact within-row tie, robust to β | Fused value of an all-missing candidate varies by query; only paired within-query comparisons are meaningful |

Sources: [contract.py](src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L30-L36), [predictor.py](src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L32-L42), [test_protocol.py](src/gene_open_inverse/candidate_effect_distillation_v1/test_protocol.py#L96-L117)

## Grading-Side Mirror and the Fusion-Normalization Correction

The grading evaluator in `four_context_v1` applies the identical rule from the other side: `effect_cosine` computes `cos(d_q, r̂_c)` and then zeroes the columns of candidates whose effect vector has zero norm, documented as "a candidate that has no predicted effect scoring zero." The README states the same protocol in one sentence: the deployment candidate's measured response is never an input, and candidates missing all supported knowledge modalities receive the frozen all-missing score defined by the protocol.

Sources: [four_context_v1/evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L48-L54), [README.md](README.md#L122-L123)

One post-review correction touches this policy's interaction with standardization: the two fusion branches are standardized per query row over *every column they are given* — in the published runs, the whole scored pool rather than the evaluated subset — and the code always did this while the submitted manuscript equation described it imprecisely. The release also adds `four_context_v1.evaluate.fuse(..., standardize_over=mask)`, which standardizes over a column subset and returns `0.0` outside it so those columns must not be graded. This matters here because the within-row tie guarantee holds only when the standardization population is fixed per query; the full fusion mechanics belong to [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion).

Sources: [README.md](README.md#L126-L135), [four_context_v1/evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L78-L104)

## Reproducing the Behavior in the Synthetic Demo

The bundled demo is the smallest executable demonstration of the gate → zero → score path. It builds a synthetic pool where the **last two candidates have both presence flags turned off**, predicts effects for the held-out candidates, zeroes the effects of the all-missing pair (`effect[~features.present_any[train_count:]] = 0.0`), and prints their raw effect scores — which must come out as exact zeros. Run it with `python examples/ced_demo.py`; its output is a software smoke test, not a biological result.

Sources: [ced_demo.py](examples/ced_demo.py#L30-L32), [ced_demo.py](examples/ced_demo.py#L41), [ced_demo.py](examples/ced_demo.py#L46-L47)

## Where to Go Next

Within the Candidate Effect Distillation section, this page closes the scoring chain: [Response Basis via Randomized SVD](7-response-basis-via-randomized-svd) defines the geometry that makes zero the natural indifference point, [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor) explains the linear map whose training population `fit_rows` restricts, and [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion) details the β-weighted standardization this policy neutralizes against. To understand where the presence flags themselves originate, continue to [STRING and MAP-KG Knowledge Features](14-string-and-map-kg-knowledge-features); to see how tests like `test_03` and `test_06` function as executable contracts, read [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern); for the incumbent branch that carries all-missing candidates' rankings, see [Dual-Encoder Capability Model](11-dual-encoder-capability-model).
