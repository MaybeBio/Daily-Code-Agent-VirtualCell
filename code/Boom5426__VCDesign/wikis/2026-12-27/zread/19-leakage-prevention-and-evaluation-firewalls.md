

Every headline number in VCDesign is exposed to one of four leakage channels: a predictor graded on responses it fitted, a held context quietly supplying training rows, perturbation outcomes leaking into candidate inputs, or a decision gate drifting after results are seen. This page documents the four concentric firewalls that close those channels, how each is enforced in code (by raising, by structural slicing, or by recording), and why the enforcement points sit where they do. This is the Deep Dive page that follows [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern); it concerns itself with *isolation guarantees*, while that page covers the testing style that verifies them.

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L1-L62), [contract.py](/src/gene_open_inverse/evaluation_contract_v1/contract.py#L1-L32)

## The Firewall Stack at a Glance

The firewalls are layered, and each layer's violation semantics differ deliberately: measurement and anchor-seal violations **raise** (`RuntimeError`), context isolation is **structural** (the held context physically contributes zero training rows, and its isolation is recorded as a flag in every output), while evaluation drift is prevented by **sealing constants** before any number exists. The stack reads as follows:

```mermaid
flowchart TB
    subgraph L1["Layer 1 - Measurement views"]
        M1["Batch-level A/B hash<br/>REPLOGLE_BATCH_DISJOINT_V1"] --> M2["Quarter refinement<br/>REPLOGLE_BATCH_QUAD_REFINEMENT_V1"]
        M2 --> M3["Cross-view grading:<br/>view v graded by view 1-v responses"]
    end
    subgraph L2["Layer 2 - Contexts"]
        C1["LOCO fold: held context<br/>contributes zero training rows"] -.->|"K562 exception"| C2["Anchor roles: train on G_fit,<br/>query G_select, seal G_check"]
    end
    subgraph L3["Layer 3 - Candidate features"]
        F1["Static STRING/MAPKG inputs only"] --> F2["Anchor G_fit standardization,<br/>reused and float-verified"]
    end
    subgraph L4["Layer 4 - Decisions"]
        D1["Strata from measurement<br/>incidence, never scores"] --> D2["MASKED paired contrasts<br/>+ cluster bootstrap"] --> D3["Pure adoption gate G1-G7"]
    end
    L1 --> L2 --> L3 --> L4
```

| Firewall | Threat modelled | Enforcement point | Violation semantics |
|---|---|---|---|
| Measurement view | A method graded on responses it fitted | Hash-disjoint batches + cross-view grading | `RuntimeError` on partition invariants |
| Context (LOCO) | Held-context responses entering supervision | Training pool built from other contexts only | Structural (zero rows) + recorded flags |
| Anchor seal | Opening pre-registered `G_check` | `load_anchor` reachability check + array slicing | `RuntimeError` at load time |
| Candidate features | Perturbed-state leakage into inference inputs | Input allowlist + frozen standardization | Float-exact reproduction check |
| Evaluation contract | Post-hoc metric/decision drift | Frozen constants + pure adoption gate | Sealed before any result exists |

Sources: [split.py](/src/gene_open_inverse/measurement_v2_quad/split.py#L98-L127), [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L11-L18), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L160-L171)

## Firewall 1: Measurement Views — Hash-Disjoint Batches and Cross-View Grading

The innermost firewall operates below the model, at measurement granularity. Every batch in a context is assigned to view A or view B by a single SHA-256 bit computed from a **frozen namespace** (`REPLOGLE_BATCH_DISJOINT_V1`, seed `20260914`), and the quarter refinement adds a second bit under a *separate* namespace (`REPLOGLE_BATCH_QUAD_REFINEMENT_V1`) precisely so the refinement bit stays independent of the bit the frozen split already consumed. The constants are inherited verbatim from the frozen K562 lock rather than re-chosen — locked at 131/136 batches, 9205 two-way-eligible identities, 8248 features — and `assert_partition` re-verifies every invariant the downstream estimator silently relies on, including that the quarter assignment is a strict refinement of the frozen A/B split.

Sources: [split.py](/src/gene_open_inverse/measurement_v2_quad/split.py#L16-L51), [split.py](/src/gene_open_inverse/measurement_v2_quad/split.py#L98-L127), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L64-L72)

The grading half of this firewall is `cross_view_utility`: a view-`v` query is graded exclusively by view `1-v` responses. Because the two views come from disjoint batch sets, no response a predictor could have touched during training ever contributes to the utility matrix it is scored against — the same convention the frozen anchor evaluator uses, reproduced exactly. This is why the module treats the A/B allocation as non-negotiable: reimplementing it with a different bit allocation fails the locked batch counts, and the eligibility count check (`LOCKED_ELIGIBLE_IDENTITIES = 9205`) catches any drift in the derived population before a single model runs.

Sources: [evaluate.py](/src/gene_open_inverse/four_context_v1/evaluate.py#L35-L38), [transfer.py](/src/gene_open_inverse/external_context_v1/transfer.py#L90-L96), [split.py](/src/gene_open_inverse/measurement_v2_quad/split.py#L84-L103)

## Firewall 2: Context — Leave-One-Context-Out and the Sealed Anchor

The context firewall answers Q3 of the four-context contract: does `f(candidate, source context)` beat `f(candidate)` on a cell context never seen in training? Its design is deliberately asymmetric. Outside the anchor **there is no hash split inside a context** — in a leave-one-context-out fold the held context contributes no training row at all, so nothing it is graded on could have fitted the predictor. Splitting a held context further would only discard half its queries. Tuning cannot bypass this either: the ridge penalty is selected by leave-one-*training*-context-out validation inside the three training contexts only, and `CONTEXT_DIM`, `INTERACTION_RANK`, `MATCH_SEEDS` and the row-budget rule are fixed before the first model result, with no grid over them ever touching a held-context number.

Sources: [loco.py](/src/gene_open_inverse/four_context_v1/loco.py#L1-L12), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L74-L91), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L122-L156)

The K562 anchor is the declared exception. The shared base ranker was trained on the anchor's `G_fit` identities, so K562 trains on `G_fit` and is queried only on `G_select`, keeping the base out of sample on its own context; `G_select` is admitted to be a selection split rather than a blind one, which is why K562 reports paired differences under the same base instead of absolute numbers. The base is never retrained, never adapted, and never told which context it is looking at — the resulting strength asymmetry in K562's favor is *declared, not corrected*, because correcting it would make the anchor's `effect minus base` delta easier rather than harder. A `RANDOM` arm exists solely so `BASE - RANDOM` can be checked per fold: if the frozen base transfers nowhere, a large V1−BASE delta there indicts the base, not the effect model.

Sources: [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L1-L18), [loco.py](/src/gene_open_inverse/four_context_v1/loco.py#L102-L110), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L30-L49)

> [!TIP]
> The `G_check` seal is enforced by *reachability*, not by report-time discipline. `load_anchor` unions the `G_fit` and `G_select` role indices into a `reachable` mask, raises if any sealed identity is reachable, then slices **every** array — ids, responses, sources, eligibility, role masks — down to `keep = reachable`. Leakage prevention here is structural: sealed rows cannot leak because they do not exist in any array downstream code can touch. Every LOCO output additionally records `read_anchor_G_check: False` and `context_feature_given_to_any_model: False` as machine-readable attestations.

Sources: [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L91-L129), [loco.py](/src/gene_open_inverse/four_context_v1/loco.py#L87-L99)

## Firewall 3: Candidate Features — Static Knowledge Only, Frozen Standardization

The deployment firewall is stated as an explicit allowlist/denylist in the frozen contract: deployment inputs are *candidate static knowledge* and *source or control state*; forbidden inputs are *candidate perturbed state*, *target perturbation outcome*, and *held-context candidate response*. The qualification gate `no_candidate_response_in_inference_features` makes this a Phase 1 dataset condition rather than a coding convention. In the harness, a context's inference features are built purely from STRING and MAPKG static capabilities — the measured responses enter the pack only as grading utility and as query-side state, never as candidate features.

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L162-L171), [harness.py](/src/gene_open_inverse/four_context_v1/harness.py#L84-L99)

The subtler half of this firewall is *feature-provenance drift*. STRING and MAPKG standardization statistics were fitted on the anchor's `G_fit` rows; the external-context machinery reproduces those statistics from the anchor's cache axis and reuses them rather than refitting on new-context rows — refitting would silently change what the frozen base ranker consumes. Compliance is not assumed: `external_capabilities` verifies, on the identities the two contexts share, that the reconstructed feature matrices match the anchor's own to floating point, and records max-abs errors and present-flag equality in the returned verification dict.

Sources: [transfer.py](/src/gene_open_inverse/external_context_v1/transfer.py#L45-L64), [transfer.py](/src/gene_open_inverse/external_context_v1/transfer.py#L66-L86), [audit.py](/src/gene_open_inverse/four_context_v1/audit.py#L105-L117)

## Firewall 4: Strata — Candidate and Context Generalization Never Collapse

A candidate whose response was measured in a training context had its own effect supervised, so evaluating it in a held context tests *context* transfer; a candidate no training context measured tests whether the *candidate* mapping transfers too. The strata machinery keeps these questions separate: `SEEN_CANDIDATE`, `UNSEEN_CANDIDATE`, `ALL` and `COMMON4` masks are computed from which identities were measured where — **never from scores** — and `COMMON4` isolates the only population on which a context residual can be estimated at all.

Sources: [overlap.py](/src/gene_open_inverse/four_context_v1/overlap.py#L1-L12), [overlap.py](/src/gene_open_inverse/four_context_v1/overlap.py#L20-L43)

Two design decisions inside this firewall matter for comparability. First, `SEEN_CANDIDATE` is defined against the *full* three-context training set rather than per-design, so a one-context design and the pooled triple are graded on the same candidates; each design then reports its `stratum_supervised_fraction` so the amount of supervision it actually received stays visible instead of hiding inside a moving population. Second, stratified evaluation uses rectangular score/utility matrices — the query axis stays fixed while the ranked pool shrinks — which correctly moves each query's random and oracle references into the stratum's own ceiling; absolute numbers are therefore never comparable across strata, and only paired differences within one stratum are interpreted.

Sources: [loco.py](/src/gene_open_inverse/four_context_v1/loco.py#L100-L137), [evaluate.py](/src/gene_open_inverse/four_context_v1/evaluate.py#L1-L14), [evaluate.py](/src/gene_open_inverse/four_context_v1/evaluate.py#L160-L183)

The complete flow, with each firewall's enforcement point annotated:

```mermaid
flowchart LR
    AX["load_anchor:<br/>role masks + seal check"] --> PC["pack_context"]
    BX["load_built"] --> PC
    PC -->|"static features only"| TP["training_pool"]
    PC -->|"base scores +<br/>cross-view utility"| EA["evaluate_arms"]
    TP -->|"C_fit rows of training<br/>contexts only"| FIT["predictors.fit"]
    OV["strata_masks from<br/>measurement incidence"] --> EA
    FIT -->|"predicted effect"| EA
    EA --> PA["paired contrasts,<br/>cluster bootstrap on query gene"]
    PA --> AD["adoption.decide<br/>pure function, G1-G7"]
```

## Firewall 5: The Evaluation Contract — Masked Decisions and Metric Integrity

The outermost firewall seals the decision procedure itself. The contract is versioned and dated (`VCDESIGN_EVALUATION_CONTRACT_V1`, frozen `2026-09-18`) before any HepG2 or Jurkat number exists; it fixes budgets `(10, 20, 50)`, the primary `BU@20`, the statistic (*median of paired per-row differences*), 10,000 bootstrap replicates under seed `20260916` clustered by query gene, and declares `DECISION_REGIME = "MASKED"`. The anchor is reported on its pre-registered MBRU only, and the K562 6255 unseen-candidate pool is explicitly demoted to a limitation — *never decisive*.

Sources: [contract.py](/src/gene_open_inverse/evaluation_contract_v1/contract.py#L1-L32)

The adoption gate consumes those masked contrasts as a **pure function**: seven checks (G1–G7) over pooled numbers with no access to raw scores, models, or context. Because every input is a pooled statistic and every rule a comparison against a frozen constant, the gate cannot be nudged by anything that happened upstream short of changing the numbers themselves.

| Gate | Condition | Guarded quantity |
|---|---|---|
| G1 | `bu20.state == POSITIVE` | Primary metric direction |
| G2 | `bu20.median ≥ 0.005` | Minimum worthwhile gain |
| G3 | ≥ 2 of 3 contexts positive | Context majority |
| G4 | No context CI95 wholly negative | Per-context validity |
| G5 | MU@20 not NEGATIVE | Secondary-metric reversal |
| G6 | HvHit@20 and PHR@20 not worse | Efficiency + validity guardrail |
| G7 | QWR gate > 0.5 | Decided-row win rate |

Sources: [adoption.py](/src/gene_open_inverse/evaluation_contract_v1/adoption.py#L8-L28), [contract.py](/src/gene_open_inverse/evaluation_contract_v1/contract.py#L27-L32)

Metric-level integrity closes the last gaps. Ranking uses the frozen stable tie order; self-exclusion removes a query from its own candidate pool, with the codebase explicitly documenting why the excluded index must be `None` rather than `-1` when the query is absent from the stratum (the frozen `stable_order` would read `-1` as the last candidate and silently delete a real one). PHR is returned only when a realized J matrix is supplied — never approximated. And the frozen fusion carries one more leakage guard: with `standardize_over`, columns outside the subset are never graded and are returned as `0.0`, so a ranking of a stratum cannot depend on candidates outside it.

Sources: [evaluate.py](/src/gene_open_inverse/four_context_v1/evaluate.py#L72-L100), [metrics.py](/src/gene_open_inverse/evaluation_contract_v1/metrics.py#L16-L44), [evaluate.py](/src/gene_open_inverse/four_context_v1/evaluate.py#L153-L157)

> [!TIP]
> The fusion subsetting guarantee is easy to miss: `fuse` z-scores each branch *per query row* over the whole scored pool by default, so published runs standardize over the pool, not over the evaluated subset. The `standardize_over` variant exists so a column-subset analysis cannot smuggle information from excluded columns through the standardization statistics — out-of-subset entries are hard-zeroed, making subset rankings invariant to what lies outside them by construction.

## Record, Don't Relax — the Audit Precedent

Underneath all five firewalls sits a uniform failure philosophy: **a violation is either raised or recorded, never absorbed by loosening a threshold**. The Phase 1 dataset audit reads data properties only — never a model — and resolves the three columns the measurement contract needs from a priority list *declared before looking at the files*; if none matches, it stops and prints what exists rather than guessing. Its `count_semantics` check exists because running the frozen normalization recipe on an already-normalized matrix would produce a plausible-looking response that is not the quantity every other context measures, "and nothing downstream would notice." Failed qualification conditions are recorded as failed.

Sources: [audit.py](/src/gene_open_inverse/four_context_v1/audit.py#L1-L13), [audit.py](/src/gene_open_inverse/four_context_v1/audit.py#L44-L78)

The same philosophy governs mid-pipeline facts. A LOCO design whose usable row count cannot support the frozen basis rank is recorded in `skipped_designs` rather than rescued by lowering the rank — lowering it would make it a different method and the scaling comparison meaningless. Likewise, two contexts whose lanes share batch names receiving the same A/B pattern is documented as harmless (no quantity ever pairs batches across contexts) and recorded rather than worked around. This is the pattern [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern) tests for: hard invariants raise, soft facts land in output JSON where reviewers can audit them.

Sources: [loco.py](/src/gene_open_inverse/four_context_v1/loco.py#L113-L123), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L27-L38)

## Where to Go Next

To see how these firewalls are verified mechanically, continue to [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern). To trace how a sealed run becomes a reproducible artifact, read [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-contracts). For the metric definitions the evaluation firewall consumes, see [Budget Utility Metrics (BU@B)](15-budget-utility-metrics-buatb), and for the data packs that carry the role masks and eligibility gates, see [Four-Context Data Packs](13-four-context-data-packs).