

This page documents `open_vocab_generalization_v1/`, the module that measures how far historical response measurements reach: can a predictor improve budgeted intervention design for candidates whose responses were **never measured** in any training context? The module is deliberately *not* a model — it adds no parameters and trains no new scorer. It instruments the frozen Candidate Effect Distillation stack to locate its open-vocabulary capability boundary, through a three-phase programme (natural audit → controlled masking → deployment mixture) plus post-hoc confound controls and an independent verification witness.

Sources: [__init__.py](/src/gene_open_inverse/open_vocab_generalization_v1/__init__.py#L1-L2), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L1-L9)

## The Question: H1 Versus H2

The motivating evidence is a **natural experiment**, not a controlled one. Prior programme evidence (C-014) found `delta MBRU = -0.0103` on the K562 fold's 6255 training-atlas-unseen candidates, against `+0.0095` on the same fold's 1570 seen candidates. The two candidate sets were not assigned by anyone — they differ by which screen library measured them, and candidate novelty is entangled with context novelty. Two incompatible readings survive that observation: **H1** claims unseen candidates fail because their *static knowledge is poorly supported*; **H2** claims static knowledge *cannot extrapolate* an effect to an intervention with no response supervision, however well supported. The entire module exists to separate these two hypotheses, and its grading quantity is fixed by contract: budgeted intervention design utility (`delta_MBRU_effect_minus_base`), **never** response reconstruction accuracy, because the object being designed is an experiment list of size 10, 20 or 50, not a predicted expression vector.

Sources: [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L10-L19), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L83-L87)

## The Two-Axis Factorial and Deployment-Time Support Diagnostics

Generalization is formalized over two axes that are **never added together** — context novelty (C_seen/C_unseen) crossed with candidate novelty (G_seen/G_unseen):

| Regime | Interpretation |
|---|---|
| `C_seen × G_seen` | Interpolation reference |
| `C_seen × G_unseen` | Pure candidate transfer |
| `C_unseen × G_seen` | Pure context transfer (already established) |
| `C_unseen × G_unseen` | Joint open-vocabulary transfer |

To test H1 against H2, the module needs a notion of "how well supported" a candidate's static knowledge is — computed **from static features alone**, so it is available at deployment time for a gene nobody has ever perturbed. As `support.py` puts it: a quantity that needed the answer could not be used to decide whether to trust the answer. No uncertainty model is trained anywhere (`NO_OOD_DETECTOR`); these diagnostics describe and stratify, they never gate.

| Diagnostic | Definition | Role |
|---|---|---|
| `ridge_leverage` (primary) | `L_c = k_c^T (X^T X + λI)^{-1} k_c`, using the fitted ridge's own standardization and selected penalty | The ridge's own statement about extrapolation |
| `coverage_pattern` | `BOTH / STRING_ONLY / MAPKG_ONLY / NEITHER` from the frozen feature flags | Exact-match axis for support matching |
| `d10` (primary), `d1`/`d50` | Mean Euclidean distance to k nearest *unique* training identities | Neighbourhood density; k fixed pre-hoc, sensitivities reported not substituted |
| `string_degree`, `training_neighbours` | STRING graph degree and its overlap with the training atlas | Balance diagnostics only — never model features (`NO_NEW_CANDIDATE_EMBEDDING`) |

Two implementation details matter for correctness. First, leverage keeps the **null-space term explicitly**: with 1538 features and fewer training rows, the unspanned remainder is the dominant term, and dropping it would make every candidate look equally well supported. Second, neighbourhood distances exclude a candidate's *own* row from the reference set — the static feature vector is a pure function of the gene symbol, so an atlas-measured candidate would otherwise find itself at distance zero, contaminating precisely the seen-vs-unseen comparison this diagnostic exists to make.

Sources: [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L21-L29), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L108-L120), [support.py](/src/gene_open_inverse/open_vocab_generalization_v1/support.py#L1-L19), [support.py](/src/gene_open_inverse/open_vocab_generalization_v1/support.py#L168-L182), [support.py](/src/gene_open_inverse/open_vocab_generalization_v1/support.py#L108-L138), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L236-L239)

## Phase A: The Natural Unseen Audit

Phase A (`natural.py`) explains the natural unseen-candidate failure **without training anything new**. It runs only on the K562 fold — the only fold whose unseen pool is not degenerate (6255 candidates against a largest budget of 50; the other folds hold 25, 73 and 105). It refits the same three-context pooled V1 predictor under the same recipe and seeds, and first checks the refit reproduces the number it is trying to explain. Two observational questions are answered: does the deficit track static support (leverage quintiles `Q1_best_supported` → `Q5_weakest_supported`), and does it survive **support matching** — one-to-one, without-replacement matching of seen to unseen candidates, exact on coverage pattern and within a pre-registered caliper of 0.05 on both `leverage_percentile` and `d10_percentile` (0.02 as sensitivity), greedy in ascending joint caliper distance.

Both questions are observational, and the module treats them accordingly. After Phase A round 1 produced a decomposition that "does not behave like a decomposition" (every leverage stratum 3–7× more negative than the pool it partitions; the support-matched pool positive while its source pool is negative), size-matched **random-strata controls** were added on 2026-09-18 — the same pool size and stratum count, random membership, fixed seeds — so that if random strata reproduce the stratified numbers, the pre-registered reading does not survive. This is the pattern to internalize: a stratification is only evidence if a size-matched random stratification says nothing.

Sources: [natural.py](/src/gene_open_inverse/open_vocab_generalization_v1/natural.py#L1-L16), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L89-L98), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L119-L137), [natural.py](/src/gene_open_inverse/open_vocab_generalization_v1/natural.py#L60-L116), [natural.py](/src/gene_open_inverse/open_vocab_generalization_v1/natural.py#L119-L144)

## Phase B: Controlled Candidate Masking — The Decisive Experiment

Phase B (`masking.py`) **manufactures** the response-unseen condition instead of inheriting it. The candidate identity, its static knowledge, the evaluation pool, the queries, the base ranker and the graded utility are all held fixed; the single thing that changes is whether that identity's measured responses were available when the effect predictor was fitted. Masking folds are assigned deterministically from the candidate symbol alone via SHA-256 (`fold_assignment`), so they are outcome-independent and stable across contexts.

The module runs **two masking designs**, and the contract pre-registers which is primary *before any masked number exists*:

| Design | Mechanism | Status | Defect |
|---|---|---|---|
| `cross_context` | Holds out a whole context, trains on the other three, masks candidates in all three; neither arm has ever seen the held context's responses | **Primary evidence** | None — the clean factorial |
| `within_context` | Trains on one context, evaluates masked candidates in that same context | Reference only | Its SEEN arm fits on the evaluated candidate's *own graded response*, so `SEEN − MASKED` is an upper bound, and its interaction with leverage is **mechanically confounded** (a high-leverage row influences its own prediction more) |

Sources: [masking.py](/src/gene_open_inverse/open_vocab_generalization_v1/masking.py#L1-L31), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L31-L61), [masking.py](/src/gene_open_inverse/open_vocab_generalization_v1/masking.py#L51-L62), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L139-L155)

The full pipeline reuses the frozen four-context harness and predictor recipes:

```mermaid
flowchart LR
    subgraph PhaseB["Phase B: cross_context(held context)"]
        A["Full pooled atlas<br/>(3 training contexts)"] -->|"fit"| S["SEEN predictor"]
        A -->|"remove rows of<br/>masked fold M"| M["MASKED predictor fold M"]
        A -->|"remove rows of<br/>fold (M+1) mod 5"| C["SIZE_CONTROL predictor"]
        S --> E1["EFFECT_SEEN"]
        M --> E2["EFFECT_MASKED"]
        C --> E3["EFFECT_SIZE_CONTROL"]
        E1 & E2 & E3 --> EV["evaluate_arms on<br/>identical candidate mask"]
    end
    EV --> D1["exposure_value<br/>= SEEN − MASKED<br/>(upper bound)"]
    EV --> D2["exposure_value_size_controlled<br/>= SIZE_CONTROL − MASKED<br/>(primary)"]
    EV --> D3["atlas_shrinkage_cost<br/>= SEEN − SIZE_CONTROL"]
```

Three design decisions distinguish a careful masking study from a naive one:

**Refit everything the removal legally touches.** The response basis *and* the ridge are rebuilt inside the masked pool. A deployment in which the candidate was never measured is one in which it never entered the basis either — reusing the seen arm's basis would leak the masked responses through the very object the protocol says must be rebuilt.

**A third arm for the size confound.** Removing a candidate's rows also removes *rows*, and prior programme evidence (C-013) established that atlas size, not context diversity, drives distillation quality. So `SEEN − MASKED` cannot separate "this candidate was never measured" from "the atlas is a fifth smaller". The size control is elegantly free: fold M is controlled by the predictor that masked fold `(M + 1) mod 5`, fixed by the same hash rather than a draw, costing no extra fit. The primary quantity of record is `exposure_value_size_controlled`.

**A cross-fit homogeneity gate with teeth.** Mixing five fold predictors' per-candidate effects into one score row requires their shrinkage to agree, and the module knows the naive test cannot fail: `path.target_mean` is a penalty-free mean, and five pools sharing four-fifths of their rows always agree on its direction. The gate therefore checks the minimum pairwise cosine of **intercept reconstructions** (floor 0.99), that all folds selected the **same ridge penalty**, and that the **candidate-specific share ratio** stays within 1.05. Critically, the primary contrast is immune to this gate by construction — `EFFECT_MASKED` and `EFFECT_SIZE_CONTROL` mix the same five predictors permuted by one fold, so any mixing distortion is common to both and cancels; the gate governs only the secondary `SEEN − MASKED`, whose arms are not built alike.

> [!TIP]
> Pool sizing is fixed in the contract before the first fit, and for a specific reason: `MASK_FOLDS = 5` yields masked pools of K562 286, RPE1 254, Jurkat 290, HepG2 152. Moving the fold count after reading the sizes would make it "a chosen masking fold". Instead a primary-inclusion floor of 200 (four times the largest budget, so the largest budget never takes more than a quarter of the pool it ranks) is fixed; HepG2 is diagnostic-only in per-fold contrasts but still enters the cross-fitted full-pool contrast (pool of 764).

One K562-specific caveat is recorded rather than hidden: K562 is a **secondary** masking context because the frozen base ranker was trained on K562 G_fit responses, so a K562-masked candidate can retain response exposure *through the base* even after the effect branch loses it. Additionally, the module records an inherited defect in the frozen `cluster_bootstrap` (it resamples query *views*, not query *identities*) and reports a correct query-identity interval (`query_cluster_bootstrap`, resampling both views of a drawn identity together) beside every headline contrast rather than silently patching the frozen function.

Sources: [masking.py](/src/gene_open_inverse/open_vocab_generalization_v1/masking.py#L254-L296), [masking.py](/src/gene_open_inverse/open_vocab_generalization_v1/masking.py#L117-L155), [masking.py](/src/gene_open_inverse/open_vocab_generalization_v1/masking.py#L167-L215), [masking.py](/src/gene_open_inverse/open_vocab_generalization_v1/masking.py#L299-L390), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L149-L181), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L183-L194)

## Phase C: The Deployment Mixture and Support-Predicts-Harm

Phase C (`mixture.py`) addresses what a lab actually faces: a real candidate vocabulary is **neither all measured nor all unmeasured**. The pool, queries, base and graded utility are identical across every share; the only thing that moves is which candidates take their predicted effect from a predictor that never measured them. Shares of 25%, 50% and 75% are **nested by construction** — each candidate gets a fixed uniform value hashed from its identity, so whatever is unseen at 25% is unseen at 50% and 75%. A difference between shares is therefore about how much unseen material the pool holds, not about which candidates happened to be drawn.

The harm metric is precise about what a promotion is worth. A candidate that enters the top-B under the fused score but not under the base alone displaced someone; crediting it with its own utility would say nothing because pool candidates are not interchangeable. Instead, its **entrant value** is `utility(q, c) − mean utility of the candidates it displaced` — what the effect branch actually bought by promoting it. Section 21 of the programme then asks one question: `spearman(leverage_percentile, mean_entrant_value)` — does support predict the *sign* of what the effect branch buys? And per the contract, **no gate is built**: `NO_GATE_IN_THIS_MISSION` states explicitly that a support-aware gate is not implemented under any name; this mission only measures whether support predicts harm.

Sources: [mixture.py](/src/gene_open_inverse/open_vocab_generalization_v1/mixture.py#L1-L20), [mixture.py](/src/gene_open_inverse/open_vocab_generalization_v1/mixture.py#L41-L46), [mixture.py](/src/gene_open_inverse/open_vocab_generalization_v1/mixture.py#L84-L106), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L200-L219)

## Post-Hoc Confound Controls: Pool Size and Leverage Degeneracy

Two analysis scripts were added after the main phases ran, each exposing a confound that would otherwise have been read as signal:

**Pool-size curve (`poolsize.py`)** — added 2026-09-18 after the Phase A size-matched null came back. That null exposed something larger: random subsets of the 6255 unseen candidates give a *positive* delta MBRU at stratum size 1251, while the whole pool gives a *negative* one — same candidates, same predictor, same queries; only how many candidates the query must rank changed. Since C-014 compared 1570 seen against 6255 unseen, the seen-vs-unseen contrast is **confounded by pool size unless the curve is flat**. The mechanism is order statistics: the first B slots of a larger pool are filled by the largest order statistics of the score, so a score with systematic error puts more of its errors into the budget as the pool grows. The script measures delta MBRU against pool size (250 → 6255, three fixed seeds), separately inside the seen and unseen pools, and includes a **noise probe** — deliberately degraded scores (`row_z(base) + λ·row_z(noise)`) entering the fusion in exactly the effect branch's slot — which should trace the same curve shape if the mechanism is real. Only the *shape* of the curve is read, never its level.

**Leverage sensitivity (`leverage_sensitivity.py`)** — Phase A found the primary leverage is dominated by feature columns the training atlas never varies, whose standardized scale is the 1e-8 clip floor (arithmetically correct as a statement about extrapolation, but capable of dominating the whole diagnostic). This script recomputes the Phase B support terciles with those degenerate columns dropped — using the effect cosines cached by the masking run, refitting nothing — and reports the rank correlation between primary and restricted leverage. It is explicitly **a sensitivity, not a replacement**: the pre-registered primary stays as it is.

Sources: [poolsize.py](/src/gene_open_inverse/open_vocab_generalization_v1/poolsize.py#L1-L66), [poolsize.py](/src/gene_open_inverse/open_vocab_generalization_v1/poolsize.py#L70-L101), [leverage_sensitivity.py](/src/gene_open_inverse/open_vocab_generalization_v1/leverage_sensitivity.py#L1-L13), [leverage_sensitivity.py](/src/gene_open_inverse/open_vocab_generalization_v1/leverage_sensitivity.py#L31-L99), [natural.py](/src/gene_open_inverse/open_vocab_generalization_v1/natural.py#L147-L172)

## Independent Verification: A Script Must Not Be Its Own Witness

`verify_masking.py` implements the programme's Lesson L3: a run must not be its own only witness. It re-derives, from the cached packs and frozen assets alone, everything the masking run asserts — using **its own code rather than calling the run's**. It re-implements the fold rule from the symbols (`independent_folds`), rebuilds a context's masked training pool with a different loop than the run's, refits a predictor and checks the recorded penalty and held-out cosine reproduce to 1e-12, and re-ranks both arms with an independent ordering that **breaks ties differently on purpose** — so if the two implementations disagree, the size of the disagreement is the tie rate, reported rather than hidden. Operationally, it refuses to overwrite its own output and downgrades to FAIL rather than raising, so a failure is a recorded verdict, not a missing file. This is the same contract-and-protocol testing philosophy documented at [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern).

Sources: [verify_masking.py](/src/gene_open_inverse/open_vocab_generalization_v1/verify_masking.py#L1-L15), [verify_masking.py](/src/gene_open_inverse/open_vocab_generalization_v1/verify_masking.py#L44-L91), [verify_masking.py](/src/gene_open_inverse/open_vocab_generalization_v1/verify_masking.py#L94-L200)

## Module Interaction Map

```mermaid
flowchart TB
    CT["contract.py<br/>frozen before any number exists"] --> A & B & C & V
    SP["support.py<br/>leverage, d10, coverage"] --> A & B
    NAT["natural.py<br/>Phase A: audit + matching + controls"] --> B
    MSK["masking.py<br/>Phase B: controlled masking<br/>(primary: cross_context)"] --> C
    MIX["mixture.py<br/>Phase C: deployment mixture<br/>+ entrant value"] 
    PS["poolsize.py<br/>pool-size confound curve"] 
    LS["leverage_sensitivity.py<br/>degenerate-column sensitivity"]
    VM["verify_masking.py<br/>independent witness"]
    FC["four_context_v1<br/>packs, harness, predictors, evaluate"] -.frozen recipe reuse.-> A & B & C & PS & VM
```

All phases consume the frozen `four_context_v1` packs and predictor recipe unchanged — the contract lists what is inherited and never re-opened (frozen CLEAN_BASE scorer, CED architecture, basis rank, ridge penalty grid, fusion weight, budget set) and what the mission may conclude. The only four verdicts permitted are `STATIC_KNOWLEDGE_SUPPORT_LIMITED`, `MEASURED_CANDIDATE_COVERAGE_LIMITED`, `SUPPORT_DEPENDENT_OPEN_VOCABULARY`, and `OPEN_VOCABULARY_FAILURE_UNRESOLVED` — a closed verdict set that prevents the analysis from drifting into claims its design cannot support.

Sources: [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L62-L79), [contract.py](/src/gene_open_inverse/open_vocab_generalization_v1/contract.py#L221-L235), [masking.py](/src/gene_open_inverse/open_vocab_generalization_v1/masking.py#L439-L478)

> [!TIP]
> The deepest transferable pattern here is the **decomposition-with-matched-arms discipline**: every headline contrast (`exposure_value_size_controlled` in particular) is built from two arms assembled by the *same* mechanical procedure permuted by one fold, so any pipeline distortion is common to both and cancels — while the contrast whose arms are *not* built alike is demoted to a clearly-labelled upper bound. When designing an ablation, ask first: are my two arms symmetric with respect to every pipeline artifact except the factor under test?

## Reading Progression

This analysis presupposes the evaluation machinery graded on MBRU and the budgets B ∈ {10, 20, 50} described in [Budget Utility Metrics (BU@B)](15-budget-utility-metrics-buatb), the four data packs and the pooled ridge recipe it reuses from [Four-Context Data Packs](13-four-context-data-packs), and the baseline context set by [External Baselines: GEARS and CellNavi](16-external-baselines-gears-and-cellnavi). For how the frozen-function policy and evaluation firewalls govern choices like the recorded bootstrap defect, continue to [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls); for how late-stage corrections such as the pool-size curve and leverage sensitivity are governed, see [Post-Review Corrections and Revision History](21-post-review-corrections-and-revision-history).
