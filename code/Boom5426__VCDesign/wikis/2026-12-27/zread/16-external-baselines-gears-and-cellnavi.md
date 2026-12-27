

This page documents how `src/gene_open_inverse/external_baselines_v1` integrates two published methods — **GEARS** (a forward perturbation-response predictor) and **CellNavi** (a perturbation-classification foundation model) — into VCDesign's frozen evaluation closure. The module runs each method with its official code in an isolated environment, adapts only the I/O boundary, and grades every method (external and internal) on identical queries, pools, utilities, and budgets. After reading it you will understand the arm taxonomy, the legality rules that decide which regime each baseline may enter, the exact adapter mechanics for both methods, and how scores from all arms are unified into one canonical matrix format.

Sources: [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L1-L9), [evaluate.py](/src/gene_open_inverse/external_baselines_v1/evaluate.py#L1-L7)

## The Evaluation Closure and Its Taxonomy of Arms

The module's design anchor is `contract.py`, the machine-readable twin of the mission `EXTERNAL_BASELINE_AND_EVALUATION_CLOSURE_V1`. It freezes every decision that could bias the comparison: the three primary held contexts (`RPE1`, `HepG2`, `Jurkat`), the four training contexts (those plus `K562`), the two regimes (`SEEN` and `MASKED` over 5 mask folds), the random seed (`20260919`), the metric family (`BU@20` primary, with `BU@10`, `BU@50`, `MU@20`, `HvHit@20` companions), and the minimum PHR pool (200). Crucially, the contract also records the frozen provenance of VCDesign itself — `RIDGE_UNIT` (C-018 A1) is read from saved effects and never refitted, so the baseline comparison cannot silently become a retuning exercise.

Sources: [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L9-L33), [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L62-L76)

Every scoring method is placed into a taxonomy of six classes, from information-free (A) to diagnostic-only (F). This taxonomy, stored as the `TAXONOMY` mapping, is exported verbatim into the evaluation output so that readers of the results JSON see the classification alongside the numbers:

```mermaid
flowchart TD
    T["Arm taxonomy (contract.py TAXONOMY)"] --> A["A. random — RANDOM"]
    T --> B["B. goal-blind candidate prior — PRIOR (||raw CED|| magnitude)"]
    T --> C["C. direct inverse"]
    T --> D["D. forward-enumerate-retrieve"]
    T --> E["E. VCDesign"]
    T --> F["F. analysis-only oracle — ORACLE"]
    C --> C1["BASE (internal)"]
    C --> C2["CELLNAVI (published)"]
    C --> C3["CELLNAVI_NATIVE (Deviation 5)"]
    D --> D1["GEARS (published)"]
    D --> D2["INTERNAL_FTM (internal reference)"]
```

The nine main-table rows plus three companions are enumerated as string constants, each with an explicit legality statement:

| Arm constant | Taxonomy class | Legality (from `LEGALITY`) | Regime coverage |
|---|---|---|---|
| `RANDOM` | A. random | no information | SEEN + MASKED |
| `GOAL_BLIND_PRIOR` | B. goal-blind prior | strict legal, goal blind | SEEN + MASKED |
| `BASE` | C. direct inverse (and E. base) | strict legal | SEEN + MASKED |
| `CELLNAVI_DESIGN_COMPATIBLE` | C. direct inverse, published | measured-candidate; needs candidate's measured cells in a training context | SEEN only |
| `CELLNAVI_NATIVE_SCALE` | C. direct inverse, native class scale | same legality as CELLNAVI | SEEN only |
| `GEARS_FORWARD_ENUMERATE` | D. forward-enumerate-retrieve, published | strict legal in both regimes — no masked candidate response enters its fit | SEEN + MASKED |
| `INTERNAL_FORWARD_THEN_MATCH` | D. forward-then-match, internal | strict legal | SEEN + MASKED |
| `VCDESIGN_BASE_PLUS_RIDGE_UNIT` | E. VCDesign | strict legal | SEEN + MASKED |
| `MEASURED_RESPONSE_ORACLE` | F. oracle | `DIAGNOSTIC_ORACLE_NOT_DEPLOYABLE` — reads held-context measured response | analysis only |
| `RIDGE_UNIT_K562_ATLAS` | companion | strict legal; same K562 atlas as GEARS with the RIDGE_UNIT recipe | SEEN + MASKED |
| `PROFILED_SIGNATURE_RETRIEVAL` | companion | SEEN-only library retrieval on training-context signatures | SEEN only |

Sources: [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L22-L61), [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L34-L47)

## Baseline Legality: Why the Two Methods Sit in Different Classes

The legality distinction is the conceptual heart of the page. **GEARS is a forward model**: it fits a perturbation graph on K562 training cells and predicts a *shift* for any candidate identity whose gene is in its graph — including masked candidates — so it is "strict legal in both regimes: no candidate response of a masked identity enters its fit." **CellNavi is a classifier**: it scores a candidate by whether held-context query cells recognize the candidate's identity as a class, which requires that candidate's *measured* cells to exist in some training context — hence "SEEN only." The `ORACLE` arm exists solely as a diagnostic ceiling and is explicitly marked not deployable.

This asymmetry drives a deliberate handling convention: a candidate a method cannot represent gets a zero effect vector, which the frozen effect cosine scores 0 (`UNSCORED` in the contract); CellNavi's uncovered columns are additionally set to a sentinel `NOT_SCORED = -1.0e300` so the grader can never mistake an unrepresented candidate for a genuinely scored one.

> [!TIP]
> When reading any number in this module's output JSON, first check the arm's legality string and its `covered` mask — a "score" for an uncovered candidate is a structural artifact, not a method result.

Sources: [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L48-L63), [scores.py](/src/gene_open_inverse/external_baselines_v1/scores.py#L1-L18)

## The GEARS Adapter: From K562 Cells to Candidate Effects

The GEARS path is a three-stage pipeline split across two environments. `gears_data.py` runs in the **project environment** and builds one shared training cell pool; `gears_fit.py` runs in the dedicated **`pertbench` environment** with the official `cell-gears==0.1.2` package and performs `process`, `fit`, and `repro` stages; `scores.py` returns to the project environment to convert fitted shifts into arm scores.

```mermaid
flowchart LR
    D1["gears_data.py<br/>(project env)"] -->|"k562_gfit_gears.h5ad<br/>+ identities.json"| D2["gears_fit.py process<br/>GEARS new_data_process"]
    D2 --> D3["gears_fit.py fit<br/>SEEN fit + 5 fold-union fits"]
    D3 -->|"effects.npz:<br/>identities, delta, excluded"| D4["scores.py gears_effects<br/>firewall check + crossfit"]
    R1["gears_fit.py repro<br/>official tutorial gate"] -.->|"reproduction.json<br/>verdict"| D3
```

The data build is deliberately minimal: only anchor `G_fit` identities (the rows the internal `RIDGE_UNIT` may train on in K562) that also lie in GEARS's default perturbation graph (`gene2go_all` restricted to its essential-gene list) are kept, each capped at 16 cells chosen by a hashed, namespaced cell key, plus 4,096 hashed control cells. Expression is `log1p(CP10k)` computed over the full row and restricted to the frozen four-context gene axis `G_4` — the same normalization used by `four_context_v1.build`, so the two pipelines are numerically comparable. Masking is *not* applied here; this file is the one shared pool, and per-fit splits do the masking later.

Sources: [gears_data.py](/src/gene_open_inverse/external_baselines_v1/gears_data.py#L1-L9), [gears_data.py](/src/gene_open_inverse/external_baselines_v1/gears_data.py#L27-L55), [cells.py](/src/gene_open_inverse/external_baselines_v1/cells.py#L68-L79)

Cell selection is shared with CellNavi through `cells.py`, whose defining property is that **every selection is deterministic** (ascending rank of `SHA-256(namespace:key)`) and **label-driven** — rows are chosen from the `obs` identity column first, and only the chosen rows' expression is ever read from the backed h5ad. A K562 identity outside the anchor's `G_fit` role is never loaded, so no forbidden `G_check` expression is ever touched.

Sources: [cells.py](/src/gene_open_inverse/external_baselines_v1/cells.py#L1-L8), [cells.py](/src/gene_open_inverse/external_baselines_v1/cells.py#L20-L55)

The fit stage implements the frozen `GEARS_MASK_RULE` as a **fold union**: the MASKED fit for C-016 fold *f* excludes from `G_fit` every identity that is C-016-eligible and in fold *f* in *any* of the three held pools, so one fit serves all three held contexts and each held pool's masked set is a subset of it. Custom splits use a hashed 10% validation bucket (bucket 0 of modulus 10 under `GEARS_VAL_NAMESPACE`, order-invariant) with masked identities guaranteed absent — an invariant the split builder asserts and `test_protocol.py` tests independently. GEARS's `no_test` mode is engaged so no test pass runs, and official hyper-parameters (`hidden_size=64`, `epochs=20`, `lr=1e-3`, `weight_decay=5e-4`) are used with GEARS's own best-validation epoch.

Sources: [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L78-L92), [gears_fit.py](/src/gene_open_inverse/external_baselines_v1/gears_fit.py#L67-L94), [gears_fit.py](/src/gene_open_inverse/external_baselines_v1/gears_fit.py#L166-L195)

The prediction phase turns the fitted model into candidate *effects* rather than raw predictions: for every candidate identity of the three primary pools that lies in GEARS's perturbation graph, it computes the predicted shift `x_hat_c − x_s`. Because GEARS's model output is `f(pert) + x` (a perturbation shift added to a control baseline), the adapter **verifies** rather than assumes control invariance — it predicts for 8 hashed control cells and fails hard if the shift varies across them beyond a `1e-4` tolerance. The saved `effects.npz` records `identities`, `delta`, the gene axis, the `excluded` mask set, and the `training_identities`, which is exactly what the scoring layer later audits.

Sources: [gears_fit.py](/src/gene_open_inverse/external_baselines_v1/gears_fit.py#L1-L13), [gears_fit.py](/src/gene_open_inverse/external_baselines_v1/gears_fit.py#L197-L225)

Two adapter-specific engineering notes deserve attention. First, `SeriesSafeAnnData` is an environment shim with "no numerical change": GEARS 0.1.2 indexes `adata.X` with a pandas boolean Series, which the environment's scipy rejects, so the proxy converts such keys to the numpy arrays older scipy produced. Second, the official tutorial reproduction runs *as published* (the `norman` dataset, `simulation` split, seed 1) and gates on GEARS's own printed output — and the contract records the honest verdict `GEARS_OFFICIAL_REPRODUCTION_FAILED` (test composition 9/43/19/36 vs the target 9/52/18/37; headline Top-20 DE MSE 0.2456 vs 0.2540). Consequences are explicit in `GEARS_PLACEMENT`: GEARS is a **labelled companion outside the main table** (Deviation 4), flagged `DEGENERATE` because the collapse diagnostic (`GEARS_COLLAPSE_DIAGNOSTIC.json`) shows every fit predicts one perturbation-independent shift, so its ranking reduces to the tie rule.

> [!TIP]
> The honest failed-reproduction verdict plus the collapse diagnostic is the paper-grade lesson here: an external baseline can be *run correctly* and still produce a *degenerate ranking* — documenting both facts is stronger evidence than quietly substituting a tuned variant.

Sources: [gears_fit.py](/src/gene_open_inverse/external_baselines_v1/gears_fit.py#L36-L57), [gears_fit.py](/src/gene_open_inverse/external_baselines_v1/gears_fit.py#L117-L163), [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L93-L103)

## The CellNavi Adapter: Classification as an Inverse Baseline

CellNavi is integrated at the upstream commit `ea1660fc3057c63ecd849d506f24241bdc4b3f33` in its own **`cellnavi` environment**, again as an interface-only adapter. Its three stages are `repro`, `train`, and `infer`, and the module docstring states the boundary plainly: *nothing here reads a held-context utility; the class head is the official MLP*.

```mermaid
flowchart LR
    N1["cellnavi_data.py<br/>(project env, per held context)"] -->|"train.h5ad<br/>query.h5ad<br/>classes.json"| N2["cellnavi_fit.py train<br/>official trainer,<br/>class head widened"]
    N2 -->|"checkpoint-step-1000.pth"| N3["cellnavi_fit.py infer<br/>log_softmax per cell,<br/>mean per (query, view)"]
    N3 -->|"scores.npz:<br/>mean_log_prob"| N4["scores.py cellnavi_scores<br/>name-based mapping,<br/>SEEN regime only"]
    R2["cellnavi_fit.py repro<br/>tutorial checkpoint gate"] -.->|"reproduction.json<br/>accuracy 0.510 / F1 0.498"| N2
```

The data build constructs two files per held context. The **training file** contains raw-count cells of every identity the held context's `RIDGE_UNIT` SEEN fit may train on (anchor `G_fit` for K562; every usable identity for the other training contexts), drawn from the three *training* contexts only and capped at 32 hashed cells per (context, identity) — notably, no control cells are used, because CellNavi's released code never reads controls. The **query file** takes the held context's query identities at 16 hashed cells per (query, view), drawn from *that view's* batches so a view-v row's CellNavi input comes from the same batches that build its view-v query direction. The gene axis is the released CellNavi graph's genes in its column order; counts are filled only for graph genes present in `G_4`, and every other graph gene is zero and therefore never tokenized — so every arm in the mission sees the same measured gene universe.

Sources: [cellnavi_data.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_data.py#L1-L17), [cellnavi_data.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_data.py#L79-L113), [cellnavi_data.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_data.py#L114-L143)

Two surgical patches are applied to the official code, both documented as I/O-only or width-only changes. `_patch_classes` widens only the final linear layer of the official `FinetuneModel` because `n_cls` is hard-coded to 2058 upstream. `_patch_io` replaces the upstream distance-mask gather — which builds each cell's mask as `mtx[u][:, u]` on an int64 11,936×11,936 matrix (~195 MB copied per cell, 0.33 s measured) — with an int8 copy gathered via `np.ix_` (0.043 s), and a **self-check compares both gathers on a hashed 512-index set before any training or inference begins**, failing if the values differ. This is the module's canonical pattern for accelerating official code without touching its numerics.

Sources: [cellnavi_fit.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_fit.py#L1-L13), [cellnavi_fit.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_fit.py#L60-L72), [cellnavi_fit.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_fit.py#L75-L103)

The official reproduction gate is strict and hash-anchored: the released `pretrain_weights.pth` and tutorial `checkpoint-step-1000.pth` must match their recorded MD5s, then the released tutorial checkpoint is evaluated on the released test file via the notebook's gene-name route, and it must reproduce accuracy 0.510 and weighted F1 0.498 within 0.005 (three-decimal rounding of the published output) over 3,158 cells and 70 classes. Training itself fine-tunes from the pretrained weights with the official tutorial recipe (global batch 128, `nr_step` 1050, warmup 500, lr 0.001), and inference applies the official validation tokenization — no down-sampling, no truncation — scoring each cell by `log_softmax(logits)` and averaging per (query, view) at checkpoint step 1000.

Sources: [cellnavi_fit.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_fit.py#L123-L163), [cellnavi_fit.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_fit.py#L174-L202), [cellnavi_fit.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_fit.py#L205-L243), [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L105-L122)

The module also ships a **native-scale variant** (Deviation 5): `CELLNAVI_NATIVE_SCALE` rebuilds the class set as the held context's C-016 SEEN stratum — the candidate library the task actually ranks — instead of the default `all_training` rule, isolating the effect of class granularity on the classifier-based baseline. The `--subdir cellnavi_native` flag routes training and inference into a separate output tree with a deterministically different seed and port.

Sources: [cellnavi_data.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_data.py#L34-L39), [cellnavi_data.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_data.py#L160-L162), [cellnavi_fit.py](/src/gene_open_inverse/external_baselines_v1/cellnavi_fit.py#L246-L263)

## Side-by-Side: GEARS vs CellNavi as Integrated Baselines

| Dimension | GEARS | CellNavi |
|---|---|---|
| Method class | D. forward-enumerate-retrieve | C. direct inverse (classifier) |
| Upstream / package | snap-stanford/GEARS, `cell-gears==0.1.2` | DLS5-Omics/CellNavi, pinned commit `ea1660f…` |
| Adapter environment | `pertbench` | `cellnavi` |
| Training data | K562 `G_fit` ∩ perturbation graph, 16 cells/identity + 4,096 controls, log1p(CP10k) on `G_4` | All training-context identities, 32 cells/(context, identity), raw counts on graph genes ∩ `G_4`, no controls |
| Candidate scoring | Predicted shift `x_hat − x_s`, then frozen effect cosine | Mean `log_softmax(logits)[class of c]` over 16 query cells per (query, view) |
| Masking | Fold-union rule; one MASKED fit serves all three held pools | Not applicable — measured-candidate legality bars it from MASKED |
| Regime coverage | SEEN + MASKED (strict legal in both) | SEEN only |
| Reproduction gate | Official tutorial; **FAILED** honestly recorded (0.2456 vs 0.2540; composition mismatch) | Tutorial checkpoint; must hit accuracy 0.510 / weighted F1 0.498 ± 0.005 |
| Result placement | Labelled companion outside main table (Deviation 4), `DEGENERATE` | Main table (SEEN regime) + native-scale companion (Deviation 5) |
| Known deviation | Deviation 1: 16 cells/identity (was 32, compute) | Deviation 5: stratum classes; class-head width is the only training change |

Sources: [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L78-L122), [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L93-L103)

## Canonical Scores: One Matrix Format for Every Arm

`scores.py` is the unification layer: for each held context it builds `scores[regime][arm] = [view0, view1]` — float64 `[queries, pool]` matrices on the pool axis — plus the raw effect matrices for the effect-cosine predictors. Its self-sufficiency contract matters for reproduction: *a score file needs only the grader and the frozen pack utilities, so no model is rerun to reproduce a number*. Stochastic arms are seeded deterministically per (context, regime, view) from `RANDOM_SEED`, and every derived arm is assembled from frozen inputs: `BASE` from pack base scores, `INTERNAL_FTM` from C-018's saved unit effects, `VCDESIGN` from the frozen fusion `ev.fuse(base, cosine)`, `GEARS` from its fitted effects, `CELLNAVI` only in SEEN.

```mermaid
flowchart TD
    S1["scores.py: build(run, held, pack, genes, training_packs)"] --> S2["gears_effects: load SEEN + FOLD_0..4,<br/>verify firewall + coverage, crossfit MASKED"]
    S1 --> S3["cellnavi_scores: name-based class mapping,<br/>uncovered → NOT_SCORED"]
    S1 --> S4["ridge_k562_effects: A1 recipe on K562 atlas<br/>under GEARS fold-union masks"]
    S1 --> S5["profiles: PROFILED signature retrieval,<br/>held context excluded, fit masks respected"]
    S2 --> S6["effects[regime][arm] → dca.cosine_scores"]
    S3 --> S7["scores[SEEN][CELLNAVI...]<br/>SEEN only"]
    S4 --> S8["scores + effects → save()<br/>'regime|arm|view' keys"]
    S5 --> S8
    S8 --> E1["evaluate.py evaluate()"]
    S8 --> V1["verify.py independent witness"]
```

The GEARS loader doubles as a **leakage firewall**: `gears_effects` refuses to proceed unless each fold's saved `excluded` set contains the full held pool's masked set for that fold, the masked identities appear nowhere in `training_identities`, and coverage is identical between fits — any breach raises `RuntimeError` before a score is produced. For CellNavi, columns map strictly by class *name*, so class-index drift in the upstream model cannot silently corrupt the score matrix, and identification diagnostics (rank of the query's own class, per-cell top-1 accuracy) are captured alongside the design scores.

Sources: [scores.py](/src/gene_open_inverse/external_baselines_v1/scores.py#L1-L18), [scores.py](/src/gene_open_inverse/external_baselines_v1/scores.py#L25-L51), [scores.py](/src/gene_open_inverse/external_baselines_v1/scores.py#L60-L87), [scores.py](/src/gene_open_inverse/external_baselines_v1/scores.py#L108-L153)

## Grading: Provenance Gate, Contrasts, and Prediction-vs-Design

`evaluate.py` grades every arm on the same queries, the same C-016 stratum, the same self-exclusion, the same utilities, budgets, tie rule and query-gene cluster bootstrap. Before any contrast is computed, a **provenance gate** re-derives per-query MBRU for `VCDESIGN`, `BASE`, and the internal forward arm from the canonical scores and requires exact equality (max abs 0.0) with C-018's saved vectors — if the reconstruction drifts at all, evaluation aborts. Coverage is reported per arm inside the stratum, and a common-coverage sub-stratum (the intersection of all external arms' `covered` masks) is graded in parallel so readers can separate "the arm is worse" from "the arm sees fewer candidates."

Sources: [evaluate.py](/src/gene_open_inverse/external_baselines_v1/evaluate.py#L1-L7), [evaluate.py](/src/gene_open_inverse/external_baselines_v1/evaluate.py#L96-L115), [evaluate.py](/src/gene_open_inverse/external_baselines_v1/evaluate.py#L151-L152)

The headline statistics are **paired contrasts** with cluster bootstrap CIs and QWR: in MASKED, `VCDESIGN−BASE`, `VCDESIGN−GEARS`, `GEARS−BASE`, `GEARS−INTERNAL_FTM`, and `GEARS−RIDGE_K562`; in SEEN, the CellNavi pairs plus `VCDESIGN−CELLNAVI_NATIVE` and `VCDESIGN−PROFILED`, with companion contrasts at `BU@10/50`, `MU@20`, `HvHit@20`. Two analysis layers are GEARS-specific and worth noting. First, **open-vocabulary retention** compares each effect-cosine arm's `MASKED/SEEN` BU@20 ratio, measuring how much ranking survives identity masking. Second, **prediction_vs_design** asks whether a predictor's candidate-level quality (specific cosine after removing A1's common direction, per evidence E6) correlates with its downstream design BU@20 across estimator/atlas points — including the explicit `GEARS_vs_RIDGE_UNIT_same_K562_atlas` within-pair, which holds the atlas constant and varies only the estimator.

Sources: [evaluate.py](/src/gene_open_inverse/external_baselines_v1/evaluate.py#L181-L192), [evaluate.py](/src/gene_open_inverse/external_baselines_v1/evaluate.py#L203-L221), [evaluate.py](/src/gene_open_inverse/external_baselines_v1/evaluate.py#L256-L322)

The same harness also computes **PHR@20** (positive-hit rate against realized intervention value J) on a four-way sub-pool, gated by a reconstruction tolerance of `1e-5` on float32-stored responses; when a pack cannot support the sub-pool the status is the explicit sentinel `PHR_UNAVAILABLE_DUE_TO_PACK_LIMITATION` rather than a silently dropped row.

Sources: [contract.py](/src/gene_open_inverse/external_baselines_v1/contract.py#L71-L76), [evaluate.py](/src/gene_open_inverse/external_baselines_v1/evaluate.py#L121-L138)

## Independent Verification and Protocol Tests

Two layers defend the comparison's validity. `verify.py` is an **independent witness** (lesson L3) that imports no production scoring, metric, or PHR code: with its own cosine, row-z, crossfit, ranking, and realized-J loops it recomputes VCDesign's and GEARS's scores, CellNavi's name-mapped matrix, per-row BU@20 for the three headline arms, and PHR@20 in one context, then compares against the run at `1e-9`/`1e-12` tolerances and writes `VERIFICATION.json` with an explicit `all_pass` verdict.

Sources: [verify.py](/src/gene_open_inverse/external_baselines_v1/verify.py#L1-L9), [verify.py](/src/gene_open_inverse/external_baselines_v1/verify.py#L104-L150)

`test_protocol.py` is a data-free test suite whose stated purpose is to guard failures that "would otherwise look like a valid external comparison" — the exact class of bug that poisons baseline studies:

| Test | Failure it prevents |
|---|---|
| `test_01` quarter reconstruction gate | A corrupted quarter silently entering PHR grading |
| `test_02` realized J | PHR reading the grading side it should only grade with, or letting the grader move the action |
| `test_03` GEARS split | A masked identity leaking into a GEARS train/val split; split must be order-invariant |
| `test_04` CellNavi mapping | Positional (instead of name-based) class mapping; uncovered candidates being scored |
| `test_05` profiles | PROFILED signatures reading the held context or ignoring fit masks |
| `test_06` GEARS crossfit | Fold-fit selection errors, uncovered candidates getting nonzero effects, and a firewall that accepts a fit that failed to exclude |
| `test_10` fold union | A fold union smaller than any single held pool's mask |

Sources: [test_protocol.py](/src/gene_open_inverse/external_baselines_v1/test_protocol.py#L1-L2), [test_protocol.py](/src/gene_open_inverse/external_baselines_v1/test_protocol.py#L107-L118), [test_protocol.py](/src/gene_open_inverse/external_baselines_v1/test_protocol.py#L163-L200)

## Where to Go Next

To understand the budget metrics these baselines are graded on (BU@B, MU, HvHit), continue with [Budget Utility Metrics (BU@B)](15-budget-utility-metrics-buatb); for how the MASKED regime and identity masking enable the open-vocabulary claims this module measures retention for, see [Response Masking and Open-Vocabulary Analyses](17-response-masking-and-open-vocabulary-analyses). The data foundations the adapters consume are specified in [Four-Context Data Packs](13-four-context-data-packs), the firewall philosophy is formalized in [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls), and the end-to-end run orchestration — including the `pertbench`/`cellnavi` environment isolation pattern — is covered in [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-contracts). Deviations 1, 4, and 5 referenced throughout this page are catalogued with their justifications in [Post-Review Corrections and Revision History](21-post-review-corrections-and-revision-history).