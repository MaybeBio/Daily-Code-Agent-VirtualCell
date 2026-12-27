

The four-context data packs are the data foundation on which every scaling, generalization, and context-conditioned claim in VCDesign rests. This page explains what the packs contain, why they are built the way they are, how each pack is produced and independently verified, and how a raw pack becomes model input. Everything here is about the data layer; the models that consume it are covered in their own pages.

The module of record is `src/gene_open_inverse/four_context_v1`, described in the project map as the "K562/RPE1/HepG2/Jurkat data contracts" and driven by the entry point `python3 -m gene_open_inverse.four_context_v1.build`.

Sources: [PROJECT_STRUCTURE.md](/PROJECT_STRUCTURE.md#L5), [PROJECT_STRUCTURE.md](/PROJECT_STRUCTURE.md#L14-L22)

## The Four Contexts and Where They Come From

A "context" is one cell line measured under a uniform perturbation protocol: gene-level CRISPRi knockdown with dual sgRNAs, day 7, 10x 3' v3. The four contexts are fixed in the contract as the tuple `(K562, RPE1, HepG2, Jurkat)`, with K562 designated the anchor and HepG2/Jurkat the newly added contexts sourced from GEO accession GSE264667 ("Transcriptome-wide characterization of genetic perturbations").

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L56-L65)

The upstream provenance splits across two public resources: the Replogle et al. Perturb-seq release supplies the K562 genome-scale and RPE1 essential CRISPRi screens, while GEO GSE264667 supplies the HepG2 and Jurkat screens. Note the warning in the data-sources document: the K562 *genome-scale* screen must be used, not the K562 essential screen, because it defines the candidate universe for the primary setup.

Sources: [DATA_SOURCES.md](/DATA_SOURCES.md#L3-L15)

| Context | Role | Raw source | Raw file (HepG2/Jurkat) |
|---|---|---|---|
| K562 | Frozen anchor (never rebuilt) | Replogle genome-scale Perturb-seq release | — |
| RPE1 | Rebuilt via `build.py` | Replogle RPE1 essential CRISPRi screen | — |
| HepG2 | New context, rebuilt via `build.py` | GSE264667 | `GSE264667_hepg2_raw_singlecell_01.h5ad` (5,614,460,941 bytes) |
| Jurkat | New context, rebuilt via `build.py` | GSE264667 | `GSE264667_jurkat_raw_singlecell_01.h5ad` (9,366,490,264 bytes) |

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L56-L65), [manifest.py](/src/gene_open_inverse/four_context_v1/manifest.py#L25-L29), [DATA_SOURCES.md](/DATA_SOURCES.md#L3-L11)

## The Design Questions That Shaped the Packs

The contract file opens by freezing three pre-registered questions: whether a larger perturbation atlas improves the mapping from static knowledge to effect geometry (Q1), whether any improvement comes from more training rows or from more biological contexts (Q2), and whether conditioning on the source context beats candidate-only prediction on a cell line never seen in training (Q3). Q2 is the reason the pack design matters at all: a pooled atlas confounds row count with context diversity, so every scaling claim must be paired with a row-count-matched control where the only thing that varies is how many contexts the same number of rows came from.

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L1-L13)

This motivation is why the packs are per-context objects rather than one pooled matrix: a `Context` that stands alone is the unit a leave-one-context-out fold and a row-matched design can both operate on. The matched-budget rule is itself data-driven — "the largest budget every comparable arm can meet", computed from data properties alone and never from a model result — which is only possible because pack contents are pure measurement.

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L117-L126)

## Asymmetric Provenance: One Frozen Anchor, Three Rebuilt Contexts

The pack system is deliberately asymmetric, and the code declares rather than hides it. RPE1, HepG2, and Jurkat are produced by `build.py` — a single code path applied unchanged to each dataset — while K562 is loaded from frozen assets, because the anchor lock forbids rebuilding it. The asymmetry is safe for one verifiable reason: the anchor's source states carry exactly the definition `build.py` implements (the view-specific, perturbation-cell-incidence weighted mean of batch-specific normalized control pseudobulks), and the anchor's manifest records that `x_goal - x_source` reproduces the frozen response cache to 4.2e-06.

Sources: [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L1-L10)

Provenance for the two new raw H5ADs is anchored by a Phase 0 asset manifest that records, per file: original filename, accession, source URL, download timestamp, byte size, and SHA-256. The byte size is checked against the size the server advertised, because a ranged parallel download that silently loses a chunk produces a file that opens, reads, and is simply wrong in the middle — the manifest exists to catch exactly that failure mode.

Sources: [manifest.py](/src/gene_open_inverse/four_context_v1/manifest.py#L1-L14)

## The Uniform `Context` Object

Every consumer downstream sees the same object regardless of how the context was produced. The frozen `Context` dataclass carries the identity axis (`ids`), the gene axis (`genes`), the two-view response and source tensors as float32 — `responses[2, n, g]` is *perturbed minus matched control*, `sources[2, n, g]` is the matched control reference itself — plus four per-identity boolean gates: `usable` (depth gate passed in both views), `eligible` (the `QUERY_ELIGIBILITY_V1` gate), `train_ok`, and `query_ok`. Its `fit_rows` and `query_rows` properties compose those gates into training and evaluation index sets.

Sources: [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L35-L55)

Two loaders produce this object from the two provenance paths. `load_built` reads a Phase 2 build directory (the `.npy` artifacts documented below) and sets `train_ok`/`query_ok` to all-true, because outside the anchor there is no internal split. `load_anchor` reads the frozen K562 lock: training rows come from the anchor's `G_fit` role indices, query rows from `G_select`, and any attempt to make a sealed `G_check` identity reachable raises immediately — `G_check` rows are then dropped from every array the program can reach, and shapes are cross-checked against the source states and gene axis.

Sources: [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L81-L93), [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L96-L133)

The shared gene axis, **G₄**, is the sorted intersection of all four measured axes, computed once before any model runs. Restriction to a target axis (`_restrict`) raises a `KeyError` if a requested gene is absent — a context never silently reorders or fabricates columns. Critically, the historical K562 result keeps its 8248-gene axis and is not recomputed; the four-context program is a separate experiment on G₄.

Sources: [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L63-L79), [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L136-L142), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L28-L32)

```mermaid
classDiagram
    class Context {
        +str name
        +ndarray ids
        +ndarray genes
        +ndarray responses_2_n_g_float32
        +ndarray sources_2_n_g_float32
        +ndarray usable
        +ndarray eligible
        +ndarray train_ok
        +ndarray query_ok
        +fit_rows ndarray
        +query_rows ndarray
    }
    class BuildDirectory {
        sixteen npy artifacts
        FOUR_CONTEXT_BUILD_MANIFEST.json
    }
    class FrozenAnchorLock {
        K562 cache and source states
        G_check sealed
    }
    class common_gene_axis {
        G_4 sorted intersection
    }
    BuildDirectory --> Context : load_built
    FrozenAnchorLock --> Context : load_anchor
    common_gene_axis --> Context : _restrict to target axis
```

Sources: [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L63-L142)

## The Build Pipeline: Phase 0 → Phase 2 → Independent Verification

The pack lifecycle is a strictly ordered chain of single-purpose phases, each writing JSON or `.npy` records that later phases read rather than re-derive. Phase 0 hashes the raw downloads; Phase 1 audits the data and gates qualification; Phase 2 builds the pack; and a separate verifier re-derives the numbers afterward. Nothing in the chain trains or ranks a model.

Sources: [manifest.py](/src/gene_open_inverse/four_context_v1/manifest.py#L1-L14), [build.py](/src/gene_open_inverse/four_context_v1/build.py#L1-L11), [audit.py](/src/gene_open_inverse/four_context_v1/audit.py#L2-L12)

```mermaid
flowchart TD
    A["Phase 0: manifest.py<br/>SHA-256 + server-advertised size<br/>per raw H5AD"] --> B["Phase 1: audit.py<br/>data-property audit only<br/>8 hard qualification gates"]
    B --> C["Phase 2: build.py<br/>inherited measurement contract<br/>trains nothing, ranks nothing"]
    C --> D["16 .npy arrays +<br/>FOUR_CONTEXT_BUILD_MANIFEST.json"]
    D --> E["verify_build.py<br/>independent recomputation<br/>+ corruption witness must FAIL"]
    E --> F["contexts.load_built<br/>uniform Context object"]
    Z["Frozen K562 anchor assets"] --> G["contexts.load_anchor<br/>G_check sealed and dropped"]
    F --> H["harness.pack_context<br/>ContextPack cache"]
    G --> H
    H --> I["LOCO folds, matched arms,<br/>context residual consumers"]
```

Sources: [manifest.py](/src/gene_open_inverse/four_context_v1/manifest.py#L40-L70), [verify_build.py](/src/gene_open_inverse/four_context_v1/verify_build.py#L2-L12), [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L81-L93), [harness.py](/src/gene_open_inverse/four_context_v1/harness.py#L1-L8)

### Phase 1: the qualification audit

Phase 1 is an independent dataset audit that reads data properties only, never a model result. It resolves the three columns the measurement contract needs — perturbation identity, batch, control label — from declared priority lists fixed before looking at the files (e.g., perturbation candidates: `gene`, `gene_symbol`, `target_gene_name`, …; batch candidates: `gem_group`, `gemgroup`, `batch`, …). If resolution fails, the audit stops and reports the columns it did find rather than guessing.

Sources: [audit.py](/src/gene_open_inverse/four_context_v1/audit.py#L2-L12), [audit.py](/src/gene_open_inverse/four_context_v1/audit.py#L29-L33)

The audit also determines count semantics — raw counts versus already-normalized — because the inherited contract's library-size normalization and log1p are only meaningful on raw counts, and running them on a pre-normalized matrix would produce a plausible-looking response that no downstream stage would notice. The rule is concrete: every nonzero value integral and none negative means raw counts; a constant library size across cells indicates prior normalization.

Sources: [audit.py](/src/gene_open_inverse/four_context_v1/audit.py#L44-L77)

Qualification itself is a tuple of eight hard conditions frozen in the contract: gene-level CRISPRi knockdown, explicit non-targeting controls, batch/gemgroup structure, every retained batch has controls, minimum view cells in both sides, at least several hundred usable identities, a sufficient common gene axis, and no candidate response in inference features. The identity floor is fixed at `MIN_USABLE_IDENTITIES = 300` before the audit runs, and a failing condition is recorded as failed — never worked around by relaxing a threshold.

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L98-L108), [audit.py](/src/gene_open_inverse/four_context_v1/audit.py#L2-L8)

## Inside the Build: The Inherited Measurement Contract

`build.py` is explicitly *the anchor's recipe applied to a different dataset, not a recipe chosen for that dataset*. Nothing in it is retuned on the new data: library-size 1e4 normalization, log1p, per-batch control means, the identity-incidence-weighted control reference, the same A/B batch hash with the same namespace and seed, the same quarter refinement, the same minimum cell threshold, and the same `QUERY_ELIGIBILITY_V1` gate. The build record even declares `"trained_anything": False`.

Sources: [build.py](/src/gene_open_inverse/four_context_v1/build.py#L1-L11), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L15-L21), [build.py](/src/gene_open_inverse/four_context_v1/build.py#L236-L242)

The two-view structure is deterministic, not random. Each batch name is hashed — SHA-256 over `namespace|seed|batch`, first 8 bytes, lowest bit — to an A/B side under `REPLOGLE_BATCH_DISJOINT_V1`, and a second hash under `REPLOGLE_BATCH_QUAD_REFINEMENT_V1` yields quarter = `2*side + refinement`, giving four cross-fitting replicates per identity. The build asserts the quarter assignment is a refinement of the A/B split, and the identity-incidence weights per side drive the weighted control reference.

Sources: [build.py](/src/gene_open_inverse/four_context_v1/build.py#L33-L43), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L68-L74)

Computation is a single streaming pass (`accumulate`) over the backed H5AD in 16,384-cell chunks, accumulating per-side, per-quarter, and per-batch-control sums simultaneously. Two quiet correctness decisions are worth noting: the library-size denominator is computed on the full gene row *before* the gene-column restriction, because normalization is a property of the cell, not of which genes this program keeps; and duplicated gene symbols are dropped entirely — both copies — because with a name-addressed axis, deduplication would silently let one column win with no way to tell which was intended.

Sources: [build.py](/src/gene_open_inverse/four_context_v1/build.py#L46-L90), [build.py](/src/gene_open_inverse/four_context_v1/build.py#L118-L126)

Dual-guide datasets get one more identity decision: a cell's intervention is a property of the guide *pair*, resolved by the same module (`dualguide`) the audit reported from, so cross-gene or unparsed pairs leave the single-gene program entirely rather than being folded into one of their genes; controls are relabeled `__CONTROL__` and exclusion counts are recorded in the manifest. Finally, any batch carrying zero control cells aborts the build — the per-batch reference would be undefined and the contract forbids pooling.

Sources: [build.py](/src/gene_open_inverse/four_context_v1/build.py#L133-L156), [build.py](/src/gene_open_inverse/four_context_v1/build.py#L184-L187)

| Constant | Value | Role in every pack |
|---|---|---|
| `LIBRARY_TARGET` | 1.0e4 | library-size normalization target |
| `MIN_VIEW_CELLS` | 25 | minimum cells per identity in *both* A/B views |
| `VIEW_SEED` | 20260914 | hash seed for A/B and quarter assignment |
| `VIEW_NAMESPACE` | `REPLOGLE_BATCH_DISJOINT_V1` | A/B hash domain |
| `QUAD_NAMESPACE` | `REPLOGLE_BATCH_QUAD_REFINEMENT_V1` | quarter refinement domain |
| `ELIGIBILITY_FDR` | 0.05 | `QUERY_ELIGIBILITY_V1` FDR |
| `MIN_USABLE_IDENTITIES` | 300 | hard Phase 1 floor |
| `INHERITED_FROM` | frozen K562 lock, `VCDesign_FINAL_LOCK_2026-09-18.md` | provenance of the recipe |

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L68-L74), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L98-L108)

## What Lands on Disk: The Build Artifacts

A Phase 2 build directory is a self-contained pack: fifteen `.npy` arrays plus one manifest. The manifest records the resolved columns, batch structure (total, side A/B, per-quarter, control cells per batch), identity counts (nominal, depth-eligible, usable), the query gate with its FDR and eligibility fraction, the training/query/candidate rules in force, four-way eligibility, and excluded bad-library cells — enough for any later reader to reconstruct exactly what was done without reading the build's code.

Sources: [build.py](/src/gene_open_inverse/four_context_v1/build.py#L236-L272), [build.py](/src/gene_open_inverse/four_context_v1/build.py#L272-L289)

| Artifact | Shape | Meaning |
|---|---|---|
| `identity_axis.npy` | `[n]` | perturbation identity symbols |
| `gene_axis.npy` | `[g]` | retained gene symbols (duplicates dropped) |
| `side_responses.npy` | `[2, n, g]` float32 | perturbed minus matched control, per A/B view |
| `side_sources.npy` | `[2, n, g]` float32 | the matched control reference itself |
| `control_mean.npy` | `[b, g]` float32 | per-batch normalized control mean |
| `quarter_responses.npy` | `[4, n, g]` | quarter-refined responses for cross-fitting |
| `batch_axis / batch_side / batch_quarter.npy` | `[b]` | batch names, A/B bit, quarter index |
| `incidence.npy` | `[n, b]` | identity × batch cell incidence (reference weights) |
| `cells_by_side.npy` | `[n, 2]` | cells per identity per view (depth gate input) |
| `control_per_batch.npy` | `[b]` | control cells per batch (must be nonzero) |
| `usable / eligible / four_way_eligible.npy` | `[n]` bool | depth gate / query eligibility / four-way gate |
| `FOUR_CONTEXT_BUILD_MANIFEST.json` | — | counts, rules, and runtime provenance |

Sources: [build.py](/src/gene_open_inverse/four_context_v1/build.py#L200-L230), [build.py](/src/gene_open_inverse/four_context_v1/build.py#L272-L289)

Note the zeroing discipline: responses and sources are explicitly zeroed wherever `usable` is false, and quarter responses wherever the four-way gate fails, so a stale value can never masquerade as a measurement. Eligibility itself comes from the cross-view Gram of usable responses passed through `gt.eligibility` at the frozen FDR, then scattered back onto the full identity axis.

Sources: [build.py](/src/gene_open_inverse/four_context_v1/build.py#L210-L230), [build.py](/src/gene_open_inverse/four_context_v1/build.py#L232-L235)

## Verification as a Contract: Float32 Storage Awareness and the Corruption Witness

Every pack is verified by `verify_build.py`, a deliberately separate implementation that imports none of the builder's accumulation code: it rederives the split bits from the written rule, re-derives which gene columns were kept from the written axis, and recomputes sampled responses by reading exactly the cells of selected identities and controls — in a different order and with different arithmetic grouping than the streaming pass. Sampling is fixed: up to 4 batches and 12 identities under seed 20260918, and that same sampler defines what the corruption witness corrupts, so the witness always hits something the verifier inspects.

Sources: [verify_build.py](/src/gene_open_inverse/four_context_v1/verify_build.py#L2-L12), [verify_build.py](/src/gene_open_inverse/four_context_v1/verify_build.py#L31-L48)

The numeric gate is a frozen contract, `RESPONSE_ASSET_VERIFIER_CONTRACT_V1_FLOAT32_STORAGE_AWARE`, and its history is instructive. Two earlier RPE1 verification rounds failed without any build defect: round one compared a float32 accumulation against the build's float64 accumulation (measuring numpy's dtype, not agreement), and round two failed at ~1e-07 against a 1e-08 bound because the artifact is *stored* as float32 — two float64 values 1e-12 apart can straddle a float32 rounding boundary and land a whole ULP apart. The bound therefore compares after casting: `|x_stored − x_expected32| ≤ 2·eps32·max(|x_expected32|, 1)`.

Sources: [storage.py](/src/gene_open_inverse/four_context_v1/storage.py#L3-L24), [storage.py](/src/gene_open_inverse/four_context_v1/storage.py#L43-L51)

> [!TIP]
> The `max(|x_expected32|, 1)` floor in the verification bound is load-bearing: a response is a difference of two order-one quantities, so near cancellation the result is tiny while its absolute error is still inherited from the operands. A purely relative or ULP-based bound would demand precision the subtraction itself destroyed; the floor makes the bound absolute (~2.4e-07) below magnitude one and relative above it.

Sources: [storage.py](/src/gene_open_inverse/four_context_v1/storage.py#L26-L36)

The gate is proven to *fire*, not just to pass. `corrupt_for_witness` introduces exactly one element perturbation of 1e-3 — four orders of magnitude above the storage bound and the size of a genuine pipeline defect — and its own post-condition raises if the corruption did not change exactly one element. That post-condition exists because of two documented witness failures: in one round a corrupted element landed outside the verifier's 12-identity sample (about a 99-in-100 miss by construction), and in the next, a non-contiguous fancy-indexed block made `reshape(-1)` return a copy, so the write-through "corruption" never landed at all. The verification report records a witness that fails to fail as itself a failure.

Sources: [storage.py](/src/gene_open_inverse/four_context_v1/storage.py#L97-L134), [dataset_doc.py](/src/gene_open_inverse/four_context_v1/dataset_doc.py#L73-L85)

| Round | Symptom | Root cause (now guarded against) |
|---|---|---|
| 1 | mismatch at 2.4e-06 | float32 accumulator compared against float64 accumulation |
| 2 | 4.77e-07 / 1.19e-07 vs a 1e-08 bound | float32 *storage* ULP: 1e-12 float64 gaps straddle rounding boundaries |
| 3 | corrupted asset reported as passing | witness corrupted outside the verifier's 12-identity sample |
| 4 | corrupted asset reported as passing | non-contiguous block made `reshape(-1)` a copy; corruption never landed |

Sources: [storage.py](/src/gene_open_inverse/four_context_v1/storage.py#L3-L17), [storage.py](/src/gene_open_inverse/four_context_v1/storage.py#L97-L134)

The per-context dataset audit document assembles these verdicts from the JSON artifacts on disk — every number read, never transcribed — so the document cannot drift from the run that produced it, and all contexts are verified under the same frozen tolerance with no per-context exceptions.

Sources: [dataset_doc.py](/src/gene_open_inverse/four_context_v1/dataset_doc.py#L1-L8), [dataset_doc.py](/src/gene_open_inverse/four_context_v1/dataset_doc.py#L73-L85)

## Split Rules, the Sealed Anchor, and the Deployment Firewall

There is deliberately no hash split inside a context. In a leave-one-context-out fold the held context contributes no training row at all, so nothing it is graded on could have fitted the predictor — and splitting it further would only throw away half its queries. The one exception is the anchor: because the shared base ranker was trained on K562's `G_fit` identities, K562 trains on `G_fit` and is queried on `G_select` alone, so the base is never evaluated in sample; `G_check` is dropped entirely and never opened.

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L76-L95), [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L11-L18)

| Context | Training rows | Evaluation queries |
|---|---|---|
| K562 | usable identities in the anchor `G_fit` role | usable + eligible identities in the anchor `G_select` role |
| RPE1 | every usable identity | every usable and eligible identity |
| HepG2 | every usable identity | every usable and eligible identity |
| Jurkat | every usable identity | every usable and eligible identity |

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L83-L95)

Candidate scope is uniform across contexts: every usable identity in the context, whatever its training role. One honest caveat is documented alongside: `G_select` is a selection split, not a blind one, so K562 absolute numbers are optimistic for the base — the reported quantities are paired differences under that same base, which is the comparability contract the rest of the program honors. Relatedly, candidate pool sizes differ severalfold between contexts, so absolute MBRU is not comparable across contexts and cannot rank how hard a context is; only paired differences between arms inside one context are comparable.

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L95), [contexts.py](/src/gene_open_inverse/four_context_v1/contexts.py#L15-L18), [dataset_doc.py](/src/gene_open_inverse/four_context_v1/dataset_doc.py#L155-L165)

The packs also encode a deployment firewall at the contract level. Legal deployment inputs are candidate static knowledge and the source or control state; forbidden inputs are the candidate perturbed state, the target perturbation outcome, and the held-context candidate response — and the qualification condition `no_candidate_response_in_inference_features` enforces the same rule at data level before any model exists. The evaluation-firewall implications are covered in depth on the dedicated leakage page.

Sources: [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L163-L170), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L98-L107)

## From Pack to Model Input: `ContextPack`

The bridge from data pack to experiments is `harness.ContextPack`, and its raison d'être is stated in the module docstring: the base ranker, the candidate features, and the graded utility are properties of a *context*, not of a fold, so they are computed once per context and reused by every arm and every atlas size — if they were rebuilt per arm, a difference between arms could come from a rebuild rather than from the arm.

Sources: [harness.py](/src/gene_open_inverse/four_context_v1/harness.py#L1-L8)

A `ContextPack` holds the candidate pool reduced to usable rows, the query subsets, the two-view response and source tensors on G₄, static knowledge features with their modality-present masks, two fixed `[queries, pool]` base-score matrices from the frozen K562 `CLEAN_BASE` scorer, two graded cross-view utility matrices, and the fit mask. It is cached to `{name}.npz` plus a verification JSON precisely "so the base ranker runs exactly once".

Sources: [harness.py](/src/gene_open_inverse/four_context_v1/harness.py#L28-L46), [harness.py](/src/gene_open_inverse/four_context_v1/harness.py#L158-L191)

Embedding into the base scorer is symmetric by construction: `anchor_bridge` locates each G₄ gene on the frozen anchor's 8248-gene axis and raises if any gene is missing, and `embed` places G₄ values on that axis with zeros everywhere else — *every context, the anchor included*, is embedded identically. The base model is loaded read-only and never trained or adapted here, honoring the contract's rule that the reference ranker is "never retrained, never adapted and never told which context it is looking at".

Sources: [harness.py](/src/gene_open_inverse/four_context_v1/harness.py#L48-L69), [harness.py](/src/gene_open_inverse/four_context_v1/harness.py#L72-L77), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L34-L43)

> [!TIP]
> Leaving K562 on its full 8248 genes while other contexts carried only ~G₄ would have made the base stronger in one fold for a reason unrelated to the question being asked. Embedding all four contexts onto the same axis keeps the base's per-context strength差异 attributable to training provenance alone — a deliberate asymmetry the contract declares rather than corrects.

Sources: [harness.py](/src/gene_open_inverse/four_context_v1/harness.py#L58-L69), [contract.py](/src/gene_open_inverse/four_context_v1/contract.py#L36-L41)

Downstream, `training_pool` concatenates `C_fit` rows from the named contexts into one training pool with per-context identity keys (`context|identity`), which is the exact interface the leave-one-context-out folds, row-matched arms, and context-residual models consume.

Sources: [harness.py](/src/gene_open_inverse/four_context_v1/harness.py#L140-L153)

## Where to Go Next

The data packs are the middle layer of the Data Foundations section. Recommended reading order from here:

- **Forward**: [STRING and MAP-KG Knowledge Features](14-string-and-map-kg-knowledge-features) explains the static knowledge modalities that `pack_context` stores as the `features` and `present` arrays of each pack.
- **Upstream**: [Training Pipeline and Locked Checkpoints](12-training-pipeline-and-locked-checkpoints) and [Dual-Encoder Capability Model](11-dual-encoder-capability-model) cover how the frozen K562 `CLEAN_BASE` scorer — the fixed reference embedded into every pack — was produced.
- **Downstream**: [Budget Utility Metrics (BU@B)](15-budget-utility-metrics-buatb) defines the graded utility matrices cached in each `ContextPack`, and [Response Masking and Open-Vocabulary Analyses](17-response-masking-and-open-vocabulary-analyses) covers candidate-strata analyses (`SEEN_CANDIDATE`/`UNSEEN_CANDIDATE`/`COMMON4`) declared in the pack contract.
- **Guarantees**: [Verifying the Frozen Data Release](4-verifying-the-frozen-data-release) covers SHA-256 verification of the companion release, [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls) expands the deployment firewall encoded in the contract, and [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-contracts) gives the full command sequence including the Phase 0–2 build stages.