

This page documents the **fusion axis** of the Virtual Tissue benchmark: how per-modality encoder outputs — H&E, Visium RNA, PhenoCycler protein — are combined into a single joint latent, and how learned spatial-omics integration methods are folded into that same comparison grid. It covers the design rationale, the tiered method scope, the interface contract every fusion method must satisfy, and how fusion quality will be judged. **Important framing**: as of this writing the repository contains no fusion implementation — `src/model/` holds only an (empty) `__init__.py` and `pyproject.toml` declares no runtime dependencies — so everything here is verified design intent from the project proposal, not shipped code.

Sources: [project_proposal.md](project_proposal.md#L187-L203), [pyproject.toml](pyproject.toml#L1-L10)

## Position in the Benchmark: The Sixth Axis

The benchmark deliberately varies one thing at a time. Section 4.1 of the proposal defines **six experimental axes**: H&E image encoders, Visium RNA encoders, PhenoCycler protein encoders, joint H&E+protein encoders, H&E→protein translators, and — the subject of this page — **fusion strategies**. Specimens, registration, spatial units, probe types, embedding dimensionality and splits are held constant (§4.2). Because encoders are frozen, any performance difference on the fusion axis is attributable to *how modalities are combined*, not to which backbone was used. This produces the benchmark's central grid: each encoder combination runs through each fusion operator.

The fusion axis itself is a hierarchy of four levels, from trivial references up to full learned integration systems:

| Level | Inputs | Mechanism | Role in the benchmark |
|---|---|---|---|
| **Single-modality** | One of the three | Unimodal latent used directly | Reference; every metric computed on a joint latent also gets a unimodal reference number |
| **Pairwise** | H&E+RNA, H&E+protein, or RNA+protein | Any of the fusion mechanisms below | Isolates which modality pair contributes what |
| **Tri-modal** | All three | Early fusion (concatenation), late fusion (prediction averaging), cross-attention | The simple, interpretable members of the fusion family |
| **Learned integration methods** | Per-spot/cell feature matrices from any encoder set | Treated as fusion operators; reference points include COSIE, StabMap, SpaMosaic, HESCAPE-style contrastive alignment | The established baselines a new fusion of foundation-model embeddings must beat |

Sources: [project_proposal.md](project_proposal.md#L168-L191), [project_proposal.md](project_proposal.md#L204-L209)

Before reading the architecture diagram: the pipeline's shape follows from one constraint in the proposal — integration methods "take per-modality features of the same spots or cells and return one joint latent" (rationale point 1), so fusion sits *between* the frozen encoders and the evaluation toolkit, consuming embeddings rather than raw data.

```mermaid
flowchart LR
    subgraph Encoders["Frozen encoder grid (axis i-v)"]
        HE["H&amp;E encoder"]
        RNA["Visium RNA encoder"]
        PC["PhenoCycler protein encoder"]
    end
    subgraph Fusion["Fusion axis (vi)"]
        EARLY["Early: concatenation"]
        LATE["Late: prediction averaging"]
        XATT["Intermediate: cross-attention"]
        INT["Learned integration<br/>SpatialGlue / MISO / SpaMV / Tier 2"]
    end
    J[("Joint latent")]
    U[("Unimodal latents<br/>reference")]
    HE --> EARLY
    HE --> XATT
    HE --> INT
    RNA --> EARLY
    RNA --> LATE
    RNA --> XATT
    RNA --> INT
    PC --> EARLY
    PC --> LATE
    PC --> XATT
    PC --> INT
    HE --> U
    RNA --> U
    PC --> U
    EARLY --> J
    LATE --> J
    XATT --> J
    INT --> J
    J --> EVAL["Aim 1 metrics A-E<br/>Aim 2 probes / SAE / LEACE"]
    U --> EVAL
```

The concept the README illustrates — three modalities feeding one shared representation, with honest uncertainty when a measurement is missing — is precisely what every entry on this axis must produce:

![Concept sketch: three modalities feed one shared representation that outputs a cell-resolved tissue map, and the uncertainty widens as modalities are removed](https://github.com/unaite-bio/virtual-tissue/blob/main/assets/readme/concept.gif?raw=true)

Sources: [project_proposal.md](project_proposal.md#L187-L191), [README.md](README.md#L29-L36)

## Why Integration Methods Are Treated as Fusion Operators

The most consequential design decision on this page is the proposal's answer to open question 1 — *"Do we include integration methods (COSIE, StabMap) or only pretrained encoders plus simple fusion?"* — resolved as: **include them, as fusion operators applied on top of fixed encoder outputs**. The proposal gives five reasons, each of which has a concrete consequence for how the benchmark is built:

| # | Rationale (from the proposal) | Design consequence |
|---|---|---|
| 1 | **They perform the same function.** Concatenation, averaging and cross-attention are just the simplest members of the same family as integration methods (early, late and intermediate fusion) | One unified comparison axis instead of two separate leaderboards |
| 2 | **They are compatible with holding encoders constant.** Most accept an arbitrary per-spot feature matrix (many default to PCA input), so they run on top of each encoder's embeddings, giving an encoder × fuser grid. Methods requiring raw counts (e.g. totalVI) are reported as end-to-end entries | Wrapper interface consumes embeddings; count-dependent methods are flagged separately |
| 3 | **Aim 1 cannot be answered without them.** Whether integration forces agreement where the biology disagrees depends on the integration objective — contrastive alignment rewards shared information; methods with explicit shared/modality-specific latents (e.g. SpaMV) can be tested for underlap preservation | Metric families (overlap, underlap, over-alignment) are defined to discriminate *between* integration objectives |
| 4 | **They are the established baselines for fusion.** Just as PCA is the baseline for expression encoders (Hou et al., 2026), established integration methods are the baseline a new fusion of foundation-model embeddings has to beat | Learned-integration results define the bar for tri-modal foundation-model fusion |
| 5 | **They map onto the section design.** The integration literature's vertical (same section) vs diagonal/mosaic (different sections or partially missing modalities) categories correspond to the benchmark's same- vs adjacent-section calibration and incomplete-modality settings | Results reported separately for same-section and adjacent-section configurations (§4.5) |

Sources: [project_proposal.md](project_proposal.md#L193-L198), [project_proposal.md](project_proposal.md#L333-L334)

## The Tiered Method Scope

Not every published integration method enters the benchmark. The proposal applies an **admission contract** and a two-tier priority ordering, plus one special-purpose matcher.

### The admission contract

Three rules govern which methods qualify (proposed scope, §4.1 vi):

1. **Latent exposure is mandatory.** Each method must expose a joint latent usable by probes, sparse autoencoders (SAEs) and LEACE.
2. **Cluster-label-only methods are excluded.** Anything that outputs only cluster labels cannot support Aim 2's latent surgery.
3. **Equal hyperparameter budget for all.** Many library defaults were tuned on the public lymph-node CytAssist data, so defaults cannot be trusted as-is.

> [!TIP]
> Rule 3 is an easy trap for implementers: running SpatialGlue or MISO with paper defaults would silently import a tuning bias toward a dataset that also appears in the benchmark's public supporting data. Re-tune under the equal budget on the benchmark's own data, and record the budget in the wrapper.

Sources: [project_proposal.md](project_proposal.md#L200), [project_proposal.md](project_proposal.md#L413)

### Tier 1 — distinct fusion principles

Tier 1 methods were chosen because each represents a **different integration principle** relevant to a specific benchmark question:

| Method | Principle | Why it earns Tier 1 |
|---|---|---|
| **SpatialGlue** | Graph + dual attention | Developed on Visium RNA + protein — the closest training setting to this benchmark's anchor data |
| **MISO** | Adds histology features to omics and models pairwise interactions | Brings morphology into an omics-centric integration, matching the H&E+RNA and H&E+protein pairwise conditions |
| **SpaMV** | Explicit shared vs modality-specific latents | A direct test of underlap — whether modality-specific information survives integration |

The Tier 1 entry in the proposal names these three and continues with further methods in the source document. Underlying references are recorded in the proposal's reference list (SpatialGlue, Nat Methods 2024; MISO, Nat Methods 2025; SpaMV, Nat Commun 2026).

Sources: [project_proposal.md](project_proposal.md#L201), [project_proposal.md](project_proposal.md#L385-L388)

### Tier 2 — if time allows

The second tier broadens principle coverage: **GROVER** (tri-modal including histology), **spEMO**, **PHARAOH**, **COSMOS**, **PRAGA**, **SpaMode**, **StabMap**, **MultiVI**, and **HESCAPE-style contrastive alignment**. These are included only if schedule permits; Tier 1 is the committed scope.

Sources: [project_proposal.md](project_proposal.md#L202)

### MaxFuse — cell ↔ spot matching as a special operator

**MaxFuse** sits outside the tier list but on the same axis. It is designed for *weak linkage* — few, weakly correlated linked features — and is assigned to matching PhenoCycler single cells to Visium RNA spots. The proposal notes this is exactly the PD-L1 situation: weak RNA–protein linkage. MaxFuse therefore serves the Q1 discordance tests as ground-truth plumbing (cell-to-pseudospot assignment) rather than as a competing joint latent.

Sources: [project_proposal.md](project_proposal.md#L203), [project_proposal.md](project_proposal.md#L253-L258)

## The Joint Latent Contract and Wrapper Architecture

Every fusion entry — from naive concatenation to a full integration framework — must deliver the same artifact downstream: a **joint latent**, paired with the unimodal latents that serve as its reference. This is what makes the encoder × fuser grid mechanically possible and what lets one evaluation toolkit score every entry identically. The proposal assigns ownership of this layer to workstream 5 (*Evaluation & fusion*: "Probe library, fusion strategies and integration-method wrappers, Aim 1 integration metrics (including PID), controls, results dashboard"), with each modality lead responsible for exposing their encoders' latents in a common format.

The module interaction diagram below shows the intended wrapper architecture. Note what each wrapper must handle: per-spot feature ingestion (often PCA-input by default), hyperparameter re-tuning under equal budget, and latent extraction — while MaxFuse contributes cell↔spot assignments rather than a joint latent.

```mermaid
flowchart TB
    subgraph W["Integration-method wrappers (src/model, workstream 5)"]
        W1["SpatialGlue wrapper"]
        W2["MISO wrapper"]
        W3["SpaMV wrapper"]
        W4["Tier 2 wrappers"]
        W5["MaxFuse matcher"]
    end
    C["Common latent contract:<br/>joint latent + unimodal latents,<br/>PCA to fixed dimension (as in HEST)"]
    W1 --> C
    W2 --> C
    W3 --> C
    W4 --> C
    W5 -. "cell-to-spot assignments<br/>for Q1/Q2 ground truth" .-> C
    C --> PR["Probe library<br/>linear/ridge + TabPFN or MLP"]
    C --> SA["SAE feature extraction"]
    C --> LE["LEACE concept erasure"]
    C --> ME["Aim 1 metric families A-E"]
```

Three constraints from §4.2 shape this contract directly: embeddings are reduced by PCA to a fixed dimension (as in HEST), probe type is standardized (linear/ridge plus one non-linear probe), and splits and seeds are fixed — all so that observed differences isolate the fusion operator itself.

> [!TIP]
> When designing the wrapper API, treat "expose a joint latent" as the only guaranteed output: prediction-averaging (late fusion) operators must still materialize a latent to satisfy the contract, and cluster-label-only methods are rejected at admission. Designing for the contract up front prevents discovering at evaluation time that a method cannot feed probes, SAEs or LEACE.

Sources: [project_proposal.md](project_proposal.md#L200-L209), [project_proposal.md](project_proposal.md#L324-L328)

## How Fusion Quality Will Be Judged

Aim 1's metric framework is built to discriminate between fusion operators, not merely to score them. All metrics are computed on each joint latent **and** on each unimodal latent, so every number has a unimodal reference; results are reported per metric family rather than aggregated, since rankings depend on the metric. The mapping between metric families and what they reveal about a fusion operator:

| Family | What it asks of the fusion operator | Headline instruments | Detail page |
|---|---|---|---|
| **A. Overlap** | Is shared cross-modal information captured? | Linear CKA, mutual-kNN alignment, FOSCTTM, cross-modal retrieval, cross-modal prediction R², PID redundancy | [Overlap Metrics](18-overlap-metrics-for-shared-information) |
| **B. Underlap** | Is modality-specific information lost? | Retention ratio (joint vs unimodal probe performance), kNN-graph Jaccard preservation, PID uniqueness/synergy, perceptual score, shared/private decomposition | [Underlap Metrics](19-underlap-metrics-for-modality-specific-information) |
| **C. Over-alignment** | Does integration force agreement where biology disagrees? | Discordance preservation score, residual recovery (RNA-unexplained protein signal), alignment-vs-uniqueness plot | [Over-Alignment](20-over-alignment-and-discordance-preservation) |
| **D. Conventional quality** | Sanity and comparability with the literature | ARI, NMI, ASW, cLISI (scIB); iLISI/kBET for section mixing; Moran's I, PAS, CHAOS for spatial coherence | — |
| **E. Robustness** | Does the fusion degrade gracefully with missing inputs? | Drop-one-modality degradation; feature masking, noise, coordinate jitter (SpaMBench-style) | [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls) |

Family C is where fusion objectives are most sharply separated: the **discordance preservation score** normalizes probe performance (separating discordant from concordant pseudospots in the joint latent) against the best unimodal latent — a score below 1 means the operator averaged the discordance away. The **alignment-vs-uniqueness plot** makes this comparative: each method is placed by its measured alignment (CKA / mutual-kNN) against its uniqueness behavior, operationalizing the finding that maximizing cross-modal alignment helps when information is redundant and hurts when it is modality-specific. A contrastive-alignment fuser and a shared/private-decomposition fuser like SpaMV should land in visibly different places on that plot.

Sources: [project_proposal.md](project_proposal.md#L212-L238), [project_proposal.md](project_proposal.md#L245-L247)

The ultimate criterion ties fusion back to biology. The proposal's key comparison: **for PD-L1 discordance and sub-dominant immune populations specifically, is the signal better recovered and better represented in the integrated latent than in the best single-modality latent?** A positive answer shows integration adds biology; otherwise it adds only alignment.

Sources: [project_proposal.md](project_proposal.md#L300)

## Current Implementation Status

Fusion exists today as design, not code. Verified repository state:

| Planned component | Repository artifact today | Status |
|---|---|---|
| Integration-method wrappers | `src/model/__init__.py` (empty package) | Not started |
| Runtime dependencies for fusion | `dependencies = []` in `pyproject.toml` | None declared; "add as we go" |
| Evaluation harness consuming joint latents | Smoke tests only, with `gpu`/`slow` pytest markers predefined | Not started |
| Common latent data format | Deferred to the data infrastructure roadmap | Planned |

This is consistent with the project's stage: the proposal is dated 27 October 2026, scoped for 9 months, and workstream assignments (including workstream 5's fusion ownership) are listed as an open question pending confirmation. The engineering conventions that will govern this code — dependency policy, pytest markers, review process — are already in place.

Sources: [project_proposal.md](project_proposal.md#L316-L335), [pyproject.toml](pyproject.toml#L4-L23)

## Where to Go Next

Fusion is the consumer side of the benchmark grid; these pages supply its inputs and grade its outputs:

- **Upstream**: [Encoder Landscape: Candidates and Baselines](14-encoder-landscape-candidates-and-baselines) — the frozen embeddings each fusion operator ingests, including the integration-aware pathology encoders (SEAL, H2O, STORM) that pre-fuse internally.
- **Protocol**: [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls) — the leave-one-sample-out splits and perturbations that family E robustness metrics reuse, and why same-section vs adjacent-section results are reported separately.
- **Downstream**: [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information), [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information), and [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation) — the Aim 1 families introduced above.
- **Latent consumers**: [Interpretability Toolkit: Probes, SAEs, LEACE](23-interpretability-toolkit-probes-saes-leace) — the tools that motivate the joint-latent contract, and [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) for the biological question that MaxFuse and the discordance metrics serve.