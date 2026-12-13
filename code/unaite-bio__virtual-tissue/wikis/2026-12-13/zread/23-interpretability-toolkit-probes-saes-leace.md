

This page explains the **Aim 2 interpretability toolkit** specified for the virtual-tissue benchmark: the instrument set used to ask whether frozen encoder and fusion latents actually encode the biology the benchmark cares about. It covers the four planned method families — linear concept probes, sparse autoencoders (SAEs), LEACE concept erasure, and decoder-conditional intervention — plus the contracts, controls, and circularity rules that govern their use. Critically for contributors: **none of this is implemented yet**. The toolkit lives today as a specification in the project proposal, and this page documents that specification as the authoritative design source.

## Why Interpretability Is the Measuring Instrument

The project's second central aim is to "test what biology the latent spaces captured" using concept probes, sparse autoencoders, concept erasure, and — where models have decoders — intervention. The toolkit is not a feature of the final model; it is the **measurement apparatus** applied to every candidate encoder and fusion strategy. The open deliverable explicitly names "an interpretability toolkit" as benchmark infrastructure alongside data loaders and a fixed evaluation protocol.

The toolkit has a **dual duty** in the evaluation design. For Aim 1 (integration quality), probe-derived quantities *are* several metrics: the retention ratio, the discordance preservation score, and residual recovery are all computed by probing latents. For Aim 2, the same probing machinery, plus SAEs and LEACE, interrogates whether the latent represents specific biological facts — the PD-L1 RNA–protein discordance (Q1) and sub-dominant immune populations (Q2). One instrument, two evaluation programs.

```mermaid
flowchart LR
    subgraph LAT["Frozen latents: one column per encoder x fuser"]
        U1["H&amp;E latent"]
        U2["RNA latent"]
        U3["Protein latent"]
        J["Joint latent"]
    end
    subgraph TK["Interpretability toolkit"]
        P["Linear concept probes"]
        S["SAE feature discovery"]
        E["LEACE erasure"]
        I["Steering, decoder-only"]
    end
    LED["Concept ledger: labels + circularity rules"]
    Q1["Q1: RNA-protein discordance"]
    Q2["Q2: sub-dominant populations"]
    A1["Aim 1 metrics: retention, discordance preservation, residuals"]

    U1 --> P
    U2 --> P
    U3 --> P
    J --> P
    J --> S
    J --> E
    E --> P
    LED --> P
    LED --> S
    LED --> E
    P --> A1
    P --> Q1
    P --> Q2
    S --> Q2
    E --> Q2
```

Sources: [project_proposal.md](/project_proposal.md#L18-L28), [project_proposal.md](/project_proposal.md#L229-L237)

## The Latent Format Contract

The toolkit imposes a hard architectural constraint on the fusion axis: **every candidate integration method must expose a joint latent usable by probes, SAEs and LEACE**. Methods that only output cluster labels are excluded from the benchmark outright. This is why the proposal assigns integration methods (SpatialGlue, MISO, SpaMV, and Tier 2 methods) the role of *fusion operators* rather than black-box pipelines — their output must remain a per-spot (or per-cell) vector in a space where linear geometry is meaningful, because three of the four toolkit methods operate on linear structure.

A second contract point is **dimension control**: embeddings are projected by PCA to a fixed dimension before probing, following the HEST convention, so probe results are comparable across encoders whose native embedding widths differ wildly. Alongside the fixed probe families (linear/ridge as primary, plus one non-linear probe such as TabPFN or a small MLP), fixed splits, and fixed seeds, this ensures that differences in probe performance are attributable to the latent, not to experimental drift.

> [!TIP]
> When wrapping a new encoder or fusion method, expose the joint latent *before* any label-bearing head or clustering step. A wrapper that emits cluster assignments has silently disqualified the method from the entire Aim 2 program — there is no geometry left for LEACE to erase or an SAE to decompose.

Sources: [project_proposal.md](/project_proposal.md#L200-L209), [project_proposal.md](/project_proposal.md#L316-L328)

## Method 1: Linear Concept Probes

Linear probes are the toolkit's baseline and workhorse. The question they answer is deliberately narrow: **is each concept linearly decodable from the latent?** A positive result establishes that the latent *linearly encodes* the concept; it makes no claim about causal mechanism. The proposal requires every probe result to be compared against two negative controls — random-feature latents and label-shuffle controls — drawn from the training-free audit and HESCAPE control families, so that "above chance" has a calibrated meaning.

The probe families are held constant across all encoder × fuser combinations (§4.2), and the proposal leaves one design decision explicitly open: *"Which probe(s) are primary for the latent space surgery in Aim 2?"* is listed among the open questions for team review. The ridge-vs-MLP-vs-TabPFN split matters because a concept that is only non-linearly decodable behaves differently under LEACE (which guarantees linear erasure only) — probe choice is therefore not a tuning detail but an interpretation boundary.

Where probes appear in the benchmark (see the deployment table below), each deployment inherits its own split discipline: leave-one-sample-out folds with spatial-block splits, and **no random spot splits**, because spatial autocorrelation would leak a spot's neighbours' labels into training.

| Deployment | Purpose | Ground truth |
|---|---|---|
| Retention ratio (Aim 1 underlap) | Probe joint latent vs modality-*m* latent; ratio < 1 quantifies information lost by integration | Modality-specific targets |
| Discordance preservation (Aim 1 / Q1 test 2) | Probe separating discordant from concordant pseudospots in the joint latent | Same-section protein–RNA pairing |
| Residual recovery (Aim 1 over-alignment) | Probe predicting the RNA-regression residual of each protein | Protein minus RNA-explained signal |
| Q1 Recovery / Localisation | Predict protein per marker per pseudospot; check PD-L1-high malignant state | Badoual same-section panel |
| Q2 Detection limit curves | Sensitivity vs true Treg/B-cell abundance fraction | PhenoCycler single-cell annotations |
| Q2 Representation | Direction or SAE feature tracking abundance, tested under LEACE | PhenoCycler single-cell annotations |
| Negative controls | Label-shuffle, random-feature baselines | None (control) |

Sources: [project_proposal.md](/project_proposal.md#L204-L209), [project_proposal.md](/project_proposal.md#L292-L294), [project_proposal.md](/project_proposal.md#L302-L313), [project_proposal.md](/project_proposal.md#L331-L336)

## Method 2: Sparse Autoencoders

SAEs supply the **unsupervised** counterpart to probes. Instead of asking "is concept X decodable?", an SAE over the embeddings asks "what sparse, interpretable features exist at all?", after which discovered features are matched against the known-biology concept ledger. This direction of analysis matters because a probe can only confirm concepts you thought to label; an SAE can surface structure nobody labelled, which is precisely what an audit of unfamiliar foundation-model latents needs.

The proposal grounds expectations in the recent literature: SAEs applied to pathology foundation-model embeddings have recovered features correlating with cell-type counts (Le et al., 2024), and single-cell SAE studies report both organised biological knowledge and interpretable features (Pedrocchi et al., 2025). Equally important is the stated **limit**: an SAE study of single-cell foundation models found organised biological knowledge but little causal regulatory logic (Kendiukhov, 2026). Accordingly, all SAE-derived claims will be framed as "the latent represents / linearly encodes X" — representational claims, never causal ones. In the benchmark's task set, SAE features enter through Q2 test 4: a feature (or linear direction) that tracks Treg/B-cell abundance becomes the object that LEACE erasure then tests.

Sources: [project_proposal.md](/project_proposal.md#L295-L298), [project_proposal.md](/project_proposal.md#L359-L361)

## Method 3: LEACE Concept Erasure

LEACE (Belrose et al., NeurIPS 2023; `EleutherAI/concept-erasure`) is the toolkit's **latent surgery** instrument. Given labelled examples of a concept, LEACE removes that concept's linear information from the representation in closed form, with the guarantee that no linear classifier can subsequently recover it. This turns erasure into a causal-style intervention at the representation level: if erasing concept X also destroys a downstream signal, the latent carried that signal *through* X.

The canonical benchmark use is Q2 test 4. The question is whether a latent's Treg/B-cell abundance signal survives LEACE erasure of the dominant cell type. If erasing the dominant type also erases the sub-dominant-population signal, then the latent carries those cells only as a side-effect of their neighbours — an alignment artefact, not recovered biology. This makes LEACE the method that distinguishes "the joint latent contains sub-dominant population information" from "the joint latent contains dominant-type information that correlates with it".

```mermaid
flowchart TD
    A["Embed pseudospots with frozen encoder / fuser"] --> B["Fit LEACE direction on labelled concept"]
    B --> C["Erase concept from latent"]
    C --> D["Re-probe erased latent for the concept"]
    D --> E{"Probe at chance level?"}
    E -- yes --> F["Linear information removed as guaranteed"]
    E -- no --> G["Non-linear residue: report, do not over-claim"]
    C --> H["Probe collateral concepts: did related biology survive?"]
```

Because LEACE guarantees only *linear* erasure, its interaction with probe choice is decisive: erasure results are only conclusive under the primary linear probe, and any surviving non-linear decodability must be reported as residue rather than failure. The ledger's circularity rules apply here too — erasure experiments on concepts defined from one modality are only informative in latents from other modalities or the joint latent.

Sources: [project_proposal.md](/project_proposal.md#L271-L271), [project_proposal.md](/project_proposal.md#L289-L296), [project_proposal.md](/project_proposal.md#L358-L358)

## Method 4: Intervention and Steering (Decoder-Conditional)

The fourth method is conditional and explicitly scoped: **intervention and steering apply only where a model has a decoder**. Encoder-only foundation models produce embeddings with no generative path, so "editing the latent and observing the output" is impossible for them. The proposal reserves steering for models that reconstruct or predict modalities — Eva (joint MIF/H&E masked autoencoder), COSIE, and H&E→protein translators such as ROSIE — where a latent perturbation can be validated by whether the decoded modality changes coherently. Within this benchmark's grid, steering therefore serves as a per-model capability check rather than a uniform comparison axis; it is reported only for the decoder-bearing column of results.

Sources: [project_proposal.md](/project_proposal.md#L297-L297)

## Method Comparison at a Glance

| Method | Supervision | Question answered | Requires | Stated limit |
|---|---|---|---|---|
| Linear probes | Supervised (concept labels) | Is concept X linearly decodable? | Per-spot labels, fixed dimensionality | Shortcut risk; circularity if concept defined from same modality |
| SAEs | Unsupervised | Which sparse features exist; do any match ledger concepts? | Embeddings only | Organised knowledge ≠ causal logic; claims framed representationally |
| LEACE | Supervised (fit) + post-erasure probes | Does signal Y travel through concept X? | Labels for the erased concept | Linear erasure only; collateral damage possible |
| Steering | Model-dependent | Does latent edit change decoded output coherently? | A decoder (Eva, COSIE, translators) | Not available for encoder-only models |

Sources: [project_proposal.md](/project_proposal.md#L292-L298)

## Circularity Guardrails

Every toolkit method consumes concept labels, which makes label provenance an evaluation-validity concern, not just a bookkeeping one. The proposal's **circularity rule** states that concepts defined from one modality (e.g. malignant states defined from Visium via SpaCET) are only informative when tested in latents from *other* modalities or in the joint latent, while concepts with orthogonal validation across modalities — IHC-confirmed SOX9/CD70, blinded pathologist annotation — carry the most weight. The secondary-concepts table pre-sorts candidate concepts by exactly this criterion, so probe and SAE campaigns draw from a ledger whose entries already carry a trust tier. The full ledger mechanics, including per-concept validation status and the rules engine, are documented on the dedicated ledger page.

Sources: [project_proposal.md](/project_proposal.md#L275-L289)

## Ownership and Interaction Model

The proposal distributes toolkit ownership deliberately: **Workstream 5 (Evaluation & fusion)** builds the probe library, fusion wrappers, and results dashboard, while Aim 2 as a whole — "known-biology ledger, SAEs, LEACE erasure, steering" — is a **cross-cutting stream**, with each modality lead responsible for exposing their encoders' latents in a common format. The implied interaction model is a hub-and-spoke around that common latent format: encoder wrappers feed latents in; the concept ledger feeds labels and circularity constraints in; probe, SAE, and LEACE components consume both and publish to the results dashboard. This is the design the constraints imply, not shipped code.

```mermaid
flowchart LR
    ENC["Encoder and fuser wrappers"] --> LS["Common latent format"]
    LED["Concept ledger: labels + circularity rules"] --> PB["Probe library"]
    LED --> SAE["SAE trainer"]
    LED --> LE["LEACE suite"]
    LS --> PB
    LS --> SAE
    LS --> LE
    PB --> DASH["Results dashboard"]
    SAE --> DASH
    LE --> DASH
```

Sources: [project_proposal.md](/project_proposal.md#L316-L328)

## Implementation Status in the Repository

The gap between specification and code is currently total, and contributors should plan against that reality. `pyproject.toml` declares **zero runtime dependencies** with the note "add as we go" — no SAE training stack (e.g. dictionary-learning libraries), no `concept-erasure`, no probe tooling is pinned yet. The `src/model` package — the sole package in the wheel build — contains an effectively empty `__init__.py`, and the entire test suite is a single import smoke test. The planned pytest marker scheme (`gpu`, `slow`, excluded by default) signals where the heavy toolkit jobs will land, but nothing exercises them today.

| Component | Status | Evidence |
|---|---|---|
| Toolkit specification | Specified (§4.4 + §1 Aim 2) | [project_proposal.md](/project_proposal.md#L249-L300) |
| Probe library | Planned — Workstream 5 | [project_proposal.md](/project_proposal.md#L324-L324) |
| SAE / LEACE / steering | Planned — cross-cutting Aim 2 stream | [project_proposal.md](/project_proposal.md#L328-L328) |
| Runtime dependencies | None declared | [pyproject.toml](/pyproject.toml#L6-L6) |
| Model package | Empty module | [tests/test_smoke.py](/tests/test_smoke.py#L1-L6) |
| Test infrastructure | Import smoke test only; `gpu`/`slow` markers defined | [pyproject.toml](/pyproject.toml#L20-L23) |

Sources: [pyproject.toml](/pyproject.toml#L1-L23), [tests/test_smoke.py](/tests/test_smoke.py#L1-L6), [project_proposal.md](/project_proposal.md#L316-L328)

## Where to Read Next

The toolkit is the engine, but the benchmark pages define what it measures and against what ground truth. Follow the questions first, then the rules: [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) and [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection) specify the probe-driven tests; [Concept Ledger and Circularity Rules](24-concept-ledger-and-circularity-rules) defines the labels all four methods consume; and the metric pages [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information), [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information), and [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation) show where probe-derived quantities become Aim 1 scores. For the other side of the toolkit's contract — what must expose latents — see [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods) and [Encoder Landscape: Candidates and Baselines](14-encoder-landscape-candidates-and-baselines).
