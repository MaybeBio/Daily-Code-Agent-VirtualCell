

This page documents the **experimental-control layer** of the Virtual Tissue benchmark: how the anchor data will be partitioned (splits), how trained latents will be stress-tested (perturbations), and which checks are deliberately designed to *fail* on a well-behaved encoder (negative controls). The design comes from Sections 4.5, 4.6 and 4.3.E of the project proposal. Nothing here is implemented yet — the repository's only test asserts an import — so treat this as the contract that the evaluation workstreams must satisfy.

Sources: [project_proposal.md](/project_proposal.md#L302-L314), [tests/test_smoke.py](/tests/test_smoke.py#L1-L6)

## The Control Philosophy: Vary Two Axes, Freeze Everything Else

The benchmark's logic is to hold the data pipeline constant while varying exactly two things: **pretrained encoders** and **fusion strategies**. Section 4.2 of the proposal enumerates what must be frozen for that comparison to mean anything — specimens and registration, the spatial units (Visium spot / pseudospot, and single cell where available), the probe types (linear/ridge plus one non-linear probe such as TabPFN or a small MLP), embedding dimension (PCA to a fixed dimension, following HEST), and explicitly **splits and random seeds**. This discipline exists because the proposal's own literature review shows the alternative is uninterpretable: STP-BENCH found that standardising the image encoder substantially reorders downstream-method rankings, and PathScaleBench found no pathology encoder dominates every evaluation dimension. Without fixed splits, you cannot tell whether a ranking change came from the encoder or from the partition.

Sources: [project_proposal.md](/project_proposal.md#L204-L210), [project_proposal.md](/project_proposal.md#L59-L61)

## The Split Hierarchy: Leave-One-Sample-Out with Spatial Blocks

The primary split is **leave-one-sample-out (LOSO)** across the six Badoual samples — six folds, each holding out one patient while training/fitting on the rest — combined with **spatial-block splits within samples**. The proposal explicitly forbids random spot splits, with a one-line justification that carries a lot of weight: *"No random spot splits, because of spatial autocorrelation"* ([project_proposal.md](/project_proposal.md#L304)). Neighbouring Visium spots share cells, microenvironment and tumour state, so a random split places near-duplicate observations on both sides of the train/test boundary and inflates every score — the model is memorising a tissue, not generalising across one. Spatial blocks keep neighbouring spots together, forcing evaluation to cross real biological boundaries. A related data-usage rule completes the partitioning picture: public datasets may be used to *fit probes and heads*, but all headline results must be reported on the Badoual anchor dataset, keeping the evaluation surface clean.

Sources: [project_proposal.md](/project_proposal.md#L302-L307), [project_proposal.md](/project_proposal.md#L129)

The LOSO choice is also an honest response to the cohort's size. With six samples the design is, in the proposal's own words, *"underpowered for generalisation claims on its own"* — LOSO maximises the number of independent test patients available (six) instead of inventing statistical power through spot-level resampling that spatial autocorrelation would invalidate.

Sources: [project_proposal.md](/project_proposal.md#L100-L101)

```mermaid
flowchart TD
    A["Anchor cohort<br/>6 Badoual samples<br/>cancer + precancerous axis"] --> B["Primary split<br/>Leave-one-sample-out<br/>6 folds"]
    B --> C["Within each fold:<br/>spatial-block split inside samples"]
    C --> D["Evaluation units<br/>pseudospots / spots / cells"]
    B --> E["Reporting slice 1<br/>cancer / precancerous / pooled"]
    B --> F["Reporting slice 2<br/>same-section PP+ST / adjacent ST-only"]
    C -.->|"forbidden<br/>spatial autocorrelation"| X["Random spot splits"]
```

## Reporting Axes: How Results Must Be Sliced

Splits are only half of the design; the proposal mandates two **orthogonal reporting slices**. First, results are reported for cancer and precancerous samples separately as well as pooled — the cancer-vs-precancer axis is treated as a descriptive biological dimension of the six samples, not a statistical comparison. Second, results are reported separately for **same-section (PP+ST)** data — where PhenoCycler protein and Visium RNA were measured on one section — and **adjacent-section (ST-only)** controls. The separation matters because the proposal documents a measurable *assay-induced shift* between these section types: the triple-assayed section shows a higher mitochondrial fraction and only ~75% overlap of its top 3,000 highly variable genes with the ST-only section, and its H&E was performed after PhenoCycler cycling so may differ from routine H&E. The source study also found adjacent sections differ in tumour spots specifically. Pooling section types would therefore confound encoder quality with assay shift — a properly run benchmark must let readers see both.

Sources: [project_proposal.md](/project_proposal.md#L305-L306), [project_proposal.md](/project_proposal.md#L101-L102), [project_proposal.md](/project_proposal.md#L62), [project_proposal.md](/project_proposal.md#L92)

> [!TIP]
> The §3.3 held-out audit checks dataset exposure against *encoder pretraining corpora*; the assay-shift controls here check *within-cohort processing differences*. These are two distinct leakage channels — a dataset can be perfectly held out from every encoder's training set and still contain an internal H&E-processing shift that poisons naive comparisons. See [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology) for the first channel.

## What the Splits Hold Constant

The split design interlocks with a frozen evaluation stack. Every encoder × fusion combination experiences identical specimens, spatial units, probe types, embedding dimensionality, splits and seeds:

| Held constant | Choice | Why it matters |
|---|---|---|
| Specimens & registration | Badoual same-section cohort, standardised processing | Registration choices affect every encoder downstream |
| Spatial units | Visium spot / pseudospot; single cell where available | Comparable granularity across modalities |
| Probe type | Linear/ridge + one non-linear probe (TabPFN or small MLP) | Decoupling probe capacity from latent quality |
| Embedding dimension | PCA to a fixed dimension (as in HEST) | Fair comparison of encoders with different native dims |
| Splits & random seeds | LOSO + spatial blocks, fixed seeds | Rankings reflect models, not partitions |

Sources: [project_proposal.md](/project_proposal.md#L204-L210), [project_proposal.md](/project_proposal.md#L90)

## Perturbations: Stress-Testing Under Incomplete and Degraded Inputs

Perturbation testing appears in two places in the proposal, and they serve different questions. The first is the benchmark's answer to the project brief's central challenge — *"Handle modalities that are strongly paired, on adjacent sections, or missing altogether"*, with success defined as *"generalisation when one modality is absent"*. The second family imports stress tests from SpaMBench, the closest existing spatial multi-omics benchmark.

**Missing-modality degradation** is an inference-time intervention: drop one modality at evaluation and measure how the Aim 1 metric families (overlap, underlap, over-alignment) change. This directly exercises the fusion axis — a tri-modal fusion strategy that collapses when H&E is removed is revealing that it never learned RNA-protein structure at all.

**Input perturbations** follow SpaMBench's recipe: **feature masking**, **noise**, and **coordinate jitter** applied to encoder inputs, yielding robustness rankings across encoders and fusion methods.

**Benign perturbation stability** is the inverse test: apply transformations that should not change biology — **stain jitter and small rotations** — and verify embeddings stay stable. An encoder whose latent shifts under stain variation is encoding staining protocol, not tissue.

A fourth, metric-side perturbation is the **perceptual score** (Gat et al., 2021): permute one modality's input *across spots* and measure the performance drop. This quantifies how much of each modality the model actually perceives, and it is filed in the proposal under underlap metrics because it exposes modality reliance.

| Perturbation | What it probes | Expected behaviour of a healthy encoder |
|---|---|---|
| Missing-modality drop (at inference) | Robustness to incomplete inputs; fusion-strategy dependence on each modality | Graceful degradation; uncertainty widens honestly |
| Feature masking / noise / coordinate jitter | Input robustness, SpaMBench-comparable ranking | Smooth, monotonic degradation |
| Stain jitter / small rotations (benign) | Invariance to biologically irrelevant transforms | Embeddings essentially unchanged |
| Permutation across spots (perceptual score) | True modality reliance vs. claimed fusion | Large drop when the relied-upon modality is permuted |

Sources: [project_proposal.md](/project_proposal.md#L245-L247), [project_proposal.md](/project_proposal.md#L314), [project_proposal.md](/project_proposal.md#L232), [README.md](/README.md#L74-L90)

## Negative Controls: Checks Designed to Fail

Section 4.6 — titled *"Some ideas for controls"*, adapted from the training-free probe audit (Bhattacharjee et al.) and HESCAPE — defines checks that a sound method should **fail**. These are the benchmark's immunisation against shortcut learning:

- **Label-shuffle and random-feature controls.** Shuffle probe labels, or replace real features with random ones: any retained performance is an artifact of leakage, overfitting, or statistical luck. Every probe-based claim in Aim 2 (including the Q1 discordance tests) should be re-run under these controls before being believed.
- **Section-identity shortcut test.** Ask whether embeddings can predict *which section* a patch came from. High accuracy means the latent carries assay or processing signatures — precisely the failure mode the PP+ST vs ST-only reporting axis is designed to expose rather than hide.
- **Assay-shift robustness.** Compare encodings of PP+ST versus ST-only H&E directly. Because the same-section H&E was acquired after PhenoCycler cycling, an encoder's sensitivity to this processing difference is a measurable confound on every headline number.

| Control | Failure it catches | Healthy outcome |
|---|---|---|
| Label-shuffle | Probes exploiting leakage rather than content | Performance collapses to chance |
| Random-feature | Latent-agnostic artifacts inflating scores | No better than chance |
| Section-identity shortcut | Embeddings encoding assay/processing signatures | Chance-level section prediction |
| Assay-shift comparison | Sensitivity to non-biological H&E processing differences | Stable encodings across section types |

Sources: [project_proposal.md](/project_proposal.md#L308-L314), [project_proposal.md](/project_proposal.md#L42), [project_proposal.md](/project_proposal.md#L102)

## How the Three Layers Protect the Benchmark's Claims

The three mechanisms form a causal chain that every headline result must survive. Splits guarantee that "generalisation" means cross-patient, cross-tissue-region transfer. Perturbations characterise *where* each encoder and fusion strategy degrades. Negative controls verify that what survives is biology rather than artifact. The proposal makes the stakes explicit in one sentence: for PD-L1 discordance and sub-dominant immune populations, the key question is whether the signal is better recovered in the integrated latent than in the best single-modality latent — *"that shows whether integration adds biology, or only alignment"* ([project_proposal.md](/project_proposal.md#L300)). That comparison is only trustworthy if a "recovered discordance signal" cannot be re-explained as a section-identity artifact or a spatially autocorrelated split.

```mermaid
flowchart LR
    S["Splits<br/>LOSO + spatial blocks"] -->|"unbiased<br/>generalisation"| R["Headline results<br/>on Badoual anchor"]
    P["Perturbations<br/>missing modality / masking / noise / benign"] -->|"robustness<br/>profile"| R
    N["Negative controls<br/>shuffle / shortcut / assay-shift"] -->|"artifact<br/>rejection"| R
    R --> Q1["Aim 2, Q1<br/>discordance recovery"]
    R --> Q2["Aim 2, Q2<br/>sub-dominant populations"]
    N -.->|"guards concept<br/>claims"| L["Circularity rules<br/>see concept ledger"]
```

Sources: [project_proposal.md](/project_proposal.md#L300-L306), [project_proposal.md](/project_proposal.md#L289)

> [!TIP]
> When reviewing future pull requests in this area, the fastest sanity check is chronological: any evaluation result reported without (a) its fold index, (b) its section-type slice (PP+ST vs ST-only), and (c) its label-shuffle control baseline violates the design contract before you even look at the numbers.

## Implementation Status in the Repository

The design exists only at the proposal level. `src/model/` is a placeholder package and `tests/test_smoke.py` contains a single import assertion — there is no split, perturbation or control code to execute today. Ownership is already assigned in the proposal's workstream table: **Workstream 1 (Data & Registration)** owns *"spatial splits"* alongside ingestion, registration QC and pseudospot generation, while **Workstream 5 (Evaluation & Fusion)** owns *"controls"* together with the probe library and Aim 1 metrics. The reproducible conda-locked environment needed to run all of this is the one part of the plan already materialised in the repository.

Sources: [tests/test_smoke.py](/tests/test_smoke.py#L1-L6), [project_proposal.md](/project_proposal.md#L318-L326)

## Where to Go Next

- [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods) — the fusion axis these splits and perturbations will evaluate
- [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology) — the complementary audit of encoder pretraining exposure
- [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information), [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information) and [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation) — the metric families that missing-modality degradation perturbs
- [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) and [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection) — the biological claims these controls protect
- [Concept Ledger and Circularity Rules](24-concept-ledger-and-circularity-rules) — the modality-crossing rule that negative controls operationalise
- [Data Infrastructure Roadmap](17-data-infrastructure-roadmap) and [Testing Strategy and Pytest Markers](26-testing-strategy-and-pytest-markers) — where split and control implementations will land