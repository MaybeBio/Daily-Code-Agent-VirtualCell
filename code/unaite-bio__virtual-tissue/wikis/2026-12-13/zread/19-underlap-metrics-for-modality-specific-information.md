

This page documents the second metric family in the benchmark's Aim 1 evaluation protocol: the measurements that quantify **what stays modality-specific — or is silently discarded — when unimodal embeddings are fused into a joint latent**. It is the deliberate counterweight to the overlap family: where overlap metrics reward alignment, underlap metrics guard against integration that wins on alignment by destroying the unique biology each modality carries. The specification lives in the project proposal (§4.3 B); no implementation exists in the repository yet, so this page documents the design contract that the `src/model` metric library must satisfy.

Sources: [project_proposal.md](project_proposal.md#L212-L233), [project_proposal.md](project_proposal.md#L18-L28)

## Why Modality-Specific Information Needs Its Own Metric Family

The three modalities are structurally asymmetric. H&E carries morphology but no molecule; Visium carries the whole transcriptome but blurs it across multi-cell spots; PhenoCycler carries single-cell protein but only the antibodies on its panel. Each one sees something the others cannot — and in the anchor dataset, exactly that unshared information is where the clinically interesting biology lives.

Sources: [README.md](README.md#L43-L55), [README.md](README.md#L61-L65)

Aim 1 therefore splits integration quality into three families: overlap (what is shared), **underlap** (what is lost or left modality-specific), and over-alignment (whether integration wrongly forces agreement where the biology disagrees). The proposal is explicit about why the underlap family cannot be skipped: "both are cases where a model that simply aligns modalities could look good while losing exactly the biology that matters." A contrastive objective can drive FOSCTTM and CKA upward while averaging away PD-L1's protein-specific intensity or erasing sub-dominant Treg signal — those failure modes are invisible to every overlap metric and are only detectable here.

Sources: [project_proposal.md](project_proposal.md#L18-L28), [project_proposal.md](project_proposal.md#L65-L75)

The following diagram positions underlap within the evaluation framework. Note that the three families share the same measurement substrate (joint latent + unimodal reference latents) but ask non-overlapping questions:

```mermaid
flowchart LR
    subgraph Inputs["Per-pseudospot inputs"]
        HE["H&E latent<br/>(pathology FM)"]
        RNA["Visium latent<br/>(expression FM)"]
        PC["PhenoCycler latent<br/>(protein FM)"]
    end

    HE --> F["Fusion operator<br/>(concat / cross-attn /<br/>integration method)"]
    RNA --> F
    PC --> F
    F --> J["Joint latent Z_joint"]

    HE --> U1["Unimodal ref<br/>Z_H&E"]
    RNA --> U2["Unimodal ref<br/>Z_RNA"]
    PC --> U3["Unimodal ref<br/>Z_PC"]

    J --> A["A. Overlap<br/>shared geometry,<br/>retrieval, redundancy"]
    J --> B["B. Underlap<br/>retention, kNN preservation,<br/>PID uniqueness, reliance,<br/>private decomposition"]
    J --> C["C. Over-alignment<br/>discordance preservation,<br/>residual recovery"]
    U1 & U2 & U3 --> B
    U1 & U2 & U3 --> A
    U1 & U2 & U3 --> C
```

Sources: [project_proposal.md](project_proposal.md#L216-L247)

## The Underlap Suite at a Glance

The proposal specifies five instruments. They are complementary rather than interchangeable: two check whether the joint latent *preserves* unimodal structure (retention, neighbourhood preservation), two attribute task information to modalities (PID/LSMI, perceptual score), and one asks whether concepts land in shared versus private components.

| Metric | What it measures | Mechanism | Source |
|---|---|---|---|
| **Retention ratio** | Probe performance for modality-*m* targets from the joint latent ÷ performance from modality *m*'s own latent; < 1 means integration lost unimodal information | Probed prediction ratio per target | Ours (benchmark contribution) |
| **Neighbourhood preservation** | Jaccard overlap between the joint kNN graph and each unimodal kNN graph | Graph topology comparison | Standard in integration benchmarks |
| **PID uniqueness + synergy** | Information held by only one modality, or only by their combination | Partial Information Decomposition; LSMI gives per-sample estimates | Liang et al., 2023; LSMI (ICML 2025) |
| **Modality reliance (perceptual score)** | Performance drop when one modality's input is permuted across spots | Input ablation at inference | Gat et al., 2021 |
| **Shared vs private decomposition** | Which concepts sit in shared vs modality-specific components | Latent decomposition framework | LatentVerse (arXiv 2026); SpaMV |

Sources: [project_proposal.md](project_proposal.md#L225-L233), [project_proposal.md](project_proposal.md#L396-L403)

## Metric Deep Dive

### 1. Retention Ratio — the Benchmark's Own Instrument

The retention ratio is the one metric in the suite marked "Ours" in the proposal — the project's contribution to the metric literature. For a target variable *t* (e.g., PD-L1 protein intensity per pseudospot, or per-spot Treg fraction) and a modality *m*, the ratio is:

**R(m, t) = Q(Z_joint → t) / Q(Z_m → t)**

where *Q* is probe performance measured identically on both latents. A value below 1 means the fusion operator discarded information about *t* that modality *m*'s own latent contained; a value at or above 1 means the unimodal signal survived integration intact. Because it is computed per modality and per target, it localises loss precisely: a fusion strategy can retain RNA information perfectly while collapsing PhenoCycler-specific protein detail, and only the per-modality, per-target breakdown exposes that asymmetry.

Sources: [project_proposal.md](project_proposal.md#L225-L233)

> [!TIP]
> The retention ratio is only meaningful if the numerator and denominator are measured under identical conditions. This is why §4.2 pins the probe family (linear/ridge as primary, plus one non-linear probe such as TabPFN or a small MLP) and normalises every latent to a fixed embedding dimension via PCA — without dimension control, the ratio would confound genuine information loss with dimensional mismatch between joint and unimodal spaces.

Sources: [project_proposal.md](project_proposal.md#L204-L209), [project_proposal.md](project_proposal.md#L216-L220)

### 2. Neighbourhood Preservation — Structure-Level Loss

Rather than probing for specific targets, this metric compares *topology*: for each spot, the k-nearest-neighbour sets in the joint latent and in each unimodal latent are compared via Jaccard overlap, averaged across spots. It catches a different failure class than the retention ratio — a fusion operator can preserve unimodal targets in aggregate while still scrambling local neighbourhood structure (e.g., merging distinct tumour-edge states that the H&E latent separated). Because it needs no labels, it runs on every latent in the encoder × fuser grid for free.

Sources: [project_proposal.md](project_proposal.md#L225-L233)

### 3. PID Uniqueness, Synergy, and the LSMI Tissue Map

Partial Information Decomposition (Liang et al., 2023) splits the task-relevant information I(Y; X₁, X₂, X₃) into redundancy, per-modality uniqueness, and synergy. Within this framework, *underlap is precisely uniqueness + synergy*: information held by only one modality, or only by their combination. The proposal augments this with LSMI (Lightweight Sample-wise Multimodal Interaction estimator, ICML 2025), which produces per-sample interaction estimates.

Sources: [project_proposal.md](project_proposal.md#L225-L233), [project_proposal.md](project_proposal.md#L357), [project_proposal.md](project_proposal.md#L399-L403)

> [!TIP]
> LSMI's per-sample output is what elevates PID from an abstract scalar to a spatial instrument: because each estimate attaches to one spot, uniqueness and synergy can be mapped back onto the tissue. This turns "modality-specific information" into a geographic quantity — you can see *where* in the section the joint latent depends on protein-only signal, and compare those regions against, say, the PD-L1-high malignant cluster.

Sources: [project_proposal.md](project_proposal.md#L225-L233)

### 4. Modality Reliance — the Perceptual Score

Adapted from Gat et al. (2021), this metric permutes one modality's inputs across spots at inference and measures the performance drop. The permutation destroys per-spot correspondence while preserving marginal statistics, so the drop quantifies how much the model actually *relies* on that modality for its predictions. Note the directional difference from the retention ratio: retention asks "did the joint latent keep modality *m*'s information?"; the perceptual score asks "does the model *use* modality *m* at all?" A fusion strategy can rely almost entirely on H&E while technically retaining RNA information it never uses — the two metrics together expose that.

Sources: [project_proposal.md](project_proposal.md#L225-L233), [project_proposal.md](project_proposal.md#L400-L402)

### 5. Shared vs Private Decomposition — Concept-Level Attribution

The final instrument asks where *concepts* land rather than where variance lands. Using decomposition frameworks such as LatentVerse, and the explicit shared/modality-specific latent structure of SpaMV, each ledger concept (from [Concept Ledger and Circularity Rules](24-concept-ledger-and-circularity-rules)) can be located in a shared component or a modality-specific one. This closes the loop with Aim 2: a concept that is biologically modality-specific (PD-L1 protein intensity) should surface in the private component, and if it appears in the shared component instead, that is evidence the integration forced agreement.

Sources: [project_proposal.md](project_proposal.md#L225-L233), [project_proposal.md](project_proposal.md#L275-L289)

## Measurement Protocol: Reference Latents and Held-Constant Controls

Every underlap metric inherits a protocol constraint from the Aim 1 preamble: **all metrics are computed on each joint latent *and* on each unimodal latent, so every number has a unimodal reference**. The unit of analysis is the pseudospot by default, cell where available. The proposal also forbids collapsing the families into one aggregate score — each family is reported separately, because rankings depend on the metric (the PathScaleBench finding that no pathology encoder dominated every dimension).

Sources: [project_proposal.md](project_proposal.md#L212-L214), [project_proposal.md](project_proposal.md#L225-L233)

Comparability across the encoder × fusion grid is enforced by §4.2's held-constant design:

| Control | Value | Why it matters for underlap |
|---|---|---|
| Probe type | Linear/ridge primary; one non-linear (TabPFN or small MLP) | Identical measurement on both sides of the retention ratio |
| Embedding dimension | PCA to a fixed dimension, as in HEST | Prevents dimensional mismatch from masquerading as information loss |
| Splits | Leave-one-sample-out (6 folds), spatial blocks within samples; no random spot splits | Spatial autocorrelation would inflate probe scores unpredictably |
| Seeds | Fixed | Variance control across the grid |
| Negative controls | Label-shuffle, random-feature baselines | Floors for "information" claims |
| Sections | Same-section (PP+ST) vs adjacent (ST-only) reported separately | The triple-assayed section is a shifted assay; pooling would blur both regimes |

Sources: [project_proposal.md](project_proposal.md#L204-L209), [project_proposal.md](project_proposal.md#L302-L313)

The computation flow per fusion configuration:

```mermaid
flowchart TD
    S["Fix splits, seeds, PCA dimension"] --> W["Run encoder wrappers:<br/>Z_H&E, Z_RNA, Z_PC (unimodal refs)"]
    W --> F["Apply fusion operator → Z_joint"]
    F --> P["Probe library: fit per-target probes<br/>on joint AND unimodal latents"]
    P --> R["Retention ratios per modality × target"]
    P --> G["Jaccard kNN: joint vs each unimodal graph"]
    P --> I["PID/LSMI: uniqueness + synergy,<br/>per-spot estimates → tissue map"]
    P --> M["Perceptual score: permute each<br/>modality's input, measure drop"]
    R & G & I & M --> O["Report family B separately,<br/>no aggregate score"]
```

Sources: [project_proposal.md](project_proposal.md#L212-L233)

## Anchoring Underlap in the Anchor Dataset's Biology

The underlap family is not generic — it is calibrated against two documented asymmetries in the Badoual same-section HNSCC data, both with direct same-section protein ground truth.

**Q1, the protein-side asymmetry.** PD-L1 protein appeared more localised and intense than its *CD274* RNA readout, while podoplanin, TCF-1 and CD14 were concordant. The protein-specific PD-L1 signal is exactly the kind of information an RNA-anchored integration objective would discard — and PD-L1 is the main clinical biomarker in this tumour type. The retention ratio computed for the protein modality on the PD-L1 target is therefore the headline underlap number of the benchmark. On public data, the same weak-linkage logic motivates MaxFuse's inclusion for cell↔spot matching: "weak RNA–protein linkage is exactly the PD-L1 situation."

Sources: [project_proposal.md](project_proposal.md#L69-L75), [project_proposal.md](project_proposal.md#L203)

**Q2, the population-level asymmetry.** Tregs and B cells were described as rarely dominant in any single Visium spot, making them hard to distinguish in Visium while PhenoCycler resolves them. This is modality-specific information at the population scale: the protein latent carries it, and a naive joint latent may not. The perceptual score applied with Treg/B-cell fractions as targets directly tests whether fusion operators actually use protein input for these populations. The full detection-limit analysis is developed in [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection); the underlap family supplies its aggregate metric layer.

Sources: [project_proposal.md](project_proposal.md#L71-L75)

This anchoring produces the proposal's key cross-aim comparison: for PD-L1 discordance and sub-dominant immune populations specifically, is the signal better recovered and better represented in the integrated latent than in the best single-modality latent? A positive answer shows integration added biology rather than only alignment.

Sources: [project_proposal.md](project_proposal.md#L292-L300)

## Reading Underlap Numbers Together

Advanced readers should interpret the suite as a joint signature, not five independent scores. The proposal's fusion axis explains the expected failure patterns: contrastive alignment objectives *reward shared information*, while methods with explicit shared and modality-specific latents (SpaMV, included in Tier 1 as "a direct test of underlap") are designed to retain the private channel. Recent alignment-theory work sharpens the prediction — maximising cross-modal alignment helps when information is mostly redundant and hurts when it is mostly modality-specific — which the benchmark exploits as an alignment-vs-uniqueness analysis (developed in [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation)).

Sources: [project_proposal.md](project_proposal.md#L193-L203), [project_proposal.md](project_proposal.md#L235-L238)

| Observed signature | Diagnosis | implicated metric pair |
|---|---|---|
| High overlap, retention < 1 on protein targets | Alignment swallowed private protein information | Retention + [Overlap family](18-overlap-metrics-for-shared-information) |
| Retention ≈ 1 but perceptual score near zero for modality *m* | Information retained but unused — passive carry-over | Retention + perceptual score |
| Neighbourhood preservation low for H&E, high for RNA | Fusion preserved expression topology but scrambled morphology geometry | Neighbourhood preservation per modality |
| PD-L1 uniqueness detected by PID but absent from joint latent probes | The information existed in inputs and was discarded at fusion | LSMI map + retention ratio |
| Concept lands in "shared" component though biology is protein-specific | Integration forced agreement (cross-ref: discordance preservation) | Shared/private decomposition + [Q1 tests](21-q1-rna-protein-discordance-recovery-tests) |

Sources: [project_proposal.md](project_proposal.md#L225-L238)

The underlap family also feeds the robustness family (E): the missing-modality degradation test — dropping one modality at inference and reporting the change in families A–C — is the dynamic version of the same question, measuring how gracefully each latent loses its private channels. Perturbation design details live in [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls).

Sources: [project_proposal.md](project_proposal.md#L245-L247)

## Implementation Status and Ownership

These metrics exist as a specification, not as code. The repository currently contains an empty `src/model/__init__.py` and a single smoke test that imports the `model` package and asserts it is not None — the metric library, probe harness and fusion wrappers are all pending. This is consistent with the project's proposal-stage status (draft dated 27 October 2026, 9-month plan).

Sources: [tests/test_smoke.py](tests/test_smoke.py#L1-L6), [project_proposal.md](project_proposal.md#L1-L6)

| Component | Status | Evidence |
|---|---|---|
| Underlap metric specification | Defined in proposal §4.3 B | [project_proposal.md](project_proposal.md#L225-L233) |
| Metric library (`src/model`) | Not implemented; empty module | [src/model/__init__.py](src/model/__init__.py) |
| Probe harness | Not implemented; workstream 5 scope | [project_proposal.md](project_proposal.md#L316-L328) |
| PID/LSMI dependencies | Named in proposal references, to be added to environment | [project_proposal.md](project_proposal.md#L399-L403), [pyproject.toml](pyproject.toml) |

Ownership is assigned: workstream 5 ("Evaluation & fusion") covers the probe library, fusion-strategy wrappers, Aim 1 integration metrics *including PID*, controls and the results dashboard — while Aim 2's interpretability instruments are a cross-cutting stream layered on the same latents (see [Interpretability Toolkit: Probes, SAEs, LEACE](23-interpretability-toolkit-probes-saes-leace)). The deliverable list commits this metric library to the public GitHub infrastructure.

Sources: [project_proposal.md](project_proposal.md#L316-L328), [project_proposal.md](project_proposal.md#L24-L28)

## Where to Go Next

The underlap family sits between two sibling families in the Evaluation Science track. Read them in order to see the full Aim 1 instrument panel:

- [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information) — the preceding family; defines CKA, FOSCTTM and PID redundancy, the counterpart to uniqueness
- [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation) — the third family; includes the alignment-vs-uniqueness plot that consumes this page's outputs
- [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) — the biological task whose headline metric is the protein-modality retention ratio
- [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods) — the axis being evaluated; explains why SpaMV is "a direct test of underlap"