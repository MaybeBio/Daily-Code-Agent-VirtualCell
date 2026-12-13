

This page explains the benchmark landscape that the Virtual Tissue project surveyed before committing to its own evaluation design, and states — precisely — the hole that landscape leaves open. The purpose is not to list papers for completeness: it is to show, benchmark by benchmark, that **no existing study controls the variables the project needs controlled**. Understanding this gap is prerequisite context for everything downstream: the encoder inventory, the fusion grid, and the metric families all exist because of what the literature did not do.

The analysis below is drawn from the project proposal's "Motivation and gap" section, which organises the argument in three layers: what exists (§2.1), what is missing (§2.2), and why the missing piece matters (§2.3). Each layer sharpens the previous one.

Sources: [project_proposal.md](/project_proposal.md#L32-L55), [README.md](/README.md#L41-L55)

## The Benchmark Landscape: What Already Exists

The proposal's survey covers fourteen benchmarks and studies, grouped here by the modality pair or setting they target. The three modalities in play follow the project's core data model: **H&E** (single-cell morphology), **Visium** (whole-transcriptome, spot-level resolution), and **PhenoCycler** (single-cell multiplexed protein imaging). Every surveyed benchmark operates on a strict subset of this tri-modal, same-section setting — and that subset boundary is the source of the gap.

Sources: [README.md](/README.md#L59-L66), [project_proposal.md](/project_proposal.md#L32-L35)

| Benchmark / study | Modalities | What it compares | What it lacks for our question |
|---|---|---|---|
| HEST-1k / HEST-Benchmark (Jaume et al., NeurIPS 2024) | H&E + ST | Pathology patch encoders for predicting gene expression (10 in paper, ~25 on leaderboard) | No protein modality; no fusion |
| HESCAPE (Gindra et al., arXiv 2025) | H&E + ST | Contrastive pretraining with 5 image × 4 gene encoders | No protein; batch effects limit alignment |
| STP-BENCH (Chung et al., arXiv 2026) | H&E + Visium/Xenium | 21 virtual-ST methods; 5 image encoders under a controlled setting | No protein; shows encoder choice reorders method rankings |
| PhenoBench / PathoCellBench (MICCAI 2025) | H&E, with CODEX-derived labels | Pathology encoders for cell phenotyping | No ST; protein used only as labels, not as an encoded modality |
| Training-free probe audit (Bhattacharjee et al., arXiv 2026) | H&E + ST | 5 frozen pathology encoders, with shortcut and shift controls | No protein |
| scFM benchmarks (e.g. Hou et al., bioRxiv 2026) | scRNA-seq | 13 single-cell foundation models vs classical baselines | Not spatial; finds PCA often competitive |
| KRONOS (Shaban et al., arXiv 2025) | Multiplexed protein | Introduces a spatial proteomics encoder | Not an independent benchmark |
| Eva (Liu et al., bioRxiv 2026; Enable Medicine) | Multiplexed protein + H&E | Joint MIF/H&E masked autoencoder vs VirTues, KRONOS, ROSIE, GigaTIME, UNI, Prov-GigaPath | No transcriptomics; developer-run evaluation |
| COSIE (Li et al., bioRxiv 2026) | H&E, Visium HD, PhenoCycler/CODEX and others | One integration framework vs StabMap and SpaMosaic | Not an encoder audit; modalities split across adjacent sections |
| Ren et al. (Nat Commun 2025, SPATCH) | Visium HD + 3 ST platforms + adjacent CODEX + H&E | Assay platforms | Compares measurement technologies, not encoders |
| spora / spora [bench] (NeurIPS 2026 E&D; Bunne Lab, EPFL) | Multiplexed protein (IF, Orion, IMC, CODEX, MIBI), paired H&E for ~31% of tiles | VirTues, KRONOS, Eva vs baselines; H&E→protein translators; 6 tasks | Protein-centric; not tri-modal |
| spEMO (Liu T. et al., Nat Biomed Eng 2026) | H&E + ST; spatial RNA + protein (sequencing-based) | Pathology FM embeddings fused with omics; multi-modal alignment task | Developer-run; no protein imaging encoder; no tri-modal same-section setting |
| SpaMBench (2026, GitHub/Zenodo) | Spatial RNA + protein (ADT) and RNA + ATAC | 18 integration methods on 16 datasets with perturbations | No H&E; no pretrained encoders; protein is spot-level ADT, not imaging |
| Liu C. et al. (Nat Methods 2025) | Single-cell RNA, ADT, ATAC | 40 integration methods across integration geometries | Not spatial imaging; no H&E; no encoders |

Sources: [project_proposal.md](/project_proposal.md#L34-L51), [project_proposal.md](/project_proposal.md#L371-L378)

## Coverage Patterns: Why Fourteen Benchmarks Still Leave a Hole

Reading the table above as a pattern rather than a list reveals four benchmark *families*, each strong on one audit axis and structurally blind on the others. This is the key architectural insight of the survey: the landscape is not under-studied — it is **partitioned**, and no study spans the partition boundaries.

```mermaid
flowchart TD
    subgraph FAMILIES["Four benchmark families in the surveyed landscape"]
        direction LR
        F1["H&E + ST encoder benchmarks<br/>HEST · HESCAPE · STP-BENCH<br/>training-free probe audit · spEMO"]
        F2["Non-imaging integration benchmarks<br/>scFM benchmarks · SpaMBench<br/>Liu C. et al. 2025"]
        F3["Protein-imaging models and resources<br/>KRONOS · VirTues · spora[bench] · Eva"]
        F4["Integration frameworks and platform studies<br/>COSIE · Ren et al. (SPATCH)"]
    end

    G["Shared blind spot across all four families:<br/>controlled encoder × fusion variation<br/>on same-section tri-modal held-out data"]

    F1 -->|"encoders ✓ · protein ✗ · fusion ✗"| G
    F2 -->|"fusion ✓ · H&E ✗ · encoders ✗"| G
    F3 -->|"protein encoders ✓ · independent audit ✗"| G
    F4 -->|"multi-modal data ✓ · controlled axes ✗"| G
```

Sources: [project_proposal.md](/project_proposal.md#L34-L55)

The four families partition the problem space as follows:

| Family | Representative studies | Axis covered | Structural limitation |
|---|---|---|---|
| H&E + ST encoder benchmarks | HEST, HESCAPE, STP-BENCH, probe audit, spEMO | Pretrained encoder comparison | Protein modality absent; fusion uncontrolled or absent |
| Non-imaging integration benchmarks | scFM benchmarks, SpaMBench, Liu C. et al. | Fusion / integration method comparison | No H&E; no pretrained encoders; spot-level or non-spatial protein |
| Protein-imaging models and resources | KRONOS, VirTues, spora [bench], Eva | Protein encoder capability | Developer-run or single-model; no transcriptomics axis |
| Integration frameworks and platform studies | COSIE, Ren et al. (SPATCH) | Multi-modal data generation | Framework or assay comparison, not a controlled encoder audit |

Sources: [project_proposal.md](/project_proposal.md#L36-L51)

Notice the specific failure modes at each boundary. PhenoBench is the closest thing to a protein-in-the-loop H&E benchmark, but protein appears only as *ground-truth labels* for cell phenotyping — never as an encoded modality whose latent space is under audit. Eva goes furthest toward tri-modal (joint MIF/H&E pretraining) but omits transcriptomics entirely and is evaluated by its own developers. SpaMBench varies integration methods aggressively — 18 methods, 16 datasets, masking and noise perturbations — but its protein channel is spot-level ADT from sequencing, not protein *imaging*, and no pretrained encoders are in scope.

Sources: [project_proposal.md](/project_proposal.md#L41-L50)

## The Research Gap, Stated Precisely

The proposal condenses the survey into a two-clause gap statement, and both clauses are load-bearing:

> We found no published study that holds the specimens, spatial units, probes and splits constant while varying **pretrained encoders and fusion strategies across all three modalities**. We also found none that does so on **same-section** tri-modal data held out from all tools' training and validation.

Sources: [project_proposal.md](/project_proposal.md#L53-L55)

```mermaid
flowchart LR
    subgraph CONDITIONS["Four conditions a complete audit must satisfy simultaneously"]
        direction TB
        C1["① Fixed specimens, spatial units,<br/>probes and splits"]
        C2["② Pretrained encoder variation<br/>across H&E, RNA and protein"]
        C3["③ Fusion / integration<br/>strategy variation"]
        C4["④ Same-section tri-modal data<br/>unseen by every tool under test"]
    end
    C1 --> GAP["The gap:<br/>no published study satisfies<br/>all four conditions together"]
    C2 --> GAP
    C3 --> GAP
    C4 --> GAP
    GAP --> DESIGN["Virtual Tissue benchmark:<br/>encoder × fusion grid on the<br/>Badoual same-section HNSCC anchor"]
```

Sources: [project_proposal.md](/project_proposal.md#L53-L55), [project_proposal.md](/project_proposal.md#L81-L106)

Each condition is a distinct failure that partial benchmarks cannot detect. Without condition ①, a ranking cannot attribute performance differences to the method rather than the data. Without ②, encoder choice silently confounds whatever is being compared. Without ③, integration behaviour — whether fusion loses, distorts, or over-aligns information — is never isolated. Without ④, "held-out" claims are unverifiable, which matters because release-date and training-list checks (detailed in the [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology)) show that encoder exposure to public data is real and uneven.

Sources: [project_proposal.md](/project_proposal.md#L53-L55), [project_proposal.md](/project_proposal.md#L133-L164)

## Why Closing the Gap Matters: Five Evidence Points

The gap would be an academic nicety if existing results did not already show its consequences. The proposal assembles five independent findings, each from a different surveyed study, that collectively justify building the audit. This is the strongest part of the argument — the gap is not inferred, it is *demonstrated* by the literature's own results.

Sources: [project_proposal.md](/project_proposal.md#L57-L63)

| # | Finding | Source study | Consequence for this project |
|---|---|---|---|
| 1 | **Encoder choice is a hidden confound.** Standardising the image encoder substantially changed downstream method rankings. | STP-BENCH | Any multi-modal comparison that fixes only the fusion method is not interpretable; the encoder axis must be explicit |
| 2 | **Simple baselines are often competitive.** PCA remains competitive with single-cell foundation models in some settings. | Hou et al., 2026 | Every encoder axis needs classical baselines, otherwise "better than a foundation model" is unfalsifiable |
| 3 | **Rankings depend on the metric.** No pathology encoder dominated every evaluation dimension. | PathScaleBench | Metric families must be reported separately, never collapsed into one aggregate score |
| 4 | **Adjacent sections differ measurably.** Same-section and consecutive Visium sections shared only ~75% of top 3,000 highly variable genes, with differences concentrated in tumour spots. | Badoual preprint | "Same-section" alignment is not an incidental luxury; it is the precondition for trustworthy cross-modal ground truth |
| 5 | **Developer-run evaluations have acknowledged limits.** Eva's authors note restricted out-of-distribution data availability and possible label bias, and call for a gold-standard dataset. | Eva | Independent, held-out evaluation is the missing service this project provides |

Sources: [project_proposal.md](/project_proposal.md#L57-L63)

> [!TIP]
> Finding 4 deserves particular attention: the ~75% HVG overlap between same-section and adjacent Visium sections means that studies built on adjacent-section registration (COSIE, SPATCH, most of the field) carry a measurable assay-induced shift into every cross-modal comparison. This is the technical justification for the project's insistence on the same-section Badoual anchor rather than the more abundant adjacent-section datasets.

## From Gap to Testable Questions

The gap defines a *methodological* deficit; the anchor dataset then supplies *biological* stakes. Because protein was measured on the same section as RNA in the Badoual HNSCC specimens, the source study's observations come with direct ground truth — making them usable as benchmark tasks rather than mere anecdotes. Two observations from the paper drive the project's primary evaluation questions: PD-L1 protein appearing more localised and intense than its *CD274* RNA signal (RNA–protein discordance), and Tregs and B cells being rarely dominant in any single Visium spot and therefore hard to distinguish there.

Sources: [project_proposal.md](/project_proposal.md#L65-L75)

The bridge to evaluation is deliberate: both cases are situations where **a model that simply aligns modalities could score well while discarding exactly the biology that matters**. Discordance-averaging and sub-dominant-population blindness are failure modes that conventional integration metrics cannot see — which is why the metric families in the Evaluation Science section treat underlap and over-alignment as first-class citizens. The two biological questions are developed fully in [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) and [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection); the dataset itself is documented in [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc).

Sources: [project_proposal.md](/project_proposal.md#L65-L75)

## How the Gap Constrains the Benchmark Design

The gap statement translates directly into the design's two axes. **What varies** is exactly what the literature never varied together: H&E image encoders, Visium RNA encoders, PhenoCycler protein encoders, joint H&E + protein encoders, H&E→protein translators as cross-modal baselines, and fusion strategies from single-modality through tri-modal early/late/cross-attention fusion — with established integration methods (COSIE, StabMap, SpaMosaic, HESCAPE-style contrastive alignment) treated as fusion operators on the same axis, because they perform the same function and are the established baselines a new fusion must beat.

Sources: [project_proposal.md](/project_proposal.md#L170-L198)

**What is held constant** maps one-to-one onto gap condition ①: specimens and registration, spatial units, probe type, embedding dimensionality, splits and seeds. The candidates that populate the varying axis are inventoried in [Encoder Landscape: Candidates and Baselines](14-encoder-landscape-candidates-and-baselines), the fusion axis is expanded in [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods), and the controlled-variable protocol continues in [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls).

Sources: [project_proposal.md](/project_proposal.md#L204-L210)

> [!TIP]
> When evaluating any future claim against this benchmark, apply the gap's four conditions as a checklist: if a result varies data alongside methods, or if the evaluation data was plausibly in a tool's training corpus, the result is outside the evidence class this project was designed to produce. The proposal's own held-out audit (checked 3 Nov 2026) found, for example, that Eva's training set includes 327 UPMC-HNC regions — a concrete instance of why condition ④ requires per-encoder verification rather than assumption.

## Where to Go Next

This page closes the "why" half of Project Foundations. The recommended progression from here:

- Continue through Project Foundations: [Team Structure and Research Workstreams](9-team-structure-and-research-workstreams) maps the gap-driven work plan onto five contributor streams.
- Move into the Data Landscape to see the anchor dataset the gap analysis depends on: [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc), then [Public Supporting Dataset Landscape](11-public-supporting-dataset-landscape) and the exposure-audit detail in [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology).
- Proceed to Benchmark Design to see how the gap becomes a concrete grid: [Encoder Landscape: Candidates and Baselines](14-encoder-landscape-candidates-and-baselines) → [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods) → [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls).

The upstream companion to this page is [Modality Complementarity: H&E, Visium, PhenoCycler](7-modality-complementarity-hande-visium-phenocycler), which explains *why* three modalities are needed at all; this page explains why auditing them together does not yet exist.
