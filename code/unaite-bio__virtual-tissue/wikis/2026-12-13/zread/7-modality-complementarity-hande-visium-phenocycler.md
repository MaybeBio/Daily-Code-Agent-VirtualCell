

This page explains the **three spatial biology measurements** at the heart of the Virtual Tissue project: what each one can and cannot see, why their differences — their *complementarity* — are the scientific core of the benchmark, and how the team turns those differences into concrete, testable questions. Everything here is conceptual: the repository is still in its planning phase, so the material is grounded entirely in the project README and the team's research proposal rather than in code. If you have not yet read [Project Brief and Success Criteria](6-project-brief-and-success-criteria), that page is the natural entry point before this one.

## Why Three Modalities Instead of One

A pathology lab can look at the same piece of tumour in several ways. An **H&E** slide shows the shape of every cell and how the tissue is built. **Visium** reads out which genes are switched on, but in spots that each hold several cells at once. **PhenoCycler** measures dozens of proteins in each individual cell, but only the proteins on its antibody panel. The key sentence for everything that follows: *each one sees something the others cannot, and almost no sample has all three*.

Sources: [README.md](README.md#L41-L47)

The project's response to this asymmetry is a single model that takes whichever of the three measurements exist for a sample and reconstructs a **cell-resolved map of the tissue** — what each cell is, what state it is in, where it sits, and how sure the model is about each of those, even when a measurement is missing. The concept sketch below visualises exactly this: three modality inputs feed one shared representation, and output uncertainty widens as modalities are removed.

![Concept sketch: three modalities feed one shared representation that outputs a cell-resolved tissue map](<https://github.com/unaite-bio/virtual-tissue>/blob/main/assets/readme/concept.gif?raw=true)

Sources: [README.md](README.md#L13-L16), [README.md](README.md#L49-L51)

The complementarity framing also explains *why the project matters practically*. H&E is everywhere in hospitals, while Visium and PhenoCycler are rare and expensive. A model that learns from the paired data and still behaves sensibly on H&E alone is a model a hospital could actually run — the availability gap between modalities is itself part of the design problem, and it is developed further on [Project Brief and Success Criteria](6-project-brief-and-success-criteria).

Sources: [README.md](README.md#L53-L55)

## The Three Measurements at a Glance

The README condenses each modality into three attributes — what it measures, at what resolution, and its blind spot. This table is the most important reference on this page:

| Modality | What it measures | Resolution | What it cannot see |
|---|---|---|---|
| **H&E** | tissue morphology | single cell, by shape | any molecule directly |
| **Visium** | the whole transcriptome | spots holding several cells | which cell in a spot said what |
| **PhenoCycler** | multiplexed protein imaging | single cell | anything not on the antibody panel |

Sources: [README.md](README.md#L59-L66)

For a beginner, each row deserves a plain-language unpacking. **H&E** is the classic stained glass slide: haematoxylin and eosin colour cell nuclei and cytoplasm, so a trained eye (or a vision model) can identify cell types by shape and see tissue architecture — but the stain itself carries no molecular identity. **Visium** is a spatial transcriptomics platform: an array of *spots* is placed over the tissue, and each spot captures the **transcriptome** (the full set of messenger RNA molecules, i.e. which genes are switched on) from all the cells sitting on it — typically several cells per spot, so per-cell identity is lost. **PhenoCycler** (also known as CODEX) is multiplexed protein imaging: it cycles antibodies through the slide and photographs where each **protein** sits, resolving individual cells, but it can only ever report proteins included in its pre-chosen antibody **panel**.

Sources: [README.md](README.md#L41-L47), [project_proposal.md](project_proposal.md#L12-L14)

Each of the three modalities also already has its own family of pretrained AI encoders — pathology foundation models for H&E, expression foundation models for spatial transcriptomics, and newer foundation models for multiplexed protein imaging. The proposal's observation is that each family has mostly been evaluated on its own terms; bringing them onto a shared, held-out footing is what distinguishes this project, and the specific model candidates are catalogued on [Encoder Landscape: Candidates and Baselines](14-encoder-landscape-candidates-and-baselines).

Sources: [project_proposal.md](project_proposal.md#L10-L14)

## One Section, Three Views, One Representation

The diagram below summarises the architecture of the *concept*, not yet of code. Notation: solid arrows mean "measures / feeds into"; labels on nodes describe what each view can and cannot see. All three modalities are measured on the **same tumour section** in the anchor dataset, which is what allows their outputs to be compared position by position.

```mermaid
flowchart TB
    T["One tumour section"]
    T -->|"stain and image"| HE["H&amp;E<br/>sees: cell shapes, tissue architecture<br/>cannot see: molecules directly"]
    T -->|"spot array and sequencing"| VI["Visium<br/>sees: whole transcriptome<br/>cannot see: which cell in a spot said what"]
    T -->|"cycled antibodies and imaging"| PC["PhenoCycler<br/>sees: panel proteins, single cells<br/>cannot see: anything off the panel"]
    HE --> J["One shared virtual-tissue representation"]
    VI --> J
    PC --> J
```

The reason same-section measurement matters so much is evidential: because the protein was measured on the same section as the RNA, disagreements between the two views have *direct ground truth* — you can check, position by position, whether RNA and protein really tell different stories. This is stated explicitly as the basis of the project's biological questions, and it is why the anchor dataset (detailed on [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc)) is so central.

Sources: [project_proposal.md](project_proposal.md#L65-L67)

## The Vocabulary of Complementarity: Overlap, Underlap, Over-Alignment

To reason precisely about complementarity, the proposal introduces three terms. **Overlap** is information shared by two or more modalities — for example, a spot's morphology and its gene expression both reflect the same underlying cells, so some signal is redundant. **Underlap** is information held by only one modality — protein abundance that RNA cannot predict, or cell shapes that no sequencing read captures. **Over-alignment** is the failure mode where an integration method forces the modalities to agree in its shared representation, silently erasing genuine underlap. The concept map below shows how these terms connect to the project's two biological questions (dashed arrows mean "gives rise to").

```mermaid
flowchart TD
    MC["Modality complementarity:<br/>the three views cover different information"] --> OV["Overlap - information shared<br/>by two or more modalities"]
    MC --> UN["Underlap - information held<br/>by only one modality"]
    OV --> F["Fusion / integration:<br/>one joint latent"]
    UN --> F
    F -->|"if alignment is<br/>maximised blindly"| OA["Over-alignment:<br/>agreement forced where biology disagrees"]
    UN -.->|"Q1: PD-L1 protein signal<br/>absent from CD274 RNA"| Q1["Q1: RNA-protein discordance"]
    UN -.->|"Q2: Tregs and B cells rarely<br/>dominant in a Visium spot"| Q2["Q2: sub-dominant populations"]
```

Sources: [project_proposal.md](project_proposal.md#L216-L223), [project_proposal.md](project_proposal.md#L225-L233), [project_proposal.md](project_proposal.md#L235-L238)

> [!TIP]
> Recent research cited in the proposal ("To align or not to align", Tjandrasuwita et al., 2025) finds that maximising cross-modal alignment *helps* when information is mostly redundant but *hurts* when it is mostly modality-specific. For this project, high alignment scores alone are therefore not a success signal — alignment must be read against underlap preservation, a tension explored on [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information) and [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information).

The over-alignment concern is not hypothetical — it shapes the benchmark design itself. The proposal argues that whether integration forces agreement where biology disagrees depends on the integration objective: contrastive alignment rewards shared information, while methods with explicit shared and modality-specific latents are a direct test of underlap. This is why integration methods are treated as fusion operators on their own benchmark axis (the full taxonomy lives on [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods)).

Sources: [project_proposal.md](project_proposal.md#L193-L198)

## Two Biological Questions Born from Complementarity

The proposal grounds its benchmark in two observations the source study (Badoual Lab, same-section HNSCC) made in exactly this data — observations that only *exist* because the modalities differ.

**Q1 — RNA–protein discordance.** PD-L1 protein (PhenoCycler) appeared more localised and intense than *CD274* RNA (Visium), while podoplanin, TCF-1 and CD14 showed *concordant* RNA and protein patterns. The concordant markers serve as an internal control: they show the two platforms *can* agree, which makes the PD-L1 disagreement biologically meaningful rather than a measurement artefact. PD-L1 matters clinically — it is the main biomarker guiding immunotherapy decisions.

Sources: [project_proposal.md](project_proposal.md#L69-L70)

**Q2 — Sub-dominant immune populations.** The source study states that regulatory T cells (Tregs) and B cells, which are typically sparsely distributed, were rarely the dominant cell type in any single Visium spot and were therefore hard to distinguish in the Visium data — yet PhenoCycler's single-cell resolution resolves them. Note that Q2 is explicitly **conditional**: its first deliverable is to quantify per-spot Treg and B-cell fractions from PhenoCycler annotations, and Q2 proceeds only if enough spots exist where these populations are present but not dominant.

Sources: [project_proposal.md](project_proposal.md#L71-L73)

The sentence that ties complementarity to benchmark design is worth quoting in spirit: *both are cases where a model that simply aligns modalities could look good while losing exactly the biology that matters*. A representation that blurs protein back onto RNA, or that only encodes each spot's dominant cell type, scores well on conventional alignment metrics while destroying the two signals the project cares about most. That makes Q1 and Q2 strong tests of encoder and integration quality, developed fully on [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) and [Q2: Sub-Dominant Immune Population Detection](22-q2-sub-dominant-immune-population-detection).

Sources: [project_proposal.md](project_proposal.md#L75)

## Practical Asymmetries Beginners Should Expect

Complementarity sounds tidy in a table, but the raw data inherits each modality's quirks. The proposal's inventory of the Causer et al. 2023 supporting dataset (one tumour with Visium + H&E on the same section and 11-plex PhenoCycler on an *adjacent* section) is a useful concrete example of three such asymmetries, each of which you will meet throughout the project.

Sources: [project_proposal.md](project_proposal.md#L117-L123)

**Unit mismatch.** PhenoCycler reports per single cell; Visium reports per spot holding several cells. The project's shared unit of analysis is therefore the **pseudospot** — PhenoCycler marker intensity aggregated over the cells falling inside a Visium spot's footprint — with single-cell analysis used where available.

Sources: [project_proposal.md](project_proposal.md#L253-L255)

**Resolution mismatch.** Pathology encoders expect H&E at roughly 0.5 µm per pixel, but the Causer download only contains the Space Ranger high-resolution image at 3.28 µm per pixel — too coarse for those models — and the finer original scan was not published. Pixel scale is not a cosmetic detail; it determines which encoders can be applied at all.

Sources: [project_proposal.md](project_proposal.md#L120)

> [!TIP]
> Before feeding any H&E image into a pathology foundation model, always check its micrometres-per-pixel scale and resample to the encoder's expected resolution (typically ~0.5 µm/px). The same habit applies to the PhenoCycler side: panel coverage differs per dataset (one may lack PD-L1 or FOXP3 entirely), so check which markers exist before designing any protein-based test. The audit methodology for these checks is on [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology).

**Alignment provenance.** "Same-section" (all three assays on one section, as in the anchor dataset) and "adjacent-section" (protein imaged on the neighbouring section, as in Causer) are fundamentally different pairing guarantees: adjacent-section pairs are approximate because the tissue was cut twice. The proposal treats these two settings separately in its reporting, and the consequences are covered on [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc).

Sources: [project_proposal.md](project_proposal.md#L94-L97), [project_proposal.md](project_proposal.md#L117-L121)

## How the Project Turns Complementarity into a Measurable Test

The complementarity vocabulary becomes concrete through one design rule: every integration-quality metric is computed on each joint latent **and** on each unimodal latent, so every number has a single-modality reference point. (A *latent* is the numeric embedding a model produces for a spot or cell.) Without that unimodal baseline, you could not tell whether integration added anything or merely averaged its inputs.

Sources: [project_proposal.md](project_proposal.md#L212-L214)

Two examples show the pattern. The **retention ratio** probes modality-*m* targets from the joint latent and divides by performance from modality *m*'s own latent — a value below 1 means integration *lost* unimodal information, which is underlap destruction made measurable. Conversely, the **missing-modality degradation** test drops one modality at inference and reports how the overlap, underlap and over-alignment metrics change, which operationalises the "works on H&E alone" ambition from the project brief.

Sources: [project_proposal.md](project_proposal.md#L228-L230), [project_proposal.md](project_proposal.md#L245-L247)

The proposal closes Aim 2 with the comparison that links everything on this page: for PD-L1 discordance and sub-dominant immune populations specifically, *is the signal better recovered and better represented in the integrated latent than in the best single-modality latent?* An affirmative answer shows integration adds biology; a negative one shows it only adds alignment. That single contrast is the practical payoff of taking modality complementarity seriously.

Sources: [project_proposal.md](project_proposal.md#L300)

## Where to Go Next

This page gave you the conceptual vocabulary; the catalog develops each thread in order. Continue in reading order to [Related Benchmarks and the Research Gap](8-related-benchmarks-and-the-research-gap), which shows why no existing study benchmarks encoders across all three modalities on same-section data. Then ground the concepts in real data with [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc) and the hands-on [Causer Dataset Exploratory Analysis Notebook](13-causer-dataset-exploratory-analysis-notebook), where the asymmetries described above are visible in actual files. When you are ready for the benchmark machinery, revisit this page's vocabulary through [Encoder Landscape: Candidates and Baselines](14-encoder-landscape-candidates-and-baselines), [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods), and the metric deep dives [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information), [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information), and [Over-Alignment and Discordance Preservation](20-over-alignment-and-discordance-preservation).