

This page documents the project brief as set by the mentors and the concrete criteria against which the project will be judged. It bridges two source documents: the repository's public framing in `README.md` (the one-sentence brief, the three success criteria, and the deliverable) and the working document `project_proposal.md` (the draft that operationalises those criteria into two measurable aims, metric families, and ground-truth tests). For an intermediate developer joining the repository, this is the contract that everything else — encoders, metrics, splits, interpretability tooling — exists to satisfy.

## The Brief: One Model, Any Subset of Measurements

The mentors' assignment, stated verbatim in the README, is to build an **interpretable** model for a cell-resolved "virtual tissue" from **incomplete** spatial multi-omics. Two adjectives carry the weight: *interpretable* means the model's latent representations must be auditable against known biology, not just performant; *incomplete* means the model must work when a modality is missing entirely, and its uncertainty must widen honestly to match. The README also names the methods the brief expects to see: cross-modal and contrastive representation learning, morphology-guided deconvolution, and optimal transport or graph-based spatial alignment.

Sources: [README.md](README.md#L69-L84)

The motivation for this framing is practical rather than academic. **H&E** is cheap and everywhere; **Visium** and **PhenoCycler** are rare and expensive. A model that learns from fully paired data but still behaves sensently on H&E alone is a model a hospital could actually run — this is the plain-terms justification the README gives for why the project matters. The concept animation below illustrates the core idea: three modalities feed one shared representation that outputs a cell-resolved tissue map, and the uncertainty band widens as modalities are removed.

![Concept sketch: three modalities feed one shared representation that outputs a cell-resolved tissue map, and uncertainty widens as modalities are removed](https://github.com/unaite-bio/virtual-tissue/blob/main/assets/readme/concept.gif?raw=true)

Sources: [README.md](README.md#L41-L56), [README.md](README.md#L35-L37)

## The Three Measurements and the Incompleteness Premise

The incompleteness premise is not an abstraction — it follows directly from what each assay physically measures. Each modality sees something the others cannot, and no sample is guaranteed to have all three. The README summarises this in a three-row table, reproduced here:

| Modality | What it measures | Resolution | What it cannot see |
|---|---|---|---|
| **H&E** | tissue morphology | single cell, by shape | any molecule directly |
| **Visium** | the whole transcriptome | spots holding several cells | which cell in a spot said what |
| **PhenoCycler** | multiplexed protein imaging | single cell | anything not on the antibody panel |

Sources: [README.md](README.md#L59-L66)

The proposal sharpens the premise into a **pairing continuum**: modalities may be strongly paired (same section), on adjacent sections, or missing altogether — and the benchmark's anchor dataset (a same-section H&E + Visium + PhenoCycler HNSCC specimen from the Badoual Lab) is chosen precisely because it supplies ground truth at the strong end of that continuum. The full complementarity analysis and the anchor dataset itself are covered in depth on dedicated pages, so we flag them here only as the evidentiary basis for the success criteria below.

Sources: [project_proposal.md](project_proposal.md#L12-L14), [README.md](README.md#L74-L78)

For the deeper treatment of these topics, see [Modality Complementarity: H&E, Visium, PhenoCycler](7-modality-complementarity-hande-visium-phenocycler) and [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc).

## From Brief to Measurable Aims

The proposal translates the brief into **two central aims**, which is the key conceptual move of the whole project: success is measured on the *quality of integration* and on the *biology encoded in the latents*, not on a single downstream score. **Aim 1** defines and applies metrics that quantify how well each strategy integrates the three modalities — what information is shared (overlap), what is lost or left modality-specific (underlap), and whether integration wrongly forces agreement where the biology disagrees (over-alignment). **Aim 2** uses interpretability methods (concept probes, sparse autoencoders, concept erasure, and intervention where decoders exist) to ask whether the encoder and integration latents represent biological relationships already established in the source data.

Sources: [project_proposal.md](project_proposal.md#L18-L22)

The following concept diagram shows how the pieces relate. Read it top-down: the one-sentence brief generates three data science challenges (resolution mismatch, the pairing continuum, per-reconstruction uncertainty); the proposal operationalises the challenges into two aims; the aims are validated through the README's three success criteria; and all of it converges on the deliverable. Note that the diagram's edge structure is deliberate — Aim 1 exists mainly because of the pairing continuum and uncertainty challenges, while Aim 2 is what makes the model *interpretable* rather than merely multimodal.

```mermaid
graph TB
    B["THE BRIEF<br/>One interpretable, cell-resolved model<br/>from incomplete spatial multi-omics"]

    subgraph C["Data science challenges"]
        C1["Learn across spatial resolutions<br/>(single cell ↔ multi-cell spots)"]
        C2["Handle the pairing continuum<br/>(same-section / adjacent / missing)"]
        C3["Quantify uncertainty<br/>of every reconstruction"]
    end

    subgraph A["Proposal aims"]
        A1["Aim 1: integration quality<br/>overlap · underlap · over-alignment"]
        A2["Aim 2: biology in the latents<br/>Q1 RNA–protein discordance · Q2 sub-dominant populations"]
    end

    subgraph S["Success criteria"]
        S1["Accurate cell type / state recovery"]
        S2["Generalisation when a modality is absent"]
        S3["Same-section PhenoCycler ground truth"]
    end

    D["DELIVERABLE<br/>Reusable multimodal model + open benchmark"]

    B --> C1
    B --> C2
    B --> C3
    C2 --> A1
    C3 --> A1
    C1 --> A2
    A1 --> S1
    A1 --> S2
    A2 --> S1
    A2 --> S3
    S1 --> D
    S2 --> D
    S3 --> D
```

Sources: [README.md](README.md#L69-L93), [project_proposal.md](project_proposal.md#L18-L28)

## The Success Criteria, Operationalised

The README names three criteria — "how we will know it works": accurate recovery of cell type and cell state, generalisation when one modality is absent, and validation against same-section PhenoCycler ground truth. The proposal's contribution is to make each one *measurable*, by attaching it to a specific metric family, test, or control. All metrics are computed on each joint latent **and** on each unimodal latent, so every number has a unimodal reference, and families are reported separately rather than collapsed into one aggregate score — because rankings depend on the metric.

Sources: [README.md](README.md#L86-L90), [project_proposal.md](project_proposal.md#L212-L214)

| Success criterion (README) | Proposal operationalisation | Evidence location |
|---|---|---|
| Accurate recovery of cell type and cell state | Aim 2 tests: PD-L1 discordance recovery, malignant-state probes, Treg/B-cell detection limit curves; conventional conservation metrics (ARI, NMI, ASW, cLISI) against pathologist annotations and PhenoCycler-derived composition | Metric family D; Q1 tests 1–3; Q2 tests 1–4; secondary-concepts ledger |
| Generalisation when one modality is absent | Missing-modality degradation (drop one modality at inference, re-report families A–C); perturbations (feature masking, noise, coordinate jitter) | Metric family E |
| Validation against same-section PhenoCycler ground truth | Ground truth defined as PhenoCycler marker intensity aggregated to pseudospots (Q1) and per-pseudospot Treg/B-cell fractions from single-cell annotations (Q2); concepts carry weight only with orthogonal cross-modal validation | Q1/Q2 ground-truth definitions; circularity rule |

Sources: [README.md](README.md#L86-L90), [project_proposal.md](project_proposal.md#L240-L247), [project_proposal.md](project_proposal.md#L251-L271)

One criterion deserves its own subsection because the proposal treats it as the project's sharpest test.

### The Key Pass/Fail Comparison

For PD-L1 discordance and sub-dominant immune populations specifically, the proposal poses a single question that links both aims: **is the signal better recovered and better represented in the integrated latent than in the best single-modality latent?** A positive answer demonstrates that integration adds biology; a negative answer shows the model achieved only alignment. This is the closest thing the project has to a pass/fail line, and it matters because a model that simply aligns modalities could look good on conventional metrics while losing exactly the biology that makes the data interesting.

> [!TIP]
> The brief's "incomplete" premise is enforced *structurally*, not rhetorically: metric family E drops a modality at inference time and re-measures families A–C, and the split design forbids random spot splits entirely (leave-one-sample-out with spatial blocks) because of spatial autocorrelation. Any code you write for evaluation inherits these constraints — a random spot split is not merely discouraged, it is invalid evidence.

Sources: [project_proposal.md](project_proposal.md#L300), [project_proposal.md](project_proposal.md#L75), [project_proposal.md](project_proposal.md#L302-L306)

## The Deliverable

The README and the proposal define the deliverable at two levels, and both count. At the product level, the README commits to **a reusable multimodal model that turns sparse, heterogeneous measurements into a unified cellular map of the tumour microenvironment**. At the scientific level, the proposal frames the deliverable as an **open benchmark**: infrastructure in the GitHub repository (data loaders, a fixed evaluation protocol, integration metrics, an interpretability toolkit), results for every encoder and fusion strategy, and a write-up — with the final form of the benchmark still marked "to be confirmed" in the draft.

| Deliverable tier | What it is | Status |
|---|---|---|
| Model | Reusable multimodal model → unified cell-resolved map of the tumour microenvironment | Committed in README |
| Infrastructure | Data loaders, fixed evaluation protocol, integration metrics, interpretability toolkit, in-repo | Committed in proposal |
| Results & write-up | Results for every encoder × fusion strategy combination, plus a write-up | Committed in proposal; benchmark scope TBC |

Sources: [README.md](README.md#L92-L93), [project_proposal.md](project_proposal.md#L24-L28)

## Constraints That Qualify Success

Three rules in the proposal act as guardrails on what counts as success, and they are worth internalising before writing any evaluation code. First, **held-constant controls**: specimens and registration, spatial units, probe type (linear/ridge plus one non-linear), embedding dimension (PCA to a fixed dimension, as in HEST), and splits and seeds are fixed across all methods, so differences in results are attributable to encoders and fusion strategies rather than preprocessing. Second, the **circularity rule**: concepts defined from one modality (e.g. malignant states derived from Visium) are only informative when tested in latents from *other* modalities or in the joint latent; concepts with orthogonal validation across modalities (IHC confirmation, blinded pathology) carry the most weight. Third, **reporting discipline**: results are reported separately for cancer vs precancerous samples, and separately for same-section vs adjacent-section settings, never pooled into a single flattering number.

Sources: [project_proposal.md](project_proposal.md#L204-L210), [project_proposal.md](project_proposal.md#L289), [project_proposal.md](project_proposal.md#L302-L306)

> [!TIP]
> One success criterion is designed to be able to *retire itself*. Q2 (sub-dominant immune population detection) is explicitly conditional: its test 0 exists to quantify whether enough spots exist where Tregs and B cells are present but not dominant — and if not, Q2 is dropped or merged into a supporting cell-phenotyping task. This self-auditing structure is a pattern to preserve: premises get measured before tests built on them get run.

Sources: [project_proposal.md](project_proposal.md#L73), [project_proposal.md](project_proposal.md#L262-L267)

## Project Envelope: Team, Duration, and Status

For orientation, the proposal carries metadata that frames how firm each of the above commitments currently is. The document is a **draft for team review**, dated 27 October 2026, with a planned duration of **9 months** executed by five equal fellows. The work is divided into five workstreams (data & registration, H&E encoders, RNA encoders, protein encoders, evaluation & fusion) with Aim 2 interpretability as a cross-cutting stream — the full division of labour is covered on the team-structure page. Three open questions are listed in the proposal itself, including whether integration methods count as fusion operators (provisionally answered: yes, applied on top of fixed encoder outputs) and which probe is primary for Aim 2 latent surgery.

| Attribute | Value |
|---|---|
| Proposal status | Draft for team review |
| Date | 27 October 2026 |
| Planned duration | 9 months |
| Fellows | Gary Klajer, Christian Langridge, Faith Ogundimu, Amine Ould, Raphaël Rubrice |
| Mentors | Jérémie Kalfon (single-cell foundation models), Cécile Badoual (pathology, Gustave Roussy), Quentin Garrido (representation learning, AMI Labs) |
| Programme | Unaite Fellowship for AI in Biology, inaugural cohort, Paris, 2026–27 |

Sources: [project_proposal.md](project_proposal.md#L1-L6), [project_proposal.md](project_proposal.md#L316-L336), [README.md](README.md#L97-L110)

## Where to Go Next

This page defines *what success means*; the following pages define *what you will work with and against*. A logical reading order from here: [Modality Complementarity: H&E, Visium, PhenoCycler](7-modality-complementarity-hande-visium-phenocycler) for why the three assays interlock, [Related Benchmarks and the Research Gap](8-related-benchmarks-and-the-research-gap) for the evidence that this benchmark fills a real void, [Team Structure and Research Workstreams](9-team-structure-and-research-workstreams) for where your work fits, and [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc) for the data every success criterion ultimately bottoms out in. The metric families introduced above are expanded in full in the Evaluation Science section, starting with [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information).
