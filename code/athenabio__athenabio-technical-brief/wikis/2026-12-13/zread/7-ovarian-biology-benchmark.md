

The Ovarian Biology Benchmark is the evaluation arm of the **Genesis Reference Dataset**: a hidden test set constructed by withholding data from 30 of the 161 Genesis donors, against which external teams can submit AI models for scoring on defined ovarian-biology tasks. Where the preceding pages cover how Genesis data is *designed* ([Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design)), *generated* ([Multi-Omics Assay Stack](5-multi-omics-assay-stack)), and *normalized* ([Harmonization and QC Framework](6-harmonization-and-qc-framework)), this page covers how that data becomes a **measurable, contamination-controlled yardstick** for the field's models.

Sources: [README.md](README.md#L64-L67), [README.md](README.md#L26-L39)

## Architectural Position Within Genesis

The benchmark is not a separate dataset — it is a **partitioning policy and task definition layer** applied on top of the Genesis multimodal atlas. Every upstream property of Genesis is load-bearing for the benchmark's validity: the adjacent-section assay design enables cross-modal prediction tasks, the shared reference controls and bridging samples prevent batch artifacts from leaking into task labels, and the common coordinate framework at donor, sample, and cell level is what makes a single scoring harness meaningful across sites.

The following diagram shows the dependency chain from atlas construction to benchmark operation:

```mermaid
flowchart TB
    subgraph GEN["Genesis Multimodal Atlas — 161 donors"]
        A1["Adjacent-section spatial transcriptomics"]
        A2["scRNA-seq / snRNA-seq"]
        A3["sn/scATAC-seq chromatin"]
        A4["Mass-spectrometry proteomics"]
        Q["Shared QC + common coordinate framework<br/>donor · sample · cell level"]
        A1 --> Q
        A2 --> Q
        A3 --> Q
        A4 --> Q
    end
    subgraph PART["Partitioning Policy"]
        SPLIT{"30 / 161 donor holdout"}
        Q --> SPLIT
    end
    subgraph BENCH["Ovarian Biology Benchmark"]
        T1["Task: image → spatial expression"]
        T2["Task: protein-level inference"]
        T3["Task: ovarian reserve estimation"]
        H["Hidden test set — withheld donors"]
    end
    SPLIT -->|"public training release"| TRAIN["Open FAIR-compliant training data"]
    SPLIT -->|"withheld"| H
    H --> T1 & T2 & T3
    EXT["External team models"] --> T1 & T2 & T3
```

Because Genesis deposits data with open, FAIR-compliant access, processed objects, and detailed protocols, the same resource serves both hypothesis-driven science and the pretraining of a multimodal foundation model — and the benchmark is the instrument that tells the field whether such models actually generalize.

Sources: [README.md](README.md#L26-L39), [README.md](README.md#L37-L38)

## Hidden Test Set: The 30-Donor Holdout

The core design decision is stark and simple: **data from 30 of the 161 donors is withheld** from public release and reserved as the hidden test set. The remaining ~131 donors form the open, reusable training corpus. This is a donor-level split, not a sample-level split — a critical distinction, because splitting at the section or cell level would allow near-duplicate tissue from the same donor to appear on both sides of the partition and silently invalidate every reported score.

> [!TIP]
> Donor-level partitioning is the contamination-control primitive here: the brief specifies that modalities are registered into a common coordinate framework **at the donor, sample, and cell level**, which means a model that memorizes donor-specific tissue morphology cannot pass the holdout. The holdout donor set must never intersect the public release — otherwise the benchmark degrades into a train-set leaderboard.

| Design property | Specification | Engineering consequence |
|---|---|---|
| Total donor pool | 161 donor ovaries (biobank of cryopreserved tissue, ages from 12 upward, dense through the reproductive years) | Sufficient density for stratified age-balanced splits |
| Withheld test donors | 30 of 161 | ~19% of donors reserved for hidden evaluation |
| Partition unit | Donor (not section, not cell) | Prevents donor-level memorization leakage |
| Age/batch/compartment balance | Balanced across runs with shared reference controls and bridging samples | Task labels are not confounded by batch effects |
| Release status of holdout | Withheld; test set "for AI models in use by outside groups" | Scores measure generalization, not retraining |

The delivery milestone for this design is explicit in the Year-5 deliverables: *"Genesis tissue reference released, with a hidden test set for AI models (ovarian biology benchmark) in use by outside groups."* The fund roadmap image below shows the phased structure in which that deliverable lands (gate mechanics are covered in [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates)).

![Fund roadmap · 3 phases, 2 gates](https://github.com/user-attachments/assets/0d2ac28b-6574-45fe-a7bf-7bae5f8a6485)

Sources: [README.md](README.md#L64-L67), [README.md](README.md#L26-L39), [README.md](README.md#L35-L36), [README.md](README.md#L45-L47), [README.md](README.md#L41-L43)

## Benchmark Tasks

Three task families are named in the brief, each exercising a different axis of the multimodal stack. Together they force models to demonstrate cross-modal integration rather than single-modality curve-fitting:

| # | Task | Input modality | Prediction target | Capability under test |
|---|---|---|---|---|
| 1 | Predicting spatial gene expression from tissue images | H&E / tissue morphology images | Spatially resolved gene expression maps | Vision-language-of-biology: can a model infer molecular state from morphology alone? |
| 2 | Inferring protein levels | Transcriptomic measurements (scRNA/snRNA) | Mass-spectrometry-measured protein abundance | Cross-omic translation: does the model capture the transcription→protein relationship? |
| 3 | Estimating ovarian reserve | Multimodal donor data | Ovarian reserve (the field's missing surrogate endpoint) | Clinical abstraction: can molecular data predict the phenotype the field cares about? |

Task 1 is enabled by the **adjacent-section assay design**: cryosections are assigned to neighboring-section assays, so image and spatial-transcriptomics measurements come from physically adjacent tissue — the pairing that makes image→expression prediction a well-posed supervised problem. Task 2 exploits the joint sequencing-plus-proteomics design that links gene expression with chromatin accessibility and protein-level readouts. Task 3 is the most strategically loaded: the brief identifies the absence of any accepted measure of oocyte quality as a primary field bottleneck, and a reproducible computational estimate of ovarian reserve is a direct attack on that gap.

> [!TIP]
> These three tasks form an implicit difficulty gradient: task 1 is within-sample cross-modal prediction, task 2 is cross-omic mapping across assay platforms, and task 3 requires integrating everything into a clinical-scale estimate. A leaderboard over this gradient functions as a diagnostic instrument for *where* a model's ovarian-biology understanding breaks down — not just a single scalar score.

Sources: [README.md](README.md#L64-L67), [README.md](README.md#L31-L33), [README.md](README.md#L18-L20)

## Submission Protocol and Evaluation Loop

The evaluation model is **external submission against a withheld ground truth** — the same pattern that transformed fields like protein structure prediction. External teams can submit models to the benchmark, and the hidden test set is explicitly designed to be "in use by outside groups" as a Year-5 delivery outcome. The loop is closed by the open-data-release lever: harmonized datasets are released on a fixed schedule after QC and are *not* held hostage to paper publication, which guarantees a stable, predictable public training corpus that submission teams can build against.

```mermaid
sequenceDiagram
    participant F as AthenaBIO Fund
    participant R as Genesis Public Release
    participant E as External Team
    participant B as Hidden Test Set (30 donors)
    F->>R: Release training donors (~131) on fixed schedule post-QC
    F->>B: Withhold 30 donors (never released)
    E->>R: Download open FAIR-compliant data, train model
    E->>B: Submit model / predictions for scoring
    B->>F: Score against withheld ground truth
    F->>E: Return benchmark results
    Note over F,E: Submissions tracked as a fund KPI:<br/>"external teams submitting to the benchmark"
```

Sources: [README.md](README.md#L64-L67), [README.md](README.md#L45-L47), [README.md](README.md#L56-L62)

## The Benchmark as a Measured Adoption Signal

The benchmark is wired directly into the fund's impact measurement framework — it is not a research side-project but a tracked success metric. Under the **Standards adoption** measurement category, the fund explicitly counts "external teams submitting to the benchmark" as a measured quantity, published annually against pre-set targets. This matters because it shifts the definition of success from *data produced* (an input, which the fund explicitly refuses to count as success) to *models evaluated* (a use signal).

| Measurement stage | Timeframe | Benchmark-related signal |
|---|---|---|
| Delivery | Year 5 | Hidden test set released and "in use by outside groups" |
| Uptake | Years 6–8 | Models trained on Genesis data by unfunded groups; submissions to the benchmark |
| Adoption | Years 9+ | Benchmark-validated models feeding biomarker qualification and trial endpoint adoption |

The same external-use telemetry that governs the benchmark — downloads, access requests, publications by unfunded groups, models trained — feeds the broader impact accounting described in [Impact Measurement Framework](12-impact-measurement-framework), and the metadata standard the benchmark depends on is detailed in [AI-Ready Data Criteria](8-ai-ready-data-criteria).

Sources: [README.md](README.md#L100-L114), [README.md](README.md#L108-L114), [README.md](README.md#L45-L47)

## Why the Benchmark Must Be Philanthropy-Built

The brief's bottleneck analysis explains why this artifact cannot emerge from the existing ecosystem. Ovarian biology has **no validated biomarkers, no standardized clinical endpoints and no reference dataset** — and private markets will not build these because no single sponsor can capture their value. Validated reference data and the benchmarks built on it behave like **public goods**: expensive to make, useful to everyone, impossible to monetize alone. A hidden test set is the purest expression of this logic — its entire value depends on being open enough for anyone to enter and guarded enough that entry means something.

Without this coordination layer, ovarian data keeps being collected lab by lab on incompatible protocols, much of it never released, and no comparable model evaluation is possible. The benchmark is therefore the fund's mechanism for converting a one-time tissue investment into a **standing field-wide scoreboard** — the infrastructure no individual lab or atlas project is set up to deliver.

Sources: [README.md](README.md#L16-L22), [README.md](README.md#L69)

## Reading Path

This page completes the Genesis Reference Dataset track. Recommended progression:

- **Prerequisites**: [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design) → [Multi-Omics Assay Stack](5-multi-omics-assay-stack) → [Harmonization and QC Framework](6-harmonization-and-qc-framework) — the data-generation machinery the benchmark partitions
- **Next**: [AI-Ready Data Criteria](8-ai-ready-data-criteria) — the six-criteria standard every released Genesis dataset (including benchmark-adjacent data) must meet
- **Then**: [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates) — the phase/gate structure in which the Year-5 benchmark deliverable is scored
