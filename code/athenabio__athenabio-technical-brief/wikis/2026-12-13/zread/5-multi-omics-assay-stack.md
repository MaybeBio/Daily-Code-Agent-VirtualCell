

This page specifies the measurement technologies that compose the Genesis reference dataset: five assay modalities organized into two physical processing streams, executed under one standardized pipeline, and registered into a common coordinate framework at the donor, sample, and cell level. It covers what each modality measures, the linkage mechanisms that bind them into a single multi-omic object, and the study-design controls that make cross-modal fusion valid. Cohort selection rationale, QC methodology, and benchmark task definitions are owned by adjacent pages and are cross-referenced, not duplicated.

## Assay Stack Architecture

The stack's defining pattern is **bifurcation before measurement**: each donor's cryopreserved tissue — drawn from a biobank of 161 ovaries, sampled from both cortical and medullary compartments — enters a single standardized pipeline, then splits into two physical streams. The first stream keeps tissue intact: cryosections are assigned to **adjacent-section assays**, anchored by high-resolution single-cell spatial transcriptomics that preserves follicular structure. The second stream destroys tissue architecture deliberately: cells and nuclei isolated from matched tissue feed joint or paired scRNA-seq, snRNA-seq, and sn/scATAC-seq, plus mass-spectrometry-based proteomics. Running all streams through one pipeline is itself the batch-effect mitigation strategy — the stack minimizes technical variance by construction, not by post-hoc correction.

```mermaid
flowchart TD
    A["Cryopreserved ovarian tissue<br/>161 donors · cortical + medullary"] --> B["Single standardized pipeline"]
    B --> C["Cryosections<br/>(architecture preserved)"]
    B --> D["Dissociated cells / nuclei<br/>from matched tissue"]
    C --> E["Adjacent-section assay assignment"]
    E --> F["High-resolution single-cell<br/>spatial transcriptomics"]
    D --> G["Joint / paired scRNA-seq<br/>+ snRNA-seq"]
    D --> H["sn / scATAC-seq<br/>(chromatin accessibility)"]
    D --> I["Mass-spectrometry<br/>proteomics"]
    F --> J["Common coordinate framework<br/>donor → sample → cell"]
    G --> J
    H --> J
    I --> J
```

Sources: [README.md](README.md#L27-L33)

The two streams are complementary, not redundant. The spatial stream answers *where* — which cell states occupy which follicular and stromal niches. The dissociated stream answers *what regulates* — pairing expression with chromatin accessibility to recover gene regulatory programs. The proteomic layer closes the loop between transcript and protein. Registration into a common coordinate framework at the donor, sample, and cell level is what converts five parallel measurements into one queryable object.

Sources: [README.md](README.md#L31-L33), [README.md](README.md#L35)

> [!TIP]
> The adjacent-section pattern is the stack's core alignment primitive. Modalities that destroy tissue (dissociation for sc/sn assays) never run on the same section as the spatial assay — they run on serial neighbors. This is why cross-modal anchoring survives: the spatial map provides the coordinate anchor while destructive assays consume adjacent material from the same donor and compartment.

## Modality Composition Matrix

Each modality occupies a distinct position in the measurement space. The table below maps every layer of the stack to its input material and its role in the integrated dataset.

| Modality | Signal measured | Input material | Role in the stack |
|---|---|---|---|
| Single-cell spatial transcriptomics | Spatially-resolved gene expression at single-cell resolution | Cryosections (adjacent-section assignment) | Tissue-architecture anchor; preserves follicular structure |
| scRNA-seq | Per-cell transcriptomes | Cells isolated from matched tissue | Cell-state resolution in dissociated material |
| snRNA-seq | Per-nucleus transcriptomes | Nuclei isolated from matched tissue | Transcriptome capture from nuclear material |
| sn/scATAC-seq | Chromatin accessibility | Nuclei/cells from matched tissue | Regulatory logic; links expression to gene regulatory programs |
| Mass-spectrometry proteomics | Protein abundance | Material from matched tissue | Transcript-to-protein bridge |

Sources: [README.md](README.md#L31-L33)

## Tissue-Resolved Stream: Adjacent-Section Spatial Transcriptomics

The spatial layer begins with cryosectioning. Sections are not consumed arbitrarily — they are **assigned to adjacent-section assays**, with high-resolution single-cell spatial transcriptomics as the architectural anchor of the stack. Because ovarian biology is organized spatially (follicles at maturation stages, cortical vs. medullary compartments), preserving that geometry while other modalities run on neighboring sections is what lets downstream analyses place dissociated cell states back into their tissue context. Both cortical and medullary compartments from post-mortem donor tissue enter this stream, ensuring the atlas covers the two structurally distinct regions of the ovary rather than a single compartment bias.

Sources: [README.md](README.md#L31), [README.md](README.md#L29)

## Dissociated Stream: Joint/Paired Single-Cell, Single-Nucleus, and Chromatin Assays

The second stream processes cells and nuclei isolated from tissue **matched** to the sections used for spatial profiling. The design is explicitly *joint or paired*: scRNA-seq and snRNA-seq capture expression from both cellular and nuclear material, while sn/scATAC-seq captures chromatin accessibility from the same matched material. This pairing is what enables the stack's central analytical claim — linking gene expression with chromatin accessibility and gene regulatory programs. Single-modality atlases can cluster cell states; paired expression–accessibility data can attribute those states to regulatory mechanisms, which is the prerequisite for the Year-5 deliverable of mapping menopause-timing loci to the ovarian cell types and regulatory regions where they act.

```mermaid
flowchart LR
    S["Spatial transcriptomics<br/>tissue architecture"] --- R["Cross-modal registration"]
    E["scRNA-seq / snRNA-seq<br/>expression"] --- R
    A["sn / scATAC-seq<br/>chromatin accessibility"] --- R
    P["Mass-spec proteomics<br/>protein abundance"] --- R
    R --> G["Gene regulatory programs<br/>linked across modalities"]
```

Sources: [README.md](README.md#L33), [README.md](README.md#L47)

## Proteomics Layer

The fifth modality applies **mass-spectrometry-based proteomics** to material from the matched tissue, sitting alongside the sequencing assays in the dissociated stream. Its function is to make protein abundance a first-class dimension of the dataset rather than an inferred quantity — a bridge from transcriptome to functional molecule. This layer is consumed directly by downstream benchmark tasks such as inferring protein levels, demonstrating that the stack is designed for cross-modal prediction, not just parallel description. Full benchmark task definitions are covered in [Ovarian Biology Benchmark](7-ovarian-biology-benchmark).

Sources: [README.md](README.md#L33), [README.md](README.md#L67)

## Cross-Modal Registration and Study-Design Controls

Fusion of five modalities is only valid if technical variance is controlled at the design stage. The Genesis study design **balances age, batch, and compartment across runs**, and introduces two control mechanisms into every run: **shared reference controls** (identical material processed alongside donor samples, providing a common technical baseline across batches and sites) and **bridging samples** (samples that appear in multiple runs, allowing run-to-run calibration). These controls, combined with rigorous QC, are the stated precondition for registering all modalities into the common coordinate framework at the donor, sample, and cell level. QC methodology itself is owned by [Harmonization and QC Framework](6-harmonization-and-qc-framework); here it matters only as the gate through which registration occurs.

```mermaid
flowchart LR
    D["Donor samples"] --> B["Balance design<br/>age · batch · compartment"]
    B --> R["Shared reference controls<br/>in every run"]
    B --> BR["Bridging samples<br/>across runs"]
    R --> Q["Rigorous QC"]
    BR --> Q
    Q --> C["Registration into common<br/>coordinate framework<br/>donor · sample · cell"]
```

Sources: [README.md](README.md#L35)

> [!TIP]
> Note the three granularities of the coordinate framework — donor, sample, and cell. Cell-level registration means a spatial transcriptomic cell can be co-located with its paired expression/accessibility profile and protein measurement; donor-level registration means age-balanced batches remain comparable years later. This is the structural guarantee that makes the dataset fusable rather than merely collocated.

## Cross-Modal Linkage Mechanisms

The stack achieves integration through physical design rather than purely computational alignment. Every linkage in the table below exists before data analysis begins.

| Linkage mechanism | Physical basis | What it enables |
|---|---|---|
| Adjacent sections | Spatial assay and destructive assays on serial cryosections of the same tissue | Cell states in dissociated data placed back into follicular context |
| Joint / paired assays | Expression and ATAC from matched cells/nuclei | Expression linked to chromatin accessibility and regulatory programs |
| Matched tissue | Proteomics material drawn from the same donor tissue | Transcript-to-protein correspondence |
| Shared reference controls | Common control material across all runs | Technical baseline for cross-batch comparability |
| Bridging samples | Samples shared between runs | Run-to-run calibration |
| Compartment coverage | Cortical and medullary sampling per donor | Region-resolved integration across both ovarian compartments |

Sources: [README.md](README.md#L31-L35)

## Data Products: From Assays to FAIR Release

The assay stack's output contract is defined at deposit time: open, **FAIR-compliant data access**, **processed objects** for every modality, and **detailed protocols** for how each assay was run. This makes the stack reproducible and directly consumable by both audiences the brief identifies — hypothesis-driven researchers asking which cell states, regulatory programs, or stromal changes track ovarian reserve loss, and teams pretraining multimodal foundation models of the ovary. Every downstream AI-readiness requirement that the stack must satisfy (standardization, annotation, power, outcome linkage) is specified in [AI-Ready Data Criteria](8-ai-ready-data-criteria), and the withheld-donor evaluation set that consumes these same assay outputs is defined in [Ovarian Biology Benchmark](7-ovarian-biology-benchmark).

Sources: [README.md](README.md#L37), [README.md](README.md#L45-L46), [README.md](README.md#L67)

## Where This Page Sits in the Catalog

The assay stack is the middle layer of the Genesis reference dataset trilogy. Upstream, the cohort, biobank, and donor-selection rationale that feed the stack are covered in [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design). Downstream, the QC gates applied to every run and the pooling rules across labs are specified in [Harmonization and QC Framework](6-harmonization-and-qc-framework), and the hidden test set built from withheld donors of this same stack is defined in [Ovarian Biology Benchmark](7-ovarian-biology-benchmark). To see how the stack's outputs roll up into the fund's multi-year milestones, continue to [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates).