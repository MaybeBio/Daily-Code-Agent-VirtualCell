

This page gets you productive with the **AthenaBIO Technical Brief** in about ten minutes. It explains what this repository actually contains, the core thesis of the fund it describes, the vocabulary you need as a first-time reader, and a reading path matched to why you are here — whether you are a researcher, funder, developer, or domain newcomer. No prior background in ovarian biology or bioinformatics is assumed.

Sources: [README.md](/README.md#L1-L6)

## What This Repository Is

This is a **documentation-first repository**: it contains exactly one file, `README.md`, which holds the complete technical brief for the AthenaBIO Ovarian Biology Data project. There is no code to install, build, or run — your "quick start" here is a *reading path*, not a setup procedure. The documentation catalog splits that single brief into 14 themed pages so you can enter at whatever depth suits you.

```
athenabio-technical-brief/
└── README.md   # The complete technical brief (single source of truth)
```

> [!TIP]
> Because the entire brief lives in one `README.md`, every catalog page cites exact line ranges (e.g. `/README.md#L52-L62`) as its evidence trail. Treat those line-number anchors as the canonical citation format — they are what keeps the catalog synchronized with the source document.

Sources: [README.md](/README.md#L1-L2)

## The 3-Minute Orientation

AthenaBIO is a **5-year, $30M philanthropic fund** built on a simple thesis: ovarian research lacks shared foundations — validated biomarkers, standardized clinical endpoints, and a reference dataset — and these behave like public goods: expensive to produce, useful to everyone, and impossible for any single sponsor to monetize alone. The fund's answer is coordination: it has diligenced and selected 15 leading ovarian-biology labs, keeps them on shared protocols and metadata standards, harmonizes their data through a centralized infrastructure (a 501(c)(3), pending), and releases open, AI-ready reference datasets that private markets will not build.

The concept map below shows how the major ideas in this brief connect, from problem to outcome:

```mermaid
graph TD
    P["Field Bottleneck:<br>no validated biomarkers · no reference dataset ·<br>no screening infrastructure · misaligned incentives"]
    A["AthenaBIO Fund:<br>coordination no single lab can supply —<br>regranting · shared standards · pooled resources ·<br>open data release · translation bridge"]
    G["Genesis (first deliverable):<br>multimodal atlas of the aging human ovary<br>from 161 donor ovaries, one standardized pipeline"]
    S["Shared outputs:<br>common metadata standard · AI-ready datasets ·<br>benchmark with 30 of 161 donors withheld"]
    O["Outcome:<br>AI-era disease modeling, biomarker<br>discovery and drug development"]

    P --> A
    A --> G
    G --> S
    S --> O
```

Sources: [README.md](/README.md#L6-L12), [README.md](/README.md#L16-L22), [README.md](/README.md#L26-L39), [README.md](/README.md#L64-L67)

## How the Fund Unfolds Over Time

The brief compresses five years into a roadmap of phases separated by go/no-go gates. The first deliverable is **Genesis**: a uniformly processed, community-shareable multimodal atlas of the aging human ovary, built from an existing biobank of cryopreserved tissue from **161 donor ovaries** and run through a single standardized pipeline to minimize batch effects. By year 2 the target is the largest single ovarian multimodal dataset available plus a first version of a common standard for recording ovarian data. Year-5 deliverables include the released Genesis tissue reference with a hidden test set for AI models, menopause-timing loci mapped to ovarian cell types, tissue-derived blood biomarkers validated in longitudinal cohorts, and a metadata standard adopted by all funded labs.

![Fund roadmap: three phases, go/no-go gates by year](https://github.com/user-attachments/assets/0d2ac28b-6574-45fe-a7bf-7bae5f8a6485)

> [!TIP]
> Note a small discrepancy worth knowing before you quote this figure: the image's alt text says "three go/no-go gates" while the caption in the brief reads "3 phases, 2 gates." For the authoritative phase/gate structure, defer to [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates).

Sources: [README.md](/README.md#L26-L39), [README.md](/README.md#L41-L51)

## Key Terms for New Readers

You only need this small vocabulary to read the rest of the catalog comfortably. Each term is defined in plain language and points to the page where it is treated in depth.

| Term | Plain-language meaning | Deep dive |
|---|---|---|
| **Genesis** | The fund's first deliverable: a multimodal atlas of the aging human ovary built from cryopreserved tissue of 161 donor ovaries | [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design) |
| **Multimodal** | One unified dataset combining several measurement types (expression, chromatin, protein, spatial) from the same tissue | [Multi-Omics Assay Stack](5-multi-omics-assay-stack) |
| **scRNA-seq / snRNA-seq** | Single-cell / single-nucleus RNA sequencing — measures gene activity cell by cell | [Multi-Omics Assay Stack](5-multi-omics-assay-stack) |
| **snATAC-seq / scATAC-seq** | Chromatin accessibility assays that reveal gene regulatory programs | [Multi-Omics Assay Stack](5-multi-omics-assay-stack) |
| **Metadata standard** | A common recording format so data from every lab can be pooled and compared | [Harmonization and QC Framework](6-harmonization-and-qc-framework) |
| **QC** | Quality control — the checks applied before any data is released | [Harmonization and QC Framework](6-harmonization-and-qc-framework) |
| **FAIR-compliant** | Findable, Accessible, Interoperable, Reusable — the open-data principles Genesis deposits follow | [AI-Ready Data Criteria](8-ai-ready-data-criteria) |
| **Benchmark** | A hidden test set: data from 30 of the 161 donors is withheld, and external teams submit models to defined tasks | [Ovarian Biology Benchmark](7-ovarian-biology-benchmark) |
| **Surrogate endpoint** | A measurable stand-in for a clinical outcome that trials can use — currently missing for oocyte quality | [Field Bottleneck Analysis](3-field-bottleneck-analysis) |
| **Go/no-go gate** | A decision checkpoint where the fund commits to the next phase or stops, based on pre-set evidence | [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates) |

Sources: [README.md](/README.md#L26-L39), [README.md](/README.md#L45-L50), [README.md](/README.md#L64-L67), [README.md](/README.md#L16-L22)

## Map: Brief Sections → Catalog Pages

If you came from the raw `README.md`, this table tells you where each section of the source document lives in the expanded catalog. If you are starting from the catalog, it tells you which page covers which part of the brief.

| Brief section (README lines) | Catalog page(s) |
|---|---|
| The bottleneck (#L16-L22) | [Field Bottleneck Analysis](3-field-bottleneck-analysis) |
| Genesis project (#L26-L39) | [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design) |
| Assay pipeline (#L31-L35) | [Multi-Omics Assay Stack](5-multi-omics-assay-stack), [Harmonization and QC Framework](6-harmonization-and-qc-framework) |
| Benchmark (#L67) | [Ovarian Biology Benchmark](7-ovarian-biology-benchmark) |
| AI-ready criteria (#L64-L69) | [AI-Ready Data Criteria](8-ai-ready-data-criteria) |
| Roadmap and gates (#L41-L51) | [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates) |
| Five levers (#L52-L62) | [Five Coordination Levers](10-five-coordination-levers) |
| Roles and governance (#L81-L96) | [Governance and Team Structure](11-governance-and-team-structure) |
| Measuring impact (#L98-L114) | [Impact Measurement Framework](12-impact-measurement-framework) |
| Existing efforts (#L71-L78) | [Existing Efforts Landscape Comparison](13-existing-efforts-landscape-comparison) |
| After year 5 (#L116-L122) | [Long-Term Sustainability Plan](14-long-term-sustainability-plan) |

Sources: [README.md](/README.md#L16-L22), [README.md](/README.md#L26-L39), [README.md](/README.md#L41-L62), [README.md](/README.md#L64-L78), [README.md](/README.md#L81-L114), [README.md](/README.md#L116-L122)

## Choose Your Reading Path

Pick the row that matches your goal. Every path starts from this page and uses the catalog's exact navigation links.

| Your goal | Path (in order) | Time |
|---|---|---|
| **Big picture fast** | [Overview](1-overview) → [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates) | ~10 min |
| **Technical (omics / AI)** | [Field Bottleneck Analysis](3-field-bottleneck-analysis) → [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design) → [Multi-Omics Assay Stack](5-multi-omics-assay-stack) → [Harmonization and QC Framework](6-harmonization-and-qc-framework) → [AI-Ready Data Criteria](8-ai-ready-data-criteria) | ~40 min |
| **Funder or partner** | [Overview](1-overview) → [Five Coordination Levers](10-five-coordination-levers) → [Governance and Team Structure](11-governance-and-team-structure) → [Impact Measurement Framework](12-impact-measurement-framework) → [Existing Efforts Landscape Comparison](13-existing-efforts-landscape-comparison) | ~30 min |
| **Building AI models** | [AI-Ready Data Criteria](8-ai-ready-data-criteria) → [Ovarian Biology Benchmark](7-ovarian-biology-benchmark) | ~15 min |

The technical path, visualized:

```mermaid
graph LR
    QS["Quick Start<br>(this page)"] --> FBA["Field Bottleneck<br>Analysis"]
    FBA --> MOA["Multimodal Ovarian<br>Atlas Design"]
    MOA --> MO["Multi-Omics<br>Assay Stack"]
    MO --> HQC["Harmonization<br>and QC Framework"]
    HQC --> AIC["AI-Ready Data<br>Criteria"]
```

Sources: [README.md](/README.md#L1-L2)

## Get Involved or Go Deeper

AthenaBIO is seeking an **anchor donor and a coalition of co-funders**, with capital milestones tied to development-stage gates. For more information and data room access, contact `hello@athenabio`. If you want the condensed version of the full thesis before committing to a path above, the single best next step is the catalog overview.

**Recommended next page:** [Overview](1-overview)
