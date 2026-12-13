
This page introduces the AthenaBIO Ovarian Biology Data project — what it is, why it exists, how its parts fit together, and where to go next. It condenses the full technical brief into a single orientation for newcomers. Every claim here traces back to the repository's single source file, `README.md`, which contains the complete brief; the deeper catalog pages expand each block in detail.

## What AthenaBIO Is
AthenaBIO is a **5-year, $30M philanthropic fund** dedicated to ovarian biology data infrastructure. Its purpose is to produce the open reference data, shared standards, and validated measures that ovarian research currently lacks — the foundations needed to enable disease modeling and drug development in the AI era ([README.md](/README.md#L1-L14)). Structurally, AthenaBIO is a pending 501(c)(3) that operates as **centralized infrastructure**: it runs lab diligence, coordinates a funded network, harmonizes data, and generates open science datasets focused on ovarian biology ([README.md](/README.md#L10)).

The operating model is distinctive: AthenaBIO has already conducted a private call for submissions and due diligence on **15 leading ovarian-biology labs** across the US and worldwide. It will hold these labs to shared protocols and metadata standards and run common reference samples so results can be compared across sites ([README.md](/README.md#L8)). The fund is currently seeking an anchor donor plus a coalition of co-funders, with capital milestones tied to development stage gates ([README.md](/README.md#L12)).

**Why this team:** the AthenaDAO alumni behind AthenaBIO previously deployed more than $1.5M into women's health R&D, diligencing 450 projects across 4 cohorts and negotiating 4 IP deals and 1 academic spin-out ([README.md](/README.md#L14)).

## The Problem This Fund Exists to Solve
The brief states the core diagnosis plainly: ovarian biology has **no validated biomarkers, no standardized clinical endpoints, and no reference dataset** — and private markets will not build these, because no single sponsor can capture their value ([README.md](/README.md#L16-L17)). The bottleneck decomposes into four concrete gaps:

| Gap | Consequence |
|---|---|
| No surrogate endpoints | No accepted measure of oocyte quality for ovarian aging; trials are slow, costly, hard to justify |
| Low-quality, scarce data | Existing menopause-transition data is hard to access and of very poor quality |
| No screening infrastructure | Funded programs (e.g., OVARIA) must build their own in vitro screening systems from scratch |
| Misaligned incentives | Academic labs are not incentivized by current funding structures to build for open science |

The economic logic that resolves this is the **public goods argument**: validated biomarkers and shared reference data are expensive to make, useful to everyone, and impossible to monetize alone — which is exactly the profile philanthropy is built to fund ([README.md](/README.md#L22)). A full analysis belongs in [Field Bottleneck Analysis](3-field-bottleneck-analysis).

> [!TIP]
> The public-goods framing is the load-bearing argument of the entire brief: it explains why a funder, not a company or a single lab, is the right owner of this infrastructure.

## How the System Works: Architecture at a Glance
The brief describes a system with three cooperating layers: a **funder/coordination layer** (AthenaBIO itself, operating five levers), a **data production layer** (the funded labs and the Genesis biobank), and an **open output layer** (FAIR datasets, a benchmark, and standards consumed by the field). Before reading the diagram, note the flow: money and standards flow *into* labs; harmonized omics data flows *out* to open release; external users then close the loop through benchmark submissions and adoption metrics.

```mermaid
flowchart TB
    subgraph FUND["AthenaBIO — coordination layer (5-year, $30M fund)"]
        DD["Due diligence<br/>pipeline"]
        LEVERS["Five levers: regranting · shared standards ·<br/>pooled resources · open data release · translation bridge"]
    end

    subgraph LABS["~15 funded ovarian-biology labs"]
        L["Lab network<br/>(autonomy retained, standards shared)"]
    end

    subgraph GENESIS["Genesis — flagship reference dataset"]
        BIO["161 donor ovaries<br/>cryopreserved tissue biobank"]
        OMICS["Multi-omics assays:<br/>spatial transcriptomics, sc/snRNA-seq,<br/>sn/scATAC-seq, proteomics"]
        CCF["Common coordinate framework<br/>(donor / sample / cell level)"]
    end

    subgraph OPEN["Open outputs"]
        DATA["FAIR-compliant,<br/>AI-ready datasets"]
        BENCH["Ovarian Biology Benchmark<br/>(30 of 161 donors withheld)"]
        STD["Genesis metadata standard"]
    end

    FIELD["External researchers, AI teams,<br/>trial sponsors, companies"]

    DD -->|"selects"| L
    LEVERS -->|"coordinates"| L
    L -->|"samples & data"| BIO
    BIO --> OMICS --> CCF
    CCF --> DATA
    CCF --> BENCH
    L --> STD
    STD -.->|"applies from day one"| L
    DATA --> FIELD
    BENCH -->|"model submissions"| FIELD
```

The coordination layer is concretized as **five functioning levers**, each carrying a public commitment made before any sample is collected ([README.md](/README.md#L52-L54)):

| Lever | What it produces | Built-in accountability |
|---|---|---|
| Regranting | Omics data, biological samples, moonshot projects (~15 labs, 1–4 years) | Question, primary endpoint, power calculation stated before funding |
| Shared standards | Poolable, comparable data across sites | One standard applies to every sample, in every lab, from day one |
| Pooled resources | Lower cost, faster timelines (shared CROs, biobanks, Genesis) | Underpowered projects combine across labs via harmonization |
| Open data release | AI-ready reference data for any researcher | Fixed release schedule after QC — never held for papers |
| Translation bridge | Spinouts and licenses drawing private capital | Data/tools stay open; only discrete inventions are licensed |

Condensed from [README.md](/README.md#L56-L62); the full operational analysis lives in [Five Coordination Levers](10-five-coordination-levers).

## Genesis: The Flagship First Deliverable
The fund's first project, **Genesis**, will build a uniformly processed, community-shareable **multimodal atlas of the aging human ovary**, drawing on an existing biobank of cryopreserved tissue from **161 donor ovaries** ([README.md](/README.md#L26-L27)). Tissue from post-mortem organ donors without gynecological pathology is highlighted as extremely valuable ([README.md](/README.md#L29)).

Technically, samples from both cortical and medullary compartments pass through a **single standardized pipeline** to minimize batch effects: adjacent cryosections feed high-resolution single-cell spatial transcriptomics, while matched cells/nuclei undergo paired single-cell (scRNA-seq), single-nucleus (snRNA-seq), and chromatin (sn/scATAC-seq) assays plus mass-spectrometry proteomics — linking gene expression to chromatin accessibility and gene regulatory programs ([README.md](/README.md#L31-L33)). Study design balances age, batch, and compartment across runs, with shared reference controls and bridging samples under rigorous QC so all modalities register into a common coordinate framework at donor, sample, and cell level ([README.md](/README.md#L35)).

The output is deposited as **open, FAIR-compliant data** with processed objects and detailed protocols, serving both hypothesis-driven biology (e.g., which cell states track ovarian reserve loss) and pretraining of multimodal foundation models ([README.md](/README.md#L37)). The full design is documented in [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design), [Multi-Omics Assay Stack](5-multi-omics-assay-stack), and [Harmonization and QC Framework](6-harmonization-and-qc-framework).

> [!TIP]
> For AI builders: Genesis deliberately withholds data from 30 of the 161 donors to form a hidden test set — the Ovarian Biology Benchmark — where external teams can submit models for tasks like predicting spatial gene expression from tissue images or estimating ovarian reserve ([README.md](/README.md#L67)). Details in [Ovarian Biology Benchmark](7-ovarian-biology-benchmark).

## Roadmap at a Glance
The fund is organized into **3 phases with 2 go/no-go gates by year**, as visualized in the brief's roadmap diagram ([README.md](/README.md#L41-L43)):

![Three phases, three go/no-go gates by year](https://github.com/user-attachments/assets/0d2ac28b-6574-45fe-a7bf-7bae5f8a6485)

The intended trajectory is iterative: by **year 2**, the largest single ovarian multimodal dataset available plus a first version of a common ovarian data standard ([README.md](/README.md#L39)). By **year 5**, the fund commits to five concrete deliverables ([README.md](/README.md#L45-L50)):

| Deliverable | Description |
|---|---|
| Genesis tissue reference | Released with a hidden test set (ovarian biology benchmark) in use by outside groups |
| Menopause-timing loci | Mapped to the ovarian cell types and regulatory regions where they act |
| Blood biomarkers | Tissue-derived, validated in longitudinal cohorts (e.g., SWAN), qualification plan in progress |
| Preclinical model scoring | Models scored against human ovarian aging, outcome by outcome, for predictive validity |
| Metadata standard adoption | Adopted by funded labs and mapped to SWAN and UK Biobank standards |

Phase and gate details are expanded in [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates).

## What "AI-Ready" Means
The brief defines AI-readiness as **six criteria** applied to every dataset: standardized (generated under shared protocols), fully annotated (complete metadata per sample), adequately powered (sample size set or pooled across labs), longitudinal where possible, and linked to clinical outcomes such as fertility and menopause ([README.md](/README.md#L64-L65)). These criteria are the acceptance bar for everything the fund releases; they are unpacked in [AI-Ready Data Criteria](8-ai-ready-data-criteria).

## How This Repository Is Organized
The repository itself is deliberately minimal — a single brief document:

```
athenabio-technical-brief/
└── README.md        # the complete technical brief (126 lines, single source of truth)
```

Each section of `README.md` maps to one page in this documentation suite, so you can always trace any statement in the catalog back to its source lines:

| README section | Lines | Catalog page(s) |
|---|---|---|
| Intro & credentials | 4–14 | Overview (this page), [Quick Start](2-quick-start) |
| The bottleneck | 16–22 | [Field Bottleneck Analysis](3-field-bottleneck-analysis) |
| Genesis dataset | 26–39 | [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design), [Multi-Omics Assay Stack](5-multi-omics-assay-stack), [Harmonization and QC Framework](6-harmonization-and-qc-framework), [Ovarian Biology Benchmark](7-ovarian-biology-benchmark) |
| Roadmap image & deliverables | 41–50 | [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates) |
| Five levers table | 52–62 | [Five Coordination Levers](10-five-coordination-levers) |
| AI-ready criteria & benchmark | 64–67 | [AI-Ready Data Criteria](8-ai-ready-data-criteria) |
| Landscape comparison | 71–80 | [Existing Efforts Landscape Comparison](13-existing-efforts-landscape-comparison) |
| Roles & governance | 81–96 | [Governance and Team Structure](11-governance-and-team-structure) |
| Impact measurement | 98–114 | [Impact Measurement Framework](12-impact-measurement-framework) |
| After year 5 | 116–122 | [Long-Term Sustainability Plan](14-long-term-sustainability-plan) |

## Your Reading Path
For a beginner, the catalog is sequenced to move from context → data architecture → operating model. The recommended progression:

1. **[Quick Start](2-quick-start)** — orient on the fund's key facts and vocabulary before diving deeper.
2. **[Field Bottleneck Analysis](3-field-bottleneck-analysis)** — understand *why* the field is stuck and why philanthropy fits.
3. **Genesis deep dive** — the data core, in design order: [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design) → [Multi-Omics Assay Stack](5-multi-omics-assay-stack) → [Harmonization and QC Framework](6-harmonization-and-qc-framework) → [Ovarian Biology Benchmark](7-ovarian-biology-benchmark).
4. **[AI-Ready Data Criteria](8-ai-ready-data-criteria)** — the quality bar the data must clear.
5. **[Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates)** — how progress is gated over 5 years.
6. **Operating model** — [Five Coordination Levers](10-five-coordination-levers) → [Governance and Team Structure](11-governance-and-team-structure) → [Impact Measurement Framework](12-impact-measurement-framework).
7. **Context and future** — [Existing Efforts Landscape Comparison](13-existing-efforts-landscape-comparison) and [Long-Term Sustainability Plan](14-long-term-sustainability-plan).

Two closing observations from the brief round out the picture. First, on positioning: without this fund, ovarian data will keep being collected lab-by-lab on incompatible protocols and much of it will never be released — the fund's distinct contribution is coordination, validated biomarkers and endpoints, and open release ([README.md](/README.md#L69)). Second, on accountability: success is defined as *other people using what is produced* — tracked across Delivery (year 5), Uptake (years 6–8), and Adoption (years 9+) stages, with dollars spent and papers published explicitly **not** counted as success ([README.md](/README.md#L98-L106)). For inquiries and data room access, the brief lists `hello@athenabio` ([README.md](/README.md#L124-L125)).