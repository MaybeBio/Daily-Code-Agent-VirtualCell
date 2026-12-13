

This page explains how AthenaBIO converts output from ~15 independently operated ovarian-biology labs into a single, coherent, analyzable dataset. Harmonization is not a post-processing step in the Genesis project — it is the organizing constraint applied to the study design before the first sample is collected. The framework spans four layers: physical sampling strategy, cross-run statistical controls, contractual enforcement across the lab network, and QC-gated open release. This page sits between the assay design ([Multi-Omics Assay Stack](5-multi-omics-assay-stack)) and the evaluation layer ([Ovarian Biology Benchmark](7-ovarian-biology-benchmark)) within the Genesis Reference Dataset track.

Sources: [README.md](README.md#L6-L10), [README.md](README.md#L26-L39)

## Why Harmonization Is the Core Engineering Problem

The field-level bottleneck that motivates this framework is stated plainly in the brief: ovarian biology has no validated biomarkers, no standardized clinical endpoints, and no reference dataset; existing data is scarce, poor quality, and collected "lab by lab, on incompatible protocols," with much of it never released. Because no single sponsor can capture the value of reference data, private markets will not build it — which is why the fund's distinct contribution is framed as coordination, harmonization, and open release rather than novel data generation alone.

The design response is a **pre-commitment principle**: each of the five operating levers "comes with a commitment we can be held to before the first sample is collected." For harmonization specifically, this means one shared standard applies to every sample in every lab "from day one," rather than attempting retrospective integration of heterogeneous datasets — the failure mode that has kept existing ovarian data incompatible.

Sources: [README.md](README.md#L16-L22), [README.md](README.md#L54-L61), [README.md](README.md#L69)

## Architecture Overview: The Harmonization Pipeline

The Genesis dataset is built from an existing biobank of cryopreserved tissue from **161 donor ovaries spanning ages 12–19**, restricted to organ donors without known gynecological pathology. That donor-selection filter is the first QC control in the chain: it constrains the input distribution before any processing occurs.

The processing model is deliberately centralized — all tissue passes through **a single standardized pipeline** to minimize batch effects, with cryosections assigned to adjacent-section assays and matched cells/nuclei from the same tissue undergoing joint or paired sequencing and proteomics. Study design then balances runs across three axes, applies shared controls, and gates release behind rigorous QC before registration into a common coordinate framework.

The diagram below shows the full pipeline as a directed flow. The QC gate is the branch point: material and data that fail re-enter run balancing; only QC-passed output proceeds to coordinate registration and release.

```mermaid
flowchart LR
    A["Donor tissue bank<br/>161 ovaries · ages 12–19<br/>no gynecological pathology"] --> B["Single standardized pipeline<br/>cortical + medullary compartments"]
    B --> C["Adjacent-section<br/>assay assignment"]
    B --> D["Matched cell/nucleus<br/>sequencing + proteomics"]
    C --> E["Run design balancing<br/>age · batch · compartment"]
    D --> E
    E --> F["Shared reference controls<br/>+ bridging samples"]
    F --> G{"Rigorous<br/>QC gate"}
    G -- pass --> H["Common coordinate framework<br/>donor → sample → cell"]
    G -- fail --> E
    H --> I["FAIR-compliant release<br/>processed objects + protocols<br/>fixed schedule"]
```

| Stage | Function | Invariant maintained |
|---|---|---|
| Donor selection | Filter input tissue to pathology-free organ donors | Uniform biological baseline |
| Standardized pipeline | Process all samples through one pipeline | Minimal batch effects at the source |
| Assay assignment | Adjacent-section and matched isolation strategies | Cross-modality traceability per tissue |
| Run balancing | Balance age, batch, compartment across runs | Poolability across sites and runs |
| Cross-run controls | Shared reference controls and bridging samples | Comparable measurement baselines |
| QC gate | Rigorous QC before any release step | No unvetted data enters the framework |
| Registration | Map modalities into common coordinate framework | Donor-, sample-, cell-level linkage |
| Release | FAIR-compliant deposit on a fixed schedule | Open access decoupled from publication |

Sources: [README.md](README.md#L26-L37), [README.md](README.md#L29-L31)

## The Three Balancing Axes

The brief specifies three explicit balancing axes in the study design: **age**, **batch**, and **compartment**, balanced "across runs, including shared reference controls and bridging samples with rigorous QC." This is a run-design-level control: it is applied when allocating samples to assay runs, not corrected afterward in analysis.

| Axis | What is balanced | Harmonization role |
|---|---|---|
| Age | Donor age distribution across runs | Preserves the cohort's density across the age range as a biological variable rather than confounding it with run effects |
| Batch | Processing/sequencing batch membership | Keeps technical drift orthogonal to biology so runs remain poolable |
| Compartment | Cortical vs. medullary tissue across runs | Ensures both ovarian compartments are represented comparably in every stratum of the atlas |

The stated purpose of this balancing is explicit: "so that modalities can be registered into a common coordinate framework at the donor, sample, and cell level." Balancing is therefore upstream of, and load-bearing for, the registration layer described below.

Sources: [README.md](README.md#L35)

## Cross-Run Control System: Reference Controls and Bridging Samples

Where balancing controls how samples are allocated, the cross-run control system anchors what the instruments actually measure. The brief names two mechanisms, deployed together with rigorous QC:

| Mechanism | Function in the framework |
|---|---|
| **Shared reference controls** | Common reference material run alongside study samples, giving every run a shared measurement baseline against which site- and run-specific effects can be detected |
| **Bridging samples** | Samples that appear across separate runs, linking them into one integrated structure so that runs processed at different times or sites can be joined |

These mechanisms matter because the framework extends beyond a single lab: projects that "can't reach power alone, can be combined across labs under the shared protocol (harmonization)." Cross-lab pooling is only valid if every contributing run can be tied back to a common reference scale — which is exactly what the reference-control/bridging-sample pair provides.

Sources: [README.md](README.md#L35), [README.md](README.md#L60)

## Cross-Modality Registration: The Common Coordinate Framework

The registration layer resolves the central technical challenge of a multimodal atlas: making spatial, transcriptomic, chromatin, and proteomic measurements — generated from physically adjacent but separately processed material — refer to the same underlying biology.

The brief states the target precisely: modalities "can be registered into a common coordinate framework **at the donor, sample, and cell level**." This yields a three-level identity hierarchy:

| Level | Registration granularity |
|---|---|
| **Donor** | All modalities from one donor resolve to a single donor identity across the atlas |
| **Sample** | Assays on adjacent sections of the same tissue block resolve to the same sample origin |
| **Cell** | Expression, chromatin, and protein measurements resolve to matched cells or nuclei isolated from the same tissue |

> [!TIP]
> The registration capability is engineered into the *physical sampling* itself, not recovered computationally downstream. Cryosections are assigned to adjacent-section assays, and cells/nuclei are isolated from matched tissue — meaning each modality carries a physical chain of custody back to the same donor and tissue block. The common coordinate framework formalizes a correspondence that the sampling strategy guarantees at the source. This is why the pipeline stage precedes the QC gate in the architecture: registration would be impossible to retrofit onto unmatched assays.

Sources: [README.md](README.md#L31-L35)

## Network-Level Harmonization Across the Lab Federation

The framework's scope exceeds Genesis: it is the mechanism by which ~15 funded labs — which "keep their autonomy and stay where they are" — produce mutually combinable data. The operating-levers table defines three harmonization-relevant commitments:

| Lever | Harmonization function | Accountability hook |
|---|---|---|
| **Shared standards** | Sets common collection, annotation, and QC protocols across all labs | One standard applies to every sample, in every lab, from day one |
| **Pooled resources** | Enables labs that cannot reach statistical power alone to combine across labs under the shared protocol | Harmonization is the precondition for pooling |
| **Open data release** | Hosts and releases harmonized datasets under one open license | Release on a fixed schedule after QC; data is not held pending a paper |

The shared-standards lever produces the property the whole framework depends on: "data that can be pooled and compared across sites." A first version of the common standard for recording ovarian data is scheduled within year 2 of the fund.

Sources: [README.md](README.md#L54-L61), [README.md](README.md#L39)

## QC as an Enforceable Contract

QC in this framework is enforced through funding mechanics rather than voluntary compliance. Each funded lab "signs onto the shared data protocol as a condition of funding," and every lab carries annual milestones where "funding continues only when milestones are met." Enforcement therefore occurs continuously across the funding lifecycle, not only at data delivery.

| Enforcement point | Commitment | When it binds |
|---|---|---|
| Protocol signature | Shared data protocol signed as a condition of funding | Before money is released |
| Pre-registration | Every funded project states its question, primary endpoint, and power calculation | Before money is released |
| Annual milestones | Funding continues only when milestones are met | Every year of the award |
| Release gate | Data released after QC on a fixed schedule | At each release cycle |

> [!TIP]
> The release policy deliberately decouples data availability from academic publication: data "is released on a fixed schedule after QC, and is not held until a paper/report comes out." This inverts the customary embargo model — the QC gate, not a manuscript, is the sole precondition for public release. For downstream consumers, it means the harmonized corpus grows on a predictable cadence.

Sources: [README.md](README.md#L58-L61), [README.md](README.md#L94-L95)

## Release Governance: FAIR Objects on a Fixed Schedule

Once data passes the QC gate, the release layer specifies both format and cadence. Genesis data is "deposited with open, FAIR-compliant data access, processed objects, and detailed protocols" — meaning consumers receive processed objects plus the protocol documentation needed to interpret them, not raw deposits without context.

The metadata standard that carries annotation through this layer is itself subject to external mapping: by year 5, the deliverable is a "metadata standard adopted by funded labs and **mapped to SWAN and UK Biobank standards**." This mapping is what makes the Genesis corpus crosswalkable with the two largest existing longitudinal and genetic resources in the field, rather than an isolated silo — a direct answer to the landscape gap where existing efforts (SWAN, UK Biobank/ReproGen) lack tissue-level or harmonized molecular data.

Sources: [README.md](README.md#L37), [README.md](README.md#L50), [README.md](README.md#L71-L78)

## How the Framework Is Measured

Harmonization and QC outcomes are tracked as pre-registered, publicly reported metrics — and the brief is explicit that inputs like dollars spent and samples collected "are inputs, not results, and we will not count them as success."

| Metric | Tracked under | Timeframe |
|---|---|---|
| Share of funded projects meeting their pre-registered power target | Delivery | Year 5 |
| Time from collection to public release | Delivery / data quality | Year 5, ongoing |
| Share QC (pass rate) | Data quality and coverage | Ongoing |
| Labs and datasets using the Genesis metadata standard | Standards adoption | Year 5, ongoing |
| External teams submitting to the benchmark | Standards adoption | Year 5, ongoing |
| Cross-lab pooled analyses by unfunded groups | Uptake | Years 6–8 |

These numbers are published annually against targets set in advance — including projects that missed prior targets — making QC performance itself an auditable, open record rather than an internal claim.

Sources: [README.md](README.md#L102-L110), [README.md](README.md#L106)

## Position in the Genesis Data Lifecycle

The diagram below places this framework in context. The [Multi-Omics Assay Stack](5-multi-omics-assay-stack) produces raw multimodal data; this framework registers and gates it; the output feeds both the [AI-Ready Data Criteria](8-ai-ready-data-criteria) and the hidden evaluation set in the [Ovarian Biology Benchmark](7-ovarian-biology-benchmark). Two external constructs constrain the framework: the shared protocol contract binding the lab network, and the metadata standard crosswalked to SWAN and UK Biobank.

```mermaid
flowchart TD
    S["Multi-Omics Assay Stack<br/>raw modality data"] --> H["Harmonization & QC Framework<br/>this page"]
    N["15 funded labs<br/>shared protocol as funding condition"] -. enforces .-> H
    M["Metadata standard<br/>mapped to SWAN / UK Biobank"] -. defines schema .-> H
    H --> R["Genesis Reference Dataset<br/>registered, QC-passed objects"]
    R --> A["AI-Ready Data Criteria<br/>standardized · annotated · powered"]
    R --> B["Ovarian Biology Benchmark<br/>30 of 161 donors withheld<br/>as hidden test set"]
```

One structural decision belongs to this framework's governance: **30 of the 161 Genesis donors are withheld** from the released corpus to form the benchmark's hidden test set. QC-gated release and benchmark isolation are therefore two faces of the same release policy — everything that passes QC flows out on schedule, except the reserved evaluation partition, which external teams can only access by submitting models for scoring.

Sources: [README.md](README.md#L45-L50), [README.md](README.md#L65-L67)

## Reading Progression

This page completes the framework layer of the Genesis Reference Dataset. Continue with:

- **Previous**: [Multi-Omics Assay Stack](5-multi-omics-assay-stack) — how the raw modalities feeding this framework are generated
- **Next**: [Ovarian Biology Benchmark](7-ovarian-biology-benchmark) — how the withheld 30-donor partition is used to score external models
- **Then**: [AI-Ready Data Criteria](8-ai-ready-data-criteria) — the six-criteria standard this framework's outputs must satisfy
- **Broader context**: [Field Bottleneck Analysis](3-field-bottleneck-analysis) for the problem framing, and [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates) for delivery timelines
