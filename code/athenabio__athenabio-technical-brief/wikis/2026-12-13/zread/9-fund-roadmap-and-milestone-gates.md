

This page documents the roadmap architecture of the AthenaBIO Ovarian Biology Data fund: how a 5-year, $30M philanthropic deployment is organized into phases separated by go/no-go gates, what evidence each gate demands, and which deliverables define the terminal Year-5 commitment. Unlike the surrounding pages — which describe *what* the fund builds (datasets, standards, benchmarks) — this page describes *when* capital converts to evidence, and how that conversion is made checkable by outsiders. For the scientific substance behind each milestone, follow the cross-references into the Genesis Reference Dataset section.

Sources: [README.md](/README.md#L4-L12)

## The Capital-Gate Contract

The fund is structurally defined by four parameters: **$30M in philanthropic capital**, a **5-year horizon**, a raise built on an **anchor donor plus a coalition of co-funders**, and a discipline the README states explicitly: *"Capital milestone against development stage gates below."* This inverts the conventional grant dynamic. Rather than releasing funds against proposals and hoping for outcomes, the fund releases capital tranches against pre-defined evidence of development stage — each tranche of capital is contractually paired with a stage gate the fund must pass.

| Parameter | Commitment | Role in the gate system |
|---|---|---|
| Capital | $30M philanthropic fund | Sizing of the total deployment envelope |
| Horizon | 5 years | Bounds the gate schedule and terminal deliverables |
| Raise structure | Anchor donor + coalition of co-funders | Distributes gate risk across the funding coalition |
| Operator | AthenaBIO, 501(c)(3) (pending) | Centralized infrastructure running diligence, coordination, harmonization, and open-data generation |
| Gate discipline | Capital milestones tied to development stage gates | Converts spending into staged, verifiable progress |

Sources: [README.md](/README.md#L6-L12)

The mechanism is easiest to read as a flow: the funding coalition capitalizes the fund, the fund advances through three phases, and **gates sit between the phases** — which is why the roadmap carries *two* gates for *three* phases. Capital does not flow past a gate until the evidence at that gate exists.

```mermaid
flowchart LR
    A["Anchor donor<br/>+ co-funder coalition"] --> B["$30M fund<br/>5-year horizon"]
    B --> C["Capital milestone<br/>vs. development stage gate"]
    C --> P1["Phase 1<br/>Genesis — foundation<br/>multimodal ovarian dataset"]
    P1 --> G1{"Gate 1 · go/no-go"}
    G1 -->|go| P2["Phase 2"]
    P2 --> G2{"Gate 2 · go/no-go"}
    G2 -->|go| P3["Phase 3"]
    P3 --> Y5["Year-5 deliverables<br/>5 externally verifiable outcomes"]
```

In the diagram above, only Phase 1 and the terminal outcomes are spelled out in the source text; the intermediate phases are encoded in the roadmap graphic itself (embedded in the next section) rather than in prose.

Sources: [README.md](/README.md#L6-L12), [README.md](/README.md#L41-L43)

> [!TIP]
> The phase-gate structure is documented in two places with complementary semantics: the rendered caption fixes the count at **"Fund roadmap · 3 phases, 2 gates"** (line 43), while the graphic's alt text — *"Three phases, three go/no-go gates by year"* — emphasizes the gate *semantics*: each gate is a go/no-go decision anchored to a calendar year. Read together, the gates are year-anchored checkpoints positioned between capital tranches.

## Roadmap at a Glance: 3 Phases, 2 Gates

The repository embeds the canonical roadmap graphic — the single authoritative artifact for the phase sequence — directly inside the "Goal and milestones" section, positioned immediately after the Genesis description and its staged commitments:

![Fund roadmap · 3 phases, 2 gates](https://github.com/user-attachments/assets/0d2ac28b-6574-45fe-a7bf-7bae5f8a6485)

Two structural observations follow from how the graphic is placed. First, it sits **inside** the milestones narrative, not as decoration: the prose commitments that precede it (Genesis scope, Year-2 evidence) feed directly into the phase structure it depicts. Second, its gate-count framing (2 gates between 3 phases) means the go/no-go decisions are *sequencing mechanisms* — they decide whether the fund advances from one capital deployment phase to the next — rather than terminal pass/fail judgments on the whole program.

Sources: [README.md](/README.md#L24-L43)

## Phase 1 — Genesis as the Founding Milestone

The roadmap deliberately front-loads a **falsifiable founding milestone**: Genesis, the first project, would build a uniformly processed, community-shareable multimodal atlas of the aging human ovary, drawing on an existing biobank of cryopreserved tissue from **161 donor ovaries** — tissue the README flags as *"extremely valuable"* precisely because it comes from organ donors without known gynecological pathology. Genesis is sized to be achievable early, which is what makes it usable as a gate: it is the smallest complete test of the fund's core thesis that a coordinated, standardized dataset can exist at all.

Sources: [README.md](/README.md#L24-L29)

The README states the gate logic for Phase 1 explicitly: the first Genesis deliverable exists *"to test the feasibility of the larger vision and to build iteratively."* The evidence demanded by **Year 2** is precisely specified — the **largest single ovarian multimodal dataset available** and a **first version of a common standard for recording ovarian data**. Note that both artifacts are externally checkable: dataset scale can be independently compared against the field, and a standard is either published and adopted or it is not.

> [!TIP]
> Gate 1 is an *epistemic* gate, not merely a schedule checkpoint. By committing to "test the feasibility of the larger vision" *and* "build iteratively," the fund binds itself to revising the plan based on Genesis evidence — the gate output isn't just go/no-go, it's a required learning input into Phase 2's design.

The scientific machinery behind these two Year-2 artifacts is documented elsewhere in this brief — the atlas design in [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design), the assay pipeline in [Multi-Omics Assay Stack](5-multi-omics-assay-stack), and the protocol/QC substrate that the v1 standard governs in [Harmonization and QC Framework](6-harmonization-and-qc-framework).

Sources: [README.md](/README.md#L39), [README.md](/README.md#L37-L39)

## Milestone Timeline: Year 2 Evidence → Year 5 Outcomes

The verifiable roadmap text concentrates its commitments at two anchor points — **Year 2** (gate evidence) and **Year 5** (terminal deliverables). Mapping them on one axis makes the fund's intended trajectory readable as a dependency chain: the Year-2 dataset and standard are the substrate from which every Year-5 deliverable is derived.

```mermaid
flowchart LR
    subgraph Y2["By Year 2 · Gate evidence"]
        D1["Largest single ovarian<br/>multimodal dataset available"]
        D2["v1 common standard for<br/>recording ovarian data"]
    end
    subgraph Y5["By Year 5 · Terminal deliverables"]
        D3["Genesis tissue reference released<br/>hidden test set in external use"]
        D4["Menopause-timing loci mapped to<br/>cell types and regulatory regions"]
        D5["Blood biomarkers validated in<br/>longitudinal cohorts, e.g., SWAN"]
        D6["Preclinical models scored against<br/>human ovarian aging, outcome by outcome"]
        D7["Metadata standard adopted by funded labs<br/>mapped to SWAN and UK Biobank"]
    end
    Y2 -->|"Gates 1–2 passed,<br/>capital deployed"| Y5
```

Sources: [README.md](/README.md#L39), [README.md](/README.md#L45-L50)

## Terminal Commitments — The Year-5 Deliverables

The roadmap terminates in five deliverables, each written as an observable state of the world rather than an activity. This phrasing is the gate discipline carried to the end of the fund: *"released… in use by outside groups"*, *"mapped to…"*, *"validated in…"*, *"scored against…"*, *"adopted… and mapped to…"* — every verb demands an external referent that a third party could verify.

| # | Year-5 deliverable | What it establishes | Deep dive |
|---|---|---|---|
| 1 | Genesis tissue reference released, with a hidden test set (ovarian biology benchmark) in use by outside groups | The dataset is not merely published — it is *consumed* by external teams via a withheld evaluation set | [Ovarian Biology Benchmark](7-ovarian-biology-benchmark) |
| 2 | Menopause-timing loci mapped to the ovarian cell types and regulatory regions where they act | Genetic signals from population cohorts acquire tissue-level mechanistic context | — |
| 3 | Tissue-derived blood biomarkers validated in longitudinal cohorts (e.g., SWAN), with a qualification plan in progress | First clinically legible, longitudinally validated measures of ovarian aging | — |
| 4 | Preclinical models scored against human ovarian aging, outcome by outcome | A predictive-validity benchmark for disease modeling built on the human reference | — |
| 5 | Metadata standard adopted by funded labs and mapped to SWAN and UK Biobank standards | Interoperability between the fund's data and the field's largest existing cohorts | [Harmonization and QC Framework](6-harmonization-and-qc-framework) |

Sources: [README.md](/README.md#L45-L50)

Deliverables 1 and 5 close the loop opened at Year 2: the dataset that proved feasibility at Gate 1 matures into a released reference with a hidden test set (the benchmark design is specified in [Ovarian Biology Benchmark](7-ovarian-biology-benchmark)), and the v1 data-recording standard matures into an adopted standard *bridged* to external cohorts — meaning the fund's internal protocol regime becomes externally interoperable rather than a private convention.

Sources: [README.md](/README.md#L46-L50)

## How the Gates Hold the Fund Accountable

Three properties make this roadmap enforceable rather than aspirational. **Evidence-before-capital**: each gate is paired with a capital milestone (line 12), so advancing the roadmap is the funding event. **Externally verifiable gate evidence**: the Year-2 commitments (dataset scale, published standard) and the Year-5 deliverables are all phrased so an outside observer — including the co-funder coalition — can check them without access to internal metrics. **Iterative revision as an obligation**: the fund commits to building iteratively on Genesis results (line 39), which means gate outcomes are contractually expected to change downstream plans, not just rubber-stamp them.

Sources: [README.md](/README.md#L12), [README.md](/README.md#L39), [README.md](/README.md#L45-L50)

For the accountability apparatus that operates *between* gates — lab-level annual milestones, portfolio reporting to donors, and the coordination levers that generate the gate evidence — continue to [Five Coordination Levers](10-five-coordination-levers) and [Governance and Team Structure](11-governance-and-team-structure). For what happens to these assets after the roadmap terminates, see [Long-Term Sustainability Plan](14-long-term-sustainability-plan).

Sources: [README.md](/README.md#L94-L96)

## Suggested Reading Progression

This page sits at the hinge of the Deep Dive section: it consumes the *Genesis Reference Dataset* pages as gate evidence and hands off to the *Operating Model* pages as the delivery machinery. A coherent reading path:

1. [Overview](1-overview) — the fund thesis and why the field needs public-goods infrastructure
2. [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design) → [Multi-Omics Assay Stack](5-multi-omics-assay-stack) → [Harmonization and QC Framework](6-harmonization-and-qc-framework) → [Ovarian Biology Benchmark](7-ovarian-biology-benchmark) — the technical substance behind the Year-2 and Year-5 gate evidence
3. [AI-Ready Data Criteria](8-ai-ready-data-criteria) — the six criteria every gate-passing dataset must meet
4. **Fund Roadmap and Milestone Gates** (this page) — how capital converts to evidence
5. [Five Coordination Levers](10-five-coordination-levers) → [Governance and Team Structure](11-governance-and-team-structure) → [Impact Measurement Framework](12-impact-measurement-framework) — the operating model that produces the gate evidence
