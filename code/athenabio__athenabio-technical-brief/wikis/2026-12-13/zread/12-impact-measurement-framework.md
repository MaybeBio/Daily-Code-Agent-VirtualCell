

This page documents how AthenaBIO defines, tracks, and publicly reports success for the Ovarian Biology Data fund. The framework treats impact measurement like an observability system: outputs are instrumented at three lifecycle stages (Delivery → Uptake → Adoption), metrics are pre-registered before money moves, and inputs are explicitly excluded from the success channel. It is the accountability layer that sits on top of the coordination mechanisms described in [Five Coordination Levers](10-five-coordination-levers) and [Governance and Team Structure](11-governance-and-team-structure).

Sources: [README.md](README.md#L98-L99), [README.md](README.md#L106)

## Why Uptake, Not Output: The Measurement Thesis

The framework rests on a single falsifiable success criterion: **AthenaBIO succeeds if other people use what it produces** — researchers download and reuse the data, trials adopt the endpoints, and companies build on the biomarkers. The brief states this bluntly: *producing data is not enough*. This thesis exists because the fund's core deliverables (validated biomarkers, shared reference data) are public goods — expensive to make, useful to everyone, impossible to monetize alone — so their value is only realized when the field consumes them, not when they exist.

Sources: [README.md](README.md#L98-L99), [README.md](README.md#L22)

Because biological and regulatory uptake lag production by years, the framework is deliberately **stage-gated by time horizon** rather than a single point-in-time audit. Uptake signals take time to appear, and early signs are weighted accordingly across a three-stage model that extends well beyond the fund's five-year operating window.

Sources: [README.md](README.md#L99), [README.md](README.md#L103-L104)

## The Three-Stage Impact Model

The core architecture is a three-stage cascade, each stage with its own timeframe, definition of success, and instrumentation:

```mermaid
flowchart LR
    subgraph D["Stage 1 · Delivery · Year 5"]
        direction TB
        D1["Pre-registered power targets met"]
        D2["Samples shared across labs"]
        D3["Collection → public release latency"]
    end
    subgraph U["Stage 2 · Uptake · Years 6–8"]
        direction TB
        U1["External downloads & access requests"]
        U2["Publications by unfunded groups"]
        U3["Models trained on released data"]
        U4["Cross-lab pooled analyses"]
    end
    subgraph A["Stage 3 · Adoption · Years 9+"]
        direction TB
        A1["Biomarkers entering formal qualification"]
        A2["Trial / registry endpoint adoption"]
        A3["Licenses"]
        A4["Follow-on capital"]
    end
    D -->|"data + standards reach the public"| U
    U -->|"field builds on the resource"| A
```

| Stage | Timeframe | What it means | How we measure it |
|---|---|---|---|
| **Delivery** | Year 5 | Standards work and the data is reaching the public | Share of funded projects meeting their pre-registered power target; share of samples shared; time from collection to public release |
| **Uptake** | Years 6–8 | Data is useful beyond the people who generated it | Downloads and access requests from outside; publications and preprints using data by groups the fund did not support; models trained; cross-lab pooled analyses |
| **Adoption** | Years 9+ | Field and industry are building on what we made | Candidate biomarkers entering formal qualification; reports on trials or registries adopting them; licenses; follow-on capital |

Sources: [README.md](README.md#L100-L104)

The Delivery stage is anchored to the fund's operating roadmap — its Year-5 deliverables (released Genesis reference with a hidden AI benchmark, mapped menopause-timing loci, longitudinally validated blood biomarkers, and the adopted metadata standard) define exactly what "delivered" means at the gate. The Uptake and Adoption stages then operate as **lagging indicators**: they measure whether the delivered public goods are actually consumed by actors with no relationship to the fund. For context on how these deliverables gate capital deployment, see [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates).

Sources: [README.md](README.md#L45-L50), [README.md](README.md#L103-L104)

```mermaid
timeline
    title Impact measurement horizon relative to the fund's 5-year window
    Year 5 : Delivery stage active : Release + power-target metrics
    Years 6-8 : Uptake stage active : External reuse metrics
    Years 9+ : Adoption stage active : Qualification + capital metrics
```

> [!TIP]
> Delivery metrics are verifiable *before* interpretation is possible because every funded project must state its question, primary endpoint, and power calculation **before money is released**. Pre-registration turns "did we hit the target?" into a binary check against a fixed reference — the measurement equivalent of writing the test before the implementation.

Sources: [README.md](README.md#L58), [README.md](README.md#L102)

## Reporting Cadence and Pre-Set Target Discipline

The framework commits to an annual public reporting loop with two properties that make it audit-resistant:

1. **Targets are set in advance** — metrics are published every year *against targets fixed before results exist*, eliminating the ability to retroactively define success.
2. **Misses are included** — reporting explicitly covers *projects that missed their prior target selection*, so negative results enter the public record alongside wins.

| Property | Commitment | Anti-gaming effect |
|---|---|---|
| Fixed targets | Numbers published annually against targets set in advance | Prevents moving the goalposts after results arrive |
| Full disclosure | Missed prior targets included in reports | Removes survivorship bias from the portfolio narrative |
| External comparability | Same three-stage metrics every year | Enables longitudinal tracking by donors and the field |

Sources: [README.md](README.md#L106)

> [!TIP]
> For developers, the closest analogue is SLO reporting: targets are declared up front, error budgets are published even when breached, and the dashboard is public. The framework applies the same discipline to philanthropic capital deployment — every metric has a pre-committed threshold and a fixed publication schedule.

Sources: [README.md](README.md#L106)

## The Six-Domain Metric Catalog

Beneath the three-stage model, the framework specifies six measurement domains — the concrete metric families that feed the annual reports:

| # | Domain | What is tracked | Dominant stage |
|---|---|---|---|
| 1 | **Data quality and coverage** | Datasets released; life stages and clinical outcomes covered; share passing QC; time from collection to public release | Delivery |
| 2 | **Standards adoption** | Labs and datasets using the Genesis metadata standard; external teams submitting to the benchmark | Delivery → Uptake |
| 3 | **Biomarker qualification** | Candidates at each regulatory stage; count of qualified biomarkers | Adoption |
| 4 | **Endpoints** | Endpoints adopted by trial sponsors or proposed to regulators | Adoption |
| 5 | **External use** | Reuse by unfunded groups: data downloads, citations, models trained, access requests | Uptake |
| 6 | **Downstream capital** | Spinouts, licenses, and private capital raised on fund-generated IP | Adoption |

Sources: [README.md](README.md#L108-L114)

```mermaid
flowchart TD
    M["Annual public impact report"] --> Q1["1 · Data quality & coverage"]
    M --> Q2["2 · Standards adoption"]
    M --> Q3["3 · Biomarker qualification"]
    M --> Q4["4 · Endpoints"]
    M --> Q5["5 · External use"]
    M --> Q6["6 · Downstream capital"]
    Q1 & Q2 --> D["Delivery metrics · Year 5"]
    Q2 & Q5 --> U["Uptake metrics · Years 6–8"]
    Q3 & Q4 & Q6 --> A["Adoption metrics · Years 9+"]
```

Note that Domain 2 (standards adoption) deliberately bridges stages: internal adoption by funded labs is a Delivery signal, while *external* teams submitting to the ovarian biology benchmark is an Uptake signal — the domain is instrumented to detect both.

Sources: [README.md](README.md#L110), [README.md](README.md#L67)

## The Input-Exclusion Rule

The framework draws a hard line between inputs and results. **Dollars spent, samples collected, and papers published by funded labs are inputs, not results, and will not be counted as success.** This rule prevents the most common measurement failure in science funding — equating activity with impact — by keeping the success channel reserved exclusively for downstream consumption signals.

| Input (explicitly not success) | Result (counts toward success) |
|---|---|
| Dollars spent | Datasets released on schedule and passing QC |
| Samples collected | Reuse by groups the fund did not support |
| Papers published by funded labs | Biomarkers entering formal qualification; endpoints adopted by sponsors |

Sources: [README.md](README.md#L106)

This rule also disciplines internal reporting honesty: where full external-use attribution is not yet possible, the fund commits to reporting what it can, when it can — partial visibility is disclosed rather than papered over with input counts.

Sources: [README.md](README.md#L106)

## How the Framework Wires Into Fund Operations

The measurement framework is not a bolt-on report; it is wired into the fund's operating loop at three points:

- **At funding time** — every lever commitment (e.g., pre-registered endpoints under the Regranting lever, fixed-schedule open data release under the Open Data lever) generates the raw metrics that the Delivery stage later audits. See [Five Coordination Levers](10-five-coordination-levers).
- **During operation** — every funded lab carries annual milestones, and funding continues only when milestones are met; donors additionally receive a portfolio report each quarter. See [Governance and Team Structure](11-governance-and-team-structure).
- **At the gate** — Year-5 deliverables define the Delivery-stage acceptance criteria that coincide with the fund's capital go/no-go gates, and post-Year-5 continuity plans (repository transfer, standards handoff to a consortium) extend measurement into the Uptake and Adoption horizons. See [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates) and [Long-Term Sustainability Plan](14-long-term-sustainability-plan).

Sources: [README.md](README.md#L54-L62), [README.md](README.md#L94-L96), [README.md](README.md#L45-L50), [README.md](README.md#L116-L122)

```mermaid
flowchart LR
    L["Levers<br/>(commitments at funding)"] -->|"pre-registered endpoints,<br/>fixed release schedule"| G["Governance<br/>(annual milestones,<br/>quarterly donor reports)"]
    G --> M["Impact Measurement Framework<br/>(annual public report,<br/>pre-set targets, misses included)"]
    M -->|"'Delivered' verdict"| R["Fund roadmap gates<br/>(capital deployment)"]
```

## Where to Go Next

To see where the Delivery-stage metrics originate, read [Five Coordination Levers](10-five-coordination-levers), which defines the pre-commitments each lever makes "before the first sample is collected." For the operational loop that enforces lab-level milestones between annual impact reports, see [Governance and Team Structure](11-governance-and-team-structure). To understand what the Uptake stage is measuring adoption *of* — the AI-ready data standard and the benchmark — continue to [AI-Ready Data Criteria](8-ai-ready-data-criteria) and [Ovarian Biology Benchmark](7-ovarian-biology-benchmark). For how the Year-5 deliverables gate capital deployment against this framework, see [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates).
