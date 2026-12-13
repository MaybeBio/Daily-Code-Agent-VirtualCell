

Governance in an open-science fund is not administrative overhead — it is the enforcement mechanism that turns voluntary coordination into binding commitments. This page documents the organizational architecture of AthenaBIO: the legal identity and capital model, the eight core team roles, the three-gate lab selection pipeline, the accountability mechanisms that keep funded labs and the central team answerable, and the structures designed to let governance outlive the fund itself. For the five programmatic commitments this structure holds, read [Five Coordination Levers](10-five-coordination-levers) first; this page explains the people and processes behind them.

## Organizational Foundation and Legal Status

AthenaBIO is structured as a centralized infrastructure organization — a 501(c)(3) nonprofit (pending) that concentrates three functions no single funded lab can supply: due diligence, coordination, and data harmonization, culminating in open science datasets focused on ovarian biology. The underlying vehicle is a 5-year, $30M philanthropic fund, capitalized through an anchor donor plus a coalition of co-funders, with capital released against development stage gates rather than as an undifferentiated grant.

Sources: [README.md](/README.md#L6-L12)

The governing team's credibility rests on a documented track record. The core is the AthenaDAO alumni team, which previously implemented a novel funding mechanism and deployed more than $1.5M into women's health R&D: 450 projects diligenced across 4 cohorts, 4 IP deals negotiated, 1 academic spin-out produced, and a global academic and industry network in the field. In governance terms, this history is the qualification evidence for the roles defined below — selection judgment, IP handling, and cross-institution coordination are all functions this team has already executed.

Sources: [README.md](/README.md#L14)

## Core Team Composition

The operating team comprises **eight roles organized across three functional layers**: executive/operational, scientific leadership, and data infrastructure. The table below records each role exactly as specified in the brief, alongside the functional layer it occupies.

| Role | Stated Profile | Functional Layer |
|---|---|---|
| General Manager | Founder and operating lead | Executive |
| Scientific Chair | Genesis Lead | Scientific leadership — flagship program |
| Scientific Lead | RNA biologist with specialized training in neuroscience and computational biology | Scientific leadership |
| Ovarian Biology Lead | Reproductive genetics | Scientific leadership — domain science |
| Due Diligence Lead | Cardiovascular pharmacology | Selection operations |
| Software Engineer | — | Data infrastructure |
| Computational Biologist / Data Scientist | — | Data infrastructure |
| Project Manager | — | Coordination |

Sources: [README.md](/README.md#L83-L91)

The three-layer composition maps directly onto the organization's stated function. Scientific leadership anchors domain authority over a portfolio of roughly 15 funded labs; the Due Diligence Lead operationalizes selection; and the infrastructure trio carries the harmonization and coordination workload. This pairing is deliberate: scientific authority on one side, neutral infrastructure on the other, is what allows labs to keep their autonomy and stay where they are while still conforming to shared protocols — the design principle stated before the first sample is ever collected.

Sources: [README.md](/README.md#L10), [README.md](/README.md#L54), [README.md](/README.md#L58), [README.md](/README.md#L83-L91)

## Governance Architecture

To read the diagram below: it shows the four stakeholder groups and how authority, capital, and information move between them. **Solid arrows** are direct authority or reporting relationships; **dashed arrows** are advisory or enabling relationships. Note the two closed loops — capital flows down through the General Manager and returns up as quarterly reporting, while lab outputs flow through the central team and back as milestone reviews.

```mermaid
flowchart TD
    subgraph FUND["Funding Coalition"]
        AD["Anchor Donor"]
        CF["Co-Funder Coalition"]
    end

    subgraph CORE["AthenaBIO Central Team - 501 c3 pending"]
        GM["General Manager<br/>Founder and Operating Lead"]
        DDL["Due Diligence Lead"]
        SCL["Scientific Chair - Scientific Lead -<br/>Ovarian Biology Lead"]
        INF["Software Engineer - Computational Biologist -<br/>Project Manager"]
    end

    subgraph EXT["Independent Layers"]
        ADV["External Advisors<br/>no conflicts of interest"]
        LGL["Orrick, Herrington and Sutcliffe LLP<br/>governance counsel"]
    end

    subgraph LABS["Funded Lab Network"]
        LB["~15 ovarian-biology labs"]
    end

    AD --> GM
    CF --> GM
    LGL -.->|"501 c3 formation guidance"| GM
    GM --> DDL
    GM --> SCL
    DDL -->|"diligence pipeline"| ADV
    ADV -->|"selection verdict"| LB
    SCL -.->|"scientific oversight"| LB
    INF -.->|"harmonization and coordination"| LB
    LB -->|"annual milestones"| GM
    GM -->|"quarterly portfolio report"| AD
```

Sources: [README.md](/README.md#L10-L12), [README.md](/README.md#L58), [README.md](/README.md#L83-L96)

The critical structural feature is the separation between the internal diligence pipeline and the external advisor review. Selection authority is split: the central team builds the case, but the verdict passes through advisors with no conflict of interest before funding is decided. This two-stage design prevents the most common failure mode of regranting funds — selection capture by the funder's own preferences.

Sources: [README.md](/README.md#L94)

## Lab Selection Pipeline

Selection is a **three-gate sequential process**, and the lifecycle continues past selection through annual milestone review, which feeds back into the funding decision:

```mermaid
flowchart LR
    A["Gate 1: Entry via<br/>diligence pipeline"] --> B["Gate 2: External advisor review<br/>conflict-free"]
    B -->|approved| C["Gate 3: Shared data protocol<br/>signed as condition of funding"]
    B -->|not approved| X["Declined"]
    C --> D["Funding released"]
    D --> E["Annual milestone review"]
    E -->|met| D
    E -->|not met| F["Funding stops"]
    E -.-> G["Quarterly portfolio<br/>report to donors"]
```

Sources: [README.md](/README.md#L94-L95)

> [!TIP]
> Gate 3 is the load-bearing detail: signing the shared data protocol is a **condition of funding**, not a post-hoc commitment. This single clause is what makes the "Shared standards" lever in [Five Coordination Levers](10-five-coordination-levers) self-executing — one standard applies to every sample in every lab from day one, because non-signature blocks money rather than requiring later retrofitting.

Sources: [README.md](/README.md#L59), [README.md](/README.md#L94)

## Accountability Mechanisms

Accountability operates on two axes — lab-to-fund and fund-to-donor — with distinct cadences and consequences:

| Mechanism | Cadence | Decision Consequence |
|---|---|---|
| Annual lab milestones | Yearly | Funding continues only when milestones are met |
| Quarterly portfolio report | Quarterly | Donor transparency; no additional gate |
| Pre-registration of question, primary endpoint, and power calculation | Before money is released | Commitment fixed and holdable from day one |
| Conflict-free external review | At selection | Independent check on portfolio construction |

Sources: [README.md](/README.md#L58), [README.md](/README.md#L94-L95)

> [!TIP]
> Funding is managed **dynamically, not as block grants**: the annual milestone gate means underperforming projects lose continuation while the portfolio report keeps donors informed on a quarterly rhythm. Combined with the pre-registration requirement — each funded project states its question, primary endpoint, and power calculation before money moves — every funding relationship carries a verifiable, pre-committed success criterion. The impact consequences of these mechanisms are tracked in the [Impact Measurement Framework](12-impact-measurement-framework).

Sources: [README.md](/README.md#L58), [README.md](/README.md#L95)

## Legal Establishment and Long-Term Structural Continuity

Formal governance will be established with strategic input from Orrick, Herrington & Sutcliffe LLP during 501(c)(3) formation, following established best practices and standards. This anchors the organizational chart above in a conventional nonprofit legal structure rather than an ad hoc arrangement — the pending status is disclosed, and the counsel engagement signals formation on standard terms.

Sources: [README.md](/README.md#L96)

Governance is also designed to **outlast the fund**. Four continuity structures are defined for the post-Year-5 horizon: data moves to a long-term open repository with maintenance funded for at least five years and a standing data access committee for controlled-access data; standards are handed to a professional society or consortium to keep current; the lab network continues on government and industry funding, using fund data as a base for new grants; and AthenaBIO itself holds three defined end-states — set up the open-access structure and wind down operations, establish an endowment for infrastructure upkeep, or continue only if a new thesis justifies it. The full rationale for these choices is developed in the [Long-Term Sustainability Plan](14-long-term-sustainability-plan).

Sources: [README.md](/README.md#L116-L122)

## Reading Progression

This page completes the people-and-process layer of the Operating Model. The recommended path from here:

- **Backward prerequisite**: [Five Coordination Levers](10-five-coordination-levers) — the programmatic commitments that this governance structure enforces.
- **Forward**: [Impact Measurement Framework](12-impact-measurement-framework) — how the accountability mechanisms above convert into measurable outcomes across delivery, uptake, and adoption stages.
- **Related**: [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates) — the capital-release schedule that the General Manager administers, and [Long-Term Sustainability Plan](14-long-term-sustainability-plan) — the post-fund end-state options in depth.