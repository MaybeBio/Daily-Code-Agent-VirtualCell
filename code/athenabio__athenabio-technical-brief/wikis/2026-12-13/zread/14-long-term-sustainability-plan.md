

This page documents how AthenaBIO's outputs are designed to outlive the fund itself. The fund runs for five years on $30M of philanthropic capital, but its products — open reference data, standards, validated measures, and a coordinated lab network — are only valuable if they persist long after the final grant closes. Here we cover the explicit goal, the four handoff pathways (data, standards, network, and the organization itself), the economic engines that keep each asset alive, and the accountability that makes the plan verifiable rather than aspirational.

Sources: [README.md](/README.md#L4-L12)

## Why Sustainability Must Be Engineered, Not Hoped For

The fund's core outputs behave like **public goods**: validated biomarkers and shared reference data are expensive to create, useful to everyone, and impossible for any single sponsor to monetize alone. This is precisely why private markets will not build them — and it is also why they cannot be left to market forces to maintain. The same logic that justifies philanthropic funding at the start applies to the finish: someone must deliberately own the stewardship problem after the fund winds down.

The brief is blunt about the alternative. Without coordinated sustainability, ovarian data continues to be collected lab by lab on incompatible protocols, and much of it is never released at all. A resource that decays into scattered, incompatible fragments would replicate the exact field-wide bottleneck the fund was created to fix.

Sources: [README.md](/README.md#L16-L22), [README.md](/README.md#L69)

## The Sustainability Goal

The plan's objective is stated as a single commitment: **to leave a lasting open-science resource for female biology, starting with the ovary, that meets the AI-ready standard and improves both disease modeling and biomarker discovery.** Two properties of this goal matter for beginners. First, "lasting" is a design requirement, not a hope — every asset has a named steward and a named funding mechanism (covered below). Second, the resource must keep meeting the AI-ready criteria even in maintenance mode, meaning harmonization and annotation quality do not lapse when active funding ends.

Sources: [README.md](/README.md#L116-L118), [README.md](/README.md#L64-L65)

## The Sustainability Horizon

Sustainability is verified over a horizon that extends years beyond the fund itself. The fund's accountability framework tracks three stages, and the final two — **Uptake** (Years 6–8, when groups the fund never financed begin reusing the data) and **Adoption** (Years 9+, when the field builds on it) — exist entirely after the fund's operating window. This is the timeline over which the sustainability plan must hold.

```mermaid
timeline
    title Sustainability horizon after the five-year fund
    Year 5 (Delivery) : Data and standards reach the public : Repository handoff complete
    Years 6-8 (Uptake) : External reuse by unfunded groups : Network raises government and industry grants
    Years 9+ (Adoption) : Biomarkers enter formal qualification : Licenses and follow-on capital materialize
```

Sources: [README.md](/README.md#L98-L104)

## Four Handoff Pathways

At the end of Year 5, four distinct assets must each land in a durable home. The brief names the destination and the funding mechanism for every one of them:

```mermaid
flowchart TD
    F["AthenaBIO 5-Year Fund"]
    F --> A["Data asset<br/>Genesis multimodal atlas"]
    F --> B["Standards asset<br/>shared metadata standard"]
    F --> C["Network asset<br/>15 coordinated labs"]
    F --> D["Organization asset<br/>AthenaBIO itself"]

    A --> A1["Long-term open repository<br/>maintenance funded for 5+ years"]
    A --> A2["Standing data access committee"]
    B --> B1["Professional society or consortium<br/>keeps the standard current"]
    C --> C1["Government and industry funding<br/>fund data anchors new grants"]
    D --> D1["Wind down operations"]
    D --> D2["Endowment for infrastructure upkeep"]
    D --> D3["Continue only with a new thesis"]
```

| Asset | Handoff destination | Sustainability mechanism | What it protects |
|---|---|---|---|
| **Data** | A long-term open repository | Maintenance funded for at least 5 years; standing data access committee for controlled-access requests | The Genesis atlas remains downloadable and properly governed |
| **Standards** | A professional society or consortium | External stewardship keeps the metadata standard current as the field evolves | Datasets collected later stay compatible with Genesis-era data |
| **Network** | The labs themselves, on external funding | Government and industry grants use fund data as the base for new proposals | The 15-lab coordination network becomes self-funding |
| **AthenaBIO** | One of three explicit endgames | Wind-down, endowment, or continuation under a new thesis (see below) | The organization does not linger without purpose |

Sources: [README.md](/README.md#L116-L122)

> [!TIP]
> Notice that the data pathway pairs openness with governance: the repository is open-access, but controlled-access data still runs through a standing data access committee. This is the standard mechanism (familiar from genomics repositories) that lets sensitive donor-derived tissue data stay broadly usable without giving up oversight.

### AthenaBIO's Three Endgames

Unusually for a nonprofit, the brief treats **its own dissolution as a success state** rather than an organizational failure. Three mutually exclusive options are on the table after Year 5:

| Endgame | What happens | When it is the right choice |
|---|---|---|
| **Wind down** | Open-access structures are set up, then operations end | The assets are self-sustaining in their new homes and no remaining gap matches the fund's capabilities |
| **Endowment** | A permanent fund is set up whose returns pay for infrastructure upkeep and management | The repository or coordination infrastructure needs ongoing stewardship no external party will fund |
| **Continue** | Work continues only if a new thesis justifies it | A new bottleneck has been identified that this team and network are uniquely positioned to address |

Sources: [README.md](/README.md#L122)

> [!TIP]
> The "continue only if a new thesis justifies it" clause is the key anti-zombie provision. Many nonprofits persist by inertia, consuming donations without a current reason to exist. By pre-committing to wind down or endow, AthenaBIO converts organizational survival into something that must be re-earned with evidence, which donors can evaluate up front.

## Economic Engines That Keep the Assets Alive

Each pathway is paired with a funding source, so sustainability does not depend on any single mechanism:

| Engine | How it works | Which asset it sustains |
|---|---|---|
| **Repository maintenance funding** | The fund finances at least 5 years of repository upkeep as part of the data handoff | Data |
| **External stewardship** | A society or consortium absorbs the standards at no recurring cost to the fund | Standards |
| **Follow-on grants** | The 15-lab network uses fund-generated data as the foundation for new government and industry proposals | Network |
| **Endowment returns** | A permanent invested fund pays infrastructure costs indefinitely if chosen as the endgame | Data and infrastructure |
| **Licenses and spinouts** | The translation bridge licenses discrete inventions to downstream companies, drawing private capital while data and tools remain open | Downstream ecosystem and potential endowment capital |

The last engine deserves emphasis: it is the only mechanism that brings private money into the system, and it is deliberately constrained so it cannot undermine the open-science commitment.

Sources: [README.md](/README.md#L116-L122), [README.md](/README.md#L62)

> [!TIP]
> The brief resolves the classic open-versus-commercial tension with a clean split — **data and tools stay open; only discrete inventions are licensed**. A dataset or a protocol remains free for any researcher forever, while a specific patentable invention (for example, a validated biomarker assay) can generate license revenue. This is what allows the "Translation bridge" lever and the "Open data release" lever to coexist without one eating the other.

## Accountability: How the Plan Stays Honest

A sustainability plan is only credible if its success conditions are published against pre-set targets. The fund commits to releasing these numbers annually — including projects that missed their targets — and explicitly refuses to count inputs (dollars spent, samples collected, papers published) as success. For the sustainability horizon specifically, the proof points arrive in the Uptake stage (external downloads, publications by unfunded groups, models trained) and the Adoption stage (biomarkers entering formal qualification, endpoints adopted by trial sponsors, licenses and follow-on capital raised).

The full stage-by-stage measurement design, with its Delivery/Uptake/Adoption table and the complete metric list, is documented on the dedicated measurement page — see [Impact Measurement Framework](12-impact-measurement-framework).

Sources: [README.md](/README.md#L100-L114)

## Governance Foundations for the Handoff

The legal scaffolding for these endgames is laid early rather than improvised late: governance is established with strategic input from Orrick, Herrington & Sutcliffe LLP during 501(c)(3) formation, following best practices and standards. Getting this structure right at incorporation is what makes a clean wind-down or endowment legally executable five years later. For the full roles-and-governance picture, see [Governance and Team Structure](11-governance-and-team-structure).

Sources: [README.md](/README.md#L96), [README.md](/README.md#L10)

## Where to Go Next

This page closes the catalog's arc from problem to permanence. Recommended paths from here:

- **If you want the financing context behind the gates mentioned above**, read [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates) — the capital milestones and go/no-go gates that precede the sustainability handoff.
- **If you want the measurement detail behind the Delivery → Uptake → Adoption stages**, read [Impact Measurement Framework](12-impact-measurement-framework).
- **If you want to understand the coordination machinery whose outputs get handed off**, read [Five Coordination Levers](10-five-coordination-levers).
- **If you have just arrived**, start at [Overview](1-overview) and follow the catalog top-to-bottom — sustainability decisions make far more sense once the Genesis dataset and benchmark they protect are clear ([Genesis Reference Dataset](4-multimodal-ovarian-atlas-design)).

For data room access and further information, the fund can be reached at hello@athenabio.
