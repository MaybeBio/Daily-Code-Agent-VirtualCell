

This page maps the ovarian-biology data landscape exactly as the AthenaBIO technical brief defines it: six existing efforts that already generate reproductive data, and the specific structural gap each one leaves open. The comparison answers the question an anchor donor will ask first — *if these datasets and programs already exist, what does this fund actually add?* The brief's answer is architectural rather than incremental: existing efforts cover valuable but partial slices of the problem, and no single lab or atlas project is set up to deliver the combination the fund is built around.

Sources: [README.md](/README.md#L1-L6), [README.md](/README.md#L69)

## Why the Brief Draws a Landscape Boundary

The comparison section is not a survey for its own sake — it is the evidence base for a single claim made immediately before the table: without this fund, ovarian data will keep being collected lab by lab, on incompatible protocols, and much of it will never be released, whereas the fund's distinct contribution is **coordination across labs, validated biomarkers and endpoints, and open release**. Each row of the landscape table is constructed to stress-test that claim against the strongest existing player in its slice. This framing connects directly to the public-goods argument in the brief's bottleneck analysis: validated biomarkers and shared reference data are expensive to make, useful to everyone, and impossible to monetize alone — which is why the brief expects none of the listed efforts to fill the gap voluntarily.

Sources: [README.md](/README.md#L16-L22), [README.md](/README.md#L69)

The concept map below shows how the six efforts relate to the three named gap patterns and the fund's three-part contribution. Solid links mark gaps the brief states explicitly; the two efforts whose gap text truncates in the source (Human Cell Atlas, ARPA-H) are deliberately left unlinked rather than speculated about.

```mermaid
flowchart LR
    subgraph E["Existing efforts"]
        HCA["Human Cell Atlas<br/>reproductive work"]
        GEN["UK Biobank + ReproGen<br/>genetics, self-report"]
        SWAN["SWAN<br/>serum hormones, outcomes"]
        CO["Private companies<br/>Gameto, Oviva, Celmatix, apps"]
        ARPAH["ARPA-H<br/>Sprint for Women's Health"]
        PRISM["PRiSM at MIT<br/>model on existing data"]
    end

    subgraph G["Named gap patterns"]
        G1["No ovarian tissue<br/>or molecular data"]
        G2["Not open,<br/>not harmonized"]
        G3["No new data capture"]
    end

    subgraph F["Fund's distinct contribution"]
        D1["Coordination across labs"]
        D2["Validated biomarkers<br/>and endpoints"]
        D3["Open release"]
    end

    GEN --> G1
    SWAN --> G1
    CO --> G1
    CO --> G2
    PRISM --> G3

    G1 -.-> F
    G2 -.-> F
    G3 -.-> F
```

Sources: [README.md](/README.md#L69-L78)

## The Six Existing Efforts

The brief organizes the landscape along data-type lines. The mindmap shows the natural taxonomy before the row-by-row comparison: cell-scale atlases, population-scale genetics, longitudinal cohorts, proprietary industry data, and public initiatives.

```mermaid
mindmap
  root((Ovarian data landscape))
    Cell scale atlases
      Human Cell Atlas reproductive work
    Population genetics
      UK Biobank
      ReproGen consortium
    Longitudinal cohorts
      SWAN
    Proprietary industry data
      Gameto
      Oviva
      Celmatix
      Cycle tracking apps
    Public initiatives
      ARPA-H
      PRiSM at MIT
```

Sources: [README.md](/README.md#L71-L78)

The full comparison, reproduced with the brief's own two-column framing — *what it covers* versus *what it leaves out that this fund delivers*:

| Existing effort | What it covers | What it leaves out that this fund delivers | Brief reference |
|---|---|---|---|
| **Human Cell Atlas reproductive work** (female reproductive system cell atlas v1; young vs aged ovary atlases) | Over 2M cells across ovary, fallopian tube, uterus, cervix and vagina, integrated with spatial and chromatin data | Begins "Ovary-spe…" — source line truncates here | L73 |
| **UK Biobank + ReproGen consortium** | Genetics and self-reported reproductive history at scale; ReproGen meta-analysed over 200,000 women and found 290 loci linked to menopause timing | Ovarian tissue or molecular data | L74 |
| **SWAN** (Study of Women's Health Across the Nation) | NIH-funded longitudinal cohort following women through the menopause transition, with serum hormones and health outcomes | Blood and survey data only; no ovarian tissue (source line truncates mid-gap) | L75 |
| **Private women's health companies** (Gameto, Oviva, Celmatix, cycle-tracking apps) | Proprietary preclinical, clinical, genetic and wearable data | Not open, mostly not tissue-level, and not harmonized across sources | L76 |
| **ARPA-H** (Sprint for Women's Health; includes the Celmatix $3.5M award) | Includes a topic on prioritizing ovarian health — source line truncates here | Not stated in the readable source | L77 |
| **PRiSM** (Precision, Sex-Based Medicine) at MIT | Multi-scale, multi-modal project integrating available datasets; first ovary-focused model targeted for early 2027 | Working with existing datasets rather than capturing any new data | L78 |

Sources: [README.md](/README.md#L71-L78)

Two facts deserve anchoring because they quantify the scale asymmetry the brief is exploiting. At the **molecular scale**, the most complete existing resource — the Human Cell Atlas reproductive work — spans over 2M cells across five reproductive organs, meaning ovary-specific depth is diluted by breadth; the fund's Genesis project, by contrast, is a single-organ, tissue-level atlas (see [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design)). At the **population scale**, ReproGen's 290 menopause-timing loci across 200,000+ women and SWAN's longitudinal hormone series are powerful but abstracted one or more levels away from ovarian tissue itself — genetics and blood, not cells.

Sources: [README.md](/README.md#L73-L75), [README.md](/README.md#L27)

## Reading the Gaps: A Gap-to-Lever Matrix

The landscape table becomes actionable when each named gap is mapped to the fund mechanism designed to close it. Three gap patterns recur across the six rows, and each maps cleanly onto a lever from the operating model:

| Gap pattern (stated in brief) | Named against | Fund mechanism that closes it |
|---|---|---|
| No ovarian tissue or molecular data | UK Biobank/ReproGen, SWAN, private companies (mostly) | Genesis tissue-level multimodal reference atlas — [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design), [Multi-Omics Assay Stack](5-multi-omics-assay-stack) |
| Not open, not harmonized across sources | Private companies; lab-by-lab collection generally | Shared standards ("one standard applies to every sample, in every lab, from day one") + open data release on a fixed schedule |
| No new data capture | PRiSM at MIT | Regranting + pooled resources across ~15 funded labs |

Sources: [README.md](/README.md#L69-L78), [README.md](/README.md#L56-L62)

> [!TIP]
> Notice the table's rhetorical structure: every row pairs a *strength* with a *residual*, never a weakness alone. This is deliberate boundary-setting — it positions the fund as complementary to (not competing with) HCA, SWAN, and UK Biobank, which matters for partnership and co-funding conversations. When auditing this comparison, check each row against the fund's actual deliverables, not against the listed efforts' weaknesses.

## The Fund's Three Differentiators

The brief distills the entire landscape comparison into a three-part contribution that no row of the table provides in combination: **coordination across labs** (one shared protocol and metadata standard applied from day one across all funded labs), **validated biomarkers and endpoints** (the missing surrogate endpoints that make trials justifiable), and **open release** (data released on a fixed schedule after QC, explicitly not held until a paper or report comes out). The open-release commitment is the sharpest contrast with the landscape: it directly counters the proprietary model of the private companies and the paper-timed release habits of academic data collection.

Sources: [README.md](/README.md#L69), [README.md](/README.md#L56-L62)

This differentiation claim is testable by construction — the AI-ready criteria (standardized, fully annotated, adequately powered, longitudinal where possible, linked to clinical outcomes, and openly released) are precisely the properties the gap column shows are absent from every existing effort. That is why the landscape section is placed directly after the criteria definition in the brief: the criteria define the standard, and the table proves the standard is currently unmet.

Sources: [README.md](/README.md#L64-L67), [README.md](/README.md#L8)

## Position in the Brief's Argument

Editorially, this section is the pivot of the document. It sits immediately after the levers table and AI-ready criteria (the *what*), and immediately before the governance and eligibility notes (the *who*): "we will also fund work that would not happen otherwise — labs that lost NIH funding are eligible, but only for work that fits the shared standards and data plan." The landscape comparison therefore does double duty — it justifies the fund's existence to donors *and* sets the admission criteria for the labs that will populate it. Accountability for the claims made here is tracked downstream through the delivery, uptake, and adoption stages described in [Impact Measurement Framework](12-impact-measurement-framework).

Sources: [README.md](/README.md#L64-L80)

> [!TIP]
> Two rows of the source table truncate mid-sentence (the Human Cell Atlas gap analysis and the entire ARPA-H row beyond "prioritizing ovarian health"). If you cite this comparison externally, verify those two rows against the primary sources linked in the brief itself — the biorxiv atlas preprint and the ARPA-H sprint page — rather than relying on the truncated brief text.

## Where to Go Next

Recommended reading progression through the catalog:

1. **Upstream — why the gaps exist**: [Field Bottleneck Analysis](3-field-bottleneck-analysis) explains the public-goods economics and incentive misalignment that keep these six efforts from closing the gaps themselves.
2. **Downstream — how the gaps get closed**: [Multimodal Ovarian Atlas Design](4-multimodal-ovarian-atlas-design) and [Multi-Omics Assay Stack](5-multi-omics-assay-stack) detail the tissue-level answer to the "no molecular data" gap; [Ovarian Biology Benchmark](7-ovarian-biology-benchmark) covers the withheld hidden test set built from Genesis.
3. **The standard the landscape lacks**: [AI-Ready Data Criteria](8-ai-ready-data-criteria) formalizes the six properties that none of the six existing efforts delivers in combination.
4. **Who executes against the gap**: [Five Coordination Levers](10-five-coordination-levers) and [Governance and Team Structure](11-governance-and-team-structure) translate the differentiation claim into enforceable commitments.
5. **What persists after the fund**: [Long-Term Sustainability Plan](14-long-term-sustainability-plan) explains where the open resource lives once operations wind down.
