

This page documents the six-criterion **AI-ready data standard** that every dataset produced by the AthenaBIO Ovarian Biology fund must satisfy. Rather than fixing a sample count, the fund defines readiness through verifiable data properties — standardization, annotation, power, longitudinality, and clinical linkage — and enforces them through protocol commitments, fixed-schedule open release, and a withheld-data benchmark. Here you will learn what each criterion means, how it is enforced across the fund's operating model, and how adherence is measured. The scope is the criteria themselves; the underlying harmonization machinery and the benchmark's task design are covered in depth by their dedicated pages.

The fund that produces this data is a 5-year, $30M philanthropic program whose stated purpose is to generate "the open reference data, standards and validated measures that are lacking in ovarian research," explicitly so these foundations can "enable disease modeling and drug development for the era of AI." The AI-ready criteria are the concrete definition of what "open reference data" means in that sentence.
Sources: [README.md](README.md#L6), [README.md](README.md#L10)

## Why "AI-Ready" Is Defined as Criteria, Not a Sample Count

The source brief titles this section **"What AI-ready means, without fixing a sample count"** — a deliberate design choice that shifts the definition of quality from *volume* to *properties*. This matters because ovarian biology's core data problem is not just scarcity but quality: existing data is described as "very poor quality," hard to access, and collected "lab by lab, on incompatible protocols." A raw dataset-size target could be gamed with unstructured, incompatible samples; a property-based standard cannot. For intermediate developers, the practical implication is that any dataset emerging from this fund arrives pre-structured for downstream modeling — pooled, annotated, and comparable across sites — rather than requiring per-lab reverse engineering.
Sources: [README.md](README.md#L64-L65), [README.md](README.md#L19), [README.md](README.md#L69)

If you want the full diagnosis of why the field lacks this data, see [Field Bottleneck Analysis](3-field-bottleneck-analysis); this page focuses on the standard that answers it.

## The Six-Criterion Standard

The brief declares that **every dataset will meet six criteria**. Five are explicitly enumerated with inline definitions in the source; each pairs a property with its operational meaning:

| # | Criterion | Inline definition from the brief | What it guarantees downstream |
|---|---|---|---|
| 1 | **Standardized** | Generated under the shared protocols | Samples are poolable and comparable across all labs and sites |
| 2 | **Fully annotated** | Every sample carries the complete metadata | No missing-context gaps when joining samples or training models |
| 3 | **Adequately powered** | Sample size set — or samples pooled — across labs | Statistical conclusions are valid per project or per pooled analysis |
| 4 | **Longitudinal where possible** | Named as a criterion without further inline definition | Temporal structure is captured where the sample design permits it |
| 5 | **Linked to clinical outcomes** | Fertility, menopause (enumeration continues in the source) | Molecular data connects to real-world endpoints, not just assays |

The sixth criterion is part of the declared six-part standard in the canonical brief; the complete enumeration is maintained in the source document itself.
Sources: [README.md](README.md#L64-L65)

> [!TIP]
> The brief's power criterion is unique among open-data standards: it is satisfied **either** by a single lab's sample size **or** by pooling samples across labs under the shared protocol. This makes "adequately powered" a coordination property, not just a study-design property — small labs can contribute AI-eligible data they could never make powerful alone.

The criteria do not float freely — each one is anchored to a commitment already visible in the fund's design. The metadata dimension is backed by a Year-5 deliverable that the metadata standard be "adopted by funded labs and mapped to SWAN and UK Biobank standards," meaning the annotation layer is designed to interoperate with the field's largest existing longitudinal cohorts from day one.
Sources: [README.md](README.md#L50), [README.md](README.md#L64-L65)

## How the Criteria Are Enforced: From Protocol to Public Release

The criteria are enforced through commitments that are "held to before the first sample is collected," embedded in the fund's five operating levers. The enforcement pipeline runs as follows:

```mermaid
flowchart LR
    A["~15 funded<br/>ovarian-biology labs"] --> B["Shared standards lever<br/>one protocol per sample,<br/>every lab, from day one"]
    B --> C["Regranting commitment<br/>question + primary endpoint +<br/>power calculation declared<br/>before money is released"]
    C --> D["Harmonization & QC<br/>adjacent-section assays,<br/>shared reference controls"]
    D --> E["Open data release lever<br/>released on a fixed schedule<br/>after QC passes"]
    E --> F["AI-ready dataset<br/>open license, any researcher"]
```

Three enforcement points in this chain deserve attention. First, the **standardized** criterion is enforced by the shared-standards lever's accountability rule: "One standard applies to every sample, in every lab (from day one)" — there is no grandfathering of legacy protocols. Second, the **adequately powered** and outcome-linked criteria are enforced at the money-release gate: every funded project "states its question, its primary endpoint and its power calculation before money is released." Third, the **fully annotated** criterion is enforced structurally rather than by exhortation, because the shared metadata standard is a condition of funding — "Each lab signs onto the shared data protocol as a condition of funding."
Sources: [README.md](README.md#L54-L62), [README.md](README.md#L94)

The release mechanism is the criteria's final safeguard. The open-data-release lever commits to hosting and releasing harmonized datasets "under one open license" as "AI-ready reference data for any researcher," with the binding rule that "Data is released on a fixed schedule after QC, and is not held until a paper/report comes out." This release rule is what converts the six properties from paper promises into enforceable behavior — data that fails QC or annotation cannot enter the fixed-schedule pipeline.
Sources: [README.md](README.md#L61)

> [!TIP]
> The anti-hoarding clause — release on a fixed schedule, *not* contingent on publication — inverts the default academic incentive. In the standard academic workflow, data release is the last step after papers; here it is a scheduled, QC-gated event, which is the only release model that makes "AI-ready for any researcher" literally true rather than aspirational.

On the technical substrate side, Genesis — the fund's first deliverable — deposits data "with open, FAIR-compliant data access, processed objects, and detailed protocols," meaning the criteria are implemented on top of FAIR-aligned infrastructure with processed analysis objects, not just raw files. The harmonization details of that pipeline are documented in [Harmonization and QC Framework](6-harmonization-and-qc-framework).
Sources: [README.md](README.md#L37)

## Validation Layer: The Ovarian Biology Benchmark

A criteria standard is only credible if it can be falsified. The fund adds a validation layer: an **ovarian biology benchmark** built from Genesis, in which "Data from 30 of the 161 donors will be withheld" — creating a hidden test set that no external team has seen — while the remaining 131 donors form the publicly released, AI-ready training resource. External teams can submit models against this held-out set, making the benchmark the empirical check on whether the criteria actually produce model-usable data.
Sources: [README.md](README.md#L67), [README.md](README.md#L46)

```mermaid
flowchart TD
    A["Genesis atlas<br/>161 donor ovaries, ages 12–19+"] --> B["30 donors withheld"]
    A --> C["131 donors released<br/>AI-ready, open license"]
    B --> D["Hidden test set<br/>never publicly visible"]
    C --> E["External teams<br/>train models"]
    E --> F["Submit predictions"]
    D --> G["Scoring against<br/>withheld ground truth"]
    F --> G
```

The benchmark defines representative task types that probe exactly the properties the criteria guarantee — multimodal linkage, annotation completeness, and clinical relevance:

| Task | Direction | Property under test |
|---|---|---|
| Predicting spatial gene expression | From tissue images → spatial expression | Cross-modal linkage preserved by the standardized adjacent-section pipeline |
| Inferring protein levels | From omics data → protein abundance | Annotation completeness enabling modality integration |
| Estimating ovarian reserve | From molecular/tissue data → reserve estimate | Linkage to clinically meaningful biology |

These are explicitly "tasks such as" — exemplars of a task family rather than a closed list. The benchmark is a Year-5 deliverable in its own right: the Genesis tissue reference is released "with a hidden test set for AI models (ovarian biology benchmark) in use by outside groups," so by the fund's fifth year the validation loop must be demonstrably operating with external participants.
Sources: [README.md](README.md#L67), [README.md](README.md#L45-L46)

The benchmark's task construction, scoring methodology, and donor-splitting rationale are documented in full in [Ovarian Biology Benchmark](7-ovarian-biology-benchmark).

## Measuring Adherence Against Pre-Set Targets

Because the criteria are property-based, adherence is measurable — and the fund commits to measuring it. The impact framework tracks each criterion through specific indicators, published annually against targets set in advance:

| Criterion dimension | Tracked indicator | Framework stage |
|---|---|---|
| Adequately powered | Share of funded projects meeting their pre-registered power target | Delivery (Year 5) |
| Standardized + fully annotated | Labs and datasets using the Genesis metadata standard | Delivery / Uptake |
| Longitudinal + outcome-linked | Datasets released; life stages and clinical outcomes they cover | Delivery |
| Release discipline | Share with QC passed; time from collection to public release | Delivery |
| Benchmark viability | External teams submitting to the benchmark | Uptake |
| External model reuse | Models trained by groups the fund did not finance | Uptake (Years 6–8) |

Sources: [README.md](README.md#L100-L104), [README.md](README.md#L108-L114)

Two framing rules govern how these numbers may be read. First, the fund publishes its metrics "every year against targets set in advance, including projects that missed their prior target" — misses are reported, not buried. Second, a strict inputs/outputs boundary applies: "Dollars spent, samples collected and papers published by funded labs are inputs, not results, and we will not count them as success." For the criteria page specifically, this means sample counts can never substitute for the six properties — consistent with the "without fixing a sample count" framing at the top of this page.
Sources: [README.md](README.md#L106)

The full measurement architecture, including the Years 9+ adoption stage, is detailed in [Impact Measurement Framework](12-impact-measurement-framework).

## Why These Criteria Need a Coordinating Fund

The brief is explicit that the six-criterion standard is not achievable by the status quo: "Without this fund, ovarian data will keep being collected lab by lab, on incompatible protocols, and much of it will never be released." The underlying economics are public-goods economics — validated standards and reference data are "expensive to make, useful to everyone, and impossible to monetize alone," which is precisely why no private or single-lab actor produces them. The fund's distinct contribution is therefore named as coordination across labs, validated biomarkers and endpoints, and open release.
Sources: [README.md](README.md#L69), [README.md](README.md#L22)

The contrast between the two models maps directly onto the criteria:

| Criterion at risk | Lab-by-lab status quo | Fund-coordinated model |
|---|---|---|
| Standardized | Incompatible protocols per lab | One standard per sample, per lab, from day one |
| Fully annotated | Incomplete, heterogeneous metadata | Complete metadata as a funding condition |
| Adequately powered | Sub-powered studies that cannot be pooled | Cross-lab pooling under the shared protocol |
| Release discipline | Much data never released | Fixed-schedule release after QC, license-open |
| Clinical linkage | Molecular data disconnected from outcomes | Outcome linkage enforced at the funding gate |

Sources: [README.md](README.md#L19-L21), [README.md](README.md#L58-L61), [README.md](README.md#L69)

No single existing effort — from the Human Cell Atlas reproductive work to UK Biobank, SWAN, and private companies — currently delivers tissue-level, harmonized, openly released ovarian data, which is why the criteria page exists as a specification rather than a description of existing practice. The full competitive analysis belongs to [Existing Efforts Landscape Comparison](13-existing-efforts-landscape-comparison).

## Criteria as a Lasting Standard

The AI-ready standard is designed to outlive the fund itself. The post-Year-5 goal states it directly: to leave "a lasting open-science resource for female biology, starting with the ovary, that meets the AI-ready standard and improves both disease modeling and biomarker discovery." Persistence is engineered at three levels — the data transfers to a long-term open repository with maintenance funded for at least 5 years and a standing data access committee; the standards are handed to a professional society or consortium to keep current; and the network continues on government and industry funding using the fund data as a base for new grants.
Sources: [README.md](README.md#L118-L122)

In other words, the six criteria are not a one-project checklist but the permanent acceptance test for any ovarian dataset entering the open ecosystem — a specification future contributors inherit rather than renegotiate.

## Continue the Brief

- **Previous**: [Ovarian Biology Benchmark](7-ovarian-biology-benchmark) — the withheld-data validation layer introduced above, documented in full.
- **Related mechanics**: [Harmonization and QC Framework](6-harmonization-and-qc-framework) for the pipeline that makes the *standardized* criterion technically real, and [Five Coordination Levers](10-five-coordination-levers) for the lever commitments that enforce the criteria.
- **Next**: [Fund Roadmap and Milestone Gates](9-fund-roadmap-and-milestone-gates) — the phase and gate structure that schedules when AI-ready deliverables ship.
- **Later**: [Existing Efforts Landscape Comparison](13-existing-efforts-landscape-comparison) — why no current initiative meets this standard.