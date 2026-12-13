

This page is a domain-knowledge companion to the repository's technical documentation. It explains what "virtual cell" research actually is, how the field is organized into branches, what its core vocabulary means, and how its literature is measured — all as encoded in this catalog's `config/` and `data/` layers. If you are a beginner developer joining this field, read this page first, then follow the links at the end into the schema and pipeline pages.

## What "Virtual Cell" Actually Means

A **virtual cell** is an integrated computational model that represents, simulates, or predicts the behavior of a living cell — the field's ambition is summarized in this repository's tagline: "Papers, datasets, benchmarks, and community resources for AI-powered virtual cell research." The catalog's own tag definition draws the boundary precisely: the `Virtual Cell` tag covers "Integrated cellular models or perspectives explicitly addressing virtual cells; **not every single-cell method**." In other words, a cell being modeled in silico is not enough; the work must address the *virtual cell* formulation itself. The field-defining entry points in the Start Here section are exactly such perspectives — the Cell perspective, "Grow AI Virtual Cells," and a Nature perspective — rather than any individual method paper.

Sources: [README.md](README.md#L11-L15), [README.md](README.md#L39-L47), [config/taxonomy.json](config/taxonomy.json#L3-L5), [docs/taxonomy.md](docs/taxonomy.md#L7)

The second critical nuance for beginners is that this catalog deliberately resists **tag-by-name overfitting**. Its guidance states: "Do not force tags merely because a model name contains 'Agent', 'Spatial', 'Protein', or 'Foundation'" — the documented counterexample is `veloAgent`, which models spatial cell dynamics but is *not* an LLM agent. The same discipline applies to the top-level concept: single-cell analysis tools are only cataloged as `Virtual Cell` when they explicitly engage the virtual cell formulation. This boundary discipline is what keeps the field map honest as the collection grows.

Sources: [docs/taxonomy.md](docs/taxonomy.md#L28-L32), [docs/taxonomy.md](docs/taxonomy.md#L1-L3)

## The Research Landscape: Six Branches

The repository organizes the field into six thematic branches for its interactive landscape map — three "modeling" branches on the left (Representation & Foundation, Prediction & Simulation, Design & Automation) and three "rigor & infrastructure" branches on the right (Evaluation, Biological Readouts, Research Infrastructure). Each branch contains leaf topics that map one-to-one onto catalog tags, which means the landscape view, the tag filter, and the taxonomy stay synchronized by construction. This is the single most useful mental model you can carry into the field: *represent → predict → design, then evaluate against biology on real infrastructure*.

```mermaid
flowchart LR
    subgraph MODEL["Modeling side (left)"]
        RF["Representation & Foundation<br/>Foundation Model · Representation Learning<br/>JEPA · Multimodal"]
        PS["Prediction & Simulation<br/>Perturbation · Dynamics<br/>Gene Regulation · World Models"]
        DA["Design & Automation<br/>Intervention Design · Scientific Agents"]
        RF --> PS
        PS --> DA
    end
    subgraph RIGOR["Rigor & infrastructure side (right)"]
        EV["Evaluation<br/>Benchmarks · Evaluation & Measurement"]
        BR["Biological Readouts<br/>Spatial · Morphology · Protein"]
        RI["Research Infrastructure<br/>Datasets · Tools · Reviews"]
        BR --> EV
        RI --> EV
    end
    MODEL -- "claims must survive" --> RIGOR
```

Sources: [config/landscape.json](config/landscape.json#L6-L113)

| Branch | Leaf topics | Beginner takeaway |
| --- | --- | --- |
| Representation & Foundation | Foundation Model, Representation Learning, JEPA, Multimodal | How cells and genes become embeddings and pretrained models |
| Prediction & Simulation | Perturbation, Dynamics, Gene Regulation, World Models | The core predictive goals: responses, trajectories, regulation, simulation |
| Design & Automation | Intervention Design, Scientific Agents | Closing the loop: choosing interventions and autonomous experimentation |
| Evaluation | Benchmark, Evaluation & Measurement | How the field decides whether predictions are trustworthy |
| Biological Readouts | Spatial, Morphology, Protein | The measurement modalities that ground models in real biology |
| Research Infrastructure | Dataset, Tool, Review | Shared assets every newcomer should know exist |

Sources: [config/landscape.json](config/landscape.json#L6-L113), [config/taxonomy.json](config/taxonomy.json#L3-L24)

## Core Vocabulary: The 20 Topic Tags

The catalog's taxonomy defines exactly 20 tags, and two properties matter more than the definitions themselves. First, tags are **multi-label**: "a paper can match several independent aspects of a user query," so a paper like CoMM/SIS legitimately carries `Foundation Model` + `Multimodal` + `Spatial` + `Evaluation & Measurement` simultaneously. Second, the vocabulary is "descriptive, not a quality ranking" — a `Tool` is not worse than a `Foundation Model`; it describes a different contribution form. The definitions also encode sharp scope boundaries (for example, "A transformer alone is insufficient" for Foundation Model, and "Diffusion-model sampling time alone does not qualify" for Dynamics), which protect beginners from the most common misreading of paper titles.

Sources: [docs/taxonomy.md](docs/taxonomy.md#L1-L3), [config/taxonomy.json](config/taxonomy.json#L3-L24), [data/papers.json](data/papers.json#L13-L18)

| Group | Tags | Scope in one line |
| --- | --- | --- |
| Modeling paradigms | Virtual Cell, World Model, JEPA, Foundation Model, Representation Learning | What kind of model or learning objective the work advances |
| Prediction & intervention tasks | Perturbation, Dynamics, Gene Regulation, Intervention Design, Agent | What cellular question the work answers or acts upon |
| Data & modality | Spatial, Morphology, Protein, Multimodal | Which biological readouts the work consumes or produces |
| Rigor & infrastructure | Benchmark, Evaluation & Measurement, Dataset, Tool, Review, Related | How the work is validated, shared, or positioned |

Sources: [config/taxonomy.json](config/taxonomy.json#L3-L24)

> [!TIP]
> Boundary rules are the fastest way to level up your tagging intuition: "not every single-cell method" (Virtual Cell), "not all self-distillation or contrastive learning" (JEPA), "not generic cell-state geometry" (Spatial), and "agent-based biophysical simulation alone does not qualify" (Agent). If a paper qualifies only by its name or a passing keyword, it does not carry the tag.

The catalog even documents the subtlest pair for you: **Benchmark vs Evaluation & Measurement**. Use `Benchmark` when a paper "primarily defines a standardized task, challenge, dataset, leaderboard, or systematic model comparison" — the documented example is the Virtual Cell Challenge. Use `Evaluation & Measurement` when the scientific question is whether a protocol, metric, baseline, reference, or measurement itself is valid — PertResolve and "Towards Principled Evaluation" carry both tags. Routine model evaluation earns neither.

Sources: [docs/taxonomy.md](docs/taxonomy.md#L44-L54)

## How the Field Is Measured: Five Facet Dimensions

Where tags describe *what a paper is about*, facets provide **orthogonal search dimensions** for slicing the literature along five axes: `task`, `modality`, `perturbation_type`, `generalization`, and `paper_type`. This distinction matters practically: when you filter the catalog for "genetic perturbation methods that generalize to unseen contexts," you are crossing the `perturbation_type` and `generalization` dimensions — something the coarse tags alone cannot express. Each paper stores its `facets` object, a `facet_review_basis` (abstract, project documentation, or metadata-only), and `facet_sources` pointing at the evidence, so every facet claim is auditable.

Sources: [docs/facets.md](docs/facets.md#L1-L3), [config/facets.json](config/facets.json#L3-L61), [data/papers.json](data/papers.json#L32-L51)

| Dimension | Question it answers | Values (578-paper catalog) | Coverage leader |
| --- | --- | --- | --- |
| `task` | What is the paper scientifically doing? | 11 values | Perturbation Modeling (281) · Representation Learning (223) |
| `modality` | Which readouts does it use? | 7 values | Transcriptomics (275) · Multimodal (137) · Spatial (97) |
| `perturbation_type` | What kind of intervention? | Genetic (110) · Chemical/Drug (87) · Combination (22) | Genetic |
| `generalization` | What must the model extrapolate to? | Unseen Context (43) · Unseen Perturbation (36) · Zero-Shot (23) · Cross-Dataset (25) · Cross-Species (13) | Unseen Context |
| `paper_type` | What form is the contribution? | Method (380) · Benchmark (110) · Evaluation (80) · Tool (53) · Dataset (33) · Review (24) | Method |

Sources: [docs/facets.md](docs/facets.md#L9-L66), [config/facets.json](config/facets.json#L4-L61)

The facet system is explicitly **evidence-gated**: "Abstracts are primary evidence. Substantive project documentation is secondary," and the current basis is 524 abstract-reviewed, 22 project-documentation-reviewed, and 32 title/metadata-only provisional records. Provisional records do not receive inferred fine-grained perturbation or generalization facets, and an empty facet array "means the reviewed evidence did not support a confident assignment" — it is a deliberate abstention, not missing data. This is why facet-driven queries are trustworthy: absence of a facet is informative.

Sources: [config/facets.json](config/facets.json#L3), [docs/facets.md](docs/facets.md#L5-L7), [docs/facets.md](docs/facets.md#L66)

> [!TIP]
> When reading any paper record, check `facet_review_basis` before trusting fine-grained facets: records reviewed only at title/metadata level are excluded from perturbation-type and generalization assignments by policy, so an empty `generalization` array on a preprint may simply mean "not yet abstract-reviewed," not "no generalization claim."

## The Field's Conceptual Loop

The branches, tags, and facets all snap together into one conceptual loop that describes how the field actually operates. Biological measurements train representations; representations power prediction and simulation; simulation enables intervention design; interventions are executed in the lab, generating new measurements; and every claimed advance is disciplined by evaluation and measurement research. Understanding this loop tells you where any new paper fits before you read a single equation.

```mermaid
flowchart TB
    DATA["Biological data<br/>transcriptomics · imaging · spatial · protein"]
    REPR["Representation learning<br/>cell & gene embeddings, foundation models"]
    PRED["Prediction & simulation<br/>perturbation response · dynamics · gene regulation"]
    WORLD["World models<br/>simulatable cell-state transitions"]
    EVAL["Evaluation & measurement<br/>benchmarks · baselines · metric validity"]
    INTV["Intervention design<br/>select interventions toward a target state"]
    LAB["New experiments<br/>genetic · chemical · combination perturbations"]
    DATA --> REPR --> PRED
    PRED --> WORLD
    PRED --> INTV --> LAB --> DATA
    PRED --> EVAL
    EVAL -. "disciplines" .-> REPR
    EVAL -. "disciplines" .-> PRED
```

Sources: [config/landscape.json](config/landscape.json#L6-L113), [config/taxonomy.json](config/taxonomy.json#L3-L24), [docs/facets.md](docs/facets.md#L9-L15)

## Scale and Shape of the Field in This Catalog

The catalog currently holds **578 papers** — 428 from 2026, 123 from 2025, and 27 from 2024 — a growth curve that itself is the field's most striking statistic: roughly 74% of the collection is less than two years old. The facet coverage numbers give the field's shape from a different angle. `Method` dominates paper types (380 of 578), but the combined Benchmark (110) + Evaluation (80) footprint — about a third of the catalog — is unusually large for an AI application field and reflects a deliberate community push toward rigor. Notably, World Modeling is still the smallest task facet at 17 papers, marking it as the field's emerging frontier.

Sources: [README.md](README.md#L73-L77), [docs/facets.md](docs/facets.md#L17-L66)

| Signal | Value | Interpretation for newcomers |
| --- | --- | --- |
| Total cataloged papers | 578 | The field is large but surveyable |
| 2026 share | 428 (74%) | Literature moves fast; rely on tracking, not memory |
| Transcriptomics dominance | 275 papers | The field's default data modality |
| Benchmark + Evaluation | 190 combined | Rigor is a first-class research area here |
| World Modeling | 17 papers | The frontier the field is currently expanding into |

Sources: [README.md](README.md#L73-L77), [docs/facets.md](docs/facets.md#L19-L65)

## Foundational Reading: Where to Start

The Start Here section recommends **selective reading tracks, not a leaderboard**: pick your goal, start with the bold entry, then compare the other examples. Each track is a curated on-ramp into one branch of the landscape — and each bold entry is a paper that shaped how that branch thinks. Treat these seven tracks as the field's table of contents.

Sources: [README.md](README.md#L33-L47)

| Goal | Bold entry | Other anchors in the track |
| --- | --- | --- |
| 🧬 Understand the field | Cell perspective (2024) | Grow AI Virtual Cells · Nature perspective |
| 🧫 Predict perturbations | GEARS | STATE · PIE · MAP · CellFlow |
| 🧠 Cellular foundation models | Geneformer | scGPT · scFoundation · UCE · TranscriptFormer |
| 🌐 World models & cell-state transitions | A world model of the virtual cell | CellOS · Chreode |
| 🖼️ Multimodal & spatial | Nicheformer | VirTues · DePass · UniPert-G2CP |
| 🎯 Intervention design | PDGrapher | DrugReflector · LabCompass · CellNavi · PAIRING |
| 📏 Evaluation & measurement | Systema | SCMBench · PertResolve · Signal, Bounds & Baselines |

Sources: [README.md](README.md#L39-L47)

## Competitions and the Evaluation Culture

The field's rigor culture is institutionalized through **community challenges**. The catalog tracks live competitions in its News section via a generated block, and the repository's `challenges.json` currently lists none open — both 2026 challenges have closed, with Arc final scores published and the Virtual Embryo final ranking expected December 12. The Virtual Cell Challenge appears in the taxonomy documentation as the canonical example of a pure `Benchmark` record, showing how competitions flow into the catalog's evaluation branch once they close. For beginners, monitoring this section is the cheapest way to watch the field's evaluation standards evolve in real time.

Sources: [README.md](README.md#L54-L66), [data/challenges.json](data/challenges.json#L1-L6), [docs/taxonomy.md](docs/taxonomy.md#L50-L52)

## Where to Go Next

This primer gave you the field's conceptual map; the catalog's other pages give you its machinery and its literature in depth. A logical progression from here:

1. **Turn concepts into catalog skills** — [Topic Taxonomy](7-topic-taxonomy) for the full tag definitions and evidence rules, then [Evidence-Backed Facets](8-evidence-backed-facets) for the five-dimensional search system.
2. **See the field spatially** — [Interactive Landscape Map](13-interactive-landscape-map) renders the six branches as an explorable map, and [Searchable Catalog Web UI](12-searchable-catalog-web-ui) lets you combine tags and facets into live queries.
3. **Understand the data underneath** — [Paper Catalog Schema v2](6-paper-catalog-schema-v2) documents the record structure you saw a sample of above, and [Challenges & Venue Policy Data](9-challenges-and-venue-policy-data) explains the competition feed.
4. **Read with a plan** — [Guided Reading Tracks](3-guided-reading-tracks) expands the seven tracks from this page into a full reading plan.
