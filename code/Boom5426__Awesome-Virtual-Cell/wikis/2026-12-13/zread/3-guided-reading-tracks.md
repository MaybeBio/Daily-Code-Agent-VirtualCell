

This page teaches you how to read the Awesome-Virtual-Cell catalog efficiently. The repository curates **578 papers** (428 from 2026, 123 from 2025, 27 from 2024), and reading them top-to-bottom is neither practical nor intended. Instead, the project provides **seven goal-based reading tracks** — curated entry-point tables in the README — which you then expand using the searchable catalog, taxonomy tags, and evidence-backed facets. This page covers what the tracks are, how they connect to the underlying data layer, and the recommended workflow and documentation progression for beginners.

Sources: [README.md](/README.md#L32-L47), [docs/architecture.md](/docs/architecture.md#L22-L27)

## Why Tracks Exist: The Navigation Problem

The README states the design intent directly: *"New to virtual cell research? Pick a track instead of reading the full list from top to bottom."* Every paper carries a **multi-label** tag list (a paper can match several topics at once), which means the flat yearly list is not a linear curriculum — it is a pool of intersecting research threads. Tracks solve this by grouping a handful of representative papers per goal, so a newcomer starts from 3–5 carefully chosen papers instead of 578. The catalog itself is the source of truth (`data/papers.json`, Schema v2), while tracks are the curated **human-facing on-ramp** layered above it.

Sources: [README.md](/README.md#L35-L37), [docs/taxonomy.md](/docs/taxonomy.md#L1-L3), [data/README.md](/data/README.md#L1-L8)

The two visual entry points advertised at the top of the README complement the tracks: one opens the searchable/filterable web catalog, the other the interactive research landscape map.

![Search & Filter — Browse Catalog](https://img.shields.io/badge/Search%20%26%20Filter-Browse%20Catalog-0B6E99?style=for-the-badge)
![Research Landscape — Interactive Map](https://img.shields.io/badge/Research%20Landscape-Interactive%20Map-24B6A6?style=for-the-badge)

Sources: [README.md](/README.md#L17-L20)

## The Seven Goal-Based Tracks

The track table lives in the **Start Here** section of `README.md`. Each row is a research goal; the **bold entry** is the designated first read, followed by comparable alternatives. The repository is explicit about semantics: these are *"selective reading suggestions, not a leaderboard"*, and publication status should always be checked in the full catalog.

Sources: [README.md](/README.md#L32-L47)

| # | Track (goal) | Start with (bold) | Then compare | Related topic tags |
| --- | --- | --- | --- | --- |
| 1 | 🧬 Understand the field | Cell perspective | Grow AI Virtual Cells · Nature perspective | `Virtual Cell`, `Review` |
| 2 | 🧫 Predict perturbations | GEARS | STATE · PIE · MAP · CellFlow | `Perturbation` |
| 3 | 🧠 Cellular foundation models | Geneformer | scGPT · scFoundation · UCE · TranscriptFormer | `Foundation Model` |
| 4 | 🌐 World models & cell-state transitions | A world model of the virtual cell | CellOS · Chreode | `World Model`, `Dynamics` |
| 5 | 🖼️ Multimodal & spatial | Nicheformer | VirTues · DePass · UniPert-G2CP | `Multimodal`, `Spatial` |
| 6 | 🎯 Intervention design | PDGrapher | DrugReflector · LabCompass · CellNavi · PAIRING | `Intervention Design` |
| 7 | 📏 Evaluation & measurement | Systema | SCMBench · PertResolve · Signal, Bounds & Baselines | `Evaluation & Measurement`, `Benchmark` |

Sources: [README.md](/README.md#L39-L47), [docs/taxonomy.md](/docs/taxonomy.md#L4-L20)

> [!TIP]
> The **bold formatting is a deliberate reading-order signal**, not a quality rank. The repository warns against treating the first column entry as "the best" — each track's bold paper is simply the most representative starting point for that goal, and the unbolded alternatives exist so you can triangulate how the field approaches the same problem.

## How Tracks Map to the Data Layer

Tracks are **hand-curated**, while everything below them is generated. Verification through the build pipeline confirms this split: `scripts/build_readme.py` only renders the paper list between the `GENERATED:RESEARCH-PAPERS` markers — the Start Here track table sits outside those markers and is maintained by hand. The tracks reference papers that live as structured records in `data/papers.json`, where each record carries `tags` (validated against `config/taxonomy.json`) and evidence-backed `facets` (documented in `docs/facets.md`). This gives you three coordinated navigation layers:

```mermaid
flowchart TD
    A["7 Goal-Based Tracks<br/>(hand-curated, README)"] -->|entry points| B["Topic Tags<br/>config/taxonomy.json<br/>20 multi-label topics"]
    B -->|describing<br/>what a paper is about| C["data/papers.json<br/>Schema v2 · 578 papers"]
    C -->|orthogonal search<br/>dimensions| D["Facets<br/>task · modality · perturbation_type<br/>generalization · paper_type"]
    D --> E["Generated Views<br/>README list · catalog UI · landscape map"]
    A -.->|expand via<br/>tag filters| E
```

Sources: [scripts/build_readme.py](/scripts/build_readme.py#L17-L21), [data/README.md](/data/README.md#L8-L20), [docs/facets.md](/docs/facets.md#L1-L16), [docs/architecture.md](/docs/architecture.md#L22-L27)

Reading from a track outward therefore works like this: the track gives you named papers, the tag on each generated list entry (`[Perturbation]`, `[Foundation Model]`, …) tells you which vocabulary bucket it belongs to, and the facets let you slice that bucket by task, modality, or generalization regime in the web catalog. Empty facet arrays are meaningful too — they signal that reviewed evidence did not support a confident fine-grained assignment.

Sources: [docs/facets.md](/docs/facets.md#L3-L5), [docs/facets.md](/docs/facets.md#L65-L67)

## The Recommended Reading Workflow

For a beginner, the intended loop is: commit to one goal, read deeply, then widen the aperture with the interactive tools rather than resuming the flat list.

```mermaid
flowchart LR
    S([Pick ONE track<br/>matching your goal]) --> A[Read the bold entry<br/>end to end]
    A --> B[Skim the alternatives<br/>in the same row]
    B --> C[Open the searchable catalog<br/>filter by that track's tags]
    C --> D{Need the bigger picture?}
    D -->|yes| E[Explore the interactive<br/>landscape map]
    D -->|no| F[Check publication status<br/>of each candidate]
    E --> F
    F --> G([Deep-read shortlist ·<br/>or pick your next track])
```

Sources: [README.md](/README.md#L35-L37), [README.md](/README.md#L75-L77)

The web catalog supports exactly the expansion steps the workflow needs: free-text search, year and published/preprint filters, AND/OR multi-label topic matching, task/modality/perturbation-type/generalization facets, and a stricter documented-correspondence filter for code availability.

Sources: [docs/architecture.md](/docs/architecture.md#L39-L44)

## Track-to-Technology Mapping

Because tags and facets are controlled vocabularies, each track has a precise machine-checkable counterpart. The counts below (from the facet coverage report) show how many papers each `task` facet currently covers — useful for calibrating expectations before you start reading a track.

| Track | Facet `task` counterpart | Coverage (papers) | Facet `modality` typical match |
| --- | --- | --- | --- |
| Predict perturbations | Perturbation Modeling | 281 | Transcriptomics (275) |
| Cellular foundation models | Representation Learning | 223 | Transcriptomics · Multimodal |
| Evaluation & measurement | Evaluation & Measurement · Benchmarking | 94 · 109 | any |
| World models & cell-state transitions | World Modeling · Dynamics | 17 · 58 | any |
| Intervention design | Intervention Design | 50 | Transcriptomics · Chemical/Drug (87) |
| Multimodal & spatial | — (use `modality` facet) | Multimodal 137 · Spatial 97 | Multimodal · Spatial |
| Understand the field | — (use `paper_type: Review`) | 24 | any |

Sources: [docs/facets.md](/docs/facets.md#L20-L47)

Note the deliberate vocabulary split documented in the taxonomy: `Benchmark` is for papers defining a standardized task, leaderboard, or systematic comparison, while `Evaluation & Measurement` is for the scientific question of whether an evaluation protocol itself is sound — PertResolve, for example, legitimately carries both. Do not infer quality from tag density; the taxonomy is *"descriptive, not a quality ranking"*.

Sources: [docs/taxonomy.md](/docs/taxonomy.md#L1-L3), [docs/taxonomy.md](/docs/taxonomy.md#L44-L54)

## Bilingual Track Access

Chinese readers get the identical seven tracks in `README_CN.md` (从这里开始): 理解整体问题 → 预测细胞扰动响应 → 细胞基础模型 → 世界模型与细胞状态转移 → 多模态与空间组学 → 干预设计/逆向设计 → 评价与测量分辨率. The Chinese README is positioned explicitly as a **navigation entry point only** — the full paper directory remains the English README and the online catalog to avoid two drifting long lists; paper titles, venue names, and model names stay in their original form.

Sources: [README_CN.md](/README_CN.md#L38-L50), [README_CN.md](/README_CN.md#L34-L36)

## Where the Track Content Lives (Project Structure)

The files involved in guided reading form a compact, layered surface — everything else in the repository is tooling around them:

```text
README.md            ← Start Here track table (hand-curated) + generated paper list
README_CN.md         ← Chinese track mirror + auto-synced recent-papers digest
data/papers.json     ← Schema v2 source of truth for every paper a track points to
config/taxonomy.json ← the 20-tag vocabulary backing each generated [Tag]
config/facets.json   ← facet vocabulary (task/modality/perturbation_type/...)
docs/taxonomy.md     ← human-readable tag boundary definitions
docs/facets.md       ← facet schema + coverage statistics
docs/catalog.html    ← generated searchable catalog (filter by track's tags)
docs/landscape.html  ← generated interactive research landscape
```

Sources: [data/README.md](/data/README.md#L1-L8), [docs/architecture.md](/docs/architecture.md#L29-L33)

> [!TIP]
> Tracks are the only part of the reading experience you may edit directly in the READMEs. The Research Papers block below the tracks is regenerated by `build_readme.py` — hand edits there are overwritten, which is why the file carries explicit `GENERATED` markers. If you want to propose a new track entry, you actually propose adding/updating the paper in `data/papers.json` (see [Contributing & House Style](4-contributing-and-house-style)), then reference it from the track table.

## Suggested Documentation Progression

This catalog's own documentation mirrors the track philosophy: goal-first, then depth. A proven path for beginners:

1. [Overview](1-overview) — what "virtual cell" means and why this catalog exists
2. [Quick Start](2-quick-start) — run the catalog locally
3. **Guided Reading Tracks** (this page) — choose your research entry point
4. [Virtual Cell Field Primer](19-virtual-cell-field-primer) — biological background for the papers your track surfaces
5. Then branch by goal:
   - Want to *contribute* a paper your track is missing? → [Contributing & House Style](4-contributing-and-house-style)
   - Want to understand *why* a track entry carries certain tags? → [Topic Taxonomy](7-topic-taxonomy) and [Evidence-Backed Facets](8-evidence-backed-facets)
   - Want to go *beyond* the curated 3–5 entries per track? → [Searchable Catalog Web UI](12-searchable-catalog-web-ui) and [Interactive Landscape Map](13-interactive-landscape-map)
   - Curious how tracks and the paper list stay in sync? → [Paper Catalog Schema v2](6-paper-catalog-schema-v2) and [Generators & Bilingual README](10-generators-and-bilingual-readme)

## Caveats Every Reader Should Internalize

Three ground rules keep track-based reading honest. **First**, tracks are entry points, not rankings — the README repeats this in both languages, and the taxonomy reinforces it ("descriptive, not a quality ranking"). **Second**, always verify publication status in the full catalog: several bold or alternative entries are preprints, and the generated list distinguishes `paper` vs `preprint` links per record. **Third**, a tag describes a paper's *scope*, not a verified performance claim — code links additionally go through a `code_status` audit (`paper_linked`, `repository_linked`, `project_match`, …) before they are displayed as verified.

Sources: [README.md](/README.md#L37-L47), [docs/taxonomy.md](/docs/taxonomy.md#L1-L3), [data/README.md](/data/README.md#L26-L30), [docs/taxonomy.md](/docs/taxonomy.md#L29-L40)

With one track chosen and its context understood, you are ready to either start reading the papers themselves or continue into the Deep Dive section of this catalog — the natural next stop is the [Paper Catalog Schema v2](6-paper-catalog-schema-v2) to see exactly what metadata backs each entry you will read.