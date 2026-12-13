

This page introduces **Awesome-Virtual-Cell** to first-time visitors: what the project is, what lives inside the repository, and how its "one source of truth" architecture ties data, generators, automation, and web views together. By the end, you should know exactly where to look next — whether your goal is reading the literature, contributing a paper, or understanding the build pipeline.

## What Is Awesome Virtual Cell?

Awesome Virtual Cell is a curated collection of **papers, datasets, benchmarks, and community resources for AI-powered virtual cell research** — models that simulate or predict cellular behavior computationally. The catalog is organized around five research themes: Virtual Cells, Foundation Models, Perturbation Modeling, Multimodal & Spatial modeling, and Intervention Design. Unlike a generic "list of AI biology papers," every entry must make an explicit, defensible connection to virtual cell research.

Sources: [README.md](/README.md#L1-L15)

The repository is far more than a static Markdown list. It ships a **bilingual README** (English and Simplified Chinese), a **searchable web catalog** with combined filtering, and an **interactive research landscape map**, all published via GitHub Pages. The current build tracks **578 papers** (428 from 2026, 123 from 2025, 27 from 2024), each tagged with a controlled topic vocabulary. A "Live challenges" table in the News section also tracks active community competitions, and a dated update log records every catalog change.

Sources: [README.md](/README.md#L17-L30), [README.md](/README.md#L50-L66), [README.md](/README.md#L68-L77)

## The Core Idea: One Source of Truth, Many Generated Views

The single most important architectural concept in this repository is the separation of **content** (what is curated) from **rendering** (how it is displayed). Version 2 of the project explicitly separates content, discovery, rendering, validation, and delivery. The file `data/papers.json` — conforming to **Schema v2** — is the structured source of truth for research papers. Every human-facing artifact is *generated* from it: the README paper blocks, the searchable web catalog, the landscape map, the CSV/BibTeX exports, and the facet documentation.

Sources: [docs/architecture.md](/docs/architecture.md#L1-L4), [docs/architecture.md](/docs/architecture.md#L26-L31), [data/README.md](/data/README.md#L5-L19)

Each paper record in `data/papers.json` carries structured metadata only: a stable `id`, `label`, `title`, `year`, `venue`, publication `status` (`published` or `preprint`), `tags`, DOI and URL fields, `code_status` with `code_sources` evidence, and **evidence-backed facets** with their review basis. Crucially, Markdown is *never* stored in the data layer — meaning you should never hand-edit the generated "Research Papers" block in the README, because your change would be silently overwritten on the next build.

```mermaid
flowchart LR
    A["Contributors &amp; AI Scout"] --> B["Discovery<br/>publication_watcher.py<br/>candidate_digest.py"]
    B --> C[("data/papers.json<br/>Schema v2 · Source of Truth")]
    C --> D["validate_catalog.py"]
    E["config/<br/>taxonomy · facets · venue policy"] --> D
    D --> F["Generators<br/>build_readme · build_catalog<br/>build_landscape · build_exports<br/>build_facets_doc"]
    F --> G["README.md<br/>README_CN.md"]
    F --> H["Searchable Catalog<br/>index.html / docs/catalog.html"]
    F --> I["Landscape Map<br/>docs/landscape.html"]
    F --> J["Exports<br/>papers.csv / papers.bib"]
    H --> K["GitHub Pages<br/>boom5426.github.io/<br/>Awesome-Virtual-Cell"]
```

Sources: [docs/architecture.md](/docs/architecture.md#L5-L24), [data/papers.json](/data/papers.json#L1-L52)

The full pipeline is compact and beginner-friendly: after editing `data/papers.json`, you run one validator and five generators, add a curation receipt, and commit the data together with all regenerated views. Continuous Integration enforces the invariant that generated views are **byte-identical** rebuilds of the committed data — so no view can ever drift out of sync with the catalog.

```bash
python scripts/validate_catalog.py
python scripts/build_readme.py
python scripts/build_catalog.py
python scripts/build_landscape.py
python scripts/build_exports.py
python scripts/build_facets_doc.py
```

Sources: [docs/architecture.md](/docs/architecture.md#L32-L48), [CONTRIBUTING.md](/CONTRIBUTING.md#L32-L47)

> [!TIP]
> Mental shortcut for everything in this repo: `data/` decides *what is true*, `scripts/` decide *how it is rendered*, and `config/` decides *what is allowed*. If a README or HTML file disagrees with `data/papers.json`, the JSON always wins.

## Repository Map

The top-level layout mirrors the architecture cleanly. Here is the structure with its roles:

```
Awesome-Virtual-Cell/
├── data/                  # Source of truth (papers.json, challenges.json, curation receipts)
│   └── curation/          # Dated review receipts — required per paper
├── config/                # Policy & vocabulary (taxonomy, facets, venue policy, digest queries)
├── scripts/               # Validators, generators, watcher, digest
├── docs/                  # Generated web views + architecture & audit documentation
├── exports/               # papers.csv + papers.bib for programmatic reuse
├── skills/                # Repository-specific AI curation skills
├── tests/                 # Python + JS test suites for data and UI behavior
├── README.md              # Human-facing bilingual Awesome List (generated blocks)
└── index.html             # Public homepage → searchable catalog
```

Sources: [docs/architecture.md](/docs/architecture.md#L26-L31), [data/README.md](/data/README.md#L21-L39)

Two directories deserve special attention for newcomers. The `data/curation/` folder holds **dated curation receipts** recording tags, evidence basis, sources, and code status per paper — the validator *rejects* any reviewed paper that lacks one, which is how the catalog maintains its audit trail. The `skills/` folder contains three repository-specific AI skills (`aivc-curator`, `aivc-literature-scout`, `awesome-builder`) that encode this project's exact inclusion rules and house style, so AI-assisted curation follows the same standards as human reviewers.

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L42-L43), [data/README.md](/data/README.md#L45-L47), [skills/aivc-curator/SKILL.md](/skills/aivc-curator/SKILL.md#L1-L10)

## The Configuration Layer

Policy lives in code, not in tribal knowledge. Seven declarative config files define the catalog's vocabulary, evidence standards, and acceptance rules — change a file once, and the validator, watcher, and digest all follow the new policy.

| Config file | Role | Key detail |
| --- | --- | --- |
| `config/taxonomy.json` | Controlled vocabulary of **20 topic tags** (e.g., `Virtual Cell`, `Perturbation`, `Foundation Model`) | Each tag carries a strict definition of what qualifies — and what does not |
| `config/facets.json` | **5 evidence-backed facet dimensions**: task, modality, perturbation type, generalization, paper type | Abstracts are primary evidence; title-only records get no inferred facets |
| `config/venue_policy.json` | **Venue allowlist** for published papers | Validator rejects published records from venues not on the list |
| `config/digest.json` | Query sources and keyword patterns for the weekly candidate digest | Keyword screen scored +2 per title pattern, +1 abstract, −3 without a cell term |
| `config/auto_update_rules.json` | Rules for the legacy Crossref auto-updater | Manual dispatch only |
| `data/challenges.json` | Live competitions rendered into the README News table | Rows go stale after 14 days without a milestone |

Sources: [config/taxonomy.json](/config/taxonomy.json#L1-L25), [config/facets.json](/config/facets.json#L1-L64), [docs/automation.md](/docs/automation.md#L13), [data/challenges.json](/data/challenges.json#L1-L6)

## Automation at a Glance

The project's automation philosophy is stated in one line: **"Automation proposes, a maintainer decides"** — no workflow pushes to `main` or adds a paper on its own. Every automated finding lands in a draft PR or a digest issue for human review, and everything funnels through the same validation path as manual edits.

Sources: [docs/automation.md](/docs/automation.md#L3-L9)

Three workflows cover the automation surface. The Weekly Curation job runs every Monday at 04:00 UTC and produces two outputs: a **single rolling draft PR** with publication upgrades, and a **ranked digest issue** of new candidates. The Validate Catalog job runs on every push and PR. A legacy Crossref updater remains available but only via manual dispatch.

| Workflow | Trigger | Output |
| --- | --- | --- |
| Weekly Curation | Mondays 04:00 UTC or manual | Rolling draft PR + digest issue with ranked candidates |
| Validate Catalog | Every push & PR | Validation, tests, byte-identical rebuild check of all generated views |
| Auto Update (legacy) | Manual dispatch only | Crossref discovery as a draft PR |

Sources: [docs/automation.md](/docs/automation.md#L7-L9)

Under the hood, the **publication watcher** scans every preprint in the catalog for formal publication across five ranked sources — Crossref relations, the bioRxiv API, the arXiv API, accepted-paper lists from NeurIPS/ICML/ICLR/CVPR (title similarity ≥ 0.90), and a Crossref title search. The **candidate digest** then screens new bioRxiv/arXiv/Europe PMC records with a keyword score and surfaces those scoring 2+ into the weekly issue. The keyword screen was chosen deliberately: a backtest over 13,439 candidate records showed no learned ranker met the 90%-recall target any better than the transparent keyword rules.

Sources: [docs/automation.md](/docs/automation.md#L17-L35), [docs/automation.md](/docs/automation.md#L37-L60)

## The Quality & Evidence Model

For a beginner contributor, three rules define the quality bar. First, **venue gating**: published papers must come from a venue listed in `config/venue_policy.json`, and preprints must present a new method compared against baselines, a new dataset, or a benchmark. Second, **CI enforcement**: the pipeline rejects duplicate titles or DOIs, malformed metadata, preprint DOIs on published records, missing curation receipts, and any out-of-sync generated view. Third, **evidence-backed metadata**: every tag and facet carries a review basis and source links, and `code_status` distinguishes verified code correspondence (e.g., `paper_linked`) from weaker states that must not populate `code_url`.

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L22-L29), [CONTRIBUTING.md](/CONTRIBUTING.md#L45), [data/README.md](/data/README.md#L41-L48)

## Key Takeaways

Awesome Virtual Cell is best understood as a **data product with a curation pipeline**, not a hand-maintained link list. `data/papers.json` is the single source of truth; six Python scripts regenerate every human-facing view; declarative config files encode taxonomy, facets, and venue policy; weekly automation proposes candidates through draft PRs and digest issues; and CI guarantees the views never drift from the data. This design means contributors edit one JSON record and the entire ecosystem — bilingual README, searchable web catalog, landscape map, CSV, and BibTeX — updates together, provably and atomically.

Sources: [docs/architecture.md](/docs/architecture.md#L1-L4), [docs/architecture.md](/docs/architecture.md#L75-L83), [CONTRIBUTING.md](/CONTRIBUTING.md#L32-L47)

> [!TIP]
> For local preview of the web catalog, no build tooling is required: run `python -m http.server 8000` from the repo root and open `http://localhost:8000/docs/` — the generated HTML views are self-contained static files.

## Where to Go Next

Recommended progression through this documentation catalog:

1. **[Quick Start](2-quick-start)** — clone, validate, and preview the catalog locally with copy-paste commands.
2. **[Guided Reading Tracks](3-guided-reading-tracks)** — enter the literature through curated entry points per research goal (perturbation prediction, foundation models, evaluation, and more).
3. **[Contributing & House Style](4-contributing-and-house-style)** — the full submission format, quality bar, and PR conventions before your first contribution.

For the Deep Dive path, continue with **[Architecture Overview](5-architecture-overview)** for pipeline internals, then the data layer in order: **[Paper Catalog Schema v2](6-paper-catalog-schema-v2)**, **[Topic Taxonomy](7-topic-taxonomy)**, **[Evidence-Backed Facets](8-evidence-backed-facets)**, and **[Challenges & Venue Policy Data](9-challenges-and-venue-policy-data)**. To understand how the catalog stays trustworthy, read **[Validation & CI Gates](11-validation-and-ci-gates)**. If you are new to the scientific field itself, start with the **[Virtual Cell Field Primer](19-virtual-cell-field-primer)** before diving into the catalog pages.