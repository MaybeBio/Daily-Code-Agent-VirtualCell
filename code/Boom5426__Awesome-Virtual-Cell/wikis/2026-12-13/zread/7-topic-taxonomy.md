

The Topic Taxonomy is the controlled vocabulary that classifies every paper in the Awesome Virtual Cell catalog. It lives as a flat, multi-label set of 20 tags defined in a single configuration file, enforced at validation time, and consumed by every downstream surface: the GitHub README, the searchable web catalog, and the AI curation skills. This page explains the taxonomy's design principles, its enforcement mechanics, its relationship to the evidence-backed facets system, and the documentation conventions that keep tagging semantically honest.

If you have read [Paper Catalog Schema v2](6-paper-catalog-schema-v2), you already know that each paper record carries a `tags` array. This page covers where those tag values may come from, how invalid tags are blocked, and how the vocabulary differs from the finer-grained facet system documented in [Evidence-Backed Facets](8-evidence-backed-facets).

## Design Principles

The taxonomy is deliberately **flat** — there is no hierarchy, no parent/child relationship between tags. Each entry in `config/taxonomy.json` is a name mapped to a single-sentence scope definition written as a *scope plus exclusion* pair: what the tag covers, followed by what it deliberately does not. For example, `Foundation Model` covers "broadly pretrained, transferable biological models" but explicitly rejects that "a transformer alone is insufficient"; `Agent` covers "autonomous scientific reasoning or tool-using AI systems" while excluding "agent-based biophysical simulation" [taxonomy.json](config/taxonomy.json#L3-L24).

Two semantic rules govern usage. First, tagging is **multi-label**: a paper can match several independent aspects of a user query, so the CoMM/SIS record legitimately carries four tags (`Foundation Model`, `Multimodal`, `Spatial`, `Evaluation & Measurement`) [papers.json](data/papers.json#L13-L18). Second, the vocabulary is **descriptive, not a quality ranking** — tags describe what a paper is about, never how good it is [taxonomy.md](docs/taxonomy.md#L3).

Each paper record also stores a `tag_review_basis` field (e.g., `"abstract"`), recording what evidence the tagging decision was made against [papers.json](data/papers.json#L31-L32).

## The Vocabulary: 20 Tags

The canonical source is `config/taxonomy.json` with `"version": 2`. The table below groups the 20 tags into functional families and preserves each tag's exclusion clause, which is the operative part of the definition:

| Family | Tag | Scope | Exclusion boundary |
| --- | --- | --- | --- |
| Subject anchor | Virtual Cell | Integrated cellular models or perspectives explicitly addressing virtual cells | not every single-cell method |
| Subject anchor | Related | Adjacent molecular, biomedical or general scientific AI | not core cell-state modeling |
| Modeling paradigm | World Model | Cellular transition/simulation world-model formulation, or evaluation of it | — |
| Modeling paradigm | JEPA | Joint-embedding predictive objectives explicitly used or studied | not all self-distillation or contrastive learning |
| Modeling paradigm | Foundation Model | Broadly pretrained, transferable biological models, or studies evaluating them | a transformer alone is insufficient |
| Modeling paradigm | Representation Learning | Reusable learned cell/gene/phenotype embeddings, including non-foundation methods | — |
| Biological scope | Perturbation | Experimental or computational cellular intervention responses (prediction, analysis, evaluation) | — |
| Biological scope | Spatial | Tissue coordinates, neighborhoods, spatial omics, explicit spatial interactions | not generic cell-state geometry |
| Biological scope | Morphology | Microscopy, Cell Painting, image-derived phenotypes, histology, cell shape | — |
| Biological scope | Protein | Protein-level measurements, localization, structure, functional readouts | PPI or protein-sequence priors alone do not qualify |
| Biological scope | Dynamics | Biological time, RNA velocity, trajectories, development, fate | diffusion-model sampling time alone does not qualify |
| Biological scope | Gene Regulation | Regulatory networks, regulatory sequences, TF activity, regulatory-mechanism inference | — |
| Biological scope | Multimodal | Joint modeling/alignment of distinct assays, omics, images, text, chemistry | multiple datasets of one modality alone do not qualify |
| Biological scope | Intervention Design | Selecting or optimizing interventions toward a target state | forward response prediction alone is insufficient |
| System behavior | Agent | Autonomous scientific reasoning or tool-using AI systems | agent-based biophysical simulation alone does not qualify |
| Artifact type | Benchmark | Standardized task, challenge, dataset, leaderboard, systematic comparison | routine model evaluation is insufficient |
| Artifact type | Tool | Reusable analysis, integration, processing or visualization workflow/framework | — |
| Artifact type | Dataset | Primary atlas, dataset, structured biological resource, curated collection | — |
| Artifact type | Review | Reviews, perspectives, position papers, roadmaps, overviews, thesis-level syntheses | — |
| Quality lens | Evaluation & Measurement | Evaluation protocols, metric behavior, ground-truth reliability, confounding, reproducibility, benchmark validity | — |

Sources: [taxonomy.json](config/taxonomy.json#L1-L26), [taxonomy.md](docs/taxonomy.md#L5-L26)

## Architecture: One Source of Truth, Many Consumers

The taxonomy follows a strict unidirectional flow. `config/taxonomy.json` is the single canonical definition; everything else either validates against it, instantiates it in data, renders it, or documents it. The following diagram shows the complete lifecycle — note that the human-readable `docs/taxonomy.md` is a *mirror*, not a machine input:

```mermaid
flowchart LR
    A["config/taxonomy.json<br/>version 2 · 20 tags"] -->|"loads topics set"| B["validate_catalog.py<br/>CI gate"]
    B -->|"rejects: empty,<br/>out-of-vocab, duplicates"| C["data/papers.json<br/>tags[] per record"]
    C --> D["build_readme.py<br/>inline badges · year grouping"]
    C --> E["build_catalog.py<br/>JSON injection into template"]
    E --> F["catalog.template.html<br/>topic filters · AND/OR match"]
    A -.->|"manual mirror +<br/>boundary rules"| G["docs/taxonomy.md<br/>definitions & disambiguation"]
    G -.->|"'Tag definitions' link"| D
    G -.->|"tagging discipline"| H["aivc-curator skill<br/>[Related] placement policy"]
```

The validator reads the taxonomy at startup and builds a set of allowed topic strings; every paper's `tags` array is then checked against that set before any build artifact is produced [validate_catalog.py](scripts/validate_catalog.py#L21).

Sources: [taxonomy.json](config/taxonomy.json#L1-L26), [validate_catalog.py](scripts/validate_catalog.py#L21), [taxonomy.md](docs/taxonomy.md#L1-L54)

## Enforcement: The Validation Gate

Tag membership is machine-enforced, not convention-enforced. The validator applies three constraints to every record, and any violation emits an error that fails the run:

| # | Constraint | Rationale | Failure message |
| --- | --- | --- | --- |
| 1 | `tags` must be non-empty | Every paper must be findable by at least one topic | `bad topics` |
| 2 | `set(tags) ⊆ topics` (vocabulary membership) | No free-text tags may drift into the catalog | `bad topics` |
| 3 | `len(tags) == len(set(tags))` (no duplicates) | Multi-label, but each label at most once | `bad topics` |

The check is a single line that composes all three conditions with set operations [validate_catalog.py](scripts/validate_catalog.py#L30-L32). Because multi-label assignment is expected, the validator never penalizes a paper for having many tags — only for having zero, unknown, or repeated ones.

> [!TIP]
> Notice what the validator does *not* check: semantic correctness. Nothing in code prevents tagging a diffusion model as `Dynamics` — the "diffusion-model sampling time alone does not qualify" exclusion is enforced only by documentation convention and reviewer discipline. The taxonomy's load-bearing logic lives as much in prose as in Python.

Sources: [validate_catalog.py](scripts/validate_catalog.py#L21), [validate_catalog.py](scripts/validate_catalog.py#L27-L33)

## Consumption Surfaces: README vs. Web Catalog

The same `tags[]` data renders differently on each surface, reflecting each medium's browsing model:

| Dimension | GitHub README (`build_readme.py`) | Web Catalog (`catalog.template.html`) |
| --- | --- | --- |
| Role of topics | Inline inline-code badges per entry, e.g. `` `[Foundation Model]` `` | First-class filter axis with dropdown + quick-filter chips |
| Grouping axis | Year (topics are *not* grouping axes) | Topic combination (match **all** or **any** selected) |
| Vocabulary source | Whatever exists in data; definitions via a link to `docs/taxonomy.md` | Derived at runtime from the papers payload itself |
| State persistence | None | URL params: `?tag=X&tag=Y&match=all\|any` |
| Curation logic | Renders all tags uniformly | Hardcodes 7 "quick" topics: Perturbation, Foundation Model, Multimodal, Intervention Design, Evaluation & Measurement, Spatial, Benchmark |

In the README, each rendered entry prefixes the paper's title with its tags as badges, and the section header links readers to the tag definitions page [build_readme.py](scripts/build_readme.py#L43-L49). Papers are grouped under year headings rather than topic headings, keeping the README chronological [build_readme.py](scripts/build_readme.py#L83-L95).

The web catalog takes a different approach worth studying: its topic dropdown options are computed client-side from the papers payload — `[...new Set(PAPERS.flatMap(p=>p.tags||[]))].sort()` — rather than fetched from `taxonomy.json` [catalog.template.html](docs/catalog.template.html#L85-L86). Selected topics accumulate into a set with an AND/OR toggle, are rendered as removable chips, and are serialized into the URL for shareable filtered views [catalog.template.html](docs/catalog.template.html#L58), [catalog.template.html](docs/catalog.template.html#L116-L119).

> [!TIP]
> Because the catalog UI derives its vocabulary from the data instead of the config, a tag defined in `taxonomy.json` but not yet used by any paper will *never* appear in the UI's topic dropdown or in the topic-count statistic. The config file is the source of truth for validity; the data is the source of truth for visibility. When adding a new tag, add it to a paper in the same change — or the UI won't reflect it.

Sources: [build_readme.py](scripts/build_readme.py#L43-L49), [build_readme.py](scripts/build_readme.py#L83-L95), [catalog.template.html](docs/catalog.template.html#L49-L66), [catalog.template.html](docs/catalog.template.html#L85-L99)

## Topics vs. Facets: Two Classification Layers

Every paper record carries **both** a `tags` array and a `facets` object. They are not redundant — they operate at different granularity with different evidence requirements. This is the boundary between this page and [Evidence-Backed Facets](8-evidence-backed-facets):

| Dimension | Topics (`tags`) | Facets (`facets`) |
| --- | --- | --- |
| Structure | Flat, single vocabulary | 5 dimensions: task, modality, perturbation_type, generalization, paper_type |
| Vocabulary size | 20 values | 11 + 7 + 3 + 5 + 6 values per dimension |
| Config file | `config/taxonomy.json` (version 2) | `config/facets.json` (version 1) |
| Evidence basis | `tag_review_basis` (e.g., abstract) | `facet_review_basis` + mandatory `facet_sources` URLs |
| Validation strictness | Membership only | Membership + basis whitelist + inference blocking (title-only records may not receive inferred perturbation/generalization facets) |
| UI role | Primary navigation, quick filters | Collapsed under "Advanced facets" |

The exemplar record shows the layering in practice: tags `["Foundation Model", "Multimodal", "Spatial", "Evaluation & Measurement"]` coexist with `facets.task = ["Representation Learning", "Evaluation & Measurement"]` and `facets.modality = ["Transcriptomics", "Spatial", "Multimodal"]` [papers.json](data/papers.json#L13-L47). Note that facet values intentionally do not mirror topic names — the facet `task` dimension has its own vocabulary (`Perturbation Modeling`, `Scientific Agent`) that differs from the topic list [facets.json](config/facets.json#L5-L15).

```mermaid
flowchart TB
    subgraph R["One paper record in data/papers.json"]
        direction LR
        T["tags[]<br/>coarse layer<br/>20-value flat vocab"]
        F["facets{}<br/>fine layer<br/>5 orthogonal dimensions"]
    end
    TX["config/taxonomy.json"] -->|"constrains"| T
    FX["config/facets.json"] -->|"constrains"| F
    TX -.->|"names overlap<br/>but vocabularies differ"| FX
```

Sources: [papers.json](data/papers.json#L13-L51), [facets.json](config/facets.json#L1-L64), [validate_catalog.py](scripts/validate_catalog.py#L33-L37)

## Tagging Discipline: Governance by Convention

Because validation cannot judge semantics, the repository governs tagging through documentation conventions that AI curation skills and human curators are expected to follow. Three rules matter most.

**Do not force tags from names.** The taxonomy doc explicitly warns against tagging "merely because a model name contains 'Agent', 'Spatial', 'Protein', or 'Foundation'", citing concrete counter-examples: veloAgent models spatial cell dynamics but is not an LLM agent; SATURN/UCE/scNET use protein-related priors but are not automatically proteomics methods [taxonomy.md](docs/taxonomy.md#L32).

**Disambiguate Benchmark vs Evaluation & Measurement.** These two tags deliberately co-exist: use `Benchmark` when a paper primarily *defines* a standardized task, and `Evaluation & Measurement` when the scientific question is whether an evaluation protocol or measurement itself is sound. Both may apply — the doc's worked examples show Virtual Cell Challenge receiving only `Benchmark`, while PertResolve, Towards Principled Evaluation, and scContam receive both [taxonomy.md](docs/taxonomy.md#L44-L53).

**Use `[Related]` for credible-but-peripheral papers.** The curation skill defines when an adjacent paper stays inline under the `Related` tag (worth seeing while browsing) versus being demoted to a separate "Related Resources" section (infrastructure, commentary, non-paper artifacts) [aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L71-L86).

The vocabulary itself evolves through audited curation sweeps rather than ad-hoc edits — the doc records that the 2026-09-26 audit extended the catalog with source-checked `Intervention Design` and `Evaluation & Measurement` additions, followed by a second source-checked sweep on 2026-10-02 [taxonomy.md](docs/taxonomy.md#L28-L30). A paper's `tag_review_basis` field preserves *what evidence* justified each tagging decision, closing the loop between vocabulary and provenance [papers.json](data/papers.json#L31-L32).

Sources: [taxonomy.md](docs/taxonomy.md#L28-L32), [taxonomy.md](docs/taxonomy.md#L44-L53), [aivc-curation-rules.md](skills/aivc-curator/references/aivc-curation-rules.md#L71-L86)

## Where to Go Next

The taxonomy sits between the raw schema and the rendering pipeline. Logical continuations from here:

- **[Evidence-Backed Facets](8-evidence-backed-facets)** — the finer-grained sibling layer, with mandatory source URLs and stricter review-basis rules.
- **[Validation & CI Gates](11-validation-and-ci-gates)** — the full validator, of which the topic check is one clause among venue, DOI, and code-status gates.
- **[Searchable Catalog Web UI](12-searchable-catalog-web-ui)** — how the topic AND/OR filtering and URL state sync are implemented in the template.
- **[Generators & Bilingual README](10-generators-and-bilingual-readme)** — how badges and year grouping are rendered, including the Chinese README view.
- **[AI Curation Skills](17-ai-curation-skills)** — the curator skill that applies the tagging discipline rules during ingestion.