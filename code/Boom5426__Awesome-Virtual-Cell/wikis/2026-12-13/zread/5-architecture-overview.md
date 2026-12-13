

This page maps the moving parts of **Awesome-Virtual-Cell** and traces how a single structured data file becomes a bilingual README, a searchable web catalog, an interactive landscape map, and CSV/BibTeX exports. We focus on layer boundaries, control flow, and the invariants that hold the system together — implementation specifics are delegated to the deep-dive pages that follow. The repository's own architecture doc describes the design as a separation of **content, discovery, rendering, validation, and delivery**.

Sources: [docs/architecture.md](docs/architecture.md#L1-L9), [README.md](README.md#L1-L12)

## The Governing Principle: One Source of Truth, Many Generated Views

The entire system is organized around a single non-negotiable rule: `data/papers.json` (Schema v2) is the structured source of truth for research papers, while `README.md`, `docs/catalog.html`, `docs/index.html`, and the root `index.html` are **generated views** that must never be hand-edited for content. Machine-written regions in the README are fenced with `<!-- GENERATED:...:START/END -->` comment markers, so a rebuild surgically replaces them while preserving hand-written prose elsewhere. Domain policy (topic taxonomy, facet dimensions, venue allowlists) also lives as data in `config/*.json`, which means validators and generators consume the *same* definitions rather than each carrying a private copy.

```mermaid
flowchart LR
    subgraph DISCOVERY["Discovery"]
        SC["Literature Scout<br/>/ Contributors"]
        PW["publication_watcher.py"]
        CD["candidate_digest.py"]
    end
    subgraph POLICY["Policy Gate"]
        VP["config/venue_policy.json"]
        REC["data/curation/ receipts"]
    end
    subgraph DATA["Data Layer"]
        PJ[("data/papers.json<br/>Schema v2")]
        CJ[("data/challenges.json")]
    end
    subgraph GEN["Generation"]
        BR["build_readme.py"]
        BC["build_catalog.py"]
        BL["build_landscape.py"]
        BE["build_exports.py"]
    end
    subgraph VAL["Validation"]
        VC["validate_catalog.py"]
        T["tests/ suite"]
    end
    subgraph DELIVERY["Delivery"]
        RM["README / README_CN"]
        UI["index.html → GitHub Pages"]
        EXP["exports/*.csv · *.bib"]
    end

    CD -.->|digest issue<br/>never edits| SC
    SC -->|curated records| PJ
    PW -->|upgrade proposals<br/>via draft PR| PJ
    VP --> PW
    VP --> VC
    REC --> VC
    PJ --> BR & BC & BL & BE
    CJ --> BR
    BR --> RM
    BC --> UI
    BL --> UI
    BE --> EXP
    VC -->|exit 1 blocks| GEN
```

<CgxTip>Never edit the paper sections of `README.md` directly — the next `build_readme.py` run will silently overwrite everything between the `GENERATED:RESEARCH-PAPERS` markers. The only correct mutation path is editing `data/papers.json`, then rebuilding and validating.

Sources: [docs/architecture.md](docs/architecture.md#L11-L16), [scripts/build_readme.py](scripts/build_readme.py#L12-L21), [data/papers.json](data/papers.json#L2-L4)

## Layer-by-Layer Summary

Each layer has a crisp contract with its neighbors: discovery proposes, policy gates, data persists, generation renders, validation blocks, delivery publishes. This table is the mental model to keep while reading the codebase:

| Layer | Responsibility | Key Artifacts | Interaction Style |
| --- | --- | --- | --- |
| **Policy** | Encode inclusion rules as data | `config/taxonomy.json`, `facets.json`, `venue_policy.json`, `digest.json` | Consumed by both generators and validators |
| **Discovery** | Find candidates and upgrades | `scripts/publication_watcher.py`, `scripts/candidate_digest.py`, `skills/` | Proposes; never bypasses policy |
| **Data** | Persist structured truth | `data/papers.json`, `data/challenges.json`, `data/curation/*.json` | Single write target |
| **Generation** | Render views from data | `build_readme.py`, `build_catalog.py`, `build_landscape.py`, `build_exports.py`, `build_facets_doc.py` | Read-only over data; fail-fast on schema |
| **Validation** | Enforce contracts | `scripts/validate_catalog.py`, `tests/` | Exit code 1 blocks CI on any error |
| **Delivery** | Publish to humans | GitHub Pages, `exports/` | Rebuilt atomically from data |

Sources: [docs/architecture.md](docs/architecture.md#L3-L9), [docs/architecture.md](docs/architecture.md#L18-L30)

## The Data Layer: Schema v2 Records

Every paper is a flat JSON object with 17 mandatory fields, plus evidence-provenance fields that make curation decisions auditable. The validator hard-fails if `schema_version` is not `2`, if `facet_schema_version` is not `1`, or if the declared `paper_count` drifts from the actual array length — cheap consistency checks that catch truncated edits early.

| Field | Purpose | Enforced Constraint |
| --- | --- | --- |
| `id`, `label`, `title`, `year`, `venue` | Identity and citation metadata | Unique across `id`, normalized `title`, and `doi` |
| `status` | `published` or `preprint` | Preprint-server venues cannot be `published` |
| `tags` | Topic labels | Subset of `config/taxonomy.json` tags, no duplicates |
| `doi`, `paper_url`, `preprint_url`, `code_url` | Canonical links | Well-formed HTTP(S) URLs; preprint DOIs banned on published records |
| `code_status`, `code_sources` | Code-availability evidence | `code_url` presence/absence must match status value |
| `facets`, `facet_review_basis`, `facet_sources` | Evidence-backed classification | Keys/values must match `config/facets.json` exactly; sources must be verifiable URLs |
| `added_at`, `updated_at` | Change tracking | ISO dates |

A representative record shows the shape in practice — note how `facet_sources` cites the DOI that justifies the classification:

Sources: [scripts/validate_catalog.py](scripts/validate_catalog.py#L9-L12), [scripts/validate_catalog.py](scripts/validate_catalog.py#L22-L24), [data/papers.json](data/papers.json#L5-L46), [data/papers.json](data/papers.json#L37-L46)

Alongside the papers catalog, `data/challenges.json` drives the Live challenges table (rendered into the README's News section with staleness warnings), and `data/curation/2026-09-26.json` stores **curation receipts** — the validator requires every record with a non-`unreviewed` `facet_review_basis` to have a matching receipt ID, converting provenance from a convention into a machine-checked gate.

Sources: [scripts/validate_catalog.py](scripts/validate_catalog.py#L12-L19), [scripts/validate_catalog.py](scripts/validate_catalog.py#L57-L58), [docs/architecture.md](docs/architecture.md#L58-L61)

## The Configuration Layer: Policy as Data

Configuration files are not documentation — they are executable constraints. The validator loads taxonomy, facets, and venue policy at startup and rejects any record that violates them; the discovery scripts load the same files to avoid proposing out-of-policy content in the first place.

| Config File | Encodes | Primary Consumers |
| --- | --- | --- |
| `config/taxonomy.json` | Allowed topic tags | `validate_catalog.py`, README/taxonomy docs |
| `config/facets.json` | Facet dimensions and legal values | `validate_catalog.py`, `build_facets_doc.py`, catalog UI |
| `config/venue_policy.json` | `published_venues`, `other_venues`, technical-report suffix rule | `validate_catalog.py`, `publication_watcher.py`, `candidate_digest.py` |
| `config/digest.json` | Query strings, keyword patterns, score thresholds, 7-day window | `candidate_digest.py` |
| `config/auto_update_rules.json` | Rules for the manual-dispatch Crossref updater | `auto_update_catalog.py` |
| `config/landscape.json` | Groupings for the interactive map | `build_landscape.py` |

The venue policy deserves special attention: a record with `status=published` must name a venue from the allowlist (Nature-family journals, Cell-family, major ML conferences like NeurIPS/ICML/ICLR/CVPR) or a first-party technical report ending in `" Technical Report"` — ordinary journals are explicitly excluded by policy.

Sources: [scripts/validate_catalog.py](scripts/validate_catalog.py#L16-L19), [config/venue_policy.json](config/venue_policy.json#L2-L7), [config/digest.json](config/digest.json#L3-L6), [docs/architecture.md](docs/architecture.md#L58-L59)

## The Generation Layer: One Build, Four Views

Generators are deliberately thin: each reads `data/papers.json`, applies its rendering strategy, and writes its target — with a fail-fast schema gate at the top of every entry point. The searchable catalog uses **template injection**: `build_catalog.py` reads `docs/catalog.template.html`, verifies the `__PAPERS_JSON__` placeholder exists, serializes the papers array into it, and writes the result to three locations at once (`docs/catalog.html`, `docs/index.html`, and the root `index.html`) so the GitHub Pages homepage lands directly in the search UI.

The README generator maintains *three* generated regions in two languages — English research papers, English live challenges, and a recent-papers block in `README_CN.md` — identified by their `GENERATED` marker pairs. Its `render_entry` function is the single source of Markdown formatting logic: bold label, backticked topic tags, title, venue/year, then paper/preprint/code links, with GitHub star badges attached for repos.

```mermaid
flowchart TD
    PJ["data/papers.json"] --> BR["build_readme.py"]
    PJ --> BC["build_catalog.py"]
    PJ --> BL["build_landscape.py"]
    PJ --> BE["build_exports.py"]
    CJ["data/challenges.json"] --> BR
    TPL["docs/catalog.template.html"] --> BC
    BR -->|"replaces GENERATED markers"| RM["README.md + README_CN.md"]
    BC -->|"injects papers JSON"| I3["index.html<br/>docs/index.html<br/>docs/catalog.html"]
    BL --> LS["docs/landscape.html"]
    BE --> EX["exports/papers.csv + papers.bib"]
```

Idempotency checks (`build_readme.py --check`, `build_facets_doc.py --check`) verify that committed views match what a fresh render would produce — a guard against hand-edits leaking into generated regions.

Sources: [scripts/build_catalog.py](scripts/build_catalog.py#L5-L22), [scripts/build_catalog.py](scripts/build_catalog.py#L24-L35), [scripts/build_readme.py](scripts/build_readme.py#L26-L31), [scripts/build_readme.py](scripts/build_readme.py#L38-L50), [docs/architecture.md](docs/architecture.md#L18-L30), [docs/architecture.md](docs/architecture.md#L74-L76)

## The Validation Layer: The Contract Enforcer

`scripts/validate_catalog.py` is a compact (~66-line) but dense gate that every change must pass. It classifies failures into **errors** (block the build, exit code 1) and **warnings** (informational), and its checks fall into six categories:

| Check Category | Examples | Severity |
| --- | --- | --- |
| **Schema integrity** | `schema_version=2`, `facet_schema_version=1`, `paper_count` consistency | Error |
| **Vocabulary** | Tags ⊆ taxonomy; facet values ⊆ declared values; no duplicate tags | Error |
| **Provenance** | `facet_review_basis` ∈ {abstract, project_documentation, title_and_metadata, unreviewed}; URLs valid; curation receipt present | Error/Warn |
| **Provisional-data rule** | Records reviewed only on `title_and_metadata` may not carry `perturbation_type` or `generalization` facets | Error |
| **Publication integrity** | Published venue ∈ venue policy; no preprint DOIs on published records; preprint-server venue ≠ published status | Error |
| **Uniqueness** | No duplicate `id`, normalized title, or lowercase DOI | Error |

The published-venue check is where `config/venue_policy.json` becomes enforcement: any `status=published` record whose venue is absent from the allowlist (and isn't a technical report) is rejected outright. This is what keeps "578 papers" a *curated* count rather than a scrape dump.

<CgxTip>The provisional-facet rule is the system's most interesting constraint: classification facets like `perturbation_type` are only permitted when the reviewer actually read the paper (abstract or documentation basis). This prevents metadata inflation — a common failure mode in crowd-sourced lists — by making evidence *level* part of the schema itself.

Sources: [scripts/validate_catalog.py](scripts/validate_catalog.py#L22-L36), [scripts/validate_catalog.py](scripts/validate_catalog.py#L40-L51), [scripts/validate_catalog.py](scripts/validate_catalog.py#L59-L66), [scripts/validate_catalog.py](scripts/validate_catalog.py#L36-L37)

## The Automation Layer: Human-in-the-Loop by Construction

Automated curation follows one doctrine: **discover → dedupe against catalog → venue policy → update JSON or open digest issue → rebuild views → validate → draft PR**. Both automation tools converge on the same write path as human contributors, and both are deliberately asymmetric in what they may do:

- **`publication_watcher.py`** detects preprint → formal-publication upgrades using five independent sources in strict precedence: Crossref `is-preprint-of` relations, the bioRxiv/medRxiv `published` field, the arXiv `doi` field, NeurIPS/ICML/ICLR/CVPR accepted-paper lists, and a Crossref title search. The multi-source redundancy is empirically motivated — the project's 2026-10-27 audit found Crossref relations caught only 1 of 9 upgrades while conference lists caught the other 8. Findings that violate venue policy, or near-miss titles below the 0.90 similarity bar, are **reported for review and never applied**.
- **`candidate_digest.py`** collects new bioRxiv/arXiv/Europe PMC records, screens them with keyword patterns from `config/digest.json`, and posts a weekly digest issue for human review — its docstring states plainly that it *never edits the catalog*. Even its thresholds are evidence-driven: the score-2 cutoff was chosen because a backtest showed 0.960 recall, while a more sophisticated TF-IDF ranker was rejected after failing a pre-registered 0.90-recall gate.
- **AI skills** (`skills/aivc-curator`, `aivc-literature-scout`, `awesome-builder`) give agents repository-specific judgment — the curator skill, for example, mandates checking for existing entries by title/DOI/acronym before recommending inclusion — but their output still flows through the standard edit-validate-PR path.

```mermaid
flowchart LR
    A["Weekly schedule<br/>(Monday)"] --> PW["publication_watcher.py"]
    A --> CD["candidate_digest.py"]
    PW -->|"5 sources, precedence order"| P{"venue policy<br/>allowlist?"}
    P -->|yes| PR["rolling draft PR"]
    P -->|no| RPT["review report only"]
    CD -->|"dedupe against catalog<br/>+ keyword score ≥ 2"| ISS["digest GitHub issue"]
    ISS --> H["human curator"]
    H --> JSON["edit data/papers.json"]
    PR --> JSON
    JSON --> V["validate_catalog.py"]
    V -->|pass| B["rebuild views"]
    B --> M["merge → GitHub Pages"]
```

Sources: [docs/architecture.md](docs/architecture.md#L49-L59), [scripts/publication_watcher.py](scripts/publication_watcher.py#L1-L9), [scripts/publication_watcher.py](scripts/publication_watcher.py#L26-L56), [scripts/candidate_digest.py](scripts/candidate_digest.py#L2-L24), [config/digest.json](config/digest.json#L3-L4), [skills/aivc-curator/SKILL.md](skills/aivc-curator/SKILL.md#L1-L27)

## Architectural Invariants

Four invariants, each verifiable in code, summarize the design discipline:

1. **Single write path** — whether a change originates from a human contributor, the weekly watcher, or an AI skill, it lands as an edit to `data/papers.json` followed by rebuild + validation + PR. There is no side door around `validate_catalog.py`.
2. **Report-never-apply** — automation that encounters ambiguity or policy violations escalates to humans (digest issues, review reports) rather than guessing. This is stated in both tool docstrings.
3. **Policy as shared data** — taxonomy, facets, and venue rules live in `config/` so generators and validators can never disagree about what the rules are.
4. **Fail-fast generation** — every generator asserts schema version at entry (`Expected data/papers.json schema_version=2`), so a malformed data file halts rendering before producing a corrupted view.

Sources: [docs/architecture.md](docs/architecture.md#L49-L56), [scripts/candidate_digest.py](scripts/candidate_digest.py#L2-L3), [scripts/build_readme.py](scripts/build_readme.py#L26-L28), [scripts/validate_catalog.py](scripts/validate_catalog.py#L22-L24)

## Repository Topology

Reading the directory tree with the layer model in mind makes every directory's role self-evident:

```text
Awesome-Virtual-Cell/
├── config/                  # Policy layer: taxonomy, facets, venue, digest rules
├── data/
│   ├── papers.json          # ★ Single source of truth (Schema v2, 578 papers)
│   ├── challenges.json      # Live-competition table data
│   └── curation/            # Curation receipts (provenance audit trail)
├── scripts/                 # Generation + validation + automation layer
│   ├── build_*.py           #   Rendering: readme, catalog, landscape, exports
│   ├── validate_catalog.py  #   The CI gate
│   ├── publication_watcher.py / candidate_digest.py   # Discovery
│   └── auto_update_*.py     # Manual-dispatch updaters
├── skills/                  # AI curation skills (agent judgment, same write path)
├── tests/                   # Per-module pytest coverage of the above
├── docs/                    # Generated web views + templates + deep-dive docs
├── exports/                 # Generated CSV / BibTeX
├── index.html               # Generated: GitHub Pages entry → catalog UI
├── README.md / README_CN.md # Generated regions + hand-written prose
└── CONTRIBUTING.md
```

Sources: [docs/architecture.md](docs/architecture.md#L11-L16), [docs/architecture.md](docs/architecture.md#L66-L68)

## Where to Go Next

You now have the map; the deep-dive chapters cover each territory in detail. For the data contract, continue to [Paper Catalog Schema v2](6-paper-catalog-schema-v2), then [Topic Taxonomy](7-topic-taxonomy) and [Evidence-Backed Facets](8-evidence-backed-facets) to understand the vocabulary layers. For the tooling, [Generators & Bilingual README](10-generators-and-bilingual-readme) and [Validation & CI Gates](11-validation-and-ci-gates) expand the build mechanics, while [Publication Watcher Sources](14-publication-watcher-sources), [Weekly Candidate Digest](15-weekly-candidate-digest), and [AI Curation Skills](17-ai-curation-skills) detail the automation layer introduced above. If you arrived here directly, [Overview](1-overview) and [Quick Start](2-quick-start) provide the field context that motivated these architectural choices.
