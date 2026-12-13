
This page is the reference for `data/papers.json` — the single structured source of truth behind every generated artifact in Awesome-Virtual-Cell (README, searchable catalog, landscape map, CSV and BibTeX exports). It covers the document root invariants, the anatomy of a paper record, the controlled vocabularies the record references, the evidence policy encoded inside the schema, the validation contract that gates every change, and the writer contract that automation must honor. Facet *semantics* are covered in depth in [Evidence-Backed Facets](8-evidence-backed-facets); the vocabulary *definitions* live in [Topic Taxonomy](7-topic-taxonomy).

Sources: [data/README.md](/data/README.md#L1-L3), [docs/architecture.md](/docs/architecture.md#L26-L31)

## Why a Schema v2 Exists
The repository follows a **data-first architecture**: `data/papers.json` holds structured metadata only — no Markdown is stored in the data layer, and every human-facing view is regenerated from it. This eliminates the classic Awesome-List failure mode where README, HTML catalog, and exports drift apart after manual edits. The document self-describes its purpose in a root `description` field, and two independent version pins (`schema_version` and `facet_schema_version`) allow the two evolving parts of the model — the record envelope and the facet subsystem — to version separately. The concept map below shows how the catalog document is constrained by three config vocabularies and audited by a receipt ledger:

```mermaid
flowchart TB
    subgraph DOC["data/papers.json — Schema v2"]
        ROOT["Root keys<br/>schema_version = 2<br/>paper_count = 578<br/>facet_schema_version = 1"]
        subgraph PAPER["papers[] — one record per paper"]
            IDENT["id · label · title · year · venue"]
            LIFE["status · doi · paper_url<br/>preprint_url · code_url · links<br/>added_at · updated_at"]
            TOPIC["tags"]
            CODE["code_status · code_sources"]
            FACET["facets · facet_review_basis<br/>facet_sources"]
        end
    end
    TAX["config/taxonomy.json<br/>topic vocabulary"] -->|"nonempty subset, no dups"| TOPIC
    FAC["config/facets.json (v1)<br/>5 dimensions"] -->|"exact key match + value subsets"| FACET
    VP["config/venue_policy.json<br/>venue allowlist"] -->|"published-venue check"| LIFE
    REC["data/curation/*.json<br/>receipt ledger"] -->|"every reviewed id must appear"| IDENT
    VAL["scripts/validate_catalog.py"] -.enforces all invariants.-> DOC
    WR["scripts/auto_update_catalog.py"] -.appends records.-> DOC
    GEN["build_readme / build_catalog<br/>build_exports / build_facets_doc"] -.read only.-> DOC
```

Sources: [data/papers.json](/data/papers.json#L1-L5), [data/README.md](/data/README.md#L19-L19), [docs/architecture.md](/docs/architecture.md#L26-L31)

## Document Root Structure
The JSON document has exactly five root keys. Two are version pins, one is a denormalized count that the validator cross-checks, one is a human-readable mission statement, and one is the record array itself. Note that `facet_schema_version` appears at the *end* of the file (after the papers array) rather than beside `schema_version` at the top — both are equally mandatory:

| Root key | Type | Value | Enforcement |
|---|---|---|---|
| `schema_version` | int | `2` | Hard error if not `2` — validator exits, writer refuses to load |
| `description` | string | Source-of-truth statement | Informational |
| `paper_count` | int | Must equal `len(papers)` (currently `578`) | Hard error on mismatch |
| `papers` | list | All paper records | Per-record validation (below) |
| `facet_schema_version` | int | `1` | Hard error if not `1` |

The `paper_count` check is a deliberate denormalization: it catches merge errors where a script appends records but forgets to update the count.

Sources: [data/papers.json](/data/papers.json#L1-L5), [data/papers.json](/data/papers.json#L26778-L26781), [scripts/validate_catalog.py](/scripts/validate_catalog.py#L24-L26)

## Anatomy of a Paper Record
Every record carries a **hard-required set of 17 fields** (validated with a fail-fast "missing fields" error) plus three **code-attribution fields** that are checked conditionally. The example record `nov26-comm-sis` shows all fields in their canonical form:

| Field | Type | Constraint | Example |
|---|---|---|---|
| `id` | string | Globally unique, slug-style | `"nov26-comm-sis"` |
| `label` | string | Short model/project name | `"CoMM / SIS"` |
| `title` | string | Unique after normalization (lowercase, non-alphanumeric → space) | `"Multimodal cell foundation models require…"` |
| `year` | int | Publication year | `2026` |
| `venue` | string | Must be allowlisted when `status=published`; no "Proceedings of…" prefix | `"Nature Machine Intelligence"` |
| `status` | string | Enum: `published` \| `preprint` | `"published"` |
| `tags` | list | **Nonempty**, subset of `config/taxonomy.json`, no duplicates | `["Foundation Model", "Multimodal", …]` |
| `doi` | string | Unique case-insensitively; published records must not use preprint DOIs | `"10.1038/s42256-026-01328-3"` |
| `paper_url` | string/null | Valid http(s) URL | `"https://doi.org/…"` |
| `preprint_url` | string/null | Valid http(s) URL; required for `status=preprint` (warning if missing) | `null` |
| `code_url` | string/null | Presence governed by `code_status` (see table below) | `"https://github.com/microsoft/cell_synergy"` |
| `links` | list | Auxiliary `{label, url}` objects (datasets, project pages, DeepWiki) | `[]` |
| `added_at` / `updated_at` | string/null | ISO-8601 dates | `"2026-11-22"` / `"2026-11-23"` |
| `code_status` | string | Enum (see below) | `"paper_linked"` |
| `code_sources` | list | Valid http(s) URLs backing the code claim | `["https://www.nature.com/…", "https://github.com/…"]` |
| `tag_review_basis` | string | Evidence basis for tags (not validator-enforced; consumed by CSV/UI) | `"abstract"` |
| `facets` | object | Keys must **exactly match** the 5 facet dimensions; values are subsets of each dimension's vocabulary | `{"task": […], "modality": […], …}` |
| `facet_review_basis` | string | Enum: `abstract` \| `project_documentation` \| `title_and_metadata` \| `unreviewed` | `"abstract"` |
| `facet_sources` | list | Valid http(s) URLs backing facet assignments | `["https://doi.org/10.1038/…"]` |

Sources: [data/papers.json](/data/papers.json#L6-L52), [scripts/validate_catalog.py](/scripts/validate_catalog.py#L10-L10), [data/README.md](/data/README.md#L5-L19)

## Controlled Vocabularies and Enumerations
The schema avoids free-text drift by anchoring three fields to config files and two fields to inline enums. A tag describes the paper's scope, **not** a verified performance claim, and empty `tags` lists are rejected outright.

**`code_status`** is a two-sided contract — the validator enforces that the claimed state and the `code_url` field can never contradict each other:

| State group | Values | `code_url` rule |
|---|---|---|
| Established link | `paper_linked`, `repository_linked`, `project_match` | **Required** — error if absent |
| Unresolved | `not_found`, `related_only`, `release_pending`, `data_only` | **Forbidden** — error if present; auxiliary datasets and pending pages belong under `links` instead |

**`facet_review_basis`** (and its tag-side sibling `tag_review_basis`) distinguishes four evidence tiers: `abstract` (primary), `project_documentation` (secondary), `title_and_metadata` (provisional), and `unreviewed`.

**`facets`** must contain exactly the five dimensions defined in `config/facets.json` — no more, no fewer:

| Dimension | Values | Count |
|---|---|---|
| `task` | Representation Learning, Perturbation Modeling, World Modeling, Dynamics, Gene Regulation, Intervention Design, Evaluation & Measurement, Benchmarking, Scientific Agent, Data Resource, Tooling | 11 |
| `modality` | Transcriptomics, Proteomics, Morphology / Imaging, Spatial, Chromatin / Epigenomics, Sequence, Multimodal | 7 |
| `perturbation_type` | Genetic, Chemical / Drug, Combination | 3 |
| `generalization` | Unseen Perturbation, Unseen Context, Cross-Dataset, Cross-Species, Zero-Shot | 5 |
| `paper_type` | Method, Benchmark, Evaluation, Dataset, Review, Tool | 6 |

The facets file also carries its own `version: 1` and an evidence **policy** string stating that abstracts are primary evidence, project documentation is secondary, and title/metadata-only records do not receive inferred fine-grained perturbation or generalization facets.

Sources: [data/README.md](/data/README.md#L41-L45), [scripts/validate_catalog.py](/scripts/validate_catalog.py#L30-L42), [config/facets.json](/config/facets.json#L2-L62)

## Evidence Policy Encoded in the Schema
The most distinctive feature of Schema v2 is that curation *policy* is machine-checkable rather than prose-only. Three rules convert the facets policy into hard constraints:

**Rule 1 — Provisional records cannot carry fine-grained facets.** If `facet_review_basis` is `title_and_metadata`, the validator rejects any nonempty `perturbation_type` or `generalization` list. This directly encodes the policy line in `config/facets.json` — you cannot claim "Cross-Species" generalization from a title alone.

**Rule 2 — Every facet claim needs sources.** `facet_sources` must be a list of well-formed URLs (scheme http/https with a netloc), so each facet assignment is traceable to reviewed evidence.

**Rule 3 — Every reviewed paper needs a curation receipt.** Each record `id` must appear in `data/curation/2026-09-26.json`. A reviewed record (`facet_review_basis` ≠ `unreviewed`) missing its receipt is a hard **error**; only `unreviewed` records (fresh automation output) downgrade to a **warning**. This makes the receipt ledger a completeness gate, not decoration.

> [!TIP]
> Notice the validator enforces `facet_review_basis` as a required enum but does **not** validate `tag_review_basis` at all — the tag-side basis is a consumer-facing convention (exported to CSV, rendered in the UI), while the facet-side basis is load-bearing for the provisional-facet rule. When extending the schema, know which side of this asymmetry your new field falls on.

Sources: [scripts/validate_catalog.py](/scripts/validate_catalog.py#L36-L38), [scripts/validate_catalog.py](/scripts/validate_catalog.py#L54-L54), [config/facets.json](/config/facets.json#L3-L3), [data/README.md](/data/README.md#L47-L48)

## The Validation Contract
`scripts/validate_catalog.py` is the single gate every change must pass (wired into CI — see [Validation & CI Gates](11-validation-and-ci-gates)). It fails fast on version pins, then runs per-record checks, then three corpus-level uniqueness sweeps:

```mermaid
flowchart TD
    A[Load papers.json] --> B{"schema_version == 2?<br/>facet_schema_version == 1?"}
    B -->|no| X1[Hard error]
    B -->|yes| C{"paper_count == len papers?"}
    C -->|no| X1
    C -->|yes| D[Per-record checks]
    D --> D1["17 required fields present"]
    D1 --> D2["status ∈ published/preprint"]
    D2 --> D3["tags: nonempty ⊆ taxonomy, unique"]
    D3 --> D4["facet keys == 5 dimensions<br/>values ⊆ vocabulary, unique"]
    D4 --> D5["facet basis enum + sources valid URLs"]
    D5 --> D6["title_and_metadata →<br/>no perturbation_type / generalization"]
    D6 --> D7["code_status ↔ code_url consistency"]
    D7 --> D8["URL + ISO-date formats"]
    D8 --> D9["Venue policy + DOI origin rules"]
    D9 --> E["Uniqueness sweeps:<br/>id · normalized title · lowercase DOI"]
    E --> F{"Any errors?"}
    F -->|yes| G["print errors, exit 1"]
    F -->|no| H["print summary + warnings, exit 0"]
```

The **venue/DOI origin rules** deserve attention because they encode inclusion policy directly into record structure: a `published` record whose venue is a preprint server (bioRxiv, medRxiv, arXiv, Research Square, ChemRxiv, SSRN) is an error; a `published` venue must appear in `config/venue_policy.json`'s allowlists (or carry the configured report suffix); and a published record whose DOI matches preprint patterns (bioRxiv `10.1101/…`, Research Square, arXiv `10.48550/…`) is an error — the DOI must move to `preprint_url`. Note the regex deliberately excludes `10.1101/gr.*` so Genome Research DOIs are not misclassified. Finally, warnings flag inverted cases (preprint status with a non-preprint venue) and style issues ("Proceedings of…" prefixes should become short venue names).

Sources: [scripts/validate_catalog.py](/scripts/validate_catalog.py#L9-L19), [scripts/validate_catalog.py](/scripts/validate_catalog.py#L27-L38), [scripts/validate_catalog.py](/scripts/validate_catalog.py#L48-L60), [scripts/validate_catalog.py](/scripts/validate_catalog.py#L61-L65), [docs/updates.md](/docs/updates.md#L10-L10)

## Curation Receipts: The Audit Ledger
Provenance lives in dated sidecar files under `data/curation/`, which preserve *before/after* decisions rather than only final state. The receipt format pairs one record per paper `id`:

| Receipt field | Purpose |
|---|---|
| `id`, `reviewed_at` | Join key back to `papers.json` + audit date |
| `old_tags` → `tags` | Before/after topic assignment |
| `tag_basis`, `tag_rationale` | Evidence tier + one-line justification |
| `sources` | URLs actually inspected (Europe PMC API calls, README deep links) |
| `old_code_url` → `code_url`, `code_status` | Before/after code-link decision |
| `code_sources`, `code_note` | Supporting URLs + explicit caveat (e.g., "no matching public implementation established… does not mean that no code exists") |
| `repository_http_status`, `repository_readme_status` | Raw HTTP evidence from link checks |

The second receipt file, `data/curation/code-audit-2026-09-28.json`, follows a stricter self-documenting format with its own `schema_version: 1`, a `source_commit` pinning the exact tree audited, a `not_claimed` list stating what the audit did *not* establish, and a `summary` block with decision counts (36 code additions, 3 pending-release, 5 rejected candidates, …) plus HTTP status histograms. Records there use a `before`/`after`/`discovery_or_access_check` triple instead of flat fields. This ledger design is why the validator can demand receipts: negative code findings are recorded with the same rigor as positive ones.

Sources: [data/curation/2026-09-26.json](/data/curation/2026-09-26.json#L1-L31), [data/curation/code-audit-2026-09-28.json](/data/curation/code-audit-2026-09-28.json#L1-L44)

## Writer Contract: How Automation Extends the Catalog
`scripts/auto_update_catalog.py` is the canonical writer (see [Weekly Candidate Digest](15-weekly-candidate-digest) for how candidates arrive). Its contract has three parts, visible in the module interaction below: a guarded load, a fixed record template, and a merge that repins both derived fields.

```mermaid
sequenceDiagram
    participant W as auto_update_catalog.py (writer)
    participant D as data/papers.json
    participant V as validate_catalog.py (gate)
    participant G as build_* generators
    participant X as README · catalog · exports
    W->>D: load_catalog() — assert schema_version == 2
    W->>D: candidate_to_record() — emit full 20-field template
    W->>D: merge_records() — prepend, recompute paper_count, repin schema_version
    V->>D: validate all invariants
    V-->>W: exit 1 on any error (blocks the draft PR)
    G->>D: read-only render
    G->>X: regenerate README, catalog.html, CSV, BibTeX
```

The writer's `candidate_to_record()` fills every required field with conservative defaults — it never emits partial records: facets initialize as empty lists for all five dimensions (valid, since the check is exact-key-match plus subset), `tag_review_basis`/`facet_review_basis` are set to `"unreviewed"`, URLs are routed by status (`paper_url` for published, `preprint_url` for preprints, derived from the venue string), and `code_status` starts as `project_match` only when a code link was discovered, otherwise `not_found` with an empty `code_sources`. The merge prepends new records (newest first), recomputes `paper_count`, and re-pins `schema_version = 2` so the count can never silently drift.

> [!TIP]
> The validator rejects empty `tags` lists, while the writer can emit `tags: []` when a candidate arrives without a topic. This means an automated record that skips the topic-assignment step **will** fail the validation gate — by design, the gate forces every record to acquire reviewed topics before it can reach the generated views.

Sources: [scripts/auto_update_catalog.py](/scripts/auto_update_catalog.py#L20-L24), [scripts/auto_update_catalog.py](/scripts/auto_update_catalog.py#L66-L103), [scripts/auto_update_catalog.py](/scripts/auto_update_catalog.py#L106-L112)

## Downstream Consumers
Every generator treats `papers.json` as read-only input (see [Generators & Bilingual README](10-generators-and-bilingual-readme) and [Exports: CSV & BibTeX](18-exports-csv-and-bibtex)). The export module shows exactly which fields are load-bearing downstream — note that `label`, `code_sources`, and `links` are *not* exported to CSV, and facets are flattened from lists to pipe-delimited strings:

| Schema field | CSV representation | BibTeX usage |
|---|---|---|
| `tags`, all 5 facet dimensions | Pipe-joined (`"a\|b\|c"`, empty → `""`) | Not exported |
| `status` | Verbatim | `@article` if `published`, else `@misc` |
| `venue` | Verbatim | `journal` (article) or `howpublished` (misc) |
| `id` | Verbatim | Citation key, sanitized to `[A-Za-z0-9:_-]` |
| `paper_url` / `preprint_url` | Verbatim | `url` field, first non-null wins |
| `title`, `year`, `doi` | Verbatim | Escaped (`\&`, `\%`, `\#`, `\_`, `\\`) |
| `added_at`, `updated_at`, `code_status`, `tag_review_basis`, `facet_review_basis` | Verbatim | Not exported |

This table doubles as a compatibility contract: renaming or removing any exported field breaks `exports/papers.csv`/`papers.bib` consumers even if the JSON itself stays valid — which is why field additions are safe but renames require regenerating and re-checking all views (`build_readme.py --check`, `build_facets_doc.py --check`).

Sources: [scripts/build_exports.py](/scripts/build_exports.py#L5-L13), [scripts/build_exports.py](/scripts/build_exports.py#L18-L28), [docs/architecture.md](/docs/architecture.md#L32-L48)

## Versioning and Evolution
The two-pin design (`schema_version: 2` at the record-envelope level, `facet_schema_version: 1` for the facet subsystem) means a facet-vocabulary change does not bump the whole document schema, and vice versa. The pins are enforced in *three* independent places — the validator (hard error), the writer's loader (refuses to run), and the writer's merge (re-pins on every write) — so no code path can read or produce an unversioned document. For anyone planning a v3 migration, the blast radius is enumerable from this page: the `REQ` set and enum tables in `validate_catalog.py`, the record template in `auto_update_catalog.py`, the CSV field list in `build_exports.py`, and the documented field list in `data/README.md` must move together. History shows the schema evolving through additive curation milestones (receipt ledger on 2026-09-26, evidence-backed facets, the venue allowlist tightening on 2026-10-28) rather than breaking changes — the update log is the authoritative change record.

Sources: [scripts/validate_catalog.py](/scripts/validate_catalog.py#L24-L25), [scripts/auto_update_catalog.py](/scripts/auto_update_catalog.py#L22-L23), [scripts/auto_update_catalog.py](/scripts/auto_update_catalog.py#L111-L111), [docs/updates.md](/docs/updates.md#L1-L11)

## Where to Go Next
To understand *what the vocabularies mean* (rather than how they are enforced), continue to [Topic Taxonomy](7-topic-taxonomy) and [Evidence-Backed Facets](8-evidence-backed-facets). The venue allowlists and challenge data referenced by the validation rules are detailed in [Challenges & Venue Policy Data](9-challenges-and-venue-policy-data). To see how this schema becomes human-readable output, follow the pipeline in [Generators & Bilingual README](10-generators-and-bilingual-readme), then [Validation & CI Gates](11-validation-and-ci-gates) for how the contract above is wired into CI, and [Exports: CSV & BibTeX](18-exports-csv-and-bibtex) for the machine-readable views.