

The Awesome-Virtual-Cell catalog answers two distinct questions about every paper: *what is it about* (topics) and *what exactly does the evidence support* (facets). Where topics are coarse biological categories, facets are **orthogonal, controlled-vocabulary search dimensions** — task, modality, perturbation type, generalization regime, and paper type — each grounded in per-paper evidence provenance. This page explains the facet data model, the evidence-tier system that governs which dimensions a paper may carry, the validation gates that enforce both, and how facets flow into generated documentation and the searchable web UI.

## Topics vs. Facets: The Orthogonality Principle

The facet system's design starts from a deliberate separation. Topics (`tags`) describe what a paper is about; facets provide independent axes for filtering — a paper about "Spatial" perturbation modeling can be retrieved by its task (`Perturbation Modeling`), its modality (`Spatial`), or both, without those concepts collapsing into one label. Unlike topics, facets are never keyword-inferred: the governing policy states that **abstracts are primary evidence, substantive project documentation is secondary, and title/metadata-only records do not receive inferred fine-grained perturbation or generalization facets**.

```mermaid
graph LR
    subgraph "One paper, two independent labeling systems"
        P[data/papers.json entry]
        P -->|tags[]| T["Topics<br/>(what it's about)<br/>e.g. Spatial, Perturbation"]
        P -->|facets{}| F["Facets<br/>(5 orthogonal dimensions)<br/>task · modality · perturbation_type<br/>generalization · paper_type"]
    end
    F --> G{"facet_review_basis<br/>evidence tier gate"}
    G -->|abstract| A["All 5 dimensions<br/>assignable"]
    G -->|project_documentation| A
    G -->|title_and_metadata| B["Only task, modality,<br/>paper_type<br/>provisional gate blocks<br/>perturbation_type + generalization"]
```

The five dimensions are versioned as `facet_schema_version: 1` at the catalog root, distinct from the paper catalog's `schema_version: 2` — so the facet vocabulary can evolve independently of the paper record shape.

Sources: [facets.md](docs/facets.md#L1-L7), [facets.json](config/facets.json#L1-L3), [validate_catalog.py](scripts/validate_catalog.py#L24-L25), [papers.json](data/papers.json#L2-L3)

## The Five Facet Dimensions

Each dimension is defined in `config/facets.json` as a controlled vocabulary: papers may carry zero-to-many values per dimension, but only values from this list. Note the asymmetry built into the vocabulary itself — `perturbation_type` and `generalization` are the only dimensions whose descriptions reference *explicit evidence support*, which is precisely why they are the two dimensions blocked for provisional records.

| Dimension | Description | Controlled values |
| --- | --- | --- |
| `task` | Primary scientific/computational tasks | Representation Learning · Perturbation Modeling · World Modeling · Dynamics · Gene Regulation · Intervention Design · Evaluation & Measurement · Benchmarking · Scientific Agent · Data Resource · Tooling |
| `modality` | Biological/readout modalities explicitly supported by reviewed evidence | Transcriptomics · Proteomics · Morphology / Imaging · Spatial · Chromatin / Epigenomics · Sequence · Multimodal |
| `perturbation_type` | Intervention type explicitly supported by abstract/project evidence | Genetic · Chemical / Drug · Combination |
| `generalization` | Generalization regime explicitly supported by abstract/project evidence | Unseen Perturbation · Unseen Context · Cross-Dataset · Cross-Species · Zero-Shot |
| `paper_type` | Study/resource form | Method · Benchmark · Evaluation · Dataset · Review · Tool |

Current coverage across the 578-paper catalog illustrates how the dimensions distribute: `task` is led by Perturbation Modeling (281) and Representation Learning (223); `modality` by Transcriptomics (275) and Multimodal (137); `paper_type` is dominated by Method (380). The rarest assignments are Cross-Species generalization (13) and World Modeling (17).

Sources: [facets.json](config/facets.json#L4-L62), [facets.md](docs/facets.md#L9-L64)

## The Evidence-Tier System

Every paper carries exactly one `facet_review_basis` field, drawn from a closed set: `abstract`, `project_documentation`, `title_and_metadata`, or `unreviewed`. The first three tiers are the real classification — the catalog currently holds **524 abstract-reviewed**, **22 project-documentation-reviewed**, and **32 title/metadata-only provisional** records. The tiers are not decorative metadata: they directly gate which facet dimensions a record may populate.

The provisional gate is the system's sharpest rule: a `title_and_metadata` record that carries any value in `perturbation_type` or `generalization` is a hard validation error (`provisional fine facet`). The rationale is epistemological — a title cannot support claims like "works zero-shot across species," so those fine-grained claims are withheld rather than guessed.

| Evidence tier | Count | Facet privileges | Missing curation receipt |
| --- | --- | --- | --- |
| `abstract` | 524 | All five dimensions | Error (blocks CI) |
| `project_documentation` | 22 | All five dimensions | Error (blocks CI) |
| `title_and_metadata` | 32 | Only `task`, `modality`, `paper_type` | Error (blocks CI) |
| `unreviewed` | transitional | — | Warning only |

Each paper also carries a `facet_sources` array — validated as well-formed HTTP(S) URLs — pointing at the documents (typically the paper DOI) from which the facet assignments were derived. Together with the basis field, this makes every facet assertion auditable back to its evidence.

> [!TIP]
> The evidence tier is shared between topics and facets: `test_curation.py` asserts each paper's `facet_review_basis` equals the `tag_basis` recorded in its curation receipt at `data/curation/2026-09-26.json`. One review pass therefore establishes the evidentiary standing for both labeling systems — a paper can never claim abstract-reviewed facets while carrying title-only topics.

Sources: [validate_catalog.py](scripts/validate_catalog.py#L9-L10), [validate_catalog.py](scripts/validate_catalog.py#L36-L38), [validate_catalog.py](scripts/validate_catalog.py#L54), [facets.md](docs/facets.md#L7), [papers.json](data/papers.json#L48-L51), [2026-09-26.json](data/curation/2026-09-26.json#L1-L4)

## Schema Invariants and Validation Gates

`scripts/validate_catalog.py` enforces the facet contract per paper with four checks, all of which must pass for CI to accept a contribution. The checks are intentionally strict about *shape*: even a paper with no confident facet assignments must still carry all five keys — empty arrays are valid, missing keys are not. This keeps downstream consumers (the UI, the doc generator) free from key-existence branching.

```mermaid
flowchart TD
    V["validate_catalog.py per-paper checks"] --> C1["Facet keys exactly match<br/>the 5 configured dimensions"]
    V --> C2["Every facet value is a list,<br/>subset of config values, no duplicates"]
    V --> C3["facet_review_basis ∈ closed tier set"]
    V --> C4["facet_sources is a list<br/>of well-formed URLs"]
    V --> C5{"basis == title_and_metadata?"}
    C5 -->|yes| C6["perturbation_type and<br/>generalization must be empty"]
    C5 -->|no| C7["OK"]
    C1 & C2 & C3 & C4 & C6 & C7 --> PASS["0 errors required to pass"]
```

The validator also wires facets into the receipt economy: any paper whose `facet_review_basis` is a reviewed tier (not `unreviewed`) but which lacks an entry in `data/curation/2026-09-26.json` fails with an error, while unreviewed papers only warn. This closes the loop — you cannot self-assign an evidence tier without the receipt to back it.

A concrete example from the catalog shows the full facet block in situ: the *CoMM / SIS* record (published, Nature Machine Intelligence) carries abstract-derived `task` values `["Representation Learning", "Evaluation & Measurement"]`, three modality values, and deliberately empty `perturbation_type` / `generalization` arrays — the abstract did not support confident assignments there.

Sources: [validate_catalog.py](scripts/validate_catalog.py#L10), [validate_catalog.py](scripts/validate_catalog.py#L32-L38), [papers.json](data/papers.json#L32-L51), [test_curation.py](tests/test_curation.py#L88-L99)

## The Double-Lock Test Layer

Validation is duplicated — deliberately — in `tests/test_curation.py`, which independently re-derives the same invariants. `test_facets_are_evidence_backed` re-checks the key-completeness, tier-gate, and provisional-block rules directly against the raw JSON, and additionally asserts spot-check ground truths (e.g., *SpeciesFormer* must hold `Cross-Species` generalization, *Pharos* must hold `Combination` perturbation type). A second test, `test_facet_documentation_matches_catalog`, parses the generated `docs/facets.md` and verifies that every documented per-value count equals counts recomputed from `papers.json`.

```mermaid
graph TD
    R["data/curation/2026-09-26.json<br/>(receipts: tag_basis + rationale + sources)"] -->|tier of record| PJ["data/papers.json<br/>facets + facet_review_basis + facet_sources"]
    CFG["config/facets.json<br/>(controlled vocabularies)"] --> V["scripts/validate_catalog.py<br/>schema + tier-gate errors"]
    CFG --> T["tests/test_curation.py<br/>double-lock invariants + spot checks"]
    PJ --> V
    PJ --> T
    R --> T
    PJ --> D["scripts/build_facets_doc.py<br/>renders docs/facets.md"]
    D -->|"--check mode"| S["CI sync gate:<br/>regenerated doc must equal committed doc"]
    PJ --> U["docs/catalog.template.html<br/>Advanced facet filters"]
```

This layering means a facet regression must defeat two independent mechanisms to reach the main branch, and a stale facet doc fails even when the data itself is valid.

Sources: [test_curation.py](tests/test_curation.py#L88-L110), [validate_catalog.py](scripts/validate_catalog.py#L32-L38)

## Documentation-as-Code: The Facet Doc Pipeline

`docs/facets.md` is never hand-edited. `scripts/build_facets_doc.py` renders it from two inputs — the paper catalog and the facet config — producing three sections in a fixed shape: the evidence-basis sentence (with live counts per tier), the dimension table, and per-dimension coverage lists. Coverage entries are sorted by count descending, with config-vocabulary order as the tiebreaker, so the doc's shape is deterministic.

Running `python scripts/build_facets_doc.py --check` re-renders the document in memory and fails with exit code 1 if the committed file differs — the standard CI synchronization gate used across this repository's generators (alongside `build_readme.py --check`, as documented in the build sequence). The final line of the generated doc encodes the epistemic stance of the whole system: **empty facet arrays mean the reviewed evidence did not support a confident assignment** — absence is an evidence-backed statement, not missing data.

Sources: [build_facets_doc.py](scripts/build_facets_doc.py#L16-L46), [build_facets_doc.py](scripts/build_facets_doc.py#L49-L62), [architecture.md](docs/architecture.md#L32-L48), [facets.md](docs/facets.md#L66)

## Downstream Consumption: Facets in the Catalog UI

The searchable catalog is the primary consumer of facet data. `scripts/build_catalog.py` inlines the full papers JSON into `docs/catalog.template.html`, where a compact JavaScript layer builds the facet experience: five dropdowns under an **"Advanced facets"** disclosure — task, modality, perturbation type, generalization, paper type — each populated by deduplicating facet values across all papers at runtime, so the UI vocabulary can never drift from the data.

Facet filtering composes with every other filter (free text, year, status, topics, code availability). Selected facets are **AND-combined** across dimensions; facet values are also flattened into the free-text search haystack, so typing "Zero-Shot" in the search box matches the same way as selecting the dropdown. Facet selections persist as URL query parameters (e.g. `?modality=Spatial&generalization=Zero-Shot`), making filtered views shareable deep links.

| Facet integration point | Mechanism | Reference behavior |
| --- | --- | --- |
| Dropdown population | `facetValues(key)` dedupes all papers' arrays | Always reflects live data |
| Filtering | AND across dimensions, value membership per paper | Composable with topic/status/code filters |
| Free-text search | `Object.values(p.facets).flat()` added to haystack | Facet terms findable without dropdowns |
| URL state | Query params keyed by dimension name | Shareable/refreshable deep links |
| Footer | Links to `docs/facets.md` | Users can inspect vocabulary + evidence basis |

The Research Landscape map, by contrast, is built only from `id`, `label`, `title`, `year`, and `tags` — facets are intentionally not embedded there, keeping the SVG payload lean.

> [!TIP]
> When adding a paper, run the validators in the documented order — `validate_catalog.py` before the builders — because the facet tier-gate is an error-level check: a `title_and_metadata` record with a single `generalization` value will fail CI, and the generated `facets.md` will not reconcile until the tier or the facet is corrected.

Sources: [build_catalog.py](scripts/build_catalog.py#L17-L24), [catalog.template.html](docs/catalog.template.html#L60-L66), [catalog.template.html](docs/catalog.template.html#L87-L88), [catalog.template.html](catalog.template.html#L102-L113), [catalog.template.html](docs/catalog.template.html#L130-L142), [build_landscape.py](scripts/build_landscape.py#L7-L11), [architecture.md](docs/architecture.md#L96-L98)

## Where Facets Sit in the Wider Architecture

Facets are one of three evidence-bearing annotation systems in the data layer, and their lifecycle follows the repository's single write path: manual or automated edits land in `data/papers.json`, all generated views (README, catalog HTML, facets doc, exports) rebuild from it, and the validator plus test suite gate the draft PR. To go deeper on adjacent mechanisms, follow the catalog:

- For the paper record's full field contract (DOI policy, code-status coupling, receipt linkage), see [Paper Catalog Schema v2](6-paper-catalog-schema-v2).
- For the topic vocabulary that facets deliberately do not duplicate, see [Topic Taxonomy](7-topic-taxonomy).
- For how the curation receipts that anchor `facet_review_basis` are produced and audited, see [Weekly Candidate Digest](15-weekly-candidate-digest) and [AI Curation Skills](17-ai-curation-skills).
- For the CI synchronization gates (`--check` modes) that keep `docs/facets.md` honest, see [Validation & CI Gates](11-validation-and-ci-gates).
- For the UI layer that renders the facet dropdowns, see [Searchable Catalog Web UI](12-searchable-catalog-web-ui).
