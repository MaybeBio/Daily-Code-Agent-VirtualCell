

Every rendered artifact in this repository — the README, the bilingual index, the searchable catalog, the landscape map, and the CSV/BibTeX exports — is derived from a single structured source, `data/papers.json`. The validation system exists to make drift between structured data and rendered views impossible, and to reject catalog records that violate the curation contract before they reach `main`. It does this with three cooperating layers: an offline data validator, byte-identical rebuild gates, and a behavior-pinning test suite, all orchestrated by one GitHub Actions workflow.

Sources: [automation.md](docs/automation.md#L5-L9), [catalog-ci.yml](.github/workflows/catalog-ci.yml#L75-L107)

## The Three-Layer Defense Model

The design principle is that **no single check is trusted alone**. The static validator (`validate_catalog.py`) enforces the data contract on `data/papers.json` itself; the sync gates prove that every generated view was rebuilt from the current data; and the test suite pins specific editorial decisions — which tags certain papers carry, which code links exist, how the shipped JavaScript filters — so a silent regression cannot pass. All three layers run offline: no test depends on network state, which makes failures reproducible.

```mermaid
flowchart LR
    subgraph SRC["Single source of truth"]
        DATA["data/papers.json"]
        CONFIG["config/*.json<br/>taxonomy · facets · venue_policy"]
        RECEIPTS["data/curation/*.json"]
    end
    subgraph L1["Layer 1 · Static validation"]
        VAL["scripts/validate_catalog.py"]
    end
    subgraph L2["Layer 2 · Sync gates"]
        RC["build_readme.py --check"]
        FC["build_facets_doc.py --check"]
        DIFF["diff -u after rebuild<br/>exports · catalog · landscape"]
    end
    subgraph L3["Layer 3 · Behavior pins"]
        PY["python -m unittest discover"]
        NODE["node tests/test_catalog_ui.cjs"]
    end
    DATA --> VAL
    CONFIG --> VAL
    RECEIPTS --> VAL
    DATA --> RC
    DATA --> FC
    DATA --> DIFF
    DATA --> PY
    DATA --> NODE
```

Sources: [validate_catalog.py](scripts/validate_catalog.py#L9-L23), [catalog-ci.yml](.github/workflows/catalog-ci.yml#L75-L107)

## Layer 1: The Catalog Validator

`scripts/validate_catalog.py` is a dependency-free, single-file Python script that loads `data/papers.json` plus three config files (`taxonomy.json`, `facets.json`, `venue_policy.json`) and the curation receipt file. It first checks document-level invariants — `schema_version` must be exactly `2`, `facet_schema_version` exactly `1`, and the declared `paper_count` must match the actual array length — then walks every record and finally sweeps for global duplicates. It prints a summary line (`Catalog: N papers | E errors | W warnings`) and **returns exit code 1 only if errors exist**.

Sources: [validate_catalog.py](scripts/validate_catalog.py#L20-L26), [validate_catalog.py](scripts/validate_catalog.py#L61-L64)

The per-record rules fall into distinct invariant groups:

| Invariant group | What is enforced | Severity |
| --- | --- | --- |
| Schema headers | `schema_version=2`, `facet_schema_version=1`, `paper_count` matches | error |
| Required fields | all 17 fields present (`id`…`facet_sources`) | error |
| Status & topics | `status` ∈ {`published`, `preprint`}; tags non-empty, subset of `taxonomy.json`, no duplicates | error |
| Facet contract | facet keys equal `facets.json` dimensions; values are valid subsets without duplicates | error |
| Evidence basis | `facet_review_basis` ∈ {`abstract`, `project_documentation`, `title_and_metadata`, `unreviewed`}; sources are valid URLs | error |
| Provisional facets | `title_and_metadata` basis forbids non-empty `perturbation_type` / `generalization` | error |
| Code provenance | `code_status` ∈ linked-states ⇒ `code_url` required; `code_status` ∈ unresolved-states ⇒ `code_url` forbidden; `code_sources` valid URLs | error |
| URLs & dates | `paper_url`/`preprint_url`/`code_url` use http(s) with a host; `added_at`/`updated_at` are ISO dates; `links` is a list | error |
| Venue policy | published venue must be in `config/venue_policy.json` (or end in the ` Technical Report` suffix); preprint-server venues and preprint DOI prefixes are rejected on `published` records | error |
| Curation receipt | every reviewed record must have an entry in the receipt file | error (`unreviewed` basis → warning) |
| Global uniqueness | duplicate `id`s, duplicate normalized titles, duplicate lowercased DOIs | error |
| Soft signals | preprint without a preprint URL; preprint with a non-preprint venue; venue starting with "Proceedings of" | warning |

Sources: [validate_catalog.py](scripts/validate_catalog.py#L10-L12), [validate_catalog.py](scripts/validate_catalog.py#L27-L54), [validate_catalog.py](scripts/validate_catalog.py#L55-L60)

The venue-policy rules are worth reading closely because they encode the inclusion policy *in code*. The validator maintains a regex of preprint DOI prefixes (bioRxiv/medRxiv `10.1101/…`, Research Square, arXiv `10.48550/arxiv.`) and a set of preprint-server venue names. A record with `status=published` fails if its venue is a preprint server, if its venue is missing from the allowlist in `config/venue_policy.json`, or if its `doi` matches a preprint prefix — the DOI must then live in `preprint_url` instead. This makes the quality bar from [CONTRIBUTING.md](CONTRIBUTING.md#L24) mechanically enforceable rather than a review-time judgment call.

Sources: [validate_catalog.py](scripts/validate_catalog.py#L11), [validate_catalog.py](scripts/validate_catalog.py#L49-L52), [CONTRIBUTING.md](CONTRIBUTING.md#L24), [automation.md](docs/automation.md#L11-L13)

The **curation receipt gate** ties catalog records to the evidence trail. The validator hardcodes `RECEIPTS = data/curation/2026-09-26.json` and requires every record's `id` to appear among the receipt file's `records`. A reviewed record missing its receipt is a hard error; only records marked `facet_review_basis: "unreviewed"` get a warning instead. The same gate also suppresses fine-grained facets for `title_and_metadata` reviews — provisional entries cannot claim `perturbation_type` or `generalization` values they were never evidence-reviewed for.

> [!TIP]
> Warnings never fail CI — the validator's exit code is `1 if err else 0` ([validate_catalog.py#L61-L64](scripts/validate_catalog.py#L61-L64)). If a PR is blocked, search the log for lines starting with `ERROR:`, not `WARN:`.

Sources: [validate_catalog.py](scripts/validate_catalog.py#L12), [validate_catalog.py](scripts/validate_catalog.py#L38), [validate_catalog.py](scripts/validate_catalog.py#L54), [CONTRIBUTING.md](CONTRIBUTING.md#L42)

## Layer 2: Byte-Identical Rebuild Gates

The second layer answers a different question: not *"is the data valid?"* but *"were the generated views rebuilt from it?"* There are two mechanisms. Generator scripts that accept a `--check` flag (README, facet documentation) re-render their output in memory and compare it against the on-disk file, exiting `1` with a concrete fix hint such as `README.md is out of date. Run: python scripts/build_readme.py`. All other generated views use the shell pattern *copy current → rebuild → `diff -u`*: any single-byte divergence between the committed artifact and a fresh rebuild fails the step.

Sources: [build_readme.py](scripts/build_readme.py#L193-L219), [catalog-ci.yml](.github/workflows/catalog-ci.yml#L85-L107)

| Gate | Command | A failure means |
| --- | --- | --- |
| Structured validation | `python scripts/validate_catalog.py` | a record violates the catalog contract |
| README sync | `python scripts/build_readme.py --check` | the generated Research Papers / Live Challenges block was hand-edited |
| Facet doc sync | `python scripts/build_facets_doc.py --check` | `docs/facets.md` counts are stale relative to the catalog |
| Export identity | rebuild + `diff -u exports/papers.csv` and `papers.bib` | committed exports don't match current data |
| Landscape identity | rebuild + `diff -u landscape.html` (root and `docs/`) | stale landscape map |
| Catalog identity | rebuild + `diff -u docs/catalog.html`, `docs/index.html`, `index.html` | stale searchable catalog |

Sources: [catalog-ci.yml](.github/workflows/catalog-ci.yml#L75-L107)

Byte-identity is what turns the repository's rule — *"commit the structured data and all generated views together"* — into something CI can prove. A contributor cannot change `papers.json` and forget the catalog page: the rebuild produces different bytes than what's committed, and the `diff -u` output in the Actions log shows exactly which artifact drifted. Note the defense is layered here too: the unit tests independently re-assert byte identity (`test_landscape.py` compares `render()` output to both committed landscape files, and the Node test asserts all three catalog HTML files are identical), so even a broken CI step wouldn't let divergence through.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L43), [test_landscape.py](tests/test_landscape.py#L6-L11), [test_catalog_ui.cjs](tests/test_catalog_ui.cjs#L36)

## Layer 3: The Behavior-Pinning Test Suite

The Python suite runs offline via `python -m unittest discover -s tests`, and its docstrings declare that explicitly (`"no external network"`). Beyond generic schema checks, it pins specific editorial decisions so they cannot regress silently: exact tag assignments for contested papers, exact code URLs from the code-audit sweeps, and cross-checks that a Nature/Springer `paper_url` matches the stored DOI. One test deserves special attention — `test_validator_rejects_unlisted_venue` in `test_venue_policy.py` **tests the validator itself**: it copies the catalog into a temp file, poisons one published record's venue with `Cells` (an excluded venue), swaps the module-level `DATA` path, runs `validate_catalog.main()`, and asserts both exit code `1` and the exact error message.

Sources: [test_venue_policy.py](tests/test_venue_policy.py#L26-L39), [test_code_metadata.py](tests/test_code_metadata.py#L1-L2), [test_curation.py](tests/test_curation.py#L119-L129)

| Test file | Focus | Notable pins |
| --- | --- | --- |
| `test_curation.py` | tags, receipts, facets, labels, DOI↔URL cross-checks | rendered README shows every paper with year anchors and no `<details>`; facet doc counts equal catalog counts; label uniqueness |
| `test_venue_policy.py` | allowlist invariants + negative validator test | `Cells` venue must fail validation with the exact message; excluded venues stay disjoint from allowed ones; removed records keep receipts |
| `test_code_metadata.py` | `code_status`↔`code_url` invariants | dated audit file internally consistent; pinned code URLs per sweep (`scFMBench`, `GPS`, …) |
| `test_challenges.py` | Live Challenges block sync | block in README byte-equals `render_challenges()`; staleness warnings for passed milestones and old `checked_on` dates |
| `test_landscape.py` | landscape config & render | every configured child tag exists in the taxonomy; rendered bytes equal both committed files |
| `test_catalog_ui.cjs` | shipped JavaScript behavior | see below |

The remaining files — `test_candidate_digest.py`, `test_publication_watcher.py`, `test_auto_update_readme.py`, `test_readme_cn.py` — accompany the curation automation covered in [Weekly Candidate Digest](15-weekly-candidate-digest), [Publication Watcher Sources](14-publication-watcher-sources) and [Generators & Bilingual README](10-generators-and-bilingual-readme).

Sources: [test_curation.py](tests/test_curation.py#L17-L62), [test_code_metadata.py](tests/test_code_metadata.py#L9-L31), [test_challenges.py](tests/test_challenges.py#L16-L39)

`tests/test_catalog_ui.cjs` is the most unusual piece: it is a **browser-independent smoke test of the exact JavaScript shipped inside the generated catalog**. It loads `index.html`, extracts the `<script>` block, and executes it inside a Node `vm` sandbox with mock DOM elements, then drives real filter interactions against the real data. It verifies filter AND/OR semantics (`?tag=Perturbation&tag=Multimodal` narrows; switching to `any` widens), facet-driven filtering, code-status filter semantics, the CSV/BibTeX export row counts, and a security property — `link("bad","javascript:alert(1)")` must return an empty string, blocking XSS through data-supplied URLs. Generating a catalog page without updating this test leaves the shipped behavior unpinned.

> [!TIP]
> The Node UI test duplicates two CI byte-checks (three-file catalog identity at [test_catalog_ui.cjs#L36](tests/test_catalog_ui.cjs#L36), landscape identity inside `test_landscape.py`). If you ever relax a `diff -u` gate, the tests still catch divergence — by design, the gates overlap on purpose.

Sources: [test_catalog_ui.cjs](tests/test_catalog_ui.cjs#L1-L35), [test_catalog_ui.cjs](tests/test_catalog_ui.cjs#L36-L49)

## CI Workflow Orchestration

`.github/workflows/catalog-ci.yml` ("Validate Catalog") runs on both `push` and `pull_request`, but only when relevant paths change — the two trigger blocks carry identical path filters covering `data/**`, `config/**`, all generator/validator scripts, every generated view, `tests/**`, and the workflow file itself. Editing prose docs like `docs/architecture.md` therefore skips this workflow entirely. Two hygiene settings matter: `concurrency` cancels in-progress runs on the same ref, and `permissions: contents: read` grants the job a read-only token, so this workflow physically cannot mutate the repository — consistent with the repo's rule that *automation proposes, a maintainer decides*.

Sources: [catalog-ci.yml](.github/workflows/catalog-ci.yml#L4-L58), [catalog-ci.yml](.github/workflows/catalog-ci.yml#L60-L65), [automation.md](docs/automation.md#L3)

The single `catalog` job on `ubuntu-latest` with Python 3.11 orders its eight steps cheap-first: static validation and the two `--check` flags run before the test suites, and the three rebuild-and-diff steps run last. Each step is also the *remediation instruction* — a failure names the exact command to run locally, because the CI commands are identical to the local pre-flight commands below.

| # | Step | Command |
| --- | --- | --- |
| 1 | Structured validation | `python scripts/validate_catalog.py` |
| 2 | README sync | `python scripts/build_readme.py --check` |
| 3 | Facet doc sync | `python scripts/build_facets_doc.py --check` |
| 4 | Unit tests | `python -m unittest discover -s tests` |
| 5 | UI smoke tests | `node tests/test_catalog_ui.cjs` |
| 6 | Export identity | copy → `build_exports.py` → `diff -u` |
| 7 | Landscape identity | copy → `build_landscape.py` → `diff -u` |
| 8 | Catalog identity | copy → `build_catalog.py` → `diff -u` ×3 |

Sources: [catalog-ci.yml](.github/workflows/catalog-ci.yml#L67-L107)

## Local Pre-Flight Workflow

Because CI runs exactly the commands a contributor runs, the fastest path to a green PR is the documented local sequence: validate the data, add a curation receipt for every new paper, rebuild all five generated views, then run both test suites — and commit the data together with its regenerated views in one commit. The full loop:

```mermaid
flowchart TB
    A["Edit data/papers.json<br/>(never the rendered README block)"] --> B["python scripts/validate_catalog.py"]
    B -->|errors| A
    B -->|clean| C["Add a curation receipt per new paper<br/>to data/curation/2026-09-26.json"]
    C --> D["Rebuild all views:<br/>build_readme · build_catalog ·<br/>build_landscape · build_exports ·<br/>build_facets_doc"]
    D --> E["python -m unittest discover -s tests"]
    E --> F["node tests/test_catalog_ui.cjs"]
    F --> G["Commit data + generated views<br/>in one complete commit"]
```

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L36-L45), [automation.md](docs/automation.md#L70-L76)

Digest-related scripts must be invoked with `python -m` from the repository root because they import from the `scripts` package, but the five view builders and the validator run directly as scripts — matching the commands in the loop above. If a validation error names a rule you don't recognize (e.g., `missing curation receipt` or `published venue … is not in config/venue_policy.json`), the definitions live in the invariant table above, and the policy itself is documented in [Venue Policy Enforcement](16-venue-policy-enforcement).

Sources: [automation.md](docs/automation.md#L70-L76), [CONTRIBUTING.md](CONTRIBUTING.md#L45)

## What's Next

This page covered *how the catalog is guarded*. To understand *what* the guards read from, continue with [Paper Catalog Schema v2](6-paper-catalog-schema-v2) for the record structure, and [Generators & Bilingual README](10-generators-and-bilingual-readme) for the builders behind the sync gates. To see how new papers arrive before validation, follow the pipeline forward into [Publication Watcher Sources](14-publication-watcher-sources), [Weekly Candidate Digest](15-weekly-candidate-digest), and [Venue Policy Enforcement](16-venue-policy-enforcement). For what the validated data renders into, see [Searchable Catalog Web UI](12-searchable-catalog-web-ui) and [Interactive Landscape Map](13-interactive-landscape-map).
