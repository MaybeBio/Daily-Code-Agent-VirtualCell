

This page documents the external data sources behind `scripts/publication_watcher.py` — the automated curator that scans every preprint in `data/papers.json` for a formal-publication upgrade. It covers the five independent sources and their precedence contract, the shared assertion layer that filters false positives, the batch-context architecture, network resilience, and the three-way classification that decides what may be applied. It complements the operational workflow described in [Architecture Overview](5-architecture-overview); the downstream consumer is covered in [Weekly Candidate Digest](15-weekly-candidate-digest), and the venue allowlist mechanics in [Venue Policy Enforcement](16-venue-policy-enforcement).

Sources: [publication_watcher.py](scripts/publication_watcher.py#L1-L14), [automation.md](docs/automation.md#L15-L35)

## Why No Single Source Suffices

The source list is not arbitrary — it is empirically motivated. In the 2026-10-27 audit, Crossref checks found only **1 of 9** real preprint-to-publication upgrades; the conference accepted-paper lists found the other **8**. Conversely, Crossref is the only source that can detect journal publications of bioRxiv/medRxiv preprints before conferences publish their lists. This complementarity is why the watcher consults five sources and keeps the **first applicable hit** in a fixed precedence order, rather than merging results.

A second empirical lesson shaped *how* conference data is fetched: the watcher scrapes each virtual site's `papers.html` page instead of its orals-posters JSON feed. On 2026-10-28, two regenerations of the NeurIPS 2026 feed each contained a different 62–70% subset of the 9,130 accepted papers, while the papers page listed all of them — so the page, not the API, is the source of truth.

```mermaid
flowchart TD
    A[Preprint record<br/>status=published check] --> B[1. Crossref<br/>is-preprint-of relation]
    B -->|applicable hit| Z[STOP - return single hit]
    B -->|no relation| C[2. bioRxiv / medRxiv<br/>details API published field]
    C -->|applicable hit| Z
    C -->|unpublished| D[3. arXiv API<br/>doi field from batch context]
    D -->|applicable hit| Z
    D -->|no doi| E[4. Conference accepted lists<br/>NeurIPS / ICML / ICLR / CVPR]
    E -->|similarity >= 0.90| Z
    E -->|0.75 - 0.90| H[Collect as hint]
    E -->|miss| F[4b. arXiv journal_ref string]
    F -->|string present| H
    F -->|none| G[5. Crossref title search<br/>similarity >= 0.90]
    G -->|hits found| Z
    G -->|no hits| R[Return collected hints<br/>review-only]
```

Sources: [publication_watcher.py](scripts/publication_watcher.py#L1-L14), [automation.md](docs/automation.md#L17-L25)

## Source Registry: Endpoints and DOI Gates

Each source has a hardcoded endpoint and a DOI-prefix gate that decides which records are eligible for it. The watcher never sends your catalog to these APIs — it only sends DOIs and titles of preprints it already holds.

| Constant | Endpoint / Pattern | Role |
| --- | --- | --- |
| `CROSSREF` | `https://api.crossref.org/works` | DOI resolution and title search |
| `BIORXIV` | `https://api.biorxiv.org/details/{server}/{doi}` | bioRxiv/medRxiv version metadata |
| `ARXIV` | `https://export.arxiv.org/api/query` | Batch Atom feed (50 IDs/request) |
| `PAPERS_PAGE` | `https://{conf}.cc/virtual/{year}/papers.html?filter=titles` | NeurIPS/ICML/ICLR accepted lists |
| `CVF` | `https://openaccess.thecvf.com/CVPR{year}?day=all` | CVPR accepted list |
| `OPENREVIEW_FORUM` | regex over poster-page links | Canonical URL resolution |

Eligibility is driven by two regex gates: `PREPRINT_DOI` recognizes **bioRxiv** (`10.1101/` date-stamped), **medRxiv** (`10.64898/`), **Research Square** (`10.21203/rs.`), and **arXiv** (`10.48550/arxiv.`) DOIs; `BIORXIV_DOI` narrows this to the two CSHL prefixes only. A comment notes that CSHL journals also use `10.1101`, which is why the date-stamp is part of the pattern. Every outbound request carries a self-identifying `User-Agent` header pointing back to the repository.

Sources: [publication_watcher.py](scripts/publication_watcher.py#L33-L66), [publication_watcher.py](scripts/publication_watcher.py#L38-L49)

## The Five Sources in Precedence Order

### 1. Crossref `is-preprint-of` Relations

`linked_publication` is the highest-precedence source because a publisher-declared relation is the strongest available signal. For any preprint DOI matching `PREPRINT_DOI`, it fetches the Crossref record and walks its `relation.is-preprint-of` list; each related DOI is handed to `asserted_publication` under the source tag `crossref-relation`. Critically, this source survives retitling: the assertion only rejects records whose title similarity to the preprint falls below 0.5, so "UniCure: A multi-modal model for predicting personalized cancer therapy response" still matches a preprint titled "…Foundation Model for Predicting Cancer Therapy Response".

Sources: [publication_watcher.py](scripts/publication_watcher.py#L170-L181), [publication_watcher.py](scripts/publication_watcher.py#L157-L167)

### 2. The bioRxiv/medRxiv `published` Field

`biorxiv_publication` handles the common case where the preprint server itself records the journal DOI. It queries the CSHL details API for both servers (`biorxiv`, `medrxiv`), takes the **last row** (the latest preprint version), and reads its `published` field — `"NA"` means not yet published. The resulting journal DOI is resolved via `asserted_publication` and tagged `biorxiv-published`. This source is gated by `BIORXIV_DOI`, so Research Square and arXiv DOIs skip it.

Sources: [publication_watcher.py](scripts/publication_watcher.py#L184-L194)

### 3. The arXiv `doi` Field

arXiv metadata is **not fetched per-preprint** — it is batch-prefetched once per run into the shared `Context`. `arxiv_records` collects every arXiv ID found in the catalog's `preprint_url`/`paper_url` fields (via the `ARXIV_ID` regex), requests them in batches of 50 with a mandatory 3-second sleep between requests (arXiv's published courtesy rate), and parses the Atom feed for the `arxiv:doi` and `arxiv:journal_ref` extension elements. When the batch context holds a DOI for the current preprint, it is asserted under the tag `arxiv-doi`; a `journal_ref` string (e.g. "ICLR 2026 MLGenX workshop") is **never** an upgrade — it becomes a review-only hint tagged `arxiv-journal-ref`.

Sources: [publication_watcher.py](scripts/publication_watcher.py#L202-L215), [publication_watcher.py](scripts/publication_watcher.py#L197-L199)

### 4. Conference Accepted-Paper Lists

`accepted_papers` builds a title-keyed index of accepted papers from **four conferences** — NeurIPS, ICML and ICLR from `{conf}.cc` virtual papers pages, plus CVPR from the CVF open-access site — for the current and previous year. Parsing is deliberately simple regex work over the HTML anchors (`/virtual/{year}/poster|oral/...` and CVF's `<dt class="ptitle">` blocks), with HTML entities unescaped and titles deduplicated by their normalized form (first occurrence wins). A `404` is treated as "this year's list is not published yet" and skipped silently; any other HTTP error propagates as a source-level problem.

Matching happens in `accepted_match`: an exact normalized-title key collision scores 1.0; otherwise `difflib.get_close_matches` runs with cutoff 0.75. A score ≥ 0.90 (`ACCEPT_SIMILARITY`) yields an applicable hit; 0.75–0.90 yields a **near-miss hint**. Accepted-list hits carry `doi: None` (Crossref does not index these proceedings) — the URL is instead refined by `openreview_link`, which fetches the poster page and adopts the OpenReview forum link only when exactly one exists, falling back to the poster page itself. CVF URLs are passed through unchanged.

Sources: [publication_watcher.py](scripts/publication_watcher.py#L218-L245), [publication_watcher.py](scripts/publication_watcher.py#L248-L262), [publication_watcher.py](scripts/publication_watcher.py#L265-L270)

### 5. Crossref Title Search

The fallback `crossref_title_matches` submits the preprint title as `query.title` (rows=8, restricted to the `SELECT` field list) and keeps only items scoring ≥ 0.90, sorted by similarity. Every surviving item passes through `to_candidate`, so preprint-server records and self-DOI matches are excluded before this source can produce a hit tagged `crossref-title`.

Sources: [publication_watcher.py](scripts/publication_watcher.py#L273-L288)

## The Shared Assertion and Normalization Layer

All Crossref-resolved hits funnel through two functions that guard catalog quality. `asserted_publication` resolves a DOI that some external system *asserts* corresponds to the preprint, and applies a deliberately loose 0.5 similarity floor — asserted links may legitimately be retitled. `to_candidate` then applies hard exclusions: no title or container-title, Crossref type `posted-content`, container titles matching `bioRxiv|medRxiv|arXiv|Research Square`, and any candidate whose DOI equals the preprint's own DOI (self-match prevention).

Two normalizers align records with the catalog's house style. `normalize_venue` maps long Crossref proceedings titles to the short venue names used throughout the catalog via the `VENUE_ALIASES` table (e.g. "Proceedings of the 32nd ACM SIGKDD Conference on Knowledge Discovery and Data Mining V.2" → `KDD`, "Advances in Neural Information Processing Systems 38" → `NeurIPS`); unrecognized names pass through unchanged. `year_of` prefers `published-online` over `published-print` over `issued`, because the catalog dates papers by first (online) publication, matching publisher pages.

| Similarity threshold | Applied at | Meaning |
| --- | --- | --- |
| ≥ 0.90 | accepted-list match, Crossref title search | Applicable upgrade candidate |
| 0.75 – 0.90 | accepted-list match only | Near-miss **hint**, never applied |
| ≥ 0.50 | asserted DOI resolution | Retitled publication still accepted |
| < 0.50 | asserted DOI resolution | Unrelated record, rejected |

Sources: [publication_watcher.py](scripts/publication_watcher.py#L137-L167), [publication_watcher.py](scripts/publication_watcher.py#L56-L66), [publication_watcher.py](scripts/publication_watcher.py#L128-L134)

## Orchestration: `candidates_for` and the Batch Context

The pipeline has a deliberate two-tier fetch model. `Context` is a dataclass holding two dicts populated **once per run**: `arxiv` (arXiv ID → metadata) and `accepted` (normalized title → accepted-paper row). `build_context` fetches both; a failed source is appended to a `problems` list and reported as a `WARNING` line in the summary, while the other sources keep running. Per-preprint lookups against these dicts are free; only the Crossref/bioRxiv calls hit the network individually.

```mermaid
flowchart LR
    subgraph once ["Once per run: build_context"]
        A1[arxiv_records<br/>batch Atom feed] --> CTX[Context]
        A2[accepted_papers<br/>4 conference HTML pages] --> CTX
    end
    subgraph per ["Per preprint: candidates_for"]
        CTX --> Q1[Context lookups<br/>arXiv doi / accepted index]
        Q3[linked_publication] --> MERGE[First applicable hit wins<br/>else hints]
        Q4[biorxiv_publication] --> MERGE
        Q1 --> MERGE
        Q5[crossref_title_matches] --> MERGE
    end
    MERGE --> C[collect_proposals<br/>classify + sort + cap]
```

`candidates_for` implements the precedence contract strictly: `linked_publication` and `biorxiv_publication` run first and short-circuit; then the context-backed arXiv DOI check, the accepted-list match (which enriches the hit with its OpenReview forum URL), and arXiv `journal_ref` hints. The final expression `crossref_title_matches(paper) or hints` encodes a subtle rule — **hints are only returned when the Crossref title search finds nothing applicable**; an applicable title-search hit discards accumulated hints entirely.

> [!TIP]
> Hint fallthrough is an anti-noise feature, not an ordering accident: because hints only surface when no source produced an applicable hit, a preprint that upgrades via Crossref never also pollutes the review queue with a stale workshop `journal_ref` or a 0.76-similarity conference near-miss.

Sources: [publication_watcher.py](scripts/publication_watcher.py#L291-L314), [publication_watcher.py](scripts/publication_watcher.py#L69-L74), [publication_watcher.py](scripts/publication_watcher.py#L366-L378)

## Resilience: Retries, Backoff, and Rate Etiquette

`get_text` is the single network chokepoint for all five sources. It retries up to 4 times, but only on `429` and transient `5xx` codes. Backoff policy: a server-supplied `Retry-After` header (in seconds, capped at 120) **takes precedence** over the default exponential schedule (`2^attempt × 2` seconds). The dedicated test proves the precedence: a 503 with `Retry-After: 7` results in exactly one 7-second sleep. This matters operationally — arXiv signals overload with 503 and Crossref with 429, and both expect well-behaved clients.

Sources: [publication_watcher.py](scripts/publication_watcher.py#L100-L116), [test_publication_watcher.py](tests/test_publication_watcher.py#L176-L202)

## Classification: Proposals, Outside-Policy Hits, and Hints

`collect_proposals` scans every record with `status == "preprint"` and routes each top hit into one of three buckets. The venue gate reads `config/venue_policy.json` via `allowed_venues`: a hit is a **proposal** only if its (normalized) venue appears in `published_venues` or `other_venues`, or ends with the policy's `report_suffix` (`" Technical Report"`, enabling first-party technical reports). Anything else lands in `outside` — surfaced for review, never applied. A hit flagged `hint: True` lands in `hints`, likewise never applied. Per-preprint exceptions are counted in `failed` without aborting the run.

| Bucket | Trigger | Automated action | Human decision |
| --- | --- | --- | --- |
| `proposals` | Venue in policy allowlist, no hint flag | Applied with `--apply`, ≤ `--max-updates` (default 10) | Merge the draft PR |
| `outside` | Venue not in allowlist | Reported only | Remove record, or extend policy |
| `hints` | Near-miss title, or arXiv `journal_ref` | Reported only | Manual verification |

Two semantics are worth internalizing. First, sorting by score and capping happens **after** all preprints are scanned — the cap limits output, not coverage, and the test suite pins this behavior with an out-of-order score fixture (a 0.91 hit is dropped, a 0.95 hit is kept). Second, `outside` classification uses the *reported* venue only; the maintainer-facing framing ("remove the record or add the venue to the policy") makes this bucket the policy's feedback loop, which is examined in detail in [Venue Policy Enforcement](16-venue-policy-enforcement).

> [!TIP]
> The scan-all-before-capping invariant means a failure spike in one week cannot silently bias *which* preprints got checked — `watch.scanned` in the summary is always the true denominator, so a high `failed` count immediately degrades trust in that run's negative results.

Sources: [publication_watcher.py](scripts/publication_watcher.py#L317-L343), [publication_watcher.py](scripts/publication_watcher.py#L123-L125), [test_publication_watcher.py](tests/test_publication_watcher.py#L14-L33), [venue_policy.json](config/venue_policy.json#L4-L5)

## Applying an Upgrade and Publishing the Evidence

`apply_update` mutates the catalog record conservatively: the formal title replaces the preprint title only when they differ (normalized comparison), `status` flips to `published`, and venue/year/DOI/paper URL are adopted from the hit. The **preprint provenance is preserved** — the old primary URL moves to `preprint_url` if that field is empty, and `update_links` prunes any `links` entries duplicating the remaining core URLs. Note that for accepted-list hits, `doi` becomes `None` by design: the preprint server's DOI no longer describes the publication, and the poster/forum URL becomes the catalog's primary link.

Every run — applied or dry — writes two artifacts: `publication_update_summary.md`, a human-readable report (scan stats, per-candidate blocks with source tag and similarity, sections for outside-policy hits and hints, plus any source `WARNING`s), and `publication_watch.json`, the structured counterpart whose `accepted_list_sizes` field makes a truncated conference list visible at a glance. In CI, the [Weekly Curation workflow](.github/workflows/weekly-curation.yml) runs the watcher with `--apply --max-updates 10`, rebuilds all generated views, appends the summary to the run page, and folds the result into a **single rolling draft PR** on the fixed branch `auto/publication-watch` — nothing reaches `main` without a human merge.

Sources: [publication_watcher.py](scripts/publication_watcher.py#L351-L363), [publication_watcher.py](scripts/publication_watcher.py#L381-L451), [weekly-curation.yml](.github/workflows/weekly-curation.yml#L36-L88), [automation.md](docs/automation.md#L27-L35)

## Verification: The Test Contract

`tests/test_publication_watcher.py` pins the watcher's behavior contract with all network access mocked through `patch.object(watcher, "get_text"/"get_json")` — the tests exercise parsing, precedence, and classification logic against fixture payloads, never live APIs.

| Test | Contract pinned |
| --- | --- |
| `test_collect_proposals_scans_all_preprints_before_capping` | Cap applies to output after full scan; score ordering |
| `test_collect_proposals_records_failures_without_stopping` | Per-preprint failure isolation via `failed` counter |
| `test_venues_outside_the_policy_are_flagged_not_applied` | `outside` bucket never bleeds into `proposals` |
| `test_hints_are_never_proposals` | Hint flag routes to `hints` exclusively |
| `test_proceedings_titles_are_normalized_to_short_venues` / `test_year_prefers_online_publication` | Venue aliasing; `published-online` precedence |
| `test_apply_update_adopts_formal_title_and_keeps_preprint` | Conservative mutation; `preprint_url` preservation |
| `test_crossref_preprint_relation_is_followed_even_when_retitled` | Source 1 end-to-end with retitle tolerance |
| `test_biorxiv_published_field_is_followed` | Source 2 including multi-version `"NA"` handling |
| `test_accepted_list_match_and_near_miss` | 0.90 / 0.75 boundary behavior of source 4 |
| `test_accepted_papers_reads_papers_pages_and_skips_missing_years` | HTML parsing across all four venues; silent 404 skip |
| `test_accepted_hit_uses_the_poster_pages_openreview_forum` | Forum-link resolution with page-URL fallback |
| `test_get_text_honors_retry_after` | Retry-After beats exponential backoff |
| `test_arxiv_records_parse_doi_and_journal_ref` | Atom feed parsing of both extension fields |

Sources: [test_publication_watcher.py](tests/test_publication_watcher.py#L1-L218)

## Operating the Watcher

| Flag | Default | Effect |
| --- | --- | --- |
| `--apply` | off | Mutate `data/papers.json` with proposals (otherwise dry run) |
| `--max-updates` | 10 | Cap on applied upgrades per run |
| `--data` | `data/papers.json` | Catalog input |
| `--summary` | `publication_update_summary.md` | Markdown report output |
| `--report` | `publication_watch.json` | Structured report output |

Manual invocation follows the pattern in the automation docs: `python scripts/publication_watcher.py` for a dry run, adding `--apply` to mutate. Because an applied run changes `data/papers.json`, the generated views must be rebuilt and validated afterwards — the full sequence lives in [Validation & CI Gates](11-validation-and-ci-gates). The structured `publication_watch.json` report is consumed downstream by the digest pipeline described in [Weekly Candidate Digest](15-weekly-candidate-digest), which surfaces pending `outside` and `hints` decisions to maintainers each Monday.

Sources: [publication_watcher.py](scripts/publication_watcher.py#L395-L402), [automation.md](docs/automation.md#L61-L76)

## Where to Go Next

To see how the watcher's pending decisions reach maintainers, continue to [Weekly Candidate Digest](15-weekly-candidate-digest). To understand why `outside` hits exist and how the allowlist is enforced across the whole pipeline, read [Venue Policy Enforcement](16-venue-policy-enforcement). For the schema fields the watcher mutates (`status`, `doi`, `venue`, `preprint_url`, `updated_at`), see [Paper Catalog Schema v2](6-paper-catalog-schema-v2); for the validation gates that re-check every applied upgrade, see [Validation & CI Gates](11-validation-and-ci-gates).
