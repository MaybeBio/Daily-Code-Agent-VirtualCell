

The Weekly Candidate Digest is the proposal engine of Awesome-Virtual-Cell's automated curation loop. A single script, `scripts/candidate_digest.py`, sweeps bioRxiv, arXiv and Europe PMC for new virtual-cell-relevant papers, subtracts everything the catalog already knows, scores what remains against the keyword screen validated during the October sweeps, and renders a ranked Markdown issue body for a human maintainer. Its defining contract is stated in the module docstring: it "never edits the catalog" — no record it produces ever reaches `data/papers.json` without a human merging a pull request. This page dissects the pipeline end to end: source adapters, filtering, scoring, rendering, configuration, CI scheduling, and the empirical evidence that fixed the listing thresholds.

Sources: [candidate_digest.py](scripts/candidate_digest.py#L1-L10), [automation.md](docs/automation.md#L1-L3)

## Contract: Propose, Never Mutate

The digest sits on the "propose" side of the repository's governing rule — "Automation proposes, a maintainer decides." It is deliberately read-only over catalog state: it reads `data/papers.json` (to know what is already catalogued) and `config/digest.json` (its tuning), and it writes exactly one artifact, `candidate_digest.md`. Contrast this with the publication watcher, which can apply upgrades with `--apply`: the digest has no apply mode at all. Even its output wording reinforces the contract — every issue states that "Nothing here is added automatically" and that inclusion follows the README rules (preprints must be methods compared against baselines, or datasets and benchmarks). This keeps the digest fully composable with the [Validation & CI Gates](11-validation-and-ci-gates) page, which guarantees byte-identical rebuilds of every generated view.

Sources: [automation.md](docs/automation.md#L1-L3), [candidate_digest.py](scripts/candidate_digest.py#L155-L184)

## The Weekly Pipeline

The entire pipeline runs inside `main()` as a linear filter cascade. Three fetchers collect candidate records over a sliding window (default 7 days ending today); a venue gate and two de-duplication stages prune them; `rank()` scores and orders the survivors; and `render()` emits the Markdown issue body. Cross-cutting inputs are pulled in at render time: live-challenge warnings from `data/challenges.json` (via `build_readme`) and undecided items from the publication watcher's `publication_watch.json` report.

```mermaid
flowchart TD
    A[bioRxiv details API<br/>v1 preprints in window] --> D
    B[arXiv API<br/>configured query + window] --> D
    C[Europe PMC REST<br/>SRC:MED, FIRST_PDATE in window] --> V
    D[seen-set de-dup<br/>doi / arxiv / norm title] --> V
    V[Venue policy gate<br/>Europe PMC journals only] --> E
    E[CatalogIndex filter<br/>DOI, arXiv id, fuzzy title] --> R
    R[rank: keyword score ≥ 2<br/>sort score → date → title] --> RD
    RD[render two tiers<br/>kw ≥ 3 detail, kw = 2 titles] --> OUT
    W[publication_watch.json<br/>undecided watcher items] --> RD
    CH[data/challenges.json<br/>live-challenge warnings] --> RD
    OUT[candidate_digest.md → GitHub issue]
```

Each fetcher is individually fault-isolated: a failing source is caught, recorded as a `problems` entry, and the remaining sources still run. Source failures surface both on stdout (`WARN: ...`) and as `WARNING:` blockquotes at the top of the issue, so a partial digest is always visibly partial rather than silently incomplete.

Sources: [candidate_digest.py](scripts/candidate_digest.py#L187-L243), [candidate_digest.py](scripts/candidate_digest.py#L204-L213)

## Source Adapters

Three adapters normalize three heterogeneous APIs into one record shape (`source`, `venue`, `title`, `abstract`, `date`, `doi`, `arxiv`, `url`). Their pagination and rate-limiting strategies differ by API contract:

| Adapter | API | Pagination | Rate limiting | Scope filter |
| --- | --- | --- | --- | --- |
| `fetch_biorxiv` | bioRxiv details API | cursor increments by page size until `total` reached | none required | version **1** only, with DOI |
| `fetch_arxiv` | arXiv Atom API | offset steps of 100, stop below full page | `time.sleep(3)` between requests (arXiv policy) | configured category/keyword query + `submittedDate` window |
| `fetch_europepmc` | Europe PMC REST | `cursorMark` chaining, `pageSize` 500 | none required | configured query + `FIRST_PDATE` window + `SRC:MED` |

All three deduplicate internally by key (bioRxiv and arXiv by DOI/arXiv ID in an `out` dict; Europe PMC appends, relying on the downstream `seen` set). Europe PMC records receive two normalizations worth noting: abstract HTML tags are stripped with a regex, and the trailing period is removed from titles. arXiv requests are hard-capped at 5,000 records (`range(0, 5000, 100)`) — a deliberate safety ceiling, not an API limit.

Sources: [candidate_digest.py](scripts/candidate_digest.py#L84-L99), [candidate_digest.py](scripts/candidate_digest.py#L102-L123), [candidate_digest.py](scripts/candidate_digest.py#L126-L144)

## Filtering: Venue Policy, De-duplication, and the Catalog Index

Filtering happens in three ordered stages inside `main()`. First, **venue policy enforcement**: every Europe PMC record's journal title must map to a catalog venue through `venue_allowed()`, which lower-cases the journal, strips parenthesized suffixes (e.g., "Bioinformatics (Oxford, England)"), normalizes `&` to `and`, and consults both the policy allowlist and `config/digest.json`'s `journal_aliases` (the long PNAS name is aliased to `PNAS`). Unmapped journals increment the `outside_policy` counter and are dropped — the digest and the validator share `config/venue_policy.json`, so a policy change is a single edit (see [Venue Policy Enforcement](16-venue-policy-enforcement)).

Second, **cross-source de-duplication**: the same paper arriving from bioRxiv and Europe PMC collapses because records are keyed by `doi or arxiv or norm(title)` in a `seen` set. Third, **catalog subtraction** via `CatalogIndex`, which pre-computes three lookup sets from `data/papers.json`: all DOIs regex-extracted from `doi`/`paper_url`/`preprint_url` fields, all arXiv IDs, and normalized titles. Its `contains()` check accepts a record on DOI match, arXiv ID match, exact normalized title, *or* a fuzzy title match at `difflib` cutoff 0.9 — the last guard catches retitled versions of already-catalogued preprints.

Sources: [candidate_digest.py](scripts/candidate_digest.py#L215-L231), [candidate_digest.py](scripts/candidate_digest.py#L74-L81), [candidate_digest.py](scripts/candidate_digest.py#L48-L71), [automation.md](docs/automation.md#L11-L13)

## Keyword Scoring and Ranking

Scoring reproduces the manual screen used in the October literature sweeps exactly: `keyword_hits()` awards **+2 per matched pattern found in the title and +1 per pattern found in the abstract**, then subtracts **3 if no cell term** matches `cell_pattern` — a domain anchor that prevents generic ML papers (e.g., "Agent benchmark for code") from riding high-scoring but irrelevant patterns. The 29 regex patterns in `config/digest.json` cover virtual-cell foundations (foundation models, world models), named models (scGPT, Geneformer, UCE…), perturbation biology, spatial omics, benchmarks, and known dataset names (Tahoe, Replogle, Norman, SciPlex, JUMP-CP, RxRx).

Ranking is a two-key sort with a subtle stability trick: kept records are first sorted alphabetically by title, then re-sorted by `(keyword_score, date)` descending. Because Python's sort is stable, that title sort becomes the deterministic tie-breaker for records with equal score and date — the digest is reproducible byte-for-byte across runs. Records below `min_keyword_score` (2) are discarded entirely.

Sources: [candidate_digest.py](scripts/candidate_digest.py#L38-L45), [candidate_digest.py](scripts/candidate_digest.py#L147-L152), [config/digest.json](config/digest.json#L11-L41)

## Digest Rendering: Two-Tier Issue Body

`render()` assembles the issue body in fixed order: header metadata (window, per-source counts, dropped-record counters), `WARNING` blockquotes for source failures, a "Live challenges to re-check" section driven by `build_readme.challenge_warnings` over `data/challenges.json` (linking the digest to [Challenges & Venue Policy Data](9-challenges-and-venue-policy-data)), and a "Publication watcher items needing a decision" section read from `publication_watch.json` (`--watch-report`, defaulting to the watcher's `REPORT` constant) — listing both outside-policy publications and review-only hints that a maintainer must adjudicate (see [Publication Watcher Sources](14-publication-watcher-sources)).

Candidates then split into two tiers by score: records at or above `detail_keyword_score` (3) get numbered entries with a hyperlinked title, venue, date, `kw` score, and an abstract snippet truncated to ~280 characters at a word boundary; records scoring exactly 2 are compressed to title-only bullets. The final safeguard is a hard budget: `ISSUE_LIMIT = 60000` characters (GitHub caps issue bodies at 65,536), with truncation cutting at the last paragraph boundary and appending an explicit "(truncated to fit an issue)" note.

Sources: [candidate_digest.py](scripts/candidate_digest.py#L155-L184), [candidate_digest.py](scripts/candidate_digest.py#L31), [candidate_digest.py](scripts/candidate_digest.py#L167-L173), [automation.md](docs/automation.md#L41-L45)

## Configuration Reference

Every tunable lives in `config/digest.json`; the script itself contains no thresholds. The queries are documented as "the union of those used in the 2026-10-27 literature sweep," making the digest a frozen operationalization of a validated manual process.

| Key | Value | Effect |
| --- | --- | --- |
| `window_days` | `7` | Sliding window `[end − days + 1, end]` for all three sources |
| `min_keyword_score` | `2` | Listing floor — the smallest threshold meeting the 0.90 recall gate (~150 records/week) |
| `detail_keyword_score` | `3` | Tier boundary — snippet-vs-title-only (~66 records/week) |
| `arxiv_query` | keyword OR-chain over `abs:` fields | arXiv API scope (single-cell, virtual cell, Perturb-seq, spatial transcriptomics, …) |
| `europepmc_query` | `TITLE_ABS:` OR-chain | Europe PMC scope, combined with `FIRST_PDATE` and `SRC:MED` |
| `journal_aliases` | PNAS long name → `PNAS` | Europe PMC journal-title normalization before the policy gate |
| `keyword_patterns` | 29 regexes | The October-sweep scoring screen |
| `cell_pattern` | single-cell / scRNA / cell / transcriptom / … | Domain anchor; non-match costs −3 points |

Sources: [config/digest.json](config/digest.json#L1-L7), [config/digest.json](config/digest.json#L8-L42)

## GitHub Actions Schedule and Issue Lifecycle

The digest step is the second half of the `Weekly Curation` workflow, which fires **Mondays at 04:00 UTC** (`cron: "0 4 * * 1"`) and supports manual dispatch with a `days` input (default `"7"`). A `concurrency` group (`weekly-curation`, `cancel-in-progress: false`) serializes runs so a manual dispatch cannot race the scheduled one. Two design details matter for operators: the digest step runs under `if: always()`, so it still executes when the upstream watcher PR step fails; and the issue-publishing step is gated on `hashFiles('candidate_digest.md') != ''`, so an empty output produces no issue.

Issue lifecycle management is entirely shell-driven via `gh`: the `curation-digest` label is force-created, the new issue is posted as "Curation digest YYYY-MM-DD" with the file as body, and every other open issue carrying the label is closed with a "Superseded by \<url\>" comment. The result is a rolling window of exactly one live digest — the issue is the archive, not the repository.

```mermaid
flowchart LR
    M[Monday 04:00 UTC cron<br/>or manual dispatch] --> W[publication_watcher --apply]
    W --> P[draft PR: publication upgrades]
    P -.always.-> B[candidate_digest --days N]
    B --> I[gh issue create<br/>label curation-digest]
    I --> C[close older open digests<br/>Superseded by new issue]
```

Sources: [weekly-curation.yml](.github/workflows/weekly-curation.yml#L8-L26), [weekly-curation.yml](.github/workflows/weekly-curation.yml#L89-L103), [automation.md](docs/automation.md#L47)

## Why Keyword Screening Beat the Learned Ranker

The threshold values are not taste — they are the output of a pre-registered backtest that a learned ranker failed. The evaluation pool was every record the 2026-10-27 sweep pulled for 2026-09-01 → 2026-10-27 not already in the catalog: **13,439 records (~1,700/week)**, with the 124 sweep additions as positives. The gate was **0.90 recall within the top 300**. A TF-IDF logistic-regression ranker over title+abstract reached only 0.694 and was rejected; the depth needed for 90% recall (670–1,203 records) exceeded what a maintainable weekly issue could hold. The keyword screen clears the bar at the much shallower depth of score 2.

| Ranking strategy | Recall in top 40 | top 300 | top 1,000 | Depth for 90% recall |
| --- | --- | --- | --- | --- |
| Keyword screen | 0.218 | 0.677 | 0.952 | 711 (score 2 → 96.0%) |
| TF-IDF logistic regression, titles | 0.202 | 0.565 | 0.871 | 1,203 |
| TF-IDF logistic regression, title + abstract | 0.218 | 0.694 | 0.952 | 670 |

The chosen configuration reads directly off that table: `min_keyword_score = 2` keeps 96.0% of positives (~150 records/week listed), while the detail tier at score 3 retains 87.9% (~66 records/week with snippets). This evidence-first methodology mirrors the repo's broader pattern of measuring before automating — the same discipline that shaped the venue policy (decided 2026-10-28) and the watcher's source precedence.

Sources: [candidate_digest.py](scripts/candidate_digest.py#L5-L9), [automation.md](docs/automation.md#L49-L59)

## Test Coverage Without Network

`tests/test_candidate_digest.py` pins the scoring, filtering and rendering behavior with zero external calls — every fetcher test patches `pw.get_json`/`pw.get_text` with canned pages. For advanced contributors, this suite is the behavioral specification: change a threshold, a pattern, or a tier rule and these tests tell you exactly which documented property broke.

| Test | Property pinned |
| --- | --- |
| `test_rank_keeps_the_threshold_and_orders_by_score_then_date` | Threshold filtering; score → date → title ordering |
| `test_keyword_score_matches_the_sweep_screen` | +2 title / +1 abstract arithmetic; non-cell topic scores below 2 |
| `test_catalog_index_matches_doi_arxiv_and_title` | DOI, arXiv ID, exact and fuzzy (0.9) title matching; negative case |
| `test_venue_mapping_follows_the_policy` | Case-insensitivity, suffix stripping, PNAS alias, policy rejection |
| `test_biorxiv_fetch_pages_and_keeps_first_versions` | Cursor paging; version-2 records excluded |
| `test_europepmc_fetch_follows_cursor` | `cursorMark` chaining; HTML stripping; trailing-period removal |
| `test_arxiv_fetch_parses_one_page` | Atom namespace parsing; ID/title/date extraction |
| `test_render_lists_warnings_watch_items_and_both_tiers` | WARNING lines, watcher section, tier split, abstract-hiding, size truncation |

Sources: [test_candidate_digest.py](tests/test_candidate_digest.py#L1-L11), [test_candidate_digest.py](tests/test_candidate_digest.py#L76-L86)

## Running It by Hand

Because the module imports siblings from the `scripts` package, run it as a module from the repository root — a plain `python scripts/candidate_digest.py` will fail on the package import:

```bash
python -m scripts.candidate_digest --days 7        # writes candidate_digest.md
```

CLI surface: `--end` (ISO date, defaults to today), `--days` (window override), `--watch-report` (defaults to `publication_watch.json`; omitted gracefully if absent), and `--out` (output path, defaults to `candidate_digest.md`). After any change to catalog data, the standard rebuild-and-verify sequence applies before committing. To see the digest's upstream companion and downstream enforcement, continue with [Publication Watcher Sources](14-publication-watcher-sources), [Venue Policy Enforcement](16-venue-policy-enforcement), and [AI Curation Skills](17-ai-curation-skills) — the three sibling pages of the Automated Curation track.
