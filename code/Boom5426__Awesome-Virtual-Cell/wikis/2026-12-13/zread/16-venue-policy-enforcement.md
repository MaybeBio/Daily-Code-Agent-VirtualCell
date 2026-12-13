

This page explains how Awesome-Virtual-Cell turns a single JSON decision file — `config/venue_policy.json` — into a hard, machine-checked boundary on which published papers may exist in the catalog. The policy is enforced at three independent chokepoints: the **CI validator** (rejects any pull request that introduces a non-allowlisted published venue), the **publication watcher** (never applies an upgrade outside the allowlist), and the **candidate digest** (drops journal articles from unlisted journals before they are ever proposed). Removals are not silent: every deleted record leaves a signed receipt with its full prior review attached. All three consumers read the same file, so a policy change is a one-file edit that propagates everywhere on the next run.

The governing principle is stated in the automation docs: *"Automation proposes, a maintainer decides. No workflow pushes to `main` or adds a paper on its own."* Venue policy is the mechanism that shrinks what a maintainer ever has to review.

Sources: [config/venue_policy.json](/config/venue_policy.json#L1-L5), [scripts/validate_catalog.py](/scripts/validate_catalog.py#L23), [docs/automation.md](/docs/automation.md#L3), [docs/automation.md](/docs/automation.md#L11-L13)

## The Policy as Data

The policy file is deliberately small and self-describing. Its header records the owner decision (`version: 1`, `decided_at: "2026-10-28"`) and the rule in prose: a record with `status=published` must use a venue from `published_venues` or `other_venues`, or be a first-party technical report whose name ends with the configured `report_suffix` (`" Technical Report"`). Papers in ordinary journals — the rule explicitly names MDPI, Frontiers, BMC, Scientific Reports, and Heliyon titles — are excluded. The current decision admits **68** published venues (top ML conferences through flagship bio/medicine journals), **1** other venue (`Stanford University PhD Thesis`), and explicitly lists **10** venues as excluded so that intent is recorded, not just inferred by absence.

| Key | Type | Purpose | Enforcement behavior |
| --- | --- | --- | --- |
| `version` / `decided_at` | provenance | Anchors the policy to owner decision 2026-10-28 | Cited in validator comments and receipts |
| `rule` | prose | Human-readable statement of intent | Documentation only; logic is in code |
| `published_venues` | allowlist (68) | Venues eligible for `status=published` | Positive check: validator + watcher |
| `other_venues` | allowlist (1) | Acceptable non-journal venues (theses) | Merged with `published_venues` everywhere |
| `report_suffix` | `" Technical Report"` | Escape hatch for first-party tech reports | Suffix match (`str.endswith`) in validator and watcher |
| `excluded_venues` | blocklist (10) | Records intent for known-rejected journals | Guarded by a dedicated test; never auto-addable |

The conceptual flow is a single source of truth fanning out to three consumers, with receipts closing the loop for anything removed:

```mermaid
flowchart LR
    P["config/venue_policy.json<br/>(single source of truth)"]
    V["validate_catalog.py<br/>CI gate: error if published venue unlisted"]
    W["publication_watcher.py<br/>triage: upgrades / outside / hints"]
    D["candidate_digest.py<br/>drops journals outside policy"]
    R["data/curation/2026-09-26.json<br/>removal receipts"]
    G["catalog-ci.yml<br/>push + pull request"]
    P --> V
    P --> W
    P --> D
    V --> G
    W -- removes unlisted published records --> R
    R -- "test: 11 removals on 2026-10-28" --> V
```

Note the asymmetry between the two allowlists and the blocklist: `published_venues` and `other_venues` are *additive* and merged at read time everywhere, while `excluded_venues` exists purely to document decisions and to keep an invariant testable — no code path consults it when granting access.

Sources: [config/venue_policy.json](/config/venue_policy.json#L1-L5), [config/venue_policy.json](/config/venue_policy.json#L6-L78), [config/venue_policy.json](/config/venue_policy.json#L79-L91)

## The CI Gate: Validator Checks

The validator enforces venue policy as part of its per-record error pass. It loads the policy once at startup and precomputes the effective allowset as the union of `published_venues` and `other_venues` (annotated `owner decision 2026-10-28`). Then, for each record with `status=published`, three related checks run in sequence, and any failure appends an **error** — which makes `main()` return exit code `1` and fails the `Validate Catalog` workflow on every push and pull request.

The published-venue check (line 50) rejects a record whose venue is neither in the allowset, nor in `PREPRINT_VENUES`, nor terminated by the `report_suffix`, emitting the test-pinned message `published venue 'X' is not in config/venue_policy.json`. Line 49 runs just before it and rejects preprint-server venues (bioRxiv, medRxiv, arXiv, Research Square, ChemRxiv, SSRN) from ever holding `status=published`, and line 51 additionally rejects published records whose DOI matches a preprint-DOI pattern — keeping the preprint DOI preserved in `preprint_url` instead.

| Line | Check | Outcome | Example message |
| --- | --- | --- | --- |
| L49 | `status=published` with a preprint-server venue | Error | `preprint server venue arXiv cannot be status=published` |
| L50 | Published venue not in allowlist and not a technical report | Error | `published venue 'Cells' is not in config/venue_policy.json` |
| L51 | Published record carries a preprint DOI | Error | `published record uses preprint DOI …; keep it in preprint_url` |
| L52 | Preprint record with a non-preprint venue | Warning only | `preprint with venue X` |
| L53 | Venue matching `Proceedings of …` | Warning only | `use a short venue name instead of …` |

> [!TIP]
> The union with `PREPRINT_VENUES` in the line-50 condition looks like a loophole, but it is not: line 49 already rejects every preprint server for `status=published`, so the *net* effect is exactly "allowlisted venue or `<Organization> Technical Report`". The redundancy makes each check independently readable rather than weakening the gate.

The "Proceedings of…" warning (L53) is the stylistic arm of the same policy: the catalog standardizes on short venue names (`KDD`, `ACM BCB`, `NeurIPS`), and the watcher's `VENUE_ALIASES` table performs the same normalization on Crossref container titles before any allowlist comparison, so long-form names can never slip past the gate on a technicality.

Sources: [scripts/validate_catalog.py](/scripts/validate_catalog.py#L23), [scripts/validate_catalog.py](/scripts/validate_catalog.py#L48-L53), [scripts/validate_catalog.py](/scripts/validate_catalog.py#L61-L64), [scripts/publication_watcher.py](/scripts/publication_watcher.py#L55-L66)

## Runtime Enforcement: Watcher Triage

Where the validator is a *post-hoc* gate over committed data, the publication watcher applies the policy *prospectively* — before any upgrade ever touches `data/papers.json`. It loads the identical allowset through `allowed_venues()` (policy file unioned with `other_venues`, plus the report suffix), then routes every detected preprint-to-publication hit into one of three buckets based on the candidate venue.

The decision logic in `collect_proposals` is a strict three-way branch:

```mermaid
flowchart TD
    A["Preprint scanned"] --> B{"Any publication hit?"}
    B -- no --> Z["skip"]
    B -- yes --> C{"Top hit flagged 'hint'?"}
    C -- yes --> H["hints bucket<br/>(arXiv journal_ref, or conference<br/>title 0.75–0.90 similarity)"]
    C -- no --> E{"Venue in allowlist,<br/>or ends with ' Technical Report'?"}
    E -- yes --> P["proposals bucket<br/>→ applied with --apply"]
    E -- no --> O["outside bucket<br/>(never applied)"]
    P --> S["sorted by similarity,<br/>capped at --max-updates (default 10)"]
    H --> M["publication_update_summary.md<br/>+ publication_watch.json"]
    O --> M
    S -- "--apply only" --> U["edit data/papers.json<br/>(status=published)"]
```

| Bucket | Condition | Auto-applied? | Where it surfaces |
| --- | --- | --- | --- |
| **Upgrades** (`proposals`) | Venue in allowlist, or venue ends with `report_suffix` | Yes, with `--apply`, at most `--max-updates` (default 10), highest similarity first | Applied edits + summary's main section |
| **Outside the allowlist** (`outside`) | A publication hit exists, but the venue is unlisted | **Never** | Summary section titled "Published outside the venue allowlist (not applied)" |
| **Review-only hints** (`hints`) | arXiv `journal_ref` string, or conference title with similarity between `HINT_SIMILARITY` (0.75) and `ACCEPT_SIMILARITY` (0.90) | **Never** | Summary section titled "Review-only hints (not applied)" |

The critical design point is that the "outside" bucket is *not an error path* — it is a decision queue. The summary text for that section tells the maintainer exactly what to do: *"Decide whether to remove each record or to add the venue to the policy."* Both the machine-readable `publication_watch.json` report and the human-readable summary count each bucket, so an unlisted-venue hit can never silently vanish; it always reappears at the top of the next weekly digest as an item needing a decision.

> [!TIP]
> The watcher and the validator compare venues *after* alias normalization: the watcher maps Crossref's long container titles ("Advances in Neural Information Processing Systems" → `NeurIPS`) before the allowlist membership test. If you add a venue to the policy, always use the short canonical form, or no fetched hit will ever match it.

Sources: [scripts/publication_watcher.py](/scripts/publication_watcher.py#L123-L125), [scripts/publication_watcher.py](/scripts/publication_watcher.py#L317-L343), [scripts/publication_watcher.py](/scripts/publication_watcher.py#L426-L435), [scripts/publication_watcher.py](/scripts/publication_watcher.py#L443-L448), [docs/automation.md](/docs/automation.md#L27-L35)

## Upstream Filtering: The Candidate Digest

The digest enforces the policy even earlier — at intake, before a candidate is ever scored or listed. Its `venue_allowed()` helper normalizes a Europe PMC journal title (stripping trailing parentheticals, canonicalizing `&` to "and", collapsing whitespace) and looks it up against the policy allowset under the same normalization, so "Nature Methods" and "Nature Methods " resolve identically. Records whose journal maps to nothing in the policy are dropped outright, and the count is reported in the digest header — e.g. *"Dropped N already in the catalog and M in journals outside `config/venue_policy.json`."*

This matters because of volume: the digest pulls roughly 1,700 records a week from bioRxiv, arXiv, and Europe PMC. Filtering at the journal level means the maintainer's weekly review surface contains only preprints (always eligible) and articles from venues the catalog would actually accept. The same policy file thus serves three enforcement layers with three different semantics: hard rejection in CI, deferred human decision in the watcher, and silent bulk drop in the digest.

Sources: [scripts/candidate_digest.py](/scripts/candidate_digest.py#L1-L10), [scripts/candidate_digest.py](/scripts/candidate_digest.py#L74-L81), [scripts/candidate_digest.py](/scripts/candidate_digest.py#L155-L160), [docs/automation.md](/docs/automation.md#L40-L47)

## Removal Receipts: Provenance for Deletions

When the 2026-10-28 owner decision removed papers published in ordinary journals, the deletions were recorded rather than erased. Each removed entry in `data/curation/2026-09-26.json` carries `removed_at` (the decision date), the offending `venue`, `title`, and `doi`, a free-text `reason` (always naming the venue policy and the decision date), and an embedded `receipt` object preserving the record's *entire prior curation review* — tags, rationale, evidence basis, and the source URLs that were inspected. This is audit-grade provenance: nothing about why the paper was originally included or why it was later removed is lost.

A representative entry (one of eleven):

```json
{
  "id": "computational-landscape",
  "removed_at": "2026-10-28",
  "venue": "Journal of Advanced Research",
  "title": "Charting the computational landscape of single-cell genetic perturbation",
  "doi": "10.1016/j.jare.2026.06.012",
  "reason": "Published venue is outside config/venue_policy.json; owner decision 2026-10-28 that papers in ordinary journals are not included.",
  "receipt": { "id": "computational-landscape", "reviewed_at": "2026-09-26", "tags": ["Perturbation", "Review"], ... }
}
```

The embedded receipt's `id` deliberately mirrors the outer `id`, and every receipt's `venue` is drawn from `excluded_venues` — both properties are pinned by tests, so the receipt log and the policy blocklist can never drift apart silently.

Sources: [data/curation/2026-09-26.json](/data/curation/2026-09-26.json#L14791-L14823), [data/curation/2026-09-26.json](/data/curation/2026-09-26.json#L14857-L14890), [tests/test_venue_policy.py](/tests/test_venue_policy.py#L41-L49)

## Invariants Under Test

`tests/test_venue_policy.py` encodes the policy's structural guarantees as a network-free unittest suite, so the invariants are verified on every CI run of the `Validate Catalog` workflow (triggered on push and pull request, alongside byte-identical rebuild checks). The suite reads the real policy, the real catalog, and the real receipt file — no fixtures, no network.

| Test | Invariant | Failure means |
| --- | --- | --- |
| `test_published_venues_are_allowlisted` | Every `status=published` record's venue is in the allowset or ends with the report suffix | A non-allowlisted published paper exists in `data/papers.json` |
| `test_excluded_venues_stay_excluded` | `excluded_venues ∩ (published_venues ∪ other_venues) = ∅`, and spot-checked venues (`BMC Bioinformatics`, `Cells`, `Frontiers in Cell and Developmental Biology`) remain listed | Someone added a blacklisted venue to the allowlist |
| `test_validator_rejects_unlisted_venue` | Mutating a live published paper's venue to `Cells` makes `validate_catalog.main()` return code 1 with the exact policy error message | The CI gate itself broke |
| `test_removed_records_keep_receipts` | Exactly 11 removals dated `2026-10-28`, none still live, each venue in `excluded_venues`, each with a reason and a matching receipt id | The removal audit trail was corrupted |

The third test is the most architecturally interesting: it exercises the validator *in-process* by redirecting its module-level `DATA` path to a temp copy of the catalog with one poisoned venue, asserting both the exit code and the pinned error string. This protects the enforcement mechanism itself against refactoring regressions — the gate cannot be weakened without failing a test that names the exact behavior.

Sources: [tests/test_venue_policy.py](/tests/test_venue_policy.py#L1-L14), [tests/test_venue_policy.py](/tests/test_venue_policy.py#L16-L39), [tests/test_venue_policy.py](/tests/test_venue_policy.py#L41-L49), [docs/automation.md](/docs/automation.md#L6-L9)

## Changing the Policy

The policy's practical payoff is its change model: because the watcher, the validator, the digest, and the tests all load `config/venue_policy.json` at runtime, admitting or rejecting a venue is a one-file edit with no code changes. The documented workflow for the "outside the allowlist" bucket makes this explicit — for each hit, the maintainer either removes the record (leaving a receipt, as on 2026-10-28) or adds the venue to the policy, after which the watcher can upgrade the preprint on its next scheduled run.

```bash
# After editing config/venue_policy.json, verify the invariants locally:
python scripts/validate_catalog.py
python -m unittest tests.test_venue_policy
python scripts/publication_watcher.py            # dry run: triage only, no edits
python scripts/publication_watcher.py --apply    # apply allowlisted upgrades (cap 10)
```

Two constraints to remember: the exclusion invariant test means a venue cannot be simultaneously allowed and excluded, and the validator's short-name convention means the policy must use canonical venue names (never "Proceedings of…" strings), since aliases are normalized only in the watcher, not in the validator's raw comparison. After any resulting change to `data/papers.json`, the standard rebuild-and-validate sequence from the automation docs applies before the change can pass CI.

Sources: [docs/automation.md](/docs/automation.md#L11-L13), [docs/automation.md](/docs/automation.md#L27-L31), [docs/automation.md](/docs/automation.md#L61-L76), [scripts/validate_catalog.py](/scripts/validate_catalog.py#L53)

## Where to Go Next

Venue policy sits at the intersection of the data layer and the automated curation pipeline. To understand where the upgrade candidates come from before policy triage, read [Publication Watcher Sources](14-publication-watcher-sources); to see how policy-filtered candidates reach the maintainer each week, see [Weekly Candidate Digest](15-weekly-candidate-digest). For the validator's full check list beyond venues (topics, facets, code status, duplicates), continue to [Validation & CI Gates](11-validation-and-ci-gates), and for the policy file's role within the broader configuration layer, see [Challenges & Venue Policy Data](9-challenges-and-venue-policy-data).
