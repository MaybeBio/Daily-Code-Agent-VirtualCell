# Plan: perturb-seq-peer-review

From `AND.md` (plan-valid draft, 2026-12-15). Not yet approved: the author's blueprint review comes first, and
`/grill-me` locks this plan after it. Each task is files → failing test → minimal implementation → verify → commit.
Paths: `P/` = `projects/perturb-seq-eval/`, `PR/` = `P/paper/peer_review/`. Card answers are approvals rows.

## Phase 1: venue choice and review start (target 2026-12-17)

Resource preconditions: citation-apis

**1.1 Checker skeleton and the lock check**
- Closes: D2
- Blocked by: Q4
- Files: `P/scripts/peer_review/check.py`, `P/tests/test_peer_review.py`, fixtures under `P/tests/fixtures/peer_review/`.
- Test first: the lock check fails on a fixture repo with a change to any locked path against `v0.6.3` (AND.md, reproduction check), passes with none; a `stopped` item 13 days after `raised` fails and 14 days passes, and one on a K5 field fails (T0.1); `check.py all` on an empty `PR/` exits 0.
- Verify: `pytest P/tests/test_peer_review.py`.

**1.2 Venue shortlist rules and data**
- Closes: R3
- Blocked by: 1.1, D1
- Files: `PR/venues.yaml`, `PR/venues.md`, C9 rules T3.1 to T3.5.
- Test first: fixtures with four counting venues, a proof capture with a wrong sha256 or a foreign host, a predatory venue in the shortlist, an unplaced recommended outlet, a double-blind venue without `anonymised_copy_with_public_version: allows`, a venue with `prior_publication: forbids` or `not read`, a `chosen` venue with a `not read` field: each fails (T3.1 to T3.6, T3.4b).
- Data: the five ranked venues and the exclusions from `research/q1-peer-reviewed-venues.md`, each field re-read from the venue's page on the day; unread fields say `not read`; both proof pages captured into `PR/evidence/<slug>/`.
- Verify: `check.py venues` exits 0. Hand-off: the CTO raises K1.

**1.3 Caltech exclusion check**
- Closes: R6
- Blocked by: 1.1
- Files: C9 rules T6.1, T6.2.
- Test first: a `citations.yaml` tracking a second paper fails; a review or change file whose subject is another manuscript fails; a board capture under `PR/evidence/` listing a Caltech member passes; approvals without row 6 fails.

**1.4 Citation collector**
- Closes: R8
- Blocked by: 1.1
- Files: `P/scripts/peer_review/citations.py`, `PR/citations.yaml` (the `tracked` list with every Zenodo and Figshare DOI), C9 rules T8.1 to T8.4.
- Test first: a fixture source that raises writes `not read` and exits 0; a `google_scholar` count with no capture file fails; a missing month fails; an entry made before its month's last day fails unless `partial: true` in the delivery month.
- Verify: a dry collect against live sources prints counts without writing. Hand-off: the CTO raises K5.

**1.5 Review report rules and the blind review**
- Closes: R1
- Blocked by: 1.1, Q4
- Files: `PR/review_report.yaml`, `PR/review_report.md`, C9 rules T1.1 to T1.3.
- Test first: fixtures with a missing section, a bad severity, an `out_of_scope` finding with no ticket, a change pointing at an `out_of_scope` finding: each fails.
- Run: five fresh reviewer agents (one per section) on the 0.6.3 manuscript and artifacts, then one verifier that checks each finding against the source; only then is `docs/REVIEWER_CRITIQUE.md` read and repeats are marked.

## Phase 2: review report complete, December entry (target 2026-12-31)

Resource preconditions: none

**2.1 Report close**
- Closes: R1
- Blocked by: 1.5
- Files: `PR/review_report.yaml`, `PR/review_report.md`.
- Each out-of-scope finding gets its ticket (opened by the CTO). Does not wait on the venue answer.
- Verify: `check.py review` exits 0.

**2.2 Venue addendum**
- Closes: R1
- Blocked by: 2.1, Q7
- Files: `PR/review_report.yaml`.
- Add the chosen venue's own review criteria as findings or `none_found`. If ICML is chosen, the CTO raises K1b.

**2.3 December entry**
- Closes: R8
- Blocked by: 1.4
- Files: `PR/citations.yaml`. The 2026-12 entry, made on or after 2026-12-31. Verify: `check.py citations` exits 0.

## Phase 3: revision and archive (target 2027-01-05)

Resource preconditions: zenodo-token, figshare-token, tectonic

**3.1 Change list rules**
- Closes: R2
- Blocked by: 2.1
- Files: `PR/change_list.yaml`, C9 rules T2.1 to T2.3.
- Test first: an open major finding fails; a commit touching the manuscript source (T2.3) that no change lists fails; a fixture commit touching only `paper/peer_review/`, only `paper/SUBMISSION.md`, only `paper/README.md`, only `paper/arxiv.toml` or only `paper/data/` passes with no change entry (one fixture each); the real range `v0.6.3..HEAD` with its three `SUBMISSION.md` commits passes; a listed commit touching a file its entry does not name fails; a `fixed` finding with no change fails; a reproduction-test function with fewer asserts than at `v0.6.3` fails.

**3.2 Apply the fixes**
- Closes: R2
- Blocked by: 3.1, D3
- Files: `P/paper/paper.tex`, `P/paper/sections/*.tex` (not `generated_numbers.tex` by hand), `P/paper/references.bib`, `PR/change_list.yaml`.
- One commit per finding. Verify each: `pytest P/tests/test_fill_v060_numbers.py P/tests/test_fill_v060_exploratory.py`, the paper builds, `check.py all` exits 0. Hand-off: the CTO raises K2 (answer needed by 2027-01-09 for ICML or ISMB).

**3.3 Archive 0.6.4 on the author's go**
- Closes: R2
- Blocked by: 3.2, Q2, Q6
- Files: `P/scripts/publish/submit_to_venues.py` (`ALLOWED_REVISIONS`, `FIGSHARE_BASE_VERSION`), `P/tests/test_publish_deposit.py`, `P/publish.yml`, `P/publish.state.v064.json`, `P/paper/SUBMISSION.md`.
- Test first: the allow-list test expects the 0.6.3 record (Zenodo 24519260, Figshare base version 9) and fails; a dry run against the old 0.6.2 record raises; the mocked dry run targets a new version of 24519260 and Figshare version 10 (T2.5).
- Dry run first; publish only on K2's go. Verify: both DOIs recorded, `paper.pdf` md5 identical on both. On a no-go, record the reason and build R4 from 0.6.3.

## Phase 4: package and evidence (target 2027-01-09)

Resource preconditions: pdftotext, venue-style, venue-account

**4.1 Anonymised build (double-blind venue only)**
- Closes: R4, D4
- Blocked by: 3.2, Q7, Q2
- Files: `P/paper/paper.tex` (`\ifanon`), `P/scripts/paper/build_anon.py`, C9 rule T4.3.
- Test first: a fixture PDF text holding the author's name or a paper DOI fails.

**4.2 Package**
- Closes: R4
- Blocked by: 3.2, Q7, Q2
- Files: `PR/package/<slug>/` (manuscript, `cover_letter.md`, `statements.yaml`, `form_guide.md`, `checklist.yaml`), C9 rules T4.1, T4.2.
- Test first: a missing statement key or a `met: false` item fails. Hand-off: the CTO raises K3.

**4.3 Evidence file**
- Closes: R5
- Blocked by: 1.2, Q5
- Files: `PR/evidence/<slug>/index.yaml` and captures, C9 rules T5.1, T5.2.
- Test first: a capture whose sha256 does not match fails; a missing `board` item fails.

**4.4 Receipt**
- Closes: R4, R5
- Blocked by: 4.2, 3.3 (when the archive comes first)
- Files: `PR/package/<slug>/receipt.yaml`, an evidence item for the receipt. Rules T4.4, T4.5.
- Test first: a 0.6.4 receipt dated before the archive's publish date fails unless `archive_timing: after` is recorded for a double-blind venue; a 0.6.3 receipt with no K2 no-go row fails. Done after K3's "Submitted".

## Phase 5: preprint and close

Resource preconditions: preprint-account

**5.1 Preprint record**
- Closes: R7, D5
- Blocked by: 3.3, Q3
- Files: `PR/preprint.yaml`, `P/paper/SUBMISSION.md`, C9 rules T7.1 to T7.3.
- Test first: `posted` whose `zenodo_related_identifiers_file` lacks the preprint URL or DOI fails; `posted` whose `preprint_page_capture` lacks the concept DOI fails (T7.2). Hand-off: the CTO raises K4; after "Posted", the Zenodo related-identifier is added on the author's go and both links are checked.

**5.2 January entry and delivery check**
- Closes: R8
- Blocked by: 2.3
- Files: `PR/citations.yaml`. The January entry on or after 2027-01-31, or the delivery month's `partial: true` entry; `check.py all` exits 0; the CTO opens the recurring citation task at delivery.
