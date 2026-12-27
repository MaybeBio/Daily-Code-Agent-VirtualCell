# A&D: perturb-seq-peer-review

Source task: CONA-158 (design), parent CONA-146. Requirements: `PVR.md` (R1 to R8), approved 2026-12-15 (approvals row 7).
Research: `research/research-brief.md` (not repeated here). Status: approved blueprint (approvals row 12, at `7c8ac433`);
the contract readings CR1 to CR23 were added after it.

The work is a paper, not a service. The "system" is a set of files under version control, a small checker that makes
every deliverable testable, the existing build and deposit pipeline of `projects/perturb-seq-eval`, and the cards the
author answers. Every test below passes or fails on a file in the repository.

## Human input

- 2026-12-15 (CONA-146 description): review and refine the findings, rigor and wording of the latest Zenodo publication, post it as a preprint and get it into a peer-reviewed venue, with proof of the peer review and the editorial board; save Google Scholar citation counts as they come in.
- 2026-12-15 (card eebb5707, approvals row 6): the Caltech paper is left out: "Leave it out for now".
- 2026-12-15 (card 17b22e9c, approvals row 7): PVR approved: "accepted (Approve)".
- 2026-11-21 (perturb-seq-eval approvals row 34, standing): the preprint goes to arXiv `cs.LG` by personal endorsement; Research Square is the fallback 14 days after the first endorsement request; exactly one preprint server.
- 2026-11-25 (perturb-seq-eval approvals rows 42 and 45, standing): a manuscript changed after a public archive version is archived as the next version, on the author's separate go, after a dry run.
- CONA-158 description (CTO, relaying the PVR): order the work so the venue choice (R3) reaches the author early; ICML 2027 paper deadline 2027-01-22 (abstract 2027-01-14), ISMB/ECCB 2027 2027-01-14.

## Agent assumptions

- AS1. Deliverables are YAML data files checked by one script, with a Markdown page rendered from each for people (decision D2). Nobody chose this format.
- AS2. R1's reviewers are fresh agents that did not write the manuscript and do not read the earlier critique (`docs/REVIEWER_CRITIQUE.md`) until their findings are written. "Independent" in R1 is read as that.
- AS3. The revised manuscript, when it differs from 0.6.3, is archive version `0.6.4`: a new version of the 0.6.3 records (Zenodo 24519260, Figshare 32086920 version 9 → 10), with a new state file `publish.state.v064.json`. The existing pipeline cannot do this as it stands: `scripts/publish/submit_to_venues.py` allows only a new version of the 0.6.2 record (`ALLOWED_REVISIONS`, Zenodo 24518637, Figshare base version 8), and `tests/test_publish_deposit.py` pins those values. The allow-list moves to the 0.6.3 record in phase 3 (C13).
- AS4. The R1 review runs at the same time as the venue choice (phase 1), not after it. The venue's own review criteria are added as a short addendum once the venue is chosen.
- AS5. A dated capture for R5 is a copy of the page text in the repository with its URL, the capture time (UTC) and a sha256 of the saved file, plus a Wayback Machine snapshot link when one exists. The design does not trigger a new Wayback save (an outside write) without the author's go.
- AS6. The citation log reads only open APIs (OpenAlex, DataCite, OpenCitations, Semantic Scholar, Crossref). Google Scholar figures come from the author's dated profile capture, or from the single public profile page that Google Scholar's robots rules allow.
- AS7. The cards are raised by the CTO on CONA-146 (the parent), one per decision point below. This design does not raise any of them.

Each one is also an open question below (Q4 to Q6) or is confirmed by the blueprint approval.

## Approaches & decision

| ID | Decision | Chosen | By | Blocks |
|---|---|---|---|---|
| D1 | In what order does the work run? | venue choice (R3) and the review (R1) together in phase 1; revision, package and preprint follow | Agent · assumed | R1, R2, R3, R4 |
| D2 | What form do the deliverables take? | one YAML data file each, checked by one script, rendered to Markdown | Agent · assumed | R1, R2, R3, R4, R5, R7, R8 |
| D3 | Where does the manuscript change? | in place in `projects/perturb-seq-eval/paper/` | Agent · assumed | R2 |
| D4 | How is a double-blind copy made? | one source with an `\ifanon` switch and a check on the built PDF | Agent · assumed | R4 |
| D5 | Which preprint server? | perturb-seq-eval row 34: arXiv by endorsement, Research Square fallback | Human · standing | R7 |

### D1. Order of work (the venue choice first)

| Option | Shape | Trade-off |
|---|---|---|
| a. Review, then revise, then choose the venue (the PVR's numbering) | sequential | the venue card reaches the author about 2027-01-05: too late for an OpenReview account (suggested by 2026-12-31) and close to ICML/ISMB |
| **b. Choose the venue and review in parallel, then revise, then package** | phase 1 runs R3 and R1 together | the venue card can be raised 2026-12-17; the review does not wait on the author. A venue-specific addendum to R1 is a small extra step |
| c. Package for two venues at once | parallel packages | doubles R4; the PVR says one chosen venue |

Decision: **b**. By: Agent · assumed (the CTO's brief asks for early venue choice; the order itself is the agent's).

### D2. Deliverable format

| Option | Trade-off |
|---|---|
| a. Free Markdown pages | easy to read; a test cannot tell a complete page from an incomplete one |
| **b. YAML data file per deliverable, a checker script, a Markdown page rendered from the data** | every PVR acceptance line becomes a check; one extra script |
| c. A database or tracker fields | outside the repository; no version history with the manuscript |

Decision: **b**. By: Agent · assumed (AS1).

### D3. Where the manuscript changes

Decision: in place in `projects/perturb-seq-eval/paper/` (the single source the 0.6.3 archive was built from), on this
branch. No copy of the manuscript. By: Agent · assumed; follows the standing archive lineage (rows 42 and 45).

### D4. The double-blind copy

| Option | Trade-off |
|---|---|
| a. Edit a copy of `paper.tex` by hand for the venue | drifts from the named version |
| **b. One source, a LaTeX switch `\ifanon` that drops the author block, acknowledgements and self-links, and a check on the built PDF's text and metadata** | the two copies cannot drift; the check is testable |

Decision: **b**, built only when the chosen venue is double-blind. By: Agent · assumed.

### D5. The preprint server

Decision: the standing ruling (perturb-seq-eval row 34) holds: arXiv `cs.LG` by personal endorsement, Research
Square after 14 days without an endorser. R7's card states which branch applies on the day it is raised and why
(the PVR's constraints note Research Square is open and CC BY 4.0). The preprint is the archived version the
submission is built from (0.6.4, or 0.6.3 if R2 changes nothing or the archive go is declined). By: standing
(row 34); a change of server is the author's choice on R7's card (Q3).

## Components & interfaces

All new files are under `projects/perturb-seq-eval/` unless noted. `PR/` below means `projects/perturb-seq-eval/paper/peer_review/`.

| # | Component | What it does | Used by | Depends on |
|---|---|---|---|---|
| C1 | `PR/review_report.yaml` + `PR/review_report.md` | R1 findings and their R2 status | R1, R2 | manuscript 0.6.3 (tag `v0.6.3`) |
| C2 | `PR/change_list.yaml` | R2 changes, one per edit, each tied to a finding | R2, R4 | C1 |
| C3 | `PR/venues.yaml` + `PR/venues.md` | R3 shortlist, exclusions, the chosen venue and its card | R3, R4, R5, R7 | research q1 |
| C4 | `PR/package/<venue-slug>/` | R4 package: manuscript in venue format (`manuscript.pdf`, CR17) with its build record `manuscript.provenance.yaml` (CI run, commit, sha256), `cover_letter.md`, `statements.yaml`, `form_guide.md`, `checklist.yaml`, `supplementary.yaml` (the supplementary ZIP's build record; the ZIP itself is rebuilt, not committed), `receipt.yaml`; optional: `abstract.txt` (the plain-text abstract, checked when present, CR22) | R4 | C2, C3, C7, C7a |
| C5 | `PR/evidence/<venue-slug>/index.yaml` + captured files | R5 dated proof and venue correspondence | R5 | C3 |
| C6 | `PR/preprint.yaml` | R7 server, reason, link, date, cross-links | R7 | C3, the archived version |
| C7 | `paper.tex` `\ifanon` switch and `scripts/paper/build_anon.py` | builds `build/anon/paper.pdf` for a double-blind venue and measures the main body in TMLR's measure (`page_count.json`); run in CI by `.github/workflows/peer-review-anon.yml` (CONA-206) | R4 | D4 |
| C7a | `scripts/paper/build_supplement.py` | builds `build/supplement/supplementary.zip` (code, run files, pre-registration) from git's index, leaves out the files it names with reasons, and replaces the repository's commit hashes, name and home paths in the shipped copy (CONA-206) | R4 | C9 |
| C8 | `PR/citations.yaml` + `scripts/peer_review/citations.py` | R8 log; `citations.py collect --month YYYY-MM` appends one entry per tracked paper from open sources, "not read" on any failure | R8 | open APIs (resource `citation-apis`) |
| C9 | `scripts/peer_review/check.py` | the checker: `check.py <deliverable>` exits 0 when that file meets its contract, 1 with one line per violation; `check.py all` runs every deliverable present (`supplement` only when `--zip` names the ZIP) | every test | C1 to C8, C7a |
| C10 | `tests/test_peer_review.py` | unit tests of C9 and C8 on fixtures; the sealed suite tests the same contract | quality gate | C9 |
| C11 | `airdlc/context/perturb-seq-peer-review/approvals.md` (existing) | each card's answer as an approvals row (`tools/approval-log`) | R2 to R7 | cards |
| C12 | `paper/SUBMISSION.md` (existing) | updated to point at C6 and the new archive version; no new runbook | R7 | C6 |
| C13 | `scripts/publish/submit_to_venues.py` and `tests/test_publish_deposit.py` (existing) | the one permitted revision moves from the 0.6.2 record to the 0.6.3 record (Zenodo 24519260, Figshare base version 9); every other record stays refused | R2 | AS3 |

The reproduction check (PVR term) is the existing suite: `tests/test_fill_v060_numbers.py` and
`tests/test_fill_v060_exploratory.py`, plus the build of `paper.pdf` with tectonic. C9 adds a **lock check**: no change,
against tag `v0.6.3`, under `paper/PREREGISTRATION.md`, `artifacts/v0.6.0/`, `configs/runs/`,
`scripts/paper/fill_v060_numbers.py`, `scripts/paper/fill_v060_exploratory.py`, `scripts/paper/make_v060_figures.py`,
`paper/sections/generated_numbers.tex` or `paper/sections/generated_exploratory.tex`. The two reproduction tests also
pin some prose wording, so R2 may have to edit them: any change to `tests/test_fill_v060_*.py` against `v0.6.3` needs
its own `change_list` entry tied to a finding, and it may change an expected string but may not delete an assertion
(C9 counts `assert` statements per test function; a lower count fails).

### Cards (raised by the CTO on CONA-146; the author answers)

| Card | When raised | Asks | Answer recorded as |
|---|---|---|---|
| K1 venue | end of phase 1, target 2026-12-17 | choose one venue from C3; recommended outlets, optional; for TMLR or ICML: create the OpenReview account by 2026-12-31; for a double-blind venue: archive the revision before or after submission (Q2) | approvals rows; `venues.yaml: chosen`, `archive_timing` |
| K1b ICML abstract | only if ICML is chosen, by 2027-01-07 | register the title and abstract on OpenReview by 2027-01-14 (the author's act) | approvals row |
| K2 review answers + archive go | end of phase 3, by 2027-01-05 | accept each "not changed" reason for a blocking finding; go or no-go to archive the revision as 0.6.4 | approvals rows; `review_report.yaml` `accepted_row` |
| K3 fee and submit | end of phase 4 | the fee (if any), then "Submitted" with the receipt | approvals row; `receipt.yaml` |
| K4 preprint | after K2's archive (or K3, if K2 put the archive after submission) | "Posted" with link and date, or the reason it is not posted | approvals row; `preprint.yaml` |
| K5 Scholar | with the first R8 entry | a dated capture of the author's Google Scholar profile | `citations.yaml` source `google_scholar` |

The PVR's "No answer" rule covers the cards of R2, R3, R4, R6 and R7 (K1, K1b, K2, K3, K4), not K5: unanswered 14
days after the card was raised, the item is recorded `stopped: {since, card, raised}` in place of the answer, and the
delivery is reviewed on what is complete. An unanswered K5 leaves the `google_scholar` source `not read`.

For ICML or ISMB the latest workable answers are: K1 by 2026-12-24 (the OpenReview account can take two weeks),
the K1 archive-timing answer with it, and K2 by 2027-01-09. Packaging (phase 4) does not wait on K2: it starts from the
applied fixes (task 3.2), and only the receipt waits on the archive when the archive comes first.

## Data & state

Dates are ISO `YYYY-MM-DD`; times are UTC ISO 8601. Every URL is `https://`.

`review_report.yaml`
```yaml
manuscript: {version: "0.6.3", tag: v0.6.3, doi: 10.5281/zenodo.24519260}
sections: [findings_support, statistics, limits, references, language]   # all five required (R1)
findings:
  - id: F01                     # F + two or more digits, unique
    section: statistics         # one of the five
    location: "sec. 4.2, para 3" # non-empty; a section, figure, table or line reference
    severity: blocking          # blocking | major | minor
    finding: "..."
    proposed_fix: "..."
    status: open                # open | fixed | not_changed | out_of_scope
    change_ids: [CH03]          # required, non-empty, when status = fixed
    reason: "..."               # required when status = not_changed
    accepted_row: 12            # required when status = not_changed and severity = blocking (R2, Goal 1),
                                # unless `stopped` is set (No-answer rule)
    ticket: CONA-170            # required when status = out_of_scope
```
Severity: **blocking**: a claim the recorded run does not support, a misreported number or test, or a defect a
venue's desk would reject on; **major**: a change a referee would require before acceptance; **minor**: everything
else.
A wording finding in text written by the locked generator (the prose macros in `paper/sections/generated_numbers.tex`
and `generated_exploratory.tex`, for example `\resAmendFiveChange`) can only be `not_changed`, with the reason
"locked generator output"; this is the lock working, not a missed fix. When it is blocking, K2 accepts it like any
other `not_changed` blocking finding.

`change_list.yaml`: `base: v0.6.3`, `changes: [{id: CH01, finding: F01, location, files: [...], commit: <sha>, before,
after}]`. Every `finding` exists in the report; every `fixed` finding is referenced by a change; each commit is one
finding's fix (PLAN task 3.2).

`venues.yaml`: `shortlist` (≥5), each `{slug, name, domains, type, fit, fee, prior_publication: allows|forbids|not read,
prior_publication_source, preprint_policy, anonymised_copy_with_public_version: allows|forbids|not read|n/a,
first_decision_time, next_deadline, indexing, blind: single|double|none, proof: {peer_review: <capture>,
editorial_board: <capture>}}`, where a capture is `{url, captured_at, file, sha256}` as in C5; `excluded` (each
`{name, reason}`); `recommended_by_author` (names, may be empty); `chosen: {slug, approvals_row, date}` or `chosen:
{stopped: ...}` or absent; `archive_timing: before|after` (double-blind only, from K1); `history` (a venue that
desk-rejected or whose fee was declined, with the date and reason; R3's last line).

`evidence/<slug>/index.yaml`: `items: [{kind: policy|board|receipt|editor|review|decision|other, source_url,
captured_at, date?, file, sha256, wayback_url?}]`. `file` exists and its sha256 matches.

`preprint.yaml`: `{server, reason, standing_row, archive_version, status: proposed|posted|not_posted|stopped, url?,
doi?, date?, zenodo_related_identifiers_file?, preprint_page_capture?, not_posted_reason?}`. The two evidence files are
the Zenodo record's `related_identifiers`, read from its API, and a capture of the preprint page.

`package/<slug>/receipt.yaml`: `{manuscript_number, date, manuscript_version: "0.6.4"|"0.6.3", evidence_item}`.

`citations.yaml`: `tracked: [{key, title, dois: [...]}]` (the Perturb-seq paper with its concept DOI, every version
DOI and the Figshare DOIs); `entries: [{month: YYYY-MM, paper, made_at, partial?: true, sources: [{source, count |
"not read", verify_url, capture_file?}]}]`.

**Invariants** (all in C9): the lock check is clean; the only tracked paper and the only manuscript any review,
change, package or preprint file names is the Perturb-seq paper (R6); exactly one `preprint.yaml`, with one `server`
(R7); `chosen` names a `shortlist` slug; every `not_changed` blocking finding has an `accepted_row` that exists in
`approvals.md`, or a valid `stopped`; one entry per tracked paper per calendar month from 2026-12 through the delivery
month.

State lives only in these files and the approvals log. The deposit state is the pipeline's own state file.

**Contract readings** (CTO rulings: CR1 to CR5 on CONA-169, 2026-12-17; the others on the task and the date each names). CR1
to CR10 and CR12 to CR21 clarify the schema above and add no requirement. CR11 adds two: `citations.yaml` tracks
exactly one paper, and a `manuscript` block that gives both a DOI and a title must match on both.
CR22 adds the `abstract.txt` checks of `check.py package`. CR23 lets the lock check accept one named change.

- CR1. A capture's `file` (a venue's `proof` in C3, an item in `evidence/<slug>/index.yaml` in C5) and a source's
  `capture_file` (C8) are paths relative to `PR/`, for example `evidence/<slug>/<name>`. The resolved path stays
  inside `PR/`.
- CR2. A date or a UTC time may be written unquoted in a deliverable (`2026-12-17`, `2026-12-17T10:00:00Z`), so a
  YAML loader reads it as a date or datetime value. C9 accepts both the unquoted and the quoted form.
- CR3. The approvals log is `airdlc/context/perturb-seq-peer-review/approvals.md` under the repo root (C11). "Row n
  exists" means the file has a table line that starts `| n |`.
- CR4. The delivery month of T8.2 is the calendar month (UTC) in which `check.py` runs. The contract interface has
  no flag that sets the clock; a flag C9 adds for its own unit tests is outside the contract.
- CR5. A `stopped` item's `card` holds the card's name: `K1`, `K1b`, `K2`, `K3` or `K4` (T0.1). A `stopped` item on
  any other field, or with `card: K5`, fails.
- CR6. T2.1 covers the blocking and major findings that are in scope. A finding that T1.3 sends to `out_of_scope`
  with a `ticket` is not `open`, so it meets T2.1 as it stands: it needs no `change_ids` and no `reason`. T2.1 still
  fails on any blocking or major finding left `open`, and on an `out_of_scope` one with no `ticket` (CTO ruling on
  CONA-168, 2026-12-17).
- CR7. In T3.1 a field whose value is `not read` is a filled field: the venue was read and the page did not say.
  Such a venue counts toward the five. T3.4b is the rule that stops it being recorded as `chosen` (CTO ruling on
  CONA-168, 2026-12-17).
- CR8. The Perturb-seq paper's DOIs are one set, and T6.2 and T8.1 use the same set (CTO ruling on CONA-175,
  2026-12-17). `projects/perturb-seq-eval/CITATION.cff` gives most of it: the Zenodo DOIs (its `doi`, its
  `identifiers` and the lineage comment), the Figshare article DOI and the Figshare version DOIs `.v6` to `.v9`. The
  set adds the Figshare version DOIs `.v1` to `.v5`, which the file does not list:
  - the Zenodo concept DOI `10.5281/zenodo.19716140`;
  - the nine Zenodo version DOIs `10.5281/zenodo.19716141` (v1), `19721470` (v2), `19748260` (v3), `20060974` (v4),
    `20074427` (v5), `23422745` (v6, 0.6.0), `24430429` (v7, 0.6.1), `24518637` (v8, 0.6.2) and `24519260` (v9,
    0.6.3);
  - the Figshare DOI `10.6084/m9.figshare.32086920` and its versions `.v1` to `.v9`.

  T8.1 fails when `tracked` lacks one of them. T6.2 accepts every one of them and fails on any other DOI. When
  0.6.4 is archived (T2.5), the new Zenodo and Figshare DOIs in `publish.state.v064.json` join the set.
- CR9. `citations.py collect` takes an optional `--sources a,b` (CTO ruling on CONA-175, 2026-12-17). It limits
  which open sources are read: the entry lists the named open sources and no other open source. The
  `google_scholar` source is never read from the network and is written in every entry: with its count and
  `capture_file` when the K5 capture is given, else `not read`. So `--sources openalex,crossref` with both failing
  writes three sources (openalex, crossref and google_scholar), all `not read`, and exits 0.
- CR10. `check.py lock` is the check of the eight locked paths. The rules for the two reproduction test files (a
  change to one needs its own change entry, and no test function has fewer `assert` statements than at `v0.6.3`)
  are T2.2 and T2.3 rules: the contract fixes that `check.py all` fails when one is broken, not which subcommand
  reports it. Both files are Python at `v0.6.3`; a test file that cannot be parsed fails (CTO ruling on CONA-175,
  2026-12-17).
- CR11. T6.2's subject rule, file by file (CTO ruling on CONA-178, 2026-12-17). `check.py caltech` checks every one
  of these files that exists, and fails on each breach:
  - `citations.yaml`: `tracked` holds exactly one paper. Its `title` starts with the paper's title (the `title` in
    `projects/perturb-seq-eval/CITATION.cff`) and every one of its `dois` is in CR8. Every `entries[].paper` is
    that paper's `key`.
  - `review_report.yaml`: the `manuscript` block is required and names the paper.
  - `change_list.yaml`, `preprint.yaml` and every `package/<slug>/receipt.yaml`: a `manuscript` block is optional;
    when one is present it names the paper.
  - A `manuscript` block names the paper when it gives a `doi`, a `title` or both, and each one given matches: the
    `doi` is in CR8, and the `title` starts with the paper's title. A block with neither fails.
  - `preprint.yaml`'s own `doi` and `url` belong to the preprint and are not checked against CR8.
- CR12. T3.1, a shortlist venue that does not count (CTO ruling 2 on CONA-183, 2026-12-17). It fails `venues`
  only when fewer than five venues count, or when it is the `chosen` venue. A venue that may not be shortlisted at
  all (barred by T3.2, T3.5 or T3.6) always fails.
- CR13. T8.2, a later month (CTO ruling 3 on CONA-183, 2026-12-17). An entry for a month after the delivery month
  fails; it does not extend the range of months the rule requires.
- CR14. CR2, a date where a time is expected (CTO ruling 4 on CONA-183, 2026-12-17). Where a UTC time is expected
  (for example `made_at`, `captured_at`), a date with no time is midnight UTC, quoted or not.
- CR15. T2.3, a listed commit that also touches a path outside the rule (CTO ruling on CONA-197, 2026-12-18).
  "Every other path is outside this rule by name" covers all of T2.3, so the clause "a listed commit touches only
  the files its entry names" counts manuscript-source paths only. A listed commit that also touches
  `paper/SUBMISSION.md`, `paper/peer_review/`, a path outside the project or another path outside the rule passes;
  one that touches a manuscript-source file its entries do not name fails. The two generated files are left to the
  lock check (T2.4), as T2.3 says.
- CR16. T2.1, when it binds (CTO direction on CONA-199, 2026-12-18: record what the checker does). T2.1 says "at the
  end of phase 3" and does not say when that is. `check.py` reads it from the change list: once
  `PR/change_list.yaml` exists, `changes` and `all` fail on every blocking or major finding still `open`; while it
  does not exist, `all` does not check T2.1 (and `changes` fails on the missing file). A change list that does not
  load, or is not a mapping, fails on that error and T2.1 is not reported until it is fixed.
- CR17. T4.1 and C4, the name of the manuscript PDF (CTO ruling on CONA-207, 2026-12-18). The package's manuscript
  PDF is `PR/package/<venue-slug>/manuscript.pdf`. C7's `build/anon/paper.pdf` is the build output it is copied
  from.
- CR18. T2.3, what a merge commit touches (CTO ruling on CONA-207, amended on CONA-209, 2026-12-18). A merge commit
  touches the files where its tree differs from the clean merge of its two parents.
  - A clean merge of commits that are each listed passes with no entry of its own.
  - An edit made during the merge, or a conflict resolved to new text, on a manuscript-source file needs a change
    entry that names that file.
  - An unlisted commit on the merged branch still fails.
  - A conflict resolved by keeping one parent's hunks, with no new text, touches nothing.
  - A merge whose result takes an older parent's version of a file (one at or before the merge base) touches that
    file.
  - For a merge with more than two parents, or where git cannot compute the clean merge (`git merge-tree
    --write-tree` is not available), the merge touches the files whose combined diff (`--cc`) has a hunk taken from
    no parent.
- CR19. T4.1, the five statement keys (CTO ruling on CONA-207, amended on CONA-209, 2026-12-18). They are the
  snake_case names of the five statements: `data_and_code_availability`, `prior_versions`, `preregistration`,
  `language_model_assistance` and `competing_interests`. These are the keys `check.py` reads and the keys in
  `package/tmlr/statements.yaml`. A statement whose `text` is empty counts as empty. A statement is a plain string,
  or a mapping whose `text` is the statement. `prior_versions` must give at least one of the paper's DOIs. Other keys
  in `statements.yaml` (`funding`, `licence`, `authorship`, `broader_impact`, `no_parallel_submission`,
  `human_subjects`) are not checked. A mapping may also carry `author_confirmation` (`awaiting` or `confirmed`),
  `confirmed_by` (the card and its date) and `decided_by`; `check.py` does not read them, and the project's tests on
  the committed package do (CONA-217). `form_text` (CONA-221) is the text entered in the submission form's field for that
  statement when it differs from `text` (`competing_interests` → Competing Interests, `human_subjects` → Human
  Subjects Reporting); `check.py` does not read it either.
- CR20. T5.1, "one" (CTO ruling on CONA-207, 2026-12-18). "One `policy` and one `board` item" means at least one of
  each.
- CR21. T5.2, date order (CTO ruling on CONA-207, amended on CONA-209, 2026-12-18). An item's date is its `date`
  field when it has one; otherwise it is the calendar day of its `captured_at` (CR14 applies). A `receipt`,
  `editor`, `review` or `decision` item must have a `date`. Dates are compared by calendar day and must not
  decrease: two items on the same day pass in either order. An item with no date is left out of the order check.
- CR22. T4.1, the plain-text abstract (CONA-221, 2026-12-19). `abstract.txt` in the package is the abstract the
  author pastes into the submission form. It is not one of T4.1's required files (CTO decision on CONA-221, 2026-12-19): it is
  checked when the package has it, and the project's tests on the committed package require the TMLR package's. It is the `abstract` environment of `paper/paper.tex` with comments and citation
  marks removed, `\textsc{}` unwrapped, a bare number in math taken out of it, each generated number
  (the two `GENERATED` files, `paper/sections/generated_numbers.tex` and `generated_exploratory.tex`; a negative one
  unwrapped from `\ensuremath{}`) written out, after the bare numbers left math (so a generated number in math stays
  in math, as in the author's kit) and white space made single spaces; formulas stay TeX, which the
  form accepts. `check.py package` fails when the file is present and empty or is not that text (it names the first differing character),
  when that text uses a generated number no generated section defines or keeps a command, a TeX escape or a brace
  outside math, and when the file
  is over the form's 5,000 characters (`maxLength` of the `abstract` field in openreview-py's journal form; the
  capture is in `PR/evidence/tmlr/`).
- CR23. T2.4, the move to the `airdlc/` tree (CTO ruling on CONA-294, 2026-12-24). The lock check accepts one change to
  `scripts/paper/fill_v060_numbers.py`: the default folder of its two archive manifests, pinned by blob hash.

## Failure handling

| Failure | Handling |
|---|---|
| A finding needs a new experiment or changes a locked item | status `out_of_scope`, a new ticket named; never applied (R1) |
| The reproduction check or the lock check fails after an edit | the edit is not committed; the finding stays `open` |
| The author declines the archive go (K2) | `review_report` keeps the statuses; R4 builds from 0.6.3, with the reason recorded (R2's last line) |
| The chosen venue desk-rejects, or the author declines its fee | a `history` row; the next shortlisted venue goes on one card; R4 repeats (R3's last line) |
| ICML or ISMB chosen but the date cannot be met (OpenReview account not active, K2 late) | recorded on the card thread; the author picks the next venue on K1's follow-up; no deadline is moved |
| A venue page cannot be read | the field says `not read`; a venue with an unread proof link cannot be `chosen` |
| A citation source fails or rate-limits | that source is `not read` for that entry; the run does not retry more than three times |
| The anonymised PDF still names the author or a self-link | C9 fails; the package is not handed to the author |
| A card of R2, R3, R4, R6 or R7 is unanswered after 14 days | `stopped` with the date (PVR "No answer"); the checks accept it in place of the answer (T0.1) |
| No arXiv endorser in 14 days | the standing fallback (D5): Research Square, after the author reads its terms |

## Per-requirement spec

Each check below is a C9 rule or a test in C10, and the sealed suite tests the same contract.

### All cards
- T0.1 A `stopped` item passes only with `card`, `raised` and `since`, where `since` is at least 14 days after `raised`, and only on a K1, K1b, K2, K3 or K4 field; `check.py all` then accepts it in place of the answer.

| Req | Components | Decisions | Cards | Phase |
|---|---|---|---|---|
| R1 | C1, C9 | D1, D2, Q4 | none | 1–2 |
| R2 | C1, C2, C9, C13, manuscript | D2, D3, Q2, Q6 | K2 | 3 |
| R3 | C3, C9 | D1, D2, Q7, Q4 | K1 | 1 |
| R4 | C4, C7, C7a, C9 | D2, D4, Q7, Q2 | K1b, K3 | 4 |
| R5 | C5, C9 | D2, Q5 | K3 | 4 |
| R6 | C9 | none | none (row 6) | 1 |
| R7 | C6, C12, C9 | D5, Q2, Q3 | K4 | 5 |
| R8 | C8, C9 | D2 | K5 | 2, 5 |

### R1: review report (C1)
- T1.1 `check.py review` fails unless all five sections are listed and each has at least one finding or an explicit `none_found: true`.
- T1.2 Each finding has `location`, `severity` in the three values, and a `proposed_fix`.
- T1.3 A finding whose fix needs a new experiment or touches a locked item has status `out_of_scope` and a `ticket`; C9 fails if a `change` points at an `out_of_scope` finding.

### R2: revision (C1, C2, the manuscript)
- T2.1 No blocking or major finding is `open` at the end of phase 3; each is `fixed` (with `change_ids`) or `not_changed` (with a `reason`).
- T2.2 `pytest tests/test_fill_v060_numbers.py tests/test_fill_v060_exploratory.py` passes, and `paper.pdf` builds; a change to either test file has its own change entry and no test function in it has fewer `assert` statements than at `v0.6.3`.
- T2.3 Every change names a location, a finding, its files and its commit. The **manuscript source** is `paper/paper.tex`, `paper/sections/`, `paper/references.bib`, `paper/figures/`, `paper/tables/`, `tests/test_fill_v060_numbers.py` and `tests/test_fill_v060_exploratory.py`. Every commit in `v0.6.3..HEAD` that touches the manuscript source is listed in a change, and a listed commit touches only the files its entry names. Every other path is outside this rule by name: `paper/peer_review/` (the deliverables), `paper/SUBMISSION.md` (C12 and task 3.3), `paper/README.md`, `paper/arxiv.toml`, `paper/data/` and the archive files of C13; `paper/PREREGISTRATION.md` and the generated files are covered by the lock check (T2.4), not here. The three post-archive commits already in the range (`e680e642`, `f7175101`, `80f2944f`) touch only `paper/SUBMISSION.md` and pass.
- T2.4 The lock check is clean.
- T2.5 The deposit allow-list names the 0.6.3 record (Zenodo 24519260, Figshare base version 9), and a dry run in `tests/test_publish_deposit.py` targets a new version of 24519260 and Figshare version 10. On K2's go: the dry run, then the publish; `publish.state.v064.json` holds the new Zenodo and Figshare DOIs, and the archived `paper.pdf` md5 is the same on both. On a no-go: the reason is an approvals row and `receipt.yaml` names `manuscript_version: "0.6.3"`.

### R3: shortlist (C3)
- T3.1 At least five `shortlist` venues count, and a venue counts only when every field is filled and both proof captures exist, their sha256 matches, and each URL's host is one of the venue's `domains` or a subdomain of one. `domains` lists every host the venue publishes its own pages on (TMLR: `jmlr.org` for its policy and editorial-board pages, `openreview.net` for submissions), and only the venue's own hosts.
- T3.2 A venue with a predatory signal is in `excluded` with its reason, never in `shortlist`.
- T3.3 Each name in `recommended_by_author` is in `shortlist` or `excluded`.
- T3.4 `chosen` names a shortlist slug and an approvals row that exists, or is a valid `stopped` (T0.1).
- T3.4b `chosen` fails if any field of that venue is `not read`.
- T3.5 A double-blind venue is in `shortlist` only with `anonymised_copy_with_public_version: allows`; otherwise it is excluded with that reason.
- T3.6 A venue is in `shortlist` only with `prior_publication: allows` and a `prior_publication_source` URL; `forbids` or `not read` puts it in `excluded` with that reason.

### R4: package (C4, C7, C7a)
- T4.1 The package directory has the manuscript PDF in the venue's format (`manuscript.pdf`, CR17), `cover_letter.md`, `statements.yaml` (data and code availability, prior versions with their DOIs, pre-registration, language-model assistance, competing interests: all five keys non-empty) and `form_guide.md`. An `abstract.txt`, when present, must be the plain-text abstract (CR22); a package without one is not checked for it. When the build record `manuscript.provenance.yaml` is present (CONA-206), it must load as a mapping whose `sha256` is the manuscript PDF's; a package with no build record is not checked for one.
- T4.2 `checklist.yaml` lists each author-guideline item with its source URL and `met: true`; any `false` fails.
- T4.3 For a double-blind venue, the anonymised PDF's text and metadata contain none of: the author's name, ORCID, affiliation, GitHub handle, repository URL, or any of the paper's Zenodo or Figshare DOIs. Since CONA-206 the PDF's objects and inflated streams (link targets, XMP) are read too, and the repository's name is a term. Since CONA-212 their hex strings, UTF-16 strings and literal-string escapes (`\141`, `\351`) are decoded before the match; streams under a filter other than FlateDecode (ASCII85, LZW and the rest) are read as raw bytes.
- T4.4 After K3: `receipt.yaml` holds the manuscript number, the date, the `manuscript_version` and an evidence item in C5.
- T4.6 The anonymised supplementary ZIP (C7a; CONA-206) is at most 100 MB, holds no `.git` directory at any depth, and no member name, comment or content holds a T4.3 term, a home-directory path or a commit hash of the repository. Members are read by their content (nested ZIPs, gzip, bzip2, xz, PDFs as T4.3 reads them, UTF-16); a member the check cannot read fails, and so does a shallow clone (its commits cannot all be read).
- T4.5 Archive before submit: with `manuscript_version: "0.6.4"`, the receipt date is on or after the publish date in `publish.state.v064.json`, unless `archive_timing: after`, an approvals row records it and the chosen venue is double-blind. With `"0.6.3"`, a K2 no-go approvals row exists.

### R5: evidence (C5)
- T5.1 The chosen venue's index holds one `policy` and one `board` item, each with its URL, capture time and a file whose sha256 matches.
- T5.2 Each venue message after submission is an item with its kind and date; items are in date order.

### R6: Caltech paper left out
- T6.1 Approvals row 6 exists with its date and card id.
- T6.2 `citations.yaml` tracks only the Perturb-seq paper's key and DOIs; `review_report.yaml`, `change_list.yaml`, `preprint.yaml` and every `receipt.yaml` name only the Perturb-seq manuscript (its title or one of its DOIs) as their subject. Captured venue pages under `PR/evidence/` are not scanned (a board page may list Caltech members).

### R7: preprint (C6, C12)
- T7.1 `preprint.yaml` names one server, its reason and the standing row.
- T7.2 `status: posted` requires `url`, `date`, a `zenodo_related_identifiers_file` that holds the preprint's URL or DOI, and a `preprint_page_capture` that holds the Zenodo concept DOI `10.5281/zenodo.19716140`; `not_posted` requires a `not_posted_reason`.
- T7.3 Only one `preprint.yaml` exists, with one `server`.

### R8: citation log (C8)
- T8.1 `tracked` lists the Perturb-seq paper with its Zenodo concept DOI, every Zenodo version DOI and the Figshare DOIs.
- T8.2 One entry per tracked paper for each calendar month from 2026-12 to the delivery month; `made_at` is on or after the month's last day, except in the delivery month, whose entry is `partial: true`; each source has a count or `not read`, and a `verify_url`.
- T8.3 A `google_scholar` count requires a `capture_file`.
- T8.4 `citations.py collect` with a source that fails (fixture) writes `not read` for it and exits 0.

## Schedule (the dates that bind)

| Phase | Requirements | Target end | Card |
|---|---|---|---|
| 1 Venue choice and review start | R3, R6, R1 started | 2026-12-17 | K1, K5 |
| 2 Review report | R1; the venue addendum once K1 is answered; R8 December entry on 2026-12-31 | 2026-12-31 | K1b (ICML only) |
| 3 Revision and archive | R2 | 2027-01-05 | K2 |
| 4 Package and evidence | R4, R5 | 2027-01-09 (ICML abstract 2027-01-14, paper 2027-01-22) | K3 |
| 5 Preprint and close | R7, R8 (January entry), delivery | after K3 | K4 |

For a rolling venue (TMLR, PLOS ONE, Scientific Reports) these dates are targets. For ICML or ISMB they hold; the
ICML abstract is registered by the author on card K1b before the package is final.

## Resource requirements

| ID | What | Kind | Check | First phase | Owner | Due |
|---|---|---|---|---|---|---|
| zenodo-token | Zenodo deposit token for the 0.6.4 archive | credential | secret:ZENODO_TOKEN | 3 | matthew-mo | 2027-01-02 |
| figshare-token | Figshare deposit token for the 0.6.4 archive | credential | secret:FIGSHARE_TOKEN | 3 | matthew-mo | 2027-01-02 |
| citation-apis | Open citation APIs reachable (OpenAlex, DataCite, OpenCitations, Crossref; Semantic Scholar answers 429 without a key on 2026-12-17 and is logged `not read` when it does, per R8) | api | probe:citation-apis | 1 | matthew-mo | 2026-12-17 |
| tectonic | tectonic, to build `paper.pdf` | cli | manual | 3 | matthew-mo | 2027-01-02 |
| pdftotext | pdftotext, for the anonymisation check | cli | manual | 4 | matthew-mo | 2027-01-06 |
| venue-style | The chosen venue's LaTeX style files and author guidelines | data | manual | 4 | matthew-mo | 2027-01-06 |
| venue-account | The author's account at the chosen venue (OpenReview for TMLR or ICML) | account | manual | 4 | matthew-mo | 2026-12-31 |
| preprint-account | The author's account at the preprint server | account | manual | 5 | matthew-mo | 2027-01-12 |

`venue-account` and `preprint-account` are the author's own accounts: no agent uses them.

## Open questions

- Q7. Which venue does the author choose? · Options: TMLR / ICML 2027 / PLOS ONE / ISMB-ECCB 2027 / Scientific Reports · Recommended: TMLR (no fee, rolling, judges whether claims are supported, preprints allowed) · Blocks: R4, R5, R7 · Due: 2026-12-17
- Q2. For a double-blind venue, archive 0.6.4 before or after submission (asked on K1)? · Options: before / after · Recommended: before (the preprint and the submission stay identical in content) · Blocks: R2, R4, R7 · Due: 2026-12-24
- Q3. Keep the standing preprint ruling (arXiv by endorsement, then Research Square)? · Options: keep row 34 / Research Square now · Recommended: Research Square now, unless the author already has an endorsement request out: the repository records no request, so row 34's 14-day clock has not started on record, and waiting for an endorser delays R7 by up to 14 days · Blocks: R7 · Due: 2027-01-09
- Q4. Accept the deliverable format (YAML data plus a checker, D2) and the review independence rule (AS2)? · Options: accept / free pages · Recommended: accept · Blocks: R1, R3 · Due: 2026-12-17
- Q5. May the agent trigger a Wayback Machine save of the venue's policy and board pages (an outside write) for R5? · Options: yes / local capture only · Recommended: yes · Blocks: R5 · Due: 2027-01-09
- Q6. Archive version number for the revision · Options: 0.6.4 / 0.7.0 · Recommended: 0.6.4 (no result changes; 0.7.0 would imply a new run) · Blocks: R2 · Due: 2027-01-05
