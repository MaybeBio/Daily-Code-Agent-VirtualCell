# PVR — lung-on-chipsim pre-print (HACA-158)

Workstream `lung-on-chipsim-preprint` · branch `lung-on-chipsim-preprint` · written 2026-11-30 by the CTO
under `/v2r-loop` Stage 1. Status: **drafted; approved by the CTO as a delegated call; the board
checkpoint is the blueprint review after design** (see *Agent assumptions* A1).

## Human input

- 2026-11-30 — HACA-158, title "Complete research of lung-on-chipsim", description verbatim:
  "/v2r-loop research and execute end to end publication ready pre-print". This is the whole brief.
- Requested by: matthew-mo
- Engineering owner: matthew-mo

Standing rulings this PVR inherits and does not reopen (all in
`workstreams/lung-on-chipsim/approvals.md`; cited by content because the row numbers of that ledger
and the CTO's dispatch numbering diverge after row 102, see its rows 112 and 114):

- The negative P-glycoprotein result is the study's primary result and may move to the paper
  (2026-11-01, "LEDGER SECTION 1 RATIFIED").
- Two objectives, theory first and application second (2026-11-04, "ITEM 6 RULED").
- The roster stays at 26; the two wrong-source rows are disclosed as defects (2026-11-07/08).
- Each roster row states the evidence bar it actually meets: 6 of 26 measured target-site exposure,
  the rest weaker and named per row (2026-11-03 "stays 6"; 2026-11-05 Q2).
- 6,610 distinct canonical identities is the headline snapshot figure; 6,802 is disclosed as rows
  (2026-11-05 Q3). Every count names its subject in the same sentence (2026-11-01, §6.1 adopted).
- The OCT1 pass is exploratory only and is labelled so wherever it appears (2026-11-01).
- Unratified findings may reach the trunk only labelled as unratified, in place (2026-11-04/05).
- Publication target of 2026-10-14 (a calibrated, abstaining surrogate plus a sandbox) stands as the
  project's long-run target. This pre-print does not replace it.

## Agent assumptions

Each is a claim the principal can reject at the blueprint review.

- **A1 — Scope: the pre-print reports what exists, which is the negative result.** Three framings
  were open. (a) *The negative-result paper*: the pre-registered P-gp grouping variable could not be
  populated from the published literature over the 26-row roster, reported with the method that
  produced it and the audit of the roster's own evidence. Buildable now, from ratified material.
  (b) *The calibrated-surrogate paper* of the 2026-10-14 target: needs 80–100 human-curated chip
  records and a signed evaluator freeze; measured state is 0 records and 0 simulation, evaluation
  or fit runs, and no agent may write a biological number, so no agent can produce it. (c) *The
  Stage-1 process note alone*: publishable, but it omits the only scientific finding the project
  has. **Taken: (a), with (c)'s method as its first objective** (theory, then application). (b) lost
  because it cannot be executed end to end without human curation that has not started; it stays
  the long-run target.
- **A2 — "Publication ready" means a submission bundle, not a submission.** The deliverable is a
  compiled PDF and an arXiv-ready source bundle with paste-ready metadata. Submitting is a legal act
  by a person under their own account and is asked for separately, after the delivery review.
- **A3 — Venue: arXiv first** (q-bio.QM primary), reusing the repository's existing
  `arxiv-package` workflow. bioRxiv was the alternative; it lost because the packaging path for
  arXiv already exists and is CI-verified, and the paper is methods-and-evidence rather than wet-lab.
- **A4 — Author of record is the principal.** Agent-drafted paper text is a draft until the
  principal ratifies it; the manuscript labels its ratification status until then.
- **A5 — No new biological number is produced.** No new adjudication, no new literature verdict,
  no simulation result. The paper only restates values already in tracked, ratified files, each
  derived by code at build time.
- **A6 — The staged findings ledgers** (on `origin/lung-on-chipsim-staging`, 7 files) are brought
  onto this branch unedited and labelled, as the 2026-11-04/05 rulings permit, because the paper's
  exploratory and audit sections cite them.
- **A7 — Spend and run ceilings** for the unattended build are proposed at the blueprint review:
  2 passes, 3 attempts per task, USD 25 metered model spend, 6 hours wall clock.
- **A8 — The engineering owner line** names the principal, the only person in `agency.yaml`.

## Vision

A stranger can read one pre-print and learn, with every figure checkable against the repository:
(1) **the method** — a study design in which no coding agent may author a biological value, every
grouping variable and stopping rule is fixed before data, and the record keeps reversals beside
decisions; and (2) **what that method found when pointed at a lung-on-chip question** — that a
pre-registered P-glycoprotein substrate grouping over 26 inhaled-drug compounds cannot be built
from the published literature (3 positive, 0 negative, 23 unknown, all 26 searched), that the study
reported this instead of swapping the variable, and that an audit of the roster's own citations
found only 6 of 26 rest on measured target-site exposure.

The claim is about the literature and the method. It is not a claim about lung biology, and the
simulator is described as built and unrun.

## Goals & success metrics

<!-- 2026-12-16 (HACA-158): the table became a numbered list so the review-page tool can read it.
     Wording unchanged; the requirement trace in brackets is added. Goal 5 has no requirement of
     its own (the CTO delivers it, not the build); R7 is the nearest, since the review material
     must say what was executed and what was not. -->

1. Every reported number is reproducible. Measured by: 100% of numerals in the results sections resolve to a value derived by code from a tracked file; a changed input changes the PDF or fails the build (R1, R5, R6).
2. Every citation is real and read. Measured by: 100% of bibliography entries carry a DOI that already appears in a tracked, ratified evidence file; 0 new sources (R2).
3. Nothing unratified reads as ratified. Measured by: 0 unlabelled occurrences of unratified material (R3, R4).
4. The bundle is submittable. Measured by: the arXiv packaging job is green and emits a bundle with a `.bbl` and the metadata file (R8).
5. A reviewer can evaluate it without the repository. Measured by: one HACP review page, a deck and the figures (R7).

## Out of scope

- Any simulation, fit, coverage or evaluator run; any new chip record; M0b/M0c.
- Any new literature search or adjudication, including further OCT1 passes.
- Any change to `configs/poc_compounds.yaml`, `configs/pgp_adjudication.csv`, or anything under
  `workstreams/lung-on-chipsim/qgr/` or `workstreams/lung-on-chipsim/paper/` (hash-covered).
- Submitting to arXiv; choosing a journal; the access portal (D5).
- Novelty claims the ledger itself says are unsubstantiated (its §3 candidates).

## Constraints

- No InChIKey or DrugBank accession is printed in the manuscript, its tables or figures; compounds
  are named by the roster's public names only. No DrugBank record content.
- No `claude.ai` artifact URL anywhere in the paper tree.
- A source that returns 403 or cannot be read is reported as unread, never worked around.
- Dev machines have no TeX toolchain; the PDF and `.bbl` are built in CI.
- The module loop (`ruff format`, `ruff check`, `ty check chipsim`, `pytest -q`) stays green.
- `configs/theta_priors.yaml` and `configs/assumptions.yaml` must still not exist.

## Requirements

### R1: Derived numbers
Story: As a referee, I want every number in the paper derived from the repository at build time, so that I can check any figure without trusting the prose.
Acceptance:
- Given the tracked adjudication and roster files, when the claims command runs, then it returns a manifest holding each reported quantity with its value, its subject noun and its source file.
- Given a manifest value that differs from the number written in the manuscript, when the paper check runs, then it fails and names the quantity.
- Given a numeral in a results section with no manifest entry, when the paper check runs, then it fails and names the line.

### R2: Citations already in evidence
Story: As a referee, I want every reference to be a source the project has already read and recorded, so that no citation was invented for the paper.
Acceptance:
- Given the bibliography, when the reference check runs, then every entry has a DOI.
- Given a bibliography DOI absent from the tracked evidence files, when the reference check runs, then it fails and names the entry.
- Given a citation key used in the text with no bibliography entry, when the reference check runs, then it fails and names the key.

### R3: Forbidden content
Story: As the principal, I want the paper tree free of licensed record content and account-scoped links, so that publishing it breaks no ruling.
Acceptance:
- Given a paper file containing an InChIKey-shaped string, a DrugBank accession or a `claude.ai` artifact URL, when the content check runs, then it fails and names the file and line.
- Given the clean paper tree, when the content check runs, then it passes.

### R4: Ratification labels
Story: As a reader, I want to see which statements are ratified and which are not, so that I never take a draft finding for an approved one.
Acceptance:
- Given a section sourced from an unratified ledger, when the label check runs without an in-place label on that section, then it fails and names the section.
- Given the exploratory OCT1 material, when the label check runs, then it requires the word "exploratory" in the same section heading or first sentence.

### R5: Subject-named counts
Story: As a reader, I want each count to say what it counts, so that rows and distinct identities are never confused.
Acceptance:
- Given a manifest quantity, when it is rendered into the text, then its subject noun appears in the same sentence.
- Given the snapshot figures, when they are rendered, then 6,610 is stated as distinct canonical identities and 6,802 as rows.

### R6: Generated tables and figures
Story: As a referee, I want tables and figures regenerated from tracked files by one command, so that none was drawn by hand.
Acceptance:
- Given the tracked files, when the generate command runs twice, then the table sources are byte-identical between runs.
- Given the generate command, when it finishes, then it has written the adjudication-outcome table, the per-row evidence-bar table, and the two figures the manuscript includes.
- Given a per-row evidence-bar table, when it is read, then it has 26 rows, each naming the bar that row meets, and marks the two wrong-source rows as defects.

### R7: Stated limits
Story: As a referee, I want the paper to say what was executed and what was not, so that no predicted result reads as a measured one.
Acceptance:
- Given the manuscript, when the structure check runs, then a limitations section exists and states that zero simulation, fit and evaluation runs were made.
- Given the manuscript, when the structure check runs, then the scope statement says the claim concerns the literature and the method, not lung biology.

### R8: Submission bundle
Story: As the author of record, I want a ready bundle, so that submitting is one paste into the arXiv form.
Acceptance:
- Given the paper directory, when the packaging job runs in CI, then it produces a source bundle containing the `.bbl` and a metadata file with title, abstract, authors and categories.
- Given the same job, when it finishes, then the compiled PDF is attached to the run.

### R9: Protected files untouched
Story: As the principal, I want the frozen evidence unchanged, so that earlier receipts still verify.
Acceptance:
- Given this branch, when it is compared with the trunk, then no file under the two hash-covered directories and neither config named in *Out of scope* differs.

## Open questions

- A1–A7 above, each open until the blueprint review.
- Who is listed as author besides the principal, and the affiliation line: left for the author of
  record at ratification; the metadata file carries the principal's name only.
- Research: none commissioned. The vision stands on the project's own ratified record, and new
  literature work is out of scope, so there was no open factual question to ground.
