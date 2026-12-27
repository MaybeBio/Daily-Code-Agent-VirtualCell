# PVR review: perturb-seq-peer-review

<!-- review-pdf: define.pdf -->
> **PDF:** define.pdf (attached) · **Markdown source:** [define.md](https://app.notion.com/p/437749bd250d81eda3e8f64654ba9f3c)

The /define page for `perturb-seq-peer-review`: 1 questions, 1 decided, 0 not decided. The ledger is [questions.jsonl](https://github.com/supmo668/bioFM/blob/main/workstreams/perturb-seq-peer-review/define/questions.jsonl).

## Readback

- Vision: The Perturb-seq paper ("Does Multi-Agent Confidence Predict Task Difficulty, or Only React to It?", earlier titled "Does Agent Confidence Entropy Predict Task Difficulty?"; latest archive Zenodo 10.5281/zenodo.24519260, version 0.6.3) is reviewed once more for findings, rigor and wording, then submitted to a legitimate peer-reviewed journal or conference, with proof of the venue's peer review and editorial board kept on file.
- For: the author (Mang-yin Mo), who needs a peer-reviewed record of this work and a running record of its citations.
- In: an independent scientific and language review of version 0.6.3 and the fixes it finds; a ranked shortlist of legitimate peer-reviewed venues with evidence of their review process and editorial board; a submission package for the chosen venue; one preprint posting; a dated log of Google Scholar citation counts.
- Out: new experiments or a changed pre-registered outcome; paying a venue fee without the author's go; any venue with no verifiable peer review; pressing Submit for the author (a licence grant is the author's act); the "Caltech paper" (left out by the author on 2026-12-15, until the author opens a ticket for it).
- Found by: specification — "review or refine the quality of the findings, & scientific rigor, language & wording on the latest Zenodo publication and publish it"
- Could not read: the "Caltech paper" (no file, link or title; left out by the author's answer, so not needed); the outlets the author offered to recommend (not yet given).

## Decision flow

```mermaid
flowchart TD
  classDef df-decided fill:#dcfce7,stroke:#16a34a,color:#14532d
  q1["decided: Q1 Which paper is<br/>the 'Caltech paper', and<br/>should it be worked now? —<br/>answer: …"]:::df-decided
  r_R6["R6"]
  q1 -->|blocks| r_R6
```
*Legend:* green **decided** · plain box: a requirement id of the PVR. Arrows mean "recommends", "blocks" or "follows", as each is labelled.
<!-- diagram-inspected: yes -->

## Questions

### Q1. Which paper is the 'Caltech paper', and should it be worked now?

- What happened: The task names a 'Caltech paper' to keep pushing toward a peer-reviewed venue. No file, link or title for it is in the task, the repository or any company task.
- Step: Inputs and dependencies
- Background: The task also names the Perturb-seq paper (Zenodo 10.5281/zenodo.24519260), which is held in the repository and is the same work as the 'Agent Confidence Entropy paper' under its earlier title. Each paper gets its own ticket and its own requirements.
- Why asked: Without the manuscript nothing can be reviewed or matched to a venue, and the scope of this ticket has to be fixed before its requirements are approved.
- Choices:
  - a) Attach it: You attach the manuscript (or its link) and title to CONA-146. A separate ticket is opened for it with its own requirements; this ticket continues with the Perturb-seq paper in parallel.
  - b) Leave it out for now: This ticket covers only the Perturb-seq paper. The Caltech paper is not reviewed or submitted until you open a ticket for it.
  - c) It is the same paper: The 'Caltech paper' is the Perturb-seq paper; nothing else is needed and the affiliation on the manuscript is checked in the review.
- Suggested: Attach it
- Risk: If the manuscript is long or its data is not available, its ticket starts with a review of the text only.
- Status: decided, Leave it out for now (By: Mang-yin Mo (author))

Source: [questions.jsonl#Q1](https://github.com/supmo668/bioFM/blob/main/workstreams/perturb-seq-peer-review/define/questions.jsonl#Q1)

## PVR

Source task: CONA-146. Status: final draft, awaiting the author's approval.

### Human input

- Requested by: matthew-mo
- Engineering owner: matthew-mo
- 2026-12-15 (CONA-146, description): "You're authorized all resources needed to review or refine the quality of the findings, & scientific rigor, language & wording on the latest Zenodo publication and publish it as pre-print in peer-reviewed journals."
- 2026-12-15 (CONA-146, description): "Work on getting the Agent Confidence Entropy paper republished in a legitimate peer-reviewed journal or peer-reviewed conference proceedings (not a preprint repository), along with proof of the peer-review process and editorial board, and I can recommend some outlets."
- 2026-12-15 (CONA-146, description): "keep pushing the Caltech paper toward submission at a peer-reviewed venue as well, and save any Google Scholar citation counts as they come in."
- 2026-12-15 (CONA-146, card eebb5707-133c-41a6-b340-e9f9fab9f8e4, Q1 "Which paper is the 'Caltech paper', and should it be worked now?"): "Leave it out for now"

### Agent assumptions

- A1. The "Agent Confidence Entropy paper" and "the latest Zenodo publication" are one work: the Perturb-seq paper, whose earlier title was "Does Agent Confidence Entropy Predict Task Difficulty?" and whose latest archive is version 0.6.3 (Zenodo DOI 10.5281/zenodo.24519260). Evidence: the repository's citation block and the paper's version history.
- A2. "Publish it as pre-print in peer-reviewed journals" means two things: one preprint posting, and a submission to a peer-reviewed venue. A preprint server is not peer review, so the two are separate requirements.
- A3. "Authorized all resources" covers agent work and research. It does not cover paying a venue fee, granting a licence to a venue, or pressing Submit: each of those stays the author's act, asked on a card when it is due.
- A4. Acceptance is the venue's decision and cannot be promised. The delivery is reviewed on a completed submission with proof, not on acceptance.
- A5. The review may change wording, presentation and the statement of limits. It does not change a pre-registered hypothesis, threshold, run or outcome. A finding that would need a new experiment is reported and opens a new ticket.
- A6. The standing rule of the paper's earlier work holds: exactly one preprint server, and every archive version is published only on the author's go.
- A7. The engineering owner is matthew-mo, the only person registered for this repository.
- A8. The "Caltech paper" is a different paper that only the author holds. Decided 2026-12-15 (Q1, approval-log row 6): it is left out of this ticket; work on it starts only when the author opens a ticket for it (R6).

### Vision

The Perturb-seq paper is reviewed once more as a referee would review it, revised where the review finds a defect, and submitted by its author to a legitimate peer-reviewed venue chosen from an evidenced shortlist. Proof of the venue's peer-review process and editorial board is kept on file, one preprint makes the work visible to Google Scholar, and a dated log records its citations.

### Goals & success metrics

1. The manuscript passes an independent pre-submission review: every blocking finding in the review report is marked "fixed", or "not changed" with a reason the author accepted on a card; each finding marked "out of scope: new ticket" names its ticket. (R1, R2)
2. The author chooses a venue from a shortlist of at least five legitimate peer-reviewed venues, each with links that prove its peer-review process and editorial board. (R3)
3. The manuscript is submitted to the chosen venue: the venue's submission receipt, with its manuscript number and date, is on file. (R4)
4. A peer-review evidence file exists for the chosen venue and grows with each editor or reviewer message. (R5)
5. The author's decision to leave the Caltech paper out is recorded, and no Caltech work is in this delivery. (R6)
6. Exactly one preprint of the manuscript is public and cross-linked with the Zenodo record, or the reason it is not posted is recorded. (R7)
7. The citation log names its tracked papers (the Perturb-seq paper under all its DOIs) and, through the delivery date, holds one dated entry per calendar month per tracked paper, each naming its source. (R8)

### Out of scope

- New experiments, new data, or any change to a pre-registered hypothesis, threshold, run or outcome.
- A promise of acceptance, or a venue with no verifiable peer review or no named editorial board.
- Paying a fee, granting a licence or pressing Submit on the author's behalf.
- A second preprint server.
- The review, revision, submission or citation tracking of the Caltech paper: left out by the author on 2026-12-15 (Q1); it starts when the author opens a ticket for it.
- Answering reviewers' comments after a decision that follows peer review: that opens a new ticket when the decision arrives.
- Citation entries after the delivery date: they continue as a recurring task opened at delivery.
- Automated reading of Google Scholar pages where its terms forbid it.

### Constraints

- The author is the single author and holds every account (venue, preprint server, Google Scholar, ORCID).
- The manuscript is public under CC BY 4.0 at Zenodo and Figshare with the author named. A venue that forbids a prior public version is not eligible. A double-blind venue (one where reviewers do not see the author's name) is eligible only if its own rules, as read and recorded in R3, accept an anonymised copy while a named version is public; otherwise R3 lists it as excluded with that reason.
- Every figure, number and claim in the manuscript comes from the recorded run; the reproduction check of the repository must still pass after any revision.
- Use of language-model assistance in the work and its writing is disclosed as each venue's policy requires.
- A changed manuscript is archived as a new version of the existing Zenodo and Figshare records, on the author's go, before it is submitted or posted. For a double-blind venue the author may decide on a card to archive after submission instead; that decision is recorded.
- A double-blind venue (TMLR, ICML) needs a submitted file that does not name the author or link to the named versions; the package for such a venue is an anonymised copy.
- Dates that bind (read 2026-12-15): ICML 2027 abstract 2027-01-14 and paper 2027-01-22; ISMB/ECCB 2027 2027-01-14. Rolling journals (TMLR, PLOS ONE, Scientific Reports) have no deadline. TMLR and ICML take submissions through OpenReview (the submission site both use); an account there without an institutional e-mail can take up to two weeks to activate, and ICML suggests creating it by 2026-12-31. If ICML is to stay possible, the author creates that account by 2026-12-31, ahead of R1 and R2.
- Fees read on 2026-12-15: TMLR none; ICML 2027 requires at least one author to buy a virtual registration (price not read); PLOS ONE USD 2,477; ISMB/ECCB USD 1,052 plus registration; Scientific Reports USD 2,850. A fee is the author's decision.
- arXiv needs a personal endorser for this author. Research Square is open without one and its pages confirm CC BY 4.0, no fee and Google Scholar indexing; a preprint posted there is not removed without cause.
- Google Scholar offers no programmatic access; only its single public profile page may be read by software. The profile, its citation alert and a dated copy of it are the author's steps.

Research: `research/research-brief.md` (three questions, 2026-12-15). Starting point for R3: TMLR, ICML 2027, PLOS ONE, ISMB/ECCB 2027, Scientific Reports, in that order. Baseline for R8 on 2026-12-15: 0 independent citations in every open source read.

### Inputs held / missing

| Input | Kind | Named in | Status | Where held / gate | Needed by |
|---|---|---|---|---|---|
| Perturb-seq manuscript, version 0.6.3, with its run artifacts | data | CONA-146 description ("the latest Zenodo publication") | held | the repository (project perturb-seq-eval) and Zenodo DOI 10.5281/zenodo.24519260 | R1, R2, R4 |
| The "Caltech paper" manuscript | data | CONA-146 description | waived | approval-log row 6 (interaction eebb5707-133c-41a6-b340-e9f9fab9f8e4 on CONA-146, answer "Leave it out for now") | R6 |
| Outlets the author recommends | data | CONA-146 description ("I can recommend some outlets") | owner-only | same interaction (optional step); R3 proceeds without them | R3 |
| Zenodo and Figshare deposit tokens | credential | earlier publication work | held | the organization's secret store, by the names the publishing runbook records | R2 |
| Account at the chosen venue's submission system | account | follows from R3 | owner-only | asked when the venue is chosen (R4's card); the author submits, so no agent needs it | R4 |
| Account at the preprint server | account | follows from R7 | owner-only | asked with R7's card; the author posts, so no agent needs it | R7 |
| Google Scholar profile of the author | account | CONA-146 description | owner-only | asked with R8's first entry; open sources are used meanwhile | R8 |

### Terms

- Card: a question posted to the author on the task, answered there or in Slack.
- Go: the author's approval on a card.
- Predatory signal: any of no named editorial board, no stated peer-review process, guaranteed acceptance, or a fee with no review.
- Reproduction check: the repository's test that recomputes every reported number from the recorded run.
- CTO: the engineering coordination agent running this task for matthew-mo.
- No answer: a card unanswered 14 days after it was raised. The item is then recorded as "stopped: awaiting author" with the date, and the delivery is reviewed on what is complete. This holds for every card in R2, R3, R4, R6 and R7.

### Requirements

#### R1: Independent pre-submission review
Story: As the author, I want a referee-style review of version 0.6.3, so that defects in the findings, the rigor or the wording are found before a venue's reviewers find them.
Acceptance:
- Given version 0.6.3 of the manuscript, when the review is complete, then a review report lists each finding with its location, its severity (blocking, major, minor) and a proposed fix.
- Given the review report, when I read it, then it covers the findings and their support, the statistics, the stated limits, the references and the language as separate sections.
- Given a finding that would need a new experiment or a changed pre-registered outcome, when it is reported, then it is marked "out of scope: new ticket" and is not applied.

#### R2: Revised manuscript
Story: As the author, I want every blocking and major finding fixed or answered in writing, so that the submitted manuscript is the strongest honest version of this study.
Acceptance:
- Given the review report, when the revision is complete, then each blocking or major finding shows "fixed" with the change, or "not changed" with a written reason.
- Given the revised manuscript, when the repository's reproduction check runs, then every reported number matches the recorded run.
- Given the revised manuscript, when it differs from version 0.6.3, then a change list names each change with its location.
- Given the change list, when it is checked against the pre-registration, then no entry alters a pre-registered hypothesis, threshold, run or outcome.
- Given a revised manuscript, when the author gives the go on a card, then it is published as the next version of the existing Zenodo and Figshare records.
- Given the author declines the go, when that is recorded, then the revision is not archived and R4 is built from version 0.6.3 with the recorded reason.

#### R3: Venue shortlist with proof
Story: As the author, I want a ranked shortlist of legitimate peer-reviewed venues, so that I can choose where to submit with the evidence in front of me.
Acceptance:
- Given the shortlist, when I read it, then it has at least five venues, each with its fit, fee, prior-publication and preprint policy, time to first decision, next deadline and indexing.
- Given a venue on the shortlist, when I follow its two proof links, then one shows the venue's peer-review process and the other its named editorial board or programme committee.
- Given a venue with a predatory signal, when the shortlist is built, then it is listed as excluded with the reason.
- Given outlets I recommended, when the shortlist is built, then each appears on it or among the exclusions with the reason.
- Given the shortlist, when I answer one card, then one venue is recorded as chosen.
- Given the chosen venue rejects the manuscript without review, or I decline its fee, when that is recorded, then the next shortlisted venue is proposed on one card and R4 repeats for it.

#### R4: Submission package and submission
Story: As the author, I want a complete package for the chosen venue, so that submitting takes me one sitting.
Acceptance:
- Given the chosen venue, when the package is ready, then it holds the manuscript in the venue's format, the cover letter, the required statements (data and code availability, prior versions with their DOIs, pre-registration, language-model assistance, competing interests) and a field-by-field guide to the submission form.
- Given the package, when it is checked against the venue's author guidelines, then a checklist shows each guideline item as met.
- Given the package, when I submit it and answer the card "Submitted", then the venue's receipt with the manuscript number and date is on file.

#### R5: Peer-review evidence file
Story: As the author, I want proof of the peer-review process and the editorial board in one place, so that I can show a third party that the venue is peer reviewed.
Acceptance:
- Given the chosen venue, when the evidence file is opened, then it holds dated copies of the venue's peer-review policy page and editorial-board page, with their links.
- Given the submission, when the venue sends a receipt, an editor assignment, reviews or a decision, then each is added with its date.
- Given the evidence file, when a third party reads it, then each item names its source and the date it was captured.

#### R6: The Caltech paper is left out
Story: As the author, I want this ticket to cover only the Perturb-seq paper, so that the Caltech paper waits until I open a ticket for it.
Acceptance:
- Given I chose to leave the Caltech paper out, when this PVR is approved, then that decision is recorded with its date and the card that carries it.
- Given the delivery is reviewed, when its contents are listed, then no review, revision, submission or citation entry for the Caltech paper is in it.

#### R7: One preprint
Story: As the author, I want exactly one preprint of the manuscript, so that Google Scholar indexes the work without a duplicate record.
Acceptance:
- Given the chosen venue's preprint policy allows a preprint, when the proposal is made, then it names one server and the reason.
- Given I post the preprint and answer the card "Posted", when the record is checked, then the preprint's link and date are on file.
- Given the preprint is public, when I open the Zenodo record, then it links to the preprint and the preprint links to it.
- Given the chosen venue forbids a preprint or no eligible server is open, when that is found, then the reason is recorded and no preprint is posted.

#### R8: Citation log
Story: As the author, I want a dated record of citation counts, so that I can show how the work is cited over time.
Acceptance:
- Given the tracked papers named in the log, when a calendar month ends, then the log has a new dated entry per paper with the count from each source and the link that verifies it.
- Given Google Scholar shows a count for a paper, when an entry is made, then the entry carries that count and a dated capture of the page, made in a way Google Scholar's terms allow.
- Given a source cannot be read, when the entry is made, then it says "not read" for that source instead of a number.

### Open questions

- A1 to A7 above are open until the author confirms them on the final approval.
- What a double-blind venue accepts as anonymisation when an identical named version is public. Owner: the CTO, answered in R4 from the chosen venue's own rule before the package is built.
- Whether the Zenodo and Figshare records, which label themselves "preprint", count as a preprint-server posting at the chosen venue and server. Owner: the CTO, answered in R3 and R7 from each rule.
- Whether Google Scholar counts citations to a manually added profile entry. Owner: the CTO, answered by the first R8 entries.

## Decisions

| Id | Decision | By |
|---|---|---|
| [Q1](https://github.com/supmo668/bioFM/blob/main/workstreams/perturb-seq-peer-review/define/questions.jsonl#Q1) | Which paper is the 'Caltech paper', and should it be worked now? → Leave it out for now | Mang-yin Mo (author) |
| [row 1](https://github.com/supmo668/bioFM/blob/main/workstreams/perturb-seq-peer-review/approvals.md) | A1: the Agent Confidence Entropy paper and the latest Zenodo publication are one work, the Perturb-seq paper (version 0.6.3, DOI 10.5281/zenodo.24519260) | Agent · assumed |
| [row 2](https://github.com/supmo668/bioFM/blob/main/workstreams/perturb-seq-peer-review/approvals.md) | A3: 'authorized all resources' covers agent work and research; a venue fee, a licence grant and pressing Submit stay the author's acts, each asked on a card | Agent · assumed |
| [row 3](https://github.com/supmo668/bioFM/blob/main/workstreams/perturb-seq-peer-review/approvals.md) | A5: the review may change wording, presentation and stated limits; no pre-registered hypothesis, threshold, run or outcome changes | Agent · assumed |
| [row 4](https://github.com/supmo668/bioFM/blob/main/workstreams/perturb-seq-peer-review/approvals.md) | A8: the Caltech paper is a different paper and gets its own ticket; this PVR only routes it (R6) | Agent · assumed |
| [row 5](https://github.com/supmo668/bioFM/blob/main/workstreams/perturb-seq-peer-review/approvals.md) | Found by: specification | Agent · assumed |
| [row 6](https://github.com/supmo668/bioFM/blob/main/workstreams/perturb-seq-peer-review/approvals.md) | Q1: the Caltech paper is left out of this ticket; it is not reviewed or submitted until the author opens a ticket for it | Human |

## Open questions

none
