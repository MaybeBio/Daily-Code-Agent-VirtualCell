<!-- hacp-render: delivery -->
# Delivery review — lung-on-chipsim pre-print

<!-- review-pdf: delivery.pdf -->
> **PDF:** delivery.pdf (attached) · **Markdown source:** [delivery.md](https://github.com/supmo668/bioFM/blob/main/workstreams/lung-on-chipsim-preprint/review/delivery.md)

## Ask

> Accept or reject the delivery of the lung-on-chipsim pre-print by 2026-12-23; 0 criteria not met.
> Accepting does two things: the unpublished Zenodo draft (reserved DOI `10.5281/zenodo.25265659`)
> is published, which cannot be undone, and the author line is confirmed as printed
> (Mang-yin Mo, ORCID 0009-0009-5233-3142, no affiliation).
> Rejecting leaves the draft unpublished; say what to change.

## Bottleneck decision

> Accept or reject: every criterion is met. The one irreversible step, publishing the Zenodo
> record, waits on this answer. Submitting to arXiv is not part of it and stays your own act.

## Try it

This delivery is a paper, not an application, so there is no hosted UI. Read these instead:

- **The paper** (6 pages, the file on the Zenodo draft):
  [lung-on-chipsim-preprint-v0.11.0-ca63948.pdf](https://paperclip.syntropyhealth.bio/api/attachments/2ed9baab-ad77-4033-9afa-d81e32dcd17e/content)
- **The deck** (12 slides): [walkthrough deck](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/qa/walkthrough-lung-on-chipsim-preprint-deck.md),
  with its [speaker notes](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/qa/walkthrough-lung-on-chipsim-preprint-notes.md)
- **The figures:** the two under *Evidence* below

## Structure visual

```mermaid
flowchart TD
  classDef existing fill:#f1f5f9,stroke:#94a3b8,color:#334155
  classDef new fill:#dcfce7,stroke:#16a34a,color:#14532d
  classDef decision fill:#e0f2fe,stroke:#0284c7,color:#0c4a6e
  before["Before: tracked verdicts and a decision log, no manuscript"]:::existing --> paper["After: 6-page PDF built in CI from tracked files"]:::new
  paper --> draft["After: Zenodo draft, DOI reserved, unpublished"]:::new
  draft --> call{"accept or reject"}:::decision
```

Switch this block to Preview to see the diagram.
*Legend:* grey **existing** · green **new** · blue **decision** · rhombus **choice**. Arrows mean "becomes, then goes to".
<!-- diagram-inspected: yes -->

## Success criteria and evidence

<!-- hacp-lint allow decision-flow: no decision is open; the only call is accept or reject, drawn in the structure visual -->

| # | Criterion | Requirements | Evidence | Status |
|---|---|---|---|---|
| 1 | Every reported number is reproducible. Measured by: 100% of numerals in the results sections resolve to a value derived by code from a tracked file; a changed input changes the PDF or fails the build | [R1](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md#r1-derived-numbers), [R5](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md#r5-subject-named-counts), [R6](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md#r6-generated-tables-and-figures) | [CI run 49721311577](https://github.com/supmo668/bioFM/actions/runs/49721311577) | met |
| 2 | Every citation is real and read. Measured by: 100% of bibliography entries carry a DOI that already appears in a tracked, ratified evidence file; 0 new sources | [R2](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md#r2-citations-already-in-evidence) | [CI run 49721311577](https://github.com/supmo668/bioFM/actions/runs/49721311577) | met |
| 3 | Nothing unratified reads as ratified. Measured by: 0 unlabelled occurrences of unratified material | [R3](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md#r3-forbidden-content), [R4](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md#r4-ratification-labels) | [CI run 49721311577](https://github.com/supmo668/bioFM/actions/runs/49721311577) | met |
| 4 | The bundle is submittable. Measured by: the arXiv packaging job is green and emits a bundle with a `.bbl` and the metadata file | [R8](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md#r8-submission-bundle) | [CI run 49721311615](https://github.com/supmo668/bioFM/actions/runs/49721311615) | met |
| 5 | A reviewer can evaluate it without the repository. Measured by: one HACP review page, a deck and the figures | [R7](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md#r7-stated-limits) | [this page, with the deck and the figures beside it](https://github.com/supmo668/bioFM/blob/main/workstreams/lung-on-chipsim-preprint/review/delivery.md) | met |

Both runs are on the trunk at `ca63948`, the commit the PDF above was built from. Run 49721311577
ran the paper check (`paper check: PASS`) and the test suite (1018 passed, 6 skipped). Run
49721311615 built the PDF and the arXiv bundle, and its check for lines wider than the margin passed.

## Evidence

<!-- infographic: workstreams/lung-on-chipsim-preprint/review/figures/pgp-verdicts.ig -->
![P-gp verdicts over the 26 roster compounds, literature alone and with FDA reviews](https://github.com/supmo668/bioFM/raw/HEAD/airdlc/context/lung-on-chipsim-preprint/review/pgp-verdicts.svg)
Source: [the paper's claims file](https://github.com/supmo668/bioFM/blob/HEAD/projects/lung-on-chipsim/paper/data/claims.json), derived from the tracked adjudication file

| P-gp verdict | Literature only | Literature and FDA reviews |
|---|---|---|
| Substrate (yes) | 3 | 4 |
| Non-substrate (no) | 0 | 2 |
| Unknown | 23 | 20 |
| Searched | 26 | 26 |

<!-- infographic: workstreams/lung-on-chipsim-preprint/review/figures/evidence-bars.ig -->
![Roster rows by the evidence bar their own citation reaches](https://github.com/supmo668/bioFM/raw/HEAD/airdlc/context/lung-on-chipsim-preprint/review/evidence-bars.svg)
Source: the 6 and the 2 are in [the paper's claims file](https://github.com/supmo668/bioFM/blob/HEAD/projects/lung-on-chipsim/paper/data/claims.json). The 18 is in [the re-audit ledger](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim/findings-staging/2026-11-02-roster-26-reaudit.md), whose per-row verdicts are unratified; it equals 26 minus 6 minus 2

| Evidence bar the row's own citation reaches | Roster rows |
|---|---|
| Measured exposure at the human target site | 6 |
| Relevant source, no target-site measurement | 18 |
| Wrong source, kept as a disclosed defect | 2 |

6 of 26 rest on measured target-site exposure — three of them from one 12-volunteer cohort (`10.1111/bph.15621`), two more from a single formulation study. The 2 wrong-source rows are kept by ruling, not by evidence.

## Limits

- **Nothing was run.** 0 simulation, fit or evaluation runs. The paper reports what documents support, not a model result.
- **The FDA verdicts are off-tissue.** Each was made in Caco-2 or transfected cells, not lung tissue. The paper makes no claim about P-gp in the lung.
- **The FDA source was added after the literature result was known.** The paper reports both results side by side; it does not yet label the second one as post hoc. That is in the version 2 scope ([HACA-493](https://paperclip.syntropyhealth.bio/HACA/issues/HACA-493)).
- **The paper is a draft by its own title page.** It says the text was drafted by a coding agent and is unratified. Accepting here publishes it with that label; it does not ratify the text.
- **Two sections are unratified and labelled so:** the per-row audit verdicts (only the count of 6 and the retention of the 2 are ruled) and the whole OCT1 section.
- **One adjudicator, no search protocol reported, no uncertainty intervals.** All three are version 2 scope.
- **Zenodo:** the sandbox rehearsal was skipped (no sandbox token). Figshare was only dry-run; nothing is deposited there.
- **The draft's contents were read back by the Worktree Agent, not by me.** I hashed the CI-built PDF (`4486c759…97e826`, 6 pages) and it equals the hash recorded for the draft. I did not query Zenodo myself.
- **Wording:** counts carry their subject noun by rule, so a few sentences read stiffly ("covered 26 compounds searched").

<details><summary>What was checked, and by whom</summary>

- Independent tests: 171 of 171 pass (written by the Test Author from the design only).
- Reviewer: one finding on the pre-print, fixed before the merge.
- Layout: the first build had a clipped table and two lines past the margin. Fixed in PR #68; the build now fails on any line more than 1 pt past the margin. I read all 6 pages of the corrected PDF.
- Publishing tools: the replace-files and publish commands landed in PR #67. Publish needs the deposit id typed as confirmation and compares each file's SHA-256 first.

</details>

## Links

- Receipts: [pre-print](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/qgr/bioFM-matthew-mo-worktree-agent-lung-on-chipsim-preprint-lung-on-chipsim-qgr-pr-prep-20261216-0214-27ba68b.md) · [layout fix](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/qgr/bioFM-matthew-mo-worktree-agent-lung-on-chipsim-preprint-lung-on-chipsim-qgr-pr-prep-20261216-0436-9b40b85.md)
- Changes: [PR #64 pre-print](https://github.com/supmo668/bioFM/pull/64) · [PR #65 Zenodo draft](https://github.com/supmo668/bioFM/pull/65) · [PR #67 publish path](https://github.com/supmo668/bioFM/pull/67) · [PR #68 layout fix](https://github.com/supmo668/bioFM/pull/68)
- [PVR](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md) · [Design](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/A-and-D.md) · [Plan](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PLAN.md) · [Approval log](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/approvals.md)
- Blueprint review: [HACA-162](https://paperclip.syntropyhealth.bio/HACA/issues/HACA-162)

## Open questions

none
