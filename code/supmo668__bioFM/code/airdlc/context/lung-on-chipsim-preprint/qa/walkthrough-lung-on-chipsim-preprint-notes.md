# Speaker notes — the lung-on-chipsim pre-print

Deck: [walkthrough-lung-on-chipsim-preprint-deck.md](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/qa/walkthrough-lung-on-chipsim-preprint-deck.md)

Links used below: **paper** = [the PDF](https://paperclip.syntropyhealth.bio/api/attachments/2ed9baab-ad77-4033-9afa-d81e32dcd17e/content) ·
**log** = [the approval log](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/approvals.md) · **check run** = [CI 49721311577](https://github.com/supmo668/bioFM/actions/runs/49721311577) ·
**build run** = [CI 49721311615](https://github.com/supmo668/bioFM/actions/runs/49721311615) ·
**task** = [HACA-158](https://paperclip.syntropyhealth.bio/HACA/issues/HACA-158)

## Terms

Defined in the [project index's Terms](https://www.notion.so/3e7749bd250d8140a751d01f6a820b7d). The deck uses:
P-gp, substrate, roster, verdict, off-tissue, ratified, Zenodo draft.

## In one minute

- **Problem** → the study fixed a grouping (P-gp substrate or not) before reading any data; could the literature fill it?
- **Done** → all 26 roster drugs searched; a 6-page paper built from tracked files, every number derived by code.
- **Decisive choice** → report the grouping as it came out (3 yes, 0 no, 23 unknown) instead of swapping it; then add FDA reviews as a second, named source (4, 2, 20).
- **Evidence** → 171 of 171 independent tests, the paper check and the build pass on the trunk.
- **Ask** → accept, and the Zenodo draft is published under its reserved DOI.

## Timing

| Slide | Title | Seconds |
|---|---|---|
| 1 | Terms used in this deck | 40 |
| 2 | The outcome and the ask | 50 |
| 3 | The request, and the paper's question | 40 |
| 4 | Where the paper sits | 60 |
| 5 | What the paper found | 80 |
| 6 | Decision: report the negative result | 70 |
| 7 | Decision: add FDA reviews, keep both results | 80 |
| 8 | Decision: Zenodo draft first, publish on approval | 60 |
| 9 | What was checked | 70 |
| 10 | What the paper does not claim | 70 |
| 11 | What happens next | 50 |
| 12 | References | 20 |
| | **Total** | **690 (11.5 minutes)** |

## Slide 1 — Terms used in this deck

- **Say** — Seven terms carry this talk. P-gp is a pump that moves some drugs out of cells; a drug it moves is called a substrate. The roster is our list of 26 inhaled drugs, and a verdict is what we concluded for one drug: yes, no, or unknown after a search.
- **Point** — "Unknown" is a result of a search, not a blank.
- **Evidence** — paper, Section 2, "Pre-registration".
- **Bridge** — With those words, here is the outcome.

## Slide 2 — The outcome and the ask

- **Say** — The paper exists: six pages, built by the CI pipeline from files in the repository. All five success criteria set at the start are met. It sits in a Zenodo draft with a DOI reserved, and nobody outside can see it yet. I am asking you to accept it, which publishes that record.
- **Point** — One decision today, and it is irreversible: publish or not.
- **Evidence** — check run; build run; the criteria table on the review page (task, document "proof-of-work").
- **If asked**
  - *Is anything public now?* → No. The record answers "not found" without a login (task comments, HACA-520).
  - *Can we fix it after publishing?* → Yes, as a new version under the same DOI family. The first version stays.
- **⚠ Weak point** — "Met" for criterion 5 is this review material itself; you are the judge of it.
- **Bridge** — First, what was actually asked for.

## Slide 3 — The request, and the paper's question

- **Say** — The whole brief was one line: research and execute, end to end, a publication-ready pre-print. The project behind it models how inhaled drugs cross lung tissue on a chip. The paper asks one question: can the published literature fill a drug grouping that was fixed in advance? Two weeks later you added a direction: deposit on Zenodo before arXiv, and look hard at the rigor.
- **Point** — "Publication ready" was read as a PDF plus a submission bundle, not a submission.
- **Decision and reasoning** — meaning of "publication ready" → PDF and arXiv bundle ⇒ submitting is a legal act under a person's account; alternative ⇄ agents submit, which they may not do; By: Human (accepted on the review card 2026-11-30, logged 2026-12-03 as row 5).
- **Evidence** — log, rows 1, 3 and 5.
- **Bridge** — Here is how the paper is put together.

## Slide 4 — Where the paper sits

- **Say** — On the left are three tracked files: the verdicts, the roster and the decision log. Build code reads them and derives every number. The pipeline turns that into the PDF, and the PDF went into the Zenodo draft. Your decision sits between the draft and the public. arXiv is after that, and a person does it.
- **Point** — No agent typed a number or a biological value into the paper.
- **Evidence** — paper, Section 2, "Derive at build time"; check run (the step "The pre-print checks pass").
- **If asked**
  - *What stops a hand-typed number?* → The check fails the build on any numeral in the results that is not declared from the claims file.
  - *Who gave the verdicts?* → The principal. Agents drafted from sources they had read; the principal ruled.
- **⚠ Weak point** — The check proves numbers match the tracked files. It does not prove the tracked verdicts are right.
- **Bridge** — So what do those files say?

## Slide 5 — What the paper found

- **Say** — From the published literature alone: three drugs are substrates, none is shown not to be, and twenty-three are unknown. A grouping needs both groups, and one is empty, so the planned grouping could not be used. Adding FDA review documents settles three more drugs and gives four, two and twenty.
- **Point** — The main finding is a negative one, and it was reported rather than replaced.
- **Evidence** — paper, Section 4 and Table 1.
- **If asked**
  - *Which drugs changed?* → Indacaterol became yes; roflumilast and aclidinium became no (log row 6).
  - *How sure is "mostly unknown"?* → 20 of 26 is 77%; a 95% interval is roughly 58% to 89% (computed for the rigor critique on the task; not in the paper).
- **⚠ Weak point** — Four against two is a populated grouping by rule only. It has almost no statistical power.
- **Bridge** — Three decisions shaped this. The first was what to write at all.

## Slide 6 — Decision: report the negative result

- **Say** — There were three papers we could have aimed at. The one we wrote reports the negative result with the method that produced it. The more ambitious one, a calibrated model, needs eighty to a hundred hand-curated records, and none exist.
- **Point** — We wrote the paper the evidence supports today.
- **Decision and reasoning** — scope → negative result plus method ⇒ buildable from ratified material; alternative ⇄ calibrated-model paper, which no agent can produce without human curation; process note alone ⇄ omits the only finding; By: Human.
- **Evidence** — log, row 2 (the agent's assumption) and row 5 (the board's approval, accepted 2026-11-30, logged 2026-12-03); [PVR](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md), assumption A1.
- **If asked**
  - *Is the bigger paper dropped?* → No. It stays the long-run target.
- **⚠ Weak point** — A negative result about what the literature contains is only as strong as the search, and the search protocol is not in the paper.
- **Bridge** — The second decision came when a new data source was connected.

## Slide 7 — Decision: add FDA reviews, keep both results

- **Say** — After the literature result was known, we read FDA review documents and found verdicts the literature lacked, including the first two "no" verdicts. You adopted them as a second named source. The paper prints both results side by side, and says each FDA verdict was made in intestinal or engineered cells, not lung.
- **Point** — The second source changes the headline, so the first result is kept beside it.
- **Decision and reasoning** — second source → adopt, report both ⇒ the grouping populates and the reader sees why; alternative ⇄ literature only, which keeps the pre-registered result pure but ignores known regulatory findings; By: Human.
- **Evidence** — log, row 6; paper, Section 3 "A second named source" and Section 7.
- **If asked**
  - *Is that not moving the goalposts?* → It was added after the fact, and the paper says the order. It does not yet use the words "post hoc"; version 2 will.
- **⚠ Weak point** — This is the paper's most contestable step. A sceptic can say the source was added because the first answer was unwelcome.
- **Bridge** — The third decision is about publishing.

## Slide 8 — Decision: Zenodo draft first, publish on approval

- **Say** — You asked for an archive deposit before arXiv. We made a Zenodo draft and reserved its DOI, but did not publish, because a published record cannot be deleted. Holding it paid off: the first PDF had a clipped table, and we replaced the file before anyone saw it.
- **Point** — Nothing irreversible has happened yet.
- **Decision and reasoning** — timing → publish after this review ⇒ the approved file is the published file; alternative ⇄ publish at once, which would have put the clipped PDF on permanent record; By: Human for Zenodo first (task, 2026-12-15), Agent · delegated for the hold.
- **Evidence** — log, rows 7 and 8; task comments of 2026-12-15 and 2026-12-16; [HACA-528](https://paperclip.syntropyhealth.bio/HACA/issues/HACA-528).
- **If asked**
  - *Was Figshare used?* → Only as a dry run. Nothing is deposited there.
- **⚠ Weak point** — The sandbox rehearsal was skipped for want of a sandbox token.
- **Bridge** — What tells us the file is sound?

## Slide 9 — What was checked

- **Say** — A separate agent wrote 171 tests from the design without seeing the code, and all pass. The paper check passes on the trunk. The build now fails if any line runs past the margin, and it reports none. The PDF in the draft has the same fingerprint as the one the pipeline built.
- **Point** — The checks cover faithfulness to the tracked files and the layout.
- **Evidence** — check run; build run; [HACA-413](https://paperclip.syntropyhealth.bio/HACA/issues/HACA-413); HACA-528.
- **If asked**
  - *Did anyone read the PDF?* → Yes, all six pages, after the layout fix.
- **⚠ Weak point** — The draft's contents were read back from Zenodo by the build agent, not independently by the CTO.
- **Bridge** — Now the limits.

## Slide 10 — What the paper does not claim

- **Say** — The paper makes no claim about what P-gp does in the lung. No simulation, fit or evaluation was run. And by its own title page the text is an unratified draft written by a coding agent.
- **Point** — Accepting publishes a labelled draft. It does not ratify the text.
- **Evidence** — paper, title page and Section 7.
- **If asked**
  - *Why publish a draft?* → To put a dated, citable record in place before the rigor revision. Reject if you would rather wait for version 2.
- **⚠ Weak point** — One adjudicator, no agreement statistic, no intervals in the paper. A reviewer will raise all three.
- **Bridge** — Here is the path from here.

## Slide 11 — What happens next

- **Say** — If you accept, the Zenodo record is published under the reserved DOI. If you reject, the draft stays private, we fix what you name and bring it back. Version 2 addresses the rigor points and waits on your answer to its requirements question. Submitting to arXiv remains yours to do.
- **Point** — The decision is accept or reject, by 23 December.
- **Evidence** — task; [HACA-493](https://paperclip.syntropyhealth.bio/HACA/issues/HACA-493).
- **Bridge** — Sources are on the last slide.

## Slide 12 — References

- **Say** — Everything cited is linked here.
- **Point** — Each claim in this talk traces to the paper, a CI run or the approval log.
- **Evidence** — the list below.

## Hard questions

| Question | Short answer | Evidence | Who decided |
|---|---|---|---|
| The "no" group exists only through verdicts made in gut or engineered cells. Is grouping a lung study by them a category error? | The paper does not use the grouping: nothing was run. It says the populated grouping describes documents, not lung. Whether to use it on the chip is undecided. | paper §4 "off-tissue", §7 | open |
| The FDA source was added after you saw the result. Why is that not a forking path? | It is post hoc. Both results are printed and the order is stated; the label is added in version 2. | paper §3; log row 6 | Human |
| How do we know the search could find a "no" at all? | We do not. No control compounds were run. Planned as the first version 2 experiment. | task, rigor critique | open |
| One person gave every verdict. Where is the agreement statistic? | There is none. A second adjudicator needs a person. | task, rigor critique | open |
| Is four against two a usable grouping? | Usable by the pre-registered rule; statistically it has almost no power. | paper Table 1 | Human (rule) |
| Why publish a text its own title page calls unratified? | For a dated record before revision. The label stays on it. | paper, title page | this review |
| Tests pass and numbers are derived. What independently verifies the six yes and no verdicts themselves? | Nothing independent. The principal ruled each one from a quoted source; the checks only prove the paper matches those rulings. | log row 6; paper §2 | Human |
| Who authorizes the irreversible publish, and where is it recorded? | This review. The answer is written to the approval log before the publish command runs. | log rows 7 and 8; task | this review |
| Two roster rows cite the wrong source. Why keep them? | The principal ruled to keep the roster at 26 and disclose both as defects. | paper §5 | Human |

## What we do not claim

- Nothing about P-gp in lung tissue.
- No model result; the simulator is built and has not been run.
- The per-row audit verdicts and the OCT1 section are unratified.
- **Agent · delegated, for you to overrule:** holding the draft unpublished until this review; accepting the builder's seven recorded deviations (design file, section 11), including the author line taken from the earlier paper's citation file.
- The interval of 58% to 89% is the CTO's calculation on the task, not a figure from the paper.

## References

- The paper: [PDF, trunk build `ca63948`](https://paperclip.syntropyhealth.bio/api/attachments/2ed9baab-ad77-4033-9afa-d81e32dcd17e/content)
- [Approval log](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/approvals.md) · [PVR](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md) · [Design](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/A-and-D.md)
- CI: [check run](https://github.com/supmo668/bioFM/actions/runs/49721311577) · [build run](https://github.com/supmo668/bioFM/actions/runs/49721311615)
- Sadiq et al. 2021, [doi:10.1111/bph.15621](https://doi.org/10.1111/bph.15621) (cited in the paper)
- FDA review documents NDA022383, NDA022522, NDA202450 (cited in the paper by application number; read through the GXL corpus)
