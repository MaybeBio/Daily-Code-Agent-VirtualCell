# Deck — the lung-on-chipsim pre-print

Archetype: delivery · Audience: review board · 12 minutes · Presenter: the principal
Speaker notes: [walkthrough-lung-on-chipsim-preprint-notes.md](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/qa/walkthrough-lung-on-chipsim-preprint-notes.md)

---

## Slide 1 — Terms used in this deck

Each term is defined in the [project index's Terms](https://www.notion.so/3e7749bd250d8140a751d01f6a820b7d).

| Term | In eight words or fewer |
|---|---|
| P-gp | a pump that moves drugs out of cells |
| Substrate | a drug that the pump moves |
| Roster | the 26 inhaled drugs studied |
| Verdict | yes, no, or unknown after a search |
| Off-tissue | measured in cells that are not lung |
| Ratified | approved by the author of record |
| Zenodo draft | a deposit with a DOI, not yet public |

---

## Slide 2 — The outcome and the ask

The pre-print is built and sits in an unpublished Zenodo draft.

| Item | State |
|---|---|
| Paper | 6 pages, built in CI |
| Success criteria met | 5 of 5 |
| Zenodo record | draft, DOI reserved |

**Ask:** accept, and the Zenodo record is published.

---

## Slide 3 — The request, and the paper's question

> "/v2r-loop research and execute end to end publication ready pre-print"
> — the board's request, 2026-11-30

The project models inhaled drugs crossing lung tissue on a chip.

**The paper's question:** can published literature fill a drug grouping fixed in advance?

---

## Slide 4 — Where the paper sits

```mermaid
flowchart TD
  classDef existing fill:#f1f5f9,stroke:#94a3b8,color:#334155
  classDef new fill:#dcfce7,stroke:#16a34a,color:#14532d
  classDef decision fill:#e0f2fe,stroke:#0284c7,color:#0c4a6e
  files["Tracked verdicts, roster, decision log"]:::existing --> code["Build code derives every number"]:::new
  code --> pdf["Paper PDF, built in CI"]:::new
  pdf --> draft["Zenodo draft, unpublished"]:::new
  draft --> call{"accept or reject"}:::decision
  call --> arxiv["arXiv, submitted by a person"]:::existing
```
*Legend:* grey **existing or outside this delivery** · green **new** · blue **decision** · rhombus **choice**. Arrows mean "feeds".

No number in the paper is typed by hand.

---

## Slide 5 — What the paper found

| P-gp verdict | Literature only | With FDA reviews |
|---|---|---|
| Substrate | 3 | 4 |
| Non-substrate | 0 | 2 |
| Unknown | 23 | 20 |

From the literature alone, the "no" group is empty, so nothing can be compared.

---

## Slide 6 — Decision: report the negative result

| | |
|---|---|
| Decision | which paper to write |
| Chosen | the negative result, with its method |
| Beat | a fitted-model paper: needs 80–100 hand-curated chip records; 0 exist |
| By | Human (the board approved the plan, 2026-11-30) |

---

## Slide 7 — Decision: add FDA reviews, keep both results

| | |
|---|---|
| Decision | use a second evidence source |
| Chosen | add FDA reviews; print both results |
| Beat | literature only: leaves the "no" group empty |
| By | Human (the board adopted it, 2026-12-08) |

Every FDA verdict is off-tissue.

---

## Slide 8 — Decision: Zenodo draft first, publish on approval

| | |
|---|---|
| Decision | when the record becomes public |
| Chosen | reserve the DOI; publish after this review |
| Beat | publish at once: a Zenodo record cannot be deleted |
| By | Human for Zenodo first; Agent · delegated (the CTO agent) for the hold |

---

## Slide 9 — What was checked

| Check | Result |
|---|---|
| Tests written without seeing the code | 171 of 171 pass |
| Paper check in CI | pass |
| Lines past the margin | 0 |
| Draft PDF equals the built PDF | same file fingerprint |

---

## Slide 10 — What the paper does not claim

- Nothing about P-gp in the lung.
- No model result: 0 runs were made.
- No ratified text: the title page says draft.

---

## Slide 11 — What happens next

| Step | Who |
|---|---|
| Accept: the Zenodo record is published | the board, then agents |
| Reject: the draft stays private; fix and review again | agents |
| Version 2, a rigor revision, then arXiv | agents, then a person |

**Ask:** accept or reject by 2026-12-23.

---

## Slide 12 — References

- The paper: [PDF, trunk build `ca63948`](https://paperclip.syntropyhealth.bio/api/attachments/2ed9baab-ad77-4033-9afa-d81e32dcd17e/content)
- Zenodo draft: reserved DOI `10.5281/zenodo.25265659` (resolves only after publishing)
- CI: [paper check and tests](https://github.com/supmo668/bioFM/actions/runs/49721311577) · [PDF and bundle](https://github.com/supmo668/bioFM/actions/runs/49721311615)
- Lung exposure cohort the audit leans on: Sadiq et al. 2021, [doi:10.1111/bph.15621](https://doi.org/10.1111/bph.15621)
- FDA reviews behind the three regulatory verdicts: NDA022383, NDA022522, NDA202450
