# Plan — lung-on-chipsim pre-print

Ordered from [`A-and-D.md`](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/A-and-D.md). Each step is one register unit (`.aiadlc/v2r/register.json`)
closed only when its sealed test passes under the referee. Status: **drafted for the blueprint
review**; nothing below has started.

| # | unit | satisfies | depends on | done when |
|---|---|---|---|---|
| 1 | U-001 claims manifest + number check + CLI | R1 | — | `python -m chipsim.paper claims` writes `paper/data/claims.json`; a mismatched or unmanifested numeral fails, named |
| 2 | U-002 subject-named macros | R5 | U-001 | every count renders with its subject; snapshot counts read as distinct canonical identities and as rows |
| 3 | U-004 forbidden-content check | R3 | — | an InChIKey, DB accession or `claude.ai` URL in `paper/` fails with file and line |
| 4 | U-009 protected-files guard | R9 | — | the four protected paths unchanged against the base; unresolvable base fails |
| 5 | U-005 ledger reader + label check | R4 | — | unlabelled unratified section fails, named; OCT1 needs "exploratory" |
| 6 | U-006 tables and figures | R6 | U-001, U-002, U-005 | one command writes two tables and two pgfplots figures; two runs byte-identical; 26-row evidence-bar table with two defects |
| 7 | U-003 reference check + `references.bib` | R2 | — | every entry has a DOI found in the evidence files; every cited key resolves |
| 8 | U-007 manuscript sections + structure check | R7 | 1–7 | limitations states the three zero run counts by macro; scope statement present |
| 9 | U-008 `arxiv.toml` + `CITATION.cff` | R8 | 8 | metadata resolves with no MISSING field; the CI packaging job emits the bundle, `.bbl` and PDF |

After step 9: `/phase-complete`, the HACP review brief (one review page, deck, figures) through
scribe-writer, then the delivery review. Submission to arXiv stays a separate ask (PVR A2).

Every step keeps the module loop green and runs `python -m chipsim.paper check` once it exists.
Step 1 also adds `chipsim/paper` to the `ty check` scope in `.github/workflows/chipsim-m1-inputs.yml`.
