# reviewer-ux summary (CONA-168, branch perturb-seq-peer-review-cona146)

reviewer-ux: 0

BASE_REF: origin/main. HEAD: e8ae712d. Live tree clean.

## Gate

The diff was classed `user-facing (default globs (user_facing_paths unset))`. The only match is
11 `.html` files under `projects/perturb-seq-eval/paper/peer_review/evidence/*/`, plus one
`.html.gz` that the glob does not match:

- tmlr, icml-2027, ismb-eccb-2027, jmlr, plos-one: `peer_review-2026-12-17.html`, `editorial_board-2026-12-17.html`
- scientific-reports: `peer_review-2026-12-17.html` (and `editorial_board-2026-12-17.html.gz`)

These are saved third-party venue policy pages, kept as proof. Their sha256 is recorded in
venues.yaml. They are not served by anything. They were not opened for editing and were not changed.

## No route or UI

- No `playwright.config.*` anywhere in the repo (outside node_modules).
- No tracked app route, page or component files (`routes/`, `pages/*.tsx|jsx`, `ui/`, `web/`, `frontend/`).
- The other changed files are Python (scripts/peer_review/{check,citations,render}.py, tests), YAML, Markdown and workstream docs.

So there was nothing to drive with Playwright, and no screenshots were taken.

## Checked instead: the two rendered Markdown pages

projects/perturb-seq-eval/paper/peer_review/venues.md (90 lines) and review_report.md (274 lines):

| Check | venues.md | review_report.md |
|---|---|---|
| Tables: header, delimiter row, same column count on every row, trailing pipes, blank line after | pass (9-col shortlist, 2-col Excluded) | pass (4-col section summary) |
| Heading levels without skips (# then ## then ###) | pass | pass |
| Balanced inline code and bold markers per line | pass | pass |
| Committed page equals a fresh `render.py` output from the committed YAML | pass (byte-identical) | pass (byte-identical) |
| Proof paths in the page exist in the tree | pass (incl. `scientific-reports/editorial_board-2026-12-17.html.gz`) | n/a |

The re-render ran on copies of the YAML and render.py in a temp dir outside the repo.

review_report.md content checks:

- `### F04 (major, out_of_scope)`, Notes: `Ticket: CONA-172.` (l.40-45): pass
- `### F05 (major, out_of_scope)`, Notes: `Ticket: CONA-173.` (l.47-52): pass
- 40 findings, F01 to F40 in order. The section summary table agrees with the headings in every row
  (findings_support 0/0/1, statistics 0/3/4, limits 0/2/3, references 0/4/5, language 0/1/17).
  Statuses: 37 open, 2 out_of_scope (F04, F05), 1 not_changed (F40).

## Findings

None (0).

## Process note

My first re-render attempt used `uv run` from inside the project dir. It created an untracked
`projects/perturb-seq-eval/uv.lock` and an ignored `.venv` (both timestamped 2026-12-17 05:13:37Z).
I deleted both right away. `git status` is clean, and the re-render was then run from outside the repo.
