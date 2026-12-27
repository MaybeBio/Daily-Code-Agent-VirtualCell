# UX review — perturb-seq-peer-review-cona146 @ d7eca24a
reviewed: head d7eca24a9d14729b194a52248091b6c6ae2d0682 tree 52f87aec33591a1dcb0d7c2a2df08dcd5c3fc99a
ux verdict: user-facing (default globs (user_facing_paths unset); base origin/main)
config: none (no playwright.config.* in the repo outside node_modules)   viewports: n/a
trace: none (no app, nothing executed)

reviewer-ux: 0

## Gate match

The only files matching the default globs are 11 saved third-party venue policy pages under
`projects/perturb-seq-eval/paper/peer_review/evidence/*/` (`*.html`; tmlr, icml-2027,
ismb-eccb-2027, jmlr, plos-one: peer_review + editorial_board; scientific-reports: peer_review).
They are proof captures whose sha256 is pinned in venues.yaml. Nothing serves them; they are
not routes, pages or components.

## Why no routes / smoke specs apply

- No `playwright.config.*` and no `test:e2e` script anywhere in the repo.
- No app route, page or component file in the diff (`ui/`, `web/`, `frontend/`, `pages/`,
  `components/`, `views/`, `*.tsx|jsx|vue|svelte|css|scss`): none.
- The rest of the diff is Python (scripts/peer_review/*.py, tests), YAML, Markdown and
  workstream/context docs.
- So no existing specs to select, no acceptance line maps to a URL, and no screenshots exist.
  The CRITICAL "no Playwright config" rule targets a user-facing app diff; this diff has no app.

## Delta since the prior gate (e8ae712d / receipt ...-c97e3cd)

Changed since then: check.py, citations.py, test_peer_review.py, AND.md, an instinct file and
the prior QGR receipt + its ux/summary.md. No evidence HTML, no rendered page
(venues.md, review_report.md), no YAML and no render.py changed, so the prior gate's
rendered-Markdown checks (tables, heading levels, byte-identical re-render, proof paths) still
hold for the same bytes and were not repeated.

Live tree clean; no scratch worktree was needed (nothing to execute).

Findings: 0
