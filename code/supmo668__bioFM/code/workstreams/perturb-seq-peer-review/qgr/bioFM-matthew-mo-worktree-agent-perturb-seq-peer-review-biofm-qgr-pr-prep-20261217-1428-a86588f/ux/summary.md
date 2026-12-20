# UX review — perturb-seq-peer-review-p2-cona146 @ 30e46043
reviewed: head 30e46043b23224b2d9dedadefb65ca5cb010895a tree 301617af39224f57de6c81bef57b12d152f6ad2d
ux verdict: user-facing (default globs (user_facing_paths unset); base origin/main, merge-base 0a328c21)
config: none (no playwright.config.* in the repo outside node_modules)   viewports: n/a
trace: none (no app, nothing executed)

reviewer-ux: 0

## Gate match

The only files matching the default globs are 5 saved third-party venue policy pages under
`projects/perturb-seq-eval/paper/peer_review/evidence/tmlr/` (`*-2026-12-17.html`:
acceptance_criteria, author_guide, faq, home, submissions). They are proof captures whose
sha256 is pinned in venues.yaml / review_report.yaml. Nothing serves them; they are not
routes, pages or components.

## Why no routes / smoke specs apply

- No `playwright.config.*` and no `test:e2e` script anywhere in the repo.
- No app route, page or component file in the diff (`ui/`, `web/`, `frontend/`, `pages/`,
  `components/`, `views/`, `*.tsx|jsx|vue|svelte|css|scss`): none.
- The rest of the diff is Python (scripts/peer_review/check.py, render.py, tests), YAML,
  Markdown, the runbook, the usage page and workstream docs.
- So there are no specs to select, no acceptance line maps to a URL, and no screenshots exist.
  The CRITICAL "no Playwright config" rule targets a user-facing app diff; this diff has no app.

## Rendered-Markdown check (the pages a person reads)

- `render.py venues` and `render.py review`, run into a scratch copy of `paper/peer_review/`,
  give bytes identical to the committed `venues.md` and `review_report.md`.
- `check.py venues` and `check.py review` exit 0 at this head.

Live tree clean; no scratch worktree was needed (nothing to execute in a browser).

Findings: 0
