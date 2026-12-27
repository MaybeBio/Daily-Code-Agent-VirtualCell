---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: organ-chip-sim
project: bioFM
diff_base: origin/main
gate_start: 8357f7ad3ee46cbd2184a8bbff362a09b5ad4dfe
hash_a: 59bfafb0e3be2cf610172577bc821206a23b63e7b6c2f9a335ecbdeef3062f6a
hash_b: c208a54b5071b9066c8f4a6e2d1efc519148ef78c1c2c5cf5dea9ea92bb72eb3
hash_c: 3009c6893768f4ee7182a43b3da77081b72910efc3927568f2822a1a81c3c5f8
hash_d: 3009c6893768f4ee7182a43b3da77081b72910efc3927568f2822a1a81c3c5f8
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 4f57d5c056c21e76c2dbc4ab320fbe1d3d5e61623df2dd250e7f07d2e52bf6e3
test_result: pass
test_attempts:
  - "batch=whole attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
date: 2026-12-24T01:33:07Z
---

# Receipt: pr-prep — bioFM

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 59bfafb — artifact entering the gate (at 8357f7a)
- E (final):    4f57d5c — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  c208a54
- C (triage):    3009c68
- D (principal): 3009c68 — auto-approved — no principal 1B1

## Review Summary
pr-prep QG: 4 findings (1 HIGH, 1 MEDIUM, 2 LOW) all fixed; design-only EnvOpt revision, no scope reopened; reviewer-ux: skipped (not-user-facing); lenses: ml; roster: reviewer-code reviewer-security reviewer-design reviewer-test reviewer-ml
