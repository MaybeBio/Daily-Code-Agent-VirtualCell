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
gate_start: a1949258a91f4b2ef5faf814fc179d9b3727c57a
hash_a: 7961b648b006a11d2299f8ea9563b5a215afc0c42acc42b02f3b5db0bc360bea
hash_b: b945425d5c1518ae0c10d1a8d5863e72faf0c5c07853016c5234b2baf1418576
hash_c: eec6d04c852c33069b9284ed7d64f1fda36b5b6314345a7d308cf7de1a4f006c
hash_d: eec6d04c852c33069b9284ed7d64f1fda36b5b6314345a7d308cf7de1a4f006c
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 7961b648b006a11d2299f8ea9563b5a215afc0c42acc42b02f3b5db0bc360bea
test_result: pass
test_attempts:
  - "batch=whole attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
date: 2026-12-24T12:09:34Z
---

# Receipt: pr-prep — bioFM

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 7961b64 — artifact entering the gate (at a194925)
- E (final):    7961b64 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  b945425
- C (triage):    eec6d04
- D (principal): eec6d04 — auto-approved — no principal 1B1

## Review Summary
CONA-290: realign A&D+PLAN+EnvOpt research to re-approved full-initiative PVR (rows 13-14, 1b6972bb), re-synced onto origin/main (PR #123); 0 findings above threshold; docs-only, R1-R7 architecture/§2/build-order unchanged; design_docs_check: 12 requirements closed by 21 plan tasks; reviewer-ux: skipped (not-user-facing); lenses: ml; roster: design ml (code/security/test N/A — no code)
