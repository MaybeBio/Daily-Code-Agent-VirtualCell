---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: lung-on-chipsim-delivery-review-haca158
project: lung-on-chipsim
diff_base: origin/main
gate_start: 6771f30fb39fad56e424d47b4f2223d3db5ffc7a
hash_a: d861f6937cee10086760df2a3e070ab086a4136c2cc908e1338f9f64cae45ca1
hash_b: 557c8bdeaf72c28ccf7005207ffd539583b32a58dc1997e02c9d524efcb38c9b
hash_c: 8a5b125a4293bbb777172b6f381f6dea6814de3b11d8132021076206e24ff69e
hash_d: 8a5b125a4293bbb777172b6f381f6dea6814de3b11d8132021076206e24ff69e
hash_d_source: "auto-approved — no principal 1B1"
hash_e: d861f6937cee10086760df2a3e070ab086a4136c2cc908e1338f9f64cae45ca1
test_result: pass
date: 2026-12-18T00:24:54Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): d861f69 — artifact entering the gate (at 6771f30)
- E (final):    d861f69 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  557c8bd
- C (triage):    8a5b125
- D (principal): 8a5b125 — auto-approved — no principal 1B1

## Review Summary
PR #73 delivery review docs at 6771f30; review scoped to eb74353..6771f30 (CTO fixes for findings 1-3); all 3 fixes verified, 0 findings >=80; tests 1077 passed 6 skipped; reviewer-ux: skipped (docs only, default globs)
