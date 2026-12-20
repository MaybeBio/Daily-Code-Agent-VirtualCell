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
gate_start: 5f1e74ec8eb2c544be07adf05b97b6afdc413f25
hash_a: d861f6937cee10086760df2a3e070ab086a4136c2cc908e1338f9f64cae45ca1
hash_b: 54a4394b904099929e002e5356a4000256df8172ee1db0bdb00e6c0404535705
hash_c: c39b3b6986946f5d17ef7a436686beff89f5ced50d66342e024d05ca84bd4b8f
hash_d: c39b3b6986946f5d17ef7a436686beff89f5ced50d66342e024d05ca84bd4b8f
hash_d_source: "auto-approved — no principal 1B1"
hash_e: d861f6937cee10086760df2a3e070ab086a4136c2cc908e1338f9f64cae45ca1
test_result: pass
date: 2026-12-18T00:05:35Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): d861f69 — artifact entering the gate (at 5f1e74e)
- E (final):    d861f69 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  54a4394
- C (triage):    c39b3b6
- D (principal): c39b3b6 — auto-approved — no principal 1B1

## Review Summary
PR #73 delivery review docs at 5f1e74e; 3 prior fixes verified; 4 findings >=80 valid, not fixed (page body, CTO brief forbids edit), returned to CTO; tests 1077 passed 6 skipped; reviewer-ux: skipped (default globs (user_facing_paths unset))
