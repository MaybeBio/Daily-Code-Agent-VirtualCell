---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: devops
project: biofm
diff_base: origin/main
gate_start: bb96f82b4aa1f3f93624a077306225b0624162ff
hash_a: e2d30343bceda6ec9d682f28e33deaa051bca6f9a2a0ba6010743c79e4af981c
hash_b: 12579d8c98a0d9b8db297a6479c2d877ec34aa2bb41cd1b8c6867f652eb5859c
hash_c: d085572d5fba63c258f03f4808f5ee0b074f51f23771626da44d7f91fb5d68de
hash_d: d085572d5fba63c258f03f4808f5ee0b074f51f23771626da44d7f91fb5d68de
hash_d_source: "auto-approved — no principal 1B1"
hash_e: a08cff425d78dda8dc4ec6b3c62a16dda6f63f73a7991d922f4b05ffc2f28a4e
test_result: pass
date: 2026-12-17T17:07:17Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): e2d3034 — artifact entering the gate (at bb96f82)
- E (final):    a08cff4 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  12579d8
- C (triage):    d085572
- D (principal): d085572 — auto-approved — no principal 1B1

## Review Summary
CONA-189 sealed-dir-guard pull_request trigger; 12 findings (1 at threshold), 10 fixed, 1 deferred out of scope, 1 duplicate; reviewer-ux: skipped (no user-facing diff)
