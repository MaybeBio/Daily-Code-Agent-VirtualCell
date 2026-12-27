---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: devops
project: lung-on-chipsim
diff_base: origin/main
gate_start: d7a813f0d40818b039878a38d0e6b0c1a6a1f388
hash_a: 4f58aa08217ca8fea09419a62d385702d6c5a437d5de1ff2dd743aa1a219c2c8
hash_b: 8789167b0788635da55f914faa22f83dcd931f0f26c85e92cd12aa6216ce7de3
hash_c: 575033c00b5cc663d364b0a99e991d41d27c96ea3665f4a6bfc04c8220d8262f
hash_d: 575033c00b5cc663d364b0a99e991d41d27c96ea3665f4a6bfc04c8220d8262f
hash_d_source: "auto-approved - no principal 1B1; DevOps-lane receipt (AIR-1219); CTO re-receipt HACA-499 at d7a813f, base origin/main"
hash_e: 4f58aa08217ca8fea09419a62d385702d6c5a437d5de1ff2dd743aa1a219c2c8
test_result: pass
date: 2026-12-16T03:22:42Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 4f58aa0 — artifact entering the gate (at d7a813f)
- E (final):    4f58aa0 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  8789167
- C (triage):    575033c
- D (principal): 575033c — auto-approved - no principal 1B1; DevOps-lane receipt (AIR-1219); CTO re-receipt HACA-499 at d7a813f, base origin/main

## Review Summary
HACA-498 referee trust re-receipt vs origin/main (e5ca3c2): review of 52004aa stands (21 findings, 7 fixed + 1 lint, 4 documented open R1=AIR-4491 R3 R4 R11, 10 deferred); delta 0e2eb0b merge of main (no gated referee file changed) + d7a813f version 0.8.1, 0 findings; tests SNAPSHOT-ABSENT host 927 passed 6 skipped 25 deselected (integration), test_referee_runner 14 passed; reviewer-ux: skipped (no user-facing diff)
