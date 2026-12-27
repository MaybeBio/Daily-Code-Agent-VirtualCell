---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: devops
project: lung-on-chipsim
diff_base: origin/test/lung-on-chipsim-preprint-sealed
gate_start: bd8967e04eebc00a249991d3718560bd5f57b042
hash_a: 63cb3c1ef05dced45d135942a734f0551f737808e880f9c8fc1f2b64f03661fe
hash_b: 8789167b0788635da55f914faa22f83dcd931f0f26c85e92cd12aa6216ce7de3
hash_c: 7c6da926d766e0ba756b4517e8c7375ba97d1f6df2de1fc4770e9b62be7403bd
hash_d: 7c6da926d766e0ba756b4517e8c7375ba97d1f6df2de1fc4770e9b62be7403bd
hash_d_source: "auto-approved - no principal 1B1; DevOps-lane receipt (AIR-1219); CTO ruling HACA-499 option 2"
hash_e: 7c48a7865a590f1ba4cf04c07e71549e0da11579b53fa83935d6145c972603ff
test_result: pass
date: 2026-12-16T02:54:36Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 63cb3c1 — artifact entering the gate (at bd8967e)
- E (final):    7c48a78 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  8789167
- C (triage):    7c6da92
- D (principal): 7c6da92 — auto-approved - no principal 1B1; DevOps-lane receipt (AIR-1219); CTO ruling HACA-499 option 2

## Review Summary
HACA-498 referee trust: 21 findings, 7 fixed + 1 lint, 4 documented open (R1=AIR-4491, R3, R4, R11), 10 deferred; delta ef51031 = cherry-pick 490ffa3 (gate command, 0 findings); tests SNAPSHOT-ABSENT host 883 passed 6 skipped 36 deselected (integration); reviewer-ux: skipped (no user-facing diff)
