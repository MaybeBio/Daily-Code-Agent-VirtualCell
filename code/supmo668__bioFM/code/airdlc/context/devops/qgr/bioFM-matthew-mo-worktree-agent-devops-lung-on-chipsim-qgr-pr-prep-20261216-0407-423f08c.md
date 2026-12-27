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
gate_start: ffb728bfc5d1040fef2388a84f7c1911cae26d3c
hash_a: 423f08c3bc76b40147eaaf734782e3b5fe923a758f498a8565a7b3d4745d3264
hash_b: 8789167b0788635da55f914faa22f83dcd931f0f26c85e92cd12aa6216ce7de3
hash_c: cd6fb8e93dce0a672f56ebd5b88fe6347a27a505cb2f765ef196dd8278f9b4ea
hash_d: cd6fb8e93dce0a672f56ebd5b88fe6347a27a505cb2f765ef196dd8278f9b4ea
hash_d_source: "auto-approved - no principal 1B1; DevOps-lane receipt (AIR-1219); CTO re-receipt HACA-499 at ffb728b, base origin/main 69f1a5d"
hash_e: 423f08c3bc76b40147eaaf734782e3b5fe923a758f498a8565a7b3d4745d3264
test_result: pass
date: 2026-12-16T04:07:09Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 423f08c — artifact entering the gate (at ffb728b)
- E (final):    423f08c — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  8789167
- C (triage):    cd6fb8e
- D (principal): cd6fb8e — auto-approved - no principal 1B1; DevOps-lane receipt (AIR-1219); CTO re-receipt HACA-499 at ffb728b, base origin/main 69f1a5d

## Review Summary
HACA-498 referee trust re-receipt vs origin/main (69f1a5d): review of 52004aa stands (21 findings, 7 fixed + 1 lint, 4 documented open R1=AIR-4491 R3 R4 R11, 10 deferred); delta e1d8f1f merge of main PR #65 (no gated referee file changed) + ffb728b version 0.9.1, 0 findings; tests SNAPSHOT-ABSENT host 955 passed 6 skipped 25 deselected (integration), test_referee_runner 14 passed; reviewer-ux: skipped (no user-facing diff)
