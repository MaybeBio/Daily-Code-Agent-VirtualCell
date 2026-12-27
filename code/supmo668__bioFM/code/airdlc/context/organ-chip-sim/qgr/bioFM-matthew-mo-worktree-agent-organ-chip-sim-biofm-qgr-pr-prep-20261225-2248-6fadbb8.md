---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: organ-chip-sim
project: biofm
diff_base: origin/main
gate_start: 88f65723baa623931e88ec4abef054123a392284
hash_a: d80ad5d7dc3225434ad752680eb7758cb1757c79716706f03ac3f8a5a4fcd9fa
hash_b: fc8341ec8ed8a8ce7a4e9e81e01718ffae1f8175fb5a55c543231b995df8dd30
hash_c: f81da57edfcfd3f321d9abc7a206bfb71e4645d02130e89c33348e390c62b608
hash_d: f81da57edfcfd3f321d9abc7a206bfb71e4645d02130e89c33348e390c62b608
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 6fadbb8b780cda1c5c6db5bbbf7d70e6373eb0e94c335e15385d22d87601b246
test_result: pass
test_attempts:
  - "batch=whole attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
date: 2026-12-25T22:48:54Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): d80ad5d — artifact entering the gate (at 88f6572)
- E (final):    6fadbb8 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  fc8341e
- C (triage):    f81da57
- D (principal): f81da57 — auto-approved — no principal 1B1

## Review Summary
organ-chip-sim Phase A (R1-R7 + R12 slice): 1 in-gate correctness fix (F-U1 efflux-abstention U1 bias) + 7 coverage adds; 345 tests pass + design-docs check; F-MAXFEAT/F-STAGE routed to CTO as spec/Phase-5 notes; reviewer-ux: skipped (not-user-facing); lenses: ml; roster: code security design test ml
