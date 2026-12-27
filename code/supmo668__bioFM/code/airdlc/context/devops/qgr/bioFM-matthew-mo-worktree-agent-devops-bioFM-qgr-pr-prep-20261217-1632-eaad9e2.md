---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: devops
project: bioFM
diff_base: origin/main
gate_start: f4f72d4ca79ad31f8ad14c1431421f4c8cec7cd2
hash_a: eaad9e2fda78cff937965c3fc01436b675393cc97d0d8a0f2d8716c23e72407d
hash_b: 4d6c5617488159f67df392f0ca65c6958b6eefb593ad22bccb2beabff6edc8d1
hash_c: 79f07d6a0b3a1db9fda878acb473588c03ea640accada79f6f8cf5b60dbcf7fb
hash_d: 79f07d6a0b3a1db9fda878acb473588c03ea640accada79f6f8cf5b60dbcf7fb
hash_d_source: "auto-approved — no principal 1B1"
hash_e: eaad9e2fda78cff937965c3fc01436b675393cc97d0d8a0f2d8716c23e72407d
test_result: pass
date: 2026-12-17T16:32:23Z
---

# Receipt: pr-prep — bioFM

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): eaad9e2 — artifact entering the gate (at f4f72d4)
- E (final):    eaad9e2 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  4d6c561
- C (triage):    79f07d6
- D (principal): 79f07d6 — auto-approved — no principal 1B1

## Review Summary
CONA-184 referee CI gaps (CONA-188): 2 findings, 2 fixed (T1 filter pin, D1 docstring); persist-credentials false needs no token; lung-on-chipsim suite 1077 passed, 6 skipped, 25 integration deselected
