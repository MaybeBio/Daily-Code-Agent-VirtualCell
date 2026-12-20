---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: perturb-seq-peer-review
project: biofm
diff_base: origin/main
gate_start: e6728393a7b68fbc567b0d058f5d593458706323
hash_a: 97ea7fc83cec08ab7754ecfe29cdfd59d69cb1ad48778855f608f59068667795
hash_b: 18894e0b7505866204f1c17e406eaa4c5ac4250732dcd4afc9351b8e08f87127
hash_c: 55ad10fc9ee92f612512c02e2660a7328c0675ca7644a2b09ffd9a81b4626c2e
hash_d: 55ad10fc9ee92f612512c02e2660a7328c0675ca7644a2b09ffd9a81b4626c2e
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 9f0c2e06cf96b8297bde6f37a3c156e28b31a305831442449269da5c467b1f2b
test_result: pass
date: 2026-12-18T23:27:08Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 97ea7fc — artifact entering the gate (at e672839)
- E (final):    9f0c2e0 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  18894e0
- C (triage):    55ad10f
- D (principal): 55ad10f — auto-approved — no principal 1B1

## Review Summary
CONA-217 author statements (card cf7ef6a7) in the TMLR package; 8 findings, 5 fixed, 3 rejected with reason; tests 1685 passed 16 skipped; reviewer-ux: skipped (no user-facing paths)
