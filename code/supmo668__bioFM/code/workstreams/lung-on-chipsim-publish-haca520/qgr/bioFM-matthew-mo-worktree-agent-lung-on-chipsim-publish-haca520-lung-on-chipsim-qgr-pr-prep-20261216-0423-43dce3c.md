---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: lung-on-chipsim-publish-haca520
project: lung-on-chipsim
diff_base: origin/main
gate_start: b03280c5f6f192f6d689587bce0039666a0a854e
hash_a: 0e1bfce804b17492cfddb0f55ae5219d457ce7e25e0869426c5a40980f8db6fc
hash_b: 8d1d7046175ff8859093a6dac7fc78a5d7da2c7480d962888f0f373ad4b17f70
hash_c: 0efabb9c98da91288e547bb6605400c79849935cde41bea59a5744ce8ff34fc4
hash_d: 0efabb9c98da91288e547bb6605400c79849935cde41bea59a5744ce8ff34fc4
hash_d_source: "auto-approved - no principal 1B1; CTO direction on HACA-520"
hash_e: 43dce3c6143ec6d35c686ead42e432f942cb6015bf7e12885e7a6affc04bbbb9
test_result: pass
date: 2026-12-16T04:23:10Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 0e1bfce — artifact entering the gate (at b03280c)
- E (final):    43dce3c — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  8d1d704
- C (triage):    0efabb9
- D (principal): 0efabb9 — auto-approved - no principal 1B1; CTO direction on HACA-520

## Review Summary
HACA-520 lung-on-chipsim publish path: zenodo-publish (recorded draft only; confirm id, unsubmitted, reserved DOI, downloaded SHA-256 match) and zenodo-replace-files (same deposit, replace_pending) in submit.py; deposit-stage PDF scan via pypdf (text, metadata, links, outline; fail closed); runbook 12; sandbox record 662567 published end to end; production draft 25265659 still unsubmitted; reviewers code/security/design/test, scorer kept 0 of 19, author fixed F1-F6; tests 1005 passed 6 skipped 25 deselected (SNAPSHOT-ABSENT host); reviewer-ux: skipped (not user-facing)
