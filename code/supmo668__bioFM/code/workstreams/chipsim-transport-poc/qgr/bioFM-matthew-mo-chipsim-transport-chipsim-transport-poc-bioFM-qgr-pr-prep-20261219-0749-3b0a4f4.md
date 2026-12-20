---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: chipsim-transport
workstream: chipsim-transport-poc
project: bioFM
diff_base: origin/main
gate_start: f1d84a26b11dfc155514c6a769a3a9fbe567400d
hash_a: 5c3d1693c90fff68ba8957c76e6166d7615fa390643db0bd878b1781c695d2ef
hash_b: 9ceb5c3b2541ed748cd338dd7441fa1479f201d63b0f2c75eae615ed5aa908c1
hash_c: 35d6181417745cc18a53af760646ab0ed1f1644971f330de7f091b1cd7b0785c
hash_d: 35d6181417745cc18a53af760646ab0ed1f1644971f330de7f091b1cd7b0785c
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 3b0a4f435fa28fe92d5f48ccc873bbf412c94712d9c73e329c06b53b438c77a7
test_result: pass
date: 2026-12-19T07:49:51Z
---

# Receipt: pr-prep — bioFM

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 5c3d169 — artifact entering the gate (at f1d84a2)
- E (final):    3b0a4f4 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  9ceb5c3
- C (triage):    35d6181
- D (principal): 35d6181 — auto-approved — no principal 1B1

## Review Summary
pr-prep: chipsim-transport-poc R1-R9 build; 7 QG findings fixed (6 own-test coverage/hygiene + 1 stale docstring), sealed referee 353/353 @ 8882e848; reviewer-ux: skipped (not-user-facing); lenses: ml; roster: code,security,design,test,ml
