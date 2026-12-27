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
gate_start: 1bc75af6ae59ccd187de5380e2e8461f2fbcdf2c
hash_a: 3e14026978d5a574f670426ff131b0823eec640f3ad8e8bd5dbb64968b82b47e
hash_b: aea0b8498f3466e495f4642eed995129a5ce0259d289a74d449fa58b9af5b22d
hash_c: 24fce6c995cdbe78fb642a372693fc59163336a7518f4112843fd87bec228396
hash_d: 24fce6c995cdbe78fb642a372693fc59163336a7518f4112843fd87bec228396
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 8d34ebea3cc71f0e92cc05b5fa00201e34caf5fa906ea5e09fa02f1a9ee91085
test_result: pass
date: 2026-12-17T10:18:53Z
---

# Receipt: pr-prep — bioFM

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 3e14026 — artifact entering the gate (at 1bc75af)
- E (final):    8d34ebe — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  aea0b84
- C (triage):    24fce6c
- D (principal): 24fce6c — auto-approved — no principal 1B1

## Review Summary
CONA-171 step 1 sealed root tests/sealed: 16 findings, 2 fixed (D1 landing order, D4 reflow), 14 below threshold; module suite pass
