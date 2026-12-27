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
gate_start: 03c5973eb89d63c2b67af73c0fcc2304c42d1f1a
hash_a: 78688c0cf651a28271eef982b7930fb950fe4ec16e7db55342089eca52666c79
hash_b: 1a6c8ce05b625241227e0cef8259eab449f91f1a561cacc5eb4072ebf7c53054
hash_c: 2a79fe496af016d756f56880f5a877ea978dd3e3a7580bc14ca7a2fbd39c2847
hash_d: 2a79fe496af016d756f56880f5a877ea978dd3e3a7580bc14ca7a2fbd39c2847
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 6fa7364d9461f50e50769c2e48e0a38deeaed6a549a0c4459c1a89b0c36db7fe
test_result: pass
date: 2026-12-19T01:36:29Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 78688c0 — artifact entering the gate (at 03c5973)
- E (final):    6fa7364 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  1a6c8ce
- C (triage):    2a79fe4
- D (principal): 2a79fe4 — auto-approved — no principal 1B1

## Review Summary
CONA-221 TMLR OpenReview form fields, plain-text abstract and its check; findings C1 D1 D3 S2 fixed (one commit each); tests 1835 passed; reviewer-ux: skipped (no user-facing paths)
