---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: devops
project: biofm
diff_base: origin/main
gate_start: 625ade2446a3c0af17c86f10bc7629c0136fabfd
hash_a: 111c5e40af3e1b48f27d4651ea6c7c844280cae08614a82b6a32a54914e79a9d
hash_b: 9486c7217106a2c176c4b22d0cd1ead21c6b01372af1dce71e678560b4af476d
hash_c: 6ff201adfa5acfd5d9d820f78fe95e13adc36763f630c07ace9cb1f4b7001eda
hash_d: 6ff201adfa5acfd5d9d820f78fe95e13adc36763f630c07ace9cb1f4b7001eda
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 98bccfc671ca40a11464645d293c7fa20bb9417f94ed203ac894aff777d9f877
test_result: pass
date: 2026-12-17T17:41:22Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 111c5e4 — artifact entering the gate (at 625ade2)
- E (final):    98bccfc — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  9486c72
- C (triage):    6ff201a
- D (principal): 6ff201a — auto-approved — no principal 1B1

## Review Summary
CONA-193 referee-change lists name sealed-dir-guard.yml; 2 findings, 1 fixed (F1: any added or edited workflow file counts as a referee change), 1 no change (F2 comment-only _referee drift); reviewer-ux: skipped (no user-facing diff)
