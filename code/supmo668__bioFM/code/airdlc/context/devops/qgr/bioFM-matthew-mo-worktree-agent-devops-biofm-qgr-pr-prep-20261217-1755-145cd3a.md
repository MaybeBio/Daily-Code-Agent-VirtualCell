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
gate_start: 5f5ea2a1f1a70f5ba14739f63ed0f25e01770713
hash_a: 145cd3aad3725df75129e75a7ec835a66cc255314bc7d080e97d1ad9c2135593
hash_b: eb52a1ee120252d4c6265c7a31790f1e99cfd7f8be2758b494dfaff766a3d124
hash_c: dce9a25cd2e78444fa3554532e55025ef2998aee9b03571afe4cc13cc593ed4f
hash_d: dce9a25cd2e78444fa3554532e55025ef2998aee9b03571afe4cc13cc593ed4f
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 145cd3aad3725df75129e75a7ec835a66cc255314bc7d080e97d1ad9c2135593
test_result: pass
date: 2026-12-17T17:55:46Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 145cd3a — artifact entering the gate (at 5f5ea2a)
- E (final):    145cd3a — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  eb52a1e
- C (triage):    dce9a25
- D (principal): dce9a25 — auto-approved — no principal 1B1

## Review Summary
CONA-193 re-sign on CTO landing bump 5f5ea2a: only new diff is framework.version 0.11.6 to 0.11.7; 0 new findings; F1 fixed and F2 no change carried from receipt 98bccfc; tests 1077 passed, 6 skipped, 25 deselected; reviewer-ux skipped (no user-facing diff)
