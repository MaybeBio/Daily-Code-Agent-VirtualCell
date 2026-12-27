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
gate_start: d7eca24a9d14729b194a52248091b6c6ae2d0682
hash_a: 517cff2e65469e132bb5b2d1f01c5ba9d96e5d7222e4f9d11b415fe8444373e0
hash_b: bf707bd53a5a1d7d4cddac4fc5ecf4511bb08c7a5c89edcdd50262371a0ba752
hash_c: 4fdf0c31e6216d8c3ee039fa082c0f19ce4350018382de1ee341c858bdaa2e69
hash_d: 4fdf0c31e6216d8c3ee039fa082c0f19ce4350018382de1ee341c858bdaa2e69
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 648aa8d5f7d65fac2614d92c63734786da3b3493e6169658ed4c0c1b68b98723
test_result: pass
date: 2026-12-17T08:11:04Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 517cff2 — artifact entering the gate (at d7eca24)
- E (final):    648aa8d — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  bf707bd
- C (triage):    4fdf0c3
- D (principal): 4fdf0c3 — auto-approved — no principal 1B1

## Review Summary
CONA-168 CR11 fix round (caltech checks T6.2 subject rule file by file): 21 raw findings, 2 at/above 80 (Q1 Q2), 5 accepted and fixed (Q1-Q5), 16 rejected below threshold with reasons; tests 1400 passed 15 skipped (test_command_perturb-seq-eval); reviewer-ux: 0
