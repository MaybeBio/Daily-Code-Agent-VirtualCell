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
gate_start: 79dca2e4bd747b09569a2e2e6ba1cec94f6b7b55
hash_a: 3cda3917ac4c43277970418663a538f25bcea0cf1a409b01b009603fff50ee1b
hash_b: fb1fde6f74407bd484ce36236e740b87abac633cd648362c2cd397d76563998e
hash_c: badb522ec2a690446d9d099c6a5bc26100cade6536e13c3203f77ed84f0668a5
hash_d: badb522ec2a690446d9d099c6a5bc26100cade6536e13c3203f77ed84f0668a5
hash_d_source: "auto-approved — no principal 1B1"
hash_e: a86588f8c71af920070468bd6bb2024c23cc5be203176a5c9094baac20d858f4
test_result: pass
date: 2026-12-17T12:44:53Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 3cda391 — artifact entering the gate (at 79dca2e)
- E (final):    a86588f — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  fb1fde6
- C (triage):    badb522
- D (principal): badb522 — auto-approved — no principal 1B1

## Review Summary
CONA-183 perturb-seq-peer-review phase 2 (K1 TMLR record, 2.1 report close, 2.2 venue addendum, AND wording, runbook and usage page, CONA-168 items): 4 at/above 80 (Q1-Q4) accepted and fixed, 1 at 75 (TMLR fee value) deferred to the CTO; findings and triage record rebuilt from fix commits after run 3c785cfc lost its scratch dir; tests 1433 passed 15 skipped (test_command_perturb-seq-eval); reviewer-ux: skipped (no user-facing diff)
