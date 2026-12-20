---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: devops
project: lung-on-chipsim
diff_base: origin/main
gate_start: ba6e6ba51714a76f8c508300bf6ce79e865e7ac1
hash_a: 371469b24a1598b132e2f762c77f390a063741a1b5a615f182b8aebcae2825d1
hash_b: af576412b2489a76551d474fca30be6cd34df22d45d1035b48e5c5be6f4d6924
hash_c: 133fbae7f009c83ed52291a543cae2b93ad18df8ce0825de92fef7ad8b640f71
hash_d: 133fbae7f009c83ed52291a543cae2b93ad18df8ce0825de92fef7ad8b640f71
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 371469b24a1598b132e2f762c77f390a063741a1b5a615f182b8aebcae2825d1
test_result: pass
date: 2026-12-17T08:26:40Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 371469b — artifact entering the gate (at ba6e6ba)
- E (final):    371469b — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  af57641
- C (triage):    133fbae
- D (principal): 133fbae — auto-approved — no principal 1B1

## Review Summary
pr-prep CONA-179: agency.yaml added to push/pull_request paths of chipsim-m1-inputs.yml and perturb-seq-eval-tests.yml; 7 findings, 0 >= 80, 0 fixed; tests lung-on-chipsim 1068 passed 6 skipped; reviewer-ux: skipped (not-user-facing)
