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
gate_start: 30e46043b23224b2d9dedadefb65ca5cb010895a
hash_a: a86588f8c71af920070468bd6bb2024c23cc5be203176a5c9094baac20d858f4
hash_b: 4085978293fbcea84465e12544575a704189bba896fd841aeda238dd89c35312
hash_c: 66d6ac82d2023f35aeb32818aaca0e273d898371e64c48bce51934f418f597c6
hash_d: 66d6ac82d2023f35aeb32818aaca0e273d898371e64c48bce51934f418f597c6
hash_d_source: "auto-approved — no principal 1B1"
hash_e: a86588f8c71af920070468bd6bb2024c23cc5be203176a5c9094baac20d858f4
test_result: pass
date: 2026-12-17T14:28:26Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): a86588f — artifact entering the gate (at 30e4604)
- E (final):    a86588f — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  4085978
- C (triage):    66d6ac8
- D (principal): 66d6ac8 — auto-approved — no principal 1B1

## Review Summary
CONA-183 perturb-seq-peer-review phase 2 pr-prep rerun at 30e46043 for the Reviewer's R1 (no ux/summary.md on a user-facing diff); code and data unchanged since receipt a86588f; Q1-Q4 fixed before it, Q5 (75) accepted by CTO ruling 1, R1 fixed by the UX pass; tests 1433 passed 15 skipped (test_command_perturb-seq-eval); reviewer-ux: 0
