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
gate_start: 9e3e754c775871fba2434c4b21b9be8ab5066442
hash_a: be447081542de977eb554c9a053e3ab17ec3a926a5d0e310d2eddf3381c2edb5
hash_b: 13f12cd9c8cb2e6a0bf6b04f99cbe84a708aeebb13678ff2e51fd7c98b65c67d
hash_c: 792e84de9ce154582ed48bc406087087d5a24afdf36e8ef5dd2c95d314f9e48e
hash_d: 792e84de9ce154582ed48bc406087087d5a24afdf36e8ef5dd2c95d314f9e48e
hash_d_source: "auto-approved — no principal 1B1"
hash_e: f9c90ba25a7aa4ba3ae41da24b264f1a2e0981019a1b922aa411e05e2723d961
test_result: pass
date: 2026-12-17T03:53:39Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): be44708 — artifact entering the gate (at 9e3e754)
- E (final):    f9c90ba — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  13f12cd
- C (triage):    792e84d
- D (principal): 792e84d — auto-approved — no principal 1B1

## Review Summary
CONA-168 phase 1 (check.py, citations.py, render.py, venue shortlist, citation log, blind review): 39 consolidated findings, 21 at/above 80, 22 fixed, 2 spec items to CTO; 2 re-review rounds (7 findings, 5 fixed); CTO readings CR1-CR5 applied; tests 1320 passed 15 skipped (test_command_perturb-seq-eval); reviewer-ux: skipped (not user-facing)
