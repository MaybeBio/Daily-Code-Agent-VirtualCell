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
gate_start: 4c5b28aa87e7bff59571fd39f811c6c2b5846f81
hash_a: 6526c089eaae876fae6c86882087c431a0d8201326f3d2d02ce1b2e6d32a5326
hash_b: 98a48d5d8d747b4982685e5df882100d9f278fb18a5039d8f043abe87ea24b52
hash_c: 54251609613bb3e6286716a740fad4feeaac35973b90a77e3937a8a778197837
hash_d: 54251609613bb3e6286716a740fad4feeaac35973b90a77e3937a8a778197837
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 6526c089eaae876fae6c86882087c431a0d8201326f3d2d02ce1b2e6d32a5326
test_result: pass
date: 2026-12-17T19:53:58Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 6526c08 — artifact entering the gate (at 4c5b28a)
- E (final):    6526c08 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  98a48d5
- C (triage):    5425160
- D (principal): 5425160 — auto-approved — no principal 1B1

## Review Summary
CONA-195 pr-prep devops/cona-171-old-sealed-rm: git rm of the retired lung sealed dir (10 D, 0 outside it), reviewed from names per CTO Ruling 2; 0 findings; ruff format and check clean; tests 1077 passed, 6 skipped, 25 deselected (test_command_lung-on-chipsim); reviewer-ux: skipped (no user-facing diff)
