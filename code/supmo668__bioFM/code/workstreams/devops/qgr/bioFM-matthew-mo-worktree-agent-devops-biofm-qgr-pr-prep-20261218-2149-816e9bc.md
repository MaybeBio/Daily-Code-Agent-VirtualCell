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
gate_start: 3abd43b63312a0923b732e25cbfcdd818d6185ff
hash_a: 9c3a7210f91e1441167576d612d7ecfbc6f514d243841eac8a50d44a62211c86
hash_b: 2f9ecc45fa90753e49f4cb0f3aa5643631d649648890f1b853f0cf75756dc718
hash_c: 3da27844bf3cae2d318a65615d84d4823790dafb9b2c5aba0c3af43a70866fb4
hash_d: 3da27844bf3cae2d318a65615d84d4823790dafb9b2c5aba0c3af43a70866fb4
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 816e9bcccca6cfa3b2004cde55e4d0a28ac573a500cd409122b8615737d89743
test_result: pass
date: 2026-12-18T21:49:17Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 9c3a721 — artifact entering the gate (at 3abd43b)
- E (final):    816e9bc — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  2f9ecc4
- C (triage):    3da2784
- D (principal): 3da2784 — auto-approved — no principal 1B1

## Review Summary
CONA-215 pr-prep devops/cona-214-sealed-suite-schedule: daily schedule on perturb-seq-peer-review-sealed.yml (referee change AIR-4491); 7 findings from 4 reviewers, 1 at or above threshold 80 (F5 'pauses' vs 'disables' wording) fixed in 0c13c5d; lint clean, no Python changed; tests 1789 passed, 8 skipped (test_command_perturb-seq-eval); sealed suite CI run 50393158602 at 3abd43b green: PLAN 408, 403 pass, 0 fail, 5 skip, package/T4.3 17 pass; reviewer-ux: skipped (not-user-facing)
