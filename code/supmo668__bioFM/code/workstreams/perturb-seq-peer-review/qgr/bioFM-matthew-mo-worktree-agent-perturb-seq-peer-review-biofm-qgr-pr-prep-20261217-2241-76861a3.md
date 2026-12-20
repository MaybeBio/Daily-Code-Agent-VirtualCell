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
gate_start: 9ed190e333279083817382ec73ad2b06749c7b39
hash_a: 11bba5bc9b0ecf4d895fec717c19ced0630a75391376ec439c0ffc169381b286
hash_b: 82d1cd0dd5a5692885e0da07ea90ce173947dafa03147769f4c62123ff54074a
hash_c: 454cf7bea41fe9fad39d021b078948aeaa962e7e731bad730c4167c05bae8cd4
hash_d: 454cf7bea41fe9fad39d021b078948aeaa962e7e731bad730c4167c05bae8cd4
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 76861a342c290908766b117a56bfa5102a9b2f22d9b3f3f55397eb58a6628e3b
test_result: pass
date: 2026-12-17T22:41:13Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 11bba5b — artifact entering the gate (at 9ed190e)
- E (final):    76861a3 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  82d1cd0
- C (triage):    454cf7b
- D (principal): 454cf7b — auto-approved — no principal 1B1

## Review Summary
CONA-192 perturb-seq-peer-review phase 3 pr-prep at 51e4a7a: CR12-CR14 readings, change list rules T2.1-T2.3, 40 open findings fixed, F40 not_changed (locked generator output); QG 15 findings scored, 2 kept (F9, F11) and fixed as tests; tests 1472 passed 13 skipped (test_command_perturb-seq-eval); reviewer-ux: skipped (default globs (user_facing_paths unset))
