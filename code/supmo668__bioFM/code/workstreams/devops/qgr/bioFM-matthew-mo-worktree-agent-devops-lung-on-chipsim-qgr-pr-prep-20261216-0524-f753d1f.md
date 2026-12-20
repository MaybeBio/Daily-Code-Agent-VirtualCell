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
gate_start: db631bffffe6970ed963758ced83b47014e78a64
hash_a: f753d1f39ce5e5144ed8651b6cdc93e7b539eb01d5b10840fabbd8ad99c2f6a7
hash_b: 88777134fbac84859903264a2a58c9e304811861403f5e4fb2ec088c079d7209
hash_c: bb00e1c50c9a3233043da9bd7261d3608080e4dd4edfbcd9f79091312a31d0cc
hash_d: bb00e1c50c9a3233043da9bd7261d3608080e4dd4edfbcd9f79091312a31d0cc
hash_d_source: "auto-approved — no principal 1B1"
hash_e: f753d1f39ce5e5144ed8651b6cdc93e7b539eb01d5b10840fabbd8ad99c2f6a7
test_result: pass
date: 2026-12-16T05:24:05Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): f753d1f — artifact entering the gate (at db631bf)
- E (final):    f753d1f — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  8877713
- C (triage):    bb00e1c
- D (principal): bb00e1c — auto-approved — no principal 1B1

## Review Summary
HACA-531 re-receipt of HACA-500 G-14 extended accession oracle key retirement after main merge bbbfb3c and 0.11.1 bump db631bf; 0 findings >= 80 (3 below: D-1 30, D-2 15, D-3 20; C-INFO dup of D-3); format+lint pass, typecheck SKIP; tests quality.test_command_lung-on-chipsim 1033 passed 6 skipped 25 deselected (SNAPSHOT-ABSENT host); reviewer-ux: skipped (default globs (user_facing_paths unset))
