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
gate_start: 027a40171e35dd8c46110a9b4b9717a2f3856247
hash_a: cbfd2dd1a3b80bfda1a0539c4e00a22b9cdb0e4a928f3ce45dc2866cd2b76b20
hash_b: 3bc5dc9cd912a6d9b3bcfa7204801b558c46e2262e0f0090bf403c07af39fe70
hash_c: eea43fb19007404f36c6011487599a19e3706469e231123efa369817ecc71c38
hash_d: eea43fb19007404f36c6011487599a19e3706469e231123efa369817ecc71c38
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 1753166daf0457cf19faaa73aa59314724606be924ba136f15e4b77817135c9a
test_result: pass
date: 2026-12-16T06:15:36Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): cbfd2dd — artifact entering the gate (at 027a401)
- E (final):    1753166 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  3bc5dc9
- C (triage):    eea43fb
- D (principal): eea43fb — auto-approved — no principal 1B1

## Review Summary
HACA-530 pr-prep devops/haca-525-referee-in-sealed landing 1 (tests.sealed_dir to projects/lung-on-chipsim/tests/sealed, sealed-dir-guard CI check, runner hardening; referee_command unchanged from main); 10 findings >= 80 (F1-F10: 1 HIGH, 8 MED, 1 LOW), 10 fixed, 0 deferred; 2 re-review LOWs rejected (fail closed); format+lint pass, typecheck SKIP; tests quality.test_command_lung-on-chipsim 1059 passed 6 skipped 25 deselected 1 xfailed (SNAPSHOT-ABSENT host); reviewer-ux: skipped (default globs (user_facing_paths unset))
