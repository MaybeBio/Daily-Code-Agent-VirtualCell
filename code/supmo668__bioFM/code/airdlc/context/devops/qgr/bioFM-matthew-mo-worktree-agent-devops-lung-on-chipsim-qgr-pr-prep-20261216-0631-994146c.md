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
gate_start: 66553b3dca99df0b4a4a66ac6618d4f831b95d34
hash_a: f1969cc698687699757d5bc9e03e1ceb80d155c5dc5d23a4d0cde4b8c7d4cc2a
hash_b: cf3445db58186992d16da760b3c9d7f2e4d34b4067c1e03e99eb57e06d86ae38
hash_c: 1b694cf788e78f5293e98231ff88fb01d1cc7fbc8ca766189a0debcfe7a0a65f
hash_d: 1b694cf788e78f5293e98231ff88fb01d1cc7fbc8ca766189a0debcfe7a0a65f
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 994146c51c15b55f2e91dafed46b89c0986f71604b431b902c3bd723580321a9
test_result: pass
date: 2026-12-16T06:31:50Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): f1969cc — artifact entering the gate (at 66553b3)
- E (final):    994146c — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  cf3445d
- C (triage):    1b694cf
- D (principal): 1b694cf — auto-approved — no principal 1B1

## Review Summary
HACA-535 pr-prep re-receipt devops/haca-525-referee-in-sealed landing 1 after origin/main v0.11.1 merge (4f6beb3) and 0.11.2 bump (66553b3); referee_command_lung-on-chipsim byte-identical to main; 2 findings >= 80 (D1 LOW header wrap, T1 LOW guard bash untested), 2 fixed, 0 deferred; 3 below threshold dropped (S1 40, D2 30, D3 25); format+lint pass, typecheck SKIP; tests quality.test_command_lung-on-chipsim 1067 passed 6 skipped 25 deselected 1 xfailed (SNAPSHOT-ABSENT host); reviewer-ux: skipped (default globs (user_facing_paths unset))
