---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: devops
project: organ-chip-sim
diff_base: origin/main
gate_start: 449352b704f123e24c3745b5825057fe4070b6a8
hash_a: 79d95fb03a63b035ab3c77663f48851c7b32ba8399856cd0022f000036ddcf62
hash_b: 48709e06a5a0171c177fd38f239591a6d4ce669dc599017da77fd8bcbcc4702a
hash_c: 4af066e79463a4e2a6f7c31154fae31fc0f256dbac57b4b2cb60fe3dd70350ca
hash_d: 4af066e79463a4e2a6f7c31154fae31fc0f256dbac57b4b2cb60fe3dd70350ca
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 10d411616f72c02fea5c285ac2c9f409177bb1d820c5601add3d5de620ca2039
test_result: pass
test_attempts:
  - "batch=whole attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
date: 2026-12-23T17:06:25Z
---

# Receipt: pr-prep — organ-chip-sim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 79d95fb — artifact entering the gate (at 449352b)
- E (final):    10d4116 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  48709e0
- C (triage):    4af066e
- D (principal): 4af066e — auto-approved — no principal 1B1

## Review Summary
pr-prep CONA-267: quality.test_command_organ-chip-sim + scripts/design_docs_check.py; 15 findings, 4 >= 80, 4 fixed (F1-F4), 3 below-threshold also fixed (F5, F6, F13); tests chipsim-transport 210 passed 4 deselected, checker 18 passed; reviewer-ux: skipped (default globs (user_facing_paths unset))
