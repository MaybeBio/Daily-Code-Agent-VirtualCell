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
gate_start: 799444888ce183e07f217302ee37d41fc448217d
hash_a: 0a5ecee1e4e1ef78c9bc145f61fcbc8fb63815fc0d8a0218b63f03ab1b6eac18
hash_b: 3866cd5d8d589cbdc3fedb02fd6900b7b656f6165e2961d4c8f19f8e72e255ea
hash_c: 9296def034e996d08418af81fdfbcf9c1b273186de2e66674dad4dca4efb9130
hash_d: 9296def034e996d08418af81fdfbcf9c1b273186de2e66674dad4dca4efb9130
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 21b62eb9982c1f4624ea0b9b6d52055a91193a6b2c1a3d8c5f39edebb995db4c
test_result: pass
test_attempts:
  - "batch=whole attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
date: 2026-12-24T17:07:05Z
---

# Receipt: pr-prep — organ-chip-sim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 0a5ecee — artifact entering the gate (at 7994448)
- E (final):    21b62eb — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  3866cd5
- C (triage):    9296def
- D (principal): 9296def — auto-approved — no principal 1B1

## Review Summary
pr-prep CONA-292: organ-chip-sim sealed-suite referee key and CI workflow; 14 findings, 3 >= 80 (F1 F2 F4) all fixed, 5 below threshold also fixed (F3 F5 F6 F7 F12); tests 235 passed 4 deselected; reviewer-ux: skipped (default globs (user_facing_paths unset))
