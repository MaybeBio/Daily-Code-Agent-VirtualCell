---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: devops
project: airdlc-tree
diff_base: origin/main
gate_start: 1ef34b1d8cc71e8e3497053e200862d3dc901ec3
hash_a: ba10866f98f20743fc767f07708d00a6bf944ee0b086e6e7428e7c3120214243
hash_b: 33f64d23ca6f1957fd8601e10194f01b88f8ed8e95ae99b9ca0ce27ba1deb6b8
hash_c: c18e573b25902bf79e99456ef65ba507473c44613717269bb95235a9890f285c
hash_d: c18e573b25902bf79e99456ef65ba507473c44613717269bb95235a9890f285c
hash_d_source: "auto-approved — no principal 1B1"
hash_e: cc08dfe257ce8b4696397481ded0f57bb9fc0aeb6a6dc361c4446f275a9bb2f1
test_result: pass
test_attempts:
  - "batch=whole attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
date: 2026-12-24T20:56:19Z
---

# Receipt: pr-prep — airdlc-tree

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): ba10866 — artifact entering the gate (at 1ef34b1)
- E (final):    cc08dfe — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  33f64d2
- C (triage):    c18e573
- D (principal): c18e573 — auto-approved — no principal 1B1

## Review Summary
pr-prep CONA-294 (PR #121): move to the airdlc/ tree; 22 findings, 7 >= 80 (F1 F2 F3 F4 F6 F11 F15) all fixed, 7 more fixed (F5 F7 F8 F10 F16 F17 F22), 6 deferred below threshold and reported on CONA-294 (F9 F12 F13 F14 F19 F20), 2 rejected (F18 F21); F1 fixed under the CTO ruling on CONA-294 (CR23); test_result is the chipsim-transport suite (235 passed, 4 deselected), the other suites ran in CI at 9ac2e7a0 (9 workflows green); reviewer-ux: skipped (default globs (user_facing_paths unset))
