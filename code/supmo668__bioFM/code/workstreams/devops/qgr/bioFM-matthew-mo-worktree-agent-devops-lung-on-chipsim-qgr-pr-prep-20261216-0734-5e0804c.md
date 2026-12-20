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
gate_start: 4b412be1d10a1e1abda1ee2d83d636c64871255f
hash_a: 56d9d4f8d172f5f919100ebaeb2efad1abf9fddaf3dbbdf91e64ae20f3cd105e
hash_b: 86d6de02c9af0c4234fe2f438e4d7448f1fa9053a2d3c1f82543e549818e7526
hash_c: 23fe68cb7805de395708a11f1f9c16d763307e50621e99716484376452ea2134
hash_d: 23fe68cb7805de395708a11f1f9c16d763307e50621e99716484376452ea2134
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 5e0804cfdea89b70a1c0d92c327403d14328601b07a9d41d19ed77e9cddbcf37
test_result: pass
date: 2026-12-16T07:34:46Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 56d9d4f — artifact entering the gate (at 4b412be)
- E (final):    5e0804c — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  86d6de0
- C (triage):    23fe68c
- D (principal): 23fe68c — auto-approved — no principal 1B1

## Review Summary
HACA-537 pr-prep re-receipt devops/haca-525-referee-key-flip after the 0.11.3 bump (4b412be); 3 findings >= 80 (C2/D1 82 sealed _referee/ runner copy keeps the landing-1 header - sealed branch, routed to Test Author re-copy; T3 80 duplicate landing-2 forged-trunk test; D3 80 header line over 100 cols), 2 fixed (52673ef D3, 94541e5 T3), 1 routed; 11 below threshold dropped; format+lint pass, typecheck SKIP; tests quality.test_command_lung-on-chipsim 1068 passed 6 skipped 25 deselected (SNAPSHOT-ABSENT host; same env collects 1074 at 41a453f, 1073 at HEAD = the removed duplicate); reviewer-ux: skipped (default globs (user_facing_paths unset))
