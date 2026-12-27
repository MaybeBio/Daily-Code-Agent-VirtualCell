---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: lung-on-chipsim-publish-haca592
project: lung-on-chipsim
diff_base: origin/main
gate_start: f8f6ce469594f2d26db9ea9962c80be04ece39c2
hash_a: 90978c80b4612aa456366acfd9a4e322e8f4c84961ea6c244efd12193ca10cc8
hash_b: 4f5e80fcb57fa87419dafeca15a1a9763cf2525929f00e51dd798e3536e7cd1f
hash_c: 7c6b86b06718d55e2e887fe43a39f80f7e4c4d21bc18c2a2d57d9048a5c38b26
hash_d: 7c6b86b06718d55e2e887fe43a39f80f7e4c4d21bc18c2a2d57d9048a5c38b26
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 90978c80b4612aa456366acfd9a4e322e8f4c84961ea6c244efd12193ca10cc8
test_result: pass
date: 2026-12-18T00:12:42Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 90978c8 — artifact entering the gate (at f8f6ce4)
- E (final):    90978c8 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  4f5e80f
- C (triage):    7c6b86b
- D (principal): 7c6b86b — auto-approved — no principal 1B1

## Review Summary
pr-prep HACA-592: record published Zenodo 25265659 (publish.state.json) + approvals rows 7-9; reviewers code 0, security 0, design 1 (F1 merge-order conflict with PR #73, landing note), test 0; scorer 6 scored, 1 kept; tests 1101 passed 5 skipped; reviewer-ux: skipped (data/doc only, no UI paths)
