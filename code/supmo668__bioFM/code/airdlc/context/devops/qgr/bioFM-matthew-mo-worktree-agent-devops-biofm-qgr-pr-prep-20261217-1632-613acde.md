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
gate_start: d0997bfec1c598ab93f8254cd6e91f9b5d97b495
hash_a: 1600d1e3e89336ca68d65ae7a624aaa26910c9d28b90973d020dc7c038007dab
hash_b: e53f4684624e778e264c06aaf9f15bc2a62c25bbf53cd56262b05a5f2b55a262
hash_c: 2c17f17b6a62976f5da5aabaa84ee1f5bb9627495c91628a646dc26b7cb71d39
hash_d: 2c17f17b6a62976f5da5aabaa84ee1f5bb9627495c91628a646dc26b7cb71d39
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 613acde6cbb3c8d171710b0cb10e8c1455de8a6a72da7559f876dd32e7a5a016
test_result: pass
date: 2026-12-17T16:32:36Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 1600d1e — artifact entering the gate (at d0997bf)
- E (final):    613acde — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  e53f468
- C (triage):    2c17f17
- D (principal): 2c17f17 — auto-approved — no principal 1B1

## Review Summary
CONA-170 merge of origin/main (8e9594ea) + comment edits: 1 kept (F1 stale _referee/ phrase), fixed c42dff10; tests 1407 passed 14 skipped; reviewer-ux: skipped (CTO ruling CONA-170)
