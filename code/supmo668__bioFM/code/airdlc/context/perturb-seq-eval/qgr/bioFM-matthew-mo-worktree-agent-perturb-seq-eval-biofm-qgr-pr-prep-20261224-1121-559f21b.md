---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: perturb-seq-eval
project: biofm
diff_base: origin/main
gate_start: ec4c6dca1183b9e6fbaef909742fe45855868887
hash_a: dab8f30ed1528016b6bab3f777ae28699200d310c85081bbc01858a4484390e5
hash_b: 3fd4f2baa8e90a99e3d22478cd4b27a754349fc6d44755a761cef767e605f658
hash_c: 4b50f1923e0103ac8cb6db327a0c854818f6de4742c4ec0b6f5289d6762a5313
hash_d: 4b50f1923e0103ac8cb6db327a0c854818f6de4742c4ec0b6f5289d6762a5313
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 559f21bacceb04356b8f6fcb2f3ed03b1d959b2113d28994e0f22b740282e347
test_result: pass
test_attempts:
  - "batch=1/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=1800"
  - "batch=2/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=3/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=4/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=5/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=6/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=7/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=8/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=9/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=10/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=11/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=12/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=13/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=14/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=15/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
  - "batch=16/16 attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
date: 2026-12-24T11:21:20Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): dab8f30 — artifact entering the gate (at ec4c6dc)
- E (final):    559f21b — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  3fd4f2b
- C (triage):    4b50f19
- D (principal): 4b50f19 — auto-approved — no principal 1B1

## Review Summary
CONA-285 supplement build test independent of the commit hash (test only); QG 1 finding >=80 fixed (T1); 1836 passed, 1 skipped on the host and in x86_64 run 51564945217 at ddc7e7d; reviewer-ux: skipped (default globs (user_facing_paths unset))
