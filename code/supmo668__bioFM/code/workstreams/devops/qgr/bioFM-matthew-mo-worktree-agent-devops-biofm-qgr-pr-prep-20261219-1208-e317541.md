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
gate_start: 9e44fcc799c5c86ce8c25653e4f0d5ecd5c1046c
hash_a: e317541a20b736645eb7c15c8bed421909c046f2d8fe8c2f490305af93befa31
hash_b: 6a9ad7b974105cfc3a6dc74478cf6676684467bee2d10406c9ea8c4b6164afe0
hash_c: d8280f319012f6a6efab771674d15c02c5803615d3276cb32d3422d987c673cb
hash_d: d8280f319012f6a6efab771674d15c02c5803615d3276cb32d3422d987c673cb
hash_d_source: "auto-approved — no principal 1B1"
hash_e: e317541a20b736645eb7c15c8bed421909c046f2d8fe8c2f490305af93befa31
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
date: 2026-12-19T12:08:50Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): e317541 — artifact entering the gate (at 9e44fcc)
- E (final):    e317541 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  6a9ad7b
- C (triage):    d8280f3
- D (principal): d8280f3 — auto-approved — no principal 1B1

## Review Summary
CONA-225: pr-prep for devops/cona-223-sealed-schedule-alerts (sealed-suite schedule alerts workflow); review clean (no finding >=80), actionlint clean, perturb-seq-eval batched record pass 16/16
