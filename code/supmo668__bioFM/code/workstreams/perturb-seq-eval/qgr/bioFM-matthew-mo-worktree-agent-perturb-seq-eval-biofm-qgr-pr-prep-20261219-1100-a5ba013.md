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
gate_start: ebc71a16884eb0a3be53b15fd3b2552b10c5ff7f
hash_a: ea2d691406241097e5197ef205232c14dd2ad83677eab742e066397db92b889a
hash_b: 2150bf426332f21ff014887a683c77b324fa2dd9e239d7910b2f20baa9fdc168
hash_c: defc6cd6710cde85abcb04ca8c3aacdd037929bf698ed43a83f9eb9709b36c77
hash_d: defc6cd6710cde85abcb04ca8c3aacdd037929bf698ed43a83f9eb9709b36c77
hash_d_source: "auto-approved — no principal 1B1"
hash_e: a5ba0133dabd6adf02cc7898c2b52fdd51484f2755b753113ffa2503c8b9e08a
test_result: pass (resumed: 5 of 16 batches passed in an earlier run on this state)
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
date: 2026-12-19T11:00:46Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): ea2d691 — artifact entering the gate (at ebc71a1)
- E (final):    a5ba013 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  2150bf4
- C (triage):    defc6cd
- D (principal): defc6cd — auto-approved — no principal 1B1

## Review Summary
CONA-226 batch list for perturb-seq-eval test record (16 batches, 1837 tests); QG 2 findings >=80 fixed (S1, S2); reviewer-ux: skipped (config-only)
