---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: organ-chip-sim
project: bioFM
diff_base: origin/main
gate_start: 6feaf918b61c44f29b7bd9883dffcf85af6a05c8
hash_a: 28850b4c45a2d8f7f4921982fa6d7a470a5da8a019442809941115eb6e2649f8
hash_b: 1cac39d48b91fc77eaad62bcd23eec23bbfea4639b9d7d64222a0c01c179befd
hash_c: 3c5220ddbcad4fc6fc95fc219ecb2e97534288f00c83465f5167bd49c8efbebb
hash_d: 3c5220ddbcad4fc6fc95fc219ecb2e97534288f00c83465f5167bd49c8efbebb
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 7f05f9cbcae5c9cd39a9fa4e3f70eab3f885fa5120d49073ec8413ff447214fd
test_result: pass
test_attempts:
  - "batch=whole attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
date: 2026-12-24T05:23:39Z
---

# Receipt: pr-prep — bioFM

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 28850b4 — artifact entering the gate (at 6feaf91)
- E (final):    7f05f9c — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  1cac39d
- C (triage):    3c5220d
- D (principal): 3c5220d — auto-approved — no principal 1B1

## Review Summary
CONA-262 re-gate: program-framing paragraph + 7 doc-consistency findings (QG-RATIFIED 90, QG-E5-RESEARCH 83 >=80; C-1/QG-BOUNDARY-A6/QG-ANCHOR-FENCE/QG-FLOOR-KWARG below; row-211 rejected), all fixed; design docs only, reopens no scope; reviewer-ux: skipped (not-user-facing); lenses: ml; roster: code security design test ml
