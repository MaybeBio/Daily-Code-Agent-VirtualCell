---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: lung-on-chipsim-preprint
project: lung-on-chipsim
diff_base: origin/main
gate_start: 7687c625e80e622958ccf599f14ed887964fc23f
hash_a: bc6795ca26bfc555c91ee110770621074fbb63a294a78cee08ded9ee56c3269b
hash_b: 350c5bfa0e89a792a185eaa6d58f9afa1debe1477bf433f59dce6b6fd15a373e
hash_c: f247ac11b0be5158fa525af0c6d1203005dc0954c23619880000e3035751334c
hash_d: f247ac11b0be5158fa525af0c6d1203005dc0954c23619880000e3035751334c
hash_d_source: "auto-approved - no principal 1B1; CTO rulings on HACA-414 (U-006 suite correction, test command option a)"
hash_e: d8d4d62ce0a87e77f8cf4e3a0f9556b11a491f35b473b6051c4e992eef8fea3e
test_result: pass
date: 2026-12-16T00:27:39Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): bc6795c — artifact entering the gate (at 7687c62)
- E (final):    d8d4d62 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  350c5bf
- C (triage):    f247ac1
- D (principal): f247ac1 — auto-approved - no principal 1B1; CTO rulings on HACA-414 (U-006 suite correction, test command option a)

## Review Summary
lung-on-chipsim pre-print U-001..U-009: referee 171/171; 4 reviewers + own, 5 findings >=80 fixed one commit each, 17 below threshold recorded (SEC-1 -> HACA-498); tests 926 passed 5 skipped 36 deselected (integration, SNAPSHOT-ABSENT host); extended accession oracle not runnable: its target file tests/test_accession_pattern_matrix.py exists in no ref
