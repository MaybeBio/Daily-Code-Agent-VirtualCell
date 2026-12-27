---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: perturb-seq-peer-review
project: biofm
diff_base: origin/main
gate_start: 8c70dc456d1945d7a9ec09364cec97878ada44db
hash_a: dd72867abcbfcec191596becff3e62170bb52f8e9a1984ce595863f32c86a9a5
hash_b: eec9bd5e4d1ec791330586a80b4495dc1d600f1876d8950bf4e86ab5b8cccfd2
hash_c: 20461f228d265137bf0cdf1e82e1a4b985088af46f696322eabc80cda2e2e802
hash_d: 20461f228d265137bf0cdf1e82e1a4b985088af46f696322eabc80cda2e2e802
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 5808255214b2a0125b3a892b68bc6f93ef00a50cb5d698119eeb6247f7a1a757
test_result: pass
date: 2026-12-18T01:54:38Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): dd72867 — artifact entering the gate (at 8c70dc4)
- E (final):    5808255 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  eec9bd5
- C (triage):    20461f2
- D (principal): 20461f2 — auto-approved — no principal 1B1

## Review Summary
CONA-199 pr-prep at 89f41c8: T2.3 touches-only counts manuscript source only (CR15), T2.1 binding recorded (CR16), diff-tree -z read as bytes; QG 9 findings scored, 1 kept (F1) and fixed test-first, F4 test added; referee 318 planned 313 pass 0 fail 5 skip; tests 1610 passed 8 skipped (test_command_perturb-seq-eval); reviewer-ux: skipped (default globs (user_facing_paths unset))
