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
gate_start: 9912c94b005683b785191abc7f011dbd9f42f419
hash_a: 2035a9891f8289a56b9509e0eedeb59674be0426021d289d863f231a7ffd1deb
hash_b: 3e13afd37d6434b9de7f4918f01debc24833b925f64c9ccec49723ccd382e00c
hash_c: 6276e5fbb86ba68c1fb9f20d5e41e3ab1657f97122d159d3c165898c268729f2
hash_d: 6276e5fbb86ba68c1fb9f20d5e41e3ab1657f97122d159d3c165898c268729f2
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 8f5a31b0fee79995a549711faad9024ca4fb4a1af3e4f313a5a802ca73bf82ea
test_result: pass
date: 2026-12-17T14:13:40Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 2035a98 — artifact entering the gate (at 9912c94)
- E (final):    8f5a31b — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  3e13afd
- C (triage):    6276e5f
- D (principal): 6276e5f — auto-approved — no principal 1B1

## Review Summary
CONA-170 referee key perturb-seq-eval: 4 kept, 3 fixed (T1-T3 test), 1 deferred (D2 comment wrap, CTO no-agency.yaml-edit ruling); tests 1407 passed 14 skipped; reviewer-ux: skipped (CTO ruling CONA-170; globs match only archived evidence .html)
