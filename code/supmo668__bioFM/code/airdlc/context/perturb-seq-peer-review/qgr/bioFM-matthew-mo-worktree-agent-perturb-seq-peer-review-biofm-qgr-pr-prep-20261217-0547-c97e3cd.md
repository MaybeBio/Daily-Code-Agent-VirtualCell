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
gate_start: e8ae712d2de7dec2f383b25d667ff20ea6e9042f
hash_a: 7050d68adad8f182177d871d3ba817a55e6b4f6271df8b176e3fd8d80b8022e5
hash_b: 8d0e8b7c85f5bf66b8adbf98199639e66b46359380975bc1e6e17b19dd26d222
hash_c: b08981ae701c16a40228f08a01bc15595fe5da62e05ddc860d08abaa4bf638e1
hash_d: b08981ae701c16a40228f08a01bc15595fe5da62e05ddc860d08abaa4bf638e1
hash_d_source: "auto-approved — no principal 1B1"
hash_e: c97e3cdc9a7d8ecf8eaebf128ad527e27b0d808950b72ef0d04484acf2036a6d
test_result: pass
date: 2026-12-17T05:47:15Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 7050d68 — artifact entering the gate (at e8ae712)
- E (final):    c97e3cd — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  8d0e8b7
- C (triage):    b08981a
- D (principal): b08981a — auto-approved — no principal 1B1

## Review Summary
CONA-168 phase 1 fix round (CR8 one DOI set for caltech and citations, CR9 tests, F04/F05 out_of_scope CONA-172/173): 14 consolidated findings, 2 at/above 80, 8 accepted and fixed (Q1 Q4 Q5 Q7 Q8 Q10 Q11 Q13), 6 rejected with reasons; tests 1384 passed 15 skipped (test_command_perturb-seq-eval); reviewer-ux: 0
