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
gate_start: 912fe60ce62d2ca960a3758051c1236a49404fea
hash_a: 117b8a4ed21d9deb50d76460eaa420a3bdc2263b46fce6422c570978bf83ed16
hash_b: 4304f0a15181fd429547d73d459b4338e812786bec9f717b5d287f998b52ce84
hash_c: 69befade9400fa6033703f28c9bb938c1442cbbcdd4f3c4b57468f2ec1699c5e
hash_d: 69befade9400fa6033703f28c9bb938c1442cbbcdd4f3c4b57468f2ec1699c5e
hash_d_source: "auto-approved - no principal 1B1"
hash_e: 2a57e4f7208bc25bccb747cf08ba8e8b1fb308d95c2588909215ba13dbed0f08
test_result: pass
date: 2026-12-18T21:50:56Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 117b8a4 — artifact entering the gate (at 912fe60)
- E (final):    2a57e4f — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  4304f0a
- C (triage):    69befad
- D (principal): 69befad — auto-approved - no principal 1B1

## Review Summary
CONA-212 T4.3 stream pass decodes hex, UTF-16 and escaped literal strings; 24 raw findings (code, security, design, test, own), 1 above threshold 80 (SEC-1 quadratic BOM-literal scan) fixed with a red test, 5 below-threshold fixed, 8 pre-existing deferred to a follow-up; tests 1681 passed 16 skipped; reviewer-ux: skipped (not-user-facing)
