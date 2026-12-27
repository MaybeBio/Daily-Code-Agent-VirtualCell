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
gate_start: 952cc28fd1ed3a90c09f1c9279ae979769680b22
hash_a: 27ba68b92de4cd5471ea5e058011bd511d752842c00ae1dc6f5b9542c1a2596b
hash_b: 939fe7f916160e192e43fe19af949416e00ebba545108de6b081cba4d818bc81
hash_c: d7c86b88ceaca36e3342072b93bf29a12fafb280d6efb5c0029bd88fb2335605
hash_d: d7c86b88ceaca36e3342072b93bf29a12fafb280d6efb5c0029bd88fb2335605
hash_d_source: "auto-approved - no principal 1B1; CTO direction on HACA-414 (re-receipt after the CTO's release bump 952cc28)"
hash_e: 27ba68b92de4cd5471ea5e058011bd511d752842c00ae1dc6f5b9542c1a2596b
test_result: pass
date: 2026-12-16T02:14:44Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 27ba68b — artifact entering the gate (at 952cc28)
- E (final):    27ba68b — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  939fe7f
- C (triage):    d7c86b8
- D (principal): d7c86b8 — auto-approved - no principal 1B1; CTO direction on HACA-414 (re-receipt after the CTO's release bump 952cc28)

## Review Summary
lung-on-chipsim pre-print re-receipt after the CTO's release bump 952cc28 (agency.yaml framework.version 0.7.1 -> 0.8.0, the only change since 5187567); delta review 0 findings; prior gates 6ba1cb3 and d8d4d62 stand; tests 937 passed 5 skipped 25 deselected (integration, SNAPSHOT-ABSENT host), same as 6ba1cb3; accession oracle not run (retirement with the board, HACA-500)
