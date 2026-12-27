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
gate_start: 5c810b9aa5ae0d0247cb1b20046f364ab9bcc3a8
hash_a: 634a9ef9a99542e97745f544d9940b75d853d26fe2977fbed123d6dbfe163bf0
hash_b: 9d76e681bdd3f3721a7d6ed4a4b87c2d585ac68e44b0662bdb847961d72f9a62
hash_c: 1306d0eb745967597dbf16c20b7242aec4762d7edbbbb536bf674fa4a7220350
hash_d: 1306d0eb745967597dbf16c20b7242aec4762d7edbbbb536bf674fa4a7220350
hash_d_source: "auto-approved - no principal 1B1; CTO direction on HACA-524"
hash_e: 9b40b85af352479ac40d0a8c6293f50476e66ee3c2df3e10314f449d622a8c32
test_result: pass
date: 2026-12-16T04:36:20Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 634a9ef — artifact entering the gate (at 5c810b9)
- E (final):    9b40b85 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  9d76e68
- C (triage):    1306d0e
- D (principal): 1306d0e — auto-approved - no principal 1B1; CTO direction on HACA-524

## Review Summary
HACA-524 pre-print PDF: Table 2 wraps in the text block, ledger paths break, singular count of one, overfull-hbox CI guard (opt-in max_overfull_pt, lung 1pt), delivery criteria.tsv; 18 findings, 2 above threshold (F1 non-finite threshold, F2 README), both fixed; tests 969 passed 6 skipped 25 deselected (no DVC snapshot); reviewer-ux: skipped (not user-facing: LaTeX paper and CI script)
