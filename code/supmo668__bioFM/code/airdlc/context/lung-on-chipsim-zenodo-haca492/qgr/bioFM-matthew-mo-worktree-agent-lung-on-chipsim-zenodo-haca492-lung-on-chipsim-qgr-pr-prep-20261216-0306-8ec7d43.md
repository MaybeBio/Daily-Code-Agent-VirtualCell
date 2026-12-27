---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: lung-on-chipsim-zenodo-haca492
project: lung-on-chipsim
diff_base: origin/main
gate_start: 5ea16100e272e9acf41acd978870e17582505c7a
hash_a: 5b5d7bc53acf4bedb3a1bf3ed7066a95b279a6d13f8764aec5f9ca1fde00aa1e
hash_b: ffafb29af1f75c3eaf58d530c1e6a1267fbb6ea3345d52d2474c9d01bdb96ac7
hash_c: 818d280b8b6ca8582a58794740a6b6608a1c0d75e87ca308bea2542b2e0b7d6c
hash_d: 818d280b8b6ca8582a58794740a6b6608a1c0d75e87ca308bea2542b2e0b7d6c
hash_d_source: "auto-approved - no principal 1B1; CTO direction on HACA-492"
hash_e: 8ec7d43b7226c07c277420d842c9e5ddcf50c1bd71384a7cbb93cb73cb910fbb
test_result: pass
date: 2026-12-16T03:06:13Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 5b5d7bc — artifact entering the gate (at 5ea1610)
- E (final):    8ec7d43 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  ffafb29
- C (triage):    818d280
- D (principal): 818d280 — auto-approved - no principal 1B1; CTO direction on HACA-492

## Review Summary
HACA-492 lung-on-chipsim Zenodo draft deposit: deposit render/stage (redacted configs, InChIKey/accession scan), submit.py --draft/draft_only/dry_run_only/state_file, runbook 12, production draft 25265659 reserved DOI 10.5281/zenodo.25265659 unpublished; reviewers code/security/design/test, scorer kept 1 of 21 (F1 Figshare guard) fixed, plus F3 F8 F10; tests 941 passed 6 skipped 25 deselected (SNAPSHOT-ABSENT host); reviewer-ux: skipped (not user-facing)
