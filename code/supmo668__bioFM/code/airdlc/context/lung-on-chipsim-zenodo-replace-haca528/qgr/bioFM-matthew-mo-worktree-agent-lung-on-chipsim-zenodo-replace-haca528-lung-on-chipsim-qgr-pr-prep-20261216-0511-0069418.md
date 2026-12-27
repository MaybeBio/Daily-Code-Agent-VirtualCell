---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: lung-on-chipsim-zenodo-replace-haca528
project: lung-on-chipsim
diff_base: origin/main
gate_start: a04f853c4e02b0d01b8de0c6371aba2ea4dcd36b
hash_a: 0069418940464fc6ceb04911b2567473c803bb589a3dab058f7ff7dffbb2b88f
hash_b: d874c24c38aa33d21950e6a08650cdfc99d93fab7a5a726fab71ee53665c3722
hash_c: f7f2e203e62523ee61e03f521528585d2aab28740b75b88b45de5e65c5398f79
hash_d: f7f2e203e62523ee61e03f521528585d2aab28740b75b88b45de5e65c5398f79
hash_d_source: "auto-approved - no principal 1B1; CTO direction on HACA-528"
hash_e: 0069418940464fc6ceb04911b2567473c803bb589a3dab058f7ff7dffbb2b88f
test_result: pass
date: 2026-12-16T05:11:38Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 0069418 — artifact entering the gate (at a04f853)
- E (final):    0069418 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  d874c24
- C (triage):    f7f2e20
- D (principal): f7f2e20 — auto-approved - no principal 1B1; CTO direction on HACA-528

## Review Summary
HACA-528 publish.state.json only: Zenodo draft 25265659 files list after zenodo-replace-files from arxiv-package run 49721311615 (trunk ca63948); paper.pdf, arxiv tar.gz, SHA256SUMS hashes re-checked against build/deposit; no replace_pending; reviewers code/security/design/test 0 findings, scorer 0 to score; format+lint clean, typecheck SKIP; tests 1033 passed 6 skipped 25 deselected (SNAPSHOT-ABSENT host); reviewer-ux: skipped (not user-facing)
