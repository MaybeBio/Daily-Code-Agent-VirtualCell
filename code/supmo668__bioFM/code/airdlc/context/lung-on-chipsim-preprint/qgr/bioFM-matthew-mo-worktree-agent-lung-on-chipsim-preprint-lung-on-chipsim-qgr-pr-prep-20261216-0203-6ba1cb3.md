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
gate_start: 78c0c57948b666cb3fb82259b31824eb19cf3ead
hash_a: 6ba1cb3c58e6cf6932ee4b9dedb03f091a4917431b084b2cd524a256c10f7ebf
hash_b: f1b05f29a9b897a2ec626725000c623667299fd24789064cfa0ff116ef035e90
hash_c: 7cd8bcafd2c292faa97b1c1929fb21dc84f7978328ac109319d1ac3afa1ede84
hash_d: 7cd8bcafd2c292faa97b1c1929fb21dc84f7978328ac109319d1ac3afa1ede84
hash_d_source: "auto-approved - no principal 1B1; CTO ruling on HACA-414 (HACA-501 finding, Reviewer option a)"
hash_e: 6ba1cb3c58e6cf6932ee4b9dedb03f091a4917431b084b2cd524a256c10f7ebf
test_result: pass
date: 2026-12-16T02:03:45Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 6ba1cb3 — artifact entering the gate (at 78c0c57)
- E (final):    6ba1cb3 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  f1b05f2
- C (triage):    7cd8bca
- D (principal): 7cd8bca — auto-approved - no principal 1B1; CTO ruling on HACA-414 (HACA-501 finding, Reviewer option a)

## Review Summary
lung-on-chipsim pre-print re-receipt after HACA-501: 78c0c57 removes @pytest.mark.integration from the two S7 gitignore guards (Reviewer's remedy, CTO ruling); delta review 0 findings; prior gate d8d4d62 review stands; tests 937 passed 5 skipped 25 deselected (integration, SNAPSHOT-ABSENT host), +11 selected vs d8d4d62; accession oracle not run (retirement with the board, HACA-500)
