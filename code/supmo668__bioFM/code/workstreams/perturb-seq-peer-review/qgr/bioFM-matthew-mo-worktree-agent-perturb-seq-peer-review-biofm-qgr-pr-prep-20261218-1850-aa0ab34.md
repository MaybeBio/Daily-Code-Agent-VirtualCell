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
gate_start: 22e5fb1b5357a09b661bd1b1a5d7c5fa32b56918
hash_a: a0bb8e10ca05907072e7dd212345c6476e476ed9c1c1c45968a3bd0516157a23
hash_b: 3cc396ba07149821fb33ce78f50c82ecf8e94283c8c8252da6475e0a1a96f770
hash_c: 90e503fc0ea5492f9cbaef9844eca3bfddb49d14c9215746cf2cad24a970558b
hash_d: 90e503fc0ea5492f9cbaef9844eca3bfddb49d14c9215746cf2cad24a970558b
hash_d_source: "auto-approved — no principal 1B1"
hash_e: aa0ab34a1952ba552e2a2e9cc8e25a0c8f483fc0c643a13eec999789af8c829a
test_result: pass
date: 2026-12-18T18:50:51Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): a0bb8e1 — artifact entering the gate (at 22e5fb1)
- E (final):    aa0ab34 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  3cc396b
- C (triage):    90e503f
- D (principal): 90e503f — auto-approved — no principal 1B1

## Review Summary
CONA-200 pr-prep (phase 4: 4.1 anonymous build, 4.2 TMLR package, 4.3 evidence; T2.3 sees merges): scorer kept 2 (S1, T4), both fixed test-first; 7 lower-scored fixed (T1, S3, T3, T10, D8, D10, D2); C7 test re-anchored after S1; findings/triage lists rebuilt from QGR-Finding trailers after the earlier run's scratch was lost; tests 1718 passed 0 failed (test_command_perturb-seq-eval); TMLR build not run: tectonic, pdftotext, pdfinfo absent; reviewer-ux: skipped (default globs (user_facing_paths unset))
