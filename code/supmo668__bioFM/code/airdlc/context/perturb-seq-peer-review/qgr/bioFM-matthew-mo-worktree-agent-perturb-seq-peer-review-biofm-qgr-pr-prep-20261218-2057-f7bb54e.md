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
gate_start: 4c8e355d4fa496cbf44b03713e2849aae0f87170
hash_a: caa26b9593660d44d22b2e3293c0587f0b850416164b089b4bc0f9006b75b308
hash_b: bc880e5b80fb1b4d9212e44dcefc8ea4e91ea2d2b2c0ec18a3946edf397689ef
hash_c: a7f2f499bef3ba1effd38921454ec2621709e82fa853e45a16cc475821e0a9e2
hash_d: a7f2f499bef3ba1effd38921454ec2621709e82fa853e45a16cc475821e0a9e2
hash_d_source: "auto-approved — no principal 1B1"
hash_e: f7bb54ea4305485d00dec8768f5e20428e24f79a1c54587d9ce6f60e4dd098f9
test_result: pass
date: 2026-12-18T20:57:25Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): caa26b9 — artifact entering the gate (at 4c8e355)
- E (final):    f7bb54e — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  bc880e5
- C (triage):    a7f2f49
- D (principal): a7f2f49 — auto-approved — no principal 1B1

## Review Summary
CONA-206 re-sign after the CTO's merge of origin/main (C4 row, CR17-CR21) and version bump; 11 raw findings, 6 above threshold, all fixed (flaky commit-hash test, build-record load errors, shallow-clone tests, docstring, T4.1 rule, C7a under R4); tests 1797 passed; reviewer-ux: skipped (not-user-facing)

## Quality Gate Report (CONA-206 pr-prep, re-sign on the merge head)

**Scope:** origin/main...HEAD at start 4c8e355d (the CTO's merge of origin/main and the 0.11.14 bump on top of receipt d771daf). The merge changed only AND.md (C4 row, CR17 to CR21) and agency.yaml.

### Stage 1 attribution
- reviewer-code: 1 · reviewer-security: 1 · reviewer-design: 5 · reviewer-test: 5 · reviewer-ux: skipped (not-user-facing)
- reviewer-scorer: scored 11 (after merging duplicates), 6 at or above 80: F1 (T1, 95), F2 (C1/D1, 88), F3 (D4, 82), F4 (T2, 80), F5 (T4, 80), F6 (D2, 80)
- Own review: the merged C4 row keeps both sides; CR17 (manuscript.pdf) and CR19 (five statement keys, string or mapping) agree with check.py and statements.yaml; check.py package still fails only on the six author-owned items.

### What was found and fixed (one commit per finding, QGR-Finding trailers)
- F1: test_supp_a_commit_hash_of_the_repository_fails was flaky (about 3.7% of runs): the fixture's commit hash is random, and a 7-character prefix of digits only is not taken for a hash. The test now uses the shortest prefix commit_tokens counts; a new test pins the rule. Red reproduced with hash 2018531….
- F4: check.py package now says why a build record cannot be read (YAML error, not a mapping, no sha256) instead of comparing with None. Red then green (3 cases).
- F5: tests for T4.6 failing on a shallow clone and on a root git cannot read.
- F2: the check.py docstring says `all` runs supplement only with --zip.
- F3: T4.1 states the build-record sha256 rule.
- F6: C7a traced under R4 (traceability row and heading).

### Below threshold (not fixed here)
- S1 (65): pdf_streams_text decodes only FlateDecode and plain strings; hex/UTF-16 strings and other filters are not read. Defence in depth; pdftotext/pdfinfo still cover text and metadata. Follow-up.
- T3 (60) provenance sha256 compared case-sensitively; T5 (55) no-endstream branch untested; D3 (50) T4.6 sits before T4.5; D5 (35) the CR21 preamble wording came from main (CONA-209).

### Checks
- ruff check / ruff format --check on the two changed Python files: pass. format/lint/typecheck keys: NOTSCOPED for this role.
- Tests: `test-result run` (quality.test_command_perturb-seq-eval) → 1797 passed in 352.29s (aarch64 host). Failing: 0.
