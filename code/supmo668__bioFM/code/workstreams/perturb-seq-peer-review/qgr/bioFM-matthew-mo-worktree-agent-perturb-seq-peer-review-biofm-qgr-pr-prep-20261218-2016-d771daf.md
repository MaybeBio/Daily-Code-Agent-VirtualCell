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
gate_start: fbd8939cf8e4fa0bcd59b00be84c9632cb7e57e1
hash_a: f87daf65b2000c2d86412b9f06002dd34f1979cc0521b52216539841e5c2badc
hash_b: 4b24c3be5a164c873c4ca807b3dcabe44c144940ce6091c8b4fb267a754ae8fa
hash_c: 202e408cde1e667eb25ecf9c9be4da2275695234b247ecc6eae9a281016a34d2
hash_d: 202e408cde1e667eb25ecf9c9be4da2275695234b247ecc6eae9a281016a34d2
hash_d_source: "auto-approved — no principal 1B1"
hash_e: d771daf83dce8f45c0e2bac9103acb0651b9a530659b7b53bc31d44dd5235758
test_result: pass
date: 2026-12-18T20:16:19Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): f87daf6 — artifact entering the gate (at fbd8939)
- E (final):    d771daf — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  4b24c3b
- C (triage):    202e408
- D (principal): 202e408 — auto-approved — no principal 1B1

## Review Summary
CONA-206 phase 4 fix: CI build of the anonymous TMLR PDF (T4.3 clean), TMLR page measure (22 pages; 21.76), anonymised supplementary ZIP with scrub and fail-closed T4.6 check; 46 raw findings, 4 above threshold, all fixed; tests 1791 passed; reviewer-ux: skipped (not-user-facing)

## Quality Gate Report (CONA-206 pr-prep)

**Scope:** origin/main...HEAD, 12 files (workflow, build_anon.py, build_supplement.py, check.py, tests, TMLR package records, AND.md).

### Stage 1 attribution
- reviewer-code: 8 · reviewer-security: 7 · reviewer-design: 10 · reviewer-test: 13 · reviewer-ux: skipped (not-user-facing)
- reviewer-scorer: scored 46 raw (after merging duplicates), 4 at or above 80: S1 (repository commit hashes in the ZIP), S2 (home path and repository name in the ZIP), S3 (compressed and non-text members unread, fail open), T2 (no test that the build refuses with no author)
- Own review: 0 beyond the above

### What was found and fixed
All accepted, the below-threshold ones too; fix commits carry QGR-Finding trailers.
- S1/S2: build_supplement.py replaces the repository's commit hashes (anoncommit<N>), its name (anonrepo, identifiers included) and home paths (/anon/) in the shipped text and file names. check.py supplement (T4.6) now fails on any of these.
- S3/C1/C2/C3/S7: members are read by content (nested ZIPs to 3 levels, gzip, bzip2, xz, PDF FlateDecode streams, UTF-16). Anything it cannot read fails: undecodable or truncated archives, deeper nesting, unknown binaries, members over 200 MB, and `.git` at any depth. Comments are read too.
- S4: T4.3 also reads the PDF's objects and inflated streams (link targets, XMP).
- S5/S6: the tectonic action is pinned to a commit SHA; only a green run uploads the submission artifact; checkout fetches full history.
- C4/C5/C6/T1/D4/D8: the page measure uses the last References heading, takes the text area from the median body page, reads attributes in any order, and filters a single page's running header; main_body_measure replaces the misnamed alias.
- C7/T8: the ZIP is built from git's index.
- D2/D3/D5/D6/D7: AND.md C4/C7a/C9/T4.6 updated; T4.6 tags; check_package checks the manuscript sha256; `all` reads the supplement only with --zip; the statement lists every left-out category.
- No change: D9 (the provenance file records the command actually used).

### Checks
- format: `ruff format --check` on changed .py → pass. lint: `ruff check --select E9,F63,F7,F82` → pass. Typecheck: SKIP (quality.typecheck_command_perturb-seq-eval).
- tests: `test-result run` (quality.test_command_perturb-seq-eval) → 1791 passed in 391.93s (aarch64 host).
- CI peer-review-anon run 50377934798 at 092be61f → success: PDF built, T4.3 clean on the built and the committed PDF, page count measured, ZIP built, T4.6 clean.
- Failing: 0.
