---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: devops
project: lung-on-chipsim
diff_base: origin/main
gate_start: ba65d9884e93f28c2d87c16ab136b6c5a6cec941
hash_a: 8eb2d57d9c793170de02707431b553988ba8e2741a6ccc65852288a89a14bd83
hash_b: dd402e699adbabd003105a5b8cb35eb1d1d629f4ce3ef6961ee9e2c129677306
hash_c: 24c16dbcb688277c180ebe37892d28d40fd93ba6de5f7d1a7903471b6885bd9f
hash_d: 24c16dbcb688277c180ebe37892d28d40fd93ba6de5f7d1a7903471b6885bd9f
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 35be5c5ccec48b4b914f1190650073a2283cfa9a8807abda98ca6d233815cee6
test_result: pass
date: 2026-12-16T07:10:03Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 8eb2d57 — artifact entering the gate (at ba65d98)
- E (final):    35be5c5 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  dd402e6
- C (triage):    24c16db
- D (principal): 24c16db — auto-approved — no principal 1B1

## Review Summary
HACA-536 pr-prep devops/haca-525-referee-key-flip landing 2: referee_command_lung-on-chipsim pipes the runner from the sealed dir _referee/; 3 findings >= 80 (R2 92 test accepted landing-1 command, R1 85 command honoured git replace refs, R4 80 stale runner header), 3 fixed (b398b99 red tests, a1dd4ce GIT_NO_REPLACE_OBJECTS=1, 00f2707 header), 0 deferred; 4 below threshold dropped (R8 50, R5 35, R7 30, R9 15); live referee 171 declared 170 pass 1 fail paper/subjects (unchanged); format+lint pass, typecheck SKIP; tests quality.test_command_lung-on-chipsim 1093 passed 5 skipped 25 deselected (SNAPSHOT-ABSENT host); reviewer-ux: skipped (default globs (user_facing_paths unset))
