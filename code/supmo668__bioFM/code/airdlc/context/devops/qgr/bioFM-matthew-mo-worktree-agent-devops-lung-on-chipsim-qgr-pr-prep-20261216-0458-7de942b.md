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
gate_start: d53b0344eecc857ada356d32a9bce2184f6b8aee
hash_a: 7de942bfbc37edc125e92dce5f84c497cca2624c04ae221fcce98122c151734e
hash_b: c8cfe0c2a62590c0faae230dda1b952a969d68e41b4613a09ded3d1e97829b8e
hash_c: 65974813d38b38b4f8938fbeb543f581973cb9f3ba83c082a1adf2bb5992ad31
hash_d: 65974813d38b38b4f8938fbeb543f581973cb9f3ba83c082a1adf2bb5992ad31
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 7de942bfbc37edc125e92dce5f84c497cca2624c04ae221fcce98122c151734e
test_result: pass
date: 2026-12-16T04:58:46Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 7de942b — artifact entering the gate (at d53b034)
- E (final):    7de942b — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  c8cfe0c
- C (triage):    6597481
- D (principal): 6597481 — auto-approved — no principal 1B1

## Review Summary
HACA-527 re-receipt of HACA-500 G-14 extended accession oracle key retirement after main merge 7040d27 and 0.10.1 bump d53b034; 0 findings >= 80 (5 below: S-1 30, D-1 35, D-2 45, D-3 25, T-1 30); format+lint pass, typecheck SKIP; tests quality.test_command_lung-on-chipsim 1019 passed 6 skipped 25 deselected (SNAPSHOT-ABSENT host); reviewer-ux: skipped (default globs (user_facing_paths unset))
