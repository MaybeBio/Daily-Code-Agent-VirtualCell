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
gate_start: 3b197074caae46b43e4e77f72b02874be42c9b9b
hash_a: 9a3095fbd86626d735b6c9f2717aa3bfe340b04a1ba080baae530ff806d0f402
hash_b: 2cda7bf398690e9da01a83f378e0c6eefa792eebc7490f11311de5a2ef46e2d1
hash_c: 9a42d0062d476dfc5ee630504c8ad6abbd65d0e96f02107beeef7ecb392dcc46
hash_d: 9a42d0062d476dfc5ee630504c8ad6abbd65d0e96f02107beeef7ecb392dcc46
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 019e3ad92d42ac335b63b3e34afd9a1cb3e9aaf475bd4e6bf8bfa855f483fb2f
test_result: pass
date: 2026-12-16T04:29:23Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 9a3095f — artifact entering the gate (at 3b19707)
- E (final):    019e3ad — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  2cda7bf
- C (triage):    9a42d00
- D (principal): 9a42d00 — auto-approved — no principal 1B1

## Review Summary
HACA-521/HACA-500 retire G-14 extended accession oracle key (agency.yaml) + approvals row 116; own review 1 finding (C-1 row credit) fixed 8c56616; tests quality.test_command_lung-on-chipsim 941 passed 6 skipped 25 deselected (SNAPSHOT-ABSENT host); reviewer-ux: skipped (not user-facing)
