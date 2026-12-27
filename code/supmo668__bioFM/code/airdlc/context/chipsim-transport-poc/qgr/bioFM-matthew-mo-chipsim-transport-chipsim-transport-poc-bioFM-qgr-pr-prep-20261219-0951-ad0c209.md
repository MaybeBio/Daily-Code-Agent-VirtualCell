---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: chipsim-transport
workstream: chipsim-transport-poc
project: bioFM
diff_base: origin/main
gate_start: 03c2ceab840fbb9acb03d270a15cc85d66186ae7
hash_a: 4fc79b87c6a4ca6998dd7f83e8188d9a4d4aac768fa3ac74dcc60cc1ded7dd79
hash_b: 76bc0af3a6c446add21e2607154dba3d34080b936a8a69dd7406f92dd69f650a
hash_c: 6adc77bd4eff4ebd8f4a4413b41faa74f3ed65eee4ae1e7ada65f5ffcadbc1f2
hash_d: 6adc77bd4eff4ebd8f4a4413b41faa74f3ed65eee4ae1e7ada65f5ffcadbc1f2
hash_d_source: "auto-approved — no principal 1B1"
hash_e: ad0c2090bb568b6e3c6036d36b3f900eb70358b121b42937c55581d2f021c5f0
test_result: pass
date: 2026-12-19T09:51:08Z
---

# Receipt: pr-prep — bioFM

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 4fc79b8 — artifact entering the gate (at 03c2cea)
- E (final):    ad0c209 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  76bc0af
- C (triage):    6adc77b
- D (principal): 6adc77b — auto-approved — no principal 1B1

## Review Summary
chipsim-transport-poc re-gate on trunk-integrated v0.12.0: 2 findings fixed (T1 fabricate-guard, T2 CLI), 4 below-threshold recorded; sealed referee 353/353; reviewer-ux: skipped (not-user-facing); lenses: ml; roster: code security design test ml scorer
