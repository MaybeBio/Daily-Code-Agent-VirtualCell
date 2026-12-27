---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: lung-on-chipsim-delivery-review-haca158
project: lung-on-chipsim
diff_base: origin/main
gate_start: 5b4d58d03056ba9bfa8396f61e92c679555a71db
hash_a: ff640f2d2c6161c7090c8d24207d4ea3a4ea9611d538ead18ef3df7fd33c1044
hash_b: 3e080a430b2718b6419694eb28efdab50effb1f52b4a46edbc237a4de82b4ec6
hash_c: 9f2c893a355b431c154ad2332ce6e03375257a1877be40ae92665296ded6b74d
hash_d: 9f2c893a355b431c154ad2332ce6e03375257a1877be40ae92665296ded6b74d
hash_d_source: "auto-approved - no principal 1B1; CTO direction on HACA-533"
hash_e: ff640f2d2c6161c7090c8d24207d4ea3a4ea9611d538ead18ef3df7fd33c1044
test_result: pass
date: 2026-12-16T05:40:17Z
---

# Receipt: pr-prep — lung-on-chipsim

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): ff640f2 — artifact entering the gate (at 5b4d58d)
- E (final):    ff640f2 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  3e080a4
- C (triage):    9f2c893
- D (principal): 9f2c893 — auto-approved - no principal 1B1; CTO direction on HACA-533

## Review Summary
HACA-533 delivery review documents only (workstreams/lung-on-chipsim-preprint review/, qa/, PVR goals list, criteria.tsv numbered, AND.md symlink, approvals rows 7-8); projects/ and A-and-D.md untouched; paper check/deposit/sealed tests read workstreams/lung-on-chipsim/ only; reviewers code 2+1info, security 0, design 3+1info, test 0, own 0; scorer kept 4 (criteria row 5 tracker evidence 88, delivery.md:77 source 82, delivery.md:60 wording 80, qa deck/notes name order 80), all valid, routed to the CTO unfixed by HACA-533 direction (page, deck and notes not edited); format+lint clean, typecheck SKIP; tests 1033 passed 6 skipped 25 deselected (SNAPSHOT-ABSENT host); reviewer-ux: skipped (default globs (user_facing_paths unset))
