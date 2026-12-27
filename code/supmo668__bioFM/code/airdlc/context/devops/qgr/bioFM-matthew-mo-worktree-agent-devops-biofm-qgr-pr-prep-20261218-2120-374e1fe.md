---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: devops
project: biofm
diff_base: origin/main
gate_start: 48f7b32953dfe63f6905ac7227581deb9decdc05
hash_a: 374e1fe01ac9a525fc7a4baf22a74168b871e0fea3296b2f6cf5e25ee4fa5440
hash_b: 6df460e6648291ed6d59cb0bdead9d81604a4b820902388d5fb695ed0460e9d9
hash_c: f69f282023d986a470606b1aa9304385073466f0c2477c780a780eab3036aed4
hash_d: f69f282023d986a470606b1aa9304385073466f0c2477c780a780eab3036aed4
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 374e1fe01ac9a525fc7a4baf22a74168b871e0fea3296b2f6cf5e25ee4fa5440
test_result: pass
date: 2026-12-18T21:20:36Z
---

# Receipt: pr-prep — biofm

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 374e1fe — artifact entering the gate (at 48f7b32)
- E (final):    374e1fe — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  6df460e
- C (triage):    f69f282
- D (principal): f69f282 — auto-approved — no principal 1B1

## Review Summary
CONA-211 pr-prep devops/cona-210-sealed-suite-ci: 1 new workflow (perturb-seq-peer-review-sealed.yml, referee change AIR-4491); 11 findings from 4 reviewers, 0 at or above threshold 80 (top: F2 trigger coverage 45); lint clean, no Python changed; tests 1710 passed, 8 skipped (test_command_perturb-seq-eval); sealed suite CI run 50387861257 green: PLAN 408, 403 pass, 0 fail, 5 skip, package/T4.3 17 pass; reviewer-ux: skipped (no user-facing diff)
