---
receipt_version: 4
type: qgr
boundary: pr-prep
org: bioFM
principal: matthew-mo
agent: worktree-agent
workstream: devops
project: airdlc-tree
diff_base: origin/main
gate_start: 2b17627ae70c5969ee9ed279561281e506a092ab
hash_a: 189e059ed25aca33c6b79a009bc305170ec76fbff80bca23fa5fe6d00eb3bb6e
hash_b: 1899a003c7f5cabfca2170227f11792bc0442491e48058589b526fe0693311a3
hash_c: 6749eba362ff1dba0c2ad3d3916cfdf2044f4a8a5da94a92c70bdd4cffe78a73
hash_d: 6749eba362ff1dba0c2ad3d3916cfdf2044f4a8a5da94a92c70bdd4cffe78a73
hash_d_source: "auto-approved — no principal 1B1"
hash_e: 189e059ed25aca33c6b79a009bc305170ec76fbff80bca23fa5fe6d00eb3bb6e
test_result: pass
test_attempts:
  - "batch=whole attempt=1 class=none timeouts=0 other=0 result=pass exit=0 limit=900"
date: 2026-12-25T20:18:20Z
---

# Receipt: pr-prep — airdlc-tree

## Verifiable hashes (computed by receipt-sign; E recomputed + matched by receipt-verify)

- A (original): 189e059 — artifact entering the gate (at 2b17627)
- E (final):    189e059 — artifact after all fixes (verification anchor)

## Procedural attestation log (recorded, not independently verifiable)

These attest that each stage ran. Their inputs are ephemeral (review output,
triage notes, 1B1 transcripts) and cannot be reconstructed after the fact, so
they are a procedural log — NOT a cryptographic chain.

- B (findings):  1899a00
- C (triage):    6749eba
- D (principal): 6749eba — auto-approved — no principal 1B1

## Review Summary
pr-prep CONA-298 (PR #129): airdlc/ tree follow-up, path corrections + devops approvals row 2; 1 finding >= 80 (F5) fixed, F3 F4 fixed earlier on the branch; C11/CR3 = APPROVALS_REL, row 2 = card 3934f500; test_result is the chipsim-transport suite (235 passed, 4 deselected), PR CI green at be8b9dbe; reviewer-ux: skipped (markdown context only)
