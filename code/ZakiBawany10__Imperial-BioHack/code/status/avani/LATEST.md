# Avani (Packet B: priors): status

Updated: 19:44. **LEFT at ~20:00**. Handover: `docs/handover_B.md`

## Done since last update
- **A4 CANCELLED** (TWAS dropped by Zaki 19:35). Rationale (a) reworded to a deliberate exclusion
- Step 1: `ref/cache/` (HGNC gz + MSigDB); `41_blacklist.py` rebuilds on a fresh clone, identical, ~4 s (fa7a663, 983a6cf)
- **A6** write-up: `docs/handover_B.md` section 4 + `docs/clin_ibd_fix.md` pointer
- `docs/handover_B.md`: files, rebuild commands, OT query, judgement calls, Sub 2 priorities
- A5 direction_flags.csv (2c2895a); A1-A3 earlier

## Unfinished
- **Co-medication fix (step 2) not done; no branch pushed.** Row-level indications are contaminated too, so the planned fix fails. Needs ChEMBL drug.indications or demotion via direction_flags (handover section 4)
- Handover section 7 (reachability): filled in by Avani before leaving

## Questions for Zaki
1. Conflict flagged: INSTRUCTIONS A6 said "don't make the change"; chat said "do it on a branch". I attempted the branch; it's moot because the fix approach doesn't work.

## Suspicious
- 22 of B's 63 anchors are co-medication artefacts (ATP4A/B, XDH, SLC5A2, SLC6A2/3, PTGS1/2, RBX1, CUL4A, DDB1, NCBP1/2, ...)
