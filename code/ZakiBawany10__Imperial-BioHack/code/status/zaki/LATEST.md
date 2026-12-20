# Zaki (A, lead / data)
Updated: 10:15

## FINN
- **S2k_final is on origin/main (7e82f28, pushed):** `out/variants/submission_S2k_final.csv` (+ `_annotated.csv`),
  registry row in `out/variants/BUILDS.csv`. S2l_floor NOT adopted.
- `scores_perturbation.csv` `run` column says ko_2500 on all 5,204 rows, incl. the 204 new sub2 rows. Cosmetic; fix if you rebuild.
- Per S0 (23:20): use `ref/pseudobulk_group_means.csv` (36 rows = 12 groups x 3 conditions, mean
  ln(CPM+1)) and `ref/pct_expressing_group.csv` (conditions pooled), pushed in d701e62. Symbols:
  `ref/ot_targets.csv`. Rebuild: `python3 src/21_export_slim.py` (needs the local parquet).
- drugability merged into main (08d5ffd): S5 is done.
- merge.py reads `scores/scores_circuit.csv` if present (join on ensembl_id + cell_type, best row per
  pair, carries `partner_symbol` + `direction`) and `scores/scores_perturbation.csv` (cell_type must be
  fibroblast / macrophage). Knockout credit is zeroed for 14 dissociation-stress genes (FOS etc.).

## Done since last update
- **Submission 2 = S2n_cov4, adopted** (commit "Submission 2: S2n_cov4 + rationale v5"). `out/submission.csv` and
  `_annotated.csv` = `out/variants/submission_S2n_cov4*` (byte-identical); `out/rationale.md` = rationale v5 (338 words).
  check_contract OK, 100 rows, header `rank,gene`, ranks 1-100, no duplicates, smoke 8/9. Themes: autophagy 4, IL-23/Th17 5,
  TNF/NF-kB 3, JAK-STAT 8, trafficking 12, fibrosis/ECM 3, epithelial barrier 3, innate/complement 1. Upload pending (Zaki).
- **S2n_cov4 built (named coverage swaps)** (adopted, see above). `ref/coverage_swaps.csv` + `apply_coverage` in merge.py
  (after tie-breaks, before tiering; `--no-coverage` reproduces S2m_il1r1 byte-for-byte). Two themes had one gene each,
  fibrosis/ECM (MMP9) and epithelial barrier (PTGER4); each gets two named in-genes: fibrosis_ecm 1->3 (FAP for SIRAL2, TGFB1 for PDE8A), epithelial_barrier 1->3 (FUT2 for NEGR1,
  ERRFI1 for PPIF); in-genes tier 4 at ranks 97-100; no theme loses a gene. Out-genes: NEGR1 on 1 list (genetic),
  the others on none. Checks/contract OK, smoke 8/9. Proxies vs S2m: mean hits 48.0 -> 49.71, mean AP .4402 -> .4499
  (ot100/200/300 +2, genetic +3, exper +3, clinical and pursued unchanged). innate_complement (C3 only) is untouched: no swap listed.
- **S2m_il1r1 is the submission candidate** (replaces S2k_final): named tie-break in merge.py + `ref/tiebreaks.csv`,
  IL1R1 (0.4236) in, CDH13 (0.4252) out at 100; all else identical; all hard checks OK; `--no-tiebreaks` reproduces
  S2k_final byte-for-byte. ot200/ot300/genetic +1 hit each. out/submission.csv still Sub 1 until 10:30 (Z17).
- Z10 (69cbf1a 1b243b5 220f369), Z11 (d701e62), Z12 + Z13 (239fe2a), S2 candidate approved + FOS rule (817fbb2),
  INSTRUCTIONS S0 for Zaki (23341bb), Z14 Sub 2 shape + 07:00 checklist in INSTRUCTIONS (247e395).
- S2: 45 anchors, 0/18 co-med in top 100, smoke 8/9, contract OK. 78 kept vs Sub 1.
  Tier order: mean proxy AP 0.342 -> 0.424, pursued AP 0.349 -> 0.544.
- Stale docs/BioHack_status_Sub2_plan.xlsx deleted (untracked; root copy is live).

## Running now / next step
- Current best build: **S2f_ko427** = fresh 427-gene knockout (47b174a) + current circuit at 0.15, ko zeros kept.
  `python3 src/merge.py --variant S2 --name S2f_ko427`. Mean proxy hits 45.57, mean AP .424, pursued AP .554
  (S2e_circuit on the old knockout: 45.14 / .418 / .545). vs S2e: in TLR4 PRKAA1 PDE8A TRAF3IP2 CDH13,
  out USP25 WNT4 CPEB4 CACNA1C ALAS1. Checks OK, contract OK. Not committed (out/variants).
- Circuit weight: on the fresh knockout **0.15 beats 0.10** (45.57/.424 vs 45.43/.422), and 0.10 brings back the
  knockout-only F13A1 + TNFSF13B. My earlier 0.10 recommendation is withdrawn. CXCL10 110, APP 169, CXCL9 279.
- Z15 item 7 done and **reverted** (measured worse): `--ko-missing untestable` gives mean AP .4210 vs .4238,
  ot300 67 -> 66 (pursued AP .558 vs .554). Swaps 3 genes. `all` = identical top 100. Default stays `zero`.
  Top 100: 29 genes untestable in their scored cell type, 24 of them anchors.
- F13A1 / TNFSF13B re-check: out of the top 100 on the fresh knockout (109, 114).
- Rationale facts collected in `docs/rationale_sub2_notes.md`, incl. the filter-change disclosure rule.
- Tier order re-test on S2f_ko427: T2 above T1 gives ot300 AP .582 -> .617, exper .305 -> .304, pursued
  .554 -> .353. Not close: T1 stays first. tier_eval.py now sweeps 3 tier orders and prints ot300/pursued/exper AP.
- scores_direction.csv: not weighted, merge.py does not read it. 4 confident calls in the top 100 (CD80, CCL2,
  FCGR2B activate; PRKAA1 block). Written up as a negative result in docs/rationale_sub2_notes.md.
- S2h_circuit_mono (Finn 14bb5f6, monocyte senders): same 100 as S2f, order only; OSMR 33->32, IL6ST 82->67,
  CD80 19->8 (circuit only). pursued AP .554 -> .544, mean .424 -> .420. Checks + contract OK.
- **S2k_final committed (7e82f28)**: 42 clinical anchors + 3 genetic controls (GPR35 IL7R RIPK2, tier 2), MS4A1 out;
  hard checks incl. smoke + contract; row in out/variants/BUILDS.csv. out/submission.csv still Sub 1 (10:30).
- (superseded) S2i_cut2: `python3 src/merge.py --variant S2 --name S2i_cut2`; 43 anchors
  (NTSR1, CNR1 removed), check updated; IL1R1 + IPMK in. Not committed to out/ yet.
- Z16 rationale: draft v3 committed as `out/rationale_sub2_draft.md` (447 words) for Zaki's data check; not yet out/rationale.md.

## Questions for Zaki
1. T3 above T2: pursued AP 0.554 vs 0.544, mean AP lower. Kept spec order.

## Anything suspicious
- F13A1 (95), TNFSF13B (96): zero genetics; knockout is decisive (they clear the cut by 0.007 / 0.003).
- IL6ST (worked-example partner) T4 at 77: genetics 0.55, clinical 0.50.
