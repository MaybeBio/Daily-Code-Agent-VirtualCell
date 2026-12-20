# Finn (Packet C: models + circuit): status

Updated: 11:20 Sun

## Video (11:20)
- `video/BioHack_video_deck.pptx`: 13-slide deck for the 3-minute video, each slide tagged with the marking
  criterion it answers. No code or results changed.
- `video/BioHack_video_script.md`: voiceover script, ~430 words / ~2:55, timed per slide. Zaki reads 1–3, 7–9,
  12–13; Finn reads 4–6, 10–11 (suggested).
- Questions for Zaki: (1) Is Sub 2's leaderboard score back? If so, add one line to slide 12 and the script.
  (2) OK with the new `video/` folder (outside everyone's areas)?

(Earlier status below, from 01:50.)

## >>> ZAKI: `scores/scores_circuit.csv` REBUILT (01:00, check_contract OK). Re-merge now. <<<
Monocytes added as senders (option a). 135 rows = 115 genes (macrophage 73, fibroblast 62). Columns and cell types
unchanged. `direction` gains `monocyte->fibroblast` / `monocyte->macrophage` (contract updated, logged in AGENTS.md 7).
The 23:42 version described below is superseded.

### For the write-up (circuit channel change, 00:55)
- **What changed:** monocytes added as a *sender* cell type (monocyte -> fibroblast, monocyte -> macrophage). They are
  **senders only**: no monocyte gene is scored as a target, and monocytes are not merged into the macrophage group
  (so monocyte markers cannot pass as macrophage genes).
- **Why:** checking the worked example showed OSM is made by monocytes in this atlas: 16.4% of inflamed monocytes vs
  3.3% of inflamed macrophages, below the 10% expression filter. So the macrophage-only channel could not see it.
- **Three options tested** (`src/72_circuit_experiments.py`, `out/circuit_experiments/summary.csv`):
  (a) add monocytes as senders; (b) apply the 10% filter to inflamed cells only instead of all cells; (c) no change.
- **Null / control:** the same filter just loosened (to 8%) until it admits as many pairs as (b). A fix had to add
  *inflammatory* signal, not just more pairs. Signal = share of added pairs whose ligand is in an MSigDB Hallmark
  inflammation set (Inflammatory Response, TNF-a via NF-kB, IL-6/JAK/STAT3, IFN-g Response), chosen before running.
- **Result:** (a) **+26 qualifying pairs (82 -> 108), 24 of them not OSM; 77% of what it adds is inflammatory, vs 33%
  for the existing pairs and 20% for the loosening control.** (b) +26 pairs, none OSM, 31% inflammatory, and 16 of its
  26 identical to the loosening control, so (b) was rejected as no better than an arbitrary threshold change.
- **It also rescued the pair we expected:** monocyte OSM -> OSMR+IL6ST is now the **#1 pair of 108** (raw 24.9, about 3x
  the next, ICAM1 -> ITGAX/ITGB2 at 8.1). In `scores_circuit.csv` **OSMR ranks #1, IL6ST #2, LIFR #3 of 135 rows**
  (partner OSM). OSM itself has no row, because monocyte genes are not targets.
- Other monocyte pairs worth naming: RNASET2 -> TLR8 (TLR8 #16), CD274 (PD-L1) -> CD80 (CD80 #28), CD44 -> TYROBP.
- Unchanged known axes: ITGAL #10, CCL2 #11 / CCR2 #12, VCAM1 #23, ITGA4 #26, TNFRSF1A #54.

## Genetics swap proposal: domain check (01:50; opinion only, merge.py untouched)
Proposal: add 5 druggable strong-genetics genes (IL23R, IL10, GPR35, SMAD3, NFKBIA) in place of tier-4 genes, with
the reasoning that "our atlas covers 2 of 12 cell types and cannot see T-cell targets". Checked against
`scores_expression.csv` and a local S2 rebuild:
- **The reasoning is true for only 3 of the 11 genes.** IL23R (1% of fibroblasts and macrophages), IL10 (0-4%) and
  FUT2 (4%) really are not expressed in our two cell types. The others are, and they rank low for other reasons:
  NFKBIA 45% of fibroblasts, SMAD3 34%, JAZF1 51%, LACC1 41%, FOSL2 26%, BACH2 22%, GPR35 14% of macrophages.
  So "we can't observe them" would be **false** for SMAD3, NFKBIA and GPR35; the atlas sees them and finds little change.
- **NFKBIA and SMAD3 are weak drug targets.** NFKBIA is IkB-alpha, the NF-kB *inhibitor*: you would want more of it,
  and no drug does that (our model also labels it activate, concordant). SMAD3 is a transcription factor with only
  tool compounds. These two fail the "is this a target?" question the proposal itself raises.
- **Better-supported druggable alternatives already near the cut:**
  - **RIPK2 (#156):** a kinase with inhibitors in development, sits downstream of NOD2, would take autophagy/sensing
    from 3 to 4, and is expressed in 13-23% of cells with a rise.
  - **IL7R (#117):** anti-IL-7R antibody in a UC phase 2 (clinical phase 2 already in our data), and one of the
    strongest atlas rises in the set (log2FC +2.3 in fibroblasts, +2.9 in macrophages).
  - GPR35 is a fair pick on drug grounds (a druggable GPCR, with GPR35+ colonic macrophages described), but it is
    pure genetics: the atlas sees it with no change.
- **Suggested set: IL23R, IL10 (agonist direction: recombinant IL-10 failed in CD, so say so), RIPK2, IL7R, GPR35.**
  Only IL23R and IL10 are honestly "invisible to the atlas"; word the rationale rule as "strongest genetics AND a
  drug programme", not "not observable".
- **Which slots to free (my recommendation): the artefact anchors, not the tier-4 atlas picks.**
  - Free: PTGS1 / PTGS2 (blocking them is harmful), GUCY2C, NTSR1, CNR1, ELANE (see the domain check below).
  - This keeps the atlas-driven novel genes, which answers the "too much Open Targets" criticism.
  - It also removes genes a judge could call wrong.
  - Risk: like the 18 co-medications, these have phase >= 3 records, so if the hidden list is a mechanical Open
    Targets clinical query they were hits. The team has already accepted that risk for the 18.
  - If the team would rather not touch anchors, the proposal's version (bottom of tier 4) is the fallback.
- **Not measured:** as the proposal says, scoring this against ot300 is circular, so I have not quoted a hit delta.

## Theme coverage check (01:30): reproducible now
- **Theme lists:** `ref/ibd_themes.csv`, 8 themes, 137 genes, a basis given for every gene. They cover the seven
  themes from the plan workbook (epithelial barrier, autophagy/NOD2, IL-23/Th17, TNF/NF-kB, JAK-STAT, trafficking,
  fibrosis/ECM) plus innate/complement. The lists were written from IBD biology (GWAS loci, drug targets, core
  pathway members) **before** counting. The 10/8/9-gene lists behind Zaki's tally are not in the repo, so I could
  not reuse them.
- **Script:** `python src/73_theme_coverage.py out/submission.csv <sub2 file>`.
- **Sub 2 list used:** rebuilt locally with `merge.py --variant S2` under scratch names (not committed). With the
  monocyte circuit it has **the same 100 genes as S2f_ko427** (0 in, 0 out), so the claim and the final build agree.

| theme (genes in list) | Sub 1 | Sub 2 | claimed | verdict |
|---|---|---|---|---|
| autophagy / bacterial sensing (19) | 1 (TLR9) | 3 (+NOD2, TLR4) | 1 -> 3 | **confirmed** |
| IL-23 / Th17 (16) | 4 | 5 (+TRAF3IP2) | 4 -> 5 | **confirmed** |
| trafficking (16) | 8 | 12 (+CCL2, CCR2, ITGAL, VCAM1) | 6 -> 8 | direction right, **numbers depend on list** |
| innate / complement (11) | 0 | 1 (+C3) | 2 -> 3 | direction right, **numbers depend on list** |
| JAK-STAT (20) | 8 | 8 | – | unchanged |
| TNF / NF-kB (18) | 3 | 3 | – | unchanged |
| fibrosis / ECM (20) | 1 (MMP9) | 1 | – | unchanged, **weakest** |
| epithelial barrier (17) | 1 (PTGER4) | 1 | – | unchanged, weak |

- **"Nothing worse": confirmed.** No theme loses a gene.
- **Recommendation for the rationale:** quote the numbers from `ref/ibd_themes.csv`, not the old tally.
  It also settles the INSTRUCTIONS "0 of 10 autophagy" vs tally "1" question: it is 1 (TLR9), as long as
  pattern-recognition receptors count.
- **Likely missing marks:** fibrosis / ECM has 1 of 20, in a submission that focuses on fibroblasts. IL11 (a
  smoke-test gene) scores 0 because it is in under 10% of cells; TGFB1 ranks about 477.

## Domain check of the final top 100 (01:30; flags only, nothing changed)
Read from the local rebuild (same 100 as S2f_ko427). Most of the list is coherent: approved IBD mechanisms
(ITGA4/ITGB7/MADCAM1, JAK1/2/3, TYK2, IL12B/IL23A, TNF, S1PR1/4/5), CD GWAS genes (NOD2, PTPN22, PTPN2, ERAP1/2, GPR65, TNFSF15) and the circuit genes. Flags, most important first:
1. **PTGS1 (#24), PTGS2 (#22): wrong direction.** These are COX-1/COX-2. Their "IBD phase 4" record comes from
   mesalamine (5-ASA). But **COX inhibitors (NSAIDs) cause IBD flares**, so blocking them is harmful. This is the
   same kind of artefact as the 18 co-medications: a drug's indication attached to a weakly related target.
   **ALOX5 (#26)** comes from the same 5-ASA record (zileuton-type 5-LOX inhibition failed in UC); weaker case.
   PPARG (#28) is the best-supported 5-ASA mechanism, but it needs *activation* (agonist).
2. **GUCY2C (#61), NTSR1 (#63), CNR1 (#60): look like the same artefact class.** All three are anchors with 0
   genetics, 0 atlas signal (in 6%, 0.4% and 0.5% of cells) and no anti-inflammatory mechanism.
   - GUCY2C is the linaclotide target (constipation / IBS). NTSR1 is neurotensin. CNR1 comes from cannabis trials.
   - None of the three is in `ref/direction_flags.csv`, so the 45-anchor rule kept them.
   - If they are cut, the next genes in line are SNX20 (#112), TET2 (#115) and IL7R (#117); all three have strong
     genetics and appeared on Sub 1-era proxy lists.
3. **ELANE (#23) in fibroblasts is implausible.** ELANE is a neutrophil granule protein, and it sits at
   pct_expressing = 0.100026, only just over the 10% filter. This looks like ambient RNA contamination, not
   fibroblast biology. Its phase-4 IBD record is also unclear.
4. **Five slots go to purine / folate metabolism:** DHFR (#29), IMPDH1 (#15), IMPDH2 (#27), PPAT (#54), GART (#93).
   They come from methotrexate / thiopurine / mycophenolate records. These are real CD drugs, but thiopurines
   act mainly through RAC1 in T cells. One drug class takes five slots, and they are housekeeping enzymes.
5. **Two symbols differ between HGNC and the atlas:** SIRAL2 (#97) is FAM118A in the atlas; IL36R (#57) is
   IL1RL2. If the hidden list uses the older names, these are silent misses. IL36R was also in Sub 1, so
   whatever matched then will match now. SIRAL2 is new: a renamed gene the organisers may list as FAM118A.
6. **Agonist targets ranked as if blocking helps** (worth one line in the rationale): IL2RA (low-dose IL-2),
   TLR9 (cobitolimod is an agonist), PPARG, VDR (vitamin D), CNR1, CSF2RA/CSF2RB (sargramostim, i.e. GM-CSF given,
   failed in CD).
7. **Questionable direction label:** PRKAA1 (AMPK, #83) is labelled block by the model, but AMPK *activation*
   (e.g. metformin) is the anti-inflammatory direction. This supports reporting the direction labels as weak.
8. **Notable absentees** (genetics near 1.0, but not expressed in fibroblasts / macrophages): IL23R (~#348),
   IL10 (~#326), ATG16L1 (~#222), CARD9 (~#225), IRGM (~#949). Expected for an atlas restricted to fibroblasts and
   macrophages, but IL23R is the second-best-known CD gene and a likely hit on a genetics-built hidden list.
- Things that look odd but are fine: APOE (#87, CD genetics 0.59, lipid / macrophage biology, expressed in 50% of
  fibroblasts); FADS1 (an IBD GWAS locus); ERAP1/2 (shared AS / CD loci).

## Landed (pushed, check_contract OK)
- **S1 `scores/scores_circuit.csv` (23:42; SUPERSEDED at 01:00, see top).** 126 rows = 106 genes (macrophage 67, fibroblast 59 rows).
  Script `src/70_circuit.py` (2 s, offline). Pair table for the rationale: `out/circuit_pairs.csv`.
  - DB: **CellPhoneDB v5** (downloaded, not hand-written) in `ref/lr_db/cellphonedb_v5/`. 2,508 ligand-receptor
    pairs, all mapped to Ensembl; x2 directions = 4,998 pair-directions; **82 qualify** (fibro->macro 56, macro->fibro 26).
  - Score = (ligand rise in inflamed senders) x (receptor level on inflamed receivers) x (1 + receptor rise).
    Complexes = min over subunits. 10% expression filter on both sides. Score is a rank in (0, 1]; absent = 0.
  - Top pairs: ICAM1->ITGAX/ITGB2, CXCL9/CXCL10->DPP4, ICAM1->ITGAL, **CCL2->CCR2**, C3->C3AR1, APP->CD74,
    THBS1->CD36, TNFSF10->TNFRSF10B, **VCAM1->ITGA4/ITGB1**. TNF->TNFRSF1A rank 31, TGFB1->TGFBR rank 66.
  - Note: the Sub 2 entrants CCL2, CCR2, VCAM1, ITGAL and C3 all get a circuit score without being picked for it.
  - **Sanity check: OSM->OSMR does NOT surface.** Not tuned. Reason: OSM is in 2% of macrophages and
    `pct_expressing_group.csv` is pooled across conditions, so the 10% filter removes it (dL is +1.06, so it does rise).
    Same for IL1B->IL1R1+IL1RAP (limited by IL1RAP, 5% of fibroblasts; IL1R1 itself is in 59-67%), IL6 (1%), IL11 (0%).

- **S3 `scores/scores_direction.csv` (23:58), OK.** 854 rows = 427 genes x 2 cell types. Script `src/61_direction.py`,
  all numbers in `out/direction_summary.json`, write-up in `out/model_report.md` (Sub 2 section).
  - Gene set `ref/candidates_sub2.csv`: Sub 1 top 100 + drug-weighted top 400 + smoke 9 + 31 named (NOD2, PTPN22,
    autophagy...). Same cells / centroid / checkpoint; 196 of 200 null genes reused. KO reproduces old run r = 1.000.
  - **Untestable by KO (< 20 of 200 cells): fibro 183/427, macro 188/427. Sub 1 top 100: 60 fibro / 46 macro.**
    0 genes outside the vocab, so all get an overexpression-in-all-cells test instead. TNF: 1 / 12 cells, unclear.
  - Labels (|direction_z| >= 2): fibro 13 block / 8 activate / 406 unclear; macro 34 / 11 / 382. Sub 1 top 100:
    0 labelled in fibro, 3 block + 3 activate in macro.
  - **Null-ish result:** KO and OE are NOT mirror images: Spearman(z_ko, z_oe) 0.18 / 0.03; opposite signs in 43% / 50%
    of tested genes = chance. `concordant` column flags the ones that do mirror (fibro 6/8, macro 13/10 block/activate).
    Recommend: use as labels in the rationale, not as a filter or multiplier.
  - Readable: OSM block in macrophages (z 5.6); IDO1, MMP12, FCGR3A, TNFSF13B, F13A1 block (concordant); NFKBIA
    activate in both. Suspect: FOS top block; CXCL10 / CCL2 flip between cell types; DDB1 activate.
- **S3 extended knockout `scores/scores_perturbation.csv` (23:58), OK.** 5,204 rows: old 2,500 + 102 never-tested
  Sub 2 genes per cell type (`run` = ko_2500 / sub2). Scores re-rank-normalised per cell type -> old genes' scores
  shift slightly; re-run merge on it.

## OSM -> OSMR diagnosis (00:10, Zaki's question; nothing rebuilt)
- **OSM is in CellPhoneDB v5, and the mapping is fine.** Two pairs: `OSM -> OSMR+IL6ST` and `OSM -> LIFR+IL6ST`
  (interaction_input.csv lines 1806-1807). All subunits mapped to Ensembl and found in the atlas.
- **It scores 0 for one reason only: macrophage OSM is below the 10% filter.** macrophage -> fibroblast row
  (`out/circuit_pairs.csv`):

  | | % cells expressing | healthy logCPM | inflamed logCPM | rise | passes 10%? |
  |---|---|---|---|---|---|
  | OSM in macrophages (ligand) | **1.6%** | 0.11 | 1.17 | **+1.06** | **no** |
  | OSMR+IL6ST in fibroblasts (receptor, min of subunits) | 37.5% | 4.26 | 4.91 | +0.66 | yes |

  The receptor side passes easily and also rises. The rise in OSM is among the larger ligand rises (about 10x
  on the logCPM scale), but OSM is in so few macrophages that the filter cuts it. If OSM passed the filter,
  raw score = 1.06 x 4.91 x 1.66 = 8.6, **above the current #1 pair (ICAM1, 8.1)**.
- **Why OSMR and IL6ST get no score at all:** a gene is scored only through a qualifying pair, and none of the
  20 IL6ST-containing pair-directions qualify. Every IL-6-family ligand is rare in macrophages: IL6 0.9%, OSM 1.6%,
  LIF 0.2%, IL11 0.04%, IL27/EBI3 6.4%.
- **Two things make the 2% look worse than it is (both Zaki's call):**
  1. `pct_expressing_group.csv` pools all three conditions, and Healthy dominates the sample count, so an
     inflammation-induced ligand gets diluted. % of *inflamed* macrophages only would be higher (number unknown:
     it needs a per-condition table, from one Modal run on the atlas).
  2. **Monocytes express OSM in 15.8% of cells**, which passes the filter on its own. The circuit only uses
     macrophage and fibroblast as senders. Inflammatory monocytes are the OSM source described in IBD
     (West et al. 2017), so a monocyte -> fibroblast direction would recover OSM -> OSMR **without changing the
     10% rule**. It is a one-line change to `GROUPS` / sender list in `src/70_circuit.py`.
- Not done: either change would let our worked example through, so the decision belongs with whoever owns the rationale.
- Correction to point 1 above: Healthy is 38% of macrophage cells (17,713 H / 9,747 U / 18,890 I), so it does not
  dominate macrophages. It does in fibroblasts (3,698 H / 2,060 U / 1,980 I; inflamed only 26%).

## Circuit filter experiments (00:40; scores_circuit.csv NOT rebuilt)
Test (Finn): run (a) and (b), count the pairs each adds besides OSM -> OSMR. Adds broadly = real bias, take it;
only rescues OSM = reject, go with (c). Code `src/72_circuit_experiments.py`; results `out/circuit_experiments/`
(`summary.csv`, `added_pairs.csv`). The default `src/70_circuit.py` run reproduces the committed scores file
byte for byte; experiments write only to `out/circuit_experiments/`.
- (b) inputs: `ref/pct_expressing_group_condition.csv` (new, `src/71_pct_by_condition.py` on Modal, atlas on the
  volume, same definition as Zaki's pct). Re-weighting it by cell counts reproduces the pooled table to 1e-4.
- **Control** (added so (b) has something to beat): the same pooled filter, just loosened until it admits as many
  pairs as (b). That happens at 8%.
- **"Signal" measure, chosen before running:** share of pairs whose ligand is in an MSigDB Hallmark inflammation set
  (Inflammatory Response, TNF-a via NF-kB, IL-6/JAK/STAT3, IFN-g Response; 544 genes, from `ref/cache`).

| config | qualifying pairs | added | added excl. OSM | added with raw > 1 | OSM pairs | new genes | inflammation share (all / added) |
|---|---|---|---|---|---|---|---|
| baseline (current) | 82 | – | – | – | 0 | – | 33% / – |
| **(b)** 10% of *inflamed* cells | 108 | 26 | **26** | 17 | **0** | 30 | 32% / **31%** |
| **(a)** + monocyte sender | 108 | 26 | **24** | 6 | **2** | 15 | 44% / **77%** |
| control: pooled filter at 8% | 112 | 30 | 30 | 16 | 0 | 35 | 30% / 20% |

No config loses any baseline pair.

**(b) does not rescue OSM, and the prior does not hold for the IL-6 family.** Even in *inflamed* macrophages OSM is in
3.3% of cells, IL6 1.7%, LIF 0.2%, IL11 0.1%, so pooling is not why they fail. These ligands are rare in macrophages.
(b) does add 26 other pairs, all with rising ligands (median rise 0.58 vs 0.39 for the control). But:
- **16 of its 26 are the same pairs the plain 8% control adds** (HBEGF->EGFR, VEGFA->NRP1, PLAU->PLAUR,
  CCL8->CCR5, IGF1->IGF1R, plus 3 glutamate-receptor pairs).
- **Its added pairs are no more inflammatory than baseline (31% vs 33%).**
- (b)-only pairs: TGFA->EGFR, LGALS9->HAVCR2 (TIM-3), LGALS9->P4HB, ANXA1->FPR2, APP->FPR2, PVR->CD226,
  RARRES2->CCRL2, CD320->JAML, SEMA4D->PTPRC, APP->TNFRSF21.
- Reading: it adds pairs broadly, but about what any looser threshold would. It is a defensible principle (the
  channel scores inflamed signalling, so filter on inflamed cells), not evidence of a bias specific to inflammation.

**(a) recovers OSM strongly and its other additions are inflammation-enriched.** OSM is in 16.4% of inflamed monocytes.
monocyte->fibroblast OSM->OSMR+IL6ST raw = **24.9, 3x the current #1 pair** (ICAM1, 8.1); OSM->LIFR 15.4. Besides OSM:
RNASET2->TLR8, CD274(PD-L1)->CD80, CD44->TYROBP, CD48->CD244, FTH1/FTL->SCARA5 (raw > 1), and 18 weak ones (TGFB1,
TNFSF10, SEMA4D, raw < 0.7). 77% of the added ligands are in the Hallmark inflammation sets, vs 33% at baseline.
- Caveat 1: this widens the scope. A new sender adds pairs by construction, so 24 is not comparable with (b)'s 26.
- Caveat 2 (integration): OSMR/IL6ST/LIFR score under `fibroblast` (fine). OSM itself and the other monocyte
  ligands would have `cell_type = monocyte`, which the contract does not allow and which merge would drop. That needs
  either a contract/merge change or dropping the monocyte-side rows (keeping only the receptor genes).

**My reading against the test:** neither one "only rescues OSM".
- **(b)** passes on count but fails on signal: it adds what loosening adds, and it does not touch OSM.
- **(a)** passes on both count and signal, but it is a change of scope, not a bias fix.

Either way the rationale should say that the macrophage -> fibroblast OSM axis is not supported in this atlas: OSM
comes from monocytes (16% of inflamed monocytes vs 3% of inflamed macrophages).

## Questions for Zaki / Finn
1. ~~Circuit: (a), (b) or (c)?~~ Decided 00:55: (a), monocytes as senders only. Rebuilt 01:00, see top.

## Done since last update
- S5 already done by Zaki (08d5ffd). S4 skipped as ordered.
- New contracts `scores_circuit` / `scores_direction` in `check_contract.py` (logged in AGENTS.md section 7).
