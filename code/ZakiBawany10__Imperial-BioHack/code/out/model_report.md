# Model report — Geneformer fine-tune + in-silico knockout (packet C)

Owner: Finn. Code: `src/modal_app.py`, `src/50_finetune.py`, `src/60_insilico_ko.py` (run on Modal).
Output: `scores/scores_perturbation.csv` (contract OK, 5,000 rows = 2,500 candidates × 2 cell types).

## Model and data
- **Model:** Geneformer `gf-6L-10M-i2048` (smallest V1 model), via the `helical` package (v2.2.0).
  Fine-tuned with a classification head, first 2 of 6 layers frozen, AdamW lr 5e-5, 4 epochs,
  class-weighted cross-entropy. One NVIDIA A10G, ~55 min.
- **Cells:** fibroblasts (`Fibroblasts`) + macrophages (4 macrophage labels), capped at 300 cells per
  donor per cell type → 46,414 cells. Raw counts, tokenised on Ensembl IDs (20,044 genes in vocab).
- **Task:** Healthy (0) vs CD_inflamed (1). CD_uninflamed was never trained on (held out for the
  intermediate check).
- **Split by donor, never by cell:** ~22% of donors held out, drawn separately within each class
  so both are in the test set. No donor is in both train and test (asserted in code).

| Test set | CD_inflamed cells / donors | Healthy cells / donors |
|---|---|---|
| fibroblast | 579 / 14 | 746 / 48 |
| macrophage | 2,920 / 14 | 3,856 / 51 |

## Held-out-donor performance
| Epoch | Fibroblast AUROC (cell / donor) | Macrophage AUROC (cell / donor) | Pooled balanced acc. |
|---|---|---|---|
| 1 | 0.79 / 0.83 | 0.81 / 0.87 | 0.73 |
| 2 | 0.81 / 0.87 | 0.83 / 0.89 | 0.74 |
| 3 | 0.82 / 0.87 | 0.82 / 0.91 | 0.75 |
| **4 (used)** | **0.82 / 0.87** | **0.81 / 0.92** | **0.74** |

Donor AUROC = each held-out donor's mean predicted P(CD). The final epoch was fixed in advance,
not picked by test score. Go/no-go: **GO** (≥ 0.70). With only 14 CD test donors per cell type,
donor-level AUROC carries wide uncertainty.

**Intermediate check (passes):** mean P(CD) for Healthy / CD_uninflamed / CD_inflamed cells is
0.24 / 0.42 / 0.67 in fibroblasts and 0.39 / 0.57 / 0.79 in macrophages. Uninflamed tissue from
Crohn's patients scores between the two classes, though the model never saw it.

## In-silico knockout
- **Target cells:** 200 CD_inflamed cells per cell type from **held-out** donors (fibroblast 14
  donors, macrophage 13).
- **Healthy centroid:** mean embedding of 1,500 healthy cells per cell type from training donors.
- **Knockout:** delete the gene's token from the cell's rank-ordered input, re-embed (mean of the
  last hidden layer). `shift = cosdist(orig, centroid) − cosdist(perturbed, centroid)`, averaged
  over target cells that express the gene. Positive = deletion moves the cell towards healthy.
- **Genes:** all 2,500 candidates in `ref/candidates_for_ko.txt`. A gene must be present in ≥ 20 of
  the 200 target cells to be scored. Scored: fibroblast 1,728, macrophage 1,642. The rest get score 0.
- **Null:** 200 random genes per cell type, expressed in ≥ 20 target cells, not in the candidate
  list. `null_z = (shift − mean_null) / sd_null`. `score_perturbation` = rank-normalise
  max(null_z, 0) onto (0, 1]. Zeros stay 0.
- **Genes with null_z > 2:** fibroblast 23, macrophage 45.
- Sanity: our embedding path reproduces helical's own classifier output exactly (r = 1.000). The
  knockout shift agrees with the drop in classifier P(CD) (Spearman 0.63 in both cell types).

## Agreement with DE (`score_disease`, A's file)
| Cell type | Genes tested | Spearman ρ (score_perturbation vs score_disease) |
|---|---|---|
| fibroblast | 1,728 | 0.03 |
| macrophage | 1,642 | −0.05 |

Across all tested candidates, the knockout ranking is essentially **independent of DE** (ρ ≈ 0). So
the model is not just recapitulating DE, and it adds a separate signal. At the very top, though, the
strongest hits are mostly genes that DE also flags as up in disease (see below).

## Top 15 genes by null_z
**Fibroblast:** FOS (z 14.8), STAT1 (13.0), HLA-B (6.8), GBP1 (4.0), JUNB (3.7), TYMP (3.7),
RFLNB (3.5), RHOB (3.4), WARS (3.3), TMEM51 (3.1), IFI27 (3.1), B2M (3.0), SREBF2 (2.9), WHAMM (2.4),
TULP3 (2.4).

**Macrophage:** IFITM3 (10.6), STAT1 (7.9), FOS (7.8), F13A1 (7.2), GK (4.9), SNRPA (4.6),
GAPDH (4.5), TYMP (4.5), TM2D2 (4.1), CEACAM4 (3.6), TRIT1 (3.5), CAPN2 (3.3), FCGR3A (3.3),
B2M (3.2), GTPBP4 (3.2).

**Sanity read:**
- **Plausible:** STAT1 is top-2 in both cell types. It's the hub of the interferon/JAK-STAT pathway,
  consistent with JAK inhibitors working in Crohn's. Other interferon-response genes rank near it
  (GBP1, IFITM3, IFI27, WARS, TYMP). FCGR3A and F13A1 mark inflammatory and wound-healing
  macrophage states.
- **Caution:**
  - FOS and JUNB are classic tissue-dissociation stress genes, so they may be technical, not biological.
  - HLA-B is on the hard blacklist (`HLA-`).
  - GAPDH and B2M are housekeeping or ubiquitous genes.
  - The interferon genes fall in the soft-downweight list (MSigDB IFN hallmarks).
  The merge's blacklist and soft downweight already handle the HLA and interferon cases.

## What broke / caveats
- helical's duplicate-gene-ID collapse step crashes on this atlas (it loses `var['ensembl_id']`).
  Fixed by switching it off: the atlas IDs are already unique.
- Geneformer reads at most 2,048 genes per cell, and the median cell uses 2,022. A gene ranked
  below that in a cell can't be knocked out there, so low-expressed genes are under-tested.
- Single-gene deletions move cells very little (shift ~10⁻³ in cosine distance). The z-score
  against the null is what makes genes comparable, so treat this as a weak channel (weight 0.20).
- The fibroblast null mean is slightly negative (−0.002): deleting a random expressed gene moves
  fibroblasts very slightly away from healthy on average. The z-score corrects for this.
- Published benchmarks show foundation models often fail to beat simple linear baselines on
  perturbation prediction (Ahlmann-Eltze et al., *Nat Methods* 2025). We fine-tuned and kept the
  weight at 0.20 for that reason.

## Compute
Modal, one A10G for fine-tuning (~55 min), 2× A10G for knockout (~5 min each), plus CPU for data
prep. Total spend **$2.34, all covered by credits**. Billed $0.00.

## Agreement with differential expression (C4 requirement)
Spearman rho between `score_perturbation` and `score_disease`, matched on gene x cell type:

| Cell type | all 2,500 genes (zeros included) | only genes with score > 0 | top-100 overlap with top-100 by score_disease |
|---|---|---|---|
| fibroblast | 0.157 | 0.078 (n = 747) | 13 |
| macrophage | 0.167 | -0.018 (n = 817) | 14 |

Far below 0.8, so the model ranking is not just a recapitulation of DE. The all-gene rho is mostly "tested vs
untested" (about 70% of genes score 0). Among scored genes there is essentially no rank agreement. Of the top 20
by perturbation score, 8 (fibroblast) and 5 (macrophage) are in the interferon/inflammatory hallmark soft-downweight
set. Shifts rest on a median of about 50 cells per gene. Suggested Sub 2 weight: 0.20 as planned, or 0.10 if Sub 1's
score says hit recovery is genetics/clinical-driven.

## Sub 2: knockout + in-silico overexpression (S3, 23:24 run)
Code: `perturb()` in `src/60_insilico_ko.py`; labels `src/61_direction.py` → `scores/scores_direction.csv`;
numbers `out/direction_summary.json`.
- **Genes:** 427 = Sub 1 top 100 ∪ drug-weighted top 400 ∪ 9 smoke-test ∪ 31 Sub 2 entrants / autophagy
  genes (`ref/candidates_sub2.csv`, source per gene). Both cell types. Same 200 target cells, healthy
  centroid and checkpoint as the knockout; 196/200 null genes reused, each null perturbed the same way.
- **Overexpression** = move the gene's token to the front of the rank order (Geneformer convention).
  `oe`: in cells that express it (≥ 20 of 200, comparable with knockout). `oe_all`: in all 200 cells
  (token inserted when absent), used only for genes too rare to knock out.
- **Knockout reproduces the earlier run exactly** (r = 1.000 on 206 / 200 shared genes).
- **Untestable by knockout (< 20 of 200 cells):** fibroblast 183/427, macrophage 188/427; for the Sub 1
  top 100, 60 (fibro) / 46 (macro). None is outside Geneformer's vocabulary, so every gene gets an
  `oe_all` test. TNF: 1 / 12 cells → overexpression only (unclear).
- **Label:** direction_z = (z_ko − z_oe), or −z_oe_all for rare genes, standardised on the null genes;
  ≥ 2 block, ≤ −2 activate. Fibroblast 13 block / 8 activate; macrophage 34 / 11; 406 / 382 unclear.
- **Honest result: knockout and overexpression are not mirror images.** Spearman(z_ko, z_oe) = 0.18
  (fibro) / 0.03 (macro); a clean dose-response would be negative. Opposite signs in only 43% / 50% of
  tested genes, i.e. chance. `concordant` = 1 marks the genes where they do mirror (fibro 6 block /
  8 activate, macro 13 / 10). Labels are weak model evidence, not a filter.
- Readable hits: OSM block in macrophages (z 5.6, oe_all); IDO1, MMP12, FCGR3A, TNFSF13B, F13A1 block
  (concordant); NFKBIA activate in both cell types (NF-κB inhibitor, so sensible). Suspect: FOS tops block
  (immediate-early / dissociation gene); CXCL10 and CCL2 flip between cell types; DDB1 (co-med artefact)
  comes out activate.
- **Extended knockout:** `scores/scores_perturbation.csv` now 5,204 rows = the 2,500 run + 102 Sub 2
  genes per cell type never tested before (z vs the old null; `run` column says which). Score
  re-rank-normalised per cell type over the combined table.

## Does the knockout separate known IBD targets? (Sub 2 check)
Code: `python src/62_ko_known_targets.py [perturbation file]` (read-only). Known targets = the 43-gene
PURSUED list in `src/drugability_eval.py` (approved / trialled IBD drug targets). Per cell type: rows with
null `null_z` dropped (gene in < 20 of 200 target cells), AUROC of `null_z` for known targets vs all other
tested genes, two-sided permutation p (2,000 label shuffles, seed 0).

| knockout file | cell type | genes tested | **known targets n** | AUROC | permutation p |
|---|---|---|---|---|---|
| 2,500-gene run (commit 9328c33) | fibroblast | 1,728 | **8** | 0.64 | 0.18 |
| 2,500-gene run (commit 9328c33) | macrophage | 1,642 | **14** | 0.50 | 0.95 |
| current `scores_perturbation.csv` (2,500 + Sub 2 genes) | fibroblast | 1,770 | **12** | 0.61 | 0.20 |
| current `scores_perturbation.csv` (2,500 + Sub 2 genes) | macrophage | 1,683 | **18** | 0.53 | 0.72 |

**Conclusion: underpowered, so we could not show that the knockout ranking separates known targets.** With
only 8-18 known targets testable per cell type, an AUROC of 0.6 cannot be told apart from chance; this is not
evidence that the model fails. Most known targets cannot be tested at all (fewer than 20 of 200 cells express
them: TNF, IL23A, IL12B, S1PR1...), which is why n is small. This is why the knockout is weighted 0.10 and
reported as a supporting signal, not used to pick genes.

Name check: PURSUED lists IL36R under its old symbol IL1RL2, and the knockout file uses IL36R, so a symbol
match would silently drop it. It makes no difference here: IL36R is untestable in both cell types (7 and 1 of
200 cells, `null_z` empty), so it is excluded before the test either way. IL1RL2 is the only PURSUED symbol
that is not a current HGNC name. The n values above are unaffected.
