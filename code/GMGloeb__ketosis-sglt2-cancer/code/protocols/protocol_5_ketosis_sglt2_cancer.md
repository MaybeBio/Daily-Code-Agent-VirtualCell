# Protocol 5: Pharmacological Ketosis Induction, SGLT2 Inhibition, and Warburg-to-Ketogenic Reprogramming Across Human Cancer Cell Lines

## Objective
Quantify whether SGLT2 inhibitors (canagliflozin, dapagliflozin, empagliflozin, ertugliflozin, sotagliflozin), endogenous ketone bodies (beta-hydroxybutyrate, acetoacetate, butyrate), AMPK/PPARalpha ketogenesis activators, and direct glycolysis/PDK/MPC blockers induce convergent ketogenic and anti-Warburg transcriptomic reprogramming across human cancer lineages (`A549` NSCLC, `K562` leukemia, `PC3` and `C4-2` prostate cancer) relative to healthy non-malignant human fibroblasts, benchmarked against empirical cancer RNA-seq cohorts and 3D human SGLT2 receptor docking.

## Workflow Steps
1. **Empirical Benchmark Ingestion (`scripts/study5_prepare_cohorts.py`):**
   - `GSE239495` (`PMID 37584455`): `A549` NSCLC treated with `10 uM` canagliflozin vs. DMSO (`Cana - Ctrl` sign verified directly against sample columns).
   - `GSE239688` (`PMID 37684337`): `22RV1` and `PC3` prostate cancer treated with `10 uM` canagliflozin vs. control (`PC3` linear featureCounts also exported as baseline context).
   - `GSE269208` (`PMID 40651983`): `C4-2` prostate cancer treated with beta-hydroxybutyrate (BHB) vs. control (`BHB` and `Control` raw counts).
   - `GSE270919`: `Jurkat` human leukemia `shBDH1` vs. `shcontrol` ketolysis perturbation signature.
2. **Curated 24-Compound Library (`scripts/study5_build_library.py`):**
   - PubChem-verified canonical SMILES + RDKit physicochemical/PAINS audit across 6 classes: SGLT2 inhibitors (`5`), endogenous ketones/ketomimetics (`4`), AMPK/FAO ketogenesis activators (`4`), anti-Warburg glycolysis/PDK/MCT/MPC modulators (`5`), fasting-mimetic/lipogenesis/EZH2 modulators (`4`), and hyperglycemic/pro-Warburg negative controls (`2`: `D-Glucose`, `DMOG`).
3. **Local `CellGemma` Inference (`scripts/run_study5_ketosis_cancer.py`, 76 runs):**
   - Stage 5.1: 24 compounds on built-in `A549` (`tahoe` cell 0), 12 single-cell replicates (`4` cells x `3` comparators or `4` agents x `4` cells), and 12 genetic metabolic knockdowns on `A549_mean` (`rpe1`: `SLC5A2`, `SLC5A1`, `SLC2A1`, `HK2`, `LDHA`, `PDK1`, `HIF1A`, `MTOR`, `FASN`, `PRKAA1`, `HMGCS2`, `BDH1`).
   - Stage 5.2: Cross-lineage comparison (`Canagliflozin`, `Empagliflozin`, `Dapagliflozin`, `BHB`, `Dichloroacetate`, `Phenformin`) across `K562` (`k562`), `PC3` (`GSE239688`), `C4-2` (`GSE269208`), and healthy WT fibroblasts (`GSE163812`) plus 4 ketogenic drug combinations on `A549`.
4. **3D Structural Validation on Human SGLT2 (`PDB 8HDH`):**
   - Protonate `8HDH` (`3.1 A`, human SGLT2-MAP17 with Canagliflozin) at pH 7.4 and dock SGLT2 inhibitors + glucose analogs (`AutoDock Vina v1.2.7` + `MMFF94s` strain) to compare on-target SGLT2 binding affinity with `CellGemma` anti-Warburg/ketogenic reprogramming.
5. **Post-Analysis, Figures, Standalone LaTeX Manuscript, and Compact Archive:**
   - Score 5-module ketosis/anti-Warburg index ($S_{\mathrm{keto}}$), mean-centered CMap concordance against empirical GEO signatures, cancer-vs-normal therapeutic selectivity, and generate figures + compiled PDF + standalone `< 25 MB` zip archive.
