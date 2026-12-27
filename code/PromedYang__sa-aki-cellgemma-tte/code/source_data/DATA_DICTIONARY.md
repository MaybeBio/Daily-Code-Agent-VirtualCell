# Source Data Dictionary (`source_data/`)

All files in `source_data/` are strictly aggregated, non-patient-level summary tables or public GEO/PubChem perturbation outputs licensed under **CC-BY-4.0**. Zero patient-level clinical identifiers or individual ICU trajectories are present.

## 1. Aggregated Manuscript & Supplementary Summary Tables (`source_data/tables/`)

| Filename | Related Manuscript Item | Contents & Key Variables (with Units) |
|:---|:---|:---|
| `Table1_Baseline_Characteristics_3Continents.csv` | `Table 1`, `Fig. 4a-b` | Arm-level sample sizes (`n`), effective sample sizes (`ESS`), missingness (`%`), unweighted and overlap-weighted covariate means/proportions, weighted variance ratios (`VR_OW`), and standardized mean differences (`unweighted_smd`, `ow_smd`) across 126 trial-by-continent-by-covariate rows. |
| `Table2_ThreeContinent_TTE_MetaAnalysis.csv` | `Table 2 (Part A)`, `Fig. 4c` | Primary Time-Zero First-Drug ITT pooled meta-analyses across North America, Europe, and Asia: event counts, DerSimonian-Laird random-effects odds ratio (`pooled_OR`, `ci95_low`, `ci95_high`, `p_value`), REML+HKSJ small-sample `t` CI, 208-hospital cluster-robust `P`, `I2_pct` (`%`), and VanderWeele E-values (`rare` vs `sqrt(OR)`). |
| `Table2B_CohortSpecific_TTE_Effects.csv` | `Fig. 4c`, `Table S5` | Database-specific (`eICU-CRD`, `AmsterdamUMCdb`, `INSPIRE`) overlap-weighted, stabilized IPTW, and crude log-odds / OR estimates, standard errors, and effective sample sizes. |
| `Table2C_Landmark24h_Sensitivity_MetaAnalysis.csv` | `Table 2 (Part B)`, `Fig. 4c` | Strict 24-hour landmark immortal-time-free random-effects meta-analyses across refit landmark cohorts (`k = 3` or `k = 2` where zero-event strata are excluded). |
| `Table2D_Landmark24h_CohortSpecific_and_Balance.csv` | `Fig. 4b-c`, `Table S5B` | Cohort-specific 24-hour landmark effect estimates and refit overlap-weighting balance metrics (`max_ow_smd = 0.000000`). |
| `TableS1_CellGemma_104Drug_DualAxis_Leaderboard.csv` | `Fig. 2a-d`, `Table S1` | Full `104`-drug zero-shot `CellGemma-e4b` ranking: PubChem CID, parent canonical SMILES, WHO ATC class, immune/PT/EC reversal scores (`z`-standardized), dual-axis `DRI_drug`, sensitivity without `EC`, and `Regime I-IV` assignment. |
| `TableS2_CisMR_17HarmonizedTargets_FinnGenR12.csv` | `Fig. 3d`, `Table S2` | Primary 17-gene drug-target *cis*-MR (`GTEx v10` lead eQTL `F >= 16.9` -> `FinnGen R12`, `n = 500,348`): Wald ratio OR per 1-SD genetically proxied target inhibition, Benjamini-Hochberg FDR, and `coloc.abf` `PP.H4`. |
| `TableS2B_CisMR_MultiTissue_Sensitivity.csv` | `Fig. 3d`, `Table S2B` | Multi-tissue *cis*-MR sensitivity across whole blood, kidney cortex, tibial artery, and brain cortex (`SV2A`, `GABRA1`, `HMGCR`, etc.). |
| `TableS2C_CisMR_LDTVS_FOSL1_and_PowerAudit.csv` | `Fig. 3d`, `Table S2C` | 1000G-EUR LD-clumped (`r^2 < 0.1` and `< 0.01`) multi-SNP IVW, MR-Egger intercept, Cochran's `Q`, 9-gene `LDTVS`/`FOSL1` extension (`FDR`), and 80%-power minimum detectable OR (`MDE`). |
| `TableS3_Clinical_Transcriptomic_Bridging_3Cohorts.csv` | `Fig. 3a-c`, `Table S3` | Clinical transcriptomic associations across `MARS` (`GSE65682`, `n = 802`), `VANISH` (`E-MTAB-7581`, `n = 176`), and human allograft AKI biopsies (`GSE30718`, `n = 47`): Cox `HR`, ROC `AUC`, Welch `t`-test, and paired DeLong `P`. |
| `TableS3B_SingleCell_LODO_and_DonorLevel_Audit.csv` | `Fig. 1b-e`, `Table S3B` | Leave-one-donor-out (`LODO`) jackknife correlation stability, donor-level Mann-Whitney `U`, and linear mixed-effects statistics for `GSE167363` and `GSE210622`. |
| `TableS4_Statin_Sensitivity_and_Landmark_MetaAnalysis.csv` | `Fig. 4c`, `Table S4` | Lipophilic vs hydrophilic statin sensitivities and landmark meta-analyses for `Trial 3`. |
| `TableS5_Trial1_Comparator_Subgroups_and_RigorousSensitivities.csv` | `Fig. 5a-d`, `Table S5` | `Trial 1` phenytoin-excluded ITT (`OR = 0.609`), pairwise vs valproate/phenytoin, septic-shock vs non-shock subgroup interaction (`P_int = 0.0073`), neurologic vs non-neurologic subgroups, baseline non-AKI subset, and missingness sensitivity. |
| `TableS5B_ESS_and_HigherMoment_Balance_18Strata.csv` | `Table 1`, `Table S5B` | Higher-moment covariance balance (Kish `ESS`, max unweighted/OW `abs(SMD)`, missingness-indicator `abs(SMD)`, and weighted variance ratios) across all 18 ITT and 24-hour landmark strata. |
| `TableS5C_ContinuousSedative_Midazolam_vs_Propofol.csv` | `Fig. 4c`, `Table S5C` | `Trial 2B` continuous-infusion sedative negative-control emulation (`midazolam vs propofol`, `n = 13,352`) showing null 30-day mortality and 7-day severe SA-AKI under both ITT and 24-hour landmarking. |

## 2. Public `CellGemma-e4b` Perturbation Bundle (`source_data/cellgemma_bundle/`)

- `sa_aki_cellgemma_inputs.json.gz`: Gzip-compressed JSON containing public GEO pseudobulk baseline expression vectors (`GSE167363` sepsis `CD14+` monocytes; `GSE210622` human AKI `PT` and `EC` nuclei), Tahoe decoder gene vocabulary, and `624` perturbation task specifications (`104` PubChem canonical SMILES x `3` cell compartments x `2` nominal concentration tiers `0.5 uM` and `5.0 uM`).
- `sa_aki_cellgemma_results.json.gz`: Raw zero-shot `google/cellgemma-e4b` (`6212145e0131d3744171739ea5232afc6aaa7c76`) Stage 1 sorted differential gene tokens (`+GENE` / `-GENE`) and Stage 2 Tahoe `ExpressionDecoder` continuous `logFC` predictions across all `624` tasks.
- `cellgemma_task_level_scores.csv`: Flattened `624`-row task-level summary table reporting raw and concentration-tier-standardized reversal scores per drug, compartment, and dose tier.
