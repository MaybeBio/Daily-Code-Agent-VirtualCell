# Point-by-Point Response to Reviewer

**Target Journal:** *Computer Methods and Programs in Biomedicine* (Elsevier)  
**Revised Manuscript Title:** *A Deterministic Cluster-Level Abstention Layer for LLM-Based Single-Cell RNA-seq Annotation*  
**Author:** Yingkun Huang (Wenzhou Medical University, Wenzhou, China; HuangYingkun0822@wmu.edu.cn)  
**Date:** November 30, 2026

---

## Dear Editor and Reviewer,

We sincerely thank the Reviewer for an extraordinarily thorough, technically incisive, and constructive critique. Every comment identified a genuine methodological, interpretive, software, or editorial weakness in the prior draft—including over-broad framing relative to droplet doublet detectors, an upstream-vs-annotator confounder in our prior `scDblFinder` comparison, missing independent cluster QC on the wet-lab PBMC cohorts, insufficient prominence of counterfactual attribution and single-donor specificity, a missing-gene attribution flaw in the standalone filtered-CSV CLI, minor numerical/figure-label discrepancies, and manuscript length far above CMPB's concise article profile.

We have addressed **every single point** through new controlled experiments, independent cluster-level QC audits, software upgrades with automated unit tests, strict metric renaming and claim calibration, and a full structural compression of the manuscript to **3,387 main-body words** (Structured Abstract **242 words**) while preserving all detailed audits in **Tables S1A–S12** and **Figures S1–S6**. Importantly, the core screening logic in `tools/bio_tools.py` (v2.2.1, SHA-256 prefix `de1d36e464971090`) remained completely frozen throughout this revision, ensuring zero post hoc threshold tuning.

### Executive Summary of Major Revisions

| Reviewer Item | Core Concern Addressed | Key Action & Verified Location in Revised Submission |
|---|---|---|
| **Major Comment 1** | Front-load real PBMC review burden & single-donor specificity; avoid lumping `+6` review clusters | Elevated 30-cluster PBMC review burden (`5/30` -> `13/30`, exact `+2/+2/+2/+2` breakdown) and single-donor solid-organ specificity (`50/69 = 72.5%`) into **Abstract**, **Results 3.3–3.4**, **Table 3**, **Table 4A**, and **Fig. 4A/C**. |
| **Major Comment 2** | Separate Demuxlet/HTO ground truth vs expression-inferred pairs; perform independent QC on all 30 PBMC clusters; clarify Tool #5 conditional vs unconditional specificity | Added full 30-cluster independent QC audit (**Table S10A**, **Fig. 4B**) showing `GSE108313:C3/C5` are normal-MT (2.26%/2.34%), ultra-high-UMI (20k–24k) HTO-negative non-PBMC spike-ins and `GSE96583:C12` is the sole low-complexity cluster (71 genes), plus `n = 28` PBMC-only sensitivity (**Table 3**, **Table S10C**). Separated Eval B experimental vs expression-inferred columns (**Table S10B**). Explicitly labeled Tool #5 `13/13` as Stage-1-conditioned vs `6/10` (60.0%) unconditional mixed specificity (**Results 3.3**, **Table S9B**, **Fig. S6**). |
| **Major Comment 3** | Remove `+7.1–12.1 pp` annotator-confounded claim; run fixed-annotator gate swaps against conventional QC & `scDblFinder` | Conducted full fixed-annotator gate swaps holding Arm 3 Stage-2 and Arm 1 Passive strictly fixed across No Gate, Fixed QC, 3-MAD QC, `scDblFinder(0.50/0.30)`, `3-MAD+scDblFinder`, Stage-1 Guardrail, and Combined on both 91 clusters (**Table 1**, **Fig. 3**, **Table S11A–B**) and 30 real PBMCs (**Table 3**, **Table S10C**). Removed all conflated `+7.1–12.1 pp` claims. |
| **Major Comment 4** | Promote counterfactual table to Main Text; decompose valid/anomaly endpoints; rename 0/0.5/1 metric; clarify `0/22` short-circuiting & non-independence | Promoted counterfactual decomposition to **Main Table 2** & **Fig. 2B**; reported decomposed valid exact match (`78.3%–93.3%`), valid FA (`2/60`), doublet (`22/22`), noise (`9/9`); renamed 0/0.5/1 metric consistently to **composite concordance score** (never "accuracy"); clarified `0/22` as architectural pre-LLM short-circuiting; stated non-independence scope of 3,822 predictions / 61 blocks (**Methods 2.3**, **Discussion**). |
| **Major Comment 5** | Fix filtered-CSV missing-gene attribution bug in standalone CLI; bundle Seurat/Scanpy examples & tests | Upgraded `tools/run_guardrail_standalone.py` to **v2.4.1** with `--features` and strict three-way missingness (`NOT_IN_DATASET_GENOME`, `UNEXPORTED_IN_CSV_TABLE`, `ABSENT`/`MEASURED_ZERO`), bundled 4-cluster Seurat/Scanpy examples (`examples/minimal_seurat_scanpy_example/`), and added 5/5 passing tests (`tests/test_standalone_cli.py`) verifying 91/91 parity with frozen `bio_tools.py` (**Methods 2.4**, **Table 4B–C**, **Table S12**). |
| **Text & Numeric Fixes** | Reconcile GLM/Sol arithmetic, Fig. 1 wording, and Table S6 live-call denominator | Reconciled GLM `0.940 -> 0.962` (`+0.022`) and Sol `0.956 -> 0.962` (`+0.0055`); updated **Fig. 1** & **Graphical Abstract** to *"Abstention permitted, but rarely triggered"* and *"Predicted Subtype Label"*; corrected **Table S6** denominator to `0 / 331` live calls/model (`0 / 1,986` live calls). |
| **CMPB Readiness** | Title, conciseness (<= 3,500 body / <= 250 abstract), streamlined main figures, editable sources | Adopted recommended title; compressed Abstract to **242 words** and Main Body to **3,387 words**; moved pilot/42-method/hyperparam/gradient/Tool #5 details to Supplement; redesigned **Main Fig. 4**; prepared synchronized editable `elsarticle` LaTeX and Word (`.docx`) packages. |

---

## Detailed Point-by-Point Responses

### Major Comment 1: Prominent Disclosure of Real PBMC Review Burden, Non-Lumped `+8` Breakdown, and Single-Donor Solid-Organ Specificity

**Reviewer Concern:** Real wet-lab PBMC detection gains and manual-review burden (`+8` review clusters over `scDblFinder 0.30`), as well as the reduced single-donor solid-organ specificity (`50/69 = 72.5%`), must be stated transparently in the Abstract and main narrative rather than downplayed or buried, and the `+6` non-singlet incremental flags should not be lumped into a single heterogeneous "useful anomalies" tally.

**Response:** We fully agree. Presenting the trade-off candidly upfront is essential so readers can judge whether the additional manual-review burden matches their workflow tolerance. We made the following concrete revisions:

1. **Abstract Elevation:** The Structured Abstract now explicitly states the real PBMC results and review burden—`3/3 (95% CI 29.2%–100%) >=50% doublet clusters (+0 over scDblFinder 0.30)` and `0/4` moderate `25%–50%` clusters, expanding manual review from `5/30` (`6/30` with `3-MAD QC`) to `13/30`—with the exact disaggregated `+8` breakdown (`+2 HTO-negative high-UMI non-PBMC, +2 mixed, +2 intermediate, +2 singlet false alerts`), immediately followed by solid-organ single-donor specificity (`50/69 [72.5%: 22/33 Pancreas, 28/36 Liver]`).
2. **Candid Stratum-by-Stratum Breakdown (No Lumped `+6` Claim):** Throughout **Results Section 3.3**, **Main Table 3**, **Main Fig. 4A**, **Discussion**, and **Highlights**, we eliminated all summary phrasing that lumped six biologically heterogeneous clusters together. Every incremental cluster over `scDblFinder(C, 0.30)` is explicitly itemized across its four distinct strata:
   * `+0` additional `>=50%` doublet clusters (`3/3` vs. `3/3`);
   * `+2` HTO-negative, high-UMI non-PBMC clusters (`GSE108313:C3`, `C5`);
   * `+2` standard mixed/low-complexity clusters (`GSE96583:C12`, `GSE108313:C12`);
   * `+2` intermediate `15%–24%` doublet clusters (`GSE96583:C15`, `GSE108313:C7`);
   * `+2` singlet-dominated false alerts (`GSE96583:C8`, `C10`, alongside shared `C11`; singlet-dominated specificity `8/11 = 72.7%` [95% CI `39.0%–94.0%`] vs. `10/11 = 90.9%` for `scDblFinder 0.30`).
3. **Single-Donor Solid-Organ Specificity Highlighted:** **Results Section 3.4**, **Main Table 4A**, **Main Fig. 4C**, **Discussion**, and **Conclusions** explicitly foreground the unintegrated single-donor specificity of `50/69 (72.5%)` across the 9 solid-organ donors (`Pancreas 22/33 [66.7%]`, `Liver 28/36 [77.8%]`; pooled 10-donor `58/77 [75.3%]`), attributing false alerts directly to compositional skew (e.g., 86.3% hepatocytes in `P3TLH`) and cell-free ambient RNA, and noting that upstream ambient decontamination is advisable prior to single-donor solid-tissue deployment.

---

### Major Comment 2: Experimental vs. Expression-Inferred Ground Truth, Independent Cluster QC on All 30 PBMC Clusters, and Exploratory Tool #5 Conditional vs. Unconditional Specificity

**Reviewer Concern:** (a) Demuxlet SNP and Cell Hashing HTO labels identify inter-donor/inter-tag multiplets and neither prove paired biological lineages nor capture intra-donor/intra-tag doublets, so experimental multiplet ground truth must be strictly separated from expression-inferred lineage pairs; (b) the two HTO-negative clusters (`GSE108313:C3`, `C5`) were previously mislabeled as high-mitochondrial artifacts without checking cluster-level `percent.mt`, `nFeature_RNA`, `nCount_RNA`, and 3-MAD QC metrics; and (c) Tool #5's `13/13` sensitivity on wet-lab PBMCs was conditional on prior Stage-1 screening and must be contrasted explicitly against its unconditional mixed-cluster specificity.

**Response:** Each of these three points uncovered critical factual precision issues—especially point (b), where independent cluster QC immediately disproved our earlier mitochondrial-artifact label! We performed a complete audit and corrected every affected table, figure, and sentence:

1. **Strict Separation of Experimental Multiplet Labels vs. Expression-Inferred Pairs (`Table S10B` & `Methods 2.3`):** We explicitly note in **Methods Section 2.3** and **Discussion** that Demuxlet and HTO detect cross-donor/cross-tag multiplets, miss intra-donor/intra-tag doublets, and cannot independently prove heterotypic lineage pairings. In **Supplementary Table S10B** (Eval B), experimental droplet-level AUROC/multiplet metrics and isolated real-singlet specificity are now presented in distinct columns from expression-inferred coherent lineage pairs (`10/11` Stage-1 recall vs. `8/11` `scDblFinder 0.50`) and mixed-partner Louvain doublet clouds (`1/5` Stage-1 vs. `5/5` droplet detectors).
2. **Full 30-Cluster Independent Cluster QC Audit & `n = 28` PBMC-Only Sensitivity (`Table S10A`, `Table S10C`, `Table 3`, `Fig. 4B`):** Running independent cluster-level QC across all 30 routine `res = 0.80` clusters (`28,814` cells) revealed that:
   * **`GSE108313:C3` (`n = 1,576`, 68.8% HTO-negative) and `GSE108313:C5` (`n = 752`, 70.6% HTO-negative)** have **normal median `percent.mt` (`2.26%` and `2.34%`)** and minimal 3-MAD outlier fractions (`1.1%` and `2.0%`), yet extreme library sizes (**median `19,905` and `24,109` UMIs**; **median `4,445` and `5,024` genes**), `98.4%` human transcripts, and very low PBMC HTO counts (median `236` and `244` vs. `1,469–6,705` in hashed PBMC clusters)—consistent with the **unhashed HEK293T spike-in cells** documented in Stoeckius et al. (2018), *not* high-MT dying cells. Both escaped conventional fixed QC, 3-MAD QC, and `scDblFinder`, and were caught by Stage 1 (`no_lineage_alert`) as non-PBMC clusters. We removed every prior mitochondrial-artifact characterization of `GSE108313:C3/C5` across the entire manuscript and supplement, replacing it uniformly with **"HTO-negative, high-UMI non-PBMC clusters"**.
   * **`GSE96583:C12` (`n = 122`)** was verified to be the **sole ultra-low-complexity cluster** across both cohorts (`median nFeature_RNA = 71`, `75.4%` 3-MAD outliers), caught by both `3-MAD QC` (`1/30` total) and Stage 1.
   * **`n = 28` PBMC-Only Sensitivity Analysis:** Because HEK293T spike-ins are cohort-specific non-PBMC controls, **Main Table 3 (footnote)**, **Main Fig. 4A**, and **Supplementary Table S10C** now explicitly report the `n = 28` sensitivity analysis excluding `GSE108313:C3/C5`: manual review shifts from `1/28 (3.6%)` (`3-MAD QC`), `2/28 (7.1%)` (`scDblFinder 0.50`), `5/28 (17.9%)` (`scDblFinder 0.30`), and `6/28 (21.4%)` (`3-MAD + 0.30`) to `11/28 (39.3%)` for Stage 1 / Combined.
3. **Exploratory Tool #5 Stage-1-Conditioned vs. Unconditional Evaluation (`Results 3.3`, `Table S9B`, `Fig. S6`):** We explicitly separated Stage-1-conditioned from unconditional blind evaluations in **Results Section 3.3**, **Supplementary Table S9B**, and **Figure S6**. While Tool #5 flagged `13/13 (100%; 95% CI 75.3%–100%)` real PBMC doublet clusters *conditional on prior Stage-1 screening* (`0/1` on the sole Stage-1-flagged coarse mixture), unconditional blind evaluation on Jaccard-deduplicated coarse singlet mixtures yielded only **`6/10 (60.0%; 95% CI 26.2%–87.8%)` specificity** (`4/10 [40.0%]` false-doublet flags from shared *CCR7*/*SELL*/*CD83* and T+Platelet signals; `15/24 [62.5%]` across all 24 coarse mixtures), alongside ambient acinar-enzyme false flags on solid-organ Louvain mixtures (`3/4`). Tool #5 is therefore strictly designated an exploratory manual-review indicator, *not* validated for automated cluster deletion.

---

### Major Comment 3: Eliminating the Annotator-Strength Confounder via Controlled Fixed-Annotator Gate Swaps and Conventional QC Baselines

**Reviewer Concern:** Comparing `Arm 4 (Stage 1 + Stage-2 Agent)` against `scDblFinder + Arm 1 Passive LLM` conflated the upstream gate with the stronger downstream Stage-2 agentic annotator, making the previously reported `+7.1–12.1 pp` attribution invalid. A fair comparison must fix the downstream annotator and compare upstream gates—including conventional fixed and adaptive 3-MAD QC baselines—directly.

**Response:** We completely agree; our earlier comparison confounded upstream gating with downstream annotator capability. We removed every instance of the conflated `+7.1–12.1 pp` claim and implemented a full **Controlled Fixed-Annotator Upstream Gate Swap** (`scripts/38_benchmark91_qc_metrics.R`, `scripts/39_fixed_annotator_gate_comparison.py`) holding downstream predictions strictly fixed while swapping only the upstream deterministic gate across nine strategies: No Gate, Conventional Fixed QC (`median percent.mt >= 10%` or `nFeature < 300`), Adaptive 3-MAD QC (`>=50%` cells exceeding cohort 3-MAD MT/ribo/low-feature bounds), `scDblFinder(C, 0.50)`, `scDblFinder(C, 0.30)`, `3-MAD QC + scDblFinder(0.50)`, `3-MAD QC + scDblFinder(0.30)`, Frozen Stage-1 Guardrail, and Combined (`3-MAD + 0.30 + Stage-1`). Key findings (now featured prominently in **Abstract**, **Main Table 1**, **Main Fig. 3**, **Results 3.2**, and **Supplementary Table S11A–B**):

1. **Holding Fixed Stage-2 Agent (Arm 3) Constant (`N = 91`, 6-backbone means):**
   * Frozen Stage-1 Guardrail (**`0.945`**, range `0.929–0.967`) **matched** rather than surpassed `scDblFinder(C, 0.50)` (**`0.950`**, range `0.918–0.978`; per-model `Delta = -1.1` to `+1.1 pp`, all 61-block BH-FDR `q = 1.000`) because Stage-2 agents independently resolved `8–9/9` noise/artifact controls.
   * Stage-1 Guardrail outperformed `scDblFinder(C, 0.30)` (`0.913`; `+2.8` to `+3.3 pp`, `q = 0.567`) and `3-MAD QC + scDblFinder(0.30)` (`0.891`; `+5.0` to `+5.5 pp`, `q = 0.306–0.321`) because lower droplet thresholds accumulated more valid false abstentions (`4–6/60` vs. `2/60`).
   * Conventional Fixed QC (`0.770`, `14/60 [23.3%]` valid FA) and Combined gating (`0.879`, `8/60 [13.3%]` valid FA) degraded overall concordance through over-abstention.
2. **Holding Fixed Passive LLM (Arm 1) Constant (`N = 91`, 6-backbone means):**
   * Stage-1 Guardrail achieved **`0.915`** (range `0.879–0.940`), outperforming ungated Passive (`0.710`; `+18.7` to `+23.1 pp`, all `q <= 0.0006`), `scDblFinder(C, 0.50)` (`0.871`; `+3.3` to `+5.5 pp`, mean `+4.4 pp`, `q = 0.4221–0.4540`), `scDblFinder(C, 0.30)` (`0.851`), and `3-MAD QC + 0.30` (`0.835`) primarily by intercepting all `9/9` noise/artifact controls that passive LLMs and droplet detectors missed.
3. **Conventional QC + `scDblFinder` Controls on 30 Wet-Lab PBMC Clusters (`Table 3`, `Fig. 4A`, `Table S10C`):** We applied the identical conventional fixed QC, adaptive `3-MAD QC`, `scDblFinder(0.50/0.30)`, `3-MAD + 0.30`, Stage-1, and Combined controls to all 30 real PBMC clusters (and `n = 28` PBMC-only sensitivity), confirming that all `5` `scDblFinder(0.30)` alerts and the `1` `3-MAD QC` alert (`GSE96583:C12`) were strict subsets of Stage 1's `13/30` flags (`Combined = 13/30`).

---

### Major Comment 4: Promoting Counterfactual Attribution, Decomposing Endpoints, Renaming the Composite Metric, and Clarifying Short-Circuiting & Statistical Scope

**Reviewer Concern:** (a) Fixed-output counterfactual attribution should be elevated into the Main Text rather than relegated to the Supplement; (b) valid-cluster subtyping performance and anomaly abstention must be decomposed rather than collapsed into a single blended metric; (c) the 0 / 0.5 / 1 rubric should not be termed "accuracy"; (d) `0/22` override rate in Arm 4 must be explicitly stated as an architectural short-circuit guarantee rather than LLM obedience or 100% real-world doublet detection; and (e) the non-independence of `3,822` predictions across `61` biological cluster blocks and `3` cohorts must be stated clearly.

**Response:** All five refinements have been implemented consistently across the entire submission:

1. **Counterfactual Attribution Promoted to Main Table 2 & Main Fig. 2B:** Former Supplementary Table S11 is now **Main Table 2** (paired with **Main Fig. 2B**), explicitly decomposing each model's Arm 3 -> Arm 4 transition into pure deterministic hard-gate shifts (`+0.137` DeepSeek, `+0.088` Haiku, `+0.044` Opus vs. `-0.011` on zero-override GLM, Sol, and Astra), single-run 58-cluster re-invocation shifts, total observed shifts with 54-comparison BH-FDR `q_perm` (explicitly highlighting that **2/6** models achieve FDR-significant Arm 3 -> Arm 4 gains: DeepSeek `q = 0.0019`, Haiku `q = 0.0231`), and amortized latency/token savings (`-32.7%` to `-39.1%` s; `-37.0%` to `-43.9%` tokens).
2. **Decomposed Primary Endpoints:** **Abstract**, **Results Section 3.1**, **Main Table 1**, and **Supplementary Table S8** explicitly separate Valid Exact Subtype Match (`78.3%–93.3%` [`47–56/60`]; `90.0%–93.3%` excluding Opus), Parent-or-Better (`95.0%–96.7%`), Valid False Abstention (`2/60 [3.3%]`, 95% CI `0.4%–11.5%`), Doublet Abstention (`22/22`, `84.6%–100.0%`), and Noise/Artifact Abstention (`9/9`, `66.4%–100.0%`).
3. **Metric Renaming:** Every occurrence of the 0 / 0.5 / 1 rubric throughout the manuscript, figures, tables, cover letter, and supplement is now named **composite concordance score** (never "accuracy").
4. **Architectural Short-Circuiting Clarified:** **Methods Section 2.2**, **Results Section 3.1**, **Main Table 2 footnote**, **Main Fig. 2A caption**, and **Conclusions** explicitly state that Arm 4's `0/22` override rate is guaranteed architecturally by deterministic pre-LLM control-flow short-circuiting of alerted clusters, rather than indicating LLM instruction compliance or 100% real-world doublet recall.
5. **Non-Independence & Inference Scope:** **Methods Section 2.3**, **Discussion**, and **Supplementary Methods S4** explicitly state that the `3,822` scored predictions (`42 methods x 91 clusters` from `3` cohorts) are *not* independent observations, and that stratified `61`-block sign-flip permutation tests and block bootstraps account solely for within-benchmark clean/dropout pairing and paired method evaluation—*not* cross-cohort population generalization.

---

### Major Comment 5: Standalone Pure-Python CLI Missing-Gene Attribution Fix (`--features`), Reproducible Seurat/Scanpy Examples, and Automated Verification Suite

**Reviewer Concern:** Inferring `NOT_IN_DATASET_GENOME` from the union of genes present in a filtered differential-expression CSV (such as Seurat `FindAllMarkers` or Scanpy `rank_genes_groups`) is scientifically flawed because measured genes failing `only.pos`, `min.pct`, or `logfc.threshold` filters are omitted from the DE table. The CLI should accept an independent full assayed feature universe, enforce three-way missingness semantics, and include minimal reproducible Seurat/Scanpy examples and automated tests.

**Response:** We thank the Reviewer for catching this subtle and high-impact software bug! Without touching frozen `tools/bio_tools.py` v2.2.1 (SHA-256 `de1d36e464971090` verified unchanged), we upgraded `tools/run_guardrail_standalone.py` to **v2.4.1** (packaged in `pyproject.toml` as `scddx-guardrail` v2.4.1) and documented it in **Methods Section 2.4**, **Results Section 3.4**, **Main Table 4B–C**, and **Supplementary Table S12**:

1. **Strict Three-Way Missingness Semantics (`--features`):** Filtered DE CSVs are never used to infer genome absence. Supplying the complete assayed feature list via `--features` (e.g., `rownames(seu)`, `adata.var_names`, or 10x `features.tsv.gz`) enforces three mutually exclusive states:
   * `NOT_IN_DATASET_GENOME`: truly absent from the `--features` universe (e.g., *JCHAIN*, *SDC1*, *CCR3*, *TRAC* in 10x hg19 PBMC 3k, `13,714` features);
   * `UNEXPORTED_IN_CSV_TABLE`: present in `--features` (or genome unknown when `--features` is omitted), but omitted from a cluster's filtered DE rows (e.g., *CD79A* in `Clean_Naive_CD4T`);
   * `ABSENT` / `MEASURED_ZERO`: explicitly measured below the expression floor in the CSV, or omitted under an explicit `--input-mode full_matrix` export.
2. **Bundled Minimal Reproducible Seurat & Scanpy Examples (`examples/minimal_seurat_scanpy_example/`):** Includes real 4-cluster PBMC 3k filtered exports (`Clean_B_Cell`, `Clean_Naive_CD4T`, `Doublet_CD4T_B`, `Artifact_HighMT`), `pbmc3k_hg19_features.txt`, and exact R/Seurat, Python/Scanpy, and CLI commands (also summarized in **Table S12**).
3. **Automated Test Suite (`tests/test_standalone_cli.py`, 5/5 Passing):** Verifies (1) frozen `bio_tools.py` SHA-256 integrity, (2) zero spurious `NOT_IN_DATASET_GENOME` tags when `--features` is omitted, (3) exact three-way state separation with `--features`, (4) identical expected alerts across both Seurat and Scanpy 4-cluster examples (`Clean_B_Cell` and `Clean_Naive_CD4T` routed to Stage 2; `Doublet_CD4T_B` and `Artifact_HighMT` gated), and (5) `91/91` bit-for-bit alert parity against frozen `bio_tools.py` v2.2.1 across the full benchmark.

---

### Verified Text, Arithmetic, Figure-Label, and Denominator Corrections

**Reviewer Concern:** (a) Reconcile minor rounding/arithmetic discrepancies in GLM 5.3 Flash (`0.940 -> 0.962`) and GPT-6.2 Sol (`0.956 -> 0.962`); (b) fix Fig. 1 and Graphical Abstract labels that inaccurately described Arm 1 as forcing single-label output (whereas Arm 1 explicitly permitted abstention) and overclaimed Stage-2 output as validated rather than predicted labels; and (c) correct Table S6's API/JSON error denominator from the prior 364-case total (which erroneously counted the 33 deterministic Stage-1 short-circuits per model) to `0 / 331` live LLM calls per model.

**Response:** Every single discrepancy was verified against raw audit JSONL logs and corrected across all LaTeX, Word, and figure artifacts:

1. **Exact Counterfactual Arithmetic Reconciled (`Results 3.1`, `Main Table 2`):**
   * **GLM 5.3 Flash:** `Arm 3 = 0.940` -> `CF Arm 4 = 0.929` (`Delta_gate = -0.0110`) -> `Actual Arm 4 = 0.962` (`Delta_reinv = +0.0330`); exact total shift `-0.0110 + 0.0330 = +0.0220` (`+0.022`).
   * **GPT-6.2 Sol:** `Arm 3 = 0.956` -> `CF Arm 4 = 0.945` (`Delta_gate = -0.0110`) -> `Actual Arm 4 = 0.962` (`Delta_reinv = +0.0165`); exact total shift `-0.0110 + 0.0165 = +0.0055`.
   * **Claude Opus 5.5:** `Arm 3 = 0.885` -> `CF Arm 4 = 0.929` (`Delta_gate = +0.0440`) -> `Actual Arm 4 = 0.912` (`Delta_reinv = -0.0165`); exact total shift `+0.0440 - 0.0165 = +0.0275` (`+0.028`).
2. **Figure 1 & Graphical Abstract Re-rendered (`Fig1.png`, `Graphical_Abstract_CMPB.png`):** Replaced the prior Arm 1 single-label forcing phrase with **"Abstention permitted, but rarely triggered"** and replaced the prior Stage-2 overclaiming subtype-validation label with **"Predicted Subtype Label"** across both the artwork and figure captions (verified zero remaining legacy strings).
3. **Table S6 Live-Call Denominator Corrected (`Table S6`, `Methods 2.2`, `Supplementary Methods S2`):** Corrected the error denominator from the prior 364-cluster total to **`0 / 331` live LLM calls per model** (`91 Arm 1 + 91 Arm 2 + 91 Arm 3 + 58 live Stage-2 Arm 4 = 331/model`; `0 / 1,986` live calls across 6 models), explicitly distinguishing the `33` deterministic Stage-1 short-circuits per model (`198` total).

---

### CMPB Pre-Submission Readiness and Structural Restructuring

**Reviewer Concern:** The prior draft (~8,850–9,690 body words, 286-word abstract, 6 main tables, 7 main figures) far exceeded CMPB's concise original-article guidelines (`<= 3,500` words main body, `<= 250` words structured abstract), should adopt a more precise title reflecting its deterministic abstention-layer scope, streamline main figures (especially redesigning former Fig. 7 to show `scDblFinder 0.30`, `3-MAD QC + 0.30`, Stage-1, and Combined review burden directly), and provide editable LaTeX/Word sources.

**Response:** We executed a comprehensive editorial restructuring tailored specifically to *Computer Methods and Programs in Biomedicine*:

1. **Title Adopted:** Renamed manuscript to ***"A Deterministic Cluster-Level Abstention Layer for LLM-Based Single-Cell RNA-seq Annotation"*** across all submission documents, cover letter, statements, and supplementary materials.
2. **Strict CMPB Word-Count Compliance:** Compressed the Structured Abstract to **242 words** (`<= 250`) and the Main Body (Sections 1–5) to **3,387 words** (`<= 3,500`), while preserving complete statistical, methodological, and provenance transparency in the Supplementary Materials (**Supplementary Methods S1–S4**, **Tables S1A–S12**, **Figures S1–S6**). Specifically, the Phase 1 PBMC 3k pilot (**Table S1B**, **Fig. S1**), full 42-method benchmark matrix (**Table S3**, **Figs. S2–S3**), 1,188-cluster contamination gradient (**Fig. S4**), 180-configuration hyperparameter grid (**Fig. S5**), and Tool #5 mathematics/audits (**Supplementary Methods S3**, **Table S9B**, **Fig. S6**) now reside cleanly in the Supplement.
3. **Redesigned Streamlined Main Figures (4 Main Figures):**
   * **Fig. 1:** Deterministic cluster-level abstention layer architecture & workflow integration (updated non-overclaiming labels).
   * **Fig. 2:** Advisory Tool-Alert Override Bias (2A) and fixed-output counterfactual decomposition across all 6 LLMs (2B).
   * **Fig. 3:** Controlled fixed-annotator upstream gate comparison on the 91-cluster benchmark (standalone sensitivity/FA in 3A; Fixed Passive vs. Fixed Stage-2 swaps in 3B).
   * **Fig. 4 (redesigned former Fig. 7):** Directly plots wet-lab PBMC 30-cluster stacked manual-review burden comparing `scDblFinder(0.50)`, `scDblFinder(0.30)`, `3-MAD QC + scDblFinder(0.30)`, Stage-1 Guardrail, and Combined with the `n = 28` PBMC-only note (4A); independent cluster QC log-log UMI-vs-gene scatter identifying `GSE108313:C3/C5` non-PBMC spike-ins and `GSE96583:C12` low-complexity artifact (4B); and unintegrated 10-donor single-donor specificity (4C).
4. **Synchronized Editable Sources:** Both official Elsevier `elsarticle` LaTeX sources (`manuscript_elsarticle.tex`, `supplementary_elsarticle.tex`, `references.bib`, pre-compiled PDFs) and fully synchronized Microsoft Word (`.docx`) files (`Manuscript_CMPB.docx`, `Supplementary_Materials_CMPB.docx`, `Title_Page.docx`, `Highlights.docx`, `Cover_Letter_CMPB.docx`, compliance statements, and this `Response_to_Reviewer_CMPB.docx`) have been verified for exact content parity and zero residual legacy strings.

We once again thank the Reviewer and Editorial Office for strengthening both the scientific rigor and practical software utility of this work.

Sincerely,

**Yingkun Huang**  
Wenzhou Medical University, Wenzhou, China  
Email: HuangYingkun0822@wmu.edu.cn
