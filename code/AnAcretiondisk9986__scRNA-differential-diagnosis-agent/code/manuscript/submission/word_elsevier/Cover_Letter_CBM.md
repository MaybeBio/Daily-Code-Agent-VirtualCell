November 27, 2026

Editor-in-Chief
*Computers in Biology and Medicine* (Elsevier)

**Manuscript Title:** Neuro-Symbolic Guardrails Reduce Doublet Hallucination and Tool-Alert Override in Single-Cell RNA-seq Annotation

Dear Editor-in-Chief,

I am pleased to submit our original research manuscript, *"Neuro-Symbolic Guardrails Reduce Doublet Hallucination and Tool-Alert Override in Single-Cell RNA-seq Annotation"*, for consideration as a Full-Length Original Research Article in *Computers in Biology and Medicine*.

Automated cell-type annotation in single-cell RNA sequencing (scRNA-seq) is rapidly shifting toward large language models (LLMs) such as GPTCelltype and multi-model consensus frameworks. However, existing evaluations predominantly test clean, unperturbed clusters and overlook whether passive LLMs or tool-using agents can abstain safely on heterotypic doublets, technical marker dropout, and dying-cell artifacts under strict blinding. In this work, we construct a globally blinded 3-organ human scRNA-seq stress-test benchmark ($N = 91$ clusters across Blood, Pancreas, and a held-out Liver cohort evaluated under frozen panel-mining rules; 21,801 cells across 10 donors) evaluating 42 method configurations (24 LLM arms across 6 fast and flagship models + 18 external/composite baselines including 6-model static consensus; 2,184 model $\times$ architecture $\times$ cluster evaluations comprising 1,986 live LLM executions with 0 API/JSON parse errors and 198 rule-generated Stage-1 abstentions; 3,822 scored predictions), and further perform multi-detector benchmarking (`scDblFinder`, `Scrublet`, `scds`), donor-stratified validation across the 10 individual donors, and a primary descriptive zero-retuning external cluster-gating assessment on **28,814 real wet-lab PBMCs** from two orthogonal experimental doublet cohorts (genetic SNP Demuxlet `GSE96583` and antibody-oligo Cell Hashing `GSE108313`).

This study contributes four advances closely aligned with the scope of *Computers in Biology and Medicine*:

1. **Failure of Passive Scaling and 6-Model Static Consensus on Doublets:** Both single-turn passive LLMs (0.670–0.753) and 6-model static consensus (0.736 majority vote, distinct from the multi-round iterative discussion protocol of mLLMCelltype) hallucinate single-cell labels on 81.8%–90.9% of in-silico heterotypic doublets, while entropy gating (0.670) induces 23.3% (14/60) false abstentions on valid clusters.
2. **Characterization of Two Unrecognized Agentic Failure Modes:** Trace analysis and causal ablation uncover *Genome-Annotation Missingness Misattribution* (conflating missing reference-genome rows such as `TRAC` in hg19 with biological absence) and cross-tier *Tool-Alert Override Bias*, wherein even flagship models (Claude Opus 5.5: 22.7% [95% CI 7.8%–45.4%]; Claude Haiku 5.5: 40.9%; DeepSeek V4.1 Flash: 63.6%) rationalize away explicit deterministic doublet warnings.
3. **Database-Mined Neuro-Symbolic Gating with Fixed-Output Counterfactual Attribution:** Dynamically mining tissue-adaptive mutually exclusive lineage panels from CellMarker 2.0 and PanglaoDB ($u_{\text{glob}} \le 0.10$, $\ge 3\times$ exclusivity, zero manually curated lineage marker-gene lists) and enforcing a deterministic Stage-1 guardrail eliminates alert overrides across all six tested backbones (0/31 negative-control hallucinations; doublet recall 100.0% [95% CI 84.6%–100.0%]; pooled 0.912–0.967; held-out Liver 0.952–1.000; 54-comparison cluster-blocked permutation FDR $q \le 0.0024$ vs. all four classical baselines and 6-model static consensus). A fixed-output counterfactual audit separating Stage-1 rules on the 33 gated clusters from the observed score change after re-invocation on the 58 passing clusters shows pure deterministic gating gains of $+0.044$ to $+0.137$ in override-prone models (`DeepSeek`, `Haiku`, `Opus`) versus $-0.011$ (1 valid false abstention) in zero-override models (`GLM`, `Sol`, `Astra`).
4. **Incremental External Value Over Droplet QC & Exploratory Tool #5 Review Indicator:** Across all 30 routine unsupervised `res = 0.80` real wet-lab PBMC clusters (`GSE96583` Demuxlet + `GSE108313` Cell Hashing; labels used exclusively for post hoc evaluation stratification and never to modify frozen panels, thresholds, Stage-1 alerts, or the Tool #5 cutoff), Stage-1 gating detects 3/3 $\ge 50\%$ doublet clusters, 2/2 HTO-negative/MT artifacts, and 0/4 moderate 25%–50% doublet clusters, with 8/11 (72.7%) specificity on singlet-dominated clusters. Directly quantifying incremental value over cluster-aggregated `scDblFinder` (paper-defined 0.30 threshold), Stage 1 adds 0 extra $\ge 50\%$ doublet clusters while flagging 6 extra non-singlet anomalies/mixtures (+2 artifacts, +2 mixed, +2 intermediate) alongside 2 extra singlet-dominated false alerts (+8 total clusters for manual review), clearly defining the anomaly-versus-review-cost trade-off. Tool #5 remains strictly an exploratory manual-review indicator (not validated for automated deletion).

We confirm that this manuscript is original, has not been published previously, and is not under consideration elsewhere. The manuscript is submitted to *Computers in Biology and Medicine* under the subscription (non-APC) publication track. This study exclusively analyzes de-identified, publicly available human scRNA-seq cohorts (10x Genomics PBMC 3k, NCBI GEO GSE84133, EMBL-EBI E-HCAD-9, NCBI GEO GSE96583, NCBI GEO GSE108313), requiring no new institutional review board approval. The author declares no competing financial or personal interests. All source code, frozen tool definitions (`bio_tools.py` v2.2), SHA-256 provenance manifests, raw LLM audit traces, and reproducible scripts are openly archived under the MIT License at https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/releases/tag/v2.3.2 (release `v2.3.2`).

**Suggested Reviewer Expertise Areas (no conflicts of interest):**
* Single-cell transcriptomics cell-type annotation and automated benchmarking
* Statistical doublet detection and single-cell quality control methodology
* Neuro-symbolic biomedical AI agents and LLM safety/abstention in bioinformatics

Thank you for your time and consideration. I look forward to your editorial evaluation.

Sincerely,

**Yingkun Huang**  
Wenzhou Medical University, Wenzhou, China  
Email: HuangYingkun0822@wmu.edu.cn
