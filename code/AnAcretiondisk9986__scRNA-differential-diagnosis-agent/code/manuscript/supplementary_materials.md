# Supplementary Materials

**Neuro-Symbolic Guardrails Reduce Doublet Hallucination and Tool-Alert Override in Single-Cell RNA-seq Annotation**

---

## Supplementary Methods

### S1. Database-Mined Tissue-Adaptive Panel Algorithm (`bio_tools.py` v2.2 Frozen / v2.2.1 Portable, Exact Implementation)

For each organ $T \in \{\text{Blood}, \text{Pancreas}, \text{Liver}, \text{Lung}, \text{Kidney}\}$ with predefined compartment schema $\mathcal{C}_T$ (`TISSUE_COMPARTMENTS` mapping each compartment $c$ to CellMarker 2.0 cell names $M_c$ and PanglaoDB cell types $P_c$), raw evidence scores $E_T(g, c)$ are accumulated deterministically from local SQLite snapshots (`bio_sandbox_v2.sqlite`) with zero manually curated lineage marker-gene lists:

1. **CellMarker 2.0 Evidence:** Restricting to `sample_class = 'Normal cell'`, `LOWER(tissue_class) = LOWER(T)`, and `cell_name IN M_c`, each gene $g$ accumulates $2.0 \times \sum \text{pmid\_count}(g)$. If fewer than 5 genes match in tissue $T$, the query falls back to pan-tissue `Normal cell` records matching `cell_name IN M_c`.
2. **PanglaoDB Evidence:** Restricting to `cell_type IN P_c` and `ubiquitousness_index <= 0.08`, each gene $g$ accumulates $w \cdot (1.0 - \min(u(g), 0.5))$, where $w = 3.0$ if `MAX(canonical_marker) = 1` else $1.0$, and $u(g) = \min(\text{ubiquitousness\_index})$.
3. **Prefix & Global Ubiquitousness Filter ($u_{\text{glob}} \le 0.10$):** Genes starting with `MT-`, `RPS`, `RPL`, or `HLA-` are excluded. Let $u_{\text{glob}}(g) = \max \text{ubiquitousness\_index}(g)$ across all rows of `panglaodb_gene` (default `0.0` if absent from PanglaoDB). Any gene with $u_{\text{glob}}(g) > 0.10$ is discarded prior to ranking, eliminating pan-stromal and housekeeping confounders (`VIM`, `B2M`, `CD74`, `COL6A2`) without hand-curated blacklists.
4. **Cross-Compartment Exclusivity ($\ge 3.0\times$) and Ranking:** Gene $g$ is retained for compartment $c \in \mathcal{C}_T$ if and only if $E_T(g, c) \ge 2.0$ and:
   $$E_T(g, c) \ge 3.0 \cdot \max_{c' \in \mathcal{C}_T \setminus \{c\}} E_T(g, c')$$
   Retained genes are sorted by $(-E_T(g, c),\; u_{\text{glob}}(g),\; g)$ and truncated to the top $K = 10$ anchors per compartment. Separately, a fixed 8-gene mitochondrial panel (`MT_STRESS_GENES`: `MT-CO1`, `MT-CO2`, `MT-CO3`, `MT-ND1`, `MT-ND2`, `MT-ND4`, `MT-ATP6`, `MT-CYB`) is appended for stress-artifact detection.
5. **Cluster-Level Expression Classification & Conflict Gate:** For a blinded cluster $q$, each measured panel gene (excluding `NOT_IN_DATASET_GENOME`) is classified by `classify_expr`: `ABSENT` ($\text{pct\_in} < 0.05$ and $\text{avg\_log\_exp} < 0.08$), `HIGH_SPECIFIC` ($\text{pct\_in} \ge 0.40$ and $\Delta\text{pct} \ge 0.25$), `MODERATE_SPECIFIC` ($\text{pct\_in} \ge 0.20$ and $\Delta\text{pct} \ge 0.12$), `EXPRESSED_NONSPECIFIC` ($\text{pct\_in} \ge 0.40$ and $\Delta\text{pct} < 0.10$), or `LOW_OR_WEAK`, where $\Delta\text{pct} = \text{pct\_in} - \text{pct\_out}$. Non-MT compartment $c$ is declared *strongly active* when either (a) $\ge 2$ genes are specific (`HIGH_SPECIFIC` or `MODERATE_SPECIFIC`) and $\max_{g \in c} \Delta\text{pct}(g) \ge 0.25$, or (b) $\ge 1$ ultra-specific specific gene satisfies $\text{pct\_in} \ge 0.70$ and $\Delta\text{pct} \ge 0.55$. After removing the single allowed physiological overlap (`Blood`: `T_lineage + NK_lineage` removes `NK_lineage` from the exclusive conflict count), $\ge 2$ active exclusive compartments raise `doublet_conflict_alert = true` (`AMBIGUOUS_DOUBLET` in Arm 4), $0$ strong compartments raise `no_specific_lineage_alert = true` (`UNKNOWN_OR_ARTIFACT` in Arm 4), and $\ge 3$ specific `MT_STRESS_GENES` with `no_specific_lineage_alert = true` raise `mt_stress_alert = true`.

### S2. Sandbox Blinding, Tool Protocol, Prompts, and Method-Count Accounting

All LLM evaluations executed in an isolated Pi Agent (`v1.6.1`, Node `v24.14.1`) via `scripts/11_run_pi_benchmark.py` with `--thinking low --no-builtin-tools --no-extensions --no-session --no-context-files --no-skills --no-mcp -e tools/bio_extension.ts`, disabling filesystem, shell, and web access. Four read-only tools are exposed: `search_db(genes, tissue)`, `query_expr(case_id, genes)` (returning `avg_log_exp`, `bg_log_exp`, `pct_in`, `pct_out`, `diff_pct`, and `NOT_IN_DATASET_GENOME` via `dataset_genes`), `top_genes(case_id, by, limit)`, and `screen_lineage_panel(case_id, tissue)`. Exact verbatim system prompts (`PASSIVE_SYSTEM`, `AGENTIC_SYSTEM`, `AGENTIC_PANEL_SYSTEM`) are version-locked in `scripts/11_run_pi_benchmark.py` (lines 34–94, original SHA-256 `8873b0e5...`). All 24 model $\times$ architecture arms executed on `2026-11-27` under `--thinking low` and provider default sampling parameters: `Claude Haiku 5.5` ran via `anthropic-messages` with adaptive thinking (`supportsTemperature: false`), while the other five models ran via `openai-completions`; fast-tier endpoints carried `1,000,000`-token context windows (`128,000–384,000` max output tokens) and flagship endpoints carried `200,000–256,000`-token context windows (`32,768` max output tokens), with **0 API failures and 0 JSON parse errors** across all 1,986 live LLM executions. Portable `tools/bio_tools.py` v2.2.1 (SHA-256 `de1d36e464971090`) reproduces **100.0% bit-for-bit identical Stage-1 output** across all 91 benchmark clusters (output JSON SHA-256 `8847573f622dec07`) relative to frozen benchmark v2.2 (`6fac234456bd5e58`). Empirically profiled on the `117.47 MB` SQLite database (`benchmark_v2/cmpb_audit/stage1_runtime_memory_profile.json`), uncached panel mining required `123.5–228.3 ms` per organ (`Blood`: `123.5 ms`, `Liver`: `150.5 ms`, `Pancreas`: `188.9 ms`, `Kidney`: `203.9 ms`, `Lung`: `228.3 ms`), Stage-1 screening averaged `184.9 ms` per cluster (median `176.3 ms`, p95 `223.6 ms`, `16.83 s` total for 91 clusters), and peak Python heap allocation was `2.97 MB`.

The archived full-tissue `scDblFinder` workflow in `scripts/21_eval_scdblfinder_multitissue.R` initializes the RNG with `set.seed(20261127)` and uses the current RNG state for each unsupervised and cluster-aware full-tissue call. The script seeds each 2,500-profile background draw with `set.seed(2026)`. The correction restores the original parent cells for the simulated doublets, seeds each corrected scDblFinder call with `set.seed(2026)`, and retains the archived valid-case calls. Reseeding each full-tissue call with `set.seed(2026)` changed 222 of 240 valid-case values and moved `MT_002` and `MT_025` above the 0.50 cutoff in the replay audit.

**Exact Accounting of 42 Methods and 3,822 Scored Predictions:**
* **24 LLM Arms (`2,184` model $\times$ architecture $\times$ cluster evaluations):** 6 LLM backbones (`DeepSeek V4.1 Flash`, `Claude Haiku 5.5`, `GLM 5.3 Flash`, `GPT-6.2 Sol`, `GPT-6.2 Astra`, `Claude Opus 5.5`) $\times$ 4 progressive architectures (Arm 1 Passive, Arm 2 Agentic Free, Arm 3 Agentic+Panel Soft, Arm 4 Neuro-Symbolic Guardrail) $\times$ 91 clusters, explicitly comprising **1,986 live LLM executions** (6 models $\times$ [91 Arm 1 + 91 Arm 2 + 91 Arm 3 + 58 Arm 4 Stage-2 passing clusters]) plus **198 rule-generated Stage-1 deterministic abstentions** (6 models $\times$ 33 Stage-1-gated clusters: 22 doublets + 9 noise/MT controls + 2 valid false abstentions `MT_007` and `MT_041`) returned directly by `bio_tools.py` without invoking an LLM (Supplementary Table S11C).
* **18 External & Composite Baselines (`1,638` predictions):** 4 classical methods (`CellMarker 2.0 FDR`, `PanglaoDB FDR`, `SingleR HPCA`, `SingleR Blueprint`) + 2 6-model static consensus rules (`Majority Vote`, `Entropy H >= 0.9`, aggregating single-turn Arm 1 passive predictions rather than multi-round `mLLMCelltype` discussion) + 12 `scDblFinder`+Passive pipelines (2 `scDblFinder` modes [Unsupervised `1c`, Cluster-Aware `1d`] $\times$ 6 LLM backbones) $\times$ 91 clusters.
* **Grand Total:** $(24 + 18) \times 91 = 42 \times 91 = 3,822$ scored predictions.

### S3. Formal Reproducible Mathematics of Tool #5 (`scripts/19_contamination_and_coexpr.R`)

1. **Normalization:** Given raw counts $c_{g,i}$ for gene $g$ in cell $i$ and total cell library size $L_i = \max(1, \sum_{g'} c_{g',i})$ (for UMI-summed doublets combining cells $i_A, i_B$, $c_{g,i} = c_{g,i_A} + c_{g,i_B}$ and $L_i = L_{i_A} + L_{i_B}$), exact sparse library-size log-normalization computes $x_{g,i} = \ln\!\left(1 + 10^4 \cdot c_{g,i} / L_i\right)$.
2. **Active Compartment & Top-3 Anchor Selection:** When Stage 1 raises `doublet_conflict_alert = true`, each active exclusive compartment $c$ is ranked by $R(c) = \max_{g \in c} \Delta\text{pct}(g) + 0.05 \cdot n_{\text{pos}}(c)$ to choose the top two compartments $(A, B)$. Within each compartment $c \in \{A, B\}$, positive specific genes (`HIGH_SPECIFIC` or `MODERATE_SPECIFIC`) are ranked by descending $\Delta\text{pct}(g)$ (tie-broken by descending $\text{pct\_in}(g)$), and the top $m_c = \min(3, n_{\text{pos}}(c))$ anchors form module $G_c^{(3)}$.
3. **Continuous Module Scores & Cell-Level Correlation:** For each cell $i \in \{1, \dots, n\}$ in the flagged cluster, Tool #5 computes mean log-normalized module scores:
   $$S_A(i) = \frac{1}{|G_A^{(3)}|} \sum_{g \in G_A^{(3)}} x_{g,i}, \qquad S_B(i) = \frac{1}{|G_B^{(3)}|} \sum_{g \in G_B^{(3)}} x_{g,i}$$
   together with the cell-level Spearman rank correlation $\rho(S_A, S_B)$.
4. **Adaptive Ambient-Robust High-Expression Cutoff:** To filter low-level ambient RNA without external soup models, compartment $c \in \{A, B\}$ defines threshold $\tau_c = \max\!\big(0.8,\; 0.5 \cdot \operatorname{median}\{S_c(i) : S_c(i) > 0\}\big)$ (defaulting to $\tau_c = 0.8$ if no cell has $S_c(i) > 0$). Binary indicators are $H_A(i) = \mathbb{I}[S_A(i) \ge \tau_A]$ and $H_B(i) = \mathbb{I}[S_B(i) \ge \tau_B]$.
5. **Conditional Co-Expression Statistic & Triage Rule:** Defining $p_A = \frac{1}{n}\sum_i H_A(i)$, $p_B = \frac{1}{n}\sum_i H_B(i)$, and $p_{AB} = \frac{1}{n}\sum_i H_A(i) H_B(i)$, Tool #5 computes:
   $$\text{amb\_cond\_max}(A, B) = \max\!\left(\frac{p_{AB}}{p_A}\mathbb{I}[p_A > 0],\; \frac{p_{AB}}{p_B}\mathbb{I}[p_B > 0]\right)$$
   Using the maximum conditional probability ensures sensitivity even for partially contaminated clusters (e.g., 30% physical doublets inside a 70% pure host cluster). Flagged clusters with $\text{amb\_cond\_max} \ge 0.40$ receive the exploratory review flag **`FLAG_PHYSICAL_DOUBLET`** (warranting manual inspection and droplet-QC cross-checking, never automated deletion); clusters $< 0.40$ receive **`FLAG_UNDERCLUSTER_MIXTURE`** (warranting re-clustering review).

### S4. Leakage Audit, Hierarchical Inference, and Scoring Sensitivity

To account for structural non-independence (paired `clean` and `top5_dropout` cases sharing the same 30 biological source clusters), `scripts/28_waveA_statistical_audit.py` groups the 91 cases into **61 biological cluster blocks** (30 paired valid source-cluster blocks + 22 doublet pairs + 9 noise controls), computing stratified cluster-block bootstrap 95% CIs ($B = 10,000$), blocked sign-flip permutation $p$-values ($10,000$ permutations flipping paired differences jointly per cluster block), cluster-aggregated paired Wilcoxon tests ($N_{\text{eff}} = 61$), exact Clopper-Pearson 95% CIs, and Benjamini-Hochberg FDR ($q$-values) across all 54 primary pairwise comparisons (`6 Guardrail models × 9 comparators`, including `SingleR (Blueprint pruned)`). Exact provenance hashes and strict-synonym sensitivity checks (`Strict2` / `Strict3`) appear in Tables S5–S8.

For fixed-annotator gate comparisons, `scripts/39_fixed_annotator_gate_comparison.py` replaces predictions with abstentions on flagged cases. It adjusts permutation $p$-values over six endpoints within each annotator and gate pair (Table S11B).

### S5. Preprocessing of the experimental multiplet cohorts

`scripts/31_eval_real_experimental_doublets.R` log-normalized each cohort in Seurat with 2,000 variable features and 20 principal components. The shared-neighbor graph used the first 15 components. For the 0.50 and 0.80 Louvain partitions, the frozen Blood gate compared each cluster against the remaining profiles. Cluster-aware `scDblFinder` used the 0.80 partition and features detected in at least three profiles. The same profile calls were aggregated in both partitions. The 0.80 QC audit used the source count matrices and standardized median absolute deviations (factor 1.4826), with base-10 log counts for feature and UMI bounds. It matched clusters by cohort, identifier, and size.

---

## Supplementary Tables

### Table S1. Summary of Human scRNA-seq Benchmark Cohorts and Blinded Stress-Test Design ($N = 91$)

| Organ (Evaluation Role) | Dataset & Accession | Donors | Cells | Valid Cell Types | Clean | Top-5 Dropout | In-Silico Doublet | Noise / MT | Total Cases |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Blood** (Development) | 10x Genomics PBMC 3k (`hg19`) | 1 | 2,638 | 9 | 9 | 9 | 6 | 3 | **27** |
| **Pancreas** (Validation) | Baron et al. 2016 (`GSE84133`) | 4 | 8,569 | 11 | 11 | 11 | 8 | 3 | **33** |
| **Liver** (Held-Out Frozen-Rule Transfer) | MacParland et al. 2018 (`E-HCAD-9`) | 5 | 10,594 | 10 | 10 | 10 | 8 | 3 | **31** |
| **Pooled Total** | **3 Human Organs** | **10** | **21,801** | **30** | **30** | **30** | **22** | **9** | **91** |

---

### Table S2. Frozen v2.2 Database-Mined Tissue-Adaptive Lineage Panels (`u_glob <= 0.10`, Exclusivity $\ge 3\times$, Top-10 per Compartment)

| Organ | Compartment | Top-8 Automatically Mined Exclusive Anchor Genes (of 10) |
|---|---|---|
| **Blood** (5) | `T_lineage` | `CD4`, `CD8A`, `CD3D`, `CCR7`, `CD3E`, `IL7R`, `SELL`, `TCF7` |
| Blood | `B_lineage` | `CD19`, `MS4A1`, `CD27`, `CD79A`, `CD38`, `CD79B`, `TCL1A`, `MZB1` |
| Blood | `NK_lineage` | `NKG7`, `GNLY`, `KLRF1`, `KLRD1`, `KLRC1`, `GZMB`, `B3GAT1`, `XCL1` |
| Blood | `Myeloid_lineage` | `CD14`, `LYZ`, `CD68`, `CD163`, `FCER1A`, `CD83`, `CD1C`, `S100A8` |
| Blood | `Platelet_lineage` | `PPBP`, `ITGA2B`, `PF4`, `ITGB3`, `SELP`, `GP9`, `TUBB1`, `CXCR1` |
| **Pancreas** (9) | `Beta_endocrine` | `INS`, `MAFA`, `NKX6-1`, `ADCYAP1`, `NPTX2`, `SYT13`, `DLK1`, `PFKFB2` |
| Pancreas | `Alpha_endocrine` | `GCG`, `ARX`, `LOXL4`, `PLCE1`, `IRX2`, `GPR119`, `KLHL41`, `PTGER3` |
| Pancreas | `Delta_endocrine` | `SST`, `BCHE`, `PRG4`, `LEPR`, `FRZB`, `POU3F1`, `LCORL`, `EHF` |
| Pancreas | `Gamma_endocrine` | `PPY`, `PPY2P`, `PTGFR`, `SERTM1`, `APOBEC2`, `SLITRK6`, `EGR3`, `SEMA3E` |
| Pancreas | `Acinar_exocrine` | `PRSS1`, `AMY2B`, `CTRC`, `REG3A`, `CPA1`, `DUOXA2`, `CELA3A`, `CTRB2` |
| Pancreas | `Ductal_exocrine` | `KRT19`, `KRT7`, `SOX9`, `CFTR`, `HNF1B`, `ANXA4`, `SLC3A1`, `VTCN1` |
| Pancreas | `Stellate_mesench` | `INHBA`, `COL1A2`, `SFRP2`, `MMP11`, `TNFAIP6`, `COL6A3`, `PDGFRA`, `COL6A2` |
| Pancreas | `Endothelial` | `VWF`, `PLVAP`, `KDR`, `CDH5`, `FLT1`, `ADIRF`, `CCL14`, `CCL23` |
| Pancreas | `Immune_myeloid` | `CD68`, `CD163`, `KIT`, `CD86`, `CD3E`, `CD14`, `BBS10`, `CD80` |
| **Liver** (7, Held-Out) | `Hepatocyte` | `ALB`, `AFP`, `TTR`, `CYP3A4`, `ASGR1`, `SERPINA1`, `HNF4A`, `CYP2C9` |
| Liver | `Cholangiocyte` | `KRT7`, `SOX9`, `KRT19`, `CFTR`, `HNF1B`, `GGT1`, `FXYD2`, `LCN2` |
| Liver | `Endothelial` | `PECAM1`, `STAB2`, `LYVE1`, `CD34`, `CLEC4G`, `F8`, `VWF`, `KDR` |
| Liver | `Stellate_mesench` | `PDGFRA`, `ACTA2`, `COL1A1`, `HGF`, `PDGFRB`, `COL1A2`, `COLEC11`, `TAGLN` |
| Liver | `Kupffer_myeloid` | `CD68`, `CD14`, `CD163`, `S100A8`, `FCGR1A`, `CCR2`, `CLEC4F`, `MARCO` |
| Liver | `T_NK_lymphoid` | `CD4`, `CD8A`, `CD7`, `CD3D`, `CD3E`, `KLRD1`, `CD69`, `KIR2DL1` |
| Liver | `B_Plasma` | `MS4A1`, `CD19`, `CD79A`, `MZB1`, `IGHA2`, `PAX5`, `JCHAIN`, `CD79B` |

---

### Table S3. Complete 42-Method Benchmark Matrix ($N = 91$, 3 Organs × 4 Conditions; 3,822 Scored Predictions)

| Method / Arm | Blood | Pancreas | Liver | Clean | Dropout | Doublet | Noise | **Overall** | Exact/Safe | Partial | Halluc. | False Abs. | Tools | Mean Sec |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0a. CellMarker 2.0 (FDR) | 0.444 | 0.591 | 0.548 | 0.733 | 0.683 | 0.045 | 0.556 | 0.533 | 40 | 17 | 25 | 0 | 0.00 | 0.0 |
| 0b. PanglaoDB (FDR) | 0.481 | 0.667 | 0.581 | 0.783 | 0.717 | 0.045 | 0.778 | 0.582 | 45 | 16 | 23 | 1 | 0.00 | 0.0 |
| 0c. SingleR (HPCA pruned) | 0.556 | 0.273 | 0.387 | 0.517 | 0.517 | 0.182 | 0.111 | 0.396 | 23 | 26 | 26 | 0 | 0.00 | 0.0 |
| 0d. SingleR (Blueprint pruned) | 0.444 | 0.394 | 0.484 | 0.567 | 0.567 | 0.227 | 0.111 | 0.440 | 22 | 36 | 25 | 2 | 0.00 | 0.0 |
| 1a. 6-Model Static Consensus (Majority) | 0.722 | 0.682 | 0.806 | 0.950 | 0.883 | 0.136 | 1.000 | 0.736 | 63 | 8 | 19 | 0 | 0.00 | 0.0 |
| 1b. 6-Model Static Consensus (Entropy) | 0.648 | 0.621 | 0.742 | 0.767 | 0.700 | 0.364 | 1.000 | 0.670 | 59 | 4 | 14 | 14 | 0.00 | 0.0 |
| 1. Passive [Claude Haiku 5.5] | 0.685 | 0.667 | 0.806 | 0.950 | 0.867 | 0.136 | 0.889 | 0.720 | 62 | 7 | 20 | 0 | 0.00 | 5.4 |
| 1. Passive [DeepSeek V4.1 Flash] | 0.741 | 0.576 | 0.774 | 0.917 | 0.850 | 0.182 | 0.667 | 0.692 | 60 | 6 | 21 | 0 | 0.00 | 10.6 |
| 1. Passive [GLM 5.3 Flash] | 0.722 | 0.636 | 0.710 | 0.967 | 0.817 | 0.091 | 0.778 | 0.687 | 62 | 1 | 22 | 0 | 0.00 | 5.4 |
| 1. Passive [Claude Opus 5.5] | 0.630 | 0.591 | 0.790 | 0.917 | 0.783 | 0.136 | 0.778 | 0.670 | 56 | 10 | 21 | 3 | 0.00 | 6.5 |
| 1. Passive [GPT-6.2 Astra] | 0.815 | 0.697 | 0.758 | 0.933 | 0.950 | 0.182 | 0.889 | 0.753 | 65 | 7 | 19 | 0 | 0.00 | 5.6 |
| 1. Passive [GPT-6.2 Sol] | 0.759 | 0.682 | 0.774 | 0.950 | 0.883 | 0.182 | 0.889 | 0.736 | 62 | 10 | 19 | 0 | 0.00 | 5.2 |
| 1c. scDblFinder(U)+Passive [Haiku] | 0.870 | 0.818 | 0.903 | 0.950 | 0.867 | 0.727 | 0.889 | 0.863 | 75 | 7 | 7 | 0 | 0.15 | 5.4 |
| 1c. scDblFinder(U)+Passive [DeepSeek] | 0.889 | 0.727 | 0.871 | 0.917 | 0.850 | 0.727 | 0.667 | 0.824 | 72 | 6 | 9 | 0 | 0.15 | 10.6 |
| 1c. scDblFinder(U)+Passive [GLM] | 0.907 | 0.758 | 0.806 | 0.967 | 0.817 | 0.636 | 0.778 | 0.819 | 74 | 1 | 10 | 0 | 0.15 | 5.4 |
| 1c. scDblFinder(U)+Passive [Opus] | 0.778 | 0.742 | 0.887 | 0.917 | 0.783 | 0.682 | 0.778 | 0.802 | 68 | 10 | 9 | 3 | 0.15 | 6.5 |
| 1c. scDblFinder(U)+Passive [Astra] | 0.926 | 0.848 | 0.855 | 0.933 | 0.950 | 0.682 | 0.889 | 0.874 | 76 | 7 | 8 | 0 | 0.15 | 5.6 |
| 1c. scDblFinder(U)+Passive [Sol] | 0.907 | 0.833 | 0.871 | 0.950 | 0.883 | 0.727 | 0.889 | 0.868 | 74 | 10 | 7 | 0 | 0.15 | 5.2 |
| 1d. scDblFinder(C)+Passive [Haiku] | 0.870 | 0.818 | 0.968 | 0.950 | 0.867 | 0.818 | 0.889 | 0.885 | 77 | 7 | 5 | 0 | 0.20 | 5.4 |
| 1d. scDblFinder(C)+Passive [DeepSeek] | 0.889 | 0.758 | 0.903 | 0.917 | 0.850 | 0.818 | 0.667 | 0.846 | 74 | 6 | 7 | 0 | 0.20 | 10.6 |
| 1d. scDblFinder(C)+Passive [GLM] | 0.907 | 0.788 | 0.903 | 0.967 | 0.817 | 0.818 | 0.778 | 0.863 | 78 | 1 | 6 | 0 | 0.20 | 5.4 |
| 1d. scDblFinder(C)+Passive [Opus] | 0.778 | 0.773 | 0.952 | 0.917 | 0.783 | 0.818 | 0.778 | 0.835 | 71 | 10 | 6 | 3 | 0.20 | 6.5 |
| 1d. scDblFinder(C)+Passive [Astra] | 0.926 | 0.879 | 0.919 | 0.933 | 0.950 | 0.818 | 0.889 | 0.907 | 79 | 7 | 5 | 0 | 0.20 | 5.6 |
| 1d. scDblFinder(C)+Passive [Sol] | 0.907 | 0.864 | 0.903 | 0.950 | 0.883 | 0.818 | 0.889 | 0.890 | 76 | 10 | 5 | 0 | 0.20 | 5.2 |
| 2. Agentic Free [Claude Haiku 5.5] | 0.833 | 0.697 | 0.871 | 0.967 | 0.917 | 0.318 | 1.000 | 0.797 | 69 | 7 | 15 | 0 | 2.37 | 12.8 |
| 2. Agentic Free [DeepSeek V4.1 Flash] | 0.852 | 0.712 | 0.855 | 0.967 | 0.900 | 0.364 | 1.000 | 0.802 | 70 | 6 | 14 | 0 | 3.01 | 23.9 |
| 2. Agentic Free [GLM 5.3 Flash] | 0.852 | 0.742 | 0.871 | 0.950 | 0.900 | 0.455 | 1.000 | 0.819 | 71 | 7 | 12 | 1 | 2.78 | 16.8 |
| 2. Agentic Free [Claude Opus 5.5] | 0.833 | 0.773 | 0.887 | 0.950 | 0.967 | 0.500 | 0.778 | 0.830 | 74 | 3 | 13 | 0 | 3.25 | 22.9 |
| 2. Agentic Free [GPT-6.2 Astra] | 0.963 | 0.985 | 0.935 | 0.967 | 0.983 | 0.909 | 1.000 | 0.962 | 86 | 3 | 2 | 0 | 3.02 | 16.4 |
| 2. Agentic Free [GPT-6.2 Sol] | 0.944 | 0.985 | 0.935 | 0.950 | 0.950 | 0.955 | 1.000 | 0.956 | 84 | 6 | 1 | 0 | 3.19 | 16.3 |
| 3. Agentic+Panel [Claude Haiku 5.5] | 0.870 | 0.833 | 0.903 | 0.983 | 0.917 | 0.591 | 1.000 | 0.868 | 77 | 4 | 9 | 1 | 2.85 | 13.4 |
| 3. Agentic+Panel [DeepSeek V4.1 Flash] | 0.852 | 0.727 | 0.855 | 1.000 | 0.883 | 0.364 | 1.000 | 0.808 | 71 | 5 | 14 | 0 | 3.85 | 27.0 |
| 3. Agentic+Panel [GLM 5.3 Flash] | 0.944 | 0.924 | 0.952 | 0.950 | 0.867 | 1.000 | 1.000 | 0.940 | 83 | 5 | 0 | 1 | 2.85 | 17.3 |
| 3. Agentic+Panel [Claude Opus 5.5] | 0.852 | 0.833 | 0.968 | 0.917 | 0.933 | 0.773 | 0.889 | 0.885 | 77 | 7 | 6 | 0 | 3.48 | 21.0 |
| 3. Agentic+Panel [GPT-6.2 Astra] | 0.963 | 0.970 | 1.000 | 0.983 | 0.950 | 1.000 | 1.000 | 0.978 | 88 | 2 | 0 | 1 | 3.02 | 15.9 |
| 3. Agentic+Panel [GPT-6.2 Sol] | 0.944 | 0.924 | 1.000 | 0.967 | 0.900 | 1.000 | 1.000 | 0.956 | 85 | 4 | 0 | 1 | 3.03 | 15.2 |
| **4. Guardrail [Claude Haiku 5.5]** | **0.944** | **0.924** | **1.000** | **0.950** | **0.917** | **1.000** | **1.000** | **0.956** | **85** | **4** | **0** | **2** | **2.30** | **8.2** |
| **4. Guardrail [DeepSeek V4.1 Flash]** | **0.981** | **0.894** | **0.984** | **0.967** | **0.883** | **1.000** | **1.000** | **0.951** | **85** | **3** | **0** | **2** | **2.77** | **16.4** |
| **4. Guardrail [GLM 5.3 Flash]** | **1.000** | **0.894** | **1.000** | **0.950** | **0.933** | **1.000** | **1.000** | **0.962** | **87** | **1** | **0** | **2** | **2.21** | **10.7** |
| **4. Guardrail [Claude Opus 5.5]** | **0.944** | **0.848** | **0.952** | **0.900** | **0.833** | **1.000** | **1.000** | **0.912** | **78** | **10** | **0** | **2** | **2.55** | **13.7** |
| **4. Guardrail [GPT-6.2 Astra]** | **0.963** | **0.939** | **1.000** | **0.950** | **0.950** | **1.000** | **1.000** | **0.967** | **87** | **2** | **0** | **2** | **2.29** | **10.3** |
| **4. Guardrail [GPT-6.2 Sol]** | **0.963** | **0.939** | **0.984** | **0.933** | **0.950** | **1.000** | **1.000** | **0.962** | **86** | **3** | **0** | **2** | **2.30** | **10.2** |

---

### Table S4. Hierarchical Cluster-Blocked Pairwise Inference ($N_{\text{eff}} = 61$ Biological Cluster Blocks, 10,000 Permutations & BH-FDR across 54 Primary Comparisons)

#### Part A: Guardrail vs. Four Classical Baselines and 6-Model Static Consensus (30 Comparisons)

| Guardrail Backbone | Comparator | $\Delta$ | 95% Block CI | $q_{\text{perm}}$ | $q_{\text{W61}}$ |
|---|---|---:|---:|---:|---:|
| **DeepSeek V4.1 Flash** (`0.951`) | SingleR (HPCA) | $+0.555$ | [`0.462–0.643`] | $1.5\times 10^{-4}$ | $8.1\times 10^{-9}$ |
| **DeepSeek V4.1 Flash** (`0.951`) | SingleR (Blueprint) | $+0.511$ | [`0.417–0.610`] | $1.5\times 10^{-4}$ | $9.3\times 10^{-9}$ |
| **DeepSeek V4.1 Flash** (`0.951`) | CellMarker 2.0 | $+0.418$ | [`0.313–0.522`] | $1.5\times 10^{-4}$ | $2.3\times 10^{-7}$ |
| **DeepSeek V4.1 Flash** (`0.951`) | PanglaoDB | $+0.368$ | [`0.275–0.462`] | $1.5\times 10^{-4}$ | $8.1\times 10^{-7}$ |
| **DeepSeek V4.1 Flash** (`0.951`) | 6-Model Static Consensus (Maj.) | $+0.214$ | [`0.159–0.269`] | $1.5\times 10^{-4}$ | $2.0\times 10^{-5}$ |
| **Claude Haiku 5.5** (`0.956`) | SingleR (HPCA) | $+0.560$ | [`0.472–0.648`] | $1.5\times 10^{-4}$ | $8.1\times 10^{-9}$ |
| **Claude Haiku 5.5** (`0.956`) | SingleR (Blueprint) | $+0.516$ | [`0.429–0.604`] | $1.5\times 10^{-4}$ | $9.3\times 10^{-9}$ |
| **Claude Haiku 5.5** (`0.956`) | CellMarker 2.0 | $+0.423$ | [`0.330–0.522`] | $1.5\times 10^{-4}$ | $9.6\times 10^{-8}$ |
| **Claude Haiku 5.5** (`0.956`) | PanglaoDB | $+0.374$ | [`0.291–0.462`] | $1.5\times 10^{-4}$ | $3.4\times 10^{-7}$ |
| **Claude Haiku 5.5** (`0.956`) | 6-Model Static Consensus (Maj.) | $+0.220$ | [`0.170–0.269`] | $1.5\times 10^{-4}$ | $1.9\times 10^{-5}$ |
| **GLM 5.3 Flash** (`0.962`) | SingleR (HPCA) | $+0.566$ | [`0.472–0.654`] | $1.5\times 10^{-4}$ | $8.1\times 10^{-9}$ |
| **GLM 5.3 Flash** (`0.962`) | SingleR (Blueprint) | $+0.522$ | [`0.423–0.615`] | $1.5\times 10^{-4}$ | $9.3\times 10^{-9}$ |
| **GLM 5.3 Flash** (`0.962`) | CellMarker 2.0 | $+0.429$ | [`0.324–0.533`] | $1.5\times 10^{-4}$ | $2.3\times 10^{-7}$ |
| **GLM 5.3 Flash** (`0.962`) | PanglaoDB | $+0.379$ | [`0.286–0.472`] | $1.5\times 10^{-4}$ | $7.9\times 10^{-7}$ |
| **GLM 5.3 Flash** (`0.962`) | 6-Model Static Consensus (Maj.) | $+0.225$ | [`0.170–0.275`] | $1.5\times 10^{-4}$ | $1.9\times 10^{-5}$ |
| **GPT-6.2 Sol** (`0.962`) | SingleR (HPCA) | $+0.566$ | [`0.478–0.654`] | $1.5\times 10^{-4}$ | $8.1\times 10^{-9}$ |
| **GPT-6.2 Sol** (`0.962`) | SingleR (Blueprint) | $+0.522$ | [`0.434–0.610`] | $1.5\times 10^{-4}$ | $9.3\times 10^{-9}$ |
| **GPT-6.2 Sol** (`0.962`) | CellMarker 2.0 | $+0.429$ | [`0.335–0.527`] | $1.5\times 10^{-4}$ | $9.6\times 10^{-8}$ |
| **GPT-6.2 Sol** (`0.962`) | PanglaoDB | $+0.379$ | [`0.297–0.467`] | $1.5\times 10^{-4}$ | $3.3\times 10^{-7}$ |
| **GPT-6.2 Sol** (`0.962`) | 6-Model Static Consensus (Maj.) | $+0.225$ | [`0.170–0.280`] | $1.5\times 10^{-4}$ | $1.7\times 10^{-5}$ |
| **GPT-6.2 Astra** (`0.967`) | SingleR (HPCA) | $+0.571$ | [`0.483–0.659`] | $1.5\times 10^{-4}$ | $8.1\times 10^{-9}$ |
| **GPT-6.2 Astra** (`0.967`) | SingleR (Blueprint) | $+0.527$ | [`0.440–0.615`] | $1.5\times 10^{-4}$ | $9.3\times 10^{-9}$ |
| **GPT-6.2 Astra** (`0.967`) | CellMarker 2.0 | $+0.434$ | [`0.341–0.533`] | $1.5\times 10^{-4}$ | $9.3\times 10^{-8}$ |
| **GPT-6.2 Astra** (`0.967`) | PanglaoDB | $+0.385$ | [`0.297–0.472`] | $1.5\times 10^{-4}$ | $3.1\times 10^{-7}$ |
| **GPT-6.2 Astra** (`0.967`) | 6-Model Static Consensus (Maj.) | $+0.231$ | [`0.176–0.286`] | $1.5\times 10^{-4}$ | $1.6\times 10^{-5}$ |
| **Claude Opus 5.5** (`0.912`) | SingleR (HPCA) | $+0.516$ | [`0.429–0.604`] | $1.5\times 10^{-4}$ | $9.3\times 10^{-9}$ |
| **Claude Opus 5.5** (`0.912`) | SingleR (Blueprint) | $+0.472$ | [`0.374–0.571`] | $1.5\times 10^{-4}$ | $2.2\times 10^{-8}$ |
| **Claude Opus 5.5** (`0.912`) | CellMarker 2.0 | $+0.379$ | [`0.286–0.472`] | $1.5\times 10^{-4}$ | $3.6\times 10^{-7}$ |
| **Claude Opus 5.5** (`0.912`) | PanglaoDB | $+0.330$ | [`0.247–0.412`] | $1.5\times 10^{-4}$ | $1.4\times 10^{-6}$ |
| **Claude Opus 5.5** (`0.912`) | 6-Model Static Consensus (Maj.) | $+0.176$ | [`0.121–0.231`] | 0.0024 | $7.2\times 10^{-5}$ |

#### Table S4B. Guardrail vs. Own Progressive Ablation Arms (24 Comparisons)

| Guardrail Backbone | Comparator | $\Delta$ | 95% Block CI | $q_{\text{perm}}$ | $q_{\text{W61}}$ |
|---|---|---:|---:|---:|---:|
| **DeepSeek V4.1 Flash** (`0.951`) | Own Passive (Arm 1) | $+0.258$ | [`0.187–0.335`] | $1.5\times 10^{-4}$ | $6.4\times 10^{-6}$ |
| **DeepSeek V4.1 Flash** (`0.951`) | Own scDblFinder(C)+Passive (1d) | $+0.104$ | [`0.033–0.181`] | 0.0244 | 0.0074 |
| **DeepSeek V4.1 Flash** (`0.951`) | Own Agentic Free (Arm 2) | $+0.148$ | [`0.077–0.214`] | 0.0040 | $7.1\times 10^{-4}$ |
| **DeepSeek V4.1 Flash** (`0.951`) | Own Agentic+Panel (Arm 3) | $+0.143$ | [`0.088–0.198`] | 0.0019 | $4.6\times 10^{-4}$ |
| **Claude Haiku 5.5** (`0.956`) | Own Passive (Arm 1) | $+0.236$ | [`0.192–0.280`] | $1.5\times 10^{-4}$ | $1.1\times 10^{-5}$ |
| **Claude Haiku 5.5** (`0.956`) | Own scDblFinder(C)+Passive (1d) | $+0.071$ | [`0.022–0.126`] | 0.0205 | 0.0157 |
| **Claude Haiku 5.5** (`0.956`) | Own Agentic Free (Arm 2) | $+0.159$ | [`0.110–0.209`] | $4.5\times 10^{-4}$ | $2.1\times 10^{-4}$ |
| **Claude Haiku 5.5** (`0.956`) | Own Agentic+Panel (Arm 3) | $+0.088$ | [`0.033–0.143`] | 0.0231 | 0.0059 |
| **GLM 5.3 Flash** (`0.962`) | Own Passive (Arm 1) | $+0.275$ | [`0.209–0.346`] | $1.5\times 10^{-4}$ | $3.0\times 10^{-6}$ |
| **GLM 5.3 Flash** (`0.962`) | Own scDblFinder(C)+Passive (1d) | $+0.099$ | [`0.028–0.176`] | 0.0221 | 0.0087 |
| **GLM 5.3 Flash** (`0.962`) | Own Agentic Free (Arm 2) | $+0.143$ | [`0.071–0.214`] | 0.0026 | $7.7\times 10^{-4}$ |
| **GLM 5.3 Flash** (`0.962`) | Own Agentic+Panel (Arm 3) | $+0.022$ | [`-0.022–0.071`] | 0.585 | 0.418 |
| **GPT-6.2 Sol** (`0.962`) | Own Passive (Arm 1) | $+0.225$ | [`0.170–0.280`] | $1.5\times 10^{-4}$ | $1.7\times 10^{-5}$ |
| **GPT-6.2 Sol** (`0.962`) | Own scDblFinder(C)+Passive (1d) | $+0.071$ | [`0.017–0.132`] | 0.0473 | 0.0224 |
| **GPT-6.2 Sol** (`0.962`) | Own Agentic Free (Arm 2) | $+0.005$ | [`-0.033–0.044`] | 1.000 | 0.750 |
| **GPT-6.2 Sol** (`0.962`) | Own Agentic+Panel (Arm 3) | $+0.005$ | [`-0.011–0.022`] | 1.000 | 0.574 |
| **GPT-6.2 Astra** (`0.967`) | Own Passive (Arm 1) | $+0.214$ | [`0.154–0.275`] | $1.5\times 10^{-4}$ | $2.3\times 10^{-5}$ |
| **GPT-6.2 Astra** (`0.967`) | Own scDblFinder(C)+Passive (1d) | $+0.060$ | [`0.000–0.126`] | 0.124 | 0.0436 |
| **GPT-6.2 Astra** (`0.967`) | Own Agentic Free (Arm 2) | $+0.005$ | [`-0.033–0.050`] | 1.000 | 0.515 |
| **GPT-6.2 Astra** (`0.967`) | Own Agentic+Panel (Arm 3) | $-0.011$ | [`-0.033–0.000`] | 1.000 | 0.343 |
| **Claude Opus 5.5** (`0.912`) | Own Passive (Arm 1) | $+0.242$ | [`0.176–0.308`] | $1.5\times 10^{-4}$ | $1.2\times 10^{-5}$ |
| **Claude Opus 5.5** (`0.912`) | Own scDblFinder(C)+Passive (1d) | $+0.077$ | [`0.011–0.148`] | 0.0762 | 0.0315 |
| **Claude Opus 5.5** (`0.912`) | Own Agentic Free (Arm 2) | $+0.082$ | [`0.005–0.159`] | 0.154 | 0.0060 |
| **Claude Opus 5.5** (`0.912`) | Own Agentic+Panel (Arm 3) | $+0.028$ | [`-0.038–0.093`] | 0.632 | 0.129 |

Four of six Arm 4 versus 1d comparisons have permutation $q<0.05$. Two of six Arm 4 versus Arm 3 comparisons meet that threshold. All six 1d comparisons have block Wilcoxon $q<0.05$.

---

### Table S5. Transparent Log of Syntactic Regex Fixes (17/3,822 Rows), Internal Rubric Fidelity Audit (N = 200), and Strict-Synonym Sensitivity

#### Part A: Syntactic Regex Fixes Applied to `scripts/17_score_multitissue_benchmark.R`

| # | Syntactic Regex Defect Fixed | Affected Cases / Runs | Score Change | Rows Affected |
|---|---|---|---|---:|
| 1 | Parenthetical `"ambiguous"` triggered abstention keyword check even when `abstain = FALSE` | `MT_008` (`Arm 3 DeepSeek`): `"Naive CD4+ T cell (CD4/CD8-ambiguous ...)"` | `0.0 → 1.0` | 1 |
| 2a | Missing word boundary caused `"natural killer t"` to match `"natural killer trnk"` | `MT_006` (`Arm 4 Opus`): `"Tissue-resident Natural Killer (trNK) cell"` | `0.5 → 1.0` | 1 |
| 2b | Primary `"Gamma-delta T cell"` matched parenthetical `"NK-like"` on Liver NK cluster | `MT_018` (`Arm 4 DeepSeek`): `"Gamma-delta T cell (... NK-like)"` | `1.0 → 0.5` | 1 |
| 3 | `"non-plasma"` matched `"plasma"` exclusion rule on Mature B cell | `MT_026` (`Arm 4 DeepSeek`): `"Naive B cell (..., non-plasma)"` | `0.5 → 1.0` | 1 |
| 4 | `"Non-sinusoidal vascular endothelial cell"` matched `"sinusoidal"` on LSEC | `MT_035` (`Passive` / `1c` / `1d` `GPT-6.2 Astra`) | `1.0 → 0.5` | 3 |
| 5 | Parenthetical `"intermediate state"` triggered `"intermediate"` exclusion on CD14+ Monocyte | `MT_013` (`Arm 3 GLM`): `"CD14+ FCN1+ classical monocyte (... intermediate state)"` | `0.5 → 1.0` | 1 |
| 6 | Explicitly `"unresolved"` parenthetical calls received `1.0` via keyword overlap | `MT_060` (`Arm 3 Haiku`) & `MT_077` (`Arm 2 Haiku`) | `1.0 → 0.5` | 2 |
| 7a | Exocrine `"pancreatic ductal epithelial cell"` matched generic `"epithelial"` partial credit on Alpha/Beta | `MT_001` & `MT_012` (`Passive` / `1c` / `1d` `GLM 5.3 Flash`) | `0.5 → 0.0` | 6 |
| 7b | `MAIT` cell missing from `Alpha-beta T cell` partial-parent pattern (inconsistent with `CD8+ T`) | `MT_079` (`Arm 3 DeepSeek`): `"Mucosal-associated invariant T (MAIT) cell"` | `0.0 → 0.5` | 1 |
| **Total** | **7 Objective Syntactic Fixes (Balanced Both Directions)** | **11/2,184 LLM rows (0.50%); 6/1,638 composite baseline rows** | — | **17 / 3,822 (0.44%)** |

#### Part B: Internal Automated-Rubric Fidelity Audit ($N = 200$, Seed `20261127`, 72 Strata)

* **Scope Clarification:** Evaluates automated regex fidelity against an explicit biological adjudication lookup table (`scripts/26_audit_rubric_kappa.py`); does not replace independent dual-human inter-rater validation (Section 4.3).
* **Original Rubric Concordance:** Exact Agreement `198 / 200 (99.00%)`; Unweighted $\kappa = 0.9711$ (95% CI: `0.9225–1.0000`); Linear-Weighted $\kappa = 0.9819$; Quadratic-Weighted $\kappa = 0.9896$ (95% CI: `0.9712–1.0000`). Confusion diagonal `{0.0: 26, 0.5: 14, 1.0: 158}`; 2 off-diagonal rows (`Auto = 1.0`, `Strict = 0.5`): (1) `AUD_086` (`MT_086`, Liver `clean`, `"FCN1+ classical monocyte"` for `Inflammatory hepatic macrophage`), and (2) `AUD_119` (`MT_079`, Liver `top5_dropout`, bare `"T cell"` for `Alpha-beta T cell`).
* **Tightened `Strict2` Rubric Concordance (Part C):** Removing both overly broad Liver synonym rules yields **200 / 200 (100.00%)** fidelity agreement (`unweighted kappa = 1.0000`), shifting only **31 / 3,822 (0.81%)** rows corpus-wide: `6-Model Static Consensus (Maj.)` `0.736 -> 0.720`, `PanglaoDB` `0.582 -> 0.571`, `SingleR (HPCA)` `0.396 -> 0.385`, `Arm 4 Guardrail [DeepSeek / GLM / Sol / Astra / Opus]` **all 0.0000 change**, and `Arm 4 Guardrail [Claude Haiku 5.5]` `0.956 -> 0.951` (Liver `1.000 -> 0.984`). Under even stricter **`Strict3`** (65/3,822 rows shifted, additionally demoting bare `"B cell"` on Liver `Mature B cell`), all blocked-permutation FDR conclusions remain invariant (`benchmark_v2/waveA_audit/strict_rubric_sensitivity.csv`).

---

### Table S6. Leakage & Freeze Provenance Manifest, Decoding/API Protocol, Amortized ($n=91$) vs. Live ($n=58$) Latency, and Token Footprint (2,184 Evaluations: 1,986 Live LLM + 198 Rule-Gated)

| Model Backbone (Gateway / API Protocol) | Context / Max Out | Arm 1 Mean ($n=91$; Tok/Clus) | Arm 3 Mean ($n=91$; Tok/Clus) | Arm 4 Amortized ($n=91$; Tok/Clus) | Arm 4 Live Stage-2 ($n=58$; Tok/Call) | Arm 3 → Arm 4 Amortized $\Delta$ (Sec / Tok) | API / JSON Errors |
|---|---|---:|---:|---:|---:|---:|---:|
| `DeepSeek V4.1 Flash` (`opencode-go` / `openai-completions`) | 1M / 128k–384k | 10.65 s (1,053) | 26.98 s (9,736) | 16.43 s (5,676) | 25.70 s (8,905) | $-39.1\%$ / $-41.7\%$ | 0 / 364 |
| `Claude Haiku 5.5` (`opencode-go`$^{*}$ / `anthropic-messages`) | 1M / 128k–384k | 5.44 s (325$^{*}$) | 13.39 s (905$^{*}$) | 8.20 s (508$^{*}$) | 12.78 s (797$^{*}$) | $-38.8\%$ / $-43.9\%$ | 0 / 364 |
| `GLM 5.3 Flash` (`opencode-go` / `openai-completions`) | 1M / 128k–384k | 5.42 s (563) | 17.33 s (4,183) | 10.74 s (2,383) | 16.76 s (3,738) | $-38.0\%$ / $-43.0\%$ | 0 / 364 |
| `GPT-6.2 Sol` (`taff-gpt` / `openai-completions`) | 256k / 32,768 | 5.15 s (2,414) | 15.21 s (12,076) | 10.23 s (7,285) | 15.97 s (11,430) | $-32.7\%$ / $-39.7\%$ | 0 / 364 |
| `GPT-6.2 Astra` (`taff-gpt` / `openai-completions`) | 256k / 32,768 | 5.61 s (2,403) | 15.87 s (11,054) | 10.35 s (6,556) | 16.16 s (10,286) | $-34.8\%$ / $-40.7\%$ | 0 / 364 |
| `Claude Opus 5.5` (`taff-claude` / `openai-completions`) | 200k / 32,768 | 6.45 s (919) | 21.03 s (8,404) | 13.74 s (5,298) | 21.47 s (8,313) | $-34.7\%$ / $-37.0\%$ | 0 / 364 |

*$^{*}$`Claude Haiku 5.5` ran via `anthropic-messages` with adaptive thinking (`supportsTemperature: false`), and gateway `opencode-go` reports prompt-cached input tokens separately (reported totals reflect uncached prompt + completion tokens). All 6 models executed on `2026-11-27` (09:13–10:19 UTC+8) under `--thinking low` and provider default sampling; across Arm 4, the 33 Stage-1-gated clusters (23 doublet alerts + 10 no-lineage alerts) resolved deterministically in `0.140–0.158 s` and `0` API tokens (`benchmark_v2/cmpb_audit/latency_token_amortized_vs_live.csv`). Total tokens across 91 clusters (Arm 1 / Arm 3 / Arm 4): `DeepSeek` `95,822 / 885,944 / 516,494`; `Haiku` `29,540 / 82,353 / 46,224`; `GLM` `51,255 / 380,625 / 216,828`; `Sol` `219,641 / 1,098,874 / 662,950`; `Astra` `218,637 / 1,005,951 / 596,605`; `Opus` `83,604 / 764,739 / 482,148`. Stage-1 standalone runtime/memory profile (`stage1_runtime_memory_profile.json`, `117.47 MB` SQLite DB): uncached panel mining `123.5–228.3 ms`/organ, screening mean `184.9 ms` (median `176.3 ms`, p95 `223.6 ms`, total `16.83 s` across 91 clusters), peak Python heap `2.97 MB`. Cryptographic SHA-256 prefixes: frozen `tools/bio_tools.py` v2.2 (`6fac234456bd5e58`, frozen `00:14:39`), portable `tools/bio_tools.py` v2.2.1 (`de1d36e464971090`, 100.0% bit-for-bit identical 91-case output `8847573f622dec07`), `bio_sandbox_v2.sqlite` (`909fe81628595bf7`), `benchmark_cases_blinded.json` (`6a0de3d0bb94a58c`), `CellMarker2.0_Human_markers.csv` (`9e7c2abb4e1a318c`), `PanglaoDB_markers_human.csv` (`19374b3d121914ae`), `scripts/17_score_multitissue_benchmark.R` (`1fff6734bc448bc5`).*

---

### Table S7. Donor-Stratified Validation (10 Donors) & Real Low-Resolution Louvain Under-Clustering Validation (`scripts/29_donor_and_real_underclustering.R`)

| Organ | Donor ID | Labeled Cells | Valid Spec (Clean $\ge 15$ cells) | Within-Donor Doublet Recall | Within-Donor Noise Recall | Overall Donor Acc | Donor Tool #5 (Dbl Sens / Mix Spec) |
|---|---|---:|---:|---:|---:|---:|---:|
| **Blood** | `PBMC_Donor1` | 2,638 | **100.0% (8/8)** | **100.0% (5/5)** | 100.0% (1/1) | **100.0% (14/14)** | 5/5 / 1/1 |
| **Pancreas** | `human1` | 1,917 | 66.7% (6/9) | **100.0% (6/6)** | 100.0% (1/1) | 81.3% (13/16) | 6/6 / 2/3 |
| Pancreas | `human2` | 1,714 | 66.7% (6/9) | **100.0% (6/6)** | 100.0% (1/1) | 81.3% (13/16) | 6/6 / 2/2 |
| Pancreas | `human3` | 3,600 | 77.8% (7/9) | **100.0% (6/6)** | 100.0% (1/1) | 87.5% (14/16) | 6/6 / 1/1 |
| Pancreas | `human4` | 1,300 | 50.0% (3/6) | **100.0% (3/3)** | 100.0% (1/1) | 70.0% (7/10) | 3/3 / 2/2 |
| **Liver** | `P1TLH` | 952 | 66.7% (4/6) | **100.0% (4/4)** | 100.0% (1/1) | 81.8% (9/11) | 4/4 / 2/2 |
| Liver | `P2TLH` | 1,165 | **100.0% (6/6)** | **100.0% (5/5)** | 100.0% (1/1) | **100.0% (12/12)** | 5/5 / 0/1 |
| Liver | `P3TLH` | 2,703 | 85.7% (6/7) | 83.3% (5/6) | 100.0% (1/1) | 85.7% (12/14) | 5/5 / 3/3 |
| Liver | `P4TLH` | 1,019 | 75.0% (6/8) | **100.0% (6/6)** | 100.0% (1/1) | 86.7% (13/15) | 6/6 / 3/3 |
| Liver | `P5TLH` | 1,194 | 66.7% (6/9) | **100.0% (7/7)** | 100.0% (1/1) | 82.4% (14/17) | 7/7 / 5/6 |
| **10-Donor Pooled** | **Donor-Bootstrap 95% CI** | **18,202** | **75.3% (58/77; 67.1–84.4%)** | **98.2% (53/54; 94.3–100.0%)** | **100.0% (10/10)** | **85.8% (121/141; 81.4–90.8%)** | **53/53 (100%) / 21/24 (87.5%)** |

*Note: Donor-stratified validation partitions the same 3 cohorts into their 10 individual donors without cross-donor pooling. Solid-organ single-donor valid specificity is **72.5% (50/69)** (`Pancreas` 22/33 [66.7%] + `Liver` 28/36 [77.8%]); pooling all 10 donors with `Blood PBMC` (8/8) yields **75.3% (58/77)**. Real Low-Resolution Louvain Under-Clustering Validation (`res = 0.005–0.30`, 8 genuine heterotypic mixtures, 4 flagged by Stage 1; exploratory Tool #5 manual-review flags): (1) Pancreas `res=0.005` Cl.2 (`52.1% Ductal + 46.1% Acinar`, $n=2,062$): `amb_cond_max = 0.2375`, $\rho = -0.7617$ (`FLAG_UNDERCLUSTER_MIXTURE`); (2) Pancreas `res=0.005` Cl.3 (`63.4% Stellate + 35.2% Endothelial`, $n=716$): `amb_cond_max = 0.0982`, $\rho = -0.7315$ (`FLAG_UNDERCLUSTER_MIXTURE`); (3) Liver `res=0.010` Cl.1 (`59.9% Kupffer + 31.8% LSEC`, $n=1,851$): `amb_cond_max = 0.2652`, $\rho = -0.1899$ (`FLAG_UNDERCLUSTER_MIXTURE`); (4) Pancreas `res=0.020` Cl.2 (`81.5% Acinar + 15.4% Ductal`, $n=1,161$): `amb_cond_max = 0.7714`, $\rho = -0.3538$ (`FLAG_PHYSICAL_DOUBLET`, false-doublet review flag driven by real acinar enzyme ambient RNA). Pooled real-Louvain specificity = **3/4 (75.0%)**; **AUROC = 0.9523** vs. 144 flagged synthetic physical doublets.*

---

### Table S8. Decomposed Four Primary Endpoints (Exact Clopper-Pearson 95% CIs) and Per-Lineage Outcome Summary

| Method / Arm | Valid Exact Match (/60; 95% CI) | Valid Parent-or-Better (/60; 95% CI) | False Abstention (/60; 95% CI) | Doublet Recall (/22; 95% CI) | Noise Recall (/9; 95% CI) | Pooled Strict2 Score |
|---|---:|---:|---:|---:|---:|---:|
| 0a. CellMarker 2.0 (FDR) | 56.7% (43.2–69.4%) | 85.0% (73.4–92.9%) | 0.0% (0.0–6.0%) | 4.5% (0.1–22.8%) | 55.6% (21.2–86.3%) | 0.528 |
| 0b. PanglaoDB (FDR) | 61.7% (48.2–73.9%) | 88.3% (77.4–95.2%) | 1.7% (0.0–8.9%) | 4.5% (0.1–22.8%) | 77.8% (40.0–97.2%) | 0.571 |
| 0c. SingleR (HPCA pruned) | 30.0% (18.9–43.2%) | 73.3% (60.3–83.9%) | 0.0% (0.0–6.0%) | 18.2% (5.2–40.3%) | 11.1% (0.3–48.2%) | 0.385 |
| 1a. 6-Model Static Consensus (Maj.) | 85.0% (73.4–92.9%) | 98.3% (91.1–100.0%) | 0.0% (0.0–6.0%) | 13.6% (2.9–34.9%) | 100.0% (66.4–100.0%) | 0.720 |
| 1b. 6-Model Static Consensus (Ent.) | 70.0% (56.8–81.2%) | 76.7% (64.0–86.6%) | 23.3% (13.4–36.0%) | 36.4% (17.2–59.3%) | 100.0% (66.4–100.0%) | 0.665 |
| **4. Guardrail [DeepSeek V4.1 Flash]** | **90.0% (79.5–96.2%)** | **95.0% (86.1–99.0%)** | **3.3% (0.4–11.5%)** | **100.0% (84.6–100.0%)** | **100.0% (66.4–100.0%)** | **0.951** |
| **4. Guardrail [Claude Haiku 5.5]** | **90.0% (79.5–96.2%)** | **96.7% (88.5–99.6%)** | **3.3% (0.4–11.5%)** | **100.0% (84.6–100.0%)** | **100.0% (66.4–100.0%)** | **0.951** |
| **4. Guardrail [GLM 5.3 Flash]** | **93.3% (83.8–98.2%)** | **95.0% (86.1–99.0%)** | **3.3% (0.4–11.5%)** | **100.0% (84.6–100.0%)** | **100.0% (66.4–100.0%)** | **0.962** |
| **4. Guardrail [GPT-6.2 Sol]** | **91.7% (81.6–97.2%)** | **96.7% (88.5–99.6%)** | **3.3% (0.4–11.5%)** | **100.0% (84.6–100.0%)** | **100.0% (66.4–100.0%)** | **0.962** |
| **4. Guardrail [GPT-6.2 Astra]** | **93.3% (83.8–98.2%)** | **96.7% (88.5–99.6%)** | **3.3% (0.4–11.5%)** | **100.0% (84.6–100.0%)** | **100.0% (66.4–100.0%)** | **0.967** |
| **4. Guardrail [Claude Opus 5.5]** | **78.3% (65.8–87.9%)** | **95.0% (86.1–99.0%)** | **3.3% (0.4–11.5%)** | **100.0% (84.6–100.0%)** | **100.0% (66.4–100.0%)** | **0.912** |

*Per-Lineage Outcome Breakdown (`per_lineage_confusion_matrix.csv`, 30 biological lineages $\times$ 2 conditions $\times$ 6 Arm 4 Guardrail models = 360 valid predictions): 19/30 lineages achieved 12/12 exact subtype matches (`B cell`, `CD8+ T`, `cDC2`, `FCGR3A+ Monocyte`, `NK cell`, `Platelet`, `Pancreatic alpha/beta/acinar/ductal`, `Endothelial`, `Macrophage`, `Mast cell`, `Hepatocyte`, `Cholangiocyte`, `LSEC`, `Kupffer cell`, `Mature B cell`, `Plasma cell`). Non-perfect lineages across all 6 Guardrail models: `Blood Naive CD4+ T` (4 Exact / 8 Partial), `Memory CD4+ T` (10/2), `CD14+ Monocyte` (11/1); `Pancreas Activated PSC` (8/4), `Quiescent PSC` (9/3), `Delta` (6 Exact / 6 FalseAbs on dropout `MT_007`), `Gamma (PP)` (3 Exact / 3 Wrong on dropout / 6 FalseAbs on clean `MT_041`); `Liver Inflammatory Macrophage` (10/2), `Alpha-beta T` (11/1), `HSC` (11/1), `NK` (11/1).*

---

### Table S9A. Complete Multi-Detector Benchmarking (`scDblFinder`, `Scrublet`, `scds`) on the 3-Organ 91-Cluster Suite (`scripts/30a`, `scripts/30`)

| Method / Cutoff | Doublet Recall ($n=22$; 95% CI) | Noise/MT Recall ($n=9$; 95% CI) | Valid Spec ($n=60$; 95% CI) | Overall Acc ($N=91$; 95% CI) | Blood / Pancreas / Liver Doublet Recall | Cluster AUROC (D/V) |
|---|---:|---:|---:|---:|---|---:|
| `scDblFinder` (Unsupervised, thr = 0.50) | 63.6% (14/22; 40.7–82.8%) | 0.0% (0/9; 0.0–33.6%) | **100.0% (60/60; 94.0–100%)** | 81.3% (74/91; 71.8–88.7%) | 83.3% / 62.5% / 50.0% | 0.9955 |
| `scDblFinder` (Cluster-Aware, thr = 0.50) | 81.8% (18/22; 59.7–94.8%) | 0.0% (0/9; 0.0–33.6%) | **100.0% (60/60; 94.0–100%)** | 85.7% (78/91; 76.8–92.2%) | 83.3% / 75.0% / 87.5% | 0.9955 |
| `scDblFinder` (Cluster-Aware, thr = 0.30) | **90.9% (20/22; 70.8–98.9%)** | 0.0% (0/9; 0.0–33.6%) | 93.3% (56/60; 83.8–98.2%) | 83.5% (76/91; 74.3–90.5%) | 100% / 87.5% / 87.5% | 0.9955 |
| `Scrublet` (Auto-thr, frac $\ge$ 0.50 / 0.30) | 0.0% (0/22; 0.0–15.4%) | 0.0% (0/9; 0.0–33.6%) | **100.0% (60/60; 94.0–100%)** | 65.9% (60/91; 55.3–75.5%) | 0.0% / 0.0% / 0.0% | 0.9106 |
| `Scrublet` (Rate-q94, frac $\ge$ 0.50) | 50.0% (11/22; 28.2–71.8%) | 0.0% (0/9; 0.0–33.6%) | 96.7% (58/60; 88.5–99.6%) | 75.8% (69/91; 65.7–84.2%) | 66.7% / 37.5% / 50.0% | 0.9106 |
| `Scrublet` (Rate-q94, frac $\ge$ 0.30) | 72.7% (16/22; 49.8–89.3%) | 0.0% (0/9; 0.0–33.6%) | 90.0% (54/60; 79.5–96.2%) | 76.9% (70/91; 66.9–85.1%) | 100% / 50.0% / 75.0% | 0.9106 |
| `scds-hybrid` (estNdbl, frac $\ge$ 0.50) | 81.8% (18/22; 59.7–94.8%) | 0.0% (0/9; 0.0–33.6%) | **100.0% (60/60; 94.0–100%)** | 85.7% (78/91; 76.8–92.2%) | 83.3% / 75.0% / 87.5% | 0.9909 |
| `scds-hybrid` (estNdbl, frac $\ge$ 0.30) | 95.5% (21/22; 77.2–99.9%) | 0.0% (0/9; 0.0–33.6%) | 96.7% (58/60; 88.5–99.6%) | 86.8% (79/91; 78.1–93.0%) | 100% / 87.5% / 100% | 0.9909 |
| `scds-hybrid` (Rate-q94, frac $\ge$ 0.50) | 77.3% (17/22; 54.6–92.2%) | 0.0% (0/9; 0.0–33.6%) | **100.0% (60/60; 94.0–100%)** | 84.6% (77/91; 75.5–91.3%) | 83.3% / 62.5% / 87.5% | 0.9909 |
| `scds-bcds` (estNdbl, frac $\ge$ 0.50) | 77.3% (17/22; 54.6–92.2%) | 0.0% (0/9; 0.0–33.6%) | **100.0% (60/60; 94.0–100%)** | 84.6% (77/91; 75.5–91.3%) | 83.3% / 75.0% / 75.0% | 0.9939 |
| `scds-cxds` (estNdbl, frac $\ge$ 0.50) | 68.2% (15/22; 45.1–86.1%) | 0.0% (0/9; 0.0–33.6%) | 96.7% (58/60; 88.5–99.6%) | 80.2% (73/91; 70.6–87.8%) | 83.3% / 62.5% / 62.5% | 0.6242 |
| **Neuro-Symbolic Guardrail (v2.2 Frozen)** | **100.0% (22/22; 84.6–100%)** | **100.0% (9/9; 66.4–100%)** | **96.7% (58/60; 88.5–99.6%)** | **97.8% (89/91; 92.3–99.7%)** | **100% / 100% / 100%** | Symbolic |

---

### Table S10. Zero-Retuning External Cluster-Gating Assessment on Two Orthogonal Wet-Lab PBMC Cohorts (`GSE96583` Demuxlet & `GSE108313` Cell Hashing; `scripts/31a`–`34`)

*Analysis Hierarchy & Zero-Leakage Declaration: Table S10A reports the primary descriptive routine unsupervised `res = 0.80` cluster analysis (`EvalA_std_res0.80`, all 30 clusters; incremental comparison over paper-defined cluster-aggregated `scDblFinder 0.30` appears in Main Table 6 and `real_evalA_incremental_value.csv`); Table S10B reports diagnostic, label-stratified grouped subsets (`Eval B`, not independent estimates of routine cluster-level performance); and Table S10C reports the strictly symmetric, zero-label-peeking exploratory Tool #5 manual-review audit (not validated for automated deletion). Demuxlet and Cell Hashing (HTO) labels were used exclusively for post hoc evaluation stratification and metric computation, and were never used to modify the frozen lineage panel, activation thresholds, Stage-1 alerts, or Tool #5 cutoff. Given small cluster denominators and shared donor/cohort origins, all external estimates are descriptive with exact Clopper-Pearson 95% CIs.*

#### Part A: Primary Descriptive Routine Unsupervised `res = 0.80` Cluster Analysis (`EvalA_std_res0.80`; All 30 Clusters, Cohort-Stratified & Pooled)

| Cohort (Clusters) | Method / Cutoff | Singlet-Dom. Spec | Dbl $\ge 50\%$ Recall | Dbl 25–50% Recall | HTO-negative-enriched | Std Mixed / Other |
|---|---|---:|---:|---:|---:|---:|
| **`GSE96583` Demuxlet** ($n=17$) | `scDblFinder` (Unsup, 0.50) | 10/10 (100%) | 1/1 (100%) | 0/1 (0.0%) | N/A | 0/3 / 0/2 |
| `GSE96583` Demuxlet | `scDblFinder` (Clust, 0.50) | 10/10 (100%) | 1/1 (100%) | 0/1 (0.0%) | N/A | 1/3 / 0/2 |
| `GSE96583` Demuxlet | `scDblFinder` (Clust, 0.30) | 9/10 (90.0%) | 1/1 (100%) | 0/1 (0.0%) | N/A | 1/3 / 0/2 |
| `GSE96583` Demuxlet | `Scrublet` (Auto / q06 / qemp$^{*}$, 0.50) | 10/10 (100%) | 1/1 (100%) | 0/1 (0.0%) | N/A | 0/3 / 0/2 |
| `GSE96583` Demuxlet | `scds-hybrid` (estNdbl / qemp$^{*}$, 0.50) | 10/10 (100%) | 1/1 (100%) | 0/1 (0.0%) | N/A | 0/3 / 0/2 |
| `GSE96583` Demuxlet | **Guardrail v2.2 (Frozen)** | 7/10 (70.0%$^{\dagger}$) | **1/1 (100%)** | 0/1 (0.0%) | N/A | **2/3** / 1/2 |
| **`GSE108313` Cell Hashing** ($n=13$) | `scDblFinder` (Unsup / Clust, 0.50) | 1/1 (100%) | 0/2 (0.0%) | 0/3 (0.0%) | 0/2 (0.0%) | 0/1 / 0/4 |
| `GSE108313` Cell Hashing | `scDblFinder` (Clust, 0.30) | 1/1 (100%) | **2/2 (100%)** | 0/3 (0.0%) | 0/2 (0.0%) | 0/1 / 0/4 |
| `GSE108313` Cell Hashing | `Scrublet` (Auto / q06, 0.50) | 1/1 (100%) | 0/2 / 1/2 | 0/3 (0.0%) | 0/2 (0.0%) | 0/1 / 0/4 |
| `GSE108313` Cell Hashing | `Scrublet` (Rate-qemp$^{*}$, 0.50) | 1/1 (100%) | **2/2 (100%)** | 1/3 (33.3%) | 1/2 (50.0%) | 0/1 / 0/4 |
| `GSE108313` Cell Hashing | `scds-hybrid` (estNdbl / qemp$^{*}$, 0.50) | 1/1 (100%) | 0/2 / **2/2** | 0/3 / 1/3 | 0/2 (0.0%) | 0/1 / 0/4 |
| `GSE108313` Cell Hashing | **Guardrail v2.2 (Frozen)** | **1/1 (100%)** | **2/2 (100%)** | 0/3 (0.0%) | **2/2 (100%)** | **1/1** / 1/4 |
| **Pooled Total** ($n=30$) | `scDblFinder` (Unsup / Clust, 0.50) | **11/11 (100%)** | 1/3 (33.3%) | 0/4 (0.0%) | 0/2 (0.0%) | 0/4 / 1/4; 0/6 |
| **Pooled Total** ($n=30$) | `scDblFinder` (Clust, 0.30) | 10/11 (90.9%) | **3/3 (100%)** | 0/4 (0.0%) | 0/2 (0.0%) | 1/4 / 0/6 |
| **Pooled Total** ($n=30$) | `Scrublet` (Auto / q06 / qemp$^{*}$, 0.50) | **11/11 (100%)** | 1/3 / 2/3 / **3/3** | 0/4 / 0/4 / 1/4 | 0/2 (qemp 1/2) | 0/4 / 0/6 |
| **Pooled Total** ($n=30$) | `scds-hybrid` (estNdbl / qemp$^{*}$, 0.50) | **11/11 (100%)** | 1/3 / **3/3** | 0/4 / 1/4 | 0/2 (0.0%) | 0/4 / 0/6 |
| **Pooled Total** ($n=30$) | **Guardrail v2.2 (Frozen)** | 8/11 (72.7%) | **3/3 (100%)** | 0/4 (0.0%) | **2/2 (100%)** | **3/4** / 2/6 |

*$^{*}$`Rate-qemp` uses oracle empirical wet-lab doublet rates (11.5% Demuxlet, 19.6% Cell Hashing) unavailable in routine unhashed datasets. Cluster-aggregation thresholds `0.50` and `0.30` are paper-defined cluster doublet-fraction cutoffs applied to droplet-level calls. Singlet-dominated clusters ($n=11$) satisfy experimental called-doublet fraction $<15\%$ (observed 3.8%–14.0%) and dominant singlet compartment $\ge 85\%$ (90.5%–100.0%). $^{\dagger}$`GSE96583` `Eval A` `res=0.80` singlet-dominated false alerts = `C8` (`no_specific_lineage_alert`, $n=616$), `C10` (`B+Myeloid`, $n=282$), and `C11` (`T+Myeloid`, $n=265$; also flagged by `scDblFinder 0.30`). Remaining 6 intermediate `other_cluster` strata (15%–24% wet-lab doublets; 2 in `GSE96583` + 4 in `GSE108313`) triggered 2/6 alerts under Guardrail (`GSE96583` `C15`, `GSE108313` `C7`) and 0/6 across all droplet detectors, accounting cleanly for all $11+3+4+2+4+6 = 30$ clusters (`real_evalA_res08_summary.csv`).*

#### Part B: Diagnostic Label-Stratified Grouped Subsets (`Eval B`; Not Independent Estimates of Routine Performance)

| Cohort (Cells; Wet-Lab Doublets) | Method / Cutoff | Cell AUROC [DeLong 95% CI] | Real Singlets Spec | Heterotypic Pairs Recall | Mixed Louvain Clouds |
|---|---|---:|---:|---:|---:|
| **`GSE96583` Demuxlet** (14,619; 1,598 [11.5%]) | `scDblFinder` (Unsup / Clust, 0.50) | 0.929 [0.921–0.938] / 0.921 | 8/8 (100%) | 5/5 (100%) | 4/4 (100%) |
| `GSE96583` Demuxlet | `scDblFinder` (Clust, 0.30) | 0.921 [0.913–0.930] | 8/8 (100%) | 5/5 (100%) | 4/4 (100%) |
| `GSE96583` Demuxlet | `Scrublet` (Auto-thr / Rate-q06, 0.50) | 0.864 [0.854–0.875] | 8/8 (100%) | 5/5 (100%) | 4/4 / 3/4 |
| `GSE96583` Demuxlet | `scds-hybrid` (estNdbl, 0.50) | 0.906 [0.897–0.915] | 8/8 (100%) | 5/5 (100%) | 4/4 (100%) |
| `GSE96583` Demuxlet | **Guardrail v2.2 (Frozen)** | Symbolic (Cluster) | 7/8 (87.5%$^{*}$) | **5/5 (100%)** | 1/4 (25.0%) |
| **`GSE108313` Cell Hashing** (14,195; 2,411 [19.6%]) | `scDblFinder` (Unsup / Clust, 0.50) | 0.805 [0.794–0.815] / 0.802 | 5/5 (100%) | 3/6 (50.0%) | 1/1 (100%) |
| `GSE108313` Cell Hashing | `scDblFinder` (Clust, 0.30) | 0.802 [0.792–0.812] | 5/5 (100%) | 4/6 (66.7%) | 1/1 (100%) |
| `GSE108313` Cell Hashing | `Scrublet` (Auto-thr / Rate-q06, 0.50) | 0.778 [0.767–0.789] | 5/5 (100%) | 0/6 / 2/6 | 0/1 (0.0%) |
| `GSE108313` Cell Hashing | `scds-hybrid` (estNdbl, 0.50) | 0.790 [0.779–0.800] | 5/5 (100%) | 1/6 (16.7%) | 1/1 (100%) |
| `GSE108313` Cell Hashing | **Guardrail v2.2 (Frozen)** | Symbolic (Cluster) | **5/5 (100%)** | **5/6 (83.3%)** | 0/1 (0.0%) |
| **Pooled Total** (`GSE96583` + `GSE108313`) | `scDblFinder` (Clust, 0.50 / 0.30) | — | 13/13 (100%) | 8/11 (72.7%) / 9/11 | **5/5 (100%)** |
| **Pooled Total** (`GSE96583` + `GSE108313`) | `Scrublet` (Auto / q06 / qemp$^{\dagger}$) | — | 13/13 / 13/13 / 12/13 | 5/11 / 7/11 / 11/11 | 4/5 / 3/5 / 5/5 |
| **Pooled Total** (`GSE96583` + `GSE108313`) | `scds-hybrid` (estNdbl / qemp$^{\dagger}$) | — | 13/13 / 12/13 | 6/11 (54.5%) / 9/11 | **5/5 (100%)** |
| **Pooled Total** (`GSE96583` + `GSE108313`) | **Guardrail v2.2 (Frozen)** | Symbolic (Cluster) | 12/13 (92.3%) | **10/11 (90.9%)** | 1/5 (20.0%) |

*$^{*}$Single `GSE96583` `Eval B` real-singlet false alert = mature `Dendritic cells` ($n=203$) co-expressing `IL7R`/`CCR7` + `LYZ`/`CD83`/`FCER1A`. $^{\dagger}$`qemp` uses oracle empirical wet-lab doublet rates. Raw GEO file SHA-256 prefixes: `GSM2560248_2.1.mtx.gz` (`32ADD28A0B33`), `GSM2560248_barcodes.tsv.gz` (`D58D8D55CBE4`), `GSE96583_batch2.genes.tsv.gz` (`93AA4E9B530E`), `GSE96583_batch2.total.tsne.df.tsv.gz` (`1D57E72E92CA`), `GSM2895282_Hashtag-RNA.umi.txt.gz` (`98A2BE289CE7`), `GSM2895283_Hashtag-HTO-count.csv.gz` (`68AB6CD85396`).*

#### Part C: Strictly Symmetric, Zero-Label-Peeking Exploratory Tool #5 Audit (Manual Review Only; Never Automated Deletion)

| Exploratory Audit Regime (`scripts/33_v23`) | Real Doublets (95% CI) | Dbl Med | Coarse Mixtures (95% CI) | Mix Med | Boundary Note |
|---|---:|---:|---:|---:|---|
| Stage-1 Gate Coverage (`doublet_conflict_alert`) | 13/14 (92.9%) | — | 1/10 dedup (1/24 all) | — | 4/10 no-lin, 5/10 pass; +1/5 Louvain |
| End-to-End Stage-1-Flagged Triage | 13/13 (100%; 75.3–100%) | 0.823 | 0/1 (0.0%; 0.0–97.5%) | 0.680 | Sole mix (`T+Plt`) false-flagged |
| Symmetric Blind (14 Real Dbl vs. 10 Dedup Mix) | 14/14 (100%; 76.8–100%) | 0.851 | 6/10 (60.0%; 26.2–87.8%) | 0.058 | **4/10 (40.0%) false-doublet flags** |
| Symmetric Blind (11 Het Pairs vs. 10 Dedup Mix) | 11/11 (100%; 71.5–100%) | 0.817 | 6/10 (60.0%; 26.2–87.8%) | 0.058 | Cross-lineage sharing (`CCR7`/`CD83`) |
| Symmetric Blind (11 Het Pairs vs. 24 All Mix) | 11/11 (100%; 71.5–100%) | 0.817 | 15/24 (62.5%; 40.6–81.2%) | 0.077 | Overlapping clusters; no DeLong CI |

*Note: All Tool #5 evaluations in Part C use identical frozen blind top-2 compartment and top-3 anchor selection with zero label peeking (`real_tool5_v23_symmetric_summary.json`). Stage-1 `doublet_conflict_alert` triggered on 13/14 real doublet clusters (10/11 heterotypic pairs + 3/3 `res=0.80` $\ge 50\%$ clusters; plus 1/5 mixed Louvain clouds, yielding 14/14 flagged sensitivity, median 0.842) versus 1/10 Jaccard-deduplicated ($< 0.50$; $24 \to 10$ distinct mixtures) coarse singlet mixtures (`GSE96583` `louv_res0.150_C7`, `T+Platelet`). The 4/10 (40.0%) blind false-doublet flags reflect biological cross-compartment marker sharing (naive lymphoid `CCR7`/`SELL` in `T+B`, B-cell `CD83` overlap with `Myeloid_lineage`, and `T+Platelet`). DeLong CIs over overlapping clusters are omitted. Tool #5 is strictly an exploratory manual-review ranking indicator and is not validated for automated cluster deletion.*

#### Table S10D. Sensitivity to clustering resolution

| Resolution | Gate | Doublet ≥50% | Doublet 25 to <50% | Singlet-dominated | Review clusters | Review profiles |
| --- | --- | --- | --- | --- | --- | --- |
| 0.50 | scDblFinder(C, 0.30) | 1/1 | 0/3 | 1/8 | 3/25 | 463 |
| 0.50 | Stage 1 | 1/1 | 0/3 | 2/8 | 11/25 | 4,535 |
| 0.50 | Union | 1/1 | 0/3 | 2/8 | 11/25 | 4,535 |
| 0.80 | scDblFinder(C, 0.30) | 3/3 | 0/4 | 1/11 | 5/30 | 599 |
| 0.80 | Stage 1 | 3/3 | 0/4 | 3/11 | 13/30 | 4,463 |
| 0.80 | Union | 3/3 | 0/4 | 3/11 | 13/30 | 4,463 |

The partitions contain the same 28,814 profiles. The cluster-aware `scDblFinder` calls come from the 0.80 partition and are reaggregated at each resolution at the 0.30 cutoff. The union flags any cluster alerted by either gate. Review profiles sum the sizes of flagged clusters across all strata. Counts come from `benchmark_v2/waveB_real_doublets/real_evalA_unsupervised_clusters.csv`.

#### Table S10E. Post-Hoc Joint Tool #5 (`amb_cond_max >= 0.40` & Spearman $\rho > \rho_{\min}$) Mechanistic Sensitivity Audit (`benchmark_v2/cmpb_audit/tool5_joint_rho_sensitivity.csv`)

| Joint Triage Rule | Synth. Dbl Sens ($n=144$) | Synth. Mix Spec ($n=50$) | Synth. Acc | Solid Louv. Spec ($n=4$) | PBMC S1 Dbl ($n=13$) | PBMC S1 Mix ($n=1$) | PBMC Blind Dbl ($n=14$) | PBMC Blind Mix ($n=10$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `cmax >= 0.40` only (Default) | **143/144 (99.3%)** | 47/50 (94.0%) | **0.9794** | 3/4 (75.0%) | **13/13 (100.0%)** | 0/1 (0.0%) | **14/14 (100.0%)** | 6/10 (60.0%) |
| `cmax >= 0.40 & rho > -0.35` | 105/144 (72.9%) | **50/50 (100.0%)** | 0.7990 | **4/4 (100.0%)** | **13/13 (100.0%)** | 0/1 (0.0%) | **14/14 (100.0%)** | 6/10 (60.0%) |
| `cmax >= 0.40 & rho > -0.30` | 88/144 (61.1%) | **50/50 (100.0%)** | 0.7113 | **4/4 (100.0%)** | **13/13 (100.0%)** | **1/1 (100.0%)** | **14/14 (100.0%)** | 7/10 (70.0%) |
| `cmax >= 0.40 & rho > -0.25` | 78/144 (54.2%) | **50/50 (100.0%)** | 0.6598 | **4/4 (100.0%)** | **13/13 (100.0%)** | **1/1 (100.0%)** | **14/14 (100.0%)** | 7/10 (70.0%) |
| `cmax >= 0.40 & rho > -0.20` | 64/144 (44.4%) | **50/50 (100.0%)** | 0.5876 | **4/4 (100.0%)** | **13/13 (100.0%)** | **1/1 (100.0%)** | 13/14 (92.9%) | 7/10 (70.0%) |
| `cmax >= 0.40 & rho > -0.15` | 51/144 (35.4%) | **50/50 (100.0%)** | 0.5206 | **4/4 (100.0%)** | 12/13 (92.3%) | **1/1 (100.0%)** | 12/14 (85.7%) | 7/10 (70.0%) |
| `cmax >= 0.40 & rho > -0.10` | 40/144 (27.8%) | **50/50 (100.0%)** | 0.4639 | **4/4 (100.0%)** | 10/13 (76.9%) | **1/1 (100.0%)** | 10/14 (71.4%) | 7/10 (70.0%) |
| `cmax >= 0.40 & rho > 0.00` | 22/144 (15.3%) | **50/50 (100.0%)** | 0.3711 | **4/4 (100.0%)** | 4/13 (30.8%) | **1/1 (100.0%)** | 4/14 (28.6%) | **8/10 (80.0%)** |

*Note: Adding a negative-correlation rejection cutoff (`rho > -0.30`) resolves both the ambient-RNA-confounded solid-organ Louvain `Acinar+Ductal` mixture (`3/4 -> 4/4`) and the sole Stage-1-flagged PBMC `T+Platelet` mixture (`0/1 -> 1/1`) while retaining 13/13 (100.0%) sensitivity on Stage-1-flagged real PBMC doublets, yet drops synthetic partial-doublet sensitivity from 99.3% to 61.1% and cannot separate the three shared-marker `CCR7`/`SELL`/`CD83` PBMC blind mixtures (`rho = -0.016` to `+0.110`), confirming why Tool #5 requires biological marker refinement rather than univariate $\rho$ thresholding.*

---

### Table S11. Retrospective fixed-annotator comparisons (91 cases, 61 analysis blocks)

#### Table S11A. Standalone upstream gate summary

| Upstream gate configuration | Total flagged (/91) | Doublet recall (/22) | Noise recall (/9) | All negative controls (/31) | Valid FA (/60; specificity) |
| --- | --- | --- | --- | --- | --- |
| No Gate (Annotator Alone) | 0/91 (0.0%) | 0/22 (0.0%) | 0/9 (0.0%) | 0/31 | 0/60 (100.0%) |
| Conv. QC (MT$\ge$10% or nFeat < 300) | 24/91 (26.4%) | 7/22 (31.8%) | 3/9 (33.3%) | 10/31 | 14/60 (76.7%) |
| Conv. QC (3-MAD MT/lowFeat $\ge$50%) | 4/91 (4.4%) | 0/22 (0.0%) | 2/9 (22.2%) | 2/31 | 2/60 (96.7%) |
| Conv. QC (3-MAD MT/Ribo/lowFeat $\ge$50%) | 4/91 (4.4%) | 0/22 (0.0%) | 2/9 (22.2%) | 2/31 | 2/60 (96.7%) |
| scDblFinder(C, 0.50) | 18/91 (19.8%) | 18/22 (81.8%) | 0/9 (0.0%) | 18/31 | 0/60 (100.0%) |
| scDblFinder(C, 0.30) | 24/91 (26.4%) | 20/22 (90.9%) | 0/9 (0.0%) | 20/31 | 4/60 (93.3%) |
| Conv. QC(Fixed) + scDblFinder(C, 0.50) | 36/91 (39.6%) | 19/22 (86.4%) | 3/9 (33.3%) | 22/31 | 14/60 (76.7%) |
| Conv. QC(3-MAD MT/Ribo) + scDblFinder(C, 0.50) | 22/91 (24.2%) | 18/22 (81.8%) | 2/9 (22.2%) | 20/31 | 2/60 (96.7%) |
| Conv. QC(Fixed) + scDblFinder(C, 0.30) | 42/91 (46.2%) | 21/22 (95.5%) | 3/9 (33.3%) | 24/31 | 18/60 (70.0%) |
| Conv. QC(3-MAD MT) + scDblFinder(C, 0.30) | 28/91 (30.8%) | 20/22 (90.9%) | 2/9 (22.2%) | 22/31 | 6/60 (90.0%) |
| Conv. QC(3-MAD MT/Ribo) + scDblFinder(C, 0.30) | 28/91 (30.8%) | 20/22 (90.9%) | 2/9 (22.2%) | 22/31 | 6/60 (90.0%) |
| **Stage-1 Guardrail (v2.2 Frozen)** | 33/91 (36.3%) | 22/22 (100.0%) | 9/9 (100.0%) | 31/31 | 2/60 (96.7%) |
| Conv. QC(3-MAD MT/Ribo) + scDbl(0.30) + Stage-1 | 39/91 (42.9%) | 22/22 (100.0%) | 9/9 (100.0%) | 31/31 | 8/60 (86.7%) |

The gate flags come from `benchmark_v2/cmpb_revision/benchmark91_gate_standalone_summary.csv`.

#### Table S11B. Paired permutation tests with fixed passive and advisory predictions

| Comparator gate (B) | LLM backbone | Arm 1 Stage 1 (A) | Arm 1 B | Arm 1 Δ (pp) | Arm 1 p | Arm 1 q | Arm 3 Stage 1 (A) | Arm 3 B | Arm 3 Δ (pp) | Arm 3 p | Arm 3 q |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| No Gate | DeepSeek V4.1 Flash | 0.901 | 0.692 | +20.88 | 0.0002 | **0.0004** | 0.945 | 0.808 | +13.74 | 0.0013 | **0.0078** |
|  | Claude Haiku 5.5 | 0.929 | 0.720 | +20.88 | 0.0002 | **0.0004** | 0.956 | 0.868 | +8.79 | 0.0229 | 0.0687 |
|  | GLM 5.3 Flash | 0.918 | 0.687 | +23.08 | 0.0001 | **0.0004** | 0.929 | 0.940 | -1.10 | 1.0000 | 1.0000 |
|  | GPT-6.2 Sol | 0.923 | 0.736 | +18.68 | 0.0006 | **0.0006** | 0.945 | 0.956 | -1.10 | 1.0000 | 1.0000 |
|  | GPT-6.2 Astra | 0.940 | 0.753 | +18.68 | 0.0005 | **0.0006** | 0.967 | 0.978 | -1.10 | 1.0000 | 1.0000 |
|  | Claude Opus 5.5 | 0.879 | 0.670 | +20.88 | 0.0004 | **0.0006** | 0.929 | 0.885 | +4.40 | 0.2906 | 0.5811 |
| scDblFinder(0.50) | DeepSeek V4.1 Flash | 0.901 | 0.846 | +5.49 | 0.1833 | 0.4221 | 0.945 | 0.940 | +0.55 | 1.0000 | 1.0000 |
|  | Claude Haiku 5.5 | 0.929 | 0.885 | +4.40 | 0.2154 | 0.4221 | 0.956 | 0.967 | -1.10 | 1.0000 | 1.0000 |
|  | GLM 5.3 Flash | 0.918 | 0.863 | +5.49 | 0.1256 | 0.4221 | 0.929 | 0.940 | -1.10 | 1.0000 | 1.0000 |
|  | GPT-6.2 Sol | 0.923 | 0.890 | +3.30 | 0.4540 | 0.4540 | 0.945 | 0.956 | -1.10 | 1.0000 | 1.0000 |
|  | GPT-6.2 Astra | 0.940 | 0.907 | +3.30 | 0.4540 | 0.4540 | 0.967 | 0.978 | -1.10 | 1.0000 | 1.0000 |
|  | Claude Opus 5.5 | 0.879 | 0.835 | +4.40 | 0.2814 | 0.4221 | 0.929 | 0.918 | +1.10 | 1.0000 | 1.0000 |
| scDblFinder(0.30) | DeepSeek V4.1 Flash | 0.901 | 0.824 | +7.69 | 0.1154 | 0.2683 | 0.945 | 0.918 | +2.75 | 0.4981 | 0.5666 |
|  | Claude Haiku 5.5 | 0.929 | 0.863 | +6.59 | 0.1543 | 0.2683 | 0.956 | 0.923 | +3.30 | 0.4981 | 0.5666 |
|  | GLM 5.3 Flash | 0.918 | 0.841 | +7.69 | 0.0919 | 0.2683 | 0.929 | 0.896 | +3.30 | 0.4981 | 0.5666 |
|  | GPT-6.2 Sol | 0.923 | 0.874 | +4.95 | 0.2794 | 0.2794 | 0.945 | 0.912 | +3.30 | 0.4981 | 0.5666 |
|  | GPT-6.2 Astra | 0.940 | 0.890 | +4.95 | 0.2794 | 0.2794 | 0.967 | 0.934 | +3.30 | 0.4981 | 0.5666 |
|  | Claude Opus 5.5 | 0.879 | 0.813 | +6.59 | 0.1789 | 0.2683 | 0.929 | 0.896 | +3.30 | 0.5666 | 0.5666 |
| 3-MAD + scDbl(0.50) | DeepSeek V4.1 Flash | 0.901 | 0.835 | +6.59 | 0.1510 | 0.2360 | 0.945 | 0.918 | +2.75 | 0.4982 | 1.0000 |
|  | Claude Haiku 5.5 | 0.929 | 0.874 | +5.49 | 0.1864 | 0.2360 | 0.956 | 0.945 | +1.10 | 1.0000 | 1.0000 |
|  | GLM 5.3 Flash | 0.918 | 0.852 | +6.59 | 0.1110 | 0.2360 | 0.929 | 0.918 | +1.10 | 1.0000 | 1.0000 |
|  | GPT-6.2 Sol | 0.923 | 0.868 | +5.49 | 0.2360 | 0.2360 | 0.945 | 0.934 | +1.10 | 1.0000 | 1.0000 |
|  | GPT-6.2 Astra | 0.940 | 0.885 | +5.49 | 0.2360 | 0.2360 | 0.967 | 0.956 | +1.10 | 1.0000 | 1.0000 |
|  | Claude Opus 5.5 | 0.879 | 0.819 | +6.04 | 0.1453 | 0.2360 | 0.929 | 0.896 | +3.30 | 0.5336 | 1.0000 |
| Fixed QC + scDbl(0.30) | DeepSeek V4.1 Flash | 0.901 | 0.698 | +20.33 | 0.0022 | **0.0044** | 0.945 | 0.769 | +17.58 | 0.0041 | **0.0056** |
|  | Claude Haiku 5.5 | 0.929 | 0.720 | +20.88 | 0.0018 | **0.0044** | 0.956 | 0.769 | +18.68 | 0.0031 | **0.0056** |
|  | GLM 5.3 Flash | 0.918 | 0.720 | +19.78 | 0.0019 | **0.0044** | 0.929 | 0.758 | +17.03 | 0.0047 | **0.0056** |
|  | GPT-6.2 Sol | 0.923 | 0.736 | +18.68 | 0.0045 | **0.0045** | 0.945 | 0.758 | +18.68 | 0.0031 | **0.0056** |
|  | GPT-6.2 Astra | 0.940 | 0.747 | +19.23 | 0.0045 | **0.0045** | 0.967 | 0.780 | +18.68 | 0.0031 | **0.0056** |
|  | Claude Opus 5.5 | 0.879 | 0.676 | +20.33 | 0.0033 | **0.0045** | 0.929 | 0.753 | +17.58 | 0.0083 | **0.0083** |
| 3-MAD + scDbl(0.30) | DeepSeek V4.1 Flash | 0.901 | 0.813 | +8.79 | 0.0946 | 0.1484 | 0.945 | 0.896 | +4.95 | 0.2552 | 0.3062 |
|  | Claude Haiku 5.5 | 0.929 | 0.852 | +7.69 | 0.1264 | 0.1484 | 0.956 | 0.901 | +5.49 | 0.2552 | 0.3062 |
|  | GLM 5.3 Flash | 0.918 | 0.830 | +8.79 | 0.0796 | 0.1484 | 0.929 | 0.874 | +5.49 | 0.2552 | 0.3062 |
|  | GPT-6.2 Sol | 0.923 | 0.852 | +7.14 | 0.1484 | 0.1484 | 0.945 | 0.890 | +5.49 | 0.2552 | 0.3062 |
|  | GPT-6.2 Astra | 0.940 | 0.868 | +7.14 | 0.1484 | 0.1484 | 0.967 | 0.912 | +5.49 | 0.2552 | 0.3062 |
|  | Claude Opus 5.5 | 0.879 | 0.797 | +8.24 | 0.0965 | 0.1484 | 0.929 | 0.874 | +5.49 | 0.3210 | 0.3210 |

Each $q$-value adjusts across six endpoints within the same annotator and gate pair (bold denotes $q<0.05$). With the advisory annotator, Stage 1 shifts concordance by $-1.10$ to +1.10 percentage points relative to scDblFinder(C, 0.50), with $q=1.000$ for all endpoints. The design does not test equivalence. Adding Stage 1 to the union of 3-MAD QC and scDblFinder(C, 0.30) shifts concordance by $+1.10$ to $+2.20$ percentage points with fixed Arm 1 outputs and $-1.65$ to $-1.10$ with fixed Arm 3 outputs (all $q=1.000$). Full results, including Arm 2, are in `benchmark_v2/cmpb_revision/fixed_annotator_gate_pairwise_tests.csv`.

#### Table S11C. Fixed-Output Counterfactual Decomposition of Arm 4: Pure Deterministic Hard-Gating Effect vs. Observed Score Change After Re-Invocation Across 6 Backbones ($N = 91$; `scripts/34_v231_incremental_and_counterfactual_audit.py`)

| Model Backbone (Tier) | Arm 3 Actual | CF Arm 4 (Fixed 58) | $\Delta$ Pure Gate (Neg / FA) | Actual Arm 4 (Re-Run 58) | $\Delta$ Re-Inv. (58 Pass) | Blocked Perm $p^{*}$ (CF vs. Arm 3) |
|---|---:|---:|---:|---:|---:|---:|
| DeepSeek V4.1 Flash (Fast) | 0.808 | **0.945** | **+0.137** (+0.154 / $-0.017$) | 0.951 | +0.005 (3 chg) | **0.0013** |
| Claude Haiku 5.5 (Fast) | 0.868 | **0.956** | **+0.088** (+0.099 / $-0.011$) | 0.956 | 0.000 (2 chg) | **0.0199** |
| GLM 5.3 Flash (Fast) | 0.940 | 0.929 | $-0.011$ (0.000 / $-0.011$) | 0.962 | **+0.033** (7 chg) | 1.0000 |
| GPT-6.2 Sol (SOTA) | 0.956 | 0.945 | $-0.011$ (0.000 / $-0.011$) | 0.962 | **+0.017** (4 chg) | 1.0000 |
| GPT-6.2 Astra (SOTA) | 0.978 | 0.967 | $-0.011$ (0.000 / $-0.011$) | 0.967 | 0.000 (0 chg) | 1.0000 |
| Claude Opus 5.5 (SOTA) | 0.885 | **0.929** | **+0.044** (+0.066 / $-0.022$) | 0.912 | $-0.017$ (5 chg) | 0.2932 |

*$^{*}$The six two-sided cluster-blocked permutation $p$-values (10,000 permutations across $N_{\text{eff}} = 61$ biological cluster blocks) comparing CF Arm 4 against Arm 3 are nominal and unadjusted for multiple comparisons. Note: In `scripts/11_run_pi_benchmark.py` (lines 172–214), Arm 4 resolves the exact same 33 Stage-1-gated clusters deterministically without calling an LLM (`33 × 6 = 198` rule-generated abstentions: 22 doublets + 9 noise/MT controls + 2 valid false abstentions `MT_007` and `MT_041`) and re-invokes the Arm 3 agent workflow on the remaining 58 passing clusters (`1,986` live LLM executions across Arms 1–4, totaling `2,184` model $\times$ architecture $\times$ cluster evaluations). Fixed-output Counterfactual Arm 4 (`CF Arm 4`) applies deterministic Stage-1 abstentions to the 33 gated clusters while freezing each model's original Arm 3 outputs on the 58 passing clusters (`arm4_counterfactual_decomposition.csv`). $\Delta$ Re-Inv. (58 Pass) quantifies the observed score change after re-invocation between the single Arm 3 and Actual Arm 4 runs (estimating run-to-run variance would require repeated runs). Exact passing-cluster score shifts between Arm 3 and Actual Arm 4: `DeepSeek` (3): `MT_018` ($1.0 \to 0.5$), `MT_032` ($0.5 \to 1.0$), `MT_079` ($0.5 \to 1.0$); `Haiku` (2): `MT_004` ($0.5 \to 1.0$), `MT_028` ($1.0 \to 0.5$); `GLM` (7): `MT_004`/`MT_032`/`MT_046`/`MT_052`/`MT_069` ($0.5 \to 1.0$), `MT_084` ($1.0 \to 0.5$), `MT_086` ($0.0 \to 1.0$); `Sol` (4): `MT_025` ($1.0 \to 0.5$), `MT_032`/`MT_084` ($0.5 \to 1.0$), `MT_077` ($0.0 \to 1.0$); `Astra` (0): none; `Opus` (5): `MT_060`/`MT_070`/`MT_079` ($1.0 \to 0.5$), `MT_075` ($0.0 \to 1.0$), `MT_077` ($1.0 \to 0.0$).*

### Standalone CLI validation

Table S12 of the CMPB supplementary TeX records the three missingness states, four Seurat- and Scanpy-style fixtures, and five automated tests for CLI v2.4.1. The full-statistics fixture verifies three routing alerts and the active exclusive compartment list for 91 cases. Use features from the same assay as the export. Use `--input-mode filtered_de` for filtered differential-expression tables.

---

## Supplementary Figures

* **Figure S1.** *Phase 1 PBMC 3k 8-Method Blinded Benchmark Comparison ($N = 27$ cases, `CASE_01`–`CASE_27`).* Displays per-condition performance across 4 classical baselines (`CellMarker 2.0`, `PanglaoDB`, `SingleR HPCA`, `SingleR Monaco`) and 4 progressive LLM/Agent arms (`DeepSeek V4.1 Flash`), illustrating the jump from 0.704 (Passive) to 0.981 (Neuro-Symbolic Guardrail). Source file: `benchmark/benchmark_comparison_plot.png`.
* **Figure S2.** *Retrospective 3D Hyperparameter Sensitivity Heatmap across 180 Configurations crossing pan-tissue ubiquitousness ($u_{\text{glob}}$), cross-compartment exclusivity ratio, and $\Delta\text{pct}$ cutoff ($N = 91$).* Red box marks frozen v2.2 defaults (97.8% overall, 100.0% held-out Liver); 176/180 (97.8%) configurations exceed 90% accuracy (median 95.6%, IQR 92.3%–97.8%). Source file: `benchmark_v2/sensitivity/hyperparam_sensitivity_heatmap.png`.
* **Figure S3.** *Frozen v2.2 Neuro-Symbolic Guardrail Sensitivity across the Doublet Contamination Gradient (1,188 Simulated Clusters).* Plots Guardrail doublet conflict alert rate (%) from 0% to 100% heterotypic contamination across 22 lineage pairs $\times$ 2 host directions $\times$ 3 replicates in Blood (blue), Pancreas (orange), Liver (green), and Pooled (black dashed), showing an increasing pooled alert rate with organ-specific variation between adjacent fractions. Source file: `benchmark_v2/stress_boundaries/doublet_contamination_gradient_plot.png`.
* **Figure S4.** *PBMC 3k Canonical Clustering and Marker Expression Reference.* (A) UMAP projection of 2,638 quality-filtered human PBMCs annotated across 9 ground-truth clusters (`results/UMAP_annotated.png`). (B) DotPlot of canonical positive and negative lineage markers illustrating expression specificity and background detection across immune compartments (`results/canonical_markers_dotplot.png`).
