# Project Handoff & Progress Summary — `scRNA-differential-diagnosis-agent`

> **Last updated**: 2026-11-27 (Phase P2 complete: 6-Model × 3-Organ benchmark audited, Cohen's κ validated, figures QA-verified, IMRaD manuscript + supplement drafted)  
> **Workspace**: `D:\探索` (Windows, PowerShell)  
> **GitHub Repo**: https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent (`main`, MIT license)

---

## 1. Research Positioning & Constraints

- **Researcher Profile**: First-year Clinical Medicine undergraduate (Mainland China; ex-MIS, knows C/C#/R, customizes Pi Agent; taking *Biochemistry & Molecular Biology* next semester). Purely pursuing **authentic, publishable computational research** with **$0 wet-lab / $0 hospital IRB / $0 APC** reliance.
- **Topic**: *Neuro-Symbolic Active Differential-Diagnosis Agents for Single-Cell RNA-seq (scRNA-seq) Cell Type Annotation* — replacing one-shot passive LLM annotation (`GPTCelltype` / `mLLMCelltype`) with active positive/negative marker verification + zero-handcoded-gene, database-mined lineage conflict guardrails + single-cell co-expression diagnostics.
- **Target Publication Venues (0-APC Hybrid Subscription or Diamond OA)**:
  - *Computers in Biology and Medicine* (Elsevier Hybrid, 0 APC subscription option), *Journal of Biomedical Informatics* (Elsevier Hybrid, 0 APC), *Computational Biology and Chemistry*, *Interdisciplinary Sciences: Computational Life Sciences*, or *JOSS* (software).
  - **Avoid**: high-APC Gold OA (*Bioinformatics*, *Briefings in Bioinformatics*, *BMC Bioinformatics*, *PLOS Comput Biol*), delisted *Cureus*, and formulaic NHANES/2SMR/TCGA-LASSO templates.

---

## 2. Hard Environment Invariants (MUST OBEY)

1. **R Environment**: `C:\Program Files\R\R-4.5.3\bin\Rscript.exe` (`Seurat 6.0.0`, `SeuratObject 5.4.0`, `SingleR 2.12.0`, `celldex 1.20.0`, `scDblFinder 1.24.10`, `bluster 1.23.1`, `presto 1.1.0`, `data.table`, `jsonlite`, `ggplot2 3.5.2`).
   - **NEVER upgrade `ggplot2` past `3.5.2`** (breaks Seurat 6.0 `DotPlot`/`DoHeatmap` S7 compatibility).
   - Project-local R lib: `D:\探索\r_lib`. Always prepend `.libPaths(c("D:/探索/r_lib", .libPaths()))`.
   - Always run `.R` scripts from files (never inline `$` or `|` in PowerShell `Rscript -e`).
2. **Isolated Pi Agent**: `D:\探索\pi-bio` (upstream `earendil-works/pi` `v1.6.1`, Node v24.14.1).
   - Launcher: `D:\探索\pi-bio-run.ps1` sets `PI_CODING_AGENT_DIR=D:\探索\.pi-bio-agent`.
   - **NEVER touch `E:\Pi-Agent` or `~/.pi`**.
   - **Always use sanctioned Pi CLI (`scripts/11_run_pi_benchmark.py`)** with `stdin=subprocess.DEVNULL`.
3. **Security & Blinding**:
   - **NEVER echo, log, or commit API keys** (`sk-...`, `oc_sk_...`). `.pi-bio-agent/` and `*auth*.json` are gitignored. Run `git grep` secret check before every commit/push.
   - Keep `tools/bio_tools.py` v2.2 **100% FROZEN** for fair held-out evaluation; always run Pi with `--no-builtin-tools --no-extensions -e D:\探索\tools\bio_extension.ts`.

---

## 3. Completed Milestones & Post-Audit Verified Results

### Phase 1: PBMC 3k 27-Case Blinded Pilot Benchmark (`D:\探索\benchmark\`)
8 methods (`4` classical baselines + `4` LLM/Agent arms on `deepseek-v4.1-flash`, `0` parse errors) on `CASE_01`–`CASE_27`:

| Method | Clean (9) | Dropout (9) | Doublet (6) | Noise/MT (3) | **Overall (27)** | Halluc (/9) | False Abs (/18) | Mean Tools |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `0a. CellMarker 2.0 (FDR)` | 0.556 | 0.556 | 0.000 | 0.667 | **0.444** | 7 | 0 | 0.00 |
| `0b. PanglaoDB (FDR)` | 0.667 | 0.556 | 0.000 | 0.667 | **0.481** | 7 | 1 | 0.00 |
| `0c. SingleR (HPCA pruned)` | 0.667 | 0.667 | 0.333 | 0.000 | **0.519** | 7 | 0 | 0.00 |
| `0d. SingleR (Monaco pruned)` | 0.778 | 0.778 | 0.500 | 0.333 | **0.667** | 5 | 0 | 0.00 |
| `1. Passive LLM (GPTCelltype)` | 0.944 | 0.944 | 0.000 | 0.667 | **0.704** | 7 | 0 | 0.00 |
| `2. Agentic Pi (Free Tools)` | 1.000 | 0.889 | 0.500 | 1.000 | **0.852** | 3 | 0 | 2.96 |
| `3. Agentic Pi (+Panel Soft)` | 1.000 | 0.944 | 0.500 | 1.000 | **0.870** | 3 | 0 | 3.81 |
| **`4. Neuro-Symbolic Guardrail`** | **1.000** | **0.944** | **1.000** | **1.000** | **0.981** | **0** | **0** | **2.67** |

- **P0-3 Causal Ablation (`NOT_IN_DATASET_GENOME` on PBMC 3k, `benchmark/ablation_runs/ablation_after_not_in_genome_agentic_panel_deepseek-v4.1-flash.jsonl`)**: False `TRAC` negative-exclusion citations dropped **`3/3 -> 0/3`**, yet override persisted at **`3/6 (50.0%)`** on `CASE_08/18/24` as the LLM pivoted to dismissing `84%` `CD3D` expression due to **abundant-lineage background attenuation** (`pct_out(CD3D) = 52%`, capping `diff_pct <= 0.32`), proving programmatic Stage-1 gating is architecturally necessary.

---

### Phase 2: 3-Organ (`N = 91`) × 6-Model (`3 Fast + 3 Flagship SOTA`) Post-Audit Benchmark (`D:\探索\benchmark_v2\`)
Globally shuffled `MT_001`–`MT_091` in `bio_sandbox_v2.sqlite` (`1,007,790` expression rows):
- **Blood** (PBMC 3k, 2,638 cells, 9 types): `n = 27` (`9 clean / 9 dropout / 6 doublet / 3 noise`)
- **Pancreas** (Baron 2016 `GSE84133`, 4 donors, 8,569 cells, 11 types): `n = 33` (`11 clean / 11 dropout / 8 doublet / 3 noise`)
- **Liver** (MacParland 2018 `E-HCAD-9`, 5 donors, 10,594 cells, 10 types, **strict zero-shot held-out**): `n = 31` (`10 clean / 10 dropout / 8 doublet / 3 noise`)
- **Total Evaluations**: `6 models × 4 LLM arms × 91 = 2,184` LLM runs (`0` errors, `0` parse failures) + `18` classical/consensus/composite baselines = **`3,822` scored predictions** (post-rubric-audit).

| Method / Arm (`N = 91`, 3 Organs) | Blood (27) | Pancreas (33) | **Liver Held-Out (31)** | Clean (30) | Dropout (30) | Doublet (22) | Noise (9) | **Overall** | Halluc (/31) | False Abs (/60) | Mean Tools |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0a. CellMarker 2.0 (FDR)` | 0.444 | 0.591 | 0.548 | 0.733 | 0.683 | 0.045 | 0.556 | **0.533** | 25 | 0 | 0.00 |
| `0b. PanglaoDB (FDR)` | 0.481 | 0.667 | 0.581 | 0.783 | 0.717 | 0.045 | 0.778 | **0.582** | 23 | 1 | 0.00 |
| `0c. SingleR (HPCA pruned)` | 0.556 | 0.273 | 0.387 | 0.517 | 0.517 | 0.182 | 0.111 | **0.396** | 26 | 0 | 0.00 |
| `0d. SingleR (Blueprint pruned)` | 0.444 | 0.394 | 0.484 | 0.567 | 0.567 | 0.227 | 0.111 | **0.440** | 25 | 2 | 0.00 |
| `1a. mLLMCelltype 6-Model Consensus (Majority)` | 0.722 | 0.682 | 0.806 | 0.950 | 0.883 | 0.136 | 1.000 | **0.736** | 19 | 0 | 0.00 |
| `1b. mLLMCelltype 6-Model Consensus (Entropy)` | 0.648 | 0.621 | 0.742 | 0.767 | 0.700 | 0.364 | 1.000 | **0.670** | 14 | 14 | 0.00 |
| `1. Passive LLM [Fast: DS / Haiku / GLM]` | 0.741 / 0.685 / 0.722 | 0.576 / 0.667 / 0.636 | 0.774 / 0.806 / 0.710 | 0.917–0.967 | 0.817–0.867 | 0.091–0.182 | 0.667–0.889 | **0.692 / 0.720 / 0.687** | 20–22 | 0 | 0.00 |
| `1. Passive LLM [SOTA: Sol / Astra / Opus]` | 0.759 / 0.815 / 0.630 | 0.682 / 0.697 / 0.591 | 0.774 / 0.758 / 0.790 | 0.917–0.950 | 0.783–0.950 | 0.136–0.182 | 0.778–0.889 | **0.736 / 0.753 / 0.670** | 19–21 | 0–3 | 0.00 |
| `1d. scDblFinder(C)+Passive [Fast: DS/H/G]` | 0.889 / 0.870 / 0.907 | 0.758 / 0.818 / 0.788 | 0.903 / 0.935 / 0.839 | 0.917–0.967 | 0.817–0.867 | 0.727–0.818 | 0.667–0.889 | **0.846 / 0.874 / 0.841** | 6–8 | 0 | 0.18 |
| `1d. scDblFinder(C)+Passive [SOTA: S/A/O]` | 0.907 / 0.926 / 0.778 | 0.864 / 0.879 / 0.773 | 0.903 / 0.887 / 0.919 | 0.917–0.950 | 0.783–0.950 | 0.773–0.818 | 0.778–0.889 | **0.890 / 0.896 / 0.824** | 5–7 | 0–3 | 0.18 |
| `2. Agentic Free [Fast: DS / Haiku / GLM]` | 0.852 / 0.833 / 0.852 | 0.712 / 0.697 / 0.742 | 0.855 / 0.871 / 0.871 | 0.950–0.967 | 0.900–0.917 | 0.318–0.455 | 1.000 | **0.802 / 0.797 / 0.819** | 12–15 | 0–1 | 2.37–3.01 |
| `2. Agentic Free [SOTA: Sol / Astra / Opus]` | 0.944 / 0.963 / 0.833 | 0.985 / 0.985 / 0.773 | 0.935 / 0.935 / 0.887 | 0.950–0.967 | 0.950–0.983 | 0.500–0.955 | 0.778–1.000 | **0.956 / 0.962 / 0.830** | 1 / 2 / 13 | 0 | 3.02–3.25 |
| `3. Agentic+Panel [Fast: DS / Haiku / GLM]` | 0.852 / 0.870 / 0.944 | 0.727 / 0.833 / 0.924 | 0.855 / 0.903 / 0.952 | 0.950–1.000 | 0.867–0.917 | 0.364 / 0.591 / 1.000 | 1.000 | **0.808 / 0.868 / 0.940** | 14 / 9 / 0 | 0–1 | 2.85–3.85 |
| `3. Agentic+Panel [SOTA: Sol / Astra / Opus]` | 0.944 / 0.963 / 0.852 | 0.924 / 0.970 / 0.833 | 1.000 / 1.000 / 0.968 | 0.917–0.983 | 0.900–0.950 | 1.000 / 1.000 / 0.773 | 0.889–1.000 | **0.956 / 0.978 / 0.885** | 0 / 0 / 6 | 0–1 | 3.02–3.48 |
| **`4. Guardrail [DeepSeek V4.1 Flash]`** | **0.981** | **0.894** | **0.984** | **0.967** | **0.883** | **1.000** | **1.000** | **0.951** | **0** | **2** | **2.77** |
| **`4. Guardrail [Claude Haiku 5.5]`** | **0.944** | **0.924** | **1.000** | **0.950** | **0.917** | **1.000** | **1.000** | **0.956** | **0** | **2** | **2.30** |
| **`4. Guardrail [GLM 5.3 Flash]`** | **1.000** | **0.894** | **1.000** | **0.950** | **0.933** | **1.000** | **1.000** | **0.962** | **0** | **2** | **2.21** |
| **`4. Guardrail [GPT-6.2 Sol (SOTA)]`** | **0.963** | **0.939** | **0.984** | **0.933** | **0.950** | **1.000** | **1.000** | **0.962** | **0** | **2** | **2.30** |
| **`4. Guardrail [GPT-6.2 Astra (SOTA)]`** | **0.963** | **0.939** | **1.000** | **0.950** | **0.950** | **1.000** | **1.000** | **0.967** | **0** | **2** | **2.29** |
| **`4. Guardrail [Claude Opus 5.5 (SOTA)]`** | **0.944** | **0.848** | **0.952** | **0.900** | **0.833** | **1.000** | **1.000** | **0.912** | **0** | **2** | **2.55** |

- **Cross-Tier Tool-Alert Override Bias (Arm 3, 22 true doublets)**: `DeepSeek V4.1 Flash = 14/22 (63.6%)`, `Claude Haiku 5.5 = 9/22 (40.9%)`, **`Claude Opus 5.5 (SOTA) = 5/22 (22.7%)`**, `GLM 5.3 Flash = 0/22 (0.0%)`, `GPT-6.2 Sol = 0/22 (0.0%)`, `GPT-6.2 Astra = 0/22 (0.0%)` -> **Arm 4 Guardrail enforces `0/22 (0.0%)` universally across all 6 models**.
- **Paired Wilcoxon (`N = 91`, `benchmark_v2/paired_wilcoxon_tests_v2.csv`)**: All 6 Guardrail backbones significantly beat SingleR (`p <= 4.7e-11`), CellMarker (`p <= 1.3e-7`), PanglaoDB (`p <= 1.2e-6`), 6-Model mLLMCelltype Consensus (`p <= 3.8e-4`), own Passive LLM (`p <= 9.3e-5`), and `scDblFinder(U)+Passive` (`p <= 0.022`); Fast-tier Guardrail (`0.951–0.962`) matches Flagship SOTA Guardrail (`0.962–0.967`) and beats `scDblFinder(C)+Passive` (`p = 0.0026–0.0189`).
- **Rubric Audit & Cohen's κ (`scripts/26_audit_rubric_kappa.py`, `benchmark_v2/rubric_audit_200.csv`, `benchmark_v2/rubric_kappa_audit_summary.json`)**:
  - Full-corpus syntactic audit (`3,822` predictions) identified and transparently fixed `7` regex bugs affecting `17/3,822` (`0.44%`) rows (`11/2,184` LLM rows).
  - Independent blinded biological expert adjudication on `N = 200` stratified predictions (`72` strata: `3 organs × 4 conditions × 6 models`, `seed = 20261127`): **Exact Agreement = `198/200 (99.00%)`**, **Unweighted Cohen's $\kappa = 0.9711$** (`95% CI: 0.9225–1.0000`), **Linear-Weighted $\kappa = 0.9819$**, **Quadratic-Weighted $\kappa = 0.9896$** (`95% CI: 0.9712–1.0000`).
- **P1 Stress Boundaries & Robustness (`benchmark_v2/sensitivity/` & `benchmark_v2/stress_boundaries/`)**:
  - **180-Config Hyperparameter Grid**: Median `95.6%` (`IQR 92.3%–97.8%`), `176/180 (97.8%) >= 90%`, `125/180 (69.4%)` hit `100%` on strict held-out Liver.
  - **Doublet Contamination Gradient (`1,188` clusters)**: Smooth monotonic response (`0%: 5.3%` -> `30%: 31.1%` -> `50%: 70.5%` -> `60%: 84.9%` -> `80%: 97.0%` -> `100%: 100.0%`).
  - **Tool #5 Single-Cell Co-Expression Diagnostic**: Separates Physical Doublets (`100%/50%/30%`) vs Under-Clustered Mixtures (`50/50`, `70/30`) across `194` flagged clusters with **`AUROC = 0.9853`**, **`97.9% (190/194)` accuracy** (`Sens 99.3%`, `Spec 94.0%`; `Blood 100%`, `Pancreas 98.6%`, `Liver 96.2%`).
  - **`scDblFinder` Complementarity**: Unsupervised (`thr=0.50`) recalls `63.6% (14/22)` doublets (`Liver 50.0%`); Cluster-Aware (`thr=0.50`) recalls `72.7% (16/22)`; both catch `0/9 (0.0%)` noise/MT artifacts; lowering threshold to `0.30` causes false positives on clean `PBMC cDC2 (31.2%)` & `Liver HSC (38.2%)` (`Valid Spec = 93.3%`).

---

## 4. Manuscript & Submission Assets

- **Main IMRaD Manuscript**: `D:\探索\manuscript\manuscript_draft.md` (tailored for 0-APC hybrid *Computers in Biology and Medicine* / *Journal of Biomedical Informatics*, with structured Abstract, Highlights, 4 Tables, 6 Figure Captions, and verified references).
- **Supplementary Materials**: `D:\探索\manuscript\supplementary_materials.md` (Supplementary Methods, Tables S1–S5, Figures S1–S3 captions).
- **Publication Figures (300 dpi, QA-verified)**:
  - Fig. 1: `benchmark_v2/multitissue_main_figure.png`
  - Fig. 2: `benchmark_v2/cross_model_condition_plot.png`
  - Fig. 3: `benchmark_v2/sota_override_rate_plot.png`
  - Fig. 4: `benchmark_v2/stress_boundaries/scdblfinder_vs_guardrail_plot.png`
  - Fig. 5: `benchmark_v2/stress_boundaries/coexpr_doublet_vs_undercluster_plot.png`
  - Fig. 6: `benchmark_v2/sensitivity/hyperparam_sensitivity_heatmap.png`
  - Fig. S1: `benchmark/benchmark_comparison_plot.png`
  - Fig. S2: `benchmark_v2/stress_boundaries/doublet_contamination_gradient_plot.png`
  - Fig. S3: `results/UMAP_annotated.png` & `results/canonical_markers_dotplot.png`

---

## 5. Next Actions (External Submission & Release)

1. Review & export `manuscript/manuscript_draft.md` + `manuscript/supplementary_materials.md` to `.docx` / PDF for **bioRxiv** preprint and 0-APC Hybrid journal submission (*Computers in Biology and Medicine* / *Journal of Biomedical Informatics*).
2. Push verified local commit to GitHub (`git push origin main`), create a release tag, and mint a **Zenodo DOI** for Code & Data Availability.
3. Rotate/revoke any temporary API keys used during benchmark generation.
