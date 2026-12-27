

Cross-Modal Benchmark Alignment is the decisive evaluation layer of NullPerturbBench: it quantifies, gene by gene, how well the two virtual perturbation engines — **Geneformer-V2-104M** embedding shifts and **scTenifoldKnk** manifold displacements — reproduce transcriptome-wide response signatures measured in real MCF-7 experiments (LINCS L1000 CRISPR knockouts and chemical compound screens). This page explains where the alignment logic lives, what vectors it aligns, which concordance metrics it computes, and how the results are serialized and consumed downstream. Throughout, alignment operates on the **whole L1000 transcriptome** (landmark + inferred rows collapsed to gene symbols), in contrast to the APP4/APP8 panel enrichment analyses covered in [LINCS L1000 Signature Parsing](14-lincs-l1000-signature-parsing) and [CRISPR & Compound Screen Matching](15-crispr-and-compound-screen-matching).

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L2-L18), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L195-L196)

## Where Alignment Lives in the Pipeline

The alignment computation is concentrated in **Section 4 of Stage 4** (`04_lincs_crispr_drug_groundtruth.py`, the `# 4. Cross-modal benchmarking` block), which fuses artifacts from three upstream sources: Geneformer gene-shift tables from Stage 2, scTenifoldKnk displacement tables from Stage 3, and genome-wide L1000 profiles extracted in-house from `GSE70138_level5.gctx`. The result is persisted as a `cross_modal_alignment` dictionary inside `results/stage4_lincs/cross_modal_benchmark_summary.json`, and is later re-used in two refinement/consumption passes: Stage 5 computes a bias-corrected (residualized) variant of the same alignment, and Stage 6 renders it as Figure 4 Panel E.

```mermaid
flowchart LR
    subgraph Virtual["Virtual Perturbation Engines"]
        GF["Stage 2<br/>gf_del_{tg}_gene_shifts.csv<br/>column: mean_shift"]
        ST["Stage 3<br/>st_del_{tg}_gene_shifts.csv<br/>column: displacement"]
        GFC["gf_del_HDAC1_HDAC2_HDAC3<br/>combo3 profile"]
        STC["st_del_HDAC1_HDAC2_HDAC3<br/>combo3 profile"]
    end
    subgraph Empirical["LINCS L1000 GSE70138"]
        CR["Genome-wide CRISPR KO profiles<br/>HDAC1 / HDAC2 / HDAC3"]
        DR["Genome-wide drug profiles<br/>romidepsin, dacinostat,<br/>JNJ-26481585, ruxolitinib"]
    end
    subgraph Align["Stage 4 — Section 4 Alignment"]
        A1["Model vs CRISPR<br/>abs rho, signed rho, top-100 recall"]
        A2["Drug vs CRISPR KO<br/>signed rho per target"]
        A3["Drug vs combo3 model KO<br/>abs rho"]
    end
    JS[("cross_modal_benchmark_summary.json<br/>key: cross_modal_alignment")]
    RES["Stage 5 residualized<br/>alignment refinement"]
    FIG["Stage 6 Fig 4 Panel E"]
    GF --> A1
    ST --> A1
    CR --> A1
    CR --> A2
    DR --> A2
    DR --> A3
    GFC --> A3
    STC --> A3
    A1 --> JS
    A2 --> JS
    A3 --> JS
    JS --> RES
    JS --> FIG
```

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L26-L33), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L195-L253), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L283-L285), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L611-L632)

## Alignment Inputs: Four Effect Vectors on a Shared Gene Index

Every alignment comparison reduces to correlating two genome-wide vectors restricted to their **shared gene intersection**. The virtual-engine vectors are model-internal effect magnitudes; the empirical vectors are mean MODZ z-scores aggregated across all matching L1000 signatures. Two implementation details matter for correctness: empirical profiles are collapsed with `groupby(level=0).mean()` to deduplicate L1000 row IDs that map to the same gene symbol, and gene keys are aligned via pandas index intersection before any statistic is computed.

| Vector | Source file | Column | Construction | Semantic |
|---|---|---|---|---|
| Geneformer effect | `results/stage2_geneformer/gf_del_{tg}_gene_shifts.csv` | `mean_shift` | Mean embedding cosine shift after token-removal deletion | Virtual KO cell-state shift magnitude |
| scTenifoldKnk effect | `results/stage3_sctenifold/st_del_{tg}_gene_shifts.csv` | `displacement` | Euclidean ‖Y_WT[g] − Y_KO[g]‖₂ after Laplacian manifold alignment | Virtual KO network-position displacement |
| CRISPR KO profile | L1000 GCTX, `trt_xpr` signatures | full matrix rows | Column-mean over all signatures for the KO target in MCF7 Cas9 sublines | Empirical genome-wide z-response |
| Compound profile | L1000 GCTX, MCF7 `trt_cp` signatures | full matrix rows | Column-mean over all signatures for the compound | Empirical genome-wide z-response |

The L1000 side is extracted from the HDF5 matrix via row/column maps built from `gene_info.txt.gz` (`pr_gene_id` → symbol) and `sig_info.txt.gz` (signature metadata), with landmark status (`pr_is_lm`, `pr_is_bing`) separately annotated for the APP-machinery key genes in the same summary JSON.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L51-L75), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L89-L106), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L200-L216), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L6-L18), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L13-L24)

> [!TIP]
> The two virtual engines emit **magnitude-only** scores (cosine shift and displacement are non-negative), so a signed comparison against signed L1000 z-scores is inherently ill-posed for direction — this is precisely why the primary alignment statistic uses `abs()` on the CRISPR side. The signed correlations are still reported, but they answer a different question: whether high-effect genes in the model happen to sit on positive or negative empirical z-scores.

## The Metric Suite: Genome-Wide Concordance Scores

For each of `HDAC1`, `HDAC2`, `HDAC3`, the alignment loop loads the CRISPR profile once and evaluates both engines against it under identical logic, producing six metric families per target. All correlations are **Spearman rank correlations**, making the metrics robust to the heavy-tailed distributions of embedding shifts and MODZ z-scores.

| Metric key | Computation | Interpretation |
|---|---|---|
| `gf_vs_crispr_abs_rho` / `st_vs_crispr_abs_rho` | Spearman(model effect, \|CRISPR z\|) over shared genes | **Primary concordance**: does the model move the same genes the real KO moves, regardless of direction? |
| `gf_vs_crispr_signed_rho` / `st_vs_crispr_signed_rho` | Spearman(model effect, CRISPR z) | Directional diagnostic only (see tip above) |
| `gf_vs_crispr_top100_recall` / `st_vs_crispr_top100_recall` | \|top-100 model genes ∩ top-100 CRISPR genes by \|z\|\| / 100 | Head-of-ranking overlap; bounded [0, 1], less sensitive to tail noise |
| `*_abs_p` | Asymptotic p-value of the abs-rho Spearman | Statistical significance of magnitude concordance |

The top-100 recall is computed symmetrically — both ranked lists are built with `nlargest(100)` on the same shared-gene universe — so the denominator is constant and the metric is directly comparable across the three targets and two engines.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L204-L226)

## Drug-to-Knockout Bridge: The Triple-HDAC Combo Proxy

A second alignment family validates the **pharmacological face** of the benchmark. For four representative compounds (`romidepsin`, `dacinostat`, `JNJ-26481585`, `ruxolitinib`), Stage 4 computes two distinct concordance patterns:

**Pattern A — drug vs. real CRISPR KOs.** The compound's genome-wide profile is correlated (signed Spearman) against each of the HDAC1/2/3 empirical KO profiles. Because both vectors are empirical L1000 measurements, a signed comparison is valid here and answers whether HDAC inhibitors phenocopy HDAC knockouts transcriptome-wide. This family yields `vs_CRISPR_{tg}_rho` and `vs_CRISPR_{tg}_p` per drug.

**Pattern B — drug vs. virtual triple-KO.** Each compound profile is also correlated against the *combination* virtual KO `del_HDAC1_HDAC2_HDAC3` from both engines, using the absolute-value convention (`vs_GF_combo3_abs_rho`, `vs_ST_combo3_abs_rho`). This treats the in-silico triple knockout as a pharmacological proxy for pan-HDAC inhibition and closes the loop: a strong drug–combo3 alignment means the model's combinatorial prediction tracks real drug response.

```mermaid
flowchart TD
    D["Drug profile e.g. romidepsin<br/>mean MODZ z, MCF-7"]
    CR["CRISPR HDAC1/2/3 profiles<br/>signed z"]
    CB["Combo3 virtual KO<br/>GF + ST profiles"]
    PA["Pattern A: signed Spearman<br/>drug ~ CRISPR per target"]
    PB["Pattern B: abs Spearman<br/>drug ~ combo3 per engine"]
    D --> PA
    CR --> PA
    D --> PB
    CB --> PB
    PA --> OUTD["alignment['Drug_{dg}']<br/>vs_CRISPR_*_rho / vs_*_combo3_abs_rho"]
    PB --> OUTD
```

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L228-L253)

## Residualized Alignment Refinement (Stage 5)

Raw alignment scores can be inflated by trivial covariates: Geneformer shifts correlate with baseline expression and detection fraction, while scTenifoldKnk displacements correlate with GRN out-degree. Stage 5 re-runs the model-vs-CRISPR comparison after **two-covariate OLS residualization** on log-transformed scales:

- **Geneformer**: `log10(mean_shift + 1e-8) ~ log10(mean_expr_CP10K + 1e-4) + det_rate` → residual
- **scTenifoldKnk**: `log10(displacement + 1e-9) ~ log10(out_degree + 1e-4) + log10(mean_expr_CP10K + 1e-4)` → residual

The refined statistic — Spearman ρ between each engine's residual and `|CRISPR z|` — is stored under `resid_vs_crispr` in `inductive_bias_summary.json`, alongside the raw cross-engine correlation (`rho_cross_raw` vs `rho_cross_resid`). This answers the sharper benchmark question: *do the two engines agree with real perturbation biology beyond their shared low-dimensional biases?* The full bias-decomposition methodology is documented in [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics); here we treat residualization strictly as the bias-corrected variant of cross-modal alignment.

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L177-L216), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L134-L145)

## Output Artifact: `cross_modal_benchmark_summary.json`

All Stage 4 statistics — the panel-level enrichment results, CRISPR formal tests, landmark annotations, kinetics, and the alignment block — are serialized into a single JSON that serves as the canonical hand-off artifact for Stages 5–6. The alignment subtree has this shape:

| JSON path | Content |
|---|---|
| `cross_modal_alignment.CRISPR_{HDAC1,HDAC2,HDAC3}` | Per-target record: GF/ST `abs_rho`, `abs_p`, `signed_rho`, `top100_recall` |
| `cross_modal_alignment.Drug_{romidepsin,dacinostat,JNJ-26481585,ruxolitinib}` | Per-drug record: `vs_CRISPR_{tg}_rho/p` for three targets, `vs_GF_combo3_abs_rho/p`, `vs_ST_combo3_abs_rho/p` |
| `landmark_status` | `pr_is_lm` / `pr_is_bing` per APP-machinery key gene |
| `mcf7_crispr_hdac_vs_other50` | Mann-Whitney context for why HDAC1/2/3 are the alignment anchors |
| `mcf7_24h_matched`, `hdaci_jaki_timepoint_kinetics` | Time-matched enrichment context (6 h vs 24 h) |

Stage 6 consumes exactly this subtree: Figure 4 Panel E renders the drug-vs-CRISPR genome-wide Spearman matrix as a grouped bar chart (`al[f"Drug_{d}"][f"vs_CRISPR_{t}_rho"]`), and Figure 5 re-loads the same JSON alongside Stage 5 diagnostics.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L255-L285), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L611-L627), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L635-L640)

## Failure Semantics & Reproducibility Guards

The alignment block degrades gracefully by design. Virtual-engine inputs are checked with `os.path.exists()` — a missing `gf_del_{tg}_gene_shifts.csv` or `st_del_{tg}_gene_shifts.csv` silently skips that engine's record rather than crashing the whole Stage 4 run, which lets the LINCS ground-truth tables remain reproducible independently of GPU-dependent Stages 2–3. By contrast, the L1000 GCTX file is a hard dependency enforced at module entry: `_require_path` aborts with a `[DATA REQUIRED]` message that points back to the README's accession list (`GSE70138`).

For end-to-end reproduction, run Stages 1–6 sequentially as described in [Quick Start](2-quick-start); the alignment output requires only that Stages 2 and 3 have produced their `*_gene_shifts.csv` tables and that the raw L1000 files are placed under `data/raw/mr/` per [Public Dataset Acquisition](3-public-dataset-acquisition).

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L204-L216), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L293-L303), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L301-L303)

> [!TIP]
> When extending alignment to new perturbation targets, replicate the three-part contract exactly: (1) build the genome-wide empirical profile via signature-ID column means + symbol-level `groupby`, (2) restrict to `index.intersection()` before correlating, and (3) record abs-rho, signed-rho, and top-100 recall under a stable key convention — Stage 6's rendering code indexes these keys by name, so deviating from the convention breaks figures silently.

## Where to Go Next

- The statistical interpretation of why the two engines diverge — and how residualization changes the picture — continues in [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics).
- Uncertainty quantification for the alignment-adjacent cross-method Spearman correlations (1,000-resample bootstrap CIs) is covered in [Meta-Analysis & Bootstrap Intervals](18-meta-analysis-and-bootstrap-intervals).
- For the rendering of `cross_modal_alignment` into publication figures, see [Publication Figure Generation](20-publication-figure-generation), and for a complete inventory of files written by this stage, see [Output Artifact Reference](21-output-artifact-reference).
- The upstream construction of the vectors aligned here is detailed in [Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization), [Manifold Alignment & dRegulation](11-manifold-alignment-and-dregulation), and [LINCS L1000 Signature Parsing](14-lincs-l1000-signature-parsing).
