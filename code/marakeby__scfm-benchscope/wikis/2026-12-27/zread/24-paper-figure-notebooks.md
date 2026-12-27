

The `analysis/` directory is the **research artifact layer** of scfm-benchscope: it contains the Jupyter notebooks and plotting utilities that transform raw evaluation outputs into the publication figures and tables of the benchmark paper (Figures 2–5, Tables 6–9). It is organized into two self-contained workspaces — `analysis/embedding/` (cell-type embedding quality, Figures 2–3) and `analysis/classification/` (patient-level cancer classification, Figures 4–5 and Tables 6–9) — each with its own collectors, utilities, metric documentation, and saved `plots/` output. Unlike the production `src/scfm_cancer_eval` package, this layer is exploratory by design, but it still consumes the same results contracts as the engine.

Sources: [analysis structure](analysis), [collect_classification_metrics.py](analysis/classification/collect_classification_metrics.py#L1-L15), [collect_embedding_metrics.py](analysis/embedding/collect_embedding_metrics.py#L1-L14)

## Repository Layout of the Analysis Layer

Each workspace follows an identical internal pattern: **notebooks** named by the figure/table they produce, one or two **collector scripts** that aggregate per-run outputs, shared **utility modules** for plotting and statistics, a **`metrics_captions.md`** reference documenting metric semantics, and a **`plots/`** directory holding the final publication assets (paired PDF + SVG files).

```
analysis/
├── embedding/                          # Figures 2–3 workspace
│   ├── Fig2a_viz_embedding_metrics.ipynb   ├── Fig3a_plot_embeddings.ipynb
│   ├── Fig2b_stats_v8.ipynb                ├── Fig3b_gf_continue_comparison.ipynb
│   ├── Fig3c_dot_plot.ipynb                ├── format_tables.ipynb
│   ├── collect_embedding_metrics.py        ├── collect_embedding_metrics_bootstrap.py
│   ├── embedding_bootstrap.py              ├── analysis_utils.py
│   ├── fig2_plot_utils.py                  ├── fig3_umap_utils.py
│   ├── fig3_dotplot_utils.py               ├── metrics_captions.md
│   ├── fig3_metrics/                       # generated captions + figure_captions.md
│   └── plots/                              # fig3a_umap.pdf/svg, dotplot_*.pdf/svg
└── classification/                     # Figures 4–5, Tables 6–9 workspace
    ├── Fig4_a_heatmap.ipynb                ├── Fig4_B_finetune_vs_frozen.ipynb
    ├── Fig4_C_aggregation_strategy.ipynb   ├── Fig4_D_number_params.ipynb
    ├── Fig5_plot_rader.ipynb               ├── Format_tables_6_7.ipynb
    ├── Table_8.ipynb                       ├── Table_9_data_splits.ipynb
    ├── collect_classification_metrics.py / .ipynb
    ├── analysis_utils.py                   ├── auprc_plots.py
    ├── train_utils.py                      ├── metrics_captions.md
    └── plots/                              # param_size_mil_publication.pdf/svg
```

Sources: [analysis/embedding](analysis/embedding), [analysis/classification](analysis/classification)

## From Raw Runs to Publication Figures

The notebooks never touch raw evaluation orchestration. Instead they sit at the end of a three-stage pipeline: evaluation runs write per-model experiment directories (containing `cv/*_cv_metrics.csv` for classification and `data.h5ad` + `results.json` for embedding), dedicated **collector scripts** flatten those trees into canonical `results/` files, and the notebooks render figures from those canonical files. Both collectors are thin CLI wrappers around `scfm_cancer_eval.reporting.collect_metrics.create_collect_metrics_bundle` — the same implementation exposed by the engine's reporting subsystem — so the analysis layer and the CLI share one collection code path.

```mermaid
flowchart TD
    RUN["run/eval_*.sh<br/>per-model Docker execution"] --> OUT["output/exp/&lt;model&gt;/<br/>cv/*_cv_metrics.csv · data.h5ad · results.json"]

    OUT --> CC["collect_classification_metrics.py<br/>prefers 'randomforest' score column"]
    OUT --> CE["collect_embedding_metrics.py<br/>filters paths containing 'cell_type'"]
    OUT --> EB["embedding_bootstrap.py<br/>10 stratified subsamples × 10,000 cells"]

    CC -->|"results/classification.metrics.csv"| RES["results/"]
    CE -->|"results/embedding.metrics.csv"| RES
    EB -->|"results/embedding_bootstrap/<br/>bootstrap CSV + aggregates JSON"| RES

    RES --> F2["Fig2a / Fig2b<br/>metric panels + stats"]
    RES --> F3["Fig3a / Fig3b / Fig3c<br/>UMAP · paired tests · dot plots"]
    RES --> F4["Fig4a–D / Fig5<br/>heatmap · finetune · MIL · params"]
    SPLITS["src/scfm_cancer_eval/<br/>data_splits/*/cv_splits.json"] --> TB["Tables 6–9"]
    RES --> TB

    F2 --> P2["embedding/plots/"]
    F3 --> CAP["fig3_metrics/<br/>captions + PDF/SVG"]
    F4 --> P4["classification/plots/"]
```

The classification collector defaults its output to `results/classification.metrics.csv`, resolves the search root from `SCFM_CLASSIFICATION_OUTPUT_ROOT` / `SCFM_OUTPUT_PATH` (falling back to `output/exp`), and supports flags such as `--score-col` and `--include-arxiv`. The embedding collector defaults to `results/embedding.metrics.csv` and requires the substring `cell_type` in at least one path component of a run.

Sources: [collect_classification_metrics.py](analysis/classification/collect_classification_metrics.py#L14-L84), [collect_embedding_metrics.py](analysis/embedding/collect_embedding_metrics.py#L13-L74)

> [!TIP]
> Because both collectors delegate to `create_collect_metrics_bundle` in `scfm_cancer_eval.reporting`, any schema fix made for the CLI reporting tools automatically applies to the paper-figure pipeline — there is exactly one metric-collection implementation to maintain.

## Embedding Workspace: Figures 2–3

**Bootstrap-driven metrics.** All Figure 2 scores are computed on **10 stratified bootstrap subsamples of 10,000 cells each**, with neighbor graphs using **k = 15 and cosine distance** (per the workspace's own metric documentation). `embedding_bootstrap.py` is a compatibility wrapper re-exporting the implementation from `scfm_cancer_eval.reporting.embedding_bootstrap`; its CLI takes a run directory containing `data.h5ad` plus `--embedding-key`, `--n-runs` (default 10), `--sample-size` (default 10000), `--stratify-by`, `--base-seed 42`, and by default **merges bootstrap results back into the run's `results.json`** for provenance. The committed bundle `results/embedding_bootstrap/embedding.metrics.bootstrap.json` carries schema `scfm_eval.embedding_bootstrap_metrics` v1.0.0 with 190 rows (19 models × 10 subsample runs).

Sources: [metrics_captions.md](analysis/embedding/metrics_captions.md#L1-L5), [embedding_bootstrap.py](analysis/embedding/embedding_bootstrap.py#L1-L68), [embedding.metrics.bootstrap.json](results/embedding_bootstrap/embedding.metrics.bootstrap.json#L1-L6)

**Notebook inventory.**

| Notebook | Purpose | Key mechanics |
|---|---|---|
| `Fig2a_viz_embedding_metrics.ipynb` | Metric distribution panels across model groups | Reads `results/embedding_bootstrap/embedding.metrics.bootstrap.csv`; excludes `continue`/`Full` variants and `PCA [100]`/`PCA [50]` |
| `Fig2b_stats_v8.ipynb` | Statistical summaries behind Fig 2 | Bootstrap subsample statistics |
| `Fig3a_plot_embeddings.ipynb` | Publication UMAP panels | Scanpy UMAP via `fig3_umap_utils`, backed (lazy) AnnData reads |
| `Fig3b_gf_continue_comparison.ipynb` | Paired base-vs-continual-training comparison | `scipy.stats.wilcoxon` + `statsmodels` `multipletests` on batch mixing score and kNN label F1 for GF-V1/V2 pairs |
| `Fig3c_dot_plot.ipynb` | TME marker dot plots per Leiden cluster | `TME_MARKER_DICT` (8 cell-type marker sets), scanpy dot plots |
| `format_tables.ipynb` | Table formatting | Result table rendering |

Sources: [Fig2a_viz_embedding_metrics.ipynb](analysis/embedding/Fig2a_viz_embedding_metrics.ipynb#L15-L27), [Fig3b_gf_continue_comparison.ipynb](analysis/embedding/Fig3b_gf_continue_comparison.ipynb#L2-L55), [figure_captions.md](analysis/embedding/fig3_metrics/figure_captions.md#L1-L9)

**Shared utilities.** `analysis_utils.py` provides `collect_cv_metrics`, which scans experiment directories for `mil_cv_metrics.csv`, `vote_cv_metrics.csv`, `cls_vote_cv_metrics.csv`, and `avg_expr_cv_metrics.csv`, returning a dict of concatenated DataFrames keyed by aggregation strategy (`mil`/`vote`/`avg`). Each plotting figure has a dedicated helper module (`fig2_plot_utils`, `fig3_umap_utils`, `fig3_dotplot_utils`), a deliberate separation that keeps each figure's style and data plumbing isolated.

| Module | Role | Distinctive settings |
|---|---|---|
| `analysis_utils.py` | CV metric aggregation across experiment dirs | Long-format CSVs → per-strategy DataFrames |
| `fig2_plot_utils.py` | Fig 2 grouped metric plots | Seaborn white style, **200 dpi** |
| `fig3_umap_utils.py` | UMAP panels | **450 dpi**, `pdf.fonttype 42`, backed `read_h5ad` |
| `fig3_dotplot_utils.py` | TME marker dot plots | 450 dpi, `standard_scale='var'`, `dot_max=0.7`, Reds colormap |

Sources: [analysis_utils.py](analysis/embedding/analysis_utils.py#L13-L65), [fig2_plot_utils.py](analysis/embedding/fig2_plot_utils.py#L11-L40), [fig3_umap_utils.py](analysis/embedding/fig3_umap_utils.py#L15-L80), [fig3_dotplot_utils.py](analysis/embedding/fig3_dotplot_utils.py#L15-L60)

## Classification Workspace: Figures 4–5, Tables 6–9

**Canonical display names and groups.** `analysis_utils.py` defines the `MODEL_NAME_MAP` contract mapping internal run identifiers to paper display names (e.g. `geneformer_V1-10M-i2048` → `GF-V1`, `Geneformer-V2-104M_CLcancer` → `GF-V2 [cancer]`) and assigns every model to one of four groups rendered in fixed panel order: `Baseline → Geneformer → Other → scGPT`. `EXPERIMENT_NAME_MAP` (used by Table 9 and Fig 4B) translates experiment keys into human-readable task names. The classification caption file documents the **seven shared tasks**: Treatment Naive vs Anti PD1; Treatment Naive vs Neoadjuvant Chemo; Treatment Naive vs TKI treated; T-cell exhaustion; ER+ vs TNBC; IO Response; MMRd vs MMRp.

| Internal ID | Display name | Group |
|---|---|---|
| `hvg` / `pca_n50` / `pca_n20` | HVG / PCA [50] / PCA [20] | Baseline |
| `geneformer_V1-10M-i2048` | GF-V1 | Geneformer |
| `geneformer_V2-104M-i4096` | GF-V2 | Geneformer |
| `geneformer_V2-316M-i4096` | GF-V2-Deep | Geneformer |
| `scgpt_human-i2048` / `scgpt_cancer-i2048` | scGPT / scGPT [cancer] | scGPT |
| `state_se600m_epoch16` / `scimilarity_v1.1` | STATE / SCimiarity | Other |

Sources: [analysis_utils.py](analysis/classification/analysis_utils.py#L58-L99), [metrics_captions.md](analysis/classification/metrics_captions.md#L1-L40)

**Notebook inventory.**

| Notebook | Purpose | Key mechanics |
|---|---|---|
| `Fig4_a_heatmap.ipynb` | Model × task heatmap over the 7 shared tasks | Reads `results/classification.metrics.csv`; folds averaged per task first so each task contributes equally (macro-mean ranking); deterministic `mergesort` with ordered categoricals |
| `Fig4_B_finetune_vs_frozen.ipynb` | GF-V1/V2 zero-shot vs finetuned AUPRC | Compares frozen vs `_finetune` dirs via **MIL** strategy only (finetuned runs export only MIL CV metrics); Wilcoxon signed-rank |
| `Fig4_C_aggregation_strategy.ipynb` | Vote vs Avg vs MIL comparison | Same tasks, per-strategy metrics |
| `Fig4_D_number_params.ipynb` | Performance vs parameter count | Produces `plots/param_size_mil_publication.pdf/svg` |
| `Fig5_plot_rader.ipynb` | Radar (spider) chart summary | Multi-metric model profile |
| `Format_tables_6_7.ipynb`, `Table_8.ipynb` | Publication table formatting | Latex/CSV rendering |
| `Table_9_data_splits.ipynb` | CV split composition | Enumerates `src/scfm_cancer_eval/data_splits/*/cv_splits.json` (brca_full, crc_mmr, luad, melanoma_response) and summarizes fold structure |

Sources: [Fig4_a_heatmap.ipynb](analysis/classification/Fig4_a_heatmap.ipynb#L3-L45), [Fig4_B_finetune_vs_frozen.ipynb](analysis/classification/Fig4_B_finetune_vs_frozen.ipynb#L2-L52), [Table_9_data_splits.ipynb](analysis/classification/Table_9_data_splits.ipynb#L23-L50)

**Supporting modules.** `train_utils.py` hosts the head-model registry (`random_forest`, `logistic_regression`, `svc`) plus majority-class subsampling, and imports the engine's `MILExperiment` for attention-based multi-instance aggregation. `auprc_plots.py` offers a standalone API for long-format AUPRC CSVs (`summarize_by_experiment`, `plot_grouped_by_experiment`, `plot_single_method`) across the three aggregation strategies.

Sources: [train_utils.py](analysis/classification/train_utils.py#L16-L52), [auprc_plots.py](analysis/classification/auprc_plots.py#L2-L58)

> [!TIP]
> Fig 4B compares frozen and finetuned Geneformer exclusively through the MIL strategy because finetuned runs export only MIL CV outputs — mixing aggregation strategies would confound the finetuning effect with the aggregation effect.

## The Metric Caption System

Each workspace ships a `metrics_captions.md` that serves as the **normative glossary** for its figures — short definition, long description, and "higher/lower is better" direction for every plotted metric. The embedding glossary covers biological conservation (`NMI_cluster/label`, `ARI_cluster/label`, `ASW_label`, `graph_conn`, `avg_bio`, `knn_label_purity`, `kNN_label_acc`, `kNN_label_f1_macro`, `cLISI`) and batch mixing (`batch_ASW`, `PCR_batch`, `iLISI`, `kBET`, `knn_batch_purity`, `batch_pred_acc`); the classification glossary covers the six patient-level metrics (`AUPRC`, `AUC`, `F1`, `Precision`, `Recall`, `Accuracy`) plus the three aggregation strategies. A companion `figure_captions.md` in `fig3_metrics/` stores per-panel captions (e.g., "Dot plot of canonical TME marker genes across Leiden clusters (resolution 0.3)… n=26,697 cells") that accompany the committed figure files.

| Metric family | Examples | Preferred direction |
|---|---|---|
| Biology conservation (embedding) | `NMI_cluster/label`, `ARI_cluster/label`, `ASW_label`, `graph_conn`, `avg_bio` | Higher |
| Batch mixing (embedding) | `batch_ASW`, `iLISI`, `kBET` higher; `PCR_batch`, `knn_batch_purity` lower | Mixed — see glossary |
| Ranking metrics (classification) | `AUPRC`, `AUC` | Higher, threshold-free, patient-level |
| Thresholded metrics (classification) | `F1`, `Precision`, `Recall`, `Accuracy` | Higher, macro-averaged |

Sources: [embedding metrics_captions.md](analysis/embedding/metrics_captions.md#L1-L204), [classification metrics_captions.md](analysis/classification/metrics_captions.md#L42-L127), [figure_captions.md](analysis/embedding/fig3_metrics/figure_captions.md#L1-L9)

## Publication Output Conventions

All figure modules share a white-background publication style, but they codify two tiers of output fidelity. Figure 2 uses a lighter 200-dpi seaborn theme, while Figure 3 utilities target **450 dpi** with `pdf.fonttype 42` / `ps.fonttype 42` (editable text in vector outputs, a requirement of most journals) and enlarged panel font sizes sized for multi-panel downscaling. Generated assets are committed as **paired PDF + SVG** per figure (e.g. `fig3a_umap.pdf/svg`, `dotplot_geneformer_v1_continue.pdf/svg`, `param_size_mil_publication.pdf/svg`), making the repository itself the figure archive.

![Example committed artifact: Geneformer parameter-size MIL plot](https://github.com/marakeby/scfm-benchscope/blob/main/analysis/classification/plots/param_size_mil_publication.svg?raw=true)

| Convention | `fig2_plot_utils` | `fig3_umap_utils` / `fig3_dotplot_utils` |
|---|---|---|
| Save DPI | 200 | 450 |
| Styling | seaborn white theme | rcParams + Type-42 fonts |
| Font scaling | Paper-scale (9–11 pt) | Panel-scale (12–16 pt, survives ~50% downscale) |
| Outputs | `plots/` | `plots/` + `fig3_metrics/` captions |

Sources: [fig2_plot_utils.py](analysis/embedding/fig2_plot_utils.py#L11-L40), [fig3_umap_utils.py](analysis/embedding/fig3_umap_utils.py#L15-L57), [fig3_dotplot_utils.py](analysis/embedding/fig3_dotplot_utils.py#L15-L60), [plots](analysis/classification/plots)

## Reproducing the Figures

The notebooks are written to be re-runnable against a fresh evaluation campaign in three steps. First, execute evaluations so per-model runs exist under the output root (see [Experiment Runner Pipeline](7-experiment-runner-pipeline) and [Per-Model Docker Images](17-per-model-docker-images)). Second, flatten the runs into the canonical files: `python analysis/classification/collect_classification_metrics.py -o results/classification.metrics.csv` and `python analysis/embedding/collect_embedding_metrics.py -o results/embedding.metrics.csv`, plus the bootstrap pass for Fig 2. Third, open the target notebook and run it — notebooks locate their inputs resiliently (Fig 4a walks up the directory tree searching for `results/classification.metrics.csv`, falling back to `~/scFM_eval`), and embedding notebooks resolve the bootstrap CSV via `os.path.expanduser("~/scFM_eval/results/...")`. Two details matter for clean reruns: environment roots are honored via `SCFM_CLASSIFICATION_OUTPUT_ROOT` / `SCFM_EMBEDDING_OUTPUT_ROOT` / `SCFM_OUTPUT_PATH`, and the bootstrap step by default merges into each run's `results.json`, so regenerating Fig 2 from scratch should either reuse existing merged results or pass `--no-merge-results` deliberately.

Sources: [collect_classification_metrics.py](analysis/classification/collect_classification_metrics.py#L20-L61), [collect_embedding_metrics.py](analysis/embedding/collect_embedding_metrics.py#L19-L44), [Fig4_a_heatmap.ipynb](analysis/classification/Fig4_a_heatmap.ipynb#L19-L26), [Fig2a_viz_embedding_metrics.ipynb](analysis/embedding/Fig2a_viz_embedding_metrics.ipynb#L15-L20), [embedding_bootstrap.py](analysis/embedding/embedding_bootstrap.py#L33-L68)

> [!TIP]
> Table 9 reads `cv_splits.json` files directly from `src/scfm_cancer_eval/data_splits/`, so the split-composition table is generated from the exact fold definitions used by the evaluation engine — regenerating it requires no evaluation runs at all.

## Where This Fits in the Catalog

The notebooks are the terminal consumers of the benchmark. Upstream, metric semantics are defined by the [Benchmark Metrics Suite](11-benchmark-metrics-suite) and results are serialized by [Results Schema and Provenance](14-results-schema-and-provenance); the collectors delegate to the subsystem documented in [Reporting and Comparison Tools](15-reporting-and-comparison-tools), and the runs they consume are produced by the [Experiment Runner Pipeline](7-experiment-runner-pipeline). To continue reading in order, the natural next page is [Test Suite and Adversarial Gates](25-test-suite-and-adversarial-gates), which shows how the contracts these figures depend on are enforced.