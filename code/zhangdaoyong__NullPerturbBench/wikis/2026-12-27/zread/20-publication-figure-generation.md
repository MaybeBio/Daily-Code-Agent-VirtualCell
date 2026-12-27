

This page explains Stage 6 of the NullPerturbBench pipeline: `code/06_make_figures_and_tables.py`, the terminal script that converts all derived results from Stages 1–5 into manuscript-ready Figures 1–6 (300-dpi PNG plus vector PDF) and a single 11-sheet Excel workbook of Supplementary Tables S1–S11. Because Stage 6 computes no statistics of its own, it is the ideal place to see how this repository separates *scientific computation* from *presentation* — every number rendered on a page was already produced and stored by an earlier stage.

Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L1-L4), [README.md](README.md#L21)

## Where Stage 6 Sits in the Pipeline

Stage 6 is a **pure consumer** of derived outputs. The script resolves the repository root relative to its own location, then defines five read-only input directories (`results/stage1` through `results/stage5_diagnostics`) and two output directories (`figures/` and `supplementary/`, created on demand). A sixth, optional input folder — `figures/qpcr` — holds manually collected RT-qPCR images used only by Figure 6. The diagram below shows this flow; in Mermaid notation, each box is a directory or script, and arrows indicate the direction data moves at render time.

```mermaid
graph LR
    ST1["Stage 1<br/>results/stage1"] --> S6
    ST2["Stage 2<br/>results/stage2_geneformer"] --> S6["Stage 6<br/>06_make_figures_and_tables.py"]
    ST3["Stage 3<br/>results/stage3_sctenifold"] --> S6
    ST4["Stage 4<br/>results/stage4_lincs"] --> S6
    ST5["Stage 5<br/>results/stage5_diagnostics"] --> S6
    QPCR["figures/qpcr/*.png<br/>(optional manual images)"] -.-> S6
    S6 --> FIG["figures/<br/>Fig1–Fig6 (.png + .pdf)"]
    S6 --> XLSX["supplementary/<br/>Supplementary_Tables.xlsx"]
```

This strict input-only design means you can iterate on figure styling without ever re-running the expensive upstream analyses (Geneformer inference, pcNet construction, LINCS parsing). For the science behind those inputs, see [Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis), [Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization), [pcNet Construction & Tensor Denoising](10-pcnet-construction-and-tensor-denoising), [LINCS L1000 Signature Parsing](14-lincs-l1000-signature-parsing), and [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics).

Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L16-L27), [README.md](README.md#L34-L47)

## Running the Renderer

The script follows the same sequential contract as the rest of the pipeline: run it last, after `code/01` through `code/05` have produced their result files. Before rendering anything, the `__main__` block calls `_require_path()` on the Stage 1 pseudobulk file; if that file is missing, the script exits with a `[DATA REQUIRED]` message that names the expected path and points back to the README's "Pipeline Reproduction" section, rather than crashing deep inside a plotting call with a confusing traceback. For the determinism guarantees that make byte-stable upstream outputs possible, see [Seeded Determinism & Environment](19-seeded-determinism-and-environment).

```mermaid
flowchart TD
    A["python code/06_make_figures_and_tables.py"] --> B{"results/stage1/<br/>wu_epithelial_pseudobulk.csv exists?"}
    B -- "No" --> C["SystemExit with<br/>[DATA REQUIRED] message"]
    B -- "Yes" --> D["make_fig1() … make_fig6()<br/>render 6 figures × 2 formats"]
    D --> E["build_supp_tables()<br/>write 11-sheet .xlsx"]
    E --> F["Console confirmation:<br/>All Figures & Supplementary Tables Generated"]
```

Each `make_figN()` function is deliberately self-contained — it loads its own inputs, composes its panels, saves, and closes its figure — so you can also render a single figure during debugging by importing the module and calling, for example, `make_fig3()` alone in a REPL or notebook. Every successful render prints a one-line confirmation (`Saved Fig1` … `Saved Fig6`), giving you a cheap progress log and a way to verify which artifacts are fresh.

Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L921-L940), [README.md](README.md#L34-L47)

## One Global Style Contract

Before any figure is drawn, the script sets **matplotlib rcParams** — a global settings dictionary that governs every subsequent plot. Two choices here matter for reproducibility. First, `matplotlib.use("Agg")` is called *before* `pyplot` is imported, forcing the non-interactive Agg backend so the script renders identically on headless servers with no display. Second, the base font size (8.5 pt), tick sizes, and 300 dpi are fixed once, so all six figures share consistent typography without per-panel overrides.

| rcParams key | Value | Effect on output |
|---|---|---|
| `font.sans-serif` | DejaVu Sans, Arial, Helvetica | Font fallback chain across operating systems |
| `font.size` / `axes.labelsize` | 8.5 | Journal-typical base text size |
| `axes.titlesize` | 9.5 | Slightly larger panel titles |
| `xtick/ytick.labelsize` | 7.8 | Compact tick labels |
| `legend.fontsize` | 7.5 | Compact legends |
| `axes.spines.top/right` | False | Open-frame panels (modern journal style) |
| `figure.dpi` / `savefig.dpi` | 300 | Print-resolution raster export |

Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L5-L14), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L29-L42)

Alongside rcParams, the script defines seven named color constants (navy, teal, orange, red, slate, light, gold) used consistently across every figure — for example, HDAC-related perturbations render in red, JAK/STAT-related ones in navy, and normal-epithelial references in teal. A small helper, `panel_label()`, standardizes the bold A/B/C/D letter placed at a fixed offset outside each axes plus a left-aligned bold panel title, which is what gives the composite figures their uniform multi-panel anatomy.

| Constant | Hex | Typical semantic role |
|---|---|---|
| `C_NAVY` | #1F4E78 | TNBC / Geneformer series |
| `C_TEAL` | #2A9D8F | Normal epithelium / scTenifoldKnk series |
| `C_ORANGE` | #E76F51 | ER+ / directional-shift bars |
| `C_RED` | #9B2226 | HDAC perturbations / observed hits |
| `C_SLATE` | #5C677D | Null distributions / background series |
| `C_LIGHT` | #D9E2EC | Null boxplot fills |
| `C_GOLD` | #E9C46A | HER2+ / tertiary series |

Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L44-L51), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L54-L58)

## The Six Figures: One Self-Contained Function Each

Every figure function follows the identical rhythm: read CSV/JSON inputs → build a figure with `GridSpec` (matplotlib's subplot layout manager, which here splits each page into a 2×2 or 2×3 grid of panels) → save the *same in-memory figure twice* with `bbox_inches="tight"`, once as a 300-dpi PNG for quick viewing and once as vector PDF for submission → close the figure to free memory. Here is the complete inventory:

| Figure | Function | Layout | Primary inputs | Output files |
|---|---|---|---|---|
| Fig 1 | `make_fig1()` | 2×3, 6 panels | Stage 1 pseudobulk CSVs + stats JSONs | `Fig1_epithelial_app_suppression.{png,pdf}` |
| Fig 2 | `make_fig2()` | 2×2, 4 panels | Stage 2 summary JSON + null CSV | `Fig2_geneformer_benchmark.{png,pdf}` |
| Fig 3 | `make_fig3()` | 2×2, 4 panels | Stage 3 summaries + Stage 2 per-gene shifts | `Fig3_sctenifold_comparison.{png,pdf}` |
| Fig 4 | `make_fig4()` | 2×3, 5 panels | Stage 4 CRISPR/compound/cell-line CSVs + benchmark JSON | `Fig4_lincs_empirical_groundtruth.{png,pdf}` |
| Fig 5 | `make_fig5()` | 2×2, 5 panels (one nested) | Stage 5 diagnostics CSVs/JSON + Stage 4 JSON | `Fig5_inductive_bias_and_benchmark.{png,pdf}` |
| Fig 6 | `make_fig6()` | 2×4 (images + drawn table) | Stage 2–5 summaries + `figures/qpcr/*.png` | `Fig6_experimental_rtqpcr_validation.{png,pdf}` |

Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L61-L233), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L236-L367), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L370-L476), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L479-L632), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L635-L757), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L760-L864)

**What each figure renders.** Figure 1 is a composite: Panel A is not a data plot at all but a drawn schematic of the four-stage benchmarking design, built from rounded `FancyBboxPatch` boxes connected by arrows; Panels B–F plot epithelial APP4 across breast subtypes in the Wu and Pal cohorts, HDAC1/2/3 expression bars with Mann–Whitney significance brackets, TCGA purity-adjusted ESR1 slopes, and target detection rates. Note that Panel F's detection percentages are **static literals in the code**, whereas the P-values annotated in Panels B–E are read live from the Stage 1 stats JSONs — a distinction to remember if you re-derive upstream numbers.
Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L71-L96), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L117-L228)

Figures 2, 3, and 5 are the **null-calibrated benchmark visuals** (their statistical logic is covered in [Rank-Matched Null Design](12-rank-matched-null-design) and [Empirical P-Value Calibration](13-empirical-p-value-calibration)). Each pairs boxplots of null distributions against bars or points for observed perturbations: Figure 2 compares Geneformer shifts and percentile ranks against rank- and cardinality-matched nulls (with `*` and `†` significance glyphs); Figure 3 overlays observed scTenifoldKnk displacement percentiles on 100 out-degree-matched random knockouts and adds a log–log scatter of per-gene shifts with rasterized points to keep the PDF small; Figure 5 plots the opposing inductive-bias correlations, raw versus OLS-residualized cross-method ρ, and a five-series comparison of virtual knockouts against empirical drug profiles.
Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L257-L362), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L386-L471), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L652-L752)

Figure 4 is the **empirical ground-truth figure**, combining a scatter of all 53 L1000 CRISPR knockouts, a waterfall of 1,760 compounds with individually annotated HDAC inhibitors, an `imshow`-rendered component heatmap (the matplotlib function for matrix-as-image heatmaps), a breast-cell-line coverage matrix where non-profiled cells are explicitly marked "NP", and genome-wide Spearman concordance bars for drugs versus CRISPR. Its panels depend on [CRISPR & Compound Screen Matching](15-crispr-and-compound-screen-matching) and [Cross-Modal Benchmark Alignment](16-cross-modal-benchmark-alignment).
Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L488-L627)

> [!TIP]
> Notice the pattern `fig.savefig(png_path)` immediately followed by `fig.savefig(pdf_path)`: matplotlib re-renders the same figure object for each call, so you get raster and vector versions from one composition pass — no duplicated layout code. `bbox_inches="tight"` recomputes margins per format, which is why the two files can differ slightly in whitespace.

## Figure 6: External Images and a Drawn Summary Table

Figure 6 is the only figure that consumes assets beyond Stage 1–5 outputs. Its top row loops over four expected files in `figures/qpcr/` (`HLA-A.png`, `B2M.png`, `TAP1.png`, `PSMB8.png`) and embeds each with `mpimg.imread`. Critically, the code checks `os.path.exists()` first: if an image is absent, the panel renders a centered "(RT-qPCR image not bundled)" placeholder instead of failing. This graceful degradation means the entire publication pipeline remains runnable even before someone manually places the wet-lab validation images.

> [!TIP]
> The qPCR images are the *only* inputs in Stage 6 that are not generated by code — they are manual wet-lab assets. Keep them out of any automated re-render assertions, and rely on the placeholder text to spot missing panels during CI-style checks.

The bottom half of Figure 6 is likewise unusual: rather than a chart, it draws a **summary comparison table** directly onto an axes using `patches.Rectangle` cells and manually positioned text — six modality rows (Geneformer single/combo KO, scTenifoldKnk, L1000 CRISPR, L1000 drugs, RT-qPCR) against five evaluation columns. Importantly, the numeric cells are not hardcoded: the function first extracts P-values, percentile ranges, and top-100 hit counts from the Stage 2–5 summary JSONs and CSVs, then formats them into the table strings, so the figure self-updates whenever upstream results change.
Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L769-L785), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L795-L859)

## Compiling Supplementary Tables S1–S11

The final function, `build_supp_tables()`, assembles one Excel workbook — `supplementary/Supplementary_Tables.xlsx` — using `pd.ExcelWriter` with the openpyxl engine. Two data transformations happen here. First, the flat CSV inputs (pseudobulk tables, null summaries, LINCS tables, diagnostics, bootstrap CIs) are written to sheets essentially as-is. Second, the two nested JSON summaries (Geneformer and scTenifoldKnk) are **flattened** by explicitly projecting each perturbation's fields into a row of a DataFrame; the loop deliberately skips each JSON's `_meta` bookkeeping key so no metadata row leaks into the published table. The drug sheet is truncated to the top 200 hits by rank rather than all 1,760 compounds.

| Sheet | Content | Source stage |
|---|---|---|
| `S1_Wu_Epithelial_Pseudobulk` / `S2_Pal_Epithelial_Pseudobulk` | Per-sample pseudobulk APP metrics | Stage 1 |
| `S3_TCGA_APP_Methylation` | TCGA antigen-presentation methylation table | Stage 1 |
| `S4_Geneformer_Perturbations` / `S5_Geneformer_115_Nulls` | Flattened perturbation stats + full null distribution | Stage 2 |
| `S6_scTenifoldKnk_Benchmark` | Flattened displacement/percentile stats | Stage 3 |
| `S7_LINCS_MCF7_53_CRISPR` / `S8_LINCS_MCF7_Top200_Drugs` / `S9_Breast_Lines_HDACi_JAKi` | Empirical ground-truth tables | Stage 4 |
| `S10_Bias_Residualization` / `S11_Meta_and_Bootstrap_CI` | Diagnostics and 95% CIs | Stage 5 |

Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L867-L918), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L884)

## Verifying and Exploring Outputs

A complete, successful run prints six `Saved FigN` lines, the workbook path, and a final `=== All Figures & Supplementary Tables Generated ===` banner — twelve figure files plus one Excel workbook in total. To go deeper, inspect the exact sheet schemas and file naming in [Output Artifact Reference](21-output-artifact-archive) (catalog id `21-output-artifact-reference`), review the upstream statistical guarantees in [Meta-Analysis & Bootstrap Intervals](18-meta-analysis-and-bootstrap-intervals), or start from the top with [Six-Stage Pipeline Architecture](4-six-stage-pipeline-architecture). For a first hands-on pass, the Quick Start guide at [Quick Start](2-quick-start) shows how to obtain the derived tables without downloading raw sequencing data.
