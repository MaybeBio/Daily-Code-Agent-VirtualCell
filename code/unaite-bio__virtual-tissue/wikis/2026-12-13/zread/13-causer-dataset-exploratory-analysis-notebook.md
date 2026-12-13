

This page documents `notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb` — the repository's only notebook and the working exploratory analysis (EDA) for the **Causer et al. 2023** head-and-neck study (DOI: [10.1038/s41698-023-00444-2](https://doi.org/10.1038/s41698-023-00444-2)). Within the documentation's *Data Landscape* section, this notebook sits downstream of the anchor dataset audits ([Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc), [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology)) and answers a concrete empirical question: **can Visium RNA spots and CODEX protein measurements from the same Causer sample be spatially aligned well enough to study RNA–protein agreement?** The notebook is a 58-cell investigation that ingests raw Visium and CODEX exports, quality-checks each modality independently, then systematically tests four cross-modality alignment strategies before settling on image-based registration.

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L4-L9), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L1276-L1293)

## Notebook at a Glance

The notebook runs on the repository's `virtual-tissue` conda kernel (Python 3.11.17), matching the reproducible environment described in [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock). It is committed in a clean state: every cell has `execution_count: null` and empty `outputs`, meaning results are reproducible only by re-execution, not inspection. The workflow has three phases — **ingestion**, **single-modality QC**, and **cross-modality alignment** — summarized below.

```mermaid
flowchart TD
    A["Causer et al. 2023 data<br/>(../../data/Causer_et_al_2023)"] --> B["Visium loader<br/>S01_MAR21 · S01_SEP21 · P5"]
    A --> C["CODEX cell table<br/>measurement_cell_S01_2_8_9.tsv"]
    B --> D["Concatenated Visium AnnData<br/>5,566 spots × 17,943 genes"]
    C --> E["CODEX AnnData<br/>53,697 cells × 12 markers"]
    D --> F["Visium QC<br/>depth check, marker-gene panel"]
    E --> G["CODEX QC<br/>log1p histograms, spatial binning, co-occurrence"]
    F --> H{"Sample selection"}
    G --> H
    H -->|"MAR21 chosen"| I["Cross-modality alignment"]
    I --> I1["Outline fit: Dice sweep<br/>5 pieces × 2 flips × 120 angles"]
    I --> I2["Content check:<br/>PanCK vs keratin RNA ρ"]
    I --> I3["Label check:<br/>carcinoma-vs-lymphocyte AUC"]
    I --> I4["Nuclear check:<br/>CODEX cells vs haematoxylin ρ"]
    I1 --> J["Image registration<br/>masked NCC: DAPI vs haematoxylin"]
    I2 --> J
    I3 --> J
    I4 --> J
    J --> K["RGB overlay verification"]
```

| Phase | Notebook sections | Core outcome |
|---|---|---|
| Ingestion | Loading in the Visium/Codex | Two AnnData objects with spatial coordinates |
| Single-modality QC | Inspecting Visium patching → Codex markers co-occurrence | SEP21 judged too shallow; CODEX background markers identified |
| Cross-modality alignment | Placing CODEX cells on MAR21 Visium → Image-based registration | Rigid alignment rejected for content; NCC registration implemented |

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L12-L39), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L1276-L1293)

## Data Assets and the Ingestion Layer

The notebook expects data at `../../data/Causer_et_al_2023` — a directory **outside the repository**, so this notebook is a documented analysis recipe rather than a self-contained artifact. Three Visium libraries are catalogued (`S01_MAR21`, `S01_SEP21`, `P5`) alongside one CODEX directory (`CODEX_S01`). A local `load_visium()` helper rebuilds a standard Scanpy spatial object from 10x outputs: `filtered_feature_bc_matrix.h5` for counts, `tissue_positions_list.csv` for pixel coordinates, `scalefactors_json.json`, and the hires H&E image. The three libraries are then concatenated into one AnnData of **5,556 spots × 17,943 genes** (with sample labels and unique barcodes), giving the notebook a unified RNA surface to query.

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L56-L88)

| Asset | Format | Parsed into | Key dimensions |
|---|---|---|---|
| 3 × Visium libraries (MAR21, SEP21, P5) | 10x h5 + spatial CSV/PNG/JSON | Concatenated AnnData `vis` | 5,566 spots × 17,943 genes |
| `measurement_cell_S01_2_8_9.tsv` | Tab-separated CODEX per-cell export | AnnData `codex` | 53,697 cells × 12 markers |
| `Experiment_240522_Jaz(8_9).qptiff` | 4-level pyramid TIFF | Level-3 array (12 × 1188 × 1416) | 4 MB vs 711 MB full resolution |
| `pathologist_annotations_MAR21.csv` | CSV keyed by barcode | `mar21.obs["pathologist"]` | Per-spot histological labels |

The CODEX ingestion is deliberately defensive. The raw export contains **268,489 rows including four repeated header rows** and duplicates; after filtering and `drop_duplicates()` it yields **53,697 unique cells**. Metadata columns (`Image`, `Name`, `Class`, `Parent`, `ROI`) are separated from numeric columns, and the 12-marker panel is discovered dynamically from column names rather than hard-coded. Each marker carries per-compartment statistics (nucleus gets max/mean/min/range/std dev/sum; cytoplasm and cell get max/mean/min/std dev), plus 12 morphology columns (area, perimeter, circularity, calipers, eccentricity). The final `codex` AnnData places **Cell means in `X`**, nucleus/cytoplasm means in `layers`, morphology in `obs`, and micrometre centroids in `obsm["spatial"]` — with var names shortened from flow-cytometry fluorophore codes (`CD8-BX026` → `CD8`).

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L92-L146)

> [!TIP]
> The notebook stores CODEX intensities as raw 8-bit values (0–255) with no normalization. This is flagged inline as a caveat — the 8-bit quantization depresses dynamic range, and the large CD8/CD3e totals later turn out to be background, not biology. Any downstream reuse of this AnnData must respect those scale assumptions.

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L143-L146)

## Single-Modality Quality Control

### Visium: depth decides the sample

Gene-level statistics (mean UMI per spot, percent of spots detecting each gene, expression rank) are computed identically for MAR21 and SEP21, then restricted to a 14-gene panel deliberately chosen to mirror the CODEX protein panel (KRT5/KRT14/KRT13/KRT8/KRT18/MKI67/CD68/HLA-DRA/LAMP1/PTPRC/CD4/CD3E/CD8A/MS4A1). The decisive observation: **SEP21 shows much lower mean UMI**, which the author cross-checks against the original study's `SEP21_OPSCC_analysis.Rmd` on the source repository — SEP21 is pure tumour whereas MAR21 also contains healthy tissue. The conclusion is recorded explicitly as a design decision: *preferentially align MAR21 with CODEX*. This kind of documented dead-end is exactly what makes the notebook valuable as a data-landscape audit rather than a polished pipeline.

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L186-L219), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L237-L276)

### CODEX: background detection and spatial sanity

Marker QC proceeds through three complementary views. First, **log1p histograms per marker** hunt for the bimodal shape (large background peak + separated signal peak) that validates thresholding; CD8 and CD3e fail this test, confirming their earlier high counts as background. Second, **25 µm spatial binning** (chosen with a note that 55 µm would match the Visium spot diameter) averages per-marker intensity onto a tissue map, revealing an immune/macrophage-rich upper-right lobe (CD68, CD45, CD107a), a CD4 T-cell-rich lower-left lobe (CD4, CD45RO, HLA-DR), and a grid-like imaging artefact on CD45RO/HLA-DR. Third, a **Spearman correlation clustermap** (DAPI excluded) plus a PanCK-stratified median table runs the biological sanity check that tumour cells (PanCK-high) should not carry immune markers — the observed CD8-in-tumour and CD20-vs-PanCK correlations are flagged as probable spillover/autofluorescence. A PanCK-positive threshold of `log1p > 1.2` (≈2.3 raw, the valley between bimodal peaks) is derived here and reused throughout the alignment experiments.

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L360-L386), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L404-L441), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L459-L480)

## The Alignment Investigation: Four Strategies Under Test

The second half of the notebook is a methodical falsification exercise. The author prepares common ground first: a binary tissue mask from the MAR21 hires H&E (grey-level threshold, fiducial-frame removal, morphological cleanup) resolved into contiguous tissue **pieces** via dilation + connected components; pathologist annotations joined onto Visium spots and cross-tabulated against pieces (establishing that **piece 2 is the tumour — the section CODEX imaged — and piece 1 is likely healthy soft-palate control**); and a CODEX tissue mask built from DAPI + PanCK signal, stored as micrometre-scale points so rigid transforms are pure matrix math. Three helper functions (`rot_flip`, `rasterise`, `best_shift`) then let any orientation of the CODEX mask be scored against any H&E piece by Dice coefficient via FFT convolution.

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L505-L534), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L603-L617), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L654-L724)

| # | Strategy | Signal pair | Metric | Verdict recorded in notebook |
|---|---|---|---|---|
| 1 | Outline fit | CODEX tissue mask vs H&E tissue mask | Dice over 5 pieces × 2 flips × 120 angles (1,200 orientations) | Piece 2 fits very well — but shape match ≠ content match |
| 2 | Content check | CODEX PanCK pseudo-spots vs Visium keratin score (KRT5/14/13) | Spearman ρ, cells aggregated within 27.5 µm spot radius, ≥3 cells/spot | **ρ ≈ 0.03 even at best outline orientation — rigid alignment fails on content** |
| 3 | Label check | CODEX PanCK+ fraction vs pathologist carcinoma/lymphocyte labels | ROC AUC per orientation | Peak 0.84 at 204° no-flip, but mirrored 345° reaches ~0.95 with free shift — **orientation not settled** |
| 4 | Nuclear density | CODEX cell count per spot vs H&E haematoxylin (rgb2hed) | Spearman ρ incl. null distribution + ±300 µm shift sweeps | Used as an independent, gene-free cross-check |
| 5 | Image registration | CODEX DAPI (warped) vs H&E haematoxylin (fixed) | Masked phase cross-correlation (NCC), angles 198–220° at 0.5° steps | Final chosen method; verified by pink/green/white RGB overlay |

Strategy 2 is the pivotal negative result. The pseudo-spot aggregation is carefully engineered — a `cKDTree` maps every transformed CODEX cell to its nearest Visium spot within 27.5 µm (the spot radius), per-spot PanCK means require ≥3 cells, and the keratin RNA score is computed non-destructively via `normalize_total(target_sum=1e4, inplace=False)`. Yet even the best-by-content orientation yields near-zero correlation, and the notebook states plainly that "rigid alignment does not put CODEX cells over the matching tissue," while noting this doesn't prove the sections differ in content — it may need custom fitting. Strategy 3 then introduces the cleverest proxy: instead of gene expression, it asks whether PanCK+ cells land on spots the pathologist labelled *Invasive carcinoma* versus *Lymphocytes*, yielding the 204° peak with the honest caveat that a mirrored orientation also scores highly once translation is free.

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L746-L776), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L794-L847), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L865-L897), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L918-L934), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L955-L995)

### From sweep to registration

The final section graduates from point-set heuristics to **intensity-based registration**. The CODEX DAPI channel is warped into a padded crop around piece 2 using an inverse-map `skimage.transform.warp` that shares the exact rotation convention with the earlier point transforms, then `skimage.registration._masked_phase_cross_correlation.cross_correlate_masked` finds the best translation within ±60 px (±197 µm) for each angle in a fine 198–220° scan. The routine reports the fitted angle, shift, NCC score, and — importantly for provenance — **how far the tissue centre moved relative to the outline fit**. A closing RGB overlay (H&E haematoxylin in pink, CODEX DAPI in green, agreement in white) compares the outline fit at 204° against the image fit visually.

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L1106-L1130), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L1148-L1242), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L1260-L1272)

> [!TIP]
> Note the disciplined null-modeling pattern repeated across strategies: every reported correlation comes with a median and 95th percentile computed over *all* candidate orientations (e.g., haematoxylin ρ null distribution, shift-sweep heatmaps with the zero-shift point marked). This is what elevates the notebook from "I found a good alignment" to "I can say whether a good alignment was expected by chance" — a pattern worth copying for the benchmark's own negative-control design (see [Splits, Perturbations and Negative Controls](16-splits-perturbations-and-negative-controls)).

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L1066-L1088), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L1106-L1130)

## Why This Notebook Matters for the Benchmark

Three durable conclusions emerge. First, **Visium–CODEX pseudo-spot aggregation works mechanically** (spot-radius KD-tree binning, minimum-cell gating, non-destructive normalization are all reusable utilities) but **rigid transformation alone does not produce usable RNA–protein correspondence** for this sample — a concrete instance of the modality-integration risks the benchmark is designed to quantify (see [Modality Complementarity: H&E, Visium, PhenoCycler](7-modality-complementarity-hande-visium-phenocycler)). Second, **content verification must be independent of shape verification**: outline Dice succeeded spectacularly while content correlation failed, and the notebook explicitly plots the Dice-vs-ρ relationship to test "does a better outline fit mean better content agreement?" Third, the **keratin-vs-PanCK gene/protein pair is identified as the most promising RNA–protein anchor** for this dataset, since keratin transcripts dominate the RNA panel — a candidate pairing directly relevant to the discordance-recovery questions in [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests).

| Reusable pattern | Where demonstrated | Transferable to |
|---|---|---|
| Multi-source Visium loader returning unified AnnData | `load_visium()` + `sc.concat` | Data infrastructure roadmap |
| Defensive TSV ingestion (header/duplicate scrubbing, dynamic panel discovery) | CODEX cell table parsing | Any vendor per-cell export |
| Spot-radius pseudo-spot aggregation via KD-tree | `pseudo_spots()`, `auc_for()` | Cross-platform spot-level fusion |
| Orientation sweeps with null percentiles | Dice/ρ/AUC/haematoxylin sweeps | Negative-control calibration |
| Masked NCC registration with inverse-map warping | `register()`, `overlay()` | Final H&E↔CODEX transform |

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L821-L847), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L885-L897), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L1148-L1242)

## Running the Notebook

To reproduce: activate the `virtual-tissue` conda environment (see [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock)), place the Causer et al. 2023 data at `data/Causer_et_al_2023/` two levels above the notebook with the Visium library folders, `CODEX_S01/` and the pathologist annotation CSV laid out as the path constants expect, then execute top-to-bottom — the cells are strictly sequential, with `mar21`, `codex`, `results`, and the mask variables all carrying state forward. The alignment sweeps (1,200 orientations with FFT convolution per candidate) are the only compute-heavy cells. Note that the image-registration cell imports a private skimage API (`skimage.registration._masked_phase_cross_correlation`), which is a version-sensitivity worth pinning against `conda-lock.yml`.

Sources: [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L56-L60), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L746-L762), [Christian_Causer_et_al_2023.ipynb](/notebooks/Christian_EDA/Christian_Causer_et_al_2023.ipynb#L1216-L1216)

## Where to Go Next

This notebook is the empirical bridge between the *Data Landscape* and *Benchmark Design* chapters. To see how the same-section pairing problem generalizes, read [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc) and [Public Supporting Dataset Landscape](11-public-supporting-dataset-landscape); to see how these alignment mechanics feed the planned pipeline, continue to [Data Infrastructure Roadmap](17-data-infrastructure-roadmap) and [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods). For the evaluation side of RNA–protein agreement hinted at by the PanCK/keratin analysis, proceed to [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information).
