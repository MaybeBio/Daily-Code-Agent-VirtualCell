# UMAP and Figure Notebooks

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [plotting/spatial_generalization_figure_4.ipynb](plotting/spatial_generalization_figure_4.ipynb)
- [plotting/tissue_generalization_figure_2.ipynb](plotting/tissue_generalization_figure_2.ipynb)

</details>



The `umaps/` and `plotting/` directories contain the infrastructure for visualizing high-dimensional model embeddings and generating publication-quality figures. These notebooks bridge the gap between raw model outputs (embeddings, predictions, and metrics) and biological interpretation.

## Overview of Visualization Infrastructure

Heimdall utilizes a combination of `scanpy` for single-cell specific plotting (UMAPs, dotplots) and `seaborn`/`matplotlib` for statistical benchmarking (boxplots, bar charts). The notebooks are designed to ingest data from two primary sources:
1.  **WandB (Weights & Biases):** Metrics and experiment metadata are pulled using the `wandb` API to compare model performances across sweeps [plotting/tissue_generalization_figure_2.ipynb:26-36]().
2.  **Model Embeddings:** Latent representations extracted from the `HeimdallModel` are processed to visualize how different tokenization strategies (Fg/Fe/Fc) cluster biological entities [plotting/tissue_generalization_figure_2.ipynb:65-71]().

### Data Flow for Figure Generation

The following diagram illustrates how experimental results are transformed into figures.

**Figure Generation Pipeline**
```mermaid
graph TD
    subgraph "Experiment Execution"
        A["HeimdallTrainer"] -- "Logs Metrics" --> B[("WandB Cloud")]
        A -- "Saves Checkpoints" --> C["Model Embeddings (.pt/.h5ad)"]
    end

    subgraph "Visualization Layer"
        D["wandb.Api()"] -- "Fetch Runs" --> E["plotting/figure_notebooks"]
        F["scanpy.read_h5ad()"] -- "Load Latents" --> G["umaps/notebooks"]
    end

    subgraph "Output"
        E -- "Statistical Analysis" --> H["Publication Figures (PDF/SVG)"]
        G -- "Clustering/Projection" --> I["Tissue/Spatial UMAPs"]
    end

    style A stroke-width:2px
    style E stroke-width:2px
    style G stroke-width:2px
```
Sources: [plotting/tissue_generalization_figure_2.ipynb:26-36](), [plotting/spatial_generalization_figure_4.ipynb:12-33]()

---

## Publication Figure Notebooks

The `plotting/` directory contains specific notebooks dedicated to reproducing the figures found in the Heimdall manuscript. These notebooks implement consistent styling, including specific font handling (Arial) and color palettes for model comparisons [plotting/tissue_generalization_figure_2.ipynb:54-62]().

### Figure 2: Tissue Generalization
This notebook (`tissue_generalization_figure_2.ipynb`) focuses on benchmarking different foundation models (scBERT, scGPT, UCE, scFoundation, Geneformer) across various tissue types.
*   **Method Comparisons:** It defines a standard `method_order` and `fg_order` to ensure consistent color mapping across plots [plotting/tissue_generalization_figure_2.ipynb:65-71]().
*   **Statistical Testing:** Implements `ttest_rel` and `wilcoxon` tests to determine the significance of performance gains between Heimdall configurations and baselines [plotting/tissue_generalization_figure_2.ipynb:35-36]().

### Figure 4: Spatial Generalization
This notebook (`spatial_generalization_figure_4.ipynb`) analyzes model performance on spatial transcriptomics tasks, such as cell-cell interaction (CCI) and spatial cell type annotation.
*   **Grouped Comparisons:** Includes the `plot_mcc_grouped` function, which generates bar plots comparing Matthews Correlation Coefficient (MCC) across different gene sets (e.g., "All genes" vs "Expressed genes") [plotting/spatial_generalization_figure_4.ipynb:74-83]().
*   **Hatching Logic:** Uses textures (hatches) to encode settings (e.g., `///` for expressed genes) while using colors to encode model identities [plotting/spatial_generalization_figure_4.ipynb:127-130]().

**Mapping Plotting Logic to Code Entities**
```mermaid
graph LR
    subgraph "Notebook Logic"
        direction TB
        N1["plot_mcc_grouped()"]
        N2["method_palette"]
        N3["fg_color_map"]
    end

    subgraph "Heimdall Config Space"
        direction TB
        C1["fg: identity/esm2/gene2vec"]
        C2["fe: binning/continuous"]
        C3["tasks: mcc/accuracy/f1"]
    end

    N1 -- "Visualizes" --> C3
    N2 -- "Colors by" --> C1
    N3 -- "Colors by" --> C1
```
Sources: [plotting/spatial_generalization_figure_4.ipynb:70-87](), [plotting/tissue_generalization_figure_2.ipynb:65-71]()

---

## UMAP and Embedding Analysis

The `umaps/` directory contains notebooks for qualitative analysis of the latent space. These tools allow researchers to inspect whether the model's internal representations capture meaningful biological hierarchies.

### Tissue and Spatial UMAPs
*   **`tissue_umaps.ipynb`**: Visualizes cell embeddings across different tissues. It checks if cells of the same type cluster together regardless of the tissue of origin, or if batch effects dominate.
*   **`spatial_umaps.ipynb`**: Focuses on spatial datasets (e.g., MERFISH, Visium). It often overlays model embeddings with physical coordinates to see if latent clusters correspond to anatomical structures.

### Key Implementation Details
The notebooks utilize `scanpy`'s embedding suite:
1.  **Preprocessing:** PCA is typically run on the model-extracted embeddings before computing the neighborhood graph.
2.  **Leiden Clustering:** Used to identify de novo clusters in the latent space.
3.  **Visualization:** `sc.pl.umap` is used with `frameon=False` for publication-ready outputs [plotting/spatial_generalization_figure_4.ipynb:50-51]().

**Embedding Visualization Workflow**
| Step | Code/Tool | Purpose |
| :--- | :--- | :--- |
| **Extraction** | `HeimdallTrainer` | Generate latent vectors for a validation set. |
| **Loading** | `sc.read_h5ad` | Load embeddings into an AnnData object. |
| **Projection** | `sc.pp.neighbors` | Compute connectivity in high-dimensional space. |
| **Reduction** | `sc.tl.umap` | Project connectivity into 2D for visualization. |
| **Plotting** | `sc.pl.umap` | Color by `cell_type`, `batch`, or `tissue`. |

Sources: [plotting/spatial_generalization_figure_4.ipynb:43-52](), [plotting/tissue_generalization_figure_2.ipynb:54-62]()

---

## Statistical Utilities and Plotting Standards

To ensure scientific rigor, the figure notebooks include standardized statistical processing:
*   **Font Embedding:** To ensure PDF/SVG compatibility with Adobe Illustrator, `pdf.fonttype` is set to `42` [plotting/spatial_generalization_figure_4.ipynb:43-44]().
*   **Multi-test Correction:** Uses `statsmodels.stats.multitest.multipletests` (e.g., Benjamini-Hochberg) when comparing performance across dozens of tasks or datasets [plotting/spatial_generalization_figure_4.ipynb:22]().
*   **Baseline Visualization:** The `plot_mcc_grouped` function supports drawing horizontal lines for "Linear Baselines," allowing for immediate visual comparison against non-transformer models [plotting/spatial_generalization_figure_4.ipynb:165-175]().

Sources: [plotting/spatial_generalization_figure_4.ipynb:21-23](), [plotting/spatial_generalization_figure_4.ipynb:100-103](), [plotting/spatial_generalization_figure_4.ipynb:165-175]()

---