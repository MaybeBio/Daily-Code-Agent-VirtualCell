# Benchmarking zero-shot single-cell foundation models for batch robustness

## Motivation

My interest in this project comes from my previous work on batch correction in Cell Painting, where technical variability can affect the interpretation of image-based cellular morphology profiles. I wanted to explore how the same problem is addressed in a different type of biological data: single-cell transcriptomics.

Although the sources of technical variation differ between microscopy and RNA sequencing, the underlying challenge is similar: how can we reduce batch effects without losing meaningful biological information?

I was particularly interested in whether pretrained foundation models could learn cell representations that are naturally robust to batch effects, and how they would compare to more traditional approaches. This project allowed me to build on my Cell Painting experience while gaining hands-on experience with single-cell RNA-seq analysis, pretrained transformers and quantitative benchmarking.

## Project overview

I compared three pretrained single-cell foundation models — **Geneformer, scGPT and scFoundation** — against two conventional baselines, PCA and Harmony, using a public human pancreas scRNA-seq dataset. I used the foundation models in a zero-shot setting, without fine-tuning.

**Research question:** How well do pretrained single-cell foundation model embeddings reduce batch-associated variation while preserving biological cell-type identity?

![Batch correction versus biological conservation](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/raw/HEAD/figures/benchmark_tradeoff.png)

## What I found

- Harmony achieved the highest overall score (0.810), compared with PCA (0.696).
- scFoundation was the highest-scoring foundation model (0.653) and had the strongest biological conservation among the three.
- Geneformer had the highest aggregate batch score among the foundation models (0.661), but the lowest biological conservation (0.467).
- scGPT had the highest batch ASW among the foundation models (0.878).
- Reducing high-dimensional embeddings to 50 principal components preserved the main conclusions.

For me, the most interesting result was that the conventional approaches outperformed the frozen foundation model embeddings overall. It reinforced the importance of choosing methods based on the biological task and validating them quantitatively, rather than assuming pretrained models will automatically be more robust to technical variation. These findings are specific to the dataset and model configurations tested.

## Dataset

The public pancreas dataset is used in the scIB benchmark. A documented download with the matching dimensions and metadata is available via [the scvi-tools reference mapping tutorial](https://docs.scvi-tools.org/en/latest/tutorials/notebooks/multimodal/scarches_scvi_tools.html) ([H5AD file](https://exampledata.scverse.org/scvi-tools/pancreas.h5ad)).

| Property | Full dataset | Benchmark subset |
|---|---:|---:|
| Cells | 16,382 | 3,000 |
| Genes | 19,093 | 19,093 |
| Batch labels | 9 | 5 |
| Cell types | 14 | 6 |

The subset includes inDrop1–4 and Smart-seq2, and six shared cell types: alpha, beta, delta, gamma, ductal and activated stellate. Four batches failed the nonnegative integer count check; restricting to eligible batches simplifies input compatibility. A stratified sample of 3,000 cells from 9,223 eligible cells was drawn by batch × cell type (random seed 42). All methods use the identical cells in identical order.

![Cell-type distribution across batches](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/raw/HEAD/figures/dataset_composition.png)

## Methods

| Method | Input and representation | Dimensions | Batch labels used? |
|---|---|---:|---|
| PCA | Library-size normalized, log-transformed, 2,000 highly variable genes; scaled and projected | 50 | No |
| Harmony | Integration of PCA coordinates | 50 | Yes |
| Geneformer-V1-10M | Gene ranking by expression relative to corpus medians; penultimate-layer mean pooling, up to 2,048 tokens | 256 | No |
| scGPT whole-human | 51-bin quantization; seeded subsampling to 1,200 tokens including CLS; L2-normalized CLS vector | 512 | No |
| scFoundation | 19,264-gene ordered input, zero-fill missing genes; standard cell mode (ce), all pooling, target t4 | 3,072 | No |

Geneformer mapped 17,268 original genes (90.44%), scGPT matched 18,160 (95.11%), and scFoundation matched 17,322 (90.72%). Geneformer and scGPT use lightweight custom inference code with public pretrained weights. scFoundation uses the official inference script and a third-party checkpoint mirror whose SHA-256 is verified. For the Tesla T4 GPU, attention queries were computed in chunks of 512 while retaining all keys and values, with float32 inference; the full run finished in approximately 17 minutes. No foundation model was fine-tuned.

## Evaluation

Euclidean distances were computed on the saved cell embeddings (not on UMAP). Four scores in [0, 1] were calculated; higher is better.

- **Batch ASW:** average across cell types of 1 minus the mean absolute silhouette width for batch labels within each type.
- **Batch mixing:** custom 15-neighbor score within cell types; 1 minus total-variation distance between local batch proportions and the available batch proportions excluding the query cell, averaged across cells and types. Finite neighborhoods imply sampling variability.
- **Cell-type ASW:** mean cell-type silhouette rescaled from [-1, 1] to [0, 1].
- **Cell-type purity:** fraction of the 15 nearest neighbors sharing the query cell's type, averaged equally across cell types.

Batch correction and biological conservation average the two corresponding metrics. Overall score is the mean of those two category scores, a project-specific equal-weight composite rather than an official scIB score.

## Results

| Method | Batch ASW | Batch mixing | Cell-type ASW | Cell-type purity | Batch score | Biology score | Overall |
|---|---:|---:|---:|---:|---:|---:|---:|
| Harmony | 0.944 | 0.689 | 0.635 | 0.971 | 0.817 | 0.803 | 0.810 |
| PCA | 0.844 | 0.382 | 0.589 | 0.971 | 0.613 | 0.780 | 0.696 |
| scFoundation | 0.807 | 0.394 | 0.547 | 0.864 | 0.601 | 0.706 | 0.653 |
| scGPT | 0.878 | 0.437 | 0.510 | 0.714 | 0.658 | 0.612 | 0.635 |
| Geneformer | 0.832 | 0.489 | 0.442 | 0.492 | 0.661 | 0.467 | 0.564 |

![Four benchmark metrics](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/raw/HEAD/figures/benchmark_metrics.png)

### Embedding visualizations

UMAP uses 15 neighbors and random seed 42 for visualization only. The batch-colored plots illustrate that Smart-seq2 remains visibly separated in several frozen model representations, while Harmony mixes technologies more effectively.

| Baselines | Foundation models |
|---|---|
| [PCA UMAP](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/blob/HEAD/figures/pca_umap.png) | [Geneformer UMAP](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/blob/HEAD/figures/geneformer_umap.png) |
| [Harmony UMAP](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/blob/HEAD/figures/harmony_umap.png) | [scGPT UMAP](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/blob/HEAD/figures/scgpt_umap.png) |
| | [scFoundation UMAP](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/blob/HEAD/figures/scfoundation_umap.png) |

### Sensitivity to embedding dimension

| Method | Batch ASW | Batch mixing | Cell-type ASW | Cell-type purity |
|---|---:|---:|---:|---:|
| PCA | 0.844 | 0.382 | 0.589 | 0.971 |
| Harmony | 0.944 | 0.689 | 0.635 | 0.971 |
| Geneformer | 0.814 | 0.489 | 0.440 | 0.487 |
| scGPT | 0.870 | 0.436 | 0.511 | 0.712 |
| scFoundation | 0.791 | 0.394 | 0.550 | 0.862 |

The high-dimensional representations were projected to 50 components using randomized PCA (seed 42); the existing 50-dimensional baselines were left unchanged. This check supports the main qualitative result under this alternative representation, but does not remove all differences in embedding geometry.

## What I learned

- How batch effects in transcriptomics can be assessed through cell-level embeddings, connecting my previous imaging-based work with a new biological data modality.
- How to prepare single-cell RNA-seq data with AnnData and Scanpy, map genes to model-specific vocabularies and extract representations from pretrained models using PyTorch.
- How to assess the trade-off between batch mixing and cell-type preservation using complementary quantitative metrics, and test whether the findings are sensitive to embedding dimensionality.
- How to troubleshoot GPU memory limitations by implementing chunked attention for scFoundation without dropping genes or changing the model weights.

Working through the full workflow, from raw counts to benchmark results, helped me connect my background in cell profiling with single-cell transcriptomics and machine learning.

## Run the analysis in Google Colab

1. Download the six notebooks from this repository and open them in [Google Colab](https://colab.research.google.com/).
2. In notebook 01, run the installation, Drive mount and folder-creation cells. Place the public pancreas H5AD in the generated `data/` folder. A possible download command to run after folder creation is:

   ```python
   !wget --tries=3 -O "/content/drive/MyDrive/single-cell-benchmark/data/pancreas.h5ad" "https://exampledata.scverse.org/scvi-tools/pancreas.h5ad"
   ```

   The following cell checks the HDF5 signature; verify that AnnData reports 16,382 × 19,093 before proceeding. The tutorial matches the observed dataset schema; byte-for-byte identity with the original downloaded file has not been independently checked.
3. Run notebooks in their numbered order. Each notebook contains its own Colab dependencies and uses the same Google Drive project path. CPU is sufficient for the baselines, Geneformer, scGPT and evaluation. Select a GPU for scFoundation.
4. Save the generated CSVs, model configuration JSONs and high-resolution figures. The final notebook computes scores directly from the saved embedding CSVs and validates cell IDs before comparison.

| Notebook | Purpose |
|---|---|
| [01_data_exploration](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/blob/HEAD/notebooks/01_data_exploration.ipynb) | Dataset inspection and raw-count validation |
| [02_baseline_methods](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/blob/HEAD/notebooks/02_baseline_methods.ipynb) | Stratified sampling, PCA and Harmony |
| [03_geneformer](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/blob/HEAD/notebooks/03_geneformer.ipynb) | Rank-based foundation model embeddings |
| [04_scgpt](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/blob/HEAD/notebooks/04_scgpt.ipynb) | Pretrained scGPT encoder embeddings |
| [05_scfoundation](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/blob/HEAD/notebooks/05_scfoundation.ipynb) | GPU inference and low-memory attention |
| [06_benchmark_evaluation](https://github.com/tarasyuziv/single-cell-foundation-model-benchmark/blob/HEAD/notebooks/06_benchmark_evaluation.ipynb) | Quantitative comparison and sensitivity analysis |

The files in `results/` are transcribed from the executed notebook's displayed scores (three-decimal precision). Re-execution saves full-precision tables to Drive. The notebook model configuration JSONs are also generated in Drive; retaining those files records downloaded checkpoint revisions. Dependencies and checkpoint revisions are not fully locked in this repository. Large datasets, embedding matrices and model checkpoints are intentionally excluded.

## Limitations

- One tissue, one public dataset, one stratified subset and one seed; no cross-dataset or statistical uncertainty analysis.
- Harmony receives batch labels and directly optimizes integration; the three pretrained models are evaluated zero-shot. This is a comparison of practical workflows, not an equal-information test of batch correction algorithms.
- The pretrained models use different checkpoints, preprocessing, sequence limits and pooling. The custom Geneformer/scGPT inference paths have not been independently validated for numerical equivalence with their official embedding APIs; the benchmark does not establish a model-wide ranking.
- Potential overlap of the pancreas data with foundation model pretraining corpora has not been assessed.
- The neighborhood mixing metric and composite weighting are project-specific; rankings depend on the chosen metrics.

## References

- Luecken et al. (2022), [Benchmarking atlas-level data integration in single-cell genomics](https://doi.org/10.1038/s41592-021-01336-8), *Nature Methods*.
- Korsunsky et al. (2019), [Fast, sensitive and accurate integration of single-cell data with Harmony](https://doi.org/10.1038/s41592-019-0619-0), *Nature Methods*.
- Theodoris et al. (2023), [Transfer learning enables predictions in network biology](https://doi.org/10.1038/s41586-023-06139-9), *Nature*. [Geneformer weights and code](https://huggingface.co/ctheodoris/Geneformer).
- Cui et al. (2024), [scGPT: toward building a foundation model for single-cell multi-omics using generative AI](https://doi.org/10.1038/s41592-024-02201-0), *Nature Methods*. [scGPT whole-human checkpoint](https://huggingface.co/wanglab/scGPT-human).
- Hao et al. (2024), [Large-scale foundation model on single-cell transcriptomics](https://doi.org/10.1038/s41592-024-02305-7), *Nature Methods*. [Official scFoundation implementation](https://github.com/biomap-research/scFoundation) and [checkpoint mirror](https://huggingface.co/genbio-ai/scFoundation).
- [scIB batch silhouette documentation](https://scib.readthedocs.io/en/latest/api/scib.metrics.silhouette_batch.html).
