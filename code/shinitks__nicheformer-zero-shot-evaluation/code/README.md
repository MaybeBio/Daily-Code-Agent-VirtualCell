# Nicheformer Zero-Shot Evaluation

Can a single-cell and spatial foundation model trained across millions of cells recover biologically meaningful tissue domains and cross-platform cell states without any fine-tuning? This project replicates the zero-shot evaluation workflow of [`IlariaPapillo/scgpt-zero-shot-evaluation`](https://github.com/IlariaPapillo/scgpt-zero-shot-evaluation) using **Nicheformer** ([`theislab/Nicheformer`](https://huggingface.co/theislab/Nicheformer) / [`theislab/nicheformer`](https://github.com/theislab/nicheformer)) on public 10x Genomics Visium and Xenium spatial transcriptomics data, comparing against expert pathology annotations, 10x Space Ranger clusterings, and standard PCA baselines.

## What this repository does

1. **Multimodal integration (`01_multimodal_integration_fetal_lung.ipynb`)**  
   Evaluates zero-shot integration of 10x Visium and Xenium data from developing human fetal lung (GW15, [Quach et al., 2024](https://www.nature.com/articles/s41467-024-50281-5)) using `scIB` biological conservation (`AVGBIO`) and batch mixing (`AVGBATCH`) metrics, compared directly against a 50-PC PCA baseline.
2. **Spatial domain clustering on a pathologist-annotated slide (`02_spatial_domain_clustering_prostate_cancer.ipynb`)**  
   Embeds a human prostate cancer FFPE 10x Visium slide zero-shot with Nicheformer, clusters the 512-d embeddings with Leiden, maps clusters back onto physical tissue coordinates, and:
   - evaluates clusters against pathologist annotations via ARI, NMI, and `scIB` metrics;
   - interprets unsupervised clusters using differential expression marker genes (`rank_genes_groups`) and a Pathology vs. Leiden chord diagram;
   - checks clustering stability across Leiden resolutions (`0.7`, `1.0`, and multi-resolution sweep);
   - compares directly against a standard HVG + PCA baseline;
   - diagnoses Nicheformer's Ensembl gene vocabulary coverage and 1,497-gene context truncation.
3. **Generalisation to a second slide (`03_generalisation_prostate_acinar_carcinoma.ipynb`)**  
   Applies the same zero-shot Nicheformer pipeline to an unannotated human prostate acinar cell carcinoma FFPE Visium slide and compares Leiden clusters (`0.7` and `1.0`) against 10x Space Ranger's `graphclust` and `k-means` (`k = 6..10`) outputs via ARI, NMI, AMI, crosstab heatmaps, and side-by-side spatial plots.

## Key Nicheformer Adaptations

- **HuggingFace backend (`theislab/Nicheformer`)**: Uses the 49M-parameter pretrained model (`dim_model=512`, `12` layers, `16` heads, `context_length=1500`) via `transformers`, avoiding Linux/CUDA-only `merlin` and `dask-cuda` dependencies.
- **Ensembl ID alignment (`src/nicheformer_eval.py`)**: Nicheformer indexes **20,310 Ensembl gene IDs** (`ENSG...`), unlike scGPT-spatial (gene symbols). Our helper maps `gene_ids` (or gene symbols via `mygene` when needed) and strictly left-aligns onto `model.h5ad`'s 20,310-gene order, preventing the `join='outer'` index overflow in HuggingFace's default tokenizer.
- **Visium `technology_mean` note**: Nicheformer was pretrained on dissociated scRNA-seq and image-based spatial data (`xenium_mean_script.npy`, `cosmx_mean_script.npy`, `merfish_mean_script.npy`, `dissociated_mean_script.npy`) and does not ship an official `visium_mean_script.npy`. These notebooks default to `dissociated_mean_script.npy` for whole-transcriptome Visium spots (`assay="visium"`, token `9`) and `xenium_mean_script.npy` for Xenium cells (`assay="Xenium"`, token `9`), with a single config variable (`VISIUM_TECH_MEAN`) to switch to `"xenium"` or `"ones"`.

## Repository structure

```text
nicheformer-zero-shot-evaluation/
├── .gitignore
├── README.md
├── requirements.txt
├── src/
│   ├── __init__.py
│   └── nicheformer_eval.py
└── notebooks/
    ├── 01_multimodal_integration_fetal_lung.ipynb
    ├── 02_spatial_domain_clustering_prostate_cancer.ipynb
    └── 03_generalisation_prostate_acinar_carcinoma.ipynb
```

## Setup

### Google Colab (recommended for fast T4 GPU inference)
Each notebook includes a top setup cell that detects Google Colab, installs dependencies, and ensures `src/` is importable. Enable **Runtime → Change runtime type → T4 GPU**.

### Local Jupyter
```bash
pip install -r requirements.txt
jupyter lab
```

Model weights (`theislab/Nicheformer`), `model.h5ad`, and official `technology_mean` `.npy` vectors are downloaded automatically on first run and cached under `nicheformer_cache/`.

## Datasets

- **Developing fetal lung (Visium + Xenium)**: Processed subset from [Figshare (`28356116`)](https://figshare.com/articles/dataset/_Evaluation_Processed_Multi-modal_Developing_Fetal_Lung_Data_Subset_Visium_Xenium_/28356116), from [Quach et al., 2024](https://www.nature.com/articles/s41467-024-50281-5). Notebook 01 automatically downloads it on first run.
- **Human prostate cancer, FFPE (Visium)**: Notebook 02 automatically downloads the public 10x Genomics release (`Visium_FFPE_Human_Prostate_Cancer_filtered_feature_bc_matrix.h5`, `_spatial.tar.gz`, and `_analysis.tar.gz`) into `data/prostate_cancer/` using Space Ranger `graphclust` clusters as proxy reference labels, or uses a custom `Visium_FFPE_Human_Prostate_Cancer.h5ad` with pathologist `Pathology` annotations if placed in `data/`.
- **Human prostate acinar cell carcinoma, FFPE (Visium)**: Public 10x Genomics dataset (`filtered_feature_bc_matrix.h5`, `spatial.tar.gz`, and Space Ranger clustering `analysis.tar.gz`). Notebook 03 automatically downloads and extracts it into `data/prostate_acinar/`.

## Acknowledgements

- Reference evaluation structure: [`IlariaPapillo/scgpt-zero-shot-evaluation`](https://github.com/IlariaPapillo/scgpt-zero-shot-evaluation).
- Foundation model: Schaar, A.C., Tejada-Lapuerta, A., et al., *Nicheformer: a foundation model for single-cell and spatial omics*, bioRxiv (2024), [doi:10.1101/2024.04.15.589472](https://doi.org/10.1101/2024.04.15.589472).
