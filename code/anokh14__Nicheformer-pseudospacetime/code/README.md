# Nicheformer × Pseudo-Spacetime

Comparing spatial embeddings from the [Nicheformer](https://huggingface.co/aletlvl/Nicheformer) foundation model with a neighborhood-based pseudo-spacetime (PST) / diffusion pseudotime (DPT) workflow on spatial transcriptomics data.

This is my work on the Nicheformer branch of the Pseudo-Spacetime project in the Hickey Lab at Duke. It runs Nicheformer on the public NanoString CosMx non-small-cell lung cancer dataset and on synthetic spatial datasets, then checks how well the foundation-model embeddings recover cell neighborhoods and CD8 T-cell trajectories compared with the PST baseline.

## What's here

| Path | Contents |
| --- | --- |
| `scripts/run_local_nichformer.py` | Runs Nicheformer on an `.h5ad` file and writes the embeddings (CPU or CUDA) |
| `scripts/run_full_nanostring_lung_nicheformer.sh` | Runs the full NanoString lung dataset end to end |
| `scripts/match_nanostring_lung_datasets.py` | Matches the AnnData metadata, Nicheformer output, and the NanoString website CSV |
| `scripts/synthetic_spatial_comparison_workflow.py` | Generates synthetic CosMx-style spatial datasets with known structure |
| `scripts/pst_comparison_utils.py` | Helpers for the PST vs. Nicheformer comparison |
| `scripts/visualize_nicheformer_embeddings.py` | PCA / t-SNE / spatial plots of the embeddings |
| `notebooks/` | Analysis notebooks: lung CD8 DPT comparison, synthetic PST vs. Nicheformer, and a Colab runner |
| `figures/` | Saved figures from the lung and synthetic runs |
| `models/Nicheformer/` | Nicheformer model code and config (MIT license, from the original authors). Weights are not included. |
| `env/` | Conda environment files |

## Setup

```bash
conda env create -f env/environment.nicheformer.yml
conda activate nicheformer-local
```

On a CUDA GPU machine, `scripts/setup_lab_gpu_nicheformer.sh` builds an environment with GPU PyTorch.

The model weights (`model.safetensors`) aren't in the repo. Download them from [Hugging Face](https://huggingface.co/aletlvl/Nicheformer) into `models/Nicheformer/`, or let the run script fetch them.

## Data

Data files aren't included. The lung analysis uses the public [NanoString CosMx SMI NSCLC dataset](https://nanostring.com/products/cosmx-spatial-molecular-imager/ffpe-dataset/nsclc-ffpe-dataset/). Put inputs in `data/raw/`; outputs go to `data/processed/nicheformer/`.

Some notebooks have absolute paths from my machine. Change them to your own paths before running.

## Acknowledgments

- Hickey Lab, Duke University: the Pseudo-Spacetime project
- Nicheformer: Schaar et al., *Nicheformer: a foundation model for single-cell and spatial omics* (model code under `models/Nicheformer/`, MIT license)
