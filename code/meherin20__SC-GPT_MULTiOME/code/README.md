# scGPT on paired single-cell RNA + ATAC (10x Multiome PBMC 10k)

Course project: does the scGPT foundation model ([Cui et al., *Nature Methods* 2024](https://doi.org/10.1038/s41592-024-02201-0)) give better cell embeddings than classical methods on paired multi-omic data?

We embed PBMC 10k with the pre-trained scGPT `blood` checkpoint (zero-shot), fine-tune it on paired RNA + ATAC, and compare it with RNA-PCA, ATAC-LSI and joint PCA+LSI on cell-type conservation (NMI, ARI, ASW; AvgBIO = their mean). We also test two changes to scGPT:

- **M1, modality gating:** a per-modality gate and adapter before the encoder, because scGPT only uses the modality embedding in its decoders.
- **M2, ATAC binning:** binary open/closed peak values plus sampled closed peaks, instead of per-cell TF-IDF bins.

**Short answer:** classical baselines win, and fine-tuning gives no gain over zero-shot. Modality gating helps most (+0.068 AvgBIO).

## Files
| File | What it is |
|---|---|
| `scgpt-kaggle.ipynb` | Executed Kaggle run with all outputs, including the ablation (§8b) |
| `scgpt_multiomics_pbmc10k_kaggle (1).ipynb` | The same notebook without outputs, ready to run |

## Dataset
10x Genomics Multiome PBMC 10k (RNA and ATAC from the same cells), in the `.h5ad` form linked from the [scGPT repo](https://github.com/bowang-lab/scGPT/tree/main/data). After QC: 9,631 paired cells, 19 cell types, one sample. The model uses 1,200 HVGs and 4,000 highly variable peaks.

## Results (10 epochs of fine-tuning)
| Method | NMI | ARI | ASW_celltype | AvgBIO |
|---|---:|---:|---:|---:|
| RNA-PCA | **0.845** | **0.848** | 0.599 | **0.764** |
| ATAC-LSI | 0.843 | 0.843 | 0.578 | 0.755 |
| Joint PCA+LSI | 0.837 | 0.809 | 0.508 | 0.718 |
| scGPT zero-shot (RNA) | 0.754 | 0.683 | 0.568 | 0.668 |
| scGPT fine-tuned (RNA+ATAC) | 0.748 | 0.650 | **0.605** | 0.668 |

## Ablation (4 epochs per arm, seed 42)
| Configuration | NMI | ARI | ASW_celltype | AvgBIO | ΔAvgBIO |
|---|---:|---:|---:|---:|---:|
| Baseline | 0.706 | 0.499 | 0.572 | 0.592 | 0.000 |
| + gating (M1) | **0.751** | **0.640** | 0.591 | **0.661** | **+0.068** |
| + ATAC binary (M2) | 0.701 | 0.601 | 0.600 | 0.634 | +0.042 |
| + both | 0.718 | 0.543 | **0.613** | 0.625 | +0.033 |

Both changes help on their own, but they don't add up when combined. The baseline was retrained for 4 epochs so every arm gets the same budget. This is a single seed, so differences under about 0.02 may be noise.

## How to run
On Kaggle, import the notebook, set **Accelerator: GPU T4 x2**, turn **Internet on**, and run all cells. The data and checkpoint download automatically. The ablation takes about 4.5 hours.

scGPT is installed from GitHub at commit `cebd6fa` with `--no-deps`, because the PyPI release needs `torchtext`. On a T4 it runs without FlashAttention.
