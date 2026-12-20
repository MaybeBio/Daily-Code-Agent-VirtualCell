<p align="center">
  <img src="https://github.com/TerminatorJ/Spatialformer/raw/HEAD/images/spatialformer_logo.png" alt="SpatialFormer" width="200"/>
</p>

<h1 align="center">SpatialFormer</h1>

<p align="center">
  <b>Universal spatial representation learning from subcellular molecular to multicellular landscapes</b><br/>
  <i>Nature Computational Science</i> 6, 971–987 (2026)
</p>

<p align="center">
  <a href="https://doi.org/10.1038/s43588-026-01016-7">📄 Paper</a> ·
  <a href="https://huggingface.co/TerminatorJ/SpatialFormer">🤗 Model checkpoints</a> ·
  <a href="https://huggingface.co/datasets/TerminatorJ/xenium_5k_pandavid_dataset_v2">🧬 Pre-training data</a> ·
  <a href="https://pypi.org/project/spatialformer/">📦 PyPI</a> ·
  <a href="#tutorials">📚 Tutorials</a>
</p>

<p align="center">
  <a href="https://doi.org/10.1038/s43588-026-01016-7"><img src="https://img.shields.io/badge/Paper-Nat%20Comput%20Sci-blue" alt="Paper"/></a>
  <a href="https://pypi.org/project/spatialformer/"><img src="https://img.shields.io/pypi/v/spatialformer" alt="PyPI"/></a>
  <a href="https://huggingface.co/TerminatorJ/SpatialFormer"><img src="https://img.shields.io/badge/%F0%9F%A4%97%20Hugging%20Face-checkpoints-yellow" alt="Hugging Face"/></a>
  <a href="https://doi.org/10.5281/zenodo.20476938"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.20476938.svg" alt="Zenodo"/></a>
  <a href="https://github.com/TerminatorJ/Spatialformer/blob/HEAD/LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License"/></a>
  <a href="https://github.com/TerminatorJ/Spatialformer/actions/workflows/ci.yml"><img src="https://github.com/TerminatorJ/Spatialformer/actions/workflows/ci.yml/badge.svg" alt="CI"/></a>
  <a href="https://pepy.tech/project/spatialformer"><img src="https://pepy.tech/badge/spatialformer" alt="Downloads"/></a>
</p>

SpatialFormer is a single-cell spatial foundation model. It combines convolutional and transformer layers and is pre-trained on **700 million cell pairs from 17 million spatially resolved cells across 71 Xenium slides** with three objectives: masked gene-token prediction, intracellular gene–gene co-occurrence, and cell–cell co-localisation. The resulting embeddings transfer zero-shot to batch integration, cell-type annotation and co-localisation detection, and the pairwise model supports in-silico perturbation of gene pairs that mediate cell–cell communication.

![SpatialFormer overview](https://github.com/TerminatorJ/Spatialformer/raw/HEAD/images/spatialformer_overview.png)

## Contents

- [Installation](#installation)
- [Pretrained checkpoints](#pretrained-checkpoints)
- [Quick start: cell embeddings](#quick-start-cell-embeddings)
- [Cell-pair mode](#cell-pair-mode)
- [Fine-tuning](#fine-tuning)
- [Tutorials](#tutorials)
- [Pre-training from scratch](#pre-training-from-scratch)
- [Repository layout](#repository-layout)
- [Citation](#citation)

## Installation

SpatialFormer runs on Linux and macOS (CPU) with Python ≥ 3.10. A GPU is strongly recommended for more than a few thousand cells; NVIDIA (CUDA) and AMD (ROCm) GPUs are supported.

**1. Install PyTorch** for your hardware first (see [pytorch.org](https://pytorch.org/get-started/locally/)), e.g.

```bash
pip install torch --index-url https://download.pytorch.org/whl/cu121      # NVIDIA, CUDA 12.1
pip install torch --index-url https://download.pytorch.org/whl/rocm6.0    # AMD, ROCm 6.0
pip install torch                                                          # CPU / macOS
```

**2. Install SpatialFormer**

```bash
pip install spatialformer                 # inference
pip install "spatialformer[finetune]"     # + LoRA fine-tuning (peft)
pip install "spatialformer[pretrain]"     # + pre-training (faiss, wandb)
```

or from source: `git clone https://github.com/TerminatorJ/Spatialformer.git && pip install -e "./Spatialformer[all]"`.

**3. (Optional) FlashAttention-2.** The released checkpoints were trained with FlashAttention; it speeds up long sequences but is **not required** — the standard attention path gives the same results (cosine similarity > 0.9999 between the two on the released checkpoints; `load_model` selects the matching parameterisation automatically).

```bash
pip install flash-attn --no-build-isolation      # NVIDIA (Ampere or newer), needs nvcc
```

On AMD GPUs follow the [Triton backend instructions](https://github.com/Dao-AILab/flash-attention#amd-rocm-support); SpatialFormer sets `FLASH_ATTENTION_TRITON_AMD_ENABLE` automatically when it detects ROCm.

> **macOS note:** if you hit an OpenMP error, `export KMP_DUPLICATE_LIB_OK=TRUE`.

## Pretrained checkpoints

All checkpoints are hosted on the Hugging Face Hub at [`TerminatorJ/SpatialFormer`](https://huggingface.co/TerminatorJ/SpatialFormer). Pass the **name** below to `sp.load_model` / `sp.tl.embed_data` / `--checkpoint` and it is downloaded on first use and cached (`~/.cache/huggingface`, or `$HF_HOME`); local `.ckpt` paths and `hf://<repo>/<file>` work too. The Hub files are inference-ready (no optimizer state, 3× smaller); the figshare links keep the original files with full training states.

| Name | Input | Training data | Vocabulary | Use for | Hub file · original |
|---|---|---|---|---|---|
| `single_input_checkpoint_5k` **(recommended)** | single cell | 71 slides, 13 tissues | 6,036 genes | cell embeddings, batch integration, annotation | [`single_input_checkpoint_5k.ckpt`](https://huggingface.co/TerminatorJ/SpatialFormer/blob/main/single_input_checkpoint_5k.ckpt) · [figshare](https://figshare.com/articles/dataset/single_input_checkpoint_5k/31146238) |
| `pair_input_checkpoint_5k` **(recommended)** | cell pair | 71 slides, 13 tissues | 6,036 genes | co-localisation, perturbation analysis | [`pair_input_checkpoint_5k.ckpt`](https://huggingface.co/TerminatorJ/SpatialFormer/blob/main/pair_input_checkpoint_5k.ckpt) · [figshare](https://figshare.com/articles/dataset/pair_input_checkpoint_5k/31146247) |
| `single_input` | single cell | 62 slides, 13 tissues | 1,922 genes | legacy | [`legacy/single_input.ckpt`](https://huggingface.co/TerminatorJ/SpatialFormer/blob/main/legacy/single_input.ckpt) · [figshare](https://figshare.com/articles/dataset/single_input/28452209) |
| `61slides` | cell pair | 61 slides, 13 tissues | 1,922 genes | legacy | [`legacy/61slides.ckpt`](https://huggingface.co/TerminatorJ/SpatialFormer/blob/main/legacy/61slides.ckpt) · [figshare](https://figshare.com/articles/dataset/61slides_checkpoints/28452167) |
| `lung_paired` | cell pair | 25 lung slides | 1,922 genes | legacy | [`legacy/lung_paired.ckpt`](https://huggingface.co/TerminatorJ/SpatialFormer/blob/main/legacy/lung_paired.ckpt) · [figshare](https://figshare.com/articles/dataset/lung_paired_checkpoint/28452233) |
| `VUILD102LF` | cell pair | 1 lung slide | 1,922 genes | legacy | [`legacy/VUILD102LF.ckpt`](https://huggingface.co/TerminatorJ/SpatialFormer/blob/main/legacy/VUILD102LF.ckpt) · [figshare](https://figshare.com/articles/dataset/VUILD102LF_checkpoint/28452137) |

Legacy checkpoints (1,922-gene vocabulary) are adapted to the current vocabulary automatically when loaded.

LoRA checkpoints fine-tuned for co-localisation on Vizgen MERFISH slides (used in [Fine-tuning](#fine-tuning)):

| Tissue | Name | Original |
|---|---|---|
| Lung | `lora_merfish_lung_10k`, `lora_merfish_lung_100k` | [10k](https://figshare.com/articles/dataset/few-shot_MERFISH_10k/31189936) · [100k](https://figshare.com/articles/dataset/few-shot_lung_MERFISH_100k/31198306) |
| Breast | `lora_merfish_breast_10k`, `lora_merfish_breast_100k` | [10k](https://figshare.com/articles/dataset/few-shot_breast_MERFISH_10k/31198297) · [100k](https://figshare.com/articles/dataset/few-shot_breast_MERFISH_100k/31198330) |
| Colon | `lora_merfish_colon_10k`, `lora_merfish_colon_100k` | [10k](https://figshare.com/articles/dataset/few-shot_colon_MERFISH_10k/31198303) · [100k](https://figshare.com/articles/dataset/few-shot_colon_MERFISH_100k/31198336) |

## Quick start: cell embeddings

`sp.tl.embed_data` takes an AnnData object with **raw counts** in `adata.X` and **HGNC gene symbols** in `adata.var["gene_name"]` (or `adata.var_names`) and writes one 512-d embedding per cell to `adata.obsm["X_SpaF"]`.

```python
import scanpy as sc
import spatialformer as sp

adata = sc.read_h5ad("downstream/cell_cell_communication/data/covid_subsampled.h5ad")  # example data

adata = sp.tl.embed_data(
    adata,
    tissue="Lung",             # see sp.tl.GeneTokenizer(...).metadata_tokens("tissue")
    condition="Disease",       # "Disease" | "Healthy"
    assay="Xenium",            # "Xenium" | "Merfish" | "CosMx"
    model_ckp_path="single_input_checkpoint_5k",   # Hub name (auto-download) or a local .ckpt path
    mode="single",
    method="cls",              # "cls" (CLS token) or "gene" (mean of gene tokens)
    batch_size=64,
    num_workers=8,
    use_flash_attn=False,      # True if flash-attn is installed
)
adata.obsm["X_SpaF"].shape    # (n_cells, 512)

# downstream, e.g.
sc.pp.neighbors(adata, use_rep="X_SpaF"); sc.tl.umap(adata); sc.tl.leiden(adata)
```

Set `reveal_name=True` to also store, per cell, the gene pairs predicted to co-occur within the cell (`adata.obs["Gene_Pairs"]`, probability > `threshold`). Use `max_len=500` to cap the number of genes per cell on large panels.

Google Colab versions of this workflow: [embedding extraction](https://colab.research.google.com/drive/130ooVmvoQU1QahT9_Ljz273BdlC8n2Pk?usp=sharing) · [dataset integration](https://colab.research.google.com/drive/1WEMwfmgkFC6ZG7g5GK0JyJieg6hIGAwa?usp=sharing).

### Arguments of `sp.tl.embed_data`

| Argument | Description |
|---|---|
| `adata` | AnnData with raw counts; gene symbols in `var["gene_name"]` or `var_names`. |
| `tissue`, `condition`, `assay` | Metadata tokens prepended to every cell. |
| `method` | `"cls"` or `"gene"` (single mode). |
| `model_ckp_path` | Checkpoint name from the table above (downloaded from the Hub), a local `.ckpt` path, or `hf://<repo>/<file>`. |
| `mode` | `"single"` (one cell) or `"pair"` (two cells; needs `left_cell`/`right_cell`). |
| `left_cell`, `right_cell` | Cell ids (`obs_names`) of the pairs; `left_cell[i]` is paired with `right_cell[i]`. |
| `pair_label` | Optional 0/1 labels of the pairs (used by the fine-tuning loaders). |
| `reverse_check` | Pair mode: also score (B, A) and keep the more confident prediction. |
| `reveal_name`, `threshold` | Single mode: report intracellular gene pairs with co-occurrence probability > `threshold`. |
| `max_len` | Keep at most this many top-ranked genes per cell. |
| `batch_size`, `num_workers` | DataLoader settings. |
| `use_flash_attn` | Use FlashAttention-2 kernels (requires `flash-attn`). |
| `only_loader` | Return the DataLoader instead of running the model. |
| `device` | Torch device (default: CUDA if available). |

For custom inference, `model = sp.load_model("pair_input_checkpoint_5k", mode="pair")` returns the `pytorch_lightning` module; `model.get_embeddings(batch, layers=[-1], pair_prediction=True)` gives hidden states and pair probabilities.

## Cell-pair mode

The pairwise model reads two cells in one sequence and predicts whether they are spatial neighbours. It is the basis of co-localisation detection and the perturbation analysis.

```python
embeddings, probabilities = sp.tl.embed_data(
    adata, tissue="Lung", condition="Disease", assay="Xenium",
    model_ckp_path="pair_input_checkpoint_5k",
    mode="pair",
    left_cell=["20532-0-1-0-1", "222101-0-0-1"],
    right_cell=["483188-0-0-1", "513429-0-0-1"],
    batch_size=32,
)
# embeddings: (n_pairs, 512) CLS embeddings of each pair
# probabilities: per batch, (batch, 2) = [P(not neighbours), P(neighbours)]
```

## Fine-tuning

For a new platform or tissue, the co-localisation head is best adapted on one slide with LoRA (10k cells are enough). [`downstream/cell_cell_communication/cell_cell_communication_zero_shot_multi_platform.py`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/cell_cell_communication/cell_cell_communication_zero_shot_multi_platform.py) takes a 10x Xenium (`cell_feature_matrix.h5` + `cells.parquet`) or Vizgen MERFISH (`cell_by_gene.csv` + `cell_metadata.csv`) slide, builds positive/negative pairs at `--radius`, and evaluates (`zero_shot`) or fine-tunes (`probe`, `lora`, `full_tune`) the pair model:

```bash
python downstream/cell_cell_communication/cell_cell_communication_zero_shot_multi_platform.py \
    --fine_tune_mode lora --rank 64 --lora_alpha 128 --radius 30 \
    --cell_by_gene_path HumanLungCancerPatient1_cell_by_gene.csv \
    --cell_meta_path HumanLungCancerPatient1_cell_metadata.csv \
    --sample_name MERFISH_Lung --tissue Lung --condition Disease --assay Merfish \
    --checkpoint pair_input_checkpoint_5k --max_cells 10000 --batch_size 32 \
    --output_dir results/MERFISH_Lung
```

Passing one of the released LoRA checkpoints as `--checkpoint` (e.g. `--checkpoint lora_merfish_lung_10k`) with `--fine_tune_mode zero_shot` evaluates it directly. The same logic is available from Python through `spatialformer.finetune.FineTune`. A Colab notebook is available [here](https://colab.research.google.com/drive/18RQhZeak47t3BzmLZ-St3NOmrQnCuwXk?usp=sharing).

## Tutorials

All analyses of the paper are in [`downstream/`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream).

| Task | Notebook / script | Colab |
|---|---|---|
| Zero-shot batch integration | [`zero-shot_batch_correction/zero_shot_batch_integration.ipynb`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/zero-shot_batch_correction/zero_shot_batch_integration.ipynb) | [open](https://colab.research.google.com/drive/1WEMwfmgkFC6ZG7g5GK0JyJieg6hIGAwa?usp=sharing) |
| Cell-type / niche annotation | [`cell_types_nich_annotation/Tutorial_cell_type_annotation.ipynb`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/cell_types_nich_annotation/Tutorial_cell_type_annotation.ipynb), [Visium HD](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/cell_types_nich_annotation/Tutorial_cell_type_annotation_visium_hd.ipynb) | — |
| Attention analysis | [`cell_cell_communication/1.Tutorial_attention_analysis.ipynb`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/cell_cell_communication/1.Tutorial_attention_analysis.ipynb) | [open](https://colab.research.google.com/drive/1EeOV-MeuFo1cksOCqs4GvBoPSYS1736j?usp=sharing) |
| Gene-pair perturbation | [`cell_cell_communication/perturbation_analysis.py`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/cell_cell_communication/perturbation_analysis.py), [`2.Tutorial_perturbation_analysis_VUILD96MF.ipynb`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/cell_cell_communication/2.Tutorial_perturbation_analysis_VUILD96MF.ipynb) | [open](https://colab.research.google.com/drive/1Fjv9BPuDYiPiDSOE_18yW1Zsq1cTAmUE?usp=sharing) |
| Cell–cell communication (lung fibrosis, breast) | [`3.Tutorial_CCC_analysis_VUILD96MF.ipynb`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/cell_cell_communication/3.Tutorial_CCC_analysis_VUILD96MF.ipynb), [`4.Tutorial_CCC_analysis_breast.ipynb`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/cell_cell_communication/4.Tutorial_CCC_analysis_breast.ipynb) | [open](https://colab.research.google.com/drive/16KESZwp0x4fWVedeKmUBxq0sda4MynTk?usp=sharing) |
| Co-localisation on other platforms | [`cell_cell_communication/cell_cell_communication_zero_shot_multi_platform.py`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/cell_cell_communication/cell_cell_communication_zero_shot_multi_platform.py) | [open](https://colab.research.google.com/drive/18RQhZeak47t3BzmLZ-St3NOmrQnCuwXk?usp=sharing) |
| Gene co-occurrence analysis | [`GCO_analysis/`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/GCO_analysis) | — |
| Subcellular pattern prediction | [`subcellular_localization_prediction/`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/downstream/subcellular_localization_prediction) | — |

The notebooks were run on the authors' HPC systems and keep their original paths and outputs for reproducibility; adjust paths to your data. Baseline methods (Nicheformer, CellChat, CellPhoneDB, scGPT, Geneformer, scFoundation) have their own notebooks in the same folders.

## Pre-training from scratch

**Data.** The tokenised pre-training corpus (SpatialCC-17M; 17M cells, 71 slides) is on the Hugging Face Hub as [`TerminatorJ/xenium_5k_pandavid_dataset_v2`](https://huggingface.co/datasets/TerminatorJ/xenium_5k_pandavid_dataset_v2), and the pre-computed cell-pair index as [`TerminatorJ/pairs_dataset`](https://huggingface.co/datasets/TerminatorJ/pairs_dataset). To build your own corpus from Xenium outputs, follow [`data_download/`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/data_download) and [`data_preprocessing/`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/data_preprocessing/README.md) (transcript co-occurrence graphs → `.h5ad` → Hugging Face dataset), and train the gene spatial embeddings with [`train/GraphSAGE_v2.py`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/train/GraphSAGE_v2_README.md).

**Cell-pair index** (paired model only; needs `faiss`):

```bash
python -m spatialformer.dataloader.dataloader_paired precompute --data /data/cells --num-workers 32
python -m spatialformer.dataloader.dataloader_paired convert --pickle /data/cache_pairs.pkl --output-dir /data
```

Large corpora can be split with `--partition i` over several jobs and merged with `combine` (see [`train/train_submit_precompute.sh`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/train/train_submit_precompute.sh)).

**Training.** Configurations of the released models are in [`spatialformer/config/`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/spatialformer/config) (parameters documented in [`PARAMETERS.md`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/spatialformer/config/PARAMETERS.md)).

```bash
python train/pretrain.py --config spatialformer/config/_config_train_large_single.json --data /data/cells --output-dir output/single
python train/pretrain.py --config spatialformer/config/_config_train_large_pair.json   --data /data/cells --output-dir output/pair
```

Multi-node SLURM templates: [`train/train_submit_single.sh`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/train/train_submit_single.sh), [`train/train_submit_pair.sh`](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/train/train_submit_pair.sh). The released models were trained on 8 × 4 AMD MI250x GPUs (LUMI) with bf16 and FlashAttention-2.

## Repository layout

```
spatialformer/            Python package
  tools/get_embeddings.py   embed_data, GeneTokenizer, datasets, collate_fn
  checkpoint.py             load_model, build_model, checkpoint adaptation
  finetune.py               FineTune / FTNetwork (zero-shot, probe, LoRA, full)
  model/                    Spaformer (Lightning module), encoder, attention
  dataloader/               pre-training data module and cell-pair index CLI
  config/                   training configurations of the released models
  tokenizer/, data/, spatial_embeddings/   vocabulary, gene medians, GraphSAGE embeddings
train/                    pretrain.py, GraphSAGE_v2.py, SLURM templates
hub/                      model card and script that publish the checkpoints to the Hugging Face Hub
data_download/            scripts used to fetch the public Xenium/GEO data
data_preprocessing/       transcript -> co-occurrence graph -> dataset pipeline
downstream/               analyses and tutorials of the paper
tests/                    unit tests (pytest)
```

## Citation

If you use SpatialFormer, please cite:

> Wang, J., Huang, Y. & Winther, O. SpatialFormer: universal spatial representation learning from subcellular molecular to multicellular landscapes. *Nat Comput Sci* **6**, 971–987 (2026). https://doi.org/10.1038/s43588-026-01016-7

```bibtex
@article{wang2026spatialformer,
  title   = {SpatialFormer: universal spatial representation learning from subcellular molecular to multicellular landscapes},
  author  = {Wang, Jun and Huang, Yuanhua and Winther, Ole},
  journal = {Nature Computational Science},
  volume  = {6},
  number  = {9},
  pages   = {971--987},
  year    = {2026},
  doi     = {10.1038/s43588-026-01016-7}
}
```

## License

MIT — see [LICENSE](https://github.com/TerminatorJ/Spatialformer/blob/HEAD/LICENSE).
