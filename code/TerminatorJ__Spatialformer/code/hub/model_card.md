---
license: mit
library_name: pytorch
pipeline_tag: feature-extraction
tags:
  - biology
  - single-cell
  - spatial-transcriptomics
  - spatial-omics
  - foundation-model
  - cell-embeddings
  - cell-cell-communication
  - xenium
  - merfish
  - pytorch-lightning
datasets:
  - TerminatorJ/xenium_5k_pandavid_dataset_v2
  - TerminatorJ/pairs_dataset
---

# SpatialFormer

**Universal spatial representation learning from subcellular molecular to multicellular landscapes.**
Wang, Huang & Winther, *Nature Computational Science* 6, 971–987 (2026) · [paper](https://doi.org/10.1038/s43588-026-01016-7) · [code](https://github.com/TerminatorJ/Spatialformer) · [PyPI](https://pypi.org/project/spatialformer/)

SpatialFormer is a single-cell spatial foundation model. A convolution–transformer encoder (10 blocks, 512-d, 61M parameters) reads a cell as a sequence of gene tokens ordered by expression, with metadata tokens for tissue, condition and assay. It is pre-trained on **700 million cell pairs from 17 million spatially resolved cells across 71 10x Xenium slides** (13 human tissues) with three objectives: masked gene-token prediction, intracellular gene–gene co-occurrence, and cell–cell co-localisation. The embeddings transfer zero-shot to batch integration, cell-type and niche annotation and co-localisation detection, and the paired model supports in-silico perturbation of the gene pairs that mediate cell–cell communication.

This repository holds all released checkpoints. They are loaded by name with the [`spatialformer`](https://github.com/TerminatorJ/Spatialformer) package, which downloads and caches them automatically.

## Checkpoints

| File | Name in `spatialformer` | Input | Training data | Vocabulary | Use for |
|---|---|---|---|---|---|
| `single_input_checkpoint_5k.ckpt` **(recommended)** | `single_input_checkpoint_5k` | single cell | 71 slides, 13 tissues | 6,036 genes | cell embeddings, batch integration, annotation |
| `pair_input_checkpoint_5k.ckpt` **(recommended)** | `pair_input_checkpoint_5k` | cell pair | 71 slides, 13 tissues | 6,036 genes | co-localisation, perturbation analysis |
| `legacy/single_input.ckpt` | `single_input` | single cell | 62 slides, 13 tissues | 1,922 genes | legacy (analyses before the 5k panel) |
| `legacy/61slides.ckpt` | `61slides` | cell pair | 61 slides, 13 tissues | 1,922 genes | legacy |
| `legacy/lung_paired.ckpt` | `lung_paired` | cell pair | 25 lung slides | 1,922 genes | legacy |
| `legacy/VUILD102LF.ckpt` | `VUILD102LF` | cell pair | 1 lung slide | 1,922 genes | legacy |

Paired model fine-tuned with LoRA (rank 64, α 128) for cell–cell co-localisation on Vizgen MERFISH slides. Each file contains the base weights and the LoRA adapters; `spatialformer.finetune.FineTune` (or the `cell_cell_communication_zero_shot_multi_platform.py` script) merges them on load:

| File | Name | Tissue | Cells used for fine-tuning |
|---|---|---|---|
| `lora/merfish_lung_10k.ckpt`, `lora/merfish_lung_100k.ckpt` | `lora_merfish_lung_10k`, `lora_merfish_lung_100k` | lung | 10k / 100k |
| `lora/merfish_breast_10k.ckpt`, `lora/merfish_breast_100k.ckpt` | `lora_merfish_breast_10k`, `lora_merfish_breast_100k` | breast | 10k / 100k |
| `lora/merfish_colon_10k.ckpt`, `lora/merfish_colon_100k.ckpt` | `lora_merfish_colon_10k`, `lora_merfish_colon_100k` | colon | 10k / 100k |

`config/` holds the training configurations of the two recommended models and `tokenizer/tokenv5.json` the gene vocabulary (token id per HGNC symbol; ids 0–26 are special and metadata tokens).

The files are PyTorch Lightning checkpoints (`state_dict` + hyper-parameters). The pre-trained models are stripped of optimizer and scheduler states, which makes them ~3× smaller than the originals and leaves the model unchanged (verified weight-for-weight). The original files with full training states, for resuming pre-training, remain on figshare (links in the [GitHub README](https://github.com/TerminatorJ/Spatialformer#pretrained-checkpoints)). Legacy checkpoints use the 1,922-gene vocabulary; `spatialformer` extends them to the current vocabulary on load.

## Usage

```bash
pip install torch            # pick the build for your hardware: https://pytorch.org/get-started/locally/
pip install spatialformer
```

Cell embeddings from an AnnData with raw counts and HGNC symbols:

```python
import scanpy as sc
import spatialformer as sp

adata = sc.read_h5ad("my_slide.h5ad")
adata = sp.tl.embed_data(
    adata,
    tissue="Lung", condition="Disease", assay="Xenium",   # metadata tokens; see sp.tl.GeneTokenizer(...).metadata_tokens("tissue")
    model_ckp_path="single_input_checkpoint_5k",           # downloaded from this repo on first use
    mode="single", method="cls", batch_size=64,
)
adata.obsm["X_SpaF"].shape   # (n_cells, 512)
```

Co-localisation probability for cell pairs, or the raw model:

```python
embeddings, probabilities = sp.tl.embed_data(
    adata, tissue="Lung", condition="Disease", assay="Xenium",
    model_ckp_path="pair_input_checkpoint_5k", mode="pair",
    left_cell=left_ids, right_cell=right_ids)      # left_ids[i] is paired with right_ids[i]
# embeddings: (n_pairs, 512) CLS embeddings; probabilities: per batch, [P(not neighbours), P(neighbours)]

model = sp.load_model("pair_input_checkpoint_5k", mode="pair")   # pytorch_lightning module
```

Any file in this repo can also be addressed as `hf://TerminatorJ/SpatialFormer/<path>`, and local `.ckpt` paths work as before. FlashAttention-2 is optional: the standard attention path reproduces the FlashAttention-trained checkpoints (cosine > 0.9999).

Tutorials (batch integration, annotation, attention analysis, perturbation, fine-tuning on new platforms) are in the [GitHub repository](https://github.com/TerminatorJ/Spatialformer#tutorials).

## Training data

Pre-training corpus: [`TerminatorJ/xenium_5k_pandavid_dataset_v2`](https://huggingface.co/datasets/TerminatorJ/xenium_5k_pandavid_dataset_v2) (SpatialCC-17M: 17M cells from 71 public 10x Xenium slides, tokenised), with the pre-computed cell-pair index [`TerminatorJ/pairs_dataset`](https://huggingface.co/datasets/TerminatorJ/pairs_dataset). Positive pairs are cells within 30 µm, hard negatives 80–150 µm apart. The recommended models were trained for 176k steps on 8 × 4 AMD MI250x GPUs (LUMI) with bf16 and FlashAttention-2.

## Intended use and limitations

The models are intended for research on human imaging-based spatial transcriptomics (Xenium, MERFISH, CosMx; Visium HD after binning to cells). Genes outside the 6,036-gene vocabulary are ignored, so panels with little overlap give weaker embeddings; the tokenizer reports the overlap. Metadata tokens must be taken from the trained vocabulary. The models have not been evaluated on non-human data or sequencing-based (spot) assays at native resolution and are not intended for clinical use.

## Citation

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

MIT, as the code. The models were trained on publicly available 10x Genomics and GEO Xenium datasets.
