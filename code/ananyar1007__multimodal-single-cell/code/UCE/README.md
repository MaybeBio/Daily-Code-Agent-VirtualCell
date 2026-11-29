# UCE: Multimodal Gene Representations

Kellis Lab | MIT CSAIL

This directory contains our UCE-based training
implementation for comparing ESM-2 protein embeddings
with multimodal Late Fusion gene embeddings.

## Key files

- model.py: UCE transformer architecture.
- late_fusion_experiment/train_uce4_chunked.py:
  Main training pipeline, including cell sampling,
  dataset-local chunking, batching, checkpointing,
  and resuming.
- late_fusion_experiment/download_uce_human.py:
  CELLxGENE data downloading.
- late_fusion_experiment/uce_dataset.py:
  Dataset loading and expression processing.
- late_fusion_experiment/late_fusion_embedding.py:
  Multimodal embedding integration.
- training/benchmark_chunked_memory.py:
  Data-loading memory benchmark.
- training/uce_training_files.txt:
  Dataset manifest.
- training/*.slurm: Experiment configurations.

## Data

The downloaded CELLxGENE corpus contains approximately
366 GB of data and 31.9 million cells.

ORCD data location:
/home/ananyar7/orcd/pool/optimuskg/data/uce_pretraining_human/cellxgene/

## Training configuration

- 500,000 cells across 249 datasets
- Chunk size: 1000
- Transformer layers: 4
- Model dimension: 1280
- Attention heads: 20
- Batch size: 12
- Gradient accumulation: 2
- Effective batch size: 24
- Learning rate: 0.0001
- Seed: 42

## Training efficiency experiments

- profile_uce4.py: P01 baseline
- profile_uce4_p02.py: GPU-resident embedding lookup
- profile_uce4_p03.py: Subsequent optimization experiment

The corresponding SLURM scripts are in training/.

Raw datasets, pretrained embedding tensors, model
checkpoints, and profiler traces are stored separately
on ORCD and are not included in this repository.

## Original UCE

https://github.com/snap-stanford/UCE

See LICENSE and README_original.md for original
licensing and attribution.
