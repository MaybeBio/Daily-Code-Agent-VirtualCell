# 🧬 Bio-SIA: Autonomous Single-Cell RNA Imputation

**Bio-SIA** is an autonomous self-improving AI system for single-cell RNA sequencing data imputation using Dual-Lever Self-Improving Architecture and MC-GRPO.

## Features

- **Verifiable Rewards**: ARI, NMI, Biological Zero Mask
- **MC-GRPO**: Median-Centric Group Relative Policy Optimization
- **Dual-Lever**: Harness Updates + Weight Updates
- **LoRA**: Memory-efficient fine-tuning
- **Genomic Foundation Models**: Geneformer / scGPT integration

## Quick Start

```bash
# Activate environment
source venv/bin/activate

# Test the system
python test_bio_sia.py

# Run Bio-SIA
bio-sia data/pbmc_10k.h5ad --iterations 20 --gpu
```

## Architecture

```
Bio-SIA Pipeline:
Raw scRNA-seq → Meta-Agent → Genomic Transformer → Reward Engine → Lever Update
```

## License

