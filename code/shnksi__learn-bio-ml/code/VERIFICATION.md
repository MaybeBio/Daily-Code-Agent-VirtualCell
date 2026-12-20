# Local validation

The upgraded 16-unit Frontier Bio-AI curriculum was exercised on 25 November 2026 on an Apple M5 Pro MacBook Pro with 48 GiB unified memory, macOS 26.5.1, arm64 Python 3.12.13, NumPy 2.5.5, and PyTorch 2.15.0. All 16 numbered labs, all 16 numerical/symmetry checks, all 6 from-scratch PyTorch builders (`trainer`, `transformer`, `dnacnn`, `countvae`, `egnn`, `lora`), the chloroplast legacy fieldwork check, and frozen fresh-process CSV replay passed on both Apple Silicon Metal (`mps`) and `cpu`.

## Resource footprint

- Bundled open-licensed datasets (`data/`): ~1.1 MiB total across 9 checksum-verified files (`mice.csv.gz`, `genotypes_chr22.npz`, `yeast_counts.npz`, `dna_regulatory.npz`, `ecoli_proteins.npz`, `pbmc_panel.npz`, `fold_windows.npz`, `NC_000932.1.fa.gz`, `NC_001879.2.fa.gz`).
- Core dependencies (`requirements.txt`): strictly `numpy` and `torch` (zero extra runtime packages; offline MIT KaTeX bundled in `reader/katex/`).
- Typical single-lab runtime on MPS: `0.03 s` – `10.1 s`.

## Evidence to compare (default seed 17, Metal MPS)

| Unit / Experiment | Observed development result |
|---|---|
| 01 · Mouse split audit | Random-row split leaks 51 mice (row acc `0.989`); whole-mouse split leaks 0 mice (row acc `0.694`). |
| 02 · First-principles gradient | Directional finite-difference error `3.27 × 10⁻¹²`. |
| 03 · Neural net & tiny-batch probe | 3,793 params, tiny-slice memorization `1.000`, unseen-mouse dev accuracy `0.750`. |
| 04 · 1000 Genomes chr22 shift | Peak top-5 PC–ancestry `|r| = 0.791`; shifted accuracy improves from `0.195` (raw) to `0.442` (top-5 PCs removed). |
| 05 · Yeast *snf2Δ* counts & NB offset | Real yeast WT median `Var/Mean = 1.792`; NB NLL `3.907` beats Poisson `4.579` (`θ ≈ 63.2`). Offset GLM recovers `w = 0.566` vs analytic `0.565` and fitted `θ ≈ 13.6`. |
| 06 · Protein RoPE Transformer & VEP | 0 shared 8-mers across 1,133 train / 267 dev proteins. Zero-shot Δ-LLR: start codon `-3.87`, radical hydrophobic→charged `-0.667` vs conservative `-0.392`. |
| 07 · *E. coli* DNA RC-CNN & ISM | 354/356 held-out block windows survive 21-mer filter. Exact RC max logit diff `0.000`; ISM peaks at Shine–Dalgarno (`pos 50`, core/flank sensitivity ratio `1.80×`). |
| 08 · Training systems (`fp32`/`bf16`) | Microbatch param diff `7.45 × 10⁻⁹`, stateful restart diff `0.0`, activation-checkpointing grad diff `0.0`. Dense attention memory at `L = 65,536` = `1,048,576 MiB`. |
| 09 · 3D PDB flow matching & 2D montage | Held-out 3D backbone RMSD drops `2.20 Å → 1.75 Å`; generated Cα–Cα bond length `3.93 Å` (real PDB `3.80 Å`). 2D microscopy MSE `1.005 → 0.062`. |
| 10 · PBMC3k mini-scVI & perturbations | Held-out nats/molecule: prior `4.592`, smoothed `4.562`, NB-VAE `4.485` (`θ ≈ 7.53`). Perturbation holdout MSE: linear `0.0245` beats control-mean `0.110` and naive VAE latent arithmetic `0.120`. |
| 11 · Spatial tissue graphs | New-slide accuracy `0.990` vs scrambled edges `0.561`; rotation max error `0.0`, permutation max error `3.8 × 10⁻⁶`. |
| 12 · PBMC3k multi-modal contrastive | Pools of 32 held-out cells (chance `0.031`): raw cosine `0.064` → learned InfoNCE `0.453` top-1 (`0.840` top-5; shuffled control `0.041`). |
| 13 · 3D PDB geometry & SE(3) EGNN | 1-distance baseline `0.968`, 10-distance MLP `0.975`, raw-XYZ rotation logit drift `5.39`, SE(3) EGNN `0.955` with scalar error `5.7 × 10⁻⁶` and 3D coordinate equivariance error `4.1 × 10⁻⁶ Å`. |
| 14 · Homology-split LoRA adaptation | 96 labeled proteins, 267 unseen homology clusters (0 shared 8-mers): frozen Brier `0.229`, **LoRA (801 params) Brier `0.165` (`AUROC 0.781`)**, full fine-tune (9,249 params) overfits to Brier `0.306`. |
| 15 · Calibration & UCB active learning | Shifted Brier `0.299 → 0.246` (`T = 2.59`). 6-round wet-lab optimization (optimum `2.126`): greedy trapped at `0.992`, random `1.688`, UCB (`β = 2.0`) finds exact optimum `2.126`. |
| 16 · Frozen study capstone | Preregistered selection, separate calibration mice, SHA-256 checkpoint verification, and exact reversed-column fresh-process CSV replay verified. Final test numbers omitted here so you register decisions first. |

## Reproducible verification commands

```sh
python tools/verify.py --device mps
python tools/verify.py --device cpu
python tools/verify_workshops.py --device mps
```

`tools/verify_workshops.py` starts a temporary loopback reader server, runs both the default and a variant build for all 16 workshops, tests edited AST tensor expressions in Units 03 and 06 plus invalid-shape rejection, verifies the PNG microscopy montage in Unit 09, and runs the separate frozen final evaluation gate in Unit 16.
