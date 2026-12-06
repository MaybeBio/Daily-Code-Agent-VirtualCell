# Lador: bilinear single-cell foundation models

Lador is a family of masked-expression transformers trained from scratch on human single-cell RNA
data, from 18M to 1.13B parameters. Two parts of each layer differ from a standard transformer: the
feed-forward block is bilinear, `W2[(W1a x) * (W1b x)]`, and attention squares and normalises its
scores instead of using a softmax. Because the bilinear block is an exact quadratic form of its
input, the interaction between any two genes can be computed from the trained weights, applied to
each gene's own representation (its input to the feed-forward block, averaged over cells). The model
never computes this pairwise term during inference. The paper below shows that this interaction
score ranks curated regulatory edges above classical network inference methods and, with layers
chosen on held-out factors, above the readouts of other single-cell foundation models, and that a
directed version of the score orients regulatory edges. Much of the ranking reflects how often a
gene is a target of any factor: a target-popularity score built from the same score matrix,
identical for every factor, performs as well.

This repository holds the training, evaluation and analysis code. The trained checkpoints are on
Hugging Face: <https://huggingface.co/Sheldor98/lador>.

## Paper

Kendiukhov I, Smith LR, Dooms T. *A tensor single-cell foundation model enables better gene
regulatory network inference by making gene interaction readable from its weights.* Manuscript
submitted to Computational Biology and Chemistry, 2026.

The paper is the reference description of the results. The scripts that produced them are in this
repository, and Supplementary Section S7 of the paper names the script for each result. The scripts
record what was run. Most do not run unchanged: they use file locations from the environment they ran
in (for example `/workspace/...` on a GPU server), set near the top of each script, and some need
external packages (scGPT, Geneformer, UCE, STATE) and their checkpoints.

## Models

| checkpoint | parameters | width | layers | heads | feed-forward width | cells in training corpus |
|---|---|---|---|---|---|---|
| `ours-1.13B` | 1,135.9M | 2048 | 24 | 16 | 4096 | 96,591,226 |
| `ours-314M` | 315.2M | 1024 | 24 | 8 | 2048 | 22,000,000 |
| `ours-52M-3Mcells` | 52.4M | 512 | 8 | 4 | 1024 | 3,000,000 |
| `ours-52M-1Mcells` | 52.4M | 512 | 8 | 4 | 1024 | 1,000,000 |
| `ours-52M-71kcells` | 52.4M | 512 | 8 | 4 | 1024 | 71,376 |
| `ours-18M-71kcells` | 18.3M | 256 | 4 | 4 | 512 | 71,376 |

The folder names on Hugging Face use `ours-`; `ours-314M` is the paper's Lador-314M, and the same
holds for the other sizes. Not every corpus cell was seen during training: the 1.13B drew 90.7M cells
and the 52M models on the 3M and 1M corpora drew 1.28M and 0.77M cells at random. The 314M corpus size
is 11 shards of 2,000,000 cells. The two 71k models were trained on 71,376 Tabula Sapiens cells
(immune, kidney and lung); the others on the CELLxGENE census.

All checkpoints share one vocabulary of 60,697 tokens (60,694 genes plus `<pad>`, `<cls>` and
`<eoc>`), stored in `vocab.json` here and on Hugging Face. It is scGPT's whole-human vocabulary.

The input is a cell's top 512 genes by raw count, among genes that are in the vocabulary and have a
count above zero. Their counts are binned per cell into 50 quantile bins (1 to 50, computed over those
genes, ties broken at random); value 51 marks a masked position and 52 a padded one. See
`tokenize_csr_row` and `batch_of` in `code/training/scale_lib.py`. A different tokenisation gives
different results.

### Loading a checkpoint and running one cell

These are plain PyTorch models, not `transformers` models, so `from_pretrained` does not apply. Run
this from the root of this repository.

```python
import json, sys
import numpy as np, torch
from huggingface_hub import snapshot_download
from safetensors.torch import load_file

sys.path.insert(0, "code/training")
from scale_lib import ScratchSCGPT, N_BINS, tokenize_csr_row, batch_of

name = "ours-314M"
root = snapshot_download("Sheldor98/lador",
                         allow_patterns=["vocab.json", f"{name}/config.json", f"{name}/{name}.safetensors"])
vocab = json.load(open(f"{root}/vocab.json"))            # gene symbol -> token id
cfg = json.load(open(f"{root}/{name}/config.json"))["config"]
model = ScratchSCGPT(len(vocab), "bilinear", cfg["d"], cfg["layers"], cfg["heads"], cfg["dff"], N_BINS)
model.load_state_dict(load_file(f"{root}/{name}/{name}.safetensors"))
model.eval()

# one cell: gene symbols of the matrix columns, and the cell's non-zero columns and raw counts
genes = ["CD3E", "CD74", "LYZ", "MALAT1", "B2M"]
cols, counts = np.array([0, 1, 2, 3, 4]), np.array([3.0, 10.0, 1.0, 25.0, 40.0])
col2vocab = np.array([vocab.get(g, -1) for g in genes])
gid, val, n = tokenize_csr_row(cols, counts, col2vocab, np.random.default_rng(0),
                               pad_token=vocab["<pad>"])
data = {"gid": torch.tensor(gid[None]), "val": torch.tensor(val[None]), "n": torch.tensor([n])}
g, vbin, pad, _, _ = batch_of(data, [0], "cpu", torch.Generator().manual_seed(0), mask_ratio=0.0)
with torch.no_grad():
    hidden = model.encode(g, vbin, pad)   # per-gene hidden states, shape (1, 512, width)
```

`pad_token=vocab["<pad>"]` is required for cells with fewer than 512 genes. Prefer the
`.safetensors` files. The `original_pytorch/*.pt` files on Hugging Face are Python pickles, and
`torch.load` on a pickle can run arbitrary code.

## Repository layout

| folder | contents |
|---|---|
| `code/training/` | model class and tokeniser (`scale_lib.py`), data pipeline, and training on one GPU, on several GPUs (DDP) and on a cluster; `32_pretrain_scratch.py` and `scgpt_io.py` trained the two 71k models |
| `code/eval/` | gene-pair scores (bilinear interaction score, attention, cosine, in-silico deletion), negatives matched on co-expression and abundance, paired bootstrap, classical baselines (GENIE3 and GRNBoost2 re-implemented with scikit-learn ExtraTrees and XGBoost, partial correlation, Pearson correlation), tissue transfer, edge direction, CRISPR and ChIP-Atlas validation, dataset reliability; loaders for UCE and STATE |
| `code/common/` | shared helpers imported by many scripts: model wrappers for feature extraction (`embedders.py`; its `Ours` and `OursRandom` classes wrap a separate multimodal model whose library is not included), and the frozen-head evaluation used for the cell- and gene-level tasks (`run_eval.py`, `finetune_lib.py`) |
| `code/mechinterp/` | analysis of the model's internals: closed-form checks, gauge invariance, the attention-score split, head statistics, sparse autoencoders, circuit tracing, geometry. Most scripts have a result `.json` beside them, sometimes under a different name (for example, `sae_full_b.py` wrote what is stored as `sae_sae_stageB.json`). The folder also holds the model and trainer for the 2×2 softmax/GELU control (`scale_lib_c2.py`, `scale_train_c2.py`) |
| `code/gpl/` | models with the same attention and bilinear feed-forward blocks but with rank positions (rotary encoding), a causal mask and a vocabulary output head, trained with a ranking objective (GPL); class `GPLTensor` in `gpl_model.py` |
| `paper/` | scripts that draw the paper's figures and graphical abstract, score the 1.13B on the classical-method comparison, and sweep layers and token caps for the gene-level tasks, with their result files |
| `results/grn_benchmark/` | result files of the network-inference benchmark (152 JSON files) |
| `archive/` | earlier internal summaries, superseded by the paper |

## Data

All data are public: the CELLxGENE census and Tabula Sapiens (training and evaluation tissues),
DoRothEA, TRRUST v2 and SIGNOR (curated networks), the Replogle, Papalexi, Adamson and Norman
perturbation screens, and ChIP-Atlas. Supplementary Section S7 of the paper lists every resource.

## Licence

The code and the model checkpoints are released under the MIT License (see `LICENSE`). `vocab.json` is scGPT's vocabulary and keeps scGPT's MIT License (see `THIRD_PARTY_NOTICES.md`).
