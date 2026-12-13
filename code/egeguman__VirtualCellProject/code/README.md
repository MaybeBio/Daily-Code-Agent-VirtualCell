# VirtualCellProject

A model that predicts how a human cell's gene expression changes when a single gene is knocked down.

## The idea

A *virtual cell* is a program that answers one question: **what happens to a cell under a given perturbation?**

Here a perturbation is a CRISPRi knockdown of one gene, and "what happens" means the cell's gene expression afterwards. Real perturbation experiments are slow and expensive. A model that predicts their outcome lets you screen many candidate perturbations computationally and then test only the most promising ones in the lab.

## Data

The project uses the **Arc Institute Virtual Cell Challenge (2025)** dataset, which comes from single-cell RNA sequencing:

- **Training set:** 221,273 cells × 18,080 genes. Each cell is either a control (`non-targeting`) or has one of 150 genes knocked down.
- **Validation set:** a separate file of perturbations for evaluating the model.

The model also needs a numeric description of each perturbed gene. For that it uses **ESM2 gene embeddings**: vectors computed by a protein language model from each gene's protein sequence. Genes with similar proteins get similar vectors, which is what allows the model to make predictions for genes it never saw during training.

## How the model works

```
perturbed gene ──► ESM2 embedding ──► neural net ──► predicted change in expression
                                                              │
control cell expression ─────────────────────────────────►  (+)  ──► predicted expression
```

The model predicts the **change from the control state** (the delta) rather than the full expression profile. The model has two parts:

- **Input:** the ESM2 embedding of the knocked-down gene.
- **Network:** a small MLP with one hidden layer, LayerNorm and GELU. It outputs a delta for each gene, and that delta is added to the average control-cell expression.

Training pipeline:

1. **Normalise:** scale each cell to 10,000 total counts and log-transform (`log1p`).
2. **Split by perturbation, not by cell:** 80% of the perturbed genes go to training and 20% to validation. This tests whether the model can predict perturbations it has never seen.
3. **Select genes:** keep the 2,000 most variable genes, chosen from the training perturbations and controls only.
4. **Pseudobulk:** average all cells that share a perturbation into one profile. Individual cells are very noisy; the averages give a stable signal.
5. **Loss:** L1 error plus a cosine term. The cosine term rewards getting the direction of the change right, that is, which genes go up and which go down.
6. **Baseline comparison:** compare against a naive model that predicts the average training perturbation for every gene. A useful model has to beat this.

The main metric is the **Pearson correlation between the predicted and true expression changes** on the validation perturbations.

## Project structure

```
src/
  ml/
    VirtualCell.py          # the model
    PerturbationDataset.py  # PyTorch dataset
    utils.py                # gene embeddings + pseudobulk helpers
    eval.py                 # loss, baseline metrics, Pearson delta correlation
  notebooks/
    notebook.ipynb          # data download and exploration
scripts/
  train_baseline.py         # trains the baseline model, saves checkpoints to models/
  train.py                  # experimental training script (work in progress)
  app.py                    # Streamlit app to explore predictions
data/                       # datasets + embeddings (not tracked by git)
models/                     # saved checkpoints (not tracked by git)
```

## Setup

Requires Python 3.11+.

```bash
python -m venv .venv
source .venv/bin/activate
pip install torch scanpy mygene tqdm streamlit gcsfs
pip install -e .          # makes the `ml` package importable
```

### Data

1. **Challenge data:** run [src/notebooks/notebook.ipynb](https://github.com/egeguman/VirtualCellProject/blob/HEAD/src/notebooks/notebook.ipynb). It downloads `adata_Training.h5ad` (about 15.5 GB) and `adata_Validation.h5ad` (about 6.9 GB) from the public Arc Institute bucket into `data/vcc/`.
2. **ESM2 embeddings:** download `full_embeddings.tar.gz` from the [gene embedding benchmark on Zenodo](https://zenodo.org/records/16764517). Extract the ESM2 files to:
   ```
   data/embeddings/ESM2/ESM2_emb.csv
   data/embeddings/ESM2/ESM2_genelist.txt
   ```
   On first run the gene IDs are mapped to gene symbols and the result is cached to `data/embeddings/gene_to_emb.pkl`.

## Usage

Run all commands from the repository root.

**Train**

```bash
python scripts/train_baseline.py
```

Each epoch prints the training loss, validation loss and validation correlation, followed by the baseline's numbers for comparison. The best checkpoint is saved to `models/model_<timestamp>.pth`. It contains the model config, the weights and the list of selected genes.

**Explore predictions**

```bash
streamlit run scripts/app.py
```

Pick a gene to knock down and see the 100 genes whose expression the model predicts will change the most. The app loads the most recent checkpoint in `models/`.

**Hardware note:** loading and normalising the full training matrix uses about 15 GB of RAM, and peaks higher during gene selection. On a 24 GB machine it still works, but it swaps to disk. Training uses CUDA or Apple MPS when available.

## Status and next steps

- [x] Data pipeline and baseline model
- [ ] Train the baseline and record its validation scores
- [ ] Improve the model *(in progress)*

The training set has only 150 perturbed genes, so each validation split holds about 30 perturbations. Scores will be noisy; compare changes over several random seeds before trusting an improvement.
