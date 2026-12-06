# scpfn: CellPrior and CellPFN

Code, configurations and weights for *scPrior: a domain-specific prior boosts single-cell analysis from few labels
across studies and species*.

**CellPrior** is a procedural simulator of single-cell RNA-sequencing experiments. For every simulated dataset it draws
an experiment design (studies and batches, donors with covariates, a hierarchy of cell types and the gene programs that
distinguish them), samples cells as UMI counts and keeps the labels of every cell. **The prior** cuts these datasets into
gene-anonymous few-shot tasks: a few labelled cells per class, query cells to classify, and genes without names in
random order. **CellPFN** is a 12.3-million-parameter network trained only on such tasks. Given the labelled cells of a
new dataset, it classifies the query cells in one forward pass, without normalization, gene selection or training.
The same prior also improves released tabular foundation models (TabICLv2, Kumo-L) through continued training.

![CellPrior and the prior](https://github.com/gigcell/scpfn/raw/HEAD/docs/figures/fig1_cellprior.png)

The repository holds two Python packages:

| Package | In the paper | Content |
|---|---|---|
| [`pyscprior`](https://github.com/gigcell/scpfn/blob/HEAD/pyscprior) (PyScPrior) | CellPrior and the prior | simulator; simulated datasets and few-shot training tasks; prior configurations |
| [`scpfn`](https://github.com/gigcell/scpfn/blob/HEAD/scpfn) | CellPFN | network, training (also continued training of TabICLv2 and Kumo), inference, evaluation |

## Results

Mean balanced accuracy (%) with 1, 10 or 100 labelled cells per class, from the paper (Table 2). S1: 72 cross-study
human cell-typing tasks (43 with 100 cells); S3: cell typing across 12 species (37 tasks, 21 with 100 cells); S3 unseen:
four tasks from species that no foundation model saw; S4: donor phenotypes (donor AUROC × 100, four donors per class)
and perturbation identity (ten cells per class). Explain: median seconds to attribute the prediction for one cell to
every gene. CellPFN reads all genes; tabular models, logistic regression and kNN read 2,000 highly variable genes
selected on the labelled cells.

| Model | S1 · 1 | S1 · 10 | S1 · 100 | S3 · 1 | S3 · 10 | S3 · 100 | S3 unseen · 1 | S3 unseen · 10 | S4 donor | S4 pert. | Explain (s/cell) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CellPFN | 60.3 | 80.3 | 82.2 | **59.3** | 80.2 | **91.0** | 47.6 | 76.5 | 66.3 | 40.4 | **0.060** |
| TabPFN-3.5† | 37.4 | 80.1 | 82.7 | 29.2 | 79.7 | 87.3 | 20.9 | 77.4 | – | – | 2.4 |
| TabICLv2 | 47.8 | 78.8 | 82.4 | 42.0 | 79.2 | 87.5 | 30.6 | 77.8 | 65.8 | 34.1 | – |
| TabICLv2 + cellular prior | 57.7 | **81.3** | **83.6** | 54.7 | 80.3 | 88.7 | 39.3 | 77.8 | 67.0 | 41.9 | – |
| Kumo-L | 50.8 | 80.2 | 82.8 | 47.0 | 80.9 | 87.9 | 34.5 | 80.6 | 66.4 | 40.2 | – |
| Kumo-L + cellular prior | 59.2 | **81.3** | 83.3 | 58.7 | **81.6** | 88.0 | **49.1** | **81.4** | 66.4 | **42.0** | 3.3 |
| UCE | 73.4\* | **83.3**\* | 81.3\* | 57.0\* | 71.5\* | 78.9\* | 27.5 | 54.9 | 66.1\* | 25.0 | 139 |
| TranscriptFormer (Metazoa) | 72.0\* | 78.8\* | 79.8\* | 57.7\* | 72.1\* | 83.8\* | 28.0 | 60.2 | 63.1\* | 30.4 | – |
| TranscriptFormer (Sapiens) | 62.1\* | 77.1\* | 78.8\* | 36.0\* | 57.1\* | 67.8 | 22.5 | 52.5 | 62.7\* | 31.1 | 47.3 |
| SCimilarity§ | _**76.8**_\* | _78.2_\* | 76.9\* | _70.3_ | _73.8_ | _78.5_ | – | – | 64.8\* | 26.5 | – |
| scConcept (170M) | 63.6\* | 79.0\* | 78.9\* | _53.8_\* | _71.3_\* | _83.1_\* | – | – | 65.4\* | 26.9 | – |
| scConcept (30M) | 64.4\* | 79.7\* | 78.6\* | _64.3_ | _79.6_ | _85.6_ | – | – | 63.8\* | 25.7 | – |
| scGPT | 62.6\* | 78.4\* | 77.1\* | _64.2_ | _80.9_ | _85.5_ | – | – | 65.3 | 25.5 | 11.0 |
| Geneformer V2 | 49.3\* | 78.9\* | 80.2\* | _53.3_\* | _82.4_\* | _88.8_ | – | – | 67.7\* | 37.0 | 152 |
| Geneformer V1 | 35.3\* | 61.4\* | 69.6\* | _34.9_ | _59.4_ | _74.2_ | – | – | 63.1 | 24.7 | – |
| scPRINT-2 | _**64.3**_ | _70.8_ | 73.4 | _34.0_ | _42.2_ | 47.2 | – | – | 63.5 | _16.3_ | – |
| Logistic regression | 40.2 | 77.9 | 81.3 | _35.6_ | 78.6 | 87.3 | 25.1 | 74.0 | 66.9 | 33.9 | – |
| kNN | 39.6 | 57.2 | 77.4 | 33.7 | 56.7 | 85.6 | 21.4 | 47.4 | **68.7** | 17.9 | – |
| CellTypist | 42.2 | 74.8 | 80.3 | 41.1 | 77.1 | 87.6 | 30.5 | 77.4 | – | – | – |
| SingleR | 55.4 | 78.3 | 79.3 | 52.6 | 77.5 | 87.4 | 34.9 | 66.7 | – | – | – |
| Seurat label transfer | – | 76.1 | 81.1 | – | 69.0 | 86.8 | – | 58.5 | – | – | – |
| scANVI | – | 75.1 | 80.4 | – | 75.3 | 86.1 | – | 74.0 | – | – | – |

\* the model saw query cells of at least one averaged task in pretraining. _Italics_: mean over the subset of tasks
the model could be applied to (not comparable with full-suite means). **Bold**: best overall and best without
pretraining exposure. – not applicable or not run. † non-commercial licence. § trained with cell-type labels.

- With one labelled cell per class, CellPFN exceeded the large tabular foundation models on S1 by 9.5–22.9 points
  and matched them with 10–100 cells.
- Continued training on 40,000 tasks of the same prior raised the one-cell accuracy of Kumo-L by 8.4 and of TabICLv2
  by 9.7 points.
- Across all evaluation suites and support budgets, a model trained on the prior was the most accurate, or level with
  the most accurate, in 31 of 40 comparisons.

![Results](https://github.com/gigcell/scpfn/raw/HEAD/docs/figures/fig2_results.png)

## System requirements

- Linux. This release was tested on Ubuntu 24.04 (aarch64, NVIDIA GB10, CUDA 13.0); the paper's models were trained
  with the same code and package versions on Ubuntu 24.04 (x86-64, NVIDIA H100 80 GB, CUDA 13.0). Inference also runs
  on CPU; any operating system with PyTorch should work for inference but is untested.
- Python 3.11 with the versions in [`environment.yml`](https://github.com/gigcell/scpfn/blob/HEAD/environment.yml): PyTorch 2.11.0, NumPy 2.4.4, SciPy 1.17.1,
  pyvinecopulib 0.7.5, PyYAML 6.0.3, safetensors and, for AnnData input, anndata 0.12.10 and pandas 2.3.3. The
  continued training and evaluation of TabICLv2 and Kumo use their own environments (`environment-tabicl.yml` with
  tabicl 2.2.0; `environment-kumo.yml` with PyTorch 2.14 and structured-data-models), as in the paper.
- Inference: any CPU or one GPU. Training: one GPU (the paper's CellPFN runs used up to 13 GB of GPU memory) and
  4–8 CPU cores with 32 GB RAM for the simulator workers; the large-study and combined ablations hold datasets of up to
  3 GB each and need more (up to about 120 GB with eight workers).

## Installation

```bash
conda env create -f environment.yml      # Python 3.11 and the tested versions
conda activate scpfn
pip install -e pyscprior -e "scpfn[anndata,train]"
```

Typical install time: 5–10 minutes, mostly downloading PyTorch. pyvinecopulib has no wheel for Linux aarch64; there it
is compiled during the install (Eigen 3.4, Boost headers and the compilers come from conda-forge via `environment.yml`).

## Model weights

Download one model into `weights/`. CellPFN is the default.

| Model | File | Size | Input | Environment | Licence |
|---|---|---:|---|---|---|
| **CellPFN** | [`cellpfn.safetensors`](https://drive.google.com/file/d/1-T325zr5KZrgpGRLWrfJpi5_BJFpzXIV/view?usp=sharing) | 49 MB | all genes | `environment.yml` | BSD-3-Clause |
| TabICLv2 + cellular prior | [`tabiclv2_cellular_prior.ckpt`](https://drive.google.com/file/d/12o8qMtb5-7a7f1aOjutXhqn4BTqpWhI8/view?usp=sharing) | 110 MB | 2,000 highly variable genes | `environment-tabicl.yml` | BSD-3-Clause |
| Kumo-L + cellular prior | [`kumo_l_cellular_prior.pt`](https://drive.google.com/open?id=10wDDKhL1zE84MMIp_25HTzpaDaqgcuA8&usp=drive_fs) | 855 MB | 2,000 highly variable genes | `environment-kumo.yml` | OpenMDW-1.1 |

Every checkpoint of the paper, with the licence texts, is in the
[shared folder](https://drive.google.com/drive/folders/1M9AsuWcLO44-3SyZVAFYf_KJtj7s6QoM?usp=sharing). The three
models above are in its top level. The other 41 are in `paper_checkpoints/`: training stages, ablations,
technical-noise arms, Kumo-S arms and training states, each listed with its role in
[`docs/weights.md`](https://github.com/gigcell/scpfn/blob/HEAD/docs/weights.md).

## Demo

After downloading the CellPFN weights to `weights/cellpfn.safetensors` (see [Model weights](#model-weights)):

```bash
python examples/demo.py --weights weights/cellpfn.safetensors     # add --device cpu to run without a GPU
```

PyScPrior simulates one experiment from seeds outside the training data, the demo cuts a task with eight cell types,
10 labelled cells per type and 800 query cells from held-out donors, and CellPFN labels the query cells. Expected output:

```
simulated one experiment (8 donors x 8 cell types x 256 cells x 8192 genes) in 17 s
task: 8 cell types, 80 labelled cells, 800 query cells from held-out donors, 8192 genes
CellPFN on cuda: balanced accuracy 98.7% (chance 12.5%) in 44 s
```

Run time: about 1 minute with a GPU (NVIDIA GB10) and about 7 minutes on 8 CPU cores (2.4 GB memory), where the
accuracy is 98.5% (float32 instead of bfloat16).

## Use on your own data

CellPFN needs a labelled reference and query cells measured on the same genes; gene names are used only to align the
two, never by the model. Give it raw UMI counts (it normalizes internally). Already normalized log1p(CP10k) values
also work and are detected automatically.

```python
import anndata as ad
from scpfn import annotate

reference = ad.read_h5ad("reference.h5ad")        # labelled cells, e.g. 10 per cell type
query = ad.read_h5ad("query.h5ad")                # cells to label
labels, probabilities = annotate(reference, query, "cell_type", model="weights/cellpfn.safetensors")
```

`annotate` intersects the genes by `var_names` (pass `layer=` if the counts are not in `.X`) and returns a label and the
class probabilities per query cell. For arrays, use the scikit-learn-style classifier:

```python
from scpfn import CellPFNClassifier

clf = CellPFNClassifier.from_pretrained("weights/cellpfn.safetensors")   # GPU if available, else CPU
clf.fit(X_support, y_support)            # cells x genes, any label type
proba = clf.predict_proba(X_query)       # columns in the order of clf.classes_
```

From the command line: `scpfn predict --model weights/cellpfn.safetensors --reference ref.h5ad --query query.h5ad
--label-key cell_type --out predictions.csv`.

On a GPU, CellPFN runs in bfloat16 as in the paper; the support set is read once and query cells are scored in batches
of 32. A GPU is strongly recommended for more than a few hundred query cells: in the paper, 10,000 query cells over
20,000 genes took 4.9 h on 16 CPU cores (peak memory 2.3 GB).

## PyScPrior: simulated datasets and tasks

Each prior is one flat, commented YAML file in [`configs/prior/`](https://github.com/gigcell/scpfn/blob/HEAD/configs/prior):

| Config | Used for |
|---|---|
| `baseline.yaml` | the baseline prior (training to 80k updates; the C0 control) |
| `cellular.yaml` | the cellular prior (every model from 80k updates on; continued training of TabICLv2 and Kumo) |
| `technical_stack.yaml` | the cellular prior with the calibrated technical-noise stack: ambient RNA, 5′ bias, batch gene scale and dropout fitted on ten real atlases; doublets, FFPE decay, plate scale, expression jitter and panel masks at mild values |
| `ablation_study_observation.yaml`, `ablation_large_studies.yaml`, `ablation_wide_panels.yaml`, `ablation_combined.yaml` | the four prior ablations |
| `ambient_rna.yaml`, `doublets.yaml`, `five_prime_ffpe.yaml` | noise added to the prior in the Kumo-S experiments |
| `difficulty_markermix.yaml` | weaker cell-type markers in part of the datasets (Kumo-S arm D) |

Simulate datasets as AnnData (16,384 cells × 8,192 genes each, about 30 s per dataset on one core):

```bash
pyscprior simulate --config configs/prior/cellular.yaml --datasets 2 --out simulated.h5ad
```

`obs` holds the cell type, donor and the donor covariates; the class structure and latent variables stay with the
simulator. In Python, the training tasks of any run come out in training order:

```python
import pyscprior

run = pyscprior.load_run("configs/train/cellpfn/04_G1v2p.yaml")
for task in run.stream(workers=4):      # four datasets at a time, 32 tasks each
    task.support_x, task.support_y, task.query_x, task.query_y, task.observation_mode
```

Every dataset and task is a pure function of the configuration and its index. The released code reproduces the
paper's training data bit for bit; we verified this against the dataset and task hashes recorded in the training logs
of every CellPFN run.

## Training

Every model of the paper has one config: the prior, the task stream, the model, the optimizer and where training
starts. Train with `scpfn train --config <config>`; outputs go to `runs/` (a training log, checkpoints and resumable
states; resume an interrupted run with `--resume runs/cellpfn/<config>/states/latest.pt`).

**CellPFN** ([`configs/train/cellpfn/`](https://github.com/gigcell/scpfn/blob/HEAD/configs/train/cellpfn)): updates of four tasks on one GPU. Each stage starts
from the final state of the stage it names; the released parent states let you rerun one stage without the stages
before it. Times of the paper's runs (one NVIDIA H100, eight simulator workers):

| Config | Prior | Updates | Starts from | Model | Time |
|---|---|---|---|---|---|
| `01_baseline_0-40k` | baseline | 0–40,000 | random initialization | | 13 h |
| `02_baseline_40k-64k` | baseline | 40,000–64,000 | stage 01 | | 24 h |
| `03_baseline_64k-80k_R10K` | baseline | 64,000–80,000 | stage 02 | R10K | 27 h |
| `04_G1v2p` | cellular | 80,000–96,000 | R10K, with the gene–gene operator added (zero-initialized) | **CellPFN** (G1v2p; also 88k, 80k) | 37 h |
| `04_C1v2p`, `04_D1v2p` | cellular | 80,000–96,000 | R10K (no operator; diagonal operator) | C1v2p, D1v2p | 34 h, 37 h |
| `04_C0` | baseline | 80,000–96,000 | R10K | C0 | 34 h |
| `05_GS1`, `05_GL1` | cellular | 96,000–100,000 | G1v2p | GS1, GL1 | 11 h, 23 h |
| `05_ablation_*` (four) | the ablation priors | 96,000–100,000 | G1v2p | the prior ablations | 10–18 h |
| `05_C1v2pT`, `05_C1v2pS` | technical stack; cellular | 96,000–100,000 | C1v2p | C1v2pT, C1v2pS | 8 h |

```bash
bash scripts/reproduce_cellpfn.sh          # the whole chain, in order
scpfn train --config configs/train/cellpfn/05_GS1.yaml   # one stage (its start state must exist)
```

**Continued training of TabICLv2 and Kumo** ([`configs/train/tabular/`](https://github.com/gigcell/scpfn/blob/HEAD/configs/train/tabular)): 2,500 updates of 16
cellular tasks and four tasks from TabICL's own prior, from the released weights. TabICLv2 runs need
`environment-tabicl.yml`, Kumo runs `environment-kumo.yml` (the two use different PyTorch versions). On one H100:
TabICLv2 5.4 h, Kumo-L about 5 h, Kumo-S 2.9 h.

```bash
bash scripts/reproduce_tabular.sh tabiclv2_c2b kumo_large_k2b    # or no argument for all 14 runs
```

**Reproducibility.** The simulated datasets and tasks are a pure function of the configs. We verified the released
code against the hashes of the datasets and tasks recorded during the paper's training runs, for every CellPFN run,
on two architectures (x86-64 with an H100, aarch64 with a GB10): they are identical. Two limits apply. In the first
10,000 datasets, a small analytic check decides whether a task enters the loss; for about 0.5% of those early tasks
the check lies exactly at its threshold, and last-bit differences of the linear algebra library can flip the decision
between machines. The tables of the TabICLv2 and Kumo runs involve an SVD and TabICL's own prior, whose floating-point
results differ slightly between CPU architectures. GPU training itself is not bitwise deterministic unless you set
`deterministic: true` in a config (slower). The trained weights of the paper are released
([Model weights](#model-weights)), so none of this affects the evaluated models.

## Evaluation

`scpfn evaluate --config <yaml>` scores models on a labelled reference and a query from another study with the
paper's protocol: for each support budget (labelled cells per class) and draw, it samples the labelled cells, uses up
to 1,000 query cells at their natural class frequencies, and reports the balanced accuracy. CellPFN reads the raw
counts of all genes measured in both datasets; TabICLv2 and Kumo models (`kind: tabicl`, `kind: kumo`, installed with
`environment-tabicl.yml` or `environment-kumo.yml`) read log1p(CP10k) values of 2,000 highly variable genes selected on
the labelled cells only, as in the paper.

**Worked example.** Task S1-50f6ee1cd178 of the paper: endothelial and smooth muscle cells of the human ovary, labelled
cells from five donors of one study, query cells from six donors of another
([`configs/eval/example_ovary.yaml`](https://github.com/gigcell/scpfn/blob/HEAD/configs/eval/example_ovary.yaml)):

```bash
bash examples/worked_example.sh      # downloads the two public CELLxGENE datasets (360 MB) and runs the evaluation
```

Expected output (about 15 minutes on one GPU):

```
CellPFN                          B=1    draws=10  balanced accuracy 57.4 (sd 7.5)
CellPFN                          B=10   draws=10  balanced accuracy 95.9 (sd 3.5)
CellPFN                          B=100  draws=10  balanced accuracy 99.2 (sd 0.4)
```

The paper reports 61.9, 95.5 and 98.9% for this task over its own support draws. Per-draw results go to
`runs/example_ovary.csv`. To evaluate on your own data, copy the config and set `reference`, `query`, `label_key` and,
optionally, `classes` and `label_map`. The paper's complete per-task and per-draw results are in its Source Data.

## Citation

Philipp Flotho, Moritz Piening, Pirya Rani, Matthias Flotho, Andreas Keller. scPrior: a domain-specific prior boosts
single-cell analysis from few labels across studies and species.
[bioRxiv 2026.11.29.770017](https://www.biorxiv.org/content/10.64898/2026.11.29.770017) (2026).
https://doi.org/10.64898/2026.11.29.770017

```bibtex
@article{flotho2026scprior,
  title   = {{scPrior}: a domain-specific prior boosts single-cell analysis from few labels across studies and species},
  author  = {Flotho, Philipp and Piening, Moritz and Rani, Pirya and Flotho, Matthias and Keller, Andreas},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.11.29.770017}
}
```

## Licence

Code and CellPFN weights: BSD-3-Clause ([LICENSE](https://github.com/gigcell/scpfn/blob/HEAD/LICENSE)). The adapted TabICLv2 weights keep the TabICL licence
(BSD-3-Clause) and the adapted Kumo weights the NVIDIA OpenMDW-1.1 licence ([licenses/](https://github.com/gigcell/scpfn/blob/HEAD/licenses)).
