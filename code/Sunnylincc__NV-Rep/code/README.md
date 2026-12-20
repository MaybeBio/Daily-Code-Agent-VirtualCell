# NV-Rep

NV-Rep is a representation of single neurons for studying selective vulnerability. Each cell is described by the text-derived vectors of its most highly expressed genes, and a small projection head trained with a supervised contrastive loss refines these cell embeddings. This repository contains the model, the code that benchmarks it against scVI, scGPT, scFoundation and GenePT, and the downstream analyses of retinal ganglion cell (RGC) vulnerability, from gene ranking to the selection of transcription factors for knockdown.

<p align="center">
  <img src="https://github.com/Sunnylincc/NV-Rep/raw/HEAD/assets/nvrep_overview.png" alt="Overview of NV-Rep: gene summaries and single-cell counts feed the model (gene vectors, stage 1 cell embedding, stage 2 contrastive module), which feeds the evaluation and RGC vulnerability analyses" width="900">
</p>

## Repository layout

| Folder | Contents |
|---|---|
| `nvrep/` | The model as a small Python package (stage 1 cell embedding, stage 2 contrastive module, choice of K inside the training cells) |
| `examples/` | `run_nvrep.py`, a minimal example on any .h5ad file with labels |
| `tests/` | `check_nvrep_matches_benchmark.py`, which confirms that `nvrep/` gives the benchmark's results |
| `01_prep/` | Gene vectors from text (GenePT ada-002 conversion, open-source encoders), scFoundation embeddings |
| `02_benchmark/` | Leak-free benchmark on motor neurons (MN) and RGCs, nested choice of K, module experiments, compute cost, figures and slide builders. See `02_benchmark/README.md` |
| `03_gene_ranking/` | Ranking of genes along the NV-Rep vulnerability axis in four RGC types and the gene-ranking figure panels. See `03_gene_ranking/README.md` |
| `04_tf_analysis/` | Transcription factors that separate susceptible from resilient RGC types across 43 types and the optic nerve crush time course. See `04_tf_analysis/README.md` |
| `05_perturbation/` | In silico knockout and overexpression of candidate genes in NV-Rep, genome-wide screens, regulon screen and the perturbation figures. See `05_perturbation/README.md` |
| `06_cross_species/` | Benchmark of the NV-Rep module on human, macaque and marmoset RGCs (within-species cross-validation, Colab notebooks). See `06_cross_species/README.md` |
| `Embedding Generation.ipynb`, `Contrastive Learning.ipynb` | The original notebooks for gene and cell embedding generation and for contrastive training |
| `environment/` | Package versions for each environment and SHA-256 checksums of the input files |

## Installation

Python 3.11 or later, CPU only. The model itself needs only numpy, scipy, scikit-learn, torch and anndata.

```bash
git clone https://github.com/Sunnylincc/NV-Rep.git
cd NV-Rep
python -m venv venv
venv/bin/pip install -r environment/requirements_main.txt      # benchmark and model
venv/bin/pip install -r environment/requirements_tf.txt        # transcription factor analysis
```

scGPT needs its own environment (`environment/requirements_scgpt.txt`), and pySCENIC and CellOracle are installed by their shell scripts in `04_tf_analysis/`.

## Quick start

```bash
python examples/run_nvrep.py --h5ad cells.h5ad --label cell_type \
    --vectors genept_ada_subset.npy --genes genept_ada_subset_genes.txt
```

```python
from nvrep import NVRep, load_gene_vectors, knn_predict
gv, gidx = load_gene_vectors("genept_ada_subset.npy", "genept_ada_subset_genes.txt")
model = NVRep(gv, gidx, seed=42)              # K is chosen by 5-fold CV inside the training cells
Z = model.fit_transform(counts, genes, labels, train_idx)
pred, prob, classes = knn_predict(Z, labels, train_idx, test_idx)
```

`counts` is a cells by genes matrix of raw counts. Only the training cells are used to choose K and to train the module. On the RGC data, `nvrep/` reproduces the nested results of the benchmark exactly (same K, same inner scores, same test accuracy), as `tests/check_nvrep_matches_benchmark.py` confirms once the benchmark result tables are in place.

## Method in brief

1. Gene vectors. Each gene's NCBI summary is embedded with a text encoder (OpenAI text-embedding-ada-002 through GenePT, or an open-source encoder such as BGE-large with `01_prep/text_encoder_genevec.ipynb`).
2. Stage 1. For each cell, the top K genes by log-normalized expression are averaged, weighted by expression. A second view leaves out housekeeping-like genes (detected in at least 90% of cells).
3. Stage 2. A projection head (512 then 128 units) is trained on the two views with a supervised contrastive loss on the labelled training cells only, with early stopping on 10% of them.
4. K is chosen from 5, 10, 20, 50, 100 and 200 by cross-validation inside the training cells (leave-one-subtype-out for the held-out subtype task).
5. Evaluation uses KNN (k = 10, cosine) on stratified 80/20 splits over five seeds, and leave-one-subtype-out for vulnerability.

## Data

| Dataset | Source |
|---|---|
| Mouse motor neurons (α and γ; 3,308 cells) | available from the authors |
| RGC types C22, C28, C33, C35, C36, C43 (575 cells after QC) and C28, C33, C36, C43 (351 cells) | derived from Tran et al. (2019), GEO GSE137398; processed files available from the authors |
| RGC optic nerve crush time course and atlas | GEO GSE137398 and GSE133382 (downloaded by `04_tf_analysis/01_download_GEO.py`); type labels from Single Cell Portal SCP509 |
| Human, macaque and marmoset RGCs (853, 969 and 787 cells) | Hahn et al. (2023), Single Cell Portal SCP3480, GEO GSE237204 |
| GenePT ada-002 gene vectors | Zenodo record 10833191 |
| scGPT whole-human and brain checkpoints | official scGPT release |
| scFoundation 01B-resolution checkpoint | official scFoundation release |

Input data are not tracked by git. Place them under `data/` (layout in `02_benchmark/README.md`, section 2) or point `NVREP_UPLOADS` to their folder.

## Code availability

All code used in this study is available at https://github.com/Sunnylincc/NV-Rep. The repository contains the NV-Rep model, the scripts to select K by nested cross-validation and run all baseline comparisons, the gene-ranking and transcription factor analyses, and the code to regenerate every figure and table. Result tables are held back from this release and will be added on publication. An archived version of the release used for the manuscript will be deposited at Zenodo on publication. Precomputed scGPT embeddings are too large for the repository and are available from the corresponding author upon request.

## Citation

If you use NV-Rep, please cite the accompanying manuscript (citation to be added on publication).

## License

MIT, see `LICENSE`.
