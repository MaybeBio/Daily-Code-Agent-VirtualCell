# Interpretable Gene Programs or Foundation Models?

**Comparing Sparse Dictionary Learning and scGPT for Single-Cell Classification**

**Course:** EN.553.740 Machine Learning 1

**Instructor:** Dr. Sichen Yang

**Group members:** [Jonathan Ma](https://jonathanma03.github.io/), [Sijia Zhu](https://chesleaz.github.io/sijiazhu.github.io/), [Jiatong Gao](https://www.linkedin.com/in/jiatonggao/), Yunwei Chai

## Abstract

This project will compare pretrained scGPT representations with sparse dictionary learning for cell-type classification using public single-cell RNA-sequencing data. Dictionary learning represents each cell as a sparse combination of learned gene programs, providing an interpretable alternative to foundation-model embeddings. Both representations will be evaluated with the same regularized multinomial logistic regression classifier, alongside a baseline using processed gene-expression features directly.

We will compare Macro-F1, balanced accuracy, and predictive log loss, and examine the highest-weight genes and cell-type activation patterns of the learned dictionary atoms. The goal is to understand whether pretrained scGPT provides predictive information beyond a sparse representation learned from the target data, and to characterize the tradeoff between predictive performance and interpretability.

See the [project abstract](https://github.com/JonathanMa03/gene-complexity/blob/HEAD/docs/references/group1_abstract.pdf) and [project proposal](https://github.com/JonathanMa03/gene-complexity/blob/HEAD/docs/references/group1_proposal.pdf) for more detail.

## Reproduce with the notebook

Extract the submission ZIP and open a terminal in the folder containing `workflow.ipynb`. A Git clone works the same way. The ZIP contains the code and notebook. Download both resources below separately.

### 1. Download the data and frozen scGPT resources

**Google Drive download: [Link](https://drive.google.com/drive/folders/1Wks3KnIjiaiPzKcNCEdM5vZ8o10RO_yV?usp=sharing)**

Download both resources from that folder:

- **`baron_raw.h5ad`** — put it in `data/processed/`.
- **`external.zip`** — extract it at the repository root to create `external/`.

Use the supplied raw-count file, which matches the embedding provenance. A separately downloaded or re-exported Baron file may fail the intentional hash checks. The underlying public dataset is [Baron human pancreas, GSE84133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133).

After extraction, the layout should be:

```text
gene-complexity/
├── workflow.ipynb
├── gene_complexity/
├── pyproject.toml
├── requirements.txt
├── data/processed/baron_raw.h5ad
└── external/
    ├── bundle_manifest.json
    ├── baron_splits_final/
    │   ├── baron_split_manifest.csv
    │   ├── baron_exclusions.csv
    │   ├── split_settings.json
    │   └── ...                     # Cell-count tables
    ├── scgpt/pretraining_handoff/
    │   ├── assets/                 # Fixed gene panel and vocabulary
    │   ├── outputs/baron/
    │   │   ├── baron_scgpt_full.npz
    │   │   ├── baron_scgpt_full.metadata.json
    │   │   ├── checkpoint_selection.json
    │   │   └── preparation_report.json
    │   └── ...                     # Handoff code and provenance
    └── report_artifacts/           # Saved sources for optional paper snapshots
```

Avoid an extra `external/external/` nesting level. Keep the downloaded files unchanged. No precomputed dictionary features, trained classifiers, or previous `results/` directory are needed. The full downstream run uses supplied scGPT embeddings and requires neither R, GPU access, nor checkpoint weights.

### 2. Set up Python

Create a virtual environment from the repository root:

```bash
python3 -m venv .venv
```

Activate it:

```bash
# macOS / Linux
source .venv/bin/activate

# Windows PowerShell
.venv\Scripts\Activate.ps1
```

On Windows, use `python` instead of `python3` if needed. Then install the package and its dependencies from `requirements.txt`, and register the notebook kernel:

```bash
python -m pip install -e .
python -m ipykernel install --user --name gene-complexity --display-name "Python (gene-complexity)"
```

### 3. Check inputs and run

```bash
python -m gene_complexity run-end-to-end --check-only
python -m notebook workflow.ipynb
```

Select **Python (gene-complexity)** and choose **Restart Kernel and Run All Cells**. In VS Code, open the notebook, select the same kernel or the project's `.venv`, and run all cells.

Leave `PROFILE="reproduce"` unchanged. Run All performs the full downstream comparison, including the six-dictionary search, coarse-to-fine logistic regularization search, frozen test evaluation, four held-out donors, scaling comparison and three dictionary initializations. It starts from the supplied frozen embeddings and skips scGPT pretraining and extraction.

Allow about three minutes for a fresh CPU run on the development machine, excluding downloads and installation. Runtime varies by hardware. The verified environment used Python 3.14.6, NumPy 2.5.3, SciPy 1.18.1, pandas 3.0.6 and scikit-learn 1.9.1. Other versions may change numerical results.

### 4. Find the results

Under `results/workflow/ta_reproduce_v3/`, use these files to check the paper.

| Output | Contents |
| --- | --- |
| `model_selection/recommended_models.csv` | Validation-selected models and regularization |
| `model_selection/dictionary_ranking.csv` | Six candidate dictionaries and sparsity metrics |
| `selected/test_summary/summary.csv` | Final test metrics for all three methods |
| `selected/test/<method>/per_class.csv` | Test F1 by cell type |
| `dictionary_review/` | Gene weights and cell-type activity figures |
| `donor_summary/summary.csv` | Donor means and standard deviations by scaling method |
| `donor_study/` and `donor_summary/` | Fold predictions, initialization stability, optimization diagnostics and plots |
| `notebook_run.json` | Stage status, inputs, software versions and file hashes |

The early `summary/` table uses a fixed C for validation. Use the selected test summary for the reported comparison. The optional paper snapshot cell reads archived files from Drive and stays disabled during reproduction.

For a quick validation check, set `PROFILE="smoke"` before Run All. Use `"standard"` for custom validation runs. Both skip selection, testing and donor analysis. Completed runs verify and reuse saved files. Choose a fresh `RUN_NAME` after a partial run or to refit from scratch.

Component documentation is in [docs/logging/](https://github.com/JonathanMa03/gene-complexity/blob/HEAD/docs/logging).
