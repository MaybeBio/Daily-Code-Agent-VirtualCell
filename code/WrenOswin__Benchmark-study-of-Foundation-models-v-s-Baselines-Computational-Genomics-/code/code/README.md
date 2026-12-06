## Run on Kaggle (RECOMMENDED!)

1. On kaggle.com: **Create → New Notebook**, then **File → Import Notebook** and choose `Tasks/tasks.ipynb`.
2. In **Settings**, turn **Internet on** (Kaggle needs a phone-verified account for this). A CPU session is enough.
3. **Run All.** (Don't do "Save version")

The first cell does the setup itself: it installs the packages the Kaggle image lacks and fetches the code
([kaggle.com/datasets/wreno1/cgbench-code](https://www.kaggle.com/datasets/wreno1/cgbench-code), this folder) and the
precomputed embeddings ([kaggle.com/datasets/wreno1/cgbench-embeddings](https://www.kaggle.com/datasets/wreno1/cgbench-embeddings)).
It then runs all tasks and ends with the main figure (a few minutes). Figures and tables are written to
`/kaggle/working/code/Tasks/figures/` and `.../results/` (notebook **Output** tab).

If the first cell says it could not attach a dataset (Kaggle only allows that while you work in the notebook editor,
not in a "Save & Run All" batch run): in the right panel, **Add Input**, search for `cgbench-code` and
`cgbench-embeddings` (both by wreno1), add them, and run again.

## Run locally

Needs Python ≥ 3.9 (Windows or Linux). Run these commands **inside this `code/` folder**:

```bash
pip install uv
python setup_env.py tasks                 # environment ~/.cgbench/envs/tasks + Jupyter kernel "cgbench: tasks"
```

Download the embeddings (46.6 GB, about 3 h; public, no account needed; finished files are skipped on a re-run),
using the environment's Python:

```bash
~/.cgbench/envs/tasks/bin/python download.py embeddings                     # Linux
& "$HOME\.cgbench\envs\tasks\Scripts\python.exe" download.py embeddings     # Windows (PowerShell)
```

Then open **`Tasks/tasks.ipynb`** in Jupyter or VS Code, choose the `cgbench: tasks` kernel and **Run All**.

## Outputs

* Figures: `Tasks/figures/` (main figure: `7_fm_vs_best_baseline.png`); result tables: `Tasks/results/`
* Our results are already included, and the notebook skips results that exist, so a run only redraws the figures
  (about a minute). To recompute everything from the embeddings (about 3.6 h on a CPU), delete the files in
  `Tasks/results/` first. `QUICK_TEST = True` in the notebook's setup cell is a 25-minute check on 2,000 cells per
  dataset.
* Each notebook section explains its task.

## Data sources

The raw datasets are only needed to recompute the embeddings (`download.py data` downloads them):

* hao-pbmc: Hao et al., *Cell* 2021, GEO [GSE164378](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164378) ([copy used](https://www.kaggle.com/datasets/wreno1/hao-pbmc))
* heart-atlas: Litviňuková et al., *Nature* 2020, [heartcellatlas.org](https://www.heartcellatlas.org) ([copy used](https://www.kaggle.com/datasets/wreno1/heart-atlas))
* immune-all-human: Luecken et al., *Nat Methods* 2022, figshare [10.6084/m9.figshare.12420968](https://doi.org/10.6084/m9.figshare.12420968) ([copy used](https://www.kaggle.com/datasets/wreno1/immune-all-human))

To recompute the embeddings (NVIDIA GPU, about a day): `python setup_env.py all`, then run each
`models/<model>/<model>.ipynb` on its kernel `cgbench: <model>`. Tahoe-X1 needs Linux or WSL2.

## Folder structure

```
code/
  README.md             this file
  .env                  settings (datasets, where the embeddings and raw data go)
  setup_env.py          creates the Python environments and Jupyter kernels
  download.py           downloads the embeddings or the raw data
  run_queue.py          runs notebooks from the command line
  common/cgbench/       shared code used by all notebooks
  models/<model>/       one notebook per model (makes the embeddings) + its pinned requirements
  Tasks/
    tasks.ipynb         all evaluation tasks  <- start here
    requirements.txt    pinned packages for the tasks
    results/            result tables
    figures/            figures
  data/subsets/, data/splits/   fixed cell subsets and train/test splits
  Embeddings/           downloaded embeddings (created by download.py)
```
