# In silico perturbation

This folder holds the code for the in silico perturbation of selected genes in NV-Rep. A gene is knocked out or overexpressed in the expression matrix of retinal ganglion cells (RGCs, 575 cells, six subtypes), the change is propagated to co-varying genes, the perturbed cells are embedded with the trained NV-Rep module, and their displacement is read out along the axis that runs from the susceptible to the resilient subtypes.

## Gene names

Every gene name used by the scripts is read from `candidate_genes.json` in this folder, through `candidates.py`, which lists the entries. The file with the genes of the study is held back from this release and will be added on publication. To run the scripts on other genes, copy `candidate_genes.example.json` to `candidate_genes.json` and edit it.

## Shared base

| File | Role |
|---|---|
| `perturb.py` | Loads the atlas, defines the subtype groups, the top-K GenePT embedding, the contrastive training function, the one-step propagation rule and the axis readout. Every analysis script re-executes the part of this file above its `# models` marker |
| `genept_lib.py` | GenePT gene vector lookup and data loading (same file as in `02_benchmark/`) |

## Analysis scripts, in run order

| Script | Analysis | Cells perturbed |
|---|---|---|
| `screen.py` | Genome-wide knockout screen, positive controls and overexpression | C28 and C36 (192 cells) |
| `atlas.py` | Screens in both directions and in both cell groups, per-subtype knockout, and the regulon-level screen | C28, C35 and C36 (282 cells), C22, C33 and C43 (293 cells), and each subtype on its own |
| `atlas_summary.py` | Expression-adjusted scores, direction classes and subtype concordance of the atlas | |
| `extra.py` | Dose series, robustness, attribution and the linear-model readout | C28 and C36 (192 cells) |
| `perturb_sets.py` | Joint knockdown of gene sets against size-matched random sets | C28 and C36 (192 cells) |
| `cand_ko_oe.py` | Knockout and overexpression of the six candidate genes against 100 expression-matched genes, five trained modules | C28 and C36 (192 cells) |
| `run_cand_ko_oe_seeds.py` | The same analysis with fifty trained modules | C28 and C36 (192 cells) |
| `check_connectivity.py` | Number of co-varying genes per candidate and its relation to the predicted shift | |
| `cell_axis.py` | Position of every RGC on the susceptible-to-resilient axis | all 575 cells |
| `axis_unsup.py`, `decompose.py` | What the axis and the perturbation readout rest on | |
| `oracle_ko.py`, `oracle_summary.py` | Knockout of the candidate transcription factors through a fitted gene regulatory network | |
| `tran_survival.py`, `tran_genes.py`, `tran_axis.py` | Relation to RGC type survival after optic nerve crush in the atlas of Tran et al. (2019) | |

## Figure scripts

`fig_main.py` draws the five-panel main perturbation figure from `atlas_genes.csv`, `linear_screen.csv`, `atlas_regulon.csv`, `cell_axis.csv`, `cand_ko_oe.csv` and `cand_ko_oe_null.csv`, and writes the values it draws to `fig_main_values.csv`. With the argument `panels` it also writes every panel on its own. `fig_perturb5.py`, `fig_atlas.py`, `fig_tran.py`, `fig_axis.py` and `fig_method.py` draw the Extended Data figures, and `make_fig_ko50.py` draws the fifty-module summary.

## Settings

K = 200 genes per cell, propagation to genes with |r| >= 0.2 on subtype-centred log expression, seeds 42, 123, 456, 789 and 1024, embedding dimension 128. Knockdown fractions apply on the linear scale and are re-logged.

## Running

Install the main environment (`environment/requirements_main.txt`) and run the scripts from this folder, for example `python screen.py controls` followed by `python cell_axis.py`. Each script writes its tables next to itself, and later scripts and all figure scripts read those tables from this folder. Result tables are held back from this release and will be added on publication.

Input files are read from `data/` at the repository root, with the layout below, or from the folder named by the environment variable `NVREP_UPLOADS`.

```
data/NV-Rep-baseline/RGC_432836332235_lowinput_processed.h5ad
data/NV-Rep-baseline/GenePT/genept_ada_subset.npy
data/NV-Rep-baseline/GenePT/genept_ada_subset_genes.txt
```

Scripts that use the transcription factor resources (`atlas.py`, `atlas_summary.py`, `axis_unsup.py`, `oracle_ko.py` and the three `tran_*.py` scripts) read them from `04_tf_analysis/`, or from the folder named by `NVREP_TF`. Figures use Arial when `arial.ttf` and `arialbd.ttf` are placed in `_fonts/` or in the folder named by `NVREP_FONTS`.

`NTHREADS` sets the number of CPU threads for PyTorch (default 1).
