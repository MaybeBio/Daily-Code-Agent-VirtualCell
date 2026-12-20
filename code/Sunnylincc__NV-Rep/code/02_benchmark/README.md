# Leak-free benchmark of NV-Rep

This folder holds the code behind the benchmark of NV-Rep against scVI, scGPT, scFoundation and GenePT on mouse motor neurons (MN, 3,308 cells) and retinal ganglion cells (RGC, 575 cells), including the nested choice of K, the module experiments, the compute measurements and the figure and slide builders. Result tables are held back from this release and will be added on publication.

## Folder layout

| Folder | Contents |
|---|---|
| `02_benchmark/` | All analysis, figure and slide scripts. This is also the working folder: scripts read and write here. The ten zero-shot scGPT embeddings (`scgpt_{MN,RGC}_seed{42,123,456,789,1024}.npy`, about 50 MB) are not in the repository; regenerate them (section 3a) or obtain them from the authors, and place them in this folder. |
| `02_benchmark/pptx/` | Slide builders (pptxgenjs). Output goes to `pptx/out/`. |
| `01_prep/` | One-off input preparation that runs outside this environment: GenePT conversion, other text encoders (`text_encoder_genevec.ipynb`), and scFoundation embedding (Colab, GPU). |
| `environment/` | Python and Node versions, full `pip freeze` for both environments, SHA-256 checksums of every input file and of the scGPT embeddings. |

## 1. Environment

Two Python 3.13 environments were used, both CPU only.

* **Main** (`environment/requirements_main.txt`): scvi-tools 1.5.1, torch 2.14.1, scanpy 1.12.4, anndata 0.13.4, scikit-learn 1.9.1, numpy 2.5.3, pandas 3.0.6, celltypist 1.7.1, matplotlib 3.11.2.
* **scGPT** (`environment/requirements_scgpt.txt`): scgpt 0.2.4 with numpy 2.2.6. It is kept separate because scgpt pins older dependencies.
* **Slides**: Node 22 with pptxgenjs 4.0.1 (`npm install -g pptxgenjs`).

```bash
python -m venv venv && venv/bin/pip install -r environment/requirements_main.txt
python -m venv venv_gpt && venv_gpt/bin/pip install -r environment/requirements_scgpt.txt
```

## 2. Inputs and paths

Every script reads two environment variables (set at the top of each file).

* `NVREP_UPLOADS`, the folder that contains `NV-Rep-baseline/` and `scGPT_human/`. Default `../data` (the `data/` folder at the top of the repository, not tracked by git).
* `NVREP_WORK`, the working folder. Default is the folder of the script, so run everything from inside `02_benchmark/`.

Expected input files (checksums in `environment/input_checksums_sha256.txt`):

```
$NVREP_UPLOADS/NV-Rep-baseline/RGC_432836332235_lowinput_processed.h5ad   RGC, 575 cells after QC, labels and raw slot
$NVREP_UPLOADS/NV-Rep-baseline/RGC_432836332235.h5ad                      RGC, 608 cells (used only to align the original NV-Rep embeddings)
$NVREP_UPLOADS/NV-Rep-baseline/mn_counts_with_suffix.h5ad copy            MN raw counts, 3,308 cells
$NVREP_UPLOADS/NV-Rep-baseline/RGC_43283633_textada-002.npy               original NV-Rep RGC input (two views)
$NVREP_UPLOADS/NV-Rep-baseline/RGC_43283633_Mousenk.npy
$NVREP_UPLOADS/NV-Rep-baseline/MN_embedding/original/MN_mouse_1216.npy    original NV-Rep MN input (two views)
$NVREP_UPLOADS/NV-Rep-baseline/MN_embedding/MN/MN_mouseNk_1216.npy
$NVREP_UPLOADS/NV-Rep-baseline/GenePT/genept_ada_subset.npy               GenePT ada-002 gene vectors, 15,100 genes (from prep/)
$NVREP_UPLOADS/NV-Rep-baseline/GenePT/genept_ada_subset_genes.txt
$NVREP_UPLOADS/NV-Rep-baseline/_fonts/arial.ttf, arialbd.ttf             Arial for all figures
$NVREP_UPLOADS/scGPT_human/scGPT_brain/{args.json,best_model.pt,vocab.json}   scGPT brain checkpoint (official scGPT release)
02_benchmark/scfoundation_MN.npy, scfoundation_RGC.npy                     made by 01_prep/scFoundation_embed.ipynb
```

## 3. Run order

All commands are run from `02_benchmark/`. Times are for one CPU machine.

### 3a. Input preparation (once)

| Step | Command | Output |
|---|---|---|
| GenePT vectors | Download `GenePT_gene_embedding_ada_text.pickle` (Zenodo record 10833191), then `python ../01_prep/convert_genept.py` and `python ../01_prep/subset_genept.py` | `genept_ada_subset.npy`, `genept_ada_subset_genes.txt` |
| MN sparse counts | `python make_mn_sparse.py` | `mn_sparse.h5ad` |
| scGPT embeddings (already provided, see Folder layout) | RGC, `PYTHON_SCGPT=../venv_gpt/bin/python sh run_scgpt_all.sh` (uses `scgpt_embed.py`). MN, `sh run_mn_loop.sh` (uses `scgpt_embed_chunk.py`, 400 cells per chunk, RNG seeded per chunk) | `scgpt_*_seed*.npy` |
| scFoundation embeddings | Run `../01_prep/scFoundation_embed.ipynb` in Colab with a GPU (checkpoint 01B-resolution, `--version ce --pool_type all --tgthighres a5`), then copy the two files into `02_benchmark/` | `scfoundation_{MN,RGC}.npy`, 3,072 dimensions |

### 3b. Main benchmark (the results on the current slides)

| Step | Command | Output |
|---|---|---|
| Five models alone and + NV-Rep module, all metrics | `PYTHON=../venv/bin/python sh run_fmplus2.sh` (15 runs: RGC seeds, RGC held-out subtype seeds, MN seeds; RGC about 2 min per run, MN about 13 min per run) | `fmplus2/{MN,RGC}_{seed}.csv`, `fmplus2/RGC_LOSO_{seed}.csv` |
| Random-embedding baseline for the held-out-subtype task | `python random_baseline_loso.py` | `random_baseline_LOSO.csv` |
| Merge | `python fig_fmplus_metrics.py` | `res_fm_plus_nvrep_allmetrics.csv`, `table_fm_plus_nvrep_allmetrics.csv` |

`fm_plus_nvrep.py` includes scFoundation automatically when `scfoundation_{ds}.npy` is present. `run_sf.sh` (sets `ONLY=scFoundation`) runs scFoundation alone into `fmplus2_scFoundation/` and gives identical numbers; the merge step removes duplicates.

### 3c. Figures and slides

| Figure | Command | Output in `slidefigs/` |
|---|---|---|
| Slide figure, five models, three metrics, panels a to d | `python fig_abc.py 1 four` | `abc_1_methods_alone_four.png/.pdf` |
| Five models, three metrics, panels a to c | `python fig_abc.py 1` | `abc_1_methods_alone.png` |
| Five models, six metrics | `python fig_abc.py 1 six` | `abc_1_methods_alone_six.png` |
| Each model + NV-Rep module | `python fig_abc.py 2` | `abc_2_with_nvrep.png` |
| Before and after per model | `python fig_abc.py 4` | `abc_4_each_model_plus_nvrep.png` |
| Paired-difference plot with 95% CI | `python fig_abc.py 5` | `abc_5_paired_delta.png`, `paired_delta_abc.csv` |
| Change heatmap, seven metrics | `python fig_heat.py` | `abc_6_delta_heatmap.png`, `paired_delta_abc_allmetrics.csv` |
| scIB-style tables | `python fig_scib.py` | `fig1_five_models.png`, `fig2_models_plus_nvrep.png`, `fig3_before_after.png`, `scib_table_abc.csv` |
| Slides | `cd pptx && node build_deck4.js && node build_fig1.js` | `out/NV-Rep_benchmark_slides.pptx`, `out/NV-Rep_five_methods.pptx` |

### 3e. Supplementary benchmark (five methods only)

| Step | Command | Output |
|---|---|---|
| Per-cell predictions for scVI, scGPT, scFoundation, GenePT and NV-Rep (same settings and splits as 3b; supervised references only if `SUPP_REFS=1`) | `PYTHON=../venv/bin/python NJOBS=2 sh run_supp.sh` (15 runs) | `supp/{ds}_{arg}_metrics.csv`, `supp/{ds}_{arg}_pred.csv` |
| Compute cost and parameter counts (run on an idle machine) | `python timing.py` | `res_timing.csv`, `res_model_params.csv` |
| Figure S1 and Table S1, all seven metrics | `python fig_supp.py full` | `supp_full_metrics.png`, `Table_S1_full_metrics.xlsx` |
| Figure S2, per-class F1 | `python fig_supp.py perclass` | `supp_per_class_f1.png`, `supp_per_class_f1.csv` |
| Figure S3, vulnerability per held-out subtype | `python fig_supp.py loso` | `supp_loso_per_subtype.png`, `supp_loso_per_subtype.csv` |
| Table S4, compute cost and model size | `python make_table_s2.py` | `Table_S2_compute.xlsx`, `table_s2.json` (the slide table); `python fig_supp.py compute` draws the same numbers as a bar chart |
| Supplementary slides | `cd pptx && node build_supp.js` | `out/NV-Rep_supplementary.pptx` |

scFoundation run times (7 min 52 s for RGC, 55 min 2 s for MN, Colab T4 GPU) are taken from the output of `01_prep/scFoundation_embed.ipynb`. scGPT run times are read from its CPU embedding logs (`log_gpt_RGC_*.txt`, `chunks/log_42_*.txt`), copied into `02_benchmark/logs/`.

### 3f. Figure in the layout of Jiang et al. 2026 (ATACompass) and encoder comparison

| Step | Command | Output |
|---|---|---|
| Gene-number ablation, subtype tasks | `python ablate_k.py MN`, `python ablate_k.py RGC` | `ablate_k_{MN,RGC}.csv` |
| Gene-number ablation, held-out subtype | `python ablate_k_loso.py` | `ablate_k_RGC_LOSO.csv` |
| UMAP of test cells per method | `python umap_methods.py RGC`, `python umap_methods.py MN` | `umap_{RGC,MN}.csv` |
| Figure | `python fig_atac.py` | `slidefigs/fig2_atac_style.png` |
| Extended Data Table 1, five text encoders (needs the gene vectors from `01_prep/text_encoder_genevec.ipynb` in `$NVREP_UPLOADS/NV-Rep-baseline/GenePT/genevec/`) | `python embed_compare.py MN`, `RGC`, `LOSO` (each split uses the K chosen by nested validation in the main results, so only the encoder changes; with ada-002 it reproduces `nested_metrics_*.csv` exactly) | `embcmp_{MN,RGC,LOSO}.csv` |

### 3g. Number of genes per cell (K) chosen by nested validation (current NV-Rep numbers)

NV-Rep's stage 1 uses the top K expressed genes of each cell. K is no longer fixed at 20; it is chosen inside each training set, so the test cells never influence it. Candidates are K = 5, 10, 20, 50, 100 and 200; the K with the highest mean inner accuracy is used (ties go to the smaller K).

* Subtype tasks (MN α vs. γ, MN 4 classes, RGC 6 subtypes): for each outer 80/20 split, stratified 5-fold cross-validation on the training cells scores every K; NV-Rep is then trained on all training cells with the chosen K and evaluated on the test cells.
* Held-out subtype (vulnerability): for each held-out subtype, K is chosen by leave-one-subtype-out within the five training subtypes (pooled inner accuracy).

| Step | Command | Output |
|---|---|---|
| Nested selection and evaluation (single-threaded; about 10 min for RGC, 3 h for MN and 2.5 h for the held-out subtype on two CPU cores; each outer split is checkpointed in `nested_ckpt/`, so an interrupted run resumes) | `PYTHON=../venv/bin/python sh run_nested.sh RGC`, then `MN`, then `LOSO` | `nested_metrics_{RGC,MN,LOSO}.csv`, `nested_inner_*.csv` (inner scores for every K), `nested_pred_*.csv` |
| Replace the K = 20 NV-Rep rows everywhere downstream (backups kept as `res_fm_plus_nvrep_allmetrics_K20.csv`, `res_loso_splits_K20.csv`, `supp_K20/`) | `python merge_nested.py` | `res_fm_plus_nvrep_allmetrics.csv`, `res_loso_splits.csv`, `supp/*`, `nested_K_summary.csv` |
| NV-Rep UMAP at the chosen K (seed 42) | `ONLY_NVREP=1 python umap_methods.py RGC` and `MN` | `umap_{RGC,MN}.csv` |
| Each base model alone, + NV-Rep module, and NV-Rep as a reference bar | `python fig_abc.py 4ref four` | `abc_4ref_models_with_nvrep_four.png` |
| NV-Rep timing at the K chosen by nested validation, with and without the choice of K (run on an idle machine) | `python timing_nested.py`, then `python make_table_s2.py` and `python fig_supp.py compute` | `res_timing_nested.csv`, `Table_S2_compute.xlsx`, `supp_compute.png` |
| Fig. 3 in the layout of Fig. 2 (module added to each representation, change heatmap, UMAP before and after) | `python umap_plus.py RGC`, `python umap_plus.py MN`, then `python fig3_plus.py` | `umap_plus_{RGC,MN}.csv`, `fig3_plus_atac_style.png`, `fig3b_change_pp.csv` |
| Fig. 3c (NV-Rep stage 1 alone vs. full) and Extended Data Fig. 4 (inner scores for every K) | `python fig_fig3c_ed4.py` | `fig3c_nvrep_stage1_vs_full.png`, `ed_fig4_nested_k.png`, `fig3c_nvrep_stage1_vs_full.csv` |

Afterwards rerun the figure steps in 3c, 3e and 3f and the three slide builds. The four base models + NV-Rep module do not use K and are unchanged.

`genept_lib.py` holds the shared helpers (count loading, NV-Rep stage 1 top-K embedding (default K = 20; the current results choose K by nested validation, section 3g), GenePT weighted mean). Several scripts (`ablate_k.py`, `ablate_k_loso.py`, `embed_compare.py`, `nested_k.py`, `scvi_trainonly.py`, `supp_benchmark.py`, `timing.py`, `timing_nested.py`, `umap_methods.py` and `umap_plus.py`) reuse code from `fm_plus_nvrep.py` with `exec`, so keep all scripts in the same folder.

## 4. Protocol in brief

* Splits: stratified 80/20 train/test split per seed, seeds 42, 123, 456, 789 and 1024.
* Classifier: KNN, k = 10, cosine distance, on every embedding. AUROC and AUPRC come from KNN vote fractions (macro one-vs-rest for more than two classes).
* NV-Rep module: inputs standardised with means and variances from training cells, then a projection head (linear 512, batch norm, ReLU, linear 128), supervised contrastive loss (temperature 0.07) on cell-type labels of training cells only, 10% of training cells held out for early stopping. Second view: the representation recomputed without housekeeping genes (detected in at least 90% of cells); for scGPT and scFoundation, feature dropout (p = 0.1).
* Held-out-subtype task: each of the six RGC subtypes is held out in turn (susceptible 28, 35, 36; resilient 22, 33, 43), predictions pooled over the six folds, repeated over five seeds. Chance level is measured with 100 random 50-dimensional embeddings (accuracy about 0.21, AUROC about 0.13), not assumed to be 0.5.
* NV-Rep stage 1: top K expressed genes per cell, K chosen by nested cross-validation inside the training cells (section 3g).
* scVI is retrained for every seed (128 latent dimensions, ZINB likelihood, 2,000 most variable genes).

## 5. Verification

The code was copied to a fresh folder and the following were rerun with the paths changed; all matched the saved results exactly (maximum absolute difference 0).

* `make_mn_sparse.py`, identical matrix, cells and genes.
* `random_baseline_loso.py`, all 100 rows identical.
* `fm_plus_nvrep.py RGC 123` (includes retraining scVI twice) and `ONLY=scFoundation fm_plus_nvrep.py RGC 42`, every metric identical.
* `fig_fmplus_metrics.py`, merged table identical.
* All figure scripts in 3c and both slide builders ran without error.
* `supp_benchmark.py RGC 456` reproduced the saved supplementary metrics exactly; the main-method numbers in `supp/` also match `fmplus2/` exactly. All four supplementary figures and `build_supp.js` ran from the copied folder.

Rerunning the held-out-subtype runs earlier on October 6 also reproduced the saved values exactly. Runs on CPU are deterministic because every random step is seeded. scFoundation embeddings were made on a GPU, and the scGPT embeddings are packaged, so the benchmark does not depend on rerunning either model.
