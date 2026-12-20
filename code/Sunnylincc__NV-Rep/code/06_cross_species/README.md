# Cross-species benchmark on primate RGCs

Fig. 2a-style benchmark of the NV-Rep module on primate retinal ganglion cells (RGCs).
Within-species 5-fold CV on human, macaque and marmoset (Hahn et al. 2023, SCP3480).

```
GenePT | scGPT | scFoundation | scVI   ×   {alone, + NV-Rep module}   +   NV-Rep (full)
```

---

## Directory layout

```
06_cross_species/
├── README.md
├── NV-Rep_Fig2_primate_benchmark.ipynb    # Part 1, data load and audit, GenePT, scVI, NV-Rep
├── NV-Rep_Fig2_part2_scGPT.ipynb          # Part 2, scGPT zero-shot embeddings and CV
└── NV-Rep_Fig2_part3_scFoundation.ipynb   # Part 3, scFoundation embeddings, CV, merge and summary figure
```

Large files are kept outside the repository. The notebooks read them from a Google Drive folder laid out as follows.

```
MyDrive/NV-Rep_validation/
├── scp_human.h5ad  scp_macaque.h5ad  scp_marmoset.h5ad   # input matrices
├── NVRep_apply.zip                                       # the nvrep/ folder of this repository, zipped
├── NVRep_gene_vectors.zip                                # genept_ada_subset.npy + gene list
├── checkpoints/
│   ├── scGPT_human/        {args.json, best_model.pt, vocab.json}
│   └── scFoundation/       models.ckpt
└── results_fig2/           # all outputs, incl. {species}_scfoundation_embedding.npy
```

---

## Requirements

- Google Colab, GPU runtime (T4 is enough; scFoundation uses ~14.5 / 15 GB on macaque).
- Python 3.10+, PyTorch (Colab default).
- Lab code: `nvrep/core.py` from `NVRep_apply.zip`
  (`NVRep`, `knn_predict`, `train_module`, `lognorm`).

Installs are done inside each notebook:

```bash
# Part 1
pip install scvi-tools

# Part 2 — scGPT (--no-deps: a normal install downgrades scvi-tools / torch)
pip install --no-deps scgpt
pip install scanpy
#   notebook adds shims for torchtext, datasets and scanpy._get_obs_rep

# Part 3 — scFoundation
git clone https://github.com/biomap-research/scFoundation /content/scFoundation
pip install einops local-attention scanpy
cp MyDrive/NV-Rep_validation/checkpoints/scFoundation/models.ckpt \
   /content/scFoundation/model/models/models.ckpt
```

---

## Input data

| Species | File | Cells | Genes | Donors |
|---|---|---|---|---|
| Human | `scp_human.h5ad` | 853 | 17,113 | 9 (after merging pooled samples) |
| Macaque | `scp_macaque.h5ad` | 969 | 17,113 | 4 |
| Marmoset | `scp_marmoset.h5ad` | 787 | 17,113 | 2 |

- Source: Single Cell Portal **SCP3480** (GEO GSE237204).
- `obs['expected_label']` = author cluster label; `obs['donor_id']` = donor.
- SCP ships log-normalised values. Raw counts recovered as
  `expm1(x) / min_nonzero(expm1(x))` per cell; the notebook asserts the result is integer.
- Six subtypes per species, provisional mapping from the mouse Fig. 2a subtypes:

```python
O2M = {8: "C22_M5", 7: "C28_FmidiOFF", 9: "C33_M1",
       15: "C35_Novel", 17: "C36_Novel", 4: "C43_AlphaONS"}
```

> SCP downloads need a temporary login token. Never commit or share the download cell.

---

## Run

Run the notebooks in order. Each one mounts Drive, reads from `MyDrive/NV-Rep_validation/`
and writes to `results_fig2/`. Each species is saved separately, so a crash only loses one species.

```
1. code/NV-Rep_Fig2_primate_benchmark.ipynb     ~20 min   GenePT, scVI, NV-Rep
2. code/NV-Rep_Fig2_part2_scGPT.ipynb           ~15 min   scGPT
3. code/NV-Rep_Fig2_part3_scFoundation.ipynb    ~40 min   scFoundation, merge, figure
```

Times are approximate (Colab T4).

### Key settings

| Setting | Value | Where |
|---|---|---|
| CV split | `StratifiedKFold(n_splits=5, shuffle=True, random_state=0)` | all parts |
| Model seed | `MODEL_SEED = 42` | Part 1 |
| Classifier | cosine kNN, `k = 10` (`knn_predict`, fixed in `core.py`) | all parts |
| NV-Rep K | inner CV over `[5, 10, 20, 50, 100, 200]` | `NVRep.fit_transform` |
| NV-Rep module | `train_module(A, V, y, train_idx, seed, dropout_view=True)` | all parts |
| GenePT-w | expression-weighted mean of GenePT ada vectors (1536-d) | Part 1 |
| scVI | `n_latent=10`, `batch_key="donor_id"`, `max_epochs=400`, early stopping, fit on all cells | Part 1 |
| scGPT | whole-human checkpoint, zero-shot CLS, `max_length=1200`, binning, L2-normalised | Part 2 |
| scFoundation | official `get_embedding.py`, cell embedding, 3072-d | Part 3 |

scFoundation call used in Part 3:

```bash
cd /content/scFoundation/model
python get_embedding.py \
  --task_name {species} --input_type singlecell --output_type cell \
  --pool_type all --tgthighres t4 --pre_normalized F --version ce \
  --data_path /content/sf_in/{species}.h5ad --save_path /content/sf_out
# -> /content/sf_out/{species}_01B-resolution_singlecell_cell_embedding_t4_resolution.npy
```

### Re-make the figure only

The scFoundation embeddings are saved to Drive, so the figure does not need any re-run:

```
Open Part 3 → run the setup cell → run the last cell (summary figure)
-> results_fig2/Figure_primate_Fig2style_summary.{png,pdf}
```

---

## Known issues

- **`pip install scgpt` breaks the env** → use `--no-deps` + shims (Part 2).
- **scFoundation looks frozen** → output is captured by `subprocess`; macaque is the slowest.
  If it runs out of GPU memory, set `PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True`.
- **"Too many sessions" in Colab** → Runtime → Manage sessions → terminate the old one.

## Limitations

- Not an exact replication of Fig. 2a (different data, provisional subtype mapping).
- Cell-level split only: no donor-held-out, no cross-species transfer.
- Single CV seed (manuscript uses 5 seeds).
- scVI is fit on all cells, test cells included.
- Donor confound possible, e.g. macaque C36: 60 / 63 cells from donor S1.

## Citation

Hahn, J. et al. Evolution of neuronal cell classes and types in the vertebrate retina.
*Nature* 624, 415–424 (2023). doi:10.1038/s41586-023-06638-9

Contact: Zane (Tian Lab)
