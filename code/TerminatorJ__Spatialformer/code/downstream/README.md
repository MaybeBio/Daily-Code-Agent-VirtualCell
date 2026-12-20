# Downstream analyses

Code, notebooks and intermediate results behind the figures of the paper.

| Folder | Content |
|---|---|
| `zero-shot_batch_correction/` | Zero-shot batch integration of the lung fibrosis cohort (Fig. 2). |
| `cell_types_nich_annotation/` | Cell-type and niche annotation with SpatialFormer embeddings; linear probes for the scGPT / Geneformer / scFoundation baselines (`checkpoints/`); Visium HD tutorial. |
| `cell_cell_communication/` | Cell–cell co-localisation (zero-shot and fine-tuned), attention analysis, gene-pair perturbation, ligand–receptor comparison with CellChat / CellPhoneDB / CellNEST, Nicheformer baseline. `data/covid_subsampled.h5ad` is the small example AnnData used in the README. |
| `GCO_analysis/` | Gene co-occurrence analysis across slides. |
| `Coordinate_perturbation/` | Robustness to perturbed cell coordinates. |
| `subcellular_localization_prediction/` | Subcellular transcript pattern prediction with the GraphSAGE gene embeddings (simulated patterns with `sim-fish`). |

Two scripts are maintained as command-line tools and documented in the main README:

- `cell_cell_communication/cell_cell_communication_zero_shot_multi_platform.py` — co-localisation on a new slide (zero-shot / probe / LoRA / full fine-tuning);
- `cell_cell_communication/perturbation_analysis.py` — in-silico deletion of gene pairs between two cell types.

The notebooks were executed on the authors' HPC systems and are kept with their original paths and outputs so results can be inspected without re-running them. To re-run one, install the package (`pip install "spatialformer[all]"`), download the checkpoint and data it refers to, and update the paths in the first cells. Large raw inputs (Xenium / MERFISH outputs, the Hugging Face corpus) are not part of the repository; see `data_download/` and the main README.
