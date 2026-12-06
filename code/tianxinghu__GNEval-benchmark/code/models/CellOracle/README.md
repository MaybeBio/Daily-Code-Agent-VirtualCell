# CellOracle

Global TF-to-target gene regulatory networks inferred from each dataset's UMI counts using CellOracle. One global GRN is estimated per dataset.

**Package:** [https://github.com/morris-lab/CellOracle](https://github.com/morris-lab/CellOracle) (`import celloracle as co`). Current runs use CellOracle `0.20.0`.

**Input cells:** raw UMI counts on each dataset's HVG panel.
- Required files: `data/<ds>/sceptre_input/response_matrix.mtx`, `response_ids.txt`, and `cell_ids.txt`.
- Existing QC and HVG selection are retained; no additional filtering is performed.
- Counts are library-size normalized and log1p-transformed before import into CellOracle.
- All cells are assigned to `GRN_group = "all_cells"`, producing one global GRN per dataset.
- For mouse data, gene symbols are matched case-insensitively to the canonical symbols in the CellOracle mouse base GRN; human gene symbols are unchanged.

**Base GRN:** CellOracle's built-in promoter base GRN is used because no ATAC-derived prior is supplied.
- Human: `co.data.load_human_promoter_base_GRN()`.
- Mouse: `co.data.load_mouse_promoter_base_GRN()`.

**KNN imputation:** CellOracle KNN imputation is performed before GRN inference.
- Datasets with **300,000 cells or fewer** use `k = int(0.025 * n_cells)`.
- Datasets with **more than 300,000 cells** use fixed `k = 500` to reduce the size of the balanced-KNN calculation.
- This `300,000`-cell cutoff is an implementation-specific memory safeguard, not an official CellOracle threshold. It reduces KNN memory for large datasets but does not guarantee feasibility for multi-million-cell datasets; those may still require separate handling or downsampling.


**GRN inference:** `oracle.get_links(cluster_name_for_GRN_unit="GRN_group")` estimates a directed TF-to-target network constrained by the promoter base GRN. The implementation uses CellOracle's bagging-ridge model. Because every cell belongs to `all_cells`, one global network is returned per dataset.

**Outputs:** results are written to `outputs/celloracle/<ds>/`.
- `<ds>.celloracle.oracle`: native CellOracle `Oracle` object.
- `<ds>_global_GRN.celloracle.links`: native CellOracle `Links` object.
- `<ds>_global_GRN_raw.csv`: raw global TF-to-target edge table.
- `<ds>_celloracle_metadata.csv` / `.json`: dataset size, base-GRN overlap, KNN settings, model settings, package versions, and runtime.
- `<ds>_celloracle_input_genes.csv`: genes used by CellOracle.
- `<ds>_celloracle_regulators_in_data.csv`: candidate TFs present in the dataset.
- `<ds>_celloracle_targets_in_data.csv`: base-GRN targets present in the dataset.

**Scripts:**
- `celloracle_global.py`: preprocessing, species-specific base-GRN import, KNN imputation, GRN inference, and output saving.
- `run_celloracle.sbatch`: runs CellOracle for one dataset; accepts `DATASET [SPECIES] [KNN_K]`.
- `submit_celloracle.sbatch`: discovers datasets under `data/<ds>/sceptre_input/`, determines species and cell count, and submits one Slurm job per dataset.

All scripts are expected to be in the same directory. Paths are resolved from the script directory rather than the shell's current working directory. Input is read from `data/<ds>/sceptre_input/`, outputs are written to `outputs/celloracle/<ds>/`, and `submit_celloracle.sbatch` writes Slurm logs to `logs/`.

**Run all datasets:**
```bash
bash submit_celloracle.sbatch
```