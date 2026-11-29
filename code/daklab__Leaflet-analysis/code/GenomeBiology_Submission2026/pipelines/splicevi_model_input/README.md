# Model-ready mouse files for SpliceVI and LeafletFA

This folder is the entry point for the preprocessing that both papers start from. It turns one junction file per
cell (Tabula Muris Senis Smart-seq2 and Allen mouse cortex and hippocampus Smart-seq v4) into the two AnnData files
that SpliceVI's `data/build_mudata.py` reads:

- `splice_adata_aligned_filtered_minCells75_minJuncs500_2026-06-17.h5ad`
- `ge_adata_aligned_filtered_minCells75_minJuncs500_2026-06-17.h5ad`

Three files live here:

| File | What it does |
|---|---|
| `run_mouse_model_input.sh` | Entry point. Prints or runs each preprocessing step, in order. |
| `catalog_numbers.py` | Writes the counts of the catalog (cells, junctions, ATSEs, genes at every step) to one table. |
| `catalog_numbers_mouse_smartseq2.tsv` | That table for the build of record. The number ledgers of both papers can read it. |

## How to run

```bash
cd GenomeBiology_Submission2026
conda activate LeafletSC                      # with ATSEmapper installed: pip install -e <ATSEmapper checkout>

bash pipelines/splicevi_model_input/run_mouse_model_input.sh list         # the steps
bash pipelines/splicevi_model_input/run_mouse_model_input.sh all          # the command and outputs of every step
bash pipelines/splicevi_model_input/run_mouse_model_input.sh 3_merge      # one step, printed only
bash pipelines/splicevi_model_input/run_mouse_model_input.sh 3_merge --run
```

Without `--run` nothing is executed. The steps are run one at a time because most of them submit SLURM jobs that
must finish before the next one starts. All settings come from `config/mouse_smartseq2.yaml`.

By default every path points at the build of record, so that the printed commands are the ones that were run. For a
new run, set `PROC_DIR`, `ATSE_FILE`, `GE_H5AD`, `BUILD_DIR` and `ALIGNED_DATE` on the command line (the header of
the script explains each). Do not use `--run` with the default paths.

To reproduce the cell set of the papers, step 1 must use the frozen input list
(`pipelines/01_junctions/frozen_inputs/mouse_smartseq2_junction_files_2026-05-11.txt.gz`, 169,509 files). Listing the
folders again today finds more Allen cells (`pipelines/01_junctions/README.md`).

The catalog table alone takes about a minute and needs no SLURM:

```bash
python pipelines/splicevi_model_input/catalog_numbers.py config/mouse_smartseq2.yaml \
    --out pipelines/splicevi_model_input/catalog_numbers_mouse_smartseq2.tsv
```

## Steps and the files they write

`WD` is the working directory in the config. `PROC` is `WD/ATSE_mapper/junction_processing_20260511`. `BUILD` is
`WD/MODEL_INPUT/20260526`.

| Step | Script | Writes | Job log of the build of record |
|---|---|---|---|
| `1_split` | `pipelines/01_junctions/01_split.sh` | `PROC/junction_files_combined_20260511.txt`, `PROC/chunks/` | |
| `2_process` | `pipelines/01_junctions/02_process.sh` | `PROC/results/chunk_*_results.pkl` | `PROC/logs/junc_*.out` |
| `3_merge` | `pipelines/01_junctions/03_merge.sh` | `PROC/results/final_junctions.pkl` | `PROC/logs/junc_merge_15915229.out` |
| `4_atsemapper` | `pipelines/02_atsemapper/04_run_atsemapper.py` | `WD/ATSE_mapper/ATSE_files/MOUSE_SMARTSEQ2_ATSE_FILE_unanno_also_2026-05-12_03-43-52.txt.gz` | `PROC/logs/atsemap_15915608.out` |
| `5_anndata` | `pipelines/02_atsemapper/05_make_anndata_slurm.sh` | `PROC/anndatas/chunk_N_anndata.h5ad`, `chunk_N_audit.json` | `PROC/logs/` |
| `6_merge_anndata` | `pipelines/02_atsemapper/06_merge_anndatas.py` | `PROC/anndatas/merged_anndata.h5ad` (169,503 cells, 142,896 junctions) | |
| `6b_audit` | `tests/test_count_audit.py` | nothing (prints the result of the check against the raw files) | |
| `7_metadata` | `pipelines/03_gene_expression/00_prepare_metadata.py` | `WD/metadata_combined.csv` (not the metadata file of the build of record, see below) | |
| `8_expression` | `pipelines/03_gene_expression/01_prepare_counts.py` | `WD/processed_data/tms_ab_exons_combo_ge_adata_2026-05-24.h5ad` | |
| `9_align` | `pipelines/04_align/align_splice_ge.py` | `BUILD/splice_adata_aligned_2026-05-27.h5ad`, `BUILD/ge_adata_aligned_2026-05-27.h5ad`, `BUILD/alignment_summary_2026-05-27.txt` (150,906 cells) | `BUILD/align_16554847.out` |
| `9b_audit` | `tests/test_cell_id_alignment.py`, `tests/test_metadata_coverage.py` | nothing (prints the result of both checks) | |
| `9c_filter` | `pipelines/04_align/09b_filter_aligned.py` | the three final files below | `BUILD/filter_aligned_rerun_17388363.out` |
| `10_catalog_numbers` | `pipelines/splicevi_model_input/catalog_numbers.py` | `catalog_numbers_mouse_smartseq2.tsv` | |

Rules applied at each step (thresholds, motifs, the 1% splice-site usage filter, cell QC) are described in
`WORKFLOW.md`, steps 1 to 9c.

## Final files, matched to the SpliceVI paper pipeline

These are the entries under `data:` in `config/paths.yaml` of the SpliceVI paper branch.

| `paths.yaml` entry | Files this pipeline writes there | Size | Contents |
|---|---|---|---|
| `model_ready` (`BUILD`) | `splice_adata_aligned_filtered_minCells75_minJuncs500_2026-06-17.h5ad` | 32 GB | 132,706 cells, 79,768 junctions in 24,475 ATSEs. Layers `cell_by_junction_matrix` (junction reads) and `cell_by_cluster_matrix` (ATSE reads). `var["event_id"]` is the ATSE. |
| `model_ready` | `ge_adata_aligned_filtered_minCells75_minJuncs500_2026-06-17.h5ad` | 14 GB | the same 132,706 cells in the same order, 11,233 genes, with the length-normalized layer |
| `model_ready` | `junctions_filtered_minCells75_minJuncs500_2026-06-17.bed` (md5 `6b823a0f248541ee3cc6dbabd7c50901`) | 11 MB | coordinates, ATSE and gene of every junction in the catalog |
| `atse_catalog` (`WD/ATSE_mapper`) | `ATSE_files/MOUSE_SMARTSEQ2_ATSE_FILE_unanno_also_2026-05-12_03-43-52.txt.gz`, `junction_processing_20260511/` with its logs | | the joint ATSEmapper run over both atlases (142,896 junctions in 39,729 ATSEs, before the filters of step 9c) |
| `genome_annotation` | not written here. GENCODE vM19 (GRCm38), `gtf_file` in the config | | |

The MuData files in the same folder (`TMS_ONLY_...h5mu`, `AB_ONLY_...h5mu`, the training and test splits and the
files derived from them) are written by the SpliceVI pipeline (`data/build_mudata.py` and the other `data/` scripts)
from the two AnnData files above.

The `easysci` and `easysci_allen_cell_type_mapping` entries are not made here. The EasySci metacells, the split of
each metacell's nuclei, the mapping of EasySci junctions onto this catalog and the cell-type labels are in
`SpliceVI-utils`, `manuscript/easysci_processing/`.

## Not covered by these scripts

Stated here so that nobody looks for them:

- **Junction files per cell.** The inputs of step 1 were made with `regtools junctions extract -a 6 -m 50 -M 500000`
  from the alignments of each atlas (TMS: the consortium's BAMs. Allen: STAR 2.7.10b on the FASTQ files). That step
  ran before this repository's pipeline and is described in the Methods of both papers.
- **Metadata table of the build of record.** Step 9 of the build of record read `metadata_csv` of the config,
  `WD/metadata_mouse_metadata_combined.csv`, written on 2025-10-02 by an earlier version of the metadata step. Step 7
  today writes `WD/metadata_combined.csv` (2026-05-22). Running step 7 again therefore does not write the file that
  step 9 used. To reproduce the papers, keep `metadata_csv` of the config as it is.
- **Expression counts.** Step 8 starts from the published count matrices of both atlases (paths in the config).
- **LeafletFA fits used as a baseline in the SpliceVI paper.** They are in the LeafletFA repository
  (`scripts/splicevi_baseline/`).

## Software

- ATSEmapper: https://github.com/daklab/ATSEmapper. The run of record is tagged `atsemapper-run-2026-05-11`.
- Python environment `LeafletSC` (anndata, h5py, pyyaml, scanpy).
- `General_Utils/split_process_merge_slurm_junctions.py` in this repository (steps 1 to 3).
