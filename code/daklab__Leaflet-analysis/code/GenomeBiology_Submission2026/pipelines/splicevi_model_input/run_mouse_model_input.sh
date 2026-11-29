#!/bin/bash
# run_mouse_model_input.sh
#
# Entry point for the preprocessing that produces the model-ready mouse files used by SpliceVI and LeafletFA:
# per-cell junction files -> pooled junction table -> ATSEs (ATSEmapper) -> cell x junction matrix ->
# matched to gene expression -> cell QC -> junction and cell filters.
#
# Usage:
#   bash run_mouse_model_input.sh list                 # show the steps
#   bash run_mouse_model_input.sh <step>               # print the command of one step (nothing runs)
#   bash run_mouse_model_input.sh <step> --run         # run or submit that step
#   bash run_mouse_model_input.sh all                  # print the commands of all steps
#
# The steps are run one at a time, in order, because most of them submit SLURM jobs that must finish before the
# next step starts. Each step prints the files it writes.
#
# By default every path points at the build of record (the files the papers used). A new run of step 1 creates a
# new folder named after the date, so for a new run set the variables below on the command line, for example
#   PROC_DIR=/path/junction_processing_YYYYMMDD BUILD_DIR=/path/MODEL_INPUT/YYYYMMDD bash run_mouse_model_input.sh 2_process --run
# Do not use --run with the default paths unless you mean to overwrite the build of record.

set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)                       # GenomeBiology_Submission2026/
CONFIG=${CONFIG:-$REPO/config/mouse_smartseq2.yaml}
PYTHON=${PYTHON:-/gpfs/commons/home/kisaev/miniconda3/envs/LeafletSC/bin/python}

WD=$($PYTHON -c "import yaml; print(yaml.safe_load(open('$CONFIG'))['wd'])")

# Build of record. Override for a new run.
PROC_DIR=${PROC_DIR:-$WD/ATSE_mapper/junction_processing_20260511}
ATSE_FILE=${ATSE_FILE:-$WD/ATSE_mapper/ATSE_files/MOUSE_SMARTSEQ2_ATSE_FILE_unanno_also_2026-05-12_03-43-52.txt.gz}
GE_H5AD=${GE_H5AD:-$WD/processed_data/tms_ab_exons_combo_ge_adata_2026-05-24.h5ad}
BUILD_DIR=${BUILD_DIR:-$WD/MODEL_INPUT/20260526}
ALIGNED_DATE=${ALIGNED_DATE:-2026-05-27}              # date in the names of the files written by step 9_align
N_CHUNKS=${N_CHUNKS:-100}
MIN_CELLS_PER_JUNCTION=${MIN_CELLS_PER_JUNCTION:-75}
MIN_JUNCTIONS_PER_CELL=${MIN_JUNCTIONS_PER_CELL:-500}

ANNDATA_DIR=$PROC_DIR/anndatas
STEPS="1_split 2_process 3_merge 4_atsemapper 5_anndata 6_merge_anndata 6b_audit 7_metadata 8_expression 9_align 9b_audit 9c_filter 10_catalog_numbers"

STEP=${1:-list}
MODE=${2:-print}

# command <text>: the shell command of the step. writes <text>: the files it produces.
describe() {
    case "$1" in
    1_split)
        NOTE="List one junction file per cell and split the list into $N_CHUNKS chunks. Creates \$WD/ATSE_mapper/junction_processing_<today>/. To reproduce the papers, replace the new list by pipelines/01_junctions/frozen_inputs/mouse_smartseq2_junction_files_2026-05-11.txt.gz (see pipelines/01_junctions/README.md)."
        CMD="bash $REPO/pipelines/01_junctions/01_split.sh $CONFIG"
        OUT="$WD/ATSE_mapper/junction_processing_<today>/{junction_files_combined_<today>.txt, chunks/}" ;;
    2_process)
        NOTE="Parse every per-cell regtools BED (introns of 50 to 500,000 bp, standard chromosomes). SLURM array, one job per chunk."
        CMD="sbatch --array=0-$((N_CHUNKS-1))%50 --output=$PROC_DIR/logs/junc_%A_%a.out --error=$PROC_DIR/logs/junc_%A_%a.err $REPO/pipelines/01_junctions/02_process.sh $CONFIG $PROC_DIR"
        OUT="$PROC_DIR/results/chunk_*_results.pkl" ;;
    3_merge)
        NOTE="Pool the junctions of all cells and keep those with at least 100 reads in at least 10 cells."
        CMD="sbatch --mem=64G --cpus-per-task=4 -p cpu --output=$PROC_DIR/logs/junc_merge_%j.out --error=$PROC_DIR/logs/junc_merge_%j.err $REPO/pipelines/01_junctions/03_merge.sh $CONFIG $PROC_DIR"
        OUT="$PROC_DIR/results/final_junctions.pkl" ;;
    4_atsemapper)
        NOTE="ATSEmapper: canonical motifs, one gene per junction, splice-site usage of at least 1%, ATSEs as connected components of junctions that share a splice site."
        CMD="sbatch --mem=300G --time=2-00:00:00 -J atsemap -p bigmem --output=$PROC_DIR/logs/atsemap_%j.out --error=$PROC_DIR/logs/atsemap_%j.err --wrap \"$PYTHON $REPO/pipelines/02_atsemapper/04_run_atsemapper.py $CONFIG $PROC_DIR\""
        OUT="$WD/ATSE_mapper/ATSE_files/MOUSE_SMARTSEQ2_ATSE_FILE_unanno_also_<timestamp>.txt.gz (pass it to the next steps as ATSE_FILE)" ;;
    5_anndata)
        NOTE="Cell x junction count matrices, one per chunk, with an audit file of counts taken from the raw BEDs. SLURM array."
        CMD="bash $REPO/pipelines/02_atsemapper/05_make_anndata_slurm.sh $CONFIG $PROC_DIR $ATSE_FILE"
        OUT="$ANNDATA_DIR/chunk_N_anndata.h5ad, $ANNDATA_DIR/chunk_N_audit.json" ;;
    6_merge_anndata)
        NOTE="Join the chunks into one cell x junction AnnData."
        CMD="sbatch --mem=64G --cpus-per-task=4 -p cpu --output=$ANNDATA_DIR/merge_anndata_%j.out --error=$ANNDATA_DIR/merge_anndata_%j.err --wrap \"$PYTHON $REPO/pipelines/02_atsemapper/06_merge_anndatas.py --input-dir $ANNDATA_DIR --output-file $ANNDATA_DIR/merged_anndata.h5ad\""
        OUT="$ANNDATA_DIR/merged_anndata.h5ad" ;;
    6b_audit)
        NOTE="Check the merged counts against the raw BED files. Stop if this fails."
        CMD="$PYTHON $REPO/tests/test_count_audit.py $ANNDATA_DIR/merged_anndata.h5ad $ANNDATA_DIR"
        OUT="(prints PASSED or the failing cells; writes nothing)" ;;
    7_metadata)
        NOTE="One metadata table for the TMS and Allen cells, with the broad cell-type map. The build of record did not use this output: step 9_align read metadata_csv of the config (metadata_mouse_metadata_combined.csv, written on 2025-10-02 by an earlier version of this step). See the README."
        CMD="$PYTHON $REPO/pipelines/03_gene_expression/00_prepare_metadata.py $CONFIG"
        OUT="$WD/metadata_combined.csv" ;;
    8_expression)
        NOTE="Gene expression from the published exon count matrices of both atlases, with the length-normalized layer."
        CMD="sbatch --mem=100G --cpus-per-task=12 -p cpu --output=$WD/processed_data/ge_01_%j.out --error=$WD/processed_data/ge_01_%j.err --wrap \"$PYTHON $REPO/pipelines/03_gene_expression/01_prepare_counts.py $CONFIG\""
        OUT="$WD/processed_data/tms_ab_exons_combo_ge_adata_<today>.h5ad (pass it to the next step as GE_H5AD)" ;;
    9_align)
        NOTE="Match cells and genes between splicing and expression, attach metadata, cell QC (at least 5 junctions and 200 genes, at most median + 5 MAD)."
        CMD="sbatch --mem=550G -p bigmem --cpus-per-task=11 --output=$BUILD_DIR/align_%j.out --error=$BUILD_DIR/align_%j.err --wrap \"export PYTHONUNBUFFERED=1; $PYTHON $REPO/pipelines/04_align/align_splice_ge.py --config $CONFIG --splice $ANNDATA_DIR/merged_anndata.h5ad --ge $GE_H5AD --output-dir $BUILD_DIR\""
        OUT="$BUILD_DIR/splice_adata_aligned_<today>.h5ad, $BUILD_DIR/ge_adata_aligned_<today>.h5ad, $BUILD_DIR/alignment_summary_<today>.txt (set ALIGNED_DATE to <today> for the next step)" ;;
    9b_audit)
        NOTE="Check that splicing and expression hold the same cells in the same order, and that the cells have metadata. Stop if either fails."
        CMD="$PYTHON $REPO/tests/test_cell_id_alignment.py $BUILD_DIR/splice_adata_aligned_${ALIGNED_DATE}.h5ad $BUILD_DIR/ge_adata_aligned_${ALIGNED_DATE}.h5ad && $PYTHON $REPO/tests/test_metadata_coverage.py $BUILD_DIR/splice_adata_aligned_${ALIGNED_DATE}.h5ad $WD/metadata_combined.csv"
        OUT="(prints the result of both checks; writes nothing)" ;;
    9c_filter)
        NOTE="Keep junctions observed in at least $MIN_CELLS_PER_JUNCTION cells, re-derive the ATSEs on the surviving junctions, keep cells with at least $MIN_JUNCTIONS_PER_CELL junctions."
        CMD="sbatch --mem=150G -p cpu --output=$BUILD_DIR/filter_aligned_%j.out --error=$BUILD_DIR/filter_aligned_%j.err --wrap \"export PYTHONUNBUFFERED=1; $PYTHON $REPO/pipelines/04_align/09b_filter_aligned.py --splice $BUILD_DIR/splice_adata_aligned_${ALIGNED_DATE}.h5ad --ge $BUILD_DIR/ge_adata_aligned_${ALIGNED_DATE}.h5ad --output-dir $BUILD_DIR --min-cells-per-junction $MIN_CELLS_PER_JUNCTION --min-junctions-per-cell $MIN_JUNCTIONS_PER_CELL\""
        OUT="$BUILD_DIR/splice_adata_aligned_filtered_minCells${MIN_CELLS_PER_JUNCTION}_minJuncs${MIN_JUNCTIONS_PER_CELL}_<today>.h5ad, $BUILD_DIR/ge_adata_aligned_filtered_minCells${MIN_CELLS_PER_JUNCTION}_minJuncs${MIN_JUNCTIONS_PER_CELL}_<today>.h5ad, $BUILD_DIR/junctions_filtered_minCells${MIN_CELLS_PER_JUNCTION}_minJuncs${MIN_JUNCTIONS_PER_CELL}_<today>.bed" ;;
    10_catalog_numbers)
        NOTE="Write the catalog counts (cells, junctions, ATSEs, genes at every step) of the build of record to one table. Reads logs and file headers only."
        CMD="$PYTHON $HERE/catalog_numbers.py $CONFIG --out $HERE/catalog_numbers_mouse_smartseq2.tsv"
        OUT="$HERE/catalog_numbers_mouse_smartseq2.tsv" ;;
    *)
        echo "Unknown step: $1"; echo "Steps: $STEPS"; exit 1 ;;
    esac
}

show() {
    describe "$1"
    echo "== $1"
    echo "   $NOTE"
    echo "   command: $CMD"
    echo "   writes:  $OUT"
    echo
}

case "$STEP" in
list)
    echo "Steps, in order: $STEPS"
    echo "Print one with: bash $0 <step>. Run it with: bash $0 <step> --run"
    ;;
all)
    for s in $STEPS; do show "$s"; done
    ;;
*)
    show "$STEP"
    if [[ "$MODE" == "--run" ]]; then
        cd "$REPO"
        mkdir -p "$BUILD_DIR"
        eval "$CMD"
    fi
    ;;
esac
