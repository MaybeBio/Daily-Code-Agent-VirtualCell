#!/bin/bash
#SBATCH --job-name=scepcal
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err

# Calibration-only check on an existing sceptre_nf_input/, written to a separate dir.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch <dir>/<script>.sbatch" >&2; exit 1; }
DATASET="${1:?usage: diag_calibration.sbatch <dataset> <control_group>}"
CG="${2:?complement|nt_cells}"

NF_ENV=/projects/compbio/users/thu66/envs/nextflow
export PATH="$NF_ENV/bin:$PATH"; export JAVA_HOME="$NF_ENV"
export NXF_OPTS='-Xms500M -Xmx4G'; export NXF_VER=24.10.5

NF_IN="data/$DATASET/sceptre_nf_input"
NF_OUT="data/$DATASET/sceptre_nf_diag_${CG}"
mkdir -p "$NF_OUT"
source "$NF_IN/nf_params.sh"

echo "Start: $(date)  dataset=$DATASET control_group=$CG"
nextflow run timothy-barry/sceptre-pipeline -r main \
  -profile slurm -c sceptre_nf/nextflow.config \
  --slurm_queue week-long-cpu --nf_queue_size 200 \
  --sceptre_object_fp "$(realpath "$NF_IN/sceptre_object.rds")" \
  --response_odm_fp "$RESPONSE_ODM" --grna_odm_fp "$GRNA_ODM" \
  --output_directory "$(realpath "$NF_OUT")" \
  --grna_assignment_method thresholding --threshold 1 \
  --response_n_umis_range_lower 0 --response_n_umis_range_upper 1 \
  --response_n_nonzero_range_lower 0 --response_n_nonzero_range_upper 1 \
  --p_mito_threshold 1 --side both \
  --control_group "$CG" \
  --formula_object "$FORMULA_RDS" \
  --n_calibration_pairs 5000 --pair_pod_size 250 --grna_pod_size 25 \
  --assign_grnas_time_per_grna 60s --assign_grnas_memory 16GB \
  --run_qc_time 6h --run_qc_memory 64GB \
  --prepare_assign_grnas_time 2h --prepare_assign_grnas_memory 32GB \
  --prepare_association_analysis_time 2h --prepare_association_analysis_memory 32GB \
  --combine_assign_grnas_time 4h --combine_assign_grnas_memory 32GB \
  --run_association_analysis_time_per_pair 200s --run_association_analysis_memory 16GB \
  --set_analysis_parameters_memory 32GB \
  --pipeline_stop run_calibration_check

echo "=== calibration result ($CG) ==="
"/projects/compbio/users/thu66/envs/sceptre_r/bin/Rscript" -e '
a<-commandArgs(TRUE); cal<-readRDS(file.path(a[1],"results_run_calibration_check.rds"))
cat(sprintf("control_group=%s  NT pairs=%d  median p=%.3f  frac p<0.05=%.3f  (want 0.5 / 0.05)\n",
  a[2], nrow(cal), median(cal$p_value,na.rm=TRUE), mean(cal$p_value<0.05,na.rm=TRUE)))' \
  "$NF_OUT" "$CG"
echo "End: $(date)"
