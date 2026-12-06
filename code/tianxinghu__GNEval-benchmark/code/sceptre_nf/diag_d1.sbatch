#!/bin/bash
#SBATCH --job-name=scepd1
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --mail-type=END,FAIL

# Per-donor sceptre calibration check for GWCD4i.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch <dir>/<script>.sbatch" >&2; exit 1; }
PY=/projects/compbio/users/thu66/envs/py39/bin/python
R_ENV=/projects/compbio/users/thu66/envs/sceptre_r
NF_ENV=/projects/compbio/users/thu66/envs/nextflow
export PATH="$NF_ENV/bin:$PATH"; export JAVA_HOME="$NF_ENV"
export NXF_OPTS='-Xms500M -Xmx4G'; export NXF_VER=24.10.5

BASE=data/GWCD4i_diagD1
IN="$BASE/sceptre_input"; NF_IN="$BASE/sceptre_nf_input"; NF_OUT="$BASE/sceptre_nf_output"
mkdir -p "$NF_OUT"

echo "Start: $(date)"
echo "=== [1/3] stream D1 only ==="
$PY -u sceptre_nf/streaming.py --dataset GWCD4i --donors D1_Rest --outdir "$IN"

echo "=== [2/3] build .odm ==="
"$R_ENV/bin/Rscript" sceptre_nf/build_inputs.R "$IN" "$NF_IN"
source "$NF_IN/nf_params.sh"

echo "=== [3/3] calibration only (nt_cells) ==="
nextflow run timothy-barry/sceptre-pipeline -r main \
  -profile slurm -c sceptre_nf/nextflow.config \
  --slurm_queue week-long-cpu --nf_queue_size 200 \
  --sceptre_object_fp "$(realpath "$NF_IN/sceptre_object.rds")" \
  --response_odm_fp "$RESPONSE_ODM" --grna_odm_fp "$GRNA_ODM" \
  --output_directory "$(realpath "$NF_OUT")" \
  --grna_assignment_method thresholding --threshold 1 \
  --response_n_umis_range_lower 0 --response_n_umis_range_upper 1 \
  --response_n_nonzero_range_lower 0 --response_n_nonzero_range_upper 1 \
  --p_mito_threshold 1 --side both --control_group nt_cells \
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

echo "=== D1 calibration result ==="
"$R_ENV/bin/Rscript" -e '
cal<-readRDS(file.path(commandArgs(TRUE)[1],"results_run_calibration_check.rds"))
cat(sprintf("D1-only nt_cells:  NT pairs=%d  median p=%.3f  frac p<0.05=%.3f  (want 0.5 / 0.05)\n",
  nrow(cal), median(cal$p_value,na.rm=TRUE), mean(cal$p_value<0.05,na.rm=TRUE)))' "$NF_OUT"
echo "End: $(date)"
