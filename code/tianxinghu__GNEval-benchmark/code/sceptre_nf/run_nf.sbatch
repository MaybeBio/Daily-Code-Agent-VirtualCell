#!/bin/bash
#SBATCH --job-name=scepnf
#SBATCH --partition=su_lab
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err
#SBATCH --mail-type=FAIL

# Launch the sceptre Nextflow pipeline for one dataset.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch <dir>/<script>.sbatch" >&2; exit 1; }

DATASET="${1:-Tian2020}"
PROFILE="${2:-local}"

NF_ENV=/projects/compbio/users/thu66/envs/nextflow
R_ENV=/projects/compbio/users/thu66/envs/sceptre_r
export PATH="$NF_ENV/bin:$PATH"
export JAVA_HOME="$NF_ENV"
export NXF_OPTS='-Xms500M -Xmx4G'
export NXF_VER=24.10.5

IN_DIR="data/$DATASET/sceptre_input"
NF_IN="data/$DATASET/sceptre_nf_input"
NF_OUT="data/$DATASET/sceptre_nf_output"

# tunables
N_CALIBRATION_PAIRS="${N_CALIBRATION_PAIRS:-5000}"
PAIR_POD_SIZE="${PAIR_POD_SIZE:-250}"
GRNA_POD_SIZE="${GRNA_POD_SIZE:-25}"
TIME_PER_PAIR="${TIME_PER_PAIR:-30s}"

TIME_PER_GRNA="${TIME_PER_GRNA:-60s}"            # default 2s
ASSIGN_GRNAS_MEM="${ASSIGN_GRNAS_MEM:-16GB}"     # default 4GB
RUN_QC_TIME="${RUN_QC_TIME:-6h}"                 # default 60m
RUN_QC_MEM="${RUN_QC_MEM:-64GB}"                 # default 8GB
ASSOC_MEM="${ASSOC_MEM:-16GB}"                   # default 4GB
PREP_TIME="${PREP_TIME:-2h}"                     # default 15m
PREP_MEM="${PREP_MEM:-32GB}"                     # default 4GB
COMBINE_TIME="${COMBINE_TIME:-4h}"               # default 15m
COMBINE_MEM="${COMBINE_MEM:-32GB}"               # default 4GB
SAP_MEM="${SAP_MEM:-32GB}"                       # default 4GB
# -resume reuses the work/ cache so a fixed run does not redo completed pods
RESUME_FLAG=""
[ "${RESUME:-0}" = "1" ] && RESUME_FLAG="-resume"

echo "Host: $(hostname)  Dataset: $DATASET  Profile: $PROFILE"
echo "Start: $(date)"

[ -d "$IN_DIR" ] || { echo "ERROR: $IN_DIR missing -- run the export step first"; exit 1; }

if [ "${SKIP_BUILD:-0}" = "1" ]; then
  echo "=== [1/2] build_inputs.R  (SKIPPED -- already built) ==="
  [ -f "$NF_IN/nf_params.sh" ] || { echo "ERROR: SKIP_BUILD set but $NF_IN/nf_params.sh missing"; exit 1; }
else
  echo "=== [1/2] build_inputs.R ==="
  "$R_ENV/bin/Rscript" sceptre_nf/build_inputs.R "$IN_DIR" "$NF_IN"
fi

# shellcheck disable=SC1090
source "$NF_IN/nf_params.sh"
echo "  control_group=$CONTROL_GROUP moi=$MOI pairs=$N_PAIRS cells=$N_CELLS"

# ── 2. launch the pipeline ───────────────────────────────────────────────────
echo "=== [2/2] nextflow ==="
mkdir -p "$NF_OUT"

ARGS=(
  -r main
  -profile "$PROFILE"
  -c sceptre_nf/nextflow.config
  --slurm_queue "${SLURM_QUEUE:-short-cpu}"
  --nf_queue_size "${NF_QUEUE_SIZE:-200}"
  --sceptre_object_fp "$(realpath "$NF_IN/sceptre_object.rds")"
  --response_odm_fp   "$RESPONSE_ODM"
  --grna_odm_fp       "$GRNA_ODM"
  --output_directory  "$(realpath "$NF_OUT")"
  # --- ported from run_sceptre.R: deterministic assignment from near-binary counts
  --grna_assignment_method thresholding
  --threshold 1
  --response_n_umis_range_lower 0
  --response_n_umis_range_upper 1
  --response_n_nonzero_range_lower 0
  --response_n_nonzero_range_upper 1
  --p_mito_threshold 1
  # --- ported: control group + side
  --side both
  --control_group "$CONTROL_GROUP"
  # --- strategy (1): bound the calibration check
  --n_calibration_pairs "$N_CALIBRATION_PAIRS"
  # --- strategy (3): shard the pairs
  --pair_pod_size "$PAIR_POD_SIZE"
  --grna_pod_size "$GRNA_POD_SIZE"
  # --- per-stage resources, scaled up from the small-dataset defaults
  --run_association_analysis_time_per_pair "$TIME_PER_PAIR"
  --run_association_analysis_memory "$ASSOC_MEM"
  --assign_grnas_time_per_grna "$TIME_PER_GRNA"
  --assign_grnas_memory "$ASSIGN_GRNAS_MEM"
  --run_qc_time "$RUN_QC_TIME"
  --run_qc_memory "$RUN_QC_MEM"
  --prepare_assign_grnas_time "$PREP_TIME"
  --prepare_assign_grnas_memory "$PREP_MEM"
  --prepare_association_analysis_time "$PREP_TIME"
  --prepare_association_analysis_memory "$PREP_MEM"
  --combine_assign_grnas_time "$COMBINE_TIME"
  --combine_assign_grnas_memory "$COMBINE_MEM"
  --combine_association_analysis_time "$COMBINE_TIME"
  --combine_association_analysis_memory "$COMBINE_MEM"
  --set_analysis_parameters_memory "$SAP_MEM"
)
[ -n "$RESUME_FLAG" ] && ARGS+=("$RESUME_FLAG")
[ -n "${FORMULA_RDS:-}" ] && ARGS+=(--formula_object "$FORMULA_RDS")

echo "nextflow run timothy-barry/sceptre-pipeline ${ARGS[*]}"
nextflow run timothy-barry/sceptre-pipeline "${ARGS[@]}"

echo "=== [3/3] to_sceptre_de_csv.R ==="
"$R_ENV/bin/Rscript" sceptre_nf/to_sceptre_de_csv.R \
  "$NF_OUT" "data/$DATASET/sceptre_de.csv"

echo "End: $(date)"
echo "Outputs -> $NF_OUT"
echo "DE table -> data/$DATASET/sceptre_de.csv"
