#!/bin/bash
# Submit the scGPT pipeline for one layer, with embed, train_sae and
# aggregate_activations in a single GPU job.
#
# This is an alternative to submit_pipeline.pbs.sh. It submits:
#   1. tokenise.pbs.sh, only if the tokenised dataset does not exist yet.
#   2. gpu_stages_one_job.pbs.sh: embed, train_sae and aggregate_activations,
#      back to back on one gpuvolta GPU.
#   3. merge_and_score.pbs.sh, once the GPU job has succeeded.
#   4. build_gene_sets.pbs.sh, once merge_and_score has succeeded.
#   5. eval_sae.pbs.sh, the SAE health check, once the GPU job has succeeded.
#      It runs alongside merge_and_score, and nothing waits on it,
#      so a failed eval does not stop the other jobs.
# Outputs go to the same paths as submit_pipeline.pbs.sh.
#
# Usage:  ./submit_pipeline_one_gpu_job.sh [LAYER]    (default layer 11)
#
# If a job fails, fix the cause and run this again.
# The GPU job skips every stage whose output already exists,
# and eval_sae is not submitted again once its result file exists.
# merge_and_score and build_gene_sets always run again. Both are short CPU jobs.

set -euo pipefail

LAYER="${1:-11}"

SCGPT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/scgpt"
ANALYSIS_OUTPUT_DIR="${SCGPT_ROOT}/analysis_v2"
PBS_SCGPT_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/crc_pelka2021/pbs/scgpt"
PBS_TRAIN_SAE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/crc_pelka2021/pbs/train_sae"
PBS_INTERPRET_SAE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/crc_pelka2021/pbs/interpret_sae"

echo "=== scGPT layer ${LAYER}, embed + train_sae + aggregate in one GPU job ==="

# The tokenised dataset is shared by every layer, so it is built only once.
GPU_DEP=()
if [[ -e "${SCGPT_ROOT}/tokens/tokenise_params.json" ]]; then
    echo "  tokenise         -> skipped, dataset exists ($(cat "${SCGPT_ROOT}/tokens/tokenise_params.json"))"
else
    J_TOKENISE=$(qsub "${PBS_SCGPT_DIR}/tokenise.pbs.sh")
    echo "  tokenise         -> ${J_TOKENISE}"
    GPU_DEP=(-W "depend=afterok:${J_TOKENISE}")
fi

# ${GPU_DEP[@]+...} so an empty array expands to nothing under set -u on older bash.
J_GPU=$(qsub ${GPU_DEP[@]+"${GPU_DEP[@]}"} -v "LAYER=${LAYER}" \
    "${PBS_SCGPT_DIR}/gpu_stages_one_job.pbs.sh")
echo "  GPU stages       -> ${J_GPU}"

J_SCORE=$(qsub -W "depend=afterok:${J_GPU}" \
    -v "LAYER=${LAYER},ANALYSIS_OUTPUT_DIR=${ANALYSIS_OUTPUT_DIR}" \
    "${PBS_INTERPRET_SAE_DIR}/merge_and_score.pbs.sh")
echo "  merge_and_score  -> ${J_SCORE}"

J_GENES=$(qsub -W "depend=afterok:${J_SCORE}" \
    -v "LAYER=${LAYER},ANALYSIS_OUTPUT_DIR=${ANALYSIS_OUTPUT_DIR}" \
    "${PBS_INTERPRET_SAE_DIR}/build_gene_sets.pbs.sh")
echo "  build_gene_sets  -> ${J_GENES}"

EVAL_RESULT="${SCGPT_ROOT}/eval_results/layer_${LAYER}.json"
if [[ -e "${EVAL_RESULT}" ]]; then
    echo "  eval_sae         -> skipped, ${EVAL_RESULT} already exists"
else
    J_EVAL=$(qsub -W "depend=afterok:${J_GPU}" \
        -v "MODEL=scgpt,LAYER=${LAYER}" \
        "${PBS_TRAIN_SAE_DIR}/eval_sae.pbs.sh")
    echo "  eval_sae         -> ${J_EVAL}"
fi

echo ""
echo "Monitor with: qstat -u \${USER}"
echo "Logs: /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/"
