#!/bin/bash
# Submit the UCE pipeline for one or more layers, with embed, train_sae and
# aggregate_activations in a single GPU job.
#
# This is an alternative to submit_pipeline.pbs.sh.
# It submits prepare.pbs.sh once, only if UCE's preprocessing has not
# finished yet. Then, for each layer, it submits:
#   1. gpu_stages_one_job.pbs.sh: embed, train_sae and aggregate_activations,
#      back to back on one gpuvolta GPU, after prepare if it was submitted.
#   2. merge_and_score.pbs.sh, once the GPU job has succeeded.
#   3. build_gene_sets.pbs.sh, once merge_and_score has succeeded.
#   4. eval_sae.pbs.sh, the SAE health check, once the GPU job has succeeded.
#      It runs alongside merge_and_score, and nothing waits on it,
#      so a failed eval does not stop the other jobs.
# Outputs go to the same paths as submit_pipeline.pbs.sh.
#
# Usage:  ./submit_pipeline_one_gpu_job.sh [LAYER ...]    (default: layers 11 and 32)
# Give every layer in one run, so prepare is submitted at most once.
#
# If a job fails, fix the cause and run this again.
# The GPU job skips every stage whose output already exists,
# and eval_sae is not submitted again once its result file exists.
# merge_and_score and build_gene_sets always run again. Both are short CPU jobs.

set -euo pipefail

if [[ $# -gt 0 ]]; then
    LAYERS=("$@")
else
    LAYERS=(11 32)
fi

UCE_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/uce"
PREPARED_DIR="/g/data/gz33/beyond_gene_ontology/data/uce_prepared/crc_pelka2021"
ANALYSIS_OUTPUT_DIR="${UCE_ROOT}/analysis_v2"
PBS_UCE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/crc_pelka2021/pbs/uce"
PBS_TRAIN_SAE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/crc_pelka2021/pbs/train_sae"
PBS_INTERPRET_SAE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/crc_pelka2021/pbs/interpret_sae"

# UCE's preprocessing serves every layer, so it runs only once.
# prepare_params.json is written last, so it marks a finished run.
GPU_DEP=()
if [[ -e "${PREPARED_DIR}/prepare_params.json" ]]; then
    echo "  prepare          -> skipped, already done"
else
    J_PREPARE=$(qsub "${PBS_UCE_DIR}/prepare.pbs.sh")
    echo "  prepare          -> ${J_PREPARE}"
    GPU_DEP=(-W "depend=afterok:${J_PREPARE}")
fi

for LAYER in "${LAYERS[@]}"; do
    echo "=== UCE layer ${LAYER}, embed + train_sae + aggregate in one GPU job ==="

    # ${GPU_DEP[@]+...} so an empty array expands to nothing under set -u on older bash.
    J_GPU=$(qsub ${GPU_DEP[@]+"${GPU_DEP[@]}"} -v "LAYER=${LAYER}" \
        "${PBS_UCE_DIR}/gpu_stages_one_job.pbs.sh")
    echo "  GPU stages       -> ${J_GPU}"

    J_SCORE=$(qsub -W "depend=afterok:${J_GPU}" \
        -v "LAYER=${LAYER},ANALYSIS_OUTPUT_DIR=${ANALYSIS_OUTPUT_DIR}" \
        "${PBS_INTERPRET_SAE_DIR}/merge_and_score.pbs.sh")
    echo "  merge_and_score  -> ${J_SCORE}"

    J_GENES=$(qsub -W "depend=afterok:${J_SCORE}" \
        -v "LAYER=${LAYER},ANALYSIS_OUTPUT_DIR=${ANALYSIS_OUTPUT_DIR}" \
        "${PBS_INTERPRET_SAE_DIR}/build_gene_sets.pbs.sh")
    echo "  build_gene_sets  -> ${J_GENES}"

    EVAL_RESULT="${UCE_ROOT}/eval_results/layer_${LAYER}.json"
    if [[ -e "${EVAL_RESULT}" ]]; then
        echo "  eval_sae         -> skipped, ${EVAL_RESULT} already exists"
    else
        J_EVAL=$(qsub -W "depend=afterok:${J_GPU}" \
            -v "MODEL=uce,LAYER=${LAYER}" \
            "${PBS_TRAIN_SAE_DIR}/eval_sae.pbs.sh")
        echo "  eval_sae         -> ${J_EVAL}"
    fi
    echo ""
done

echo "Monitor with: qstat -u \${USER}"
echo "Logs: /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/"
