#!/bin/bash
# Submit the scGPT pipeline for one or more layers on CPU only (normal queue).
#
# This is the CPU version of submit_pipeline_one_gpu_job.sh, for when the GPU
# queues are too busy to run anything. For each layer it submits:
#   1. cpu_stages_one_job.pbs.sh: embed, train_sae and aggregate_activations,
#      back to back on one CPU node.
#   2. merge_and_score.pbs.sh, once the CPU job has succeeded.
#   3. build_gene_sets.pbs.sh, once merge_and_score has succeeded.
#   4. eval_sae_cpu.pbs.sh, the SAE health check, once the CPU job has succeeded.
#      It runs alongside merge_and_score, and nothing waits on it,
#      so a failed eval does not stop the other jobs.
# tokenise.pbs.sh is submitted first, once, only if the tokenised dataset does
# not exist yet. Outputs go to the same paths as submit_pipeline.pbs.sh.
#
# Usage:  ./submit_pipeline_cpu.sh [LAYER ...]    (default: layers 4 and 11)
#
# Before running this, delete any queued GPU jobs for the same layers
# (qstat -u ${USER}, then qdel). They write to the same paths, so if one
# started later it would overwrite this run's output.
#
# If a job fails, fix the cause and run this again.
# The CPU job skips every stage whose output already exists,
# and eval_sae is not submitted again once its result file exists.
# merge_and_score and build_gene_sets always run again. Both are short CPU jobs.

set -euo pipefail

if [[ $# -gt 0 ]]; then
    LAYERS=("$@")
else
    LAYERS=(4 11)
fi

SCGPT_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/scgpt"
ANALYSIS_OUTPUT_DIR="${SCGPT_ROOT}/analysis_v2"
PBS_SCGPT_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/crc_pelka2021/pbs/scgpt"
PBS_INTERPRET_SAE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/crc_pelka2021/pbs/interpret_sae"

# The tokenised dataset is shared by every layer, so it is built only once.
CPU_DEP=()
if [[ -e "${SCGPT_ROOT}/tokens/tokenise_params.json" ]]; then
    echo "tokenise -> skipped, dataset exists ($(cat "${SCGPT_ROOT}/tokens/tokenise_params.json"))"
else
    J_TOKENISE=$(qsub "${PBS_SCGPT_DIR}/tokenise.pbs.sh")
    echo "tokenise -> ${J_TOKENISE}"
    CPU_DEP=(-W "depend=afterok:${J_TOKENISE}")
fi
echo ""

for LAYER in "${LAYERS[@]}"; do
    echo "=== scGPT layer ${LAYER}, all stages on CPU ==="

    # ${CPU_DEP[@]+...} so an empty array expands to nothing under set -u on older bash.
    J_CPU=$(qsub ${CPU_DEP[@]+"${CPU_DEP[@]}"} -v "LAYER=${LAYER}" \
        "${PBS_SCGPT_DIR}/cpu_stages_one_job.pbs.sh")
    echo "  CPU stages       -> ${J_CPU}"

    J_SCORE=$(qsub -W "depend=afterok:${J_CPU}" \
        -v "LAYER=${LAYER},ANALYSIS_OUTPUT_DIR=${ANALYSIS_OUTPUT_DIR}" \
        "${PBS_INTERPRET_SAE_DIR}/merge_and_score.pbs.sh")
    echo "  merge_and_score  -> ${J_SCORE}"

    J_GENES=$(qsub -W "depend=afterok:${J_SCORE}" \
        -v "LAYER=${LAYER},ANALYSIS_OUTPUT_DIR=${ANALYSIS_OUTPUT_DIR}" \
        "${PBS_INTERPRET_SAE_DIR}/build_gene_sets.pbs.sh")
    echo "  build_gene_sets  -> ${J_GENES}"

    EVAL_RESULT="${SCGPT_ROOT}/eval_results/layer_${LAYER}.json"
    if [[ -e "${EVAL_RESULT}" ]]; then
        echo "  eval_sae (CPU)   -> skipped, ${EVAL_RESULT} already exists"
    else
        J_EVAL=$(qsub -W "depend=afterok:${J_CPU}" -v "LAYER=${LAYER}" \
            "${PBS_SCGPT_DIR}/eval_sae_cpu.pbs.sh")
        echo "  eval_sae (CPU)   -> ${J_EVAL}"
    fi
    echo ""
done

echo "Monitor with: qstat -u \${USER}"
echo "Logs: /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/"
