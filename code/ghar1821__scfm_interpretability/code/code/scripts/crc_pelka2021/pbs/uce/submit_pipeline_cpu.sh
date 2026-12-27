#!/bin/bash
# Submit the UCE pipeline for one or more layers on CPU only (normal queue).
#
# This is the CPU version of submit_pipeline_one_gpu_job.sh, for when the GPU
# queues are too busy to run anything. prepare.pbs.sh is submitted once, only
# if UCE's preprocessing has not finished yet. Then, for each layer:
#   1. cpu_embed.pbs.sh: extract the layer's token embeddings. Skipped if the
#      layer's store is already complete.
#   2. cpu_sae_stages.pbs.sh: train_sae, then aggregate_activations, once the
#      embedding job has succeeded.
#   3. merge_and_score.pbs.sh, once the train and aggregate job has succeeded.
#   4. build_gene_sets.pbs.sh, once merge_and_score has succeeded.
#   5. eval_sae_cpu.pbs.sh, the SAE health check, once the train and aggregate
#      job has succeeded. It runs alongside merge_and_score, and nothing waits
#      on it, so a failed eval does not stop the other jobs.
# Outputs go to the same paths as submit_pipeline.pbs.sh.
#
# Usage:  ./submit_pipeline_cpu.sh [LAYER ...]    (default: layers 11 and 32)
# Give every layer in one run, so prepare is submitted at most once.
#
# Before running this, delete any queued GPU jobs for the same layers
# (qstat -u ${USER}, then qdel). They write to the same paths, so if one
# started later it would overwrite this run's output.
#
# If a job fails, fix the cause and run this again.
# Every job skips the stages whose output already exists,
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
UCE_PYTHON="/g/data/gz33/beyond_gene_ontology/.venv-uce/bin/python"
PBS_UCE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/crc_pelka2021/pbs/uce"
PBS_INTERPRET_SAE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/crc_pelka2021/pbs/interpret_sae"

# A finished store has completed: True in its zarr attrs.
# A store left by a killed job has no such attr and must be extracted again.
# So this tests the attr, not whether the folder exists.
embed_done() {
    "${UCE_PYTHON}" -c \
        "import zarr,sys; sys.exit(0 if zarr.open_group(sys.argv[1],mode='r').attrs.get('completed') else 1)" \
        "$1" 2>/dev/null
}

# UCE's preprocessing serves every layer, so it runs only once.
# prepare_params.json is written last, so it marks a finished run.
PREPARE_DEP=()
if [[ -e "${PREPARED_DIR}/prepare_params.json" ]]; then
    echo "prepare -> skipped, already done"
else
    J_PREPARE=$(qsub "${PBS_UCE_DIR}/prepare.pbs.sh")
    echo "prepare -> ${J_PREPARE}"
    PREPARE_DEP=(-W "depend=afterok:${J_PREPARE}")
fi
echo ""

for LAYER in "${LAYERS[@]}"; do
    echo "=== UCE layer ${LAYER}, all stages on CPU ==="

    # ${...[@]+...} so an empty array expands to nothing under set -u on older bash.
    SAE_DEP=()
    if embed_done "${UCE_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"; then
        echo "  embed (CPU)      -> skipped, store already complete"
    else
        J_EMBED=$(qsub ${PREPARE_DEP[@]+"${PREPARE_DEP[@]}"} -v "LAYER=${LAYER}" \
            "${PBS_UCE_DIR}/cpu_embed.pbs.sh")
        echo "  embed (CPU)      -> ${J_EMBED}"
        SAE_DEP=(-W "depend=afterok:${J_EMBED}")
    fi

    J_SAE=$(qsub ${SAE_DEP[@]+"${SAE_DEP[@]}"} -v "LAYER=${LAYER}" \
        "${PBS_UCE_DIR}/cpu_sae_stages.pbs.sh")
    echo "  train+aggregate  -> ${J_SAE}"

    J_SCORE=$(qsub -W "depend=afterok:${J_SAE}" \
        -v "LAYER=${LAYER},ANALYSIS_OUTPUT_DIR=${ANALYSIS_OUTPUT_DIR}" \
        "${PBS_INTERPRET_SAE_DIR}/merge_and_score.pbs.sh")
    echo "  merge_and_score  -> ${J_SCORE}"

    J_GENES=$(qsub -W "depend=afterok:${J_SCORE}" \
        -v "LAYER=${LAYER},ANALYSIS_OUTPUT_DIR=${ANALYSIS_OUTPUT_DIR}" \
        "${PBS_INTERPRET_SAE_DIR}/build_gene_sets.pbs.sh")
    echo "  build_gene_sets  -> ${J_GENES}"

    EVAL_RESULT="${UCE_ROOT}/eval_results/layer_${LAYER}.json"
    if [[ -e "${EVAL_RESULT}" ]]; then
        echo "  eval_sae (CPU)   -> skipped, ${EVAL_RESULT} already exists"
    else
        J_EVAL=$(qsub -W "depend=afterok:${J_SAE}" -v "LAYER=${LAYER}" \
            "${PBS_UCE_DIR}/eval_sae_cpu.pbs.sh")
        echo "  eval_sae (CPU)   -> ${J_EVAL}"
    fi
    echo ""
done

echo "Monitor with: qstat -u \${USER}"
echo "Logs: /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/crc_pelka2021/"
