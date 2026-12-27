#!/bin/bash
# Submit the UCE pipeline for one or more K562 layers, from preprocessing to gene sets:
#
#   prepare (once, CPU) -> embed (1 job, gpuhopper) -> train_sae -> eval_sae
#                                                 |
#                              aggregate_activations (array 0-7; gpuhopper if scrambled)
#                                                 |
#                    merge_and_score (normal, CPU) --> build_gene_sets (normal, CPU)
#
# Each stage is skipped if its output already exists.
# After a failure, fix the cause and run the same command again.
#
# A K562 UCE store is about 1.3TB per layer. Check scratch space before
# submitting several layers. The scrambled control reads the real store, so run
# it before deleting that store.
#
# Usage:  ./submit_pipeline.pbs.sh [LAYER ...]   (default: 32)
#
# STOP_AFTER ends the chain after the named stage:
#   STOP_AFTER=eval_sae ./submit_pipeline.pbs.sh 32
# Stages, in order:
#   prepare  embed  train_sae  eval_sae  aggregate_activations
#   merge_and_score  build_gene_sets   (default: build_gene_sets)
#
# Negative controls:
#   RANDOM_INIT_SEED=42 ./submit_pipeline.pbs.sh 32
#     Untrained model weights. Every stage writes to *_random_init_seed<N> paths.
#   SCRAMBLE_SEED=42 ./submit_pipeline.pbs.sh 32
#     Shuffles which cell and gene each activation is labelled with.
#     Reuses the real embeddings and SAE, so the real run must finish first.
#     Only aggregate_activations, merge_and_score and build_gene_sets run,
#     into analysis_v2_scrambled_seed<N>.

set -euo pipefail

UCE_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/k562_essential/uce"
PREPARED_DIR="/g/data/gz33/beyond_gene_ontology/data/uce_prepared/k562_essential"
VENV="/g/data/gz33/beyond_gene_ontology/.venv-uce"
PBS_UCE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/k562_essential/pbs/uce"
PBS_TRAIN_SAE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/k562_essential/pbs/train_sae"
PBS_INTERPRET_SAE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/k562_essential/pbs/interpret_sae"

MODEL=uce

# Both empty for the real pipeline. Set at most one.
RANDOM_INIT_SEED="${RANDOM_INIT_SEED:-}"
SCRAMBLE_SEED="${SCRAMBLE_SEED:-}"

# RUN_SUFFIX names the embedding and SAE folders; ANALYSIS_SUFFIX names the analysis folder.
# The scramble reuses the real embeddings and SAE, so only its analysis folder differs.
RUN_SUFFIX=""
ANALYSIS_SUFFIX=""
DEFAULT_STOP_AFTER=build_gene_sets
if [[ -n "${RANDOM_INIT_SEED}" ]]; then
    RUN_SUFFIX="_random_init_seed${RANDOM_INIT_SEED}"
    ANALYSIS_SUFFIX="${RUN_SUFFIX}"
elif [[ -n "${SCRAMBLE_SEED}" ]]; then
    ANALYSIS_SUFFIX="_scrambled_seed${SCRAMBLE_SEED}"
fi

ANALYSIS_OUTPUT_DIR="${UCE_ROOT}/analysis_v2${ANALYSIS_SUFFIX}"

# Must match AUROC_THRESHOLD in merge_and_score.pbs.sh. Used here only to find that stage's output file.
AUROC_THRESHOLD=0.7

LAYERS=("${@:-32}")

STAGE_ORDER=(prepare embed train_sae eval_sae aggregate_activations merge_and_score build_gene_sets)
STOP_AFTER="${STOP_AFTER:-${DEFAULT_STOP_AFTER}}"

stage_index() {
    local wanted=$1
    local i
    for i in "${!STAGE_ORDER[@]}"; do
        [[ "${STAGE_ORDER[$i]}" == "$wanted" ]] && { echo "$i"; return 0; }
    done
    return 1
}

if ! STOP_INDEX=$(stage_index "${STOP_AFTER}"); then
    echo "ERROR: STOP_AFTER=${STOP_AFTER} is not a stage name." >&2
    echo "Expected one of: ${STAGE_ORDER[*]}" >&2
    exit 1
fi

# True while the requested stage is at or before the stopping point.
wanted() {
    local this_index
    this_index=$(stage_index "$1")
    [[ "${this_index}" -le "${STOP_INDEX}" ]]
}

# A finished store has completed: True in its zarr attributes.
# A partial store from a killed job does not, and must be extracted again.
embed_done() {
    "${VENV}/bin/python" -c \
        "import zarr,sys; sys.exit(0 if zarr.open_group(sys.argv[1],mode='r').attrs.get('completed') else 1)" \
        "$1" 2>/dev/null
}

common_vars() {
    local layer=$1
    echo "MODEL=${MODEL},LAYER=${layer},ANALYSIS_OUTPUT_DIR=${ANALYSIS_OUTPUT_DIR},RANDOM_INIT_SEED=${RANDOM_INIT_SEED},SCRAMBLE_SEED=${SCRAMBLE_SEED}"
}

# Submit one PBS script for one layer. An empty dep means no dependency.
submit() {
    local script=$1
    local layer=$2
    local dep=${3:-}

    local dep_flag=()
    [[ -n "$dep" ]] && dep_flag=(-W "depend=afterok:${dep}")

    # This form expands an empty array to nothing under set -u on older bash.
    qsub ${dep_flag[@]+"${dep_flag[@]}"} -v "$(common_vars "${layer}")" "$script"
}

# aggregate_activations runs as an 8-task array.
# The scrambled control spreads every cell over every task, so its accumulators
# do not fit a V100. It uses aggregate_activations_scrambled.pbs.sh (gpuhopper) instead.
submit_stage1() {
    local layer=$1
    local dep=$2

    local dep_flag=()
    [[ -n "$dep" ]] && dep_flag=(-W "depend=afterok:${dep}")

    local stage1_script="${PBS_INTERPRET_SAE_DIR}/aggregate_activations.pbs.sh"
    if [[ -n "${SCRAMBLE_SEED}" ]]; then
        stage1_script="${PBS_INTERPRET_SAE_DIR}/aggregate_activations_scrambled.pbs.sh"
    fi

    qsub ${dep_flag[@]+"${dep_flag[@]}"} -J 0-7 \
        -v "$(common_vars "${layer}"),JOB_OFFSET=0" \
        "${stage1_script}"
}

# aggregate_activations.py writes gene_stats.npz last in each of its 8 parts,
# so all 8 files existing means the stage finished.
aggregate_activations_done() {
    local layer=$1
    local dir="${ANALYSIS_OUTPUT_DIR}/layer_${layer}/activation_parts"
    local k
    for ((k = 0; k < 8; k++)); do
        [[ -e "${dir}/part_${k}/gene_stats.npz" ]] || return 1
    done
    return 0
}

echo "Output root: ${ANALYSIS_OUTPUT_DIR}"
[[ -n "${RANDOM_INIT_SEED}" ]] && echo "Random-init control, seed ${RANDOM_INIT_SEED} (stops after ${STOP_AFTER})"
[[ -n "${SCRAMBLE_SEED}" ]] && echo "Scrambled-label control, seed ${SCRAMBLE_SEED} -- reuses the real embeddings and SAE (stops after ${STOP_AFTER})"
[[ "${STOP_AFTER}" != "${DEFAULT_STOP_AFTER}" ]] && echo "Stopping after: ${STOP_AFTER}"
echo ""

# --- prepare ---------------------------------------------------------------
# One set of prepared files serves every layer, so it is submitted once.
# prepare_params.json is written last, so it marks a finished run.
PREPARE_PARAMS="${PREPARED_DIR}/prepare_params.json"
J_PREPARE=""
if ! wanted prepare; then
    echo "  prepare                               -> skipped, past STOP_AFTER"
elif [[ -e "${PREPARE_PARAMS}" ]]; then
    echo "  prepare                               -> skipped, already done"
else
    J_PREPARE=$(qsub "${PBS_UCE_DIR}/prepare.pbs.sh")
    echo "  prepare (1 job, normal)               -> ${J_PREPARE}"
fi
echo ""

for LAYER in "${LAYERS[@]}"; do
    echo "=== Submitting full pipeline for LAYER=${LAYER} ==="

    # --- embed ---------------------------------------------------------------
    EMBEDDINGS="${UCE_ROOT}/token_embds${RUN_SUFFIX}/layer_${LAYER}/embeddings.zarr"
    J_EMBED=""
    if ! wanted embed; then
        echo "  [${LAYER}] embed                           -> skipped, past STOP_AFTER"
    elif embed_done "${EMBEDDINGS}"; then
        echo "  [${LAYER}] embed                           -> skipped, store already complete"
    else
        if [[ -e "${EMBEDDINGS}" ]]; then
            echo "  [${LAYER}] embed                           -> partial store on disk, re-extracting from scratch"
        fi
        EMBED_DEP=()
        [[ -n "${J_PREPARE}" ]] && EMBED_DEP=(-W "depend=afterok:${J_PREPARE}")
        J_EMBED=$(qsub ${EMBED_DEP[@]+"${EMBED_DEP[@]}"} \
            -v LAYER="${LAYER}",RANDOM_INIT_SEED="${RANDOM_INIT_SEED}" \
            "${PBS_UCE_DIR}/embed.pbs.sh")
        echo "  [${LAYER}] embed (1 job, gpuhopper)        -> ${J_EMBED}"
    fi

    # --- train_sae -----------------------------------------------------------
    AE_CHECKPOINT="${UCE_ROOT}/sae_models${RUN_SUFFIX}/uce_layer_${LAYER}/trainer_0/ae.pt"
    if ! wanted train_sae; then
        echo "  [${LAYER}] train_sae                       -> skipped, past STOP_AFTER"
        J_TRAIN=""
    elif [[ -e "${AE_CHECKPOINT}" ]]; then
        echo "  [${LAYER}] train_sae                       -> skipped, already exists"
        J_TRAIN=""
    else
        J_TRAIN=$(submit "${PBS_TRAIN_SAE_DIR}/train_sae.pbs.sh" "${LAYER}" "${J_EMBED}")
        echo "  [${LAYER}] train_sae                       -> ${J_TRAIN}"
    fi

    # --- eval_sae (diagnostic) ------------------------------------------------
    EVAL_RESULT="${UCE_ROOT}/eval_results${RUN_SUFFIX}/layer_${LAYER}.json"
    if ! wanted eval_sae; then
        echo "  [${LAYER}] eval_sae (diagnostic)           -> skipped, past STOP_AFTER"
        J_EVAL=""
    elif [[ -e "${EVAL_RESULT}" ]]; then
        echo "  [${LAYER}] eval_sae (diagnostic)           -> skipped, already exists"
        J_EVAL=""
    else
        J_EVAL=$(submit "${PBS_TRAIN_SAE_DIR}/eval_sae.pbs.sh" "${LAYER}" "${J_TRAIN}")
        echo "  [${LAYER}] eval_sae (diagnostic)           -> ${J_EVAL}"
    fi

    # --- aggregate_activations -------------------------------------------------
    if ! wanted aggregate_activations; then
        echo "  [${LAYER}] aggregate_activations           -> skipped, past STOP_AFTER"
        J_AGG=""
    elif aggregate_activations_done "${LAYER}"; then
        echo "  [${LAYER}] aggregate_activations           -> skipped, already exists"
        J_AGG=""
    else
        J_AGG=$(submit_stage1 "${LAYER}" "${J_EVAL}")
        echo "  [${LAYER}] aggregate_activations           -> ${J_AGG}"
    fi

    # --- merge_and_score -------------------------------------------------------
    SCORE_OUTPUT="${ANALYSIS_OUTPUT_DIR}/layer_${LAYER}/all_perturbed_features_${AUROC_THRESHOLD}.csv"
    if ! wanted merge_and_score; then
        echo "  [${LAYER}] merge_and_score                 -> skipped, past STOP_AFTER"
        J_SCORE=""
    elif [[ -e "${SCORE_OUTPUT}" ]]; then
        echo "  [${LAYER}] merge_and_score                 -> skipped, already exists"
        J_SCORE=""
    else
        J_SCORE=$(submit "${PBS_INTERPRET_SAE_DIR}/merge_and_score.pbs.sh" "${LAYER}" "${J_AGG}")
        echo "  [${LAYER}] merge_and_score                 -> ${J_SCORE}"
    fi

    # --- build_gene_sets ---------------------------------------------------
    # Needs feature_max.npy from merge_and_score.
    GENES_OUTPUT="${ANALYSIS_OUTPUT_DIR}/layer_${LAYER}/feature_gene_stats.parquet"
    if ! wanted build_gene_sets; then
        echo "  [${LAYER}] build_gene_sets                 -> skipped, past STOP_AFTER"
        J_GENES=""
    elif [[ -e "${GENES_OUTPUT}" ]]; then
        echo "  [${LAYER}] build_gene_sets                 -> skipped, already exists"
        J_GENES=""
    else
        # If merge_and_score was skipped, wait on aggregate_activations instead.
        J_GENES=$(submit "${PBS_INTERPRET_SAE_DIR}/build_gene_sets.pbs.sh" "${LAYER}" "${J_SCORE:-${J_AGG}}")
        echo "  [${LAYER}] build_gene_sets                 -> ${J_GENES}"
    fi

    echo "  Layer ${LAYER} queued (tails: ${J_SCORE:-none}, ${J_GENES:-none})"
    echo ""
done

echo "Submitted. Monitor with: qstat -u \${USER}"
echo ""
echo "Resource usage lands in the .OU files under"
echo "  /scratch/gz33/gp1713/beyond_gene_ontology/pbs_log/k562/"
echo ""
echo "If anything fails partway: fix whatever broke, then just re-run this"
echo "same command again -- every stage above skips itself if its output"
echo "already exists. A partly-extracted embeddings.zarr is discarded and"
echo "re-extracted, since the extractor has no resume."
