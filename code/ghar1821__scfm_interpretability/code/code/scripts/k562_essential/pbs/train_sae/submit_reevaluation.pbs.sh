#!/bin/bash
# Re-run the SAE evaluation (eval_sae.pbs.sh) for every model and layer of K562.
# Run on a Gadi login node:
#   ./submit_reevaluation.pbs.sh                       # every layer the analysis uses
#   ./submit_reevaluation.pbs.sh uce:32 geneformer:17  # only these
#
# For each model:layer it
#   1. checks the layer's embeddings store and trained SAE are both still on
#      scratch, and skips the layer if not;
#   2. renames an existing eval_results/layer_<N>.json to layer_<N>_first1pct.json,
#      so the earlier result is kept;
#   3. submits eval_sae.pbs.sh for it.
# Real (pretrained) runs only.

set -euo pipefail

PBS_TRAIN_SAE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/k562_essential/pbs/train_sae"
SCRATCH_ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/k562_essential"

# Every layer carried through the analysis, per model.
DEFAULT_RUNS=(geneformer:6 geneformer:12 geneformer:17 scgpt:4 scgpt:8 scgpt:11 uce:11 uce:22 uce:32)
RUNS=("${@:-${DEFAULT_RUNS[@]}}")

for RUN in "${RUNS[@]}"; do
    MODEL="${RUN%%:*}"
    LAYER="${RUN##*:}"
    MODEL_ROOT="${SCRATCH_ROOT}/${MODEL}"
    ZARR_STORE="${MODEL_ROOT}/token_embds/layer_${LAYER}/embeddings.zarr"
    AE_CHECKPOINT="${MODEL_ROOT}/sae_models/${MODEL}_layer_${LAYER}/trainer_0/ae.pt"
    EVAL_RESULT="${MODEL_ROOT}/eval_results/layer_${LAYER}.json"

    if [[ ! -d "${ZARR_STORE}" ]]; then
        echo "  ${MODEL} layer ${LAYER}: skipped, no embeddings store at ${ZARR_STORE}"
        continue
    fi
    if [[ ! -e "${AE_CHECKPOINT}" ]]; then
        echo "  ${MODEL} layer ${LAYER}: skipped, no trained SAE at ${AE_CHECKPOINT}"
        continue
    fi

    if [[ -e "${EVAL_RESULT}" ]]; then
        mv "${EVAL_RESULT}" "${EVAL_RESULT%.json}_first1pct.json"
        echo "  ${MODEL} layer ${LAYER}: old result kept as $(basename "${EVAL_RESULT%.json}_first1pct.json")"
    fi

    JOB=$(qsub -v MODEL="${MODEL}",LAYER="${LAYER}" "${PBS_TRAIN_SAE_DIR}/eval_sae.pbs.sh")
    echo "  ${MODEL} layer ${LAYER}: submitted ${JOB}"
done

echo ""
echo "Results: ${SCRATCH_ROOT}/<model>/eval_results/layer_<N>.json"
echo "Monitor with: qstat -u \${USER}"
