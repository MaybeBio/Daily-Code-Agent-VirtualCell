#!/bin/bash
# Submit interpret_sae/pathway_analysis.pbs.sh (ORA on every feature) once
# per K562 geneformer run listed in LAYER_DIRS, each as its own CPU job.
#
# A run is skipped if it already has pathway_analysis/ora_top200/annotations.csv
# (written last, so it means the run finished), or if build_gene_sets hasn't
# written its feature_gene_stats.parquet yet.
#
# Run: bash submit_pathway_analysis.pbs.sh

set -euo pipefail

MODEL=geneformer
PBS_INTERPRET_SAE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/k562_essential/pbs/interpret_sae"
ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/k562_essential/${MODEL}"

LAYER_DIRS=(
    "${ROOT}/analysis_v2/layer_6"
    "${ROOT}/analysis_v2/layer_12"
    "${ROOT}/analysis_v2/layer_17"
    "${ROOT}/analysis_v2_scrambled_seed42/layer_17"
    "${ROOT}/analysis_v2_random_init_seed42/layer_17"
)

for LAYER_DIR in "${LAYER_DIRS[@]}"; do
    if [[ -e "${LAYER_DIR}/pathway_analysis/ora_top200/annotations.csv" ]]; then
        echo "${LAYER_DIR} -> skipped, already done"
        continue
    fi
    if [[ ! -e "${LAYER_DIR}/feature_gene_stats.parquet" ]]; then
        echo "${LAYER_DIR} -> skipped, no feature_gene_stats.parquet yet"
        continue
    fi
    JOB=$(qsub -v "MODEL=${MODEL},LAYER_DIR=${LAYER_DIR}" "${PBS_INTERPRET_SAE_DIR}/pathway_analysis.pbs.sh")
    echo "${LAYER_DIR} -> ${JOB}"
done

echo "Monitor with: qstat -u \${USER}"
