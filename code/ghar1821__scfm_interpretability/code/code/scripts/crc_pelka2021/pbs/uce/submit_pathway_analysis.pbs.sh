#!/bin/bash
# Submit interpret_sae/pathway_analysis.pbs.sh (ORA on every feature) once
# per Pelka CRC uce run listed in LAYER_DIRS, each as its own CPU job.
#
# uce/embed.pbs.sh writes UCE's ORA background once per layer
# (background_genes_uce_layer_<N>.csv). Every layer embeds the same genes, so
# the files should be identical. If background_genes_uce.csv does not exist yet,
# this script checks that the layer files match and copies one of them to it.
#
# A run is skipped if it already has pathway_analysis/ora_top200/annotations.csv
# (written last, so it means the run finished), or if build_gene_sets hasn't
# written its feature_gene_stats.parquet yet.
#
# Run: bash submit_pathway_analysis.pbs.sh

set -euo pipefail

MODEL=uce
LAYERS=(11 32)
PBS_INTERPRET_SAE_DIR="/g/data/gz33/beyond_gene_ontology/code/scripts/crc_pelka2021/pbs/interpret_sae"
ROOT="/scratch/gz33/gp1713/beyond_gene_ontology/crc_pelka2021/${MODEL}"
BACKGROUND_DIR="/g/data/gz33/beyond_gene_ontology/output/crc_pelka2021"
BACKGROUND_CSV="${BACKGROUND_DIR}/background_genes_${MODEL}.csv"

# --- ORA background --------------------------------------------------------
# Built once from the per-layer files, which must all exist and be identical.
if [[ ! -e "${BACKGROUND_CSV}" ]]; then
    FIRST_LAYER_CSV="${BACKGROUND_DIR}/background_genes_uce_layer_${LAYERS[0]}.csv"
    for LAYER in "${LAYERS[@]}"; do
        LAYER_CSV="${BACKGROUND_DIR}/background_genes_uce_layer_${LAYER}.csv"
        if ! cmp -s "${FIRST_LAYER_CSV}" "${LAYER_CSV}"; then
            echo "ERROR: ${LAYER_CSV} is missing or differs from ${FIRST_LAYER_CSV}." >&2
            echo "  Every layer should embed the same genes; check the embed jobs before running ORA." >&2
            exit 1
        fi
    done
    cp "${FIRST_LAYER_CSV}" "${BACKGROUND_CSV}"
    echo "Background: layers ${LAYERS[*]} agree -> ${BACKGROUND_CSV}"
fi

# --- ORA, one job per run ----------------------------------------------------
for LAYER in "${LAYERS[@]}"; do
    LAYER_DIR="${ROOT}/analysis_v2/layer_${LAYER}"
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
