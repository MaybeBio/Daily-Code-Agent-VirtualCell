#!/bin/bash
# Multiome annotation aim, full chain for one layer:  bash scripts/slurm/multiome_run.sh [LAYER=7]
# extract (GPU) -> motifs (GPU, optional B4) -> link (CPU) -> checks + report (CPU).
# The chromatin stage (B1-3, D) is layer independent and is only submitted if its outputs are missing.
# Needs results/multiome/ref/hg38/hg38.2bit (UCSC) and results/multiome/ref/jaspar/jaspar2024_core_vert_nr.txt for the motif stage.
set -euo pipefail
cd /home/sgoudarzi/CS294_Final_Project_Interpretability
L=${1:-7}
G=scripts/slurm/gpu.sbatch; C=scripts/slurm/cpu.sbatch
DEP=""
if [ ! -f results/multiome/chromatin/cov.parquet ]; then
  CH=$(sbatch --parsable --job-name=multiome_chromatin $C scripts/07_multiome_chromatin.py); DEP=":$CH"
fi
E1=$(sbatch --parsable --time=1:30:00 --mem=40G --job-name=multiome_extract_L$L $G scripts/07_multiome_extract.py --layer $L)
if [ ! -f results/multiome/chromatin/motif_z.npy ]; then
  M=$(sbatch --parsable --time=1:00:00 --mem=64G --dependency=afterok:$E1 --job-name=multiome_motifs $G scripts/07_multiome_motifs.py --obs results/multiome/L$L/obs.parquet)
  MD=",afterany:$M"
else MD=""; fi
LK=$(sbatch --parsable --time=2:00:00 --mem=64G --dependency=afterok:$E1$DEP$MD --job-name=multiome_link_L$L $C scripts/07_multiome_link.py --layer $L)
K=$(sbatch --parsable --time=0:30:00 --mem=16G --cpus-per-task=4 --dependency=afterok:$LK --job-name=multiome_checks_L$L $C scripts/07_multiome_checks.py --layer $L)
R=$(sbatch --parsable --time=0:20:00 --mem=8G --cpus-per-task=2 --dependency=afterok:$LK --job-name=multiome_report_L$L $C scripts/07_multiome_report.py --layer $L)
echo "extract $E1 link $LK checks $K report $R"
