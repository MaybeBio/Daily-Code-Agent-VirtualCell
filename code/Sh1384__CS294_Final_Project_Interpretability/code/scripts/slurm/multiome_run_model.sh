#!/bin/bash
# Multiome annotation for a non-scGPT model:  bash scripts/slurm/multiome_run_model.sh MODEL RUN LAYER MAX_LEN BS
#   bash scripts/slurm/multiome_run_model.sh geneformer       tcell_geneformer       8  2048 32
#   bash scripts/slurm/multiome_run_model.sh transcriptformer tcell_transcriptformer 7  2047 16
#   bash scripts/slurm/multiome_run_model.sh uce              tcell_uce              16 1536 48
# extract (GPU; same nuclei as results/multiome/L7/obs.parquet) -> link (CPU) -> checks + report (CPU).
# Outputs: results/multiome/<RUN>_L<LAYER>/ ; chromatin + motif scores are reused from results/multiome/chromatin/.
set -euo pipefail
cd /home/sgoudarzi/CS294_Final_Project_Interpretability
MODEL=$1; RUN=$2; L=$3; ML=$4; BS=$5
G=scripts/slurm/gpu.sbatch; C=scripts/slurm/cpu.sbatch
X="--exclude=GPUCACE,GPUCA6E"
for f in results/multiome/chromatin/cov.parquet results/multiome/chromatin/motif_z.npy results/multiome/L7/obs.parquet; do
  [ -f $f ] || { echo "missing $f (run scripts/slurm/multiome_run.sh 7 first)"; exit 1; }
done
E1=$(sbatch --parsable $X --time=3:00:00 --mem=48G --job-name=mo_extract_$MODEL $G scripts/07_multiome_extract.py \
     --model $MODEL --run $RUN --layer $L --max_len $ML --bs $BS --obs_from results/multiome/L7/obs.parquet)
LK=$(sbatch --parsable $X --time=2:00:00 --mem=64G --dependency=afterok:$E1 --job-name=mo_link_$MODEL $C scripts/07_multiome_link.py --run $RUN --layer $L)
K=$(sbatch --parsable $X --time=0:30:00 --mem=16G --cpus-per-task=4 --dependency=afterok:$LK --job-name=mo_checks_$MODEL $C scripts/07_multiome_checks.py --run $RUN --layer $L)
R=$(sbatch --parsable $X --time=0:20:00 --mem=8G --cpus-per-task=2 --dependency=afterok:$LK --job-name=mo_report_$MODEL $C scripts/07_multiome_report.py --run $RUN --layer $L)
echo "$MODEL extract $E1 link $LK checks $K report $R"
