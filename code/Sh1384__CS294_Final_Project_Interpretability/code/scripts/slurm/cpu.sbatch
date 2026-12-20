#!/bin/bash
#SBATCH --job-name=scsteer_cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=8:00:00
#SBATCH --output=logs/%x_%j.log
# usage: sbatch --job-name=NAME scripts/slurm/gpu.sbatch scripts/01_extract.py --dataset tcell ...
cd "${SLURM_SUBMIT_DIR:-$PWD}" || exit 1
export PYTHONUNBUFFERED=1 PYTHONPATH=$PWD/src
echo "CMD: $@"
"${SCSTEER_PYTHON:-python}" -u "$@"
rc=$?
echo "EXIT=$rc $(date +%H:%M:%S)"
exit $rc
