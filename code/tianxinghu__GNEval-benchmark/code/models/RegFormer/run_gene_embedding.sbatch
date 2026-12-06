#!/bin/bash
#SBATCH --job-name=rfctx
#SBATCH --partition=encore-gpu
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x.%j.out
#SBATCH --error=logs/%x.%j.err

# Extract RegFormer static gene embeddings (GrnTaskMamba) from a config file.

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
[ -f eval/pert_val.py ] || { echo "submit from the repo root: sbatch <dir>/<script>.sbatch" >&2; exit 1; }
cd models/RegFormer
PYTHON=/projects/compbio/users/thu66/envs/regformer/bin/python
CONFIG=${1:-extract_gene_embedding.toml}

$PYTHON - "$CONFIG" <<'PY'
import sys, warnings
warnings.filterwarnings("ignore")
from downstream_task.regformer_grn import GrnTaskMamba

task = GrnTaskMamba(sys.argv[1])
gene_emb_dict = task.get_gene_expression_embedding()

print("Number of genes:", len(gene_emb_dict))
first_gene = next(iter(gene_emb_dict))
print(first_gene, gene_emb_dict[first_gene].shape)
PY
