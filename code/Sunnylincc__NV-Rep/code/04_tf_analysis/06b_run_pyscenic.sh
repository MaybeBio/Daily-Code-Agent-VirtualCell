#!/usr/bin/env bash
# Step 6b (WSL Ubuntu). Install pySCENIC, download mouse motif databases, run SCENIC.
#
# Usage, in the Ubuntu (WSL) terminal:
#     bash 06b_run_pyscenic.sh
#
# Safe to re-run: every step is skipped if its output already exists, so if the
# computer sleeps or the run stops, just run the same command again.
#
# Files (all on the D: drive, nothing is copied elsewhere):
#   data/scenic/rgc_control.loom            input, made by 06a
#   data/scenic/resources/                  TF list, motif databases (~ several GB, downloaded once)
#   data/scenic/adj.tsv                     step 1: TF-gene co-expression (GRNBoost2)
#   data/scenic/regulons.csv                step 2: regulons confirmed by motifs (cisTarget)
#   data/scenic/auc_mtx.csv                 step 3: regulon activity per cell (AUCell)
set -euo pipefail

PROJ=${RGC_TF_ROOT:-$(cd "$(dirname "$0")" && pwd)}
S=$PROJ/data/scenic
R=$S/resources
ENV=$HOME/scenic_env
mkdir -p "$R"

# Leave 2 cores free. ctx loads the motif databases once per worker, so it uses fewer.
NCPU=$(nproc)
W_GRN=$(( NCPU > 3 ? NCPU - 2 : 1 ))
W_CTX=$(( W_GRN > 4 ? 4 : W_GRN ))
echo "CPU cores: $NCPU   GRNBoost2 workers: $W_GRN   cisTarget workers: $W_CTX"

# ------------------------------------------------------------------ 0. environment (once)
# pySCENIC 0.12.1 needs old numpy/pandas, so it gets its own Python 3.10 environment.
if [ ! -x "$ENV/bin/pyscenic" ]; then
  echo "== installing pySCENIC (first time only, ~5 min)"
  command -v curl >/dev/null || sudo apt-get install -y curl
  command -v uv >/dev/null || curl -LsSf https://astral.sh/uv/install.sh | sh
  export PATH="$HOME/.local/bin:$PATH"
  uv python install 3.10
  uv venv -p 3.10 "$ENV"
  uv pip install -p "$ENV/bin/python" "pyscenic==0.12.1" "numpy==1.23.5" "pandas==1.5.3" \
      "numba==0.56.4" "llvmlite==0.39.1" "setuptools<70" loompy
fi
"$ENV/bin/python" -c "import pyscenic; print('pySCENIC', pyscenic.__version__)"

# ------------------------------------------------------------------ 1. resources (once)
DB=https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based
F1=mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
F2=mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
ANN=motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl
cd "$R"
[ -s mm_mgi_tfs.txt ] || wget -q -O mm_mgi_tfs.txt https://raw.githubusercontent.com/aertslab/pySCENIC/master/resources/mm_mgi_tfs.txt
[ -s "$ANN" ] || wget -c -O "$ANN" https://resources.aertslab.org/cistarget/motif2tf/$ANN
[ -s "$F1" ] || wget -c -O "$F1" "$DB/$F1"
[ -s "$F2" ] || wget -c -O "$F2" "$DB/$F2"
ls -lh "$R"

# ------------------------------------------------------------------ 2. GRNBoost2
cd "$S"
if [ ! -s adj.tsv ]; then
  echo "== step 1/3 GRNBoost2 started $(date)  (usually the longest step: one to several hours)"
  "$ENV/bin/arboreto_with_multiprocessing.py" rgc_control.loom "$R/mm_mgi_tfs.txt" \
      --method grnboost2 --output adj.tmp.tsv --num_workers "$W_GRN" --seed 777
  mv adj.tmp.tsv adj.tsv
fi
echo "   adj.tsv: $(wc -l < adj.tsv) TF-gene links"

# ------------------------------------------------------------------ 3. cisTarget (motif pruning)
if [ ! -s regulons.csv ]; then
  echo "== step 2/3 cisTarget started $(date)"
  "$ENV/bin/pyscenic" ctx adj.tsv "$R/$F1" "$R/$F2" \
      --annotations_fname "$R/$ANN" --expression_mtx_fname rgc_control.loom \
      --output regulons.tmp.csv --mask_dropouts --num_workers "$W_CTX"
  mv regulons.tmp.csv regulons.csv
fi

# ------------------------------------------------------------------ 4. AUCell
if [ ! -s auc_mtx.csv ]; then
  echo "== step 3/3 AUCell started $(date)"
  "$ENV/bin/pyscenic" aucell rgc_control.loom regulons.csv --output auc_mtx.tmp.csv \
      --num_workers "$W_CTX" --seed 777
  mv auc_mtx.tmp.csv auc_mtx.csv
fi
echo "== done $(date). Regulons: $(head -1 auc_mtx.csv | tr ',' '\n' | tail -n +2 | wc -l)"
echo "Next (PowerShell, nvrep):  python 06c_scenic_survival.py"
