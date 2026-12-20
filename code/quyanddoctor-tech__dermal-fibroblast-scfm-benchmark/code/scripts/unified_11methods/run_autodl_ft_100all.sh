#!/usr/bin/env bash
# Paper A supplementary: finish the 4-corner FT grid by running only (100, all), 3 seeds x 5 folds.
# Copy the local new_plan/out_ft_corners (45 rows at the time of writing) to the same path on AutoDL,
# then run this script from the project root. --resume keeps the 45 completed rows.
set -euo pipefail

DATA="${DATA:-bioinfo/geo/gse195452/gse195452_fib_raw.h5ad}"
SPLITS="${SPLITS:-bioinfo/geo/gse195452/splits_gse195452_5fold.json}"
MODEL="${MODEL:-bioinfo/models/geneformer/Geneformer-V2-104M}"
TOKEN_DICT="${TOKEN_DICT:-bioinfo/cloud_finetune_bundle_v3/data/token_dictionary_gc104M.pkl}"
OUT="${OUT:-new_plan/out_ft_corners}"

ROWS=$(python3 -c "import pandas as pd; print(len(pd.read_csv('$OUT/metrics_folds.csv')))")
echo "[FT100all] existing rows: $ROWS (expected 45 after local three corners)"
if [ "$ROWS" -lt 45 ]; then
  echo "[FT100all][ERROR] need the 45-row local out_ft_corners first"; exit 1
fi

python3 new_plan/exp_ft_corners.py \
  --data "$DATA" \
  --splits "$SPLITS" \
  --model_dir "$MODEL" \
  --token_dict "$TOKEN_DICT" \
  --n-list 100 --k-list all \
  --seeds 42,2026,2027 \
  --conditions 100:all \
  --resume \
  --epochs 6 --patience 2 --batch 8 --max_len 1024 --n_train_layers 2 \
  --out "$OUT"

python3 -c "import pandas as pd; f=pd.read_csv('$OUT/metrics_folds.csv'); print('[FT100all] rows after:', len(f)); print(f.groupby(['n_donor','k','seed']).size().to_string())"
