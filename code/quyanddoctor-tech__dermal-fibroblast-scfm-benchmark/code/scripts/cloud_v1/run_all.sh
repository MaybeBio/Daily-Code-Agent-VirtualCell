#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# AutoDL Linux 24GB GPU (RTX 4090) 一键顺序运行脚本
# 依次运行：
#   1) scVI (train-only + load_query_data) + LR 6-fold
#   2) scGPT whole-human 6-fold fine-tuning (bf16, top 4 layers + head)
#   3) Geneformer V2-104M 6-fold fine-tuning (bf16, top 4 layers + head)
#   4) 汇总对比总表 outputs/cloud_benchmark_summary.{csv,md}
#
# 用法：
#   chmod +x run_all.sh
#   ./run_all.sh                    # 默认按目录内 data/ 与 models/ 路径运行
#   FORCE_RERUN=1 ./run_all.sh      # 强制覆盖重跑已完成项目
#   GF_FT_MODE=lora ./run_all.sh    # 切换 Geneformer 微调模式 (top_layers|lora|full)
#   SCGPT_FT_MODE=lora ./run_all.sh # 切换 scGPT 微调模式 (top_layers|lora|full)
# ==============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

export PYTHONUNBUFFERED=1
export TOKENIZERS_PARALLELISM=false
export OMP_NUM_THREADS=4

# 默认目录布局（可通过环境变量覆盖）
H5AD="${H5AD:-${SCRIPT_DIR}/data/fib.h5ad}"
SPLITS="${SPLITS:-${SCRIPT_DIR}/splits_gse163973_8class_6fold.json}"
GF_MODEL_DIR="${GF_MODEL_DIR:-${SCRIPT_DIR}/models/Geneformer-V2-104M}"
GF_DICT_DIR="${GF_DICT_DIR:-${SCRIPT_DIR}/models/geneformer_dicts}"
SCGPT_MODEL_DIR="${SCGPT_MODEL_DIR:-${SCRIPT_DIR}/models/scGPT_human}"
OUT_ROOT="${OUT_ROOT:-${SCRIPT_DIR}/outputs}"
LOG_DIR="${OUT_ROOT}/logs"

GF_FT_MODE="${GF_FT_MODE:-top_layers}"
SCGPT_FT_MODE="${SCGPT_FT_MODE:-top_layers}"
FORCE_RERUN="${FORCE_RERUN:-0}"
SEED="${SEED:-42}"

mkdir -p "${OUT_ROOT}" "${LOG_DIR}"

echo "================================================================"
echo " GSE163973 8-Class 6-Fold Cloud Fine-Tuning + scVI Benchmark"
echo " Time   : $(date '+%Y-%m-%d %H:%M:%S')"
echo " Workdir: ${SCRIPT_DIR}"
echo "================================================================"

# 1. GPU 与文件前置自检
echo "[Check 1/2] GPU & Python environment..."
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader || true
python3 -c "import torch, anndata, scvi, transformers, sklearn; print(f'PyTorch={torch.__version__} CUDA={torch.cuda.is_available()} BF16={torch.cuda.is_bf16_supported() if torch.cuda.is_available() else False} scvi={scvi.__version__} transformers={transformers.__version__}')"

echo "[Check 2/2] Required files..."
REQUIRED_FILES=(
  "${H5AD}"
  "${SPLITS}"
  "${GF_MODEL_DIR}/config.json"
  "${GF_MODEL_DIR}/model.safetensors"
  "${GF_DICT_DIR}/token_dictionary_gc104M.pkl"
  "${GF_DICT_DIR}/gene_median_dictionary_gc104M.pkl"
  "${SCGPT_MODEL_DIR}/args.json"
  "${SCGPT_MODEL_DIR}/vocab.json"
  "${SCGPT_MODEL_DIR}/best_model.pt"
  "${SCGPT_MODEL_DIR}/gene_info.csv"
)
for f in "${REQUIRED_FILES[@]}"; do
  if [[ ! -f "${f}" ]]; then
    echo "[ERROR] Missing required file: ${f}" >&2
    exit 1
  fi
done
echo "[OK] All 10 required input/model files verified."

# 2. 任务 1：scVI + LR 6-fold (最快，先跑通出数，约 4-6 分钟)
SCVI_SUMMARY="${OUT_ROOT}/scvi_lr/summary_scvi_lr_6fold.json"
if [[ "${FORCE_RERUN}" == "1" || ! -f "${SCVI_SUMMARY}" ]]; then
  echo ""
  echo ">>> [1/3] Running scVI + LR 6-fold (strict train-only + load_query_data)..."
  python3 run_scvi_lr_6fold.py \
    --h5ad "${H5AD}" \
    --splits_json "${SPLITS}" \
    --out_dir "${OUT_ROOT}/scvi_lr" \
    --n_hvg 2000 \
    --n_latent 30 \
    --max_epochs 200 \
    --query_epochs 100 \
    --batch_size 256 \
    --seed "${SEED}" \
    2>&1 | tee "${LOG_DIR}/01_scvi_lr.log"
else
  echo ">>> [1/3] Skipping scVI + LR (found ${SCVI_SUMMARY}; set FORCE_RERUN=1 to rerun)"
fi

# 3. 任务 2：scGPT whole-human 6-fold fine-tuning (约 8-15 分钟)
SCGPT_SUMMARY="${OUT_ROOT}/scgpt_whole_ft/summary_scgpt_whole_ft_${SCGPT_FT_MODE}.json"
if [[ "${FORCE_RERUN}" == "1" || ! -f "${SCGPT_SUMMARY}" ]]; then
  echo ""
  echo ">>> [2/3] Running scGPT whole-human 6-fold fine-tuning (mode=${SCGPT_FT_MODE})..."
  python3 run_scgpt_finetune.py \
    --h5ad "${H5AD}" \
    --splits_json "${SPLITS}" \
    --model_dir "${SCGPT_MODEL_DIR}" \
    --out_dir "${OUT_ROOT}/scgpt_whole_ft" \
    --ft_mode "${SCGPT_FT_MODE}" \
    --unfreeze_layers 4 \
    --max_seq_len 1200 \
    --batch_size 32 \
    --eval_batch_size 64 \
    --epochs 15 \
    --patience 4 \
    --lr 1e-4 \
    --head_lr 5e-4 \
    --seed "${SEED}" \
    2>&1 | tee "${LOG_DIR}/02_scgpt_ft.log"
else
  echo ">>> [2/3] Skipping scGPT fine-tuning (found ${SCGPT_SUMMARY}; set FORCE_RERUN=1 to rerun)"
fi

# 4. 任务 3：Geneformer V2-104M 6-fold fine-tuning (约 15-25 分钟)
GF_SUMMARY="${OUT_ROOT}/geneformer_v2_ft/summary_geneformer_v2_ft_${GF_FT_MODE}.json"
if [[ "${FORCE_RERUN}" == "1" || ! -f "${GF_SUMMARY}" ]]; then
  echo ""
  echo ">>> [3/3] Running Geneformer V2-104M 6-fold fine-tuning (mode=${GF_FT_MODE})..."
  python3 run_geneformer_v2_finetune.py \
    --h5ad "${H5AD}" \
    --splits_json "${SPLITS}" \
    --model_dir "${GF_MODEL_DIR}" \
    --dict_dir "${GF_DICT_DIR}" \
    --out_dir "${OUT_ROOT}/geneformer_v2_ft" \
    --ft_mode "${GF_FT_MODE}" \
    --unfreeze_layers 4 \
    --max_len 2048 \
    --batch_size 16 \
    --eval_batch_size 32 \
    --grad_accum 2 \
    --epochs 10 \
    --patience 3 \
    --lr 5e-5 \
    --head_lr 3e-4 \
    --seed "${SEED}" \
    2>&1 | tee "${LOG_DIR}/03_geneformer_v2_ft.log"
else
  echo ">>> [3/3] Skipping Geneformer V2 fine-tuning (found ${GF_SUMMARY}; set FORCE_RERUN=1 to rerun)"
fi

# 5. 自动汇总总表
echo ""
echo ">>> [Summary] Aggregating benchmark results..."
python3 summarize_cloud_results.py --outputs_root "${OUT_ROOT}" 2>&1 | tee "${LOG_DIR}/04_summary.log"

echo ""
echo "================================================================"
echo " ALL DONE! Download ${OUT_ROOT}/ back to local workspace."
echo "================================================================"
