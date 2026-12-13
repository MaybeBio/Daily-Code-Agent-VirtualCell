#!/usr/bin/env bash
# verl v0.10.0 | DAPO v3 | 面向去噪 4 细胞系基因扰动训练池（1,849 条高信噪比样本）
# 默认从 498 条 GPT-6.2-Astra 冷启动 SFT 权重出发，支持 1/2/4 卡弹性启动（严守 <=4 卡上限）。

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$ROOT_DIR"

PYTHON_BIN="${PYTHON_BIN:-python3}"
VERL_REPO="${VERL_REPO:-}"
MODEL_PATH="${MODEL_PATH:-$ROOT_DIR/outputs/stage2_sft}"
TRAIN_FILE="${TRAIN_FILE:-$ROOT_DIR/data/rl/train_unified_gene_drug.parquet}"
VAL_FILE="${VAL_FILE:-$ROOT_DIR/data/rl/val_unified_gene120_drug60.parquet}"
REWARD_PATH="${REWARD_PATH:-$ROOT_DIR/training/reward_ripple.py}"

NGPUS_PER_NODE="${NGPUS_PER_NODE:-4}"
if [ "$NGPUS_PER_NODE" -gt 4 ]; then
  echo "ERROR: NGPUS_PER_NODE=$NGPUS_PER_NODE 超过 4 卡配额上限！" >&2
  exit 1
fi

PROJECT_NAME="${PROJECT_NAME:-ripple_dapo}"
EXPERIMENT_NAME="${EXPERIMENT_NAME:-ripple_9b_dapo_$(date +%Y%m%d_%H%M%S)}"
CKPT_DIR="${CKPT_DIR:-$ROOT_DIR/outputs/stage3_dapo/$EXPERIMENT_NAME}"

# SFT 冷启动后响应均值仅 ~786 tok（最大 873），设 MAX_RESPONSE_LENGTH=2048 留足 2.3x 探索余量且吞吐翻倍！
TRAIN_BATCH_SIZE="${TRAIN_BATCH_SIZE:-32}"
PPO_MINI_BATCH_SIZE="${PPO_MINI_BATCH_SIZE:-16}"
ROLLOUT_N="${ROLLOUT_N:-8}"
MAX_PROMPT_LENGTH="${MAX_PROMPT_LENGTH:-2048}"
MAX_RESPONSE_LENGTH="${MAX_RESPONSE_LENGTH:-2048}"
PPO_MAX_TOKEN_LEN_PER_GPU="${PPO_MAX_TOKEN_LEN_PER_GPU:-8192}"
LORA_RANK="${LORA_RANK:-0}"  # 0=全参 FSDP2；>0(如32)=LoRA-DAPO（单卡96GB极速稳态）
ACTOR_LR="${ACTOR_LR:-$( [ "$LORA_RANK" -gt 0 ] && echo 5e-6 || echo 1e-6 )}"
KL_LOSS_COEF="${KL_LOSS_COEF:-0.015}"
FILTER_GROUPS_ENABLE="${FILTER_GROUPS_ENABLE:-True}"
ROLLOUT_GPU_MEM_UTIL="${ROLLOUT_GPU_MEM_UTIL:-0.45}"
OFFLOAD_PARAMS="${OFFLOAD_PARAMS:-False}"
TOTAL_EPOCHS="${TOTAL_EPOCHS:-2}"
TOTAL_TRAINING_STEPS="${TOTAL_TRAINING_STEPS:-0}"
SAVE_FREQ="${SAVE_FREQ:-20}"
TEST_FREQ="${TEST_FREQ:-10}"
VAL_BEFORE_TRAIN="${VAL_BEFORE_TRAIN:-True}"
LOGGER="${LOGGER:-['console']}"

export PYTHONPATH="${VERL_REPO:+${VERL_REPO}:}${ROOT_DIR}${PYTHONPATH:+:$PYTHONPATH}"
export DEG_V2_GENE_FREQ_FILE="${DEG_V2_GENE_FREQ_FILE:-$ROOT_DIR/data/metadata/v3_gene_freq_clean.json}"
export DEG_V3_DRUG_FREQ_FILE="${DEG_V3_DRUG_FREQ_FILE:-$ROOT_DIR/data/metadata/v3_drug_gene_freq_clean.json}"
export HGNC_GENE_FILE="${HGNC_GENE_FILE:-$ROOT_DIR/data/metadata/gene_with_protein_product.txt}"
export VLLM_USE_FLASHINFER_SAMPLER=0
export NCCL_DEBUG="${NCCL_DEBUG:-WARN}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export RAY_NUM_CPUS="${RAY_NUM_CPUS:-16}"

mkdir -p "$CKPT_DIR"

if [ -z "${USE_REMOVE_PADDING:-}" ]; then
  if "$PYTHON_BIN" -c "import flash_attn" >/dev/null 2>&1; then
    USE_REMOVE_PADDING=True
    ATTN_IMPL="flash_attention_2"
  else
    USE_REMOVE_PADDING=False
    ATTN_IMPL="sdpa"
  fi
else
  ATTN_IMPL="${ATTN_IMPL:-sdpa}"
fi

EXTRA_ARGS=()
if [ "$TOTAL_TRAINING_STEPS" -gt 0 ]; then
  EXTRA_ARGS+=("trainer.total_training_steps=$TOTAL_TRAINING_STEPS")
fi
if [ "$LORA_RANK" -gt 0 ]; then
  EXTRA_ARGS+=(
    "actor_rollout_ref.model.lora_rank=$LORA_RANK"
    "actor_rollout_ref.model.lora_alpha=$((LORA_RANK * 2))"
    "actor_rollout_ref.model.target_modules=all-linear"
  )
fi
if [ "$USE_REMOVE_PADDING" = "False" ]; then
  MB="${MICRO_BSZ:-1}"
  EXTRA_ARGS+=("+actor_rollout_ref.model.override_config.attn_implementation=$ATTN_IMPL")
  EXTRA_ARGS+=("actor_rollout_ref.actor.use_dynamic_bsz=False")
  EXTRA_ARGS+=("actor_rollout_ref.actor.ppo_micro_batch_size_per_gpu=$MB")
  EXTRA_ARGS+=("actor_rollout_ref.ref.log_prob_use_dynamic_bsz=False")
  EXTRA_ARGS+=("actor_rollout_ref.ref.log_prob_micro_batch_size_per_gpu=$MB")
  EXTRA_ARGS+=("actor_rollout_ref.rollout.log_prob_use_dynamic_bsz=False")
  EXTRA_ARGS+=("actor_rollout_ref.rollout.log_prob_micro_batch_size_per_gpu=$MB")
fi
EXTRA_ARGS+=("actor_rollout_ref.actor.checkpoint.save_contents=${SAVE_CONTENTS:-[hf_model]}")

"$PYTHON_BIN" -m verl.trainer.main_ppo \
  algorithm.adv_estimator=grpo \
  algorithm.norm_adv_by_std_in_grpo=True \
  algorithm.use_kl_in_reward=False \
  algorithm.filter_groups.enable="$FILTER_GROUPS_ENABLE" \
  algorithm.filter_groups.metric=reward \
  data.train_files="['$TRAIN_FILE']" \
  data.val_files="['$VAL_FILE']" \
  data.train_batch_size="$TRAIN_BATCH_SIZE" \
  data.max_prompt_length="$MAX_PROMPT_LENGTH" \
  data.max_response_length="$MAX_RESPONSE_LENGTH" \
  data.filter_overlong_prompts=True \
  data.truncation='error' \
  actor_rollout_ref.model.path="$MODEL_PATH" \
  actor_rollout_ref.model.use_remove_padding="$USE_REMOVE_PADDING" \
  actor_rollout_ref.model.enable_gradient_checkpointing=True \
  actor_rollout_ref.model.fused_kernel_options.impl_backend="${FUSED_KERNEL_BACKEND:-triton}" \
  actor_rollout_ref.actor.strategy=fsdp2 \
  actor_rollout_ref.actor.optim.lr="$ACTOR_LR" \
  actor_rollout_ref.actor.optim.lr_warmup_steps_ratio=0.05 \
  actor_rollout_ref.actor.optim.lr_scheduler_type=cosine \
  actor_rollout_ref.actor.ppo_mini_batch_size="$PPO_MINI_BATCH_SIZE" \
  actor_rollout_ref.actor.use_dynamic_bsz=True \
  actor_rollout_ref.actor.ppo_max_token_len_per_gpu="$PPO_MAX_TOKEN_LEN_PER_GPU" \
  actor_rollout_ref.actor.loss_agg_mode=token-mean \
  actor_rollout_ref.actor.clip_ratio_low=0.2 \
  actor_rollout_ref.actor.clip_ratio_high=0.28 \
  actor_rollout_ref.actor.clip_ratio_c=10.0 \
  actor_rollout_ref.actor.use_kl_loss=True \
  actor_rollout_ref.actor.kl_loss_coef="$KL_LOSS_COEF" \
  actor_rollout_ref.actor.kl_loss_type=low_var_kl \
  actor_rollout_ref.actor.entropy_coeff=0.0 \
  actor_rollout_ref.actor.fsdp_config.param_offload="$OFFLOAD_PARAMS" \
  actor_rollout_ref.actor.fsdp_config.optimizer_offload="$OFFLOAD_PARAMS" \
  actor_rollout_ref.ref.strategy=fsdp2 \
  actor_rollout_ref.ref.fsdp_config.param_offload=True \
  actor_rollout_ref.ref.log_prob_use_dynamic_bsz=True \
  actor_rollout_ref.ref.log_prob_max_token_len_per_gpu="$PPO_MAX_TOKEN_LEN_PER_GPU" \
  actor_rollout_ref.rollout.name=vllm \
  actor_rollout_ref.rollout.tensor_model_parallel_size=1 \
  actor_rollout_ref.rollout.gpu_memory_utilization="$ROLLOUT_GPU_MEM_UTIL" \
  actor_rollout_ref.rollout.n="$ROLLOUT_N" \
  actor_rollout_ref.rollout.max_model_len="$((MAX_PROMPT_LENGTH + MAX_RESPONSE_LENGTH))" \
  actor_rollout_ref.rollout.max_num_seqs=64 \
  actor_rollout_ref.rollout.enable_chunked_prefill=True \
  actor_rollout_ref.rollout.max_num_batched_tokens=16384 \
  +actor_rollout_ref.rollout.engine_kwargs.vllm.gdn_prefill_backend=triton \
  actor_rollout_ref.rollout.temperature=1.0 \
  actor_rollout_ref.rollout.top_p=0.95 \
  actor_rollout_ref.rollout.log_prob_use_dynamic_bsz=True \
  actor_rollout_ref.rollout.log_prob_max_token_len_per_gpu="$PPO_MAX_TOKEN_LEN_PER_GPU" \
  actor_rollout_ref.rollout.val_kwargs.n=1 \
  actor_rollout_ref.rollout.val_kwargs.temperature=0.6 \
  actor_rollout_ref.rollout.val_kwargs.top_p=0.95 \
  reward.custom_reward_function.path="$REWARD_PATH" \
  reward.custom_reward_function.name=compute_score \
  reward.num_workers=8 \
  trainer.critic_warmup=0 \
  trainer.logger="$LOGGER" \
  trainer.project_name="$PROJECT_NAME" \
  trainer.experiment_name="$EXPERIMENT_NAME" \
  trainer.default_local_dir="$CKPT_DIR" \
  trainer.n_gpus_per_node="$NGPUS_PER_NODE" \
  trainer.nnodes=1 \
  trainer.val_before_train="$VAL_BEFORE_TRAIN" \
  trainer.save_freq="$SAVE_FREQ" \
  trainer.max_actor_ckpt_to_keep="${MAX_CKPT_KEEP:-2}" \
  trainer.test_freq="$TEST_FREQ" \
  trainer.total_epochs="$TOTAL_EPOCHS" \
  ray_kwargs.ray_init.num_cpus="$RAY_NUM_CPUS" \
  "${EXTRA_ARGS[@]}" \
  "$@"
