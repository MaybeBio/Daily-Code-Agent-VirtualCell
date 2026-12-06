conda activate contexst_env

# Set tokens
#export WANDB_API_KEY=insert your API

# Paths
DATA_DIR="./pt_dataset/st_vocab_filter"
VOCAB_PATH="./vocab.json"
GENE_EMB_PATH="./nicheformer_gene_emb.npy"
OUTPUT_DIR="./checkpoints/ContexST_full"

# Training configuration
BATCH_SIZE=64
GRAD_ACCUM=4
EPOCHS=3
NUM_GPUS=8
SEED=42

echo "=================================="
echo "ContexST Pre-training"
echo "=================================="
echo "Data: st_vocab_filter"
echo "Model: Mamba1 (24 layers, d_state=64)"
echo "Loss: contrastive + gene-prediction (both ON)"
echo "neighbor_drop 0.3/0.2, gene_drop 0.3/0.2, neighbor_gene_drop 0.2"
echo "LR: 1e-4 with 2000 step warmup (step-wise, then constant)"
echo "GPUs: $NUM_GPUS"
echo "Effective Batch Size: $((BATCH_SIZE * GRAD_ACCUM * NUM_GPUS))"
echo "=================================="

# Run training with DDP
ZARR_DIR="./pt_dataset/st_vocab_filter_zarr_full"
torchrun --nproc_per_node=$NUM_GPUS train.py \
    --zarr_dir $ZARR_DIR \
    --vocab_path $VOCAB_PATH \
    --gene_emb_path $GENE_EMB_PATH \
    --n_neighbors 1023 \
    --cells_per_shard 0 \
    --n_layer 24 \
    --d_state 64 \
    --expand 2 \
    --headdim 64 \
    --d_conv 4 \
    --mamba_version mamba1 \
    --proj_hidden 2048 \
    --temperature 0.07 \
    --neighbor_drop_rate_1 0.3 \
    --neighbor_drop_rate_2 0.2 \
    --gene_drop_rate_1 0.3 \
    --gene_drop_rate_2 0.2 \
    --neighbor_gene_drop_rate 0.2 \
    --batch_size $BATCH_SIZE \
    --gradient_accumulation_steps $GRAD_ACCUM \
    --epochs $EPOCHS \
    --optimizer adamw \
    --lr 1e-4 \
    --weight_decay 0.1 \
    --warmup_steps 2000 \
    --max_grad_norm 1.0 \
    --num_workers 6 \
    --use_mixed_precision \
    --seed $SEED \
    --use_ddp \
    --output_dir $OUTPUT_DIR \
    --save_every 1 \
    --use_wandb \
    --random_gene_emb \
    --gene_emb_dim 512 \
    --wandb_project ContexST \
    --wandb_run_name "contexst_full"
