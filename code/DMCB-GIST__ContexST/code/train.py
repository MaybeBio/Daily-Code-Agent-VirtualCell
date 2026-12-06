import os
import sys
import argparse
import datetime
import random
import time
import warnings
import numpy as np
import torch
import torch.distributed as dist
import torch.multiprocessing as mp
from torch.nn.parallel import DistributedDataParallel as DDP
from torch.utils.data import DataLoader
from tqdm import tqdm
import wandb

warnings.filterwarnings("ignore", category=UserWarning)
mp.set_sharing_strategy("file_system") 

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from utils.model import ContexST
from utils.dataset import SpatialZarrDataset, sparse_collate_fn
from utils.optimizer import get_optimizer


def parse_args():
    parser = argparse.ArgumentParser(description="ContexST Pre-training") 

    # Data
    parser.add_argument("--zarr_dir", type=str, required=True)
    parser.add_argument("--vocab_path", type=str, default="vocab.json")
    parser.add_argument("--gene_emb_path", type=str, default="nicheformer_gene_emb.npy")
    parser.add_argument("--random_gene_emb", action="store_true",
                        help="Randomly initialize gene embeddings instead of loading nicheformer")
    parser.add_argument("--gene_emb_dim", type=int, default=512,
                        help="Embedding dim when --random_gene_emb is set (ignored otherwise)")
    parser.add_argument("--no_rel_pos", action="store_true",
                        help="Ablation: disable relative position embedding") 
    parser.add_argument("--no_rotation", action="store_true",
                        help="Ablation: disable random rotation augmentation on rel_coords")
    parser.add_argument("--no_contrastive_loss", action="store_true",
                        help="Ablation: disable contrastive loss (gene_pred only)")
    parser.add_argument("--no_gene_pred_loss", action="store_true",
                        help="Ablation: disable gene expression prediction loss (contrastive only)")
    parser.add_argument("--n_neighbors", type=int, default=1023)
    parser.add_argument("--cells_per_shard", type=int, default=0)

    # Model
    parser.add_argument("--n_layer", type=int, default=24)
    parser.add_argument("--d_state", type=int, default=64)
    parser.add_argument("--d_conv", type=int, default=4)
    parser.add_argument("--expand", type=int, default=2)
    parser.add_argument("--headdim", type=int, default=64)
    parser.add_argument("--mamba_version", type=str, default="mamba1",
                        choices=["mamba1", "mamba2"])
    parser.add_argument("--neighbor_order", type=str, default="default",
                        choices=["default", "reverse", "random"],
                        help="Neighbor ordering ablation. default: far->near->center "
                             "(as stored); reverse: near->far->center; "
                             "random: shuffle neighbors per-row each forward.")
    parser.add_argument("--proj_hidden", type=int, default=2048)

    # Contrastive
    parser.add_argument("--temperature", type=float, default=0.07)
    parser.add_argument("--learnable_temperature", action="store_true",
                        help="If set, CLIPLoss temperature is a learnable parameter "
                             "(logit_scale).")
    parser.add_argument("--neighbor_drop_rate_1", type=float, default=0.3)
    parser.add_argument("--neighbor_drop_rate_2", type=float, default=0.2)
    parser.add_argument("--gene_drop_rate_1", type=float, default=0.3)
    parser.add_argument("--gene_drop_rate_2", type=float, default=0.2)
    parser.add_argument("--neighbor_gene_drop_rate", type=float, default=0.2)

    # Training
    parser.add_argument("--epochs", type=int, default=2)
    parser.add_argument("--batch_size", type=int, default=64)
    parser.add_argument("--gradient_accumulation_steps", type=int, default=4)
    parser.add_argument("--max_grad_norm", type=float, default=1.0)

    # Optimizer
    parser.add_argument("--optimizer", type=str, default="adamw")
    parser.add_argument("--lr", type=float, default=1e-4)
    parser.add_argument("--weight_decay", type=float, default=0.1)
    parser.add_argument("--warmup_steps", type=int, default=2000,
                        help="Step-wise linear warmup (in optimizer updates)")
    parser.add_argument("--warmup_start_lr", type=float, default=1e-6)

    # System
    parser.add_argument("--device", type=str, default="cuda")
    parser.add_argument("--num_workers", type=int, default=6)
    parser.add_argument("--use_mixed_precision", action="store_true")
    parser.add_argument("--seed", type=int, default=42)

    # Checkpointing
    parser.add_argument("--output_dir", type=str, default="./checkpoints/contexst")
    parser.add_argument("--save_every", type=int, default=1,
                        help="Save a checkpoint every N epochs.")
    parser.add_argument("--save_every_steps", type=int, default=0,
                        help="Save an intermediate checkpoint every N optimizer "
                             "updates (global_step). 0 disables step-based saving.")
    parser.add_argument("--resume", type=str, default=None)

    # DDP
    parser.add_argument("--use_ddp", action="store_true")
    parser.add_argument("--local_rank", type=int, default=-1)

    # Logging
    parser.add_argument("--log_every", type=int, default=1)
    parser.add_argument("--use_wandb", action="store_true")
    parser.add_argument("--wandb_project", type=str, default="ContexST") 
    parser.add_argument("--wandb_run_name", type=str, default="contexst_full")

    return parser.parse_args()


def setup_ddp(args):
    if "RANK" in os.environ and "WORLD_SIZE" in os.environ:
        args.rank = int(os.environ["RANK"]) # process 
        args.world_size = int(os.environ["WORLD_SIZE"]) # total number of GPUs
        args.local_rank = int(os.environ["LOCAL_RANK"]) 
    else:
        args.rank = 0
        args.world_size = 1
        args.local_rank = 0
        args.use_ddp = False
        return args

    dist.init_process_group(
        backend="nccl", # bankend for GPU communication
        init_method="env://",  
        world_size=args.world_size, 
        rank=args.rank,
        timeout=datetime.timedelta(minutes=30), 
    )
    torch.cuda.set_device(args.local_rank) 
    args.device = f"cuda:{args.local_rank}"
    return args


def set_seed(seed, rank=0):
    torch.manual_seed(seed)
    torch.cuda.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    random.seed(seed + rank)
    np.random.seed(seed + rank)
    torch.backends.cudnn.benchmark = True
    os.environ["PYTHONHASHSEED"] = str(seed)


def save_checkpoint(epoch, model, optimizer, scheduler, args, filename="checkpoint.pt"):
    if args.rank != 0:
        return
    os.makedirs(args.output_dir, exist_ok=True)
    filepath = os.path.join(args.output_dir, filename)
    model_state = model.module.state_dict() if isinstance(model, DDP) else model.state_dict()
    checkpoint = {
        "epoch": epoch,
        "model_state_dict": model_state,
        "optimizer_state_dict": optimizer.state_dict(),
        "args": vars(args), # convert Namespace to normal dictionary
    }
    if scheduler is not None:
        checkpoint["scheduler_state_dict"] = scheduler.state_dict()
    torch.save(checkpoint, filepath)
    print(f"Checkpoint saved to {filepath}")


def load_checkpoint(checkpoint_path, model, optimizer, scheduler, args):
    print(f"Loading checkpoint from {checkpoint_path}")
    checkpoint = torch.load(checkpoint_path, map_location=args.device)
    if isinstance(model, DDP):
        model.module.load_state_dict(checkpoint["model_state_dict"])
    else:
        model.load_state_dict(checkpoint["model_state_dict"])
    optimizer.load_state_dict(checkpoint["optimizer_state_dict"])
    if scheduler is not None and "scheduler_state_dict" in checkpoint:
        scheduler.load_state_dict(checkpoint["scheduler_state_dict"])
    start_epoch = checkpoint.get("epoch", 0) + 1
    print(f"Resumed from epoch {start_epoch}")
    return start_epoch


def train_one_epoch(epoch, model, train_loader, optimizer, scheduler, scaler, args,
                    compute_lr_fn, set_lr_fn, global_step=0):
    model.train()
    total_loss = 0.0
    total_contrastive = 0.0
    total_gene = 0.0
    num_updates = 0
    epoch_start = time.time()

    # DDP-safe: use exact per-rank sample quota from dataset
    samples_per_rank = len(train_loader.dataset)

    # Number of full dataloader batches each rank can produce
    full_batches = samples_per_rank // args.batch_size

    # Align to grad accumulation boundary so all ranks execute identical update counts
    updates_per_epoch = full_batches // args.gradient_accumulation_steps
    max_steps = updates_per_epoch * args.gradient_accumulation_steps

    if max_steps <= 0:
        raise RuntimeError(
            f"Not enough data for one optimizer update: "
            f"samples_per_rank={samples_per_rank}, "
            f"batch_size={args.batch_size}, "
            f"grad_accum={args.gradient_accumulation_steps}"
        )

    if args.rank == 0:
        print(
            f"[Epoch {epoch}] samples_per_rank={samples_per_rank:,}, "
            f"full_batches={full_batches:,}, updates={updates_per_epoch:,}, max_steps={max_steps:,}"
        )

    pbar = tqdm(train_loader, desc=f"Epoch {epoch}", total=max_steps) if args.rank == 0 else train_loader

    optimizer.zero_grad(set_to_none=True)
    accum_total = 0.0
    accum_contrastive = 0.0
    accum_gene = 0.0

    for step, batch in enumerate(pbar):
        if step >= max_steps:
            break

        expression = batch["expression"].to(args.device, non_blocking=True)
        target_expr = batch["target_expr"].to(args.device, non_blocking=True)
        gene_indices = batch["gene_indices"].to(args.device, non_blocking=True)
        rel_coords = batch["rel_coords"].to(args.device, non_blocking=True)
        neighbor_mask = batch["neighbor_mask"].to(args.device, non_blocking=True)

        if args.use_mixed_precision:
            with torch.amp.autocast("cuda", dtype=torch.bfloat16):
                losses = model(expression, target_expr, gene_indices, rel_coords, neighbor_mask)
                loss = losses["total"] / args.gradient_accumulation_steps
            scaler.scale(loss).backward()
        else:
            losses = model(expression, target_expr, gene_indices, rel_coords, neighbor_mask)
            loss = losses["total"] / args.gradient_accumulation_steps
            loss.backward()

        accum_total += losses["total"].item() / args.gradient_accumulation_steps
        accum_contrastive += losses["contrastive"].item() / args.gradient_accumulation_steps
        accum_gene += losses["gene_pred"].item() / args.gradient_accumulation_steps

        if (step + 1) % args.gradient_accumulation_steps == 0:
            # update step-wise lr update
            lr = compute_lr_fn(global_step)
            set_lr_fn(optimizer, lr)

            if args.use_mixed_precision:
                scaler.unscale_(optimizer)
                torch.nn.utils.clip_grad_norm_(model.parameters(), args.max_grad_norm)
                scaler.step(optimizer)
                scaler.update()
            else:
                torch.nn.utils.clip_grad_norm_(model.parameters(), args.max_grad_norm)
                optimizer.step()

            optimizer.zero_grad(set_to_none=True)

            total_loss += accum_total
            total_contrastive += accum_contrastive
            total_gene += accum_gene
            num_updates += 1
            global_step += 1

            if args.rank == 0 and num_updates % args.log_every == 0:
                current_lr = optimizer.param_groups[0]["lr"]
                if hasattr(pbar, "set_postfix"):
                    pbar.set_postfix({
                        "loss": f"{accum_total:.4f}",
                        "contrastive": f"{accum_contrastive:.4f}",
                        "gene": f"{accum_gene:.4f}",
                        "lr": f"{current_lr:.2e}",
                    })
                if args.use_wandb:
                    wandb.log({
                        "train/total_loss": accum_total,
                        "train/contrastive_loss": accum_contrastive,
                        "train/gene_pred_loss": accum_gene,
                        "train/lr": current_lr,
                        "train/epoch": epoch,
                    }, step=global_step)

            # Step-based intermediate checkpoint
            if (
                args.save_every_steps > 0
                and global_step % args.save_every_steps == 0
                and args.rank == 0
            ):
                save_checkpoint(
                    epoch, model, optimizer, scheduler, args,
                    filename=f"checkpoint_step_{global_step:07d}.pt",
                )

            accum_total = 0.0
            accum_contrastive = 0.0
            accum_gene = 0.0

    # Ensure all ranks finish epoch loop before any next-epoch work
    if args.use_ddp:
        dist.barrier()

    avg_loss = total_loss / max(num_updates, 1)
    avg_contrastive = total_contrastive / max(num_updates, 1)
    avg_gene = total_gene / max(num_updates, 1)
    epoch_time = time.time() - epoch_start

    if args.use_ddp:
        stats = torch.tensor([avg_loss, avg_contrastive, avg_gene], device=args.device)
        dist.all_reduce(stats, op=dist.ReduceOp.SUM) # return results of every processes
        stats /= args.world_size
        avg_loss, avg_contrastive, avg_gene = stats.tolist()

    return avg_loss, avg_contrastive, avg_gene, epoch_time, global_step


def main():
    args = parse_args()

    if args.use_ddp:
        args = setup_ddp(args)
    else:
        args.rank = 0
        args.world_size = 1
        args.local_rank = 0

    set_seed(args.seed, rank=args.rank)
    device = torch.device(args.device)

    if args.rank == 0:
        print("=" * 60)
        print("ContexST Pre-training")
        print("=" * 60)
        print(f"Device: {args.device}, World Size: {args.world_size}")
        print(
            f"Batch: {args.batch_size} x {args.gradient_accumulation_steps} accum x {args.world_size} GPU "
            f"= {args.batch_size * args.gradient_accumulation_steps * args.world_size}"
        )
        print(f"LR: {args.lr} (constant after {args.warmup_steps} step warmup)")
        print("=" * 60)

    if args.use_wandb and args.rank == 0:
        wandb.login()
        wandb.init(project=args.wandb_project, name=args.wandb_run_name, config=var(args))

    if args.rank == 0:
        print("\nLoading dataset...")

    dataset = SpatialZarrDataset(
        zarr_dir=args.zarr_dir,
        vocab_path=args.vocab_path,
        n_neighbors=args.n_neighbors,
        cells_per_shard=args.cells_per_shard,
        seed=args.seed,
    )

    loader_kwargs = dict(
        dataset=dataset,
        batch_size=args.batch_size,
        num_workers=args.num_workers,
        persistent_workers=True,
        pin_memory=True,
        drop_last=True,
        collate_fn=sparse_collate_fn,
    )
    if args.num_workers > 0:
        loader_kwargs["prefetch_factor"] = 2

    train_loader = DataLoader(**loader_kwargs)

    if args.rank == 0:
        print("\nCreating model...")

    gene_emb_path = None if args.random_gene_emb else args.gene_emb_path
    if args.rank == 0:
        if args.random_gene_emb:
            print(f"Random-init gene embeddings (dim={args.gene_emb_dim})")
        else:
            print(f"Gene embeddings: {gene_emb_path}")

    model = ContexST(
        gene_emb_path=gene_emb_path,
        vocab_path=args.vocab_path,
        n_layer=args.n_layer,
        d_state=args.d_state,
        d_conv=args.d_conv,
        expand=args.expand,
        headdim=args.headdim,
        mamba_version=args.mamba_version,
        proj_hidden=args.proj_hidden,
        temperature=args.temperature,
        learnable_temperature=args.learnable_temperature,
        neighbor_drop_rate_1=args.neighbor_drop_rate_1,
        neighbor_drop_rate_2=args.neighbor_drop_rate_2,
        gene_drop_rate_1=args.gene_drop_rate_1,
        gene_drop_rate_2=args.gene_drop_rate_2,
        neighbor_gene_drop_rate=args.neighbor_gene_drop_rate,
        gene_emb_dim=args.gene_emb_dim,
        use_rel_pos=not args.no_rel_pos,
        neighbor_order=args.neighbor_order,
        use_rotation=not args.no_rotation,
        use_contrastive_loss=not args.no_contrastive_loss,
        use_gene_pred_loss=not args.no_gene_pred_loss,
    ).to(device)

    if args.rank == 0:
        n_params = sum(p.numel() for p in model.parameters())
        print(f"Total params: {n_params:,}")

    if args.use_ddp:
        model = DDP(model, device_ids=[args.local_rank], find_unused_parameters=True)

    optimizer = get_optimizer(
        [p for p in model.parameters() if p.requires_grad],
        {"optimizer": args.optimizer, "lr": args.lr, "weight_decay": args.weight_decay},
    )

    def compute_lr(step):
        if step < args.warmup_steps:
            alpha = step / max(1, args.warmup_steps)
            return args.warmup_start_lr + (args.lr - args.warmup_start_lr) * alpha
        return args.lr

    def set_lr(opt, lr):
        for pg in opt.param_groups:
            pg["lr"] = lr

    scheduler = None

    scaler = torch.amp.GradScaler if args.use_mixed_precision else None

    start_epoch = 1
    global_step = 0
    if args.resume:
        start_epoch = load_checkpoint(args.resume, model, optimizer, scheduler, args)

    if args.rank == 0:
        print("\nStarting training...\n")

    for epoch in range(start_epoch, args.epochs + 1):
        dataset.set_epoch(epoch)

        avg_loss, avg_contrastive, avg_gene, epoch_time, global_step = train_one_epoch(
            epoch, model, train_loader, optimizer, scheduler, scaler, args,
            compute_lr, set_lr, global_step
        )

        if args.rank == 0:
            print(
                f"Epoch {epoch}/{args.epochs} — loss: {avg_loss:.4f} "
                f"(contrastive: {avg_contrastive:.4f}, gene: {avg_gene:.4f}) — {epoch_time:.1f}s"
            )
            if args.use_wandb:
                wandb.log({
                    "epoch/total_loss": avg_loss,
                    "epoch/contrastive_loss": avg_contrastive,
                    "epoch/gene_pred_loss": avg_gene,
                    "epoch/time": epoch_time,
                    "epoch/number": epoch,
                })

        if epoch % args.save_every == 0:
            save_checkpoint(
                epoch,
                model,
                optimizer,
                scheduler,
                args,
                filename=f"checkpoint_epoch_{epoch}.pt",
            )

    save_checkpoint(args.epochs, model, optimizer, scheduler, args, filename="checkpoint_final.pt")

    if args.rank == 0:
        print("\nTraining completed!")

    if args.use_wandb and args.rank == 0:
        wandb.finish()

    if args.use_ddp:
        dist.destroy_process_group()


if __name__ == "__main__":
    main()
