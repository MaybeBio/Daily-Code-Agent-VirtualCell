"""Training, evaluation, checkpointing, and K-fold benchmark orchestration for MARF."""

from __future__ import annotations

from datetime import datetime
import json
from pathlib import Path
import random
from typing import Any, Dict, List, Optional, Sequence
import numpy as np
import torch
from torch.utils.data import DataLoader

from .bridge import MARF
from .config import ExperimentConfig
from .data import (
    SlideCollectionDataset,
    TissueSlide,
    collate_slides,
    discover_cohort_splits,
    load_hest_slide,
)
from .metrics import (
    aggregate_kfold_metrics,
    compute_expression_metrics,
    compute_mechanistic_metrics,
)


def seed_everything(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def resolve_device(device_spec: str) -> torch.device:
    if device_spec.startswith("cuda") and not torch.cuda.is_available():
        return torch.device("cpu")
    return torch.device(device_spec)


def timestamp_tag() -> str:
    return datetime.now().strftime("%Y%m%d_%H%M%S")


def save_checkpoint(
    path: Path,
    model: MARF,
    cfg: ExperimentConfig,
    epoch: int,
    best_pcc: float,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "model_state_dict": model.state_dict(),
        "config": cfg.to_dict(),
        "epoch": epoch,
        "best_pcc": float(best_pcc),
    }
    torch.save(payload, path)


def load_checkpoint(
    path: str | Path,
    device: torch.device | str = "cpu",
) -> tuple[MARF, ExperimentConfig, Dict[str, Any]]:
    raw = torch.load(path, map_location=device, weights_only=False)
    if isinstance(raw, dict) and "model_state_dict" in raw and "config" in raw:
        cfg = ExperimentConfig.from_dict(raw["config"])
        model = MARF(cfg.model, cfg.flow, cfg.loss).to(device)
        model.load_state_dict(raw["model_state_dict"])
        meta = {k: v for k, v in raw.items() if k not in {"model_state_dict", "config"}}
        return model, cfg, meta
    raise ValueError(
        f"Checkpoint {path} does not contain expected keys ('model_state_dict', 'config')."
    )


@torch.no_grad()
def evaluate_slides(
    model: MARF,
    eval_slides: Sequence[TissueSlide],
    device: torch.device,
    num_steps: int = 5,
    solver: str = "euler",
    num_samples: int = 1,
    compute_mechanistic: bool = False,
) -> Dict[str, Any]:
    """Run whole-slide inference on a list of held-out slides and compute metrics."""
    model.eval()
    results: Dict[str, Any] = {}
    all_preds, all_targets, all_anchors = [], [], []
    mech_records: List[Dict[str, float]] = []

    for slide in eval_slides:
        batch = collate_slides([slide]).to(device)
        gen = model.generate(
            visual=batch.visual,
            coords=batch.coords,
            spot_mask=batch.spot_mask,
            num_steps=num_steps,
            solver=solver,
            num_samples=num_samples,
        )

        pred_np = gen.mean[0, : slide.num_spots].cpu().numpy()
        std_np = gen.std[0, : slide.num_spots].cpu().numpy()
        gt_np = slide.expression.numpy()
        coords_np = slide.coords.numpy()
        vis_np = slide.visual.numpy()

        slide_metrics = compute_expression_metrics(pred_np, gt_np, slide.gene_names)

        if gen.anchor is not None:
            anc_np = gen.anchor[0, : slide.num_spots].cpu().numpy()
            anc_metrics = compute_expression_metrics(anc_np, gt_np, slide.gene_names)
            slide_metrics["anchor_pearson_mean"] = anc_metrics["pearson_mean"]
            all_anchors.append(anc_np)

        if compute_mechanistic:
            mech = compute_mechanistic_metrics(
                preds=pred_np,
                targets=gt_np,
                coords=coords_np,
                visual=vis_np,
                std_preds=std_np if num_samples > 1 else None,
            )
            slide_metrics.update(mech)
            mech_records.append(mech)

        results[slide.name] = slide_metrics
        all_preds.append(pred_np)
        all_targets.append(gt_np)

    cat_preds = np.concatenate(all_preds, axis=0)
    cat_targets = np.concatenate(all_targets, axis=0)
    pooled = compute_expression_metrics(cat_preds, cat_targets, eval_slides[0].gene_names)

    if all_anchors:
        cat_anc = np.concatenate(all_anchors, axis=0)
        pooled["anchor_pearson_mean"] = compute_expression_metrics(
            cat_anc, cat_targets, eval_slides[0].gene_names
        )["pearson_mean"]

    if compute_mechanistic and mech_records:
        for key in mech_records[0].keys():
            vals = [m[key] for m in mech_records if np.isfinite(m[key])]
            pooled[key] = float(np.mean(vals)) if vals else float("nan")

    results["all"] = pooled
    return results


def train_single_fold(
    cfg: ExperimentConfig,
    cohort: str,
    fold_idx: int,
    train_slides: Sequence[TissueSlide],
    eval_slides: Sequence[TissueSlide],
    fold_dir: Path,
    verbose: bool = True,
) -> Dict[str, Any]:
    """Train MARF on one cross-validation fold and run full multi-budget evaluation."""
    device = resolve_device(cfg.train.device)
    fold_dir.mkdir(parents=True, exist_ok=True)
    ckpt_path = fold_dir / "checkpoints" / "best.pt"

    train_dataset = SlideCollectionDataset(
        slides=train_slides,
        crop_schedule=cfg.data.crop_distribution,
        crops_per_slide=cfg.data.crops_per_slide,
    )
    train_loader = DataLoader(
        train_dataset,
        batch_size=cfg.train.batch_size,
        shuffle=True,
        collate_fn=collate_slides,
        num_workers=cfg.data.num_workers,
    )

    model = MARF(cfg.model, cfg.flow, cfg.loss).to(device)
    optimizer = torch.optim.AdamW(
        model.parameters(),
        lr=cfg.train.lr,
        weight_decay=cfg.train.weight_decay,
    )
    scheduler = (
        torch.optim.lr_scheduler.CosineAnnealingLR(
            optimizer, T_max=cfg.train.epochs, eta_min=cfg.train.lr * 0.05
        )
        if cfg.train.use_cosine_lr
        else None
    )

    best_pcc = -float("inf")
    stale_evals = 0

    for epoch in range(1, cfg.train.epochs + 1):
        model.train()
        running = {"loss_total": 0.0, "loss_fm": 0.0, "loss_anchor": 0.0, "loss_pcc": 0.0, "loss_grad": 0.0}
        for batch in train_loader:
            batch = batch.to(device)
            _, loss, stats = model.compute_training_loss(
                visual=batch.visual,
                coords=batch.coords,
                expression=batch.expression,
                spot_mask=batch.spot_mask,
            )
            optimizer.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), cfg.train.clip_grad_norm)
            optimizer.step()
            for key, val in stats.items():
                running[key] += val

        if scheduler is not None:
            scheduler.step()

        denom = max(len(train_loader), 1)
        avg = {k: v / denom for k, v in running.items()}

        if epoch % cfg.train.eval_interval == 0 or epoch == cfg.train.epochs:
            val_out = evaluate_slides(
                model=model,
                eval_slides=eval_slides,
                device=device,
                num_steps=cfg.flow.sample_steps,
                solver=cfg.flow.eval_solver,
                num_samples=cfg.flow.eval_samples,
                compute_mechanistic=False,
            )
            cur_pcc = val_out["all"]["pearson_mean"]
            anc_pcc = val_out["all"].get("anchor_pearson_mean", float("nan"))

            if verbose and (epoch == 1 or epoch % 10 == 0 or cur_pcc > best_pcc):
                print(
                    f"[{cohort} fold {fold_idx}] ep={epoch:03d} "
                    f"loss={avg['loss_total']:.4f} (fm={avg['loss_fm']:.4f}, anc={avg['loss_anchor']:.4f}, "
                    f"pcc={avg['loss_pcc']:.4f}, grad={avg['loss_grad']:.4f}) | "
                    f"val_pcc={cur_pcc:.4f} (anc={anc_pcc:.4f})",
                    flush=True,
                )

            if cur_pcc > best_pcc:
                best_pcc = cur_pcc
                stale_evals = 0
                save_checkpoint(ckpt_path, model, cfg, epoch=epoch, best_pcc=best_pcc)
            else:
                stale_evals += 1
                if stale_evals >= cfg.train.patience:
                    if verbose:
                        print(f"[{cohort} fold {fold_idx}] Early stopping at epoch {epoch}", flush=True)
                    break

    if ckpt_path.is_file():
        model, _, _ = load_checkpoint(ckpt_path, device=device)

    final_res = evaluate_slides(
        model=model,
        eval_slides=eval_slides,
        device=device,
        num_steps=cfg.flow.sample_steps,
        solver=cfg.flow.eval_solver,
        num_samples=max(cfg.flow.eval_samples, cfg.train.final_eval_samples),
        compute_mechanistic=True,
    )
    euler1 = evaluate_slides(
        model=model,
        eval_slides=eval_slides,
        device=device,
        num_steps=cfg.flow.sample_steps,
        solver="euler",
        num_samples=1,
        compute_mechanistic=False,
    )
    nfe1 = evaluate_slides(
        model=model,
        eval_slides=eval_slides,
        device=device,
        num_steps=1,
        solver="euler",
        num_samples=1,
        compute_mechanistic=False,
    )

    final_res["all"]["euler_1sample_pcc"] = euler1["all"]["pearson_mean"]
    final_res["all"]["nfe1_pcc"] = nfe1["all"]["pearson_mean"]
    final_res["all"]["delta_ode_pcc"] = final_res["all"]["pearson_mean"] - nfe1["all"]["pearson_mean"]
    final_res["all"]["best_val_pcc"] = float(best_pcc)

    for split_name, payload in final_res.items():
        with open(fold_dir / f"{split_name}_results.json", "w", encoding="utf-8") as fh:
            json.dump(payload, fh, sort_keys=True, indent=2)

    if verbose:
        summary = final_res["all"]
        print(
            f"[{cohort} fold {fold_idx}] FINAL pcc={summary['pearson_mean']:.4f} "
            f"| euler1={summary['euler_1sample_pcc']:.4f} "
            f"| nfe1={summary['nfe1_pcc']:.4f} "
            f"| dODE={summary['delta_ode_pcc']:+.4f} "
            f"| bnd={summary.get('boundary_pcc', float('nan')):.4f} "
            f"| coexp={summary.get('gene_coexp_corr', float('nan')):.4f} "
            f"| moran_mae={summary.get('morans_i_mae', float('nan')):.4f}",
            flush=True,
        )

    return final_res["all"]


def run_cohort_kfold(
    cfg: ExperimentConfig,
    cohort: str,
    cohort_dir: Path,
) -> Dict[str, Any]:
    """Run all official HEST-1k K-fold splits for one cancer cohort."""
    cohort_dir.mkdir(parents=True, exist_ok=True)
    with open(cohort_dir / "config.json", "w", encoding="utf-8") as fh:
        json.dump(cfg.to_dict(), fh, sort_keys=True, indent=2)

    folds = discover_cohort_splits(cfg.data.source_root, cohort)
    fold_summaries: List[Dict[str, Any]] = []

    for fold_idx, train_ids, test_ids in folds:
        fold_dir = cohort_dir / f"fold_{fold_idx}"
        done_file = fold_dir / "all_results.json"

        if cfg.train.resume_dir and done_file.is_file():
            print(f"[{cohort} fold {fold_idx}] Resuming from cached results: {done_file}", flush=True)
            with open(done_file, "r", encoding="utf-8") as fh:
                fold_summaries.append(json.load(fh))
            continue

        print(f"=== Cohort {cohort} | Fold {fold_idx} (train={len(train_ids)}, test={len(test_ids)}) ===", flush=True)
        train_slides = [load_hest_slide(sid, cohort, cfg.data) for sid in train_ids]
        eval_slides = [load_hest_slide(sid, cohort, cfg.data) for sid in test_ids]
        fold_res = train_single_fold(cfg, cohort, fold_idx, train_slides, eval_slides, fold_dir)
        fold_summaries.append(fold_res)

    kfold_summary = aggregate_kfold_metrics(fold_summaries)
    with open(cohort_dir / "results_kfold.json", "w", encoding="utf-8") as fh:
        json.dump(kfold_summary, fh, sort_keys=True, indent=2)

    print(
        f"=== COHORT {cohort} SUMMARY: pcc={kfold_summary['pearson_mean']:.4f} "
        f"+/- {kfold_summary['pearson_std']:.4f} "
        f"| bnd={kfold_summary.get('boundary_pcc_mean', float('nan')):.4f} "
        f"| dODE={kfold_summary.get('delta_ode_pcc_mean', float('nan')):+.4f} "
        f"| coexp={kfold_summary.get('gene_coexp_corr_mean', float('nan')):.4f} ===",
        flush=True,
    )
    return kfold_summary
