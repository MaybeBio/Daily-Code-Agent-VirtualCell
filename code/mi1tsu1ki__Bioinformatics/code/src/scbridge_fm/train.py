"""Stage-1 self-supervised pretraining and Stage-2 cross-platform alignment fine-tuning engines."""

from __future__ import annotations

import copy
import os
import time
from pathlib import Path
from typing import Any

import numpy as np
import torch
import torch.nn.functional as F
from sklearn.metrics import f1_score
from torch.utils.data import DataLoader

from scbridge_fm.baselines import evaluate_predictions
from scbridge_fm.data import BenchmarkSplit, SingleCellTensorDataset
from scbridge_fm.hardware import amp_context, cleanup_gpu_memory
from scbridge_fm.interpret import compute_batch_bio_metrics
from scbridge_fm.losses import (
    build_class_weights,
    coral_alignment_loss,
    info_nce_contrastive_loss,
    masked_gene_reconstruction_loss,
    rbf_mmd_alignment_loss,
)
from scbridge_fm.model import ScBridgeConfig, ScBridgeFM, apply_lora_to_backbone, count_parameters

_PROCESS_START_TIME = time.time()


def _maybe_stop_for_budget(label: str, epochs_ran: int, verbose: bool = True) -> None:
    """Exit cleanly with code 75 when epoch-count or wall-clock budget is reached after saving."""
    stop_ep = int(os.environ.get("SCBRIDGE_STOP_AFTER_EPOCHS", "0") or 0)
    if stop_ep > 0 and epochs_ran >= stop_ep:
        if verbose:
            print(f"  [CHECKPOINT-STOP] {label} (epoch cap={stop_ep}); exiting cleanly (code 75).", flush=True)
        cleanup_gpu_memory()
        raise SystemExit(75)
    budget = float(os.environ.get("SCBRIDGE_TIME_BUDGET_SEC", "0") or 0)
    elapsed = time.time() - _PROCESS_START_TIME
    if budget > 0 and elapsed >= budget:
        if verbose:
            print(f"  [TIME-BUDGET-STOP] {label} (elapsed={elapsed:.0f}s >= {budget:.0f}s); exiting cleanly (code 75).", flush=True)
        cleanup_gpu_memory()
        raise SystemExit(75)


def _make_grad_scaler(enabled: bool):
    amp_mod = getattr(torch, "amp", None)
    scaler_cls = getattr(amp_mod, "GradScaler", None) if amp_mod is not None else None
    if scaler_cls is not None:
        try:
            return scaler_cls("cuda", enabled=enabled)
        except TypeError:
            pass
    return torch.cuda.amp.GradScaler(enabled=enabled)


def _sample_gene_mask(
    expr: torch.Tensor,
    mask_ratio: float = 0.25,
    valid_mask: torch.Tensor | None = None,
) -> torch.Tensor:
    """Vectorized on-GPU gene mask restricted to measured genes and biased toward expressed genes."""
    bsz, n_genes = expr.shape
    nonzero = expr > 1e-6
    rand = torch.rand((bsz, n_genes), device=expr.device)
    nz_p = min(mask_ratio * 1.4, 0.45)
    z_p = max(mask_ratio * 0.6, 0.08)
    mask = torch.where(nonzero, rand < nz_p, rand < z_p)
    if valid_mask is not None:
        mask = mask & valid_mask
    empty_rows = mask.sum(dim=1) == 0
    if empty_rows.any():
        row_idx = torch.where(empty_rows)[0]
        if valid_mask is not None:
            first_valid = valid_mask.float().argmax(dim=1)
            mask[row_idx, first_valid[row_idx]] = True
        else:
            mask[row_idx, 0] = True
    return mask


@torch.no_grad()
def evaluate_imputation(
    model: ScBridgeFM,
    x_val: np.ndarray,
    device: torch.device,
    mask_ratio: float = 0.20,
    batch_size: int = 64,
    seed: int = 42,
) -> dict[str, float]:
    """Measure held-out masked gene expression imputation Pearson r and RMSE."""
    model.eval()
    gen_dev = "cpu" if device.type == "mps" else device
    g = torch.Generator(device=gen_dev)
    g.manual_seed(seed)

    preds_all: list[np.ndarray] = []
    targs_all: list[np.ndarray] = []
    for s in range(0, len(x_val), batch_size):
        xb = torch.from_numpy(x_val[s : s + batch_size]).to(device)
        nz = xb > 1e-6
        if device.type == "mps":
            rand = torch.rand(xb.shape, generator=g, device="cpu").to(device)
        else:
            rand = torch.rand(xb.shape, generator=g, device=device)
        mask = nz & (rand < mask_ratio)
        if mask.sum() == 0:
            continue
        with amp_context(device, enabled=True):
            out = model.forward_pretrain(xb, mask=mask)
        preds_all.append(out["pred_expr"][mask].float().cpu().numpy())
        targs_all.append(xb[mask].float().cpu().numpy())

    if not preds_all:
        return {"imputation_pcc": 0.0, "imputation_rmse": 0.0}
    p = np.concatenate(preds_all)
    t = np.concatenate(targs_all)
    rmse = float(np.sqrt(np.mean((p - t) ** 2)))
    p_c = p - p.mean()
    t_c = t - t.mean()
    pcc = float(np.sum(p_c * t_c) / (np.linalg.norm(p_c) * np.linalg.norm(t_c) + 1e-8))
    return {"imputation_pcc": round(pcc, 4), "imputation_rmse": round(rmse, 4)}


def _atomic_torch_save(payload: dict[str, Any], path: Path) -> None:
    """Write checkpoint atomically so interruption never corrupts an existing file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    torch.save(payload, tmp)
    tmp.replace(path)


def pretrain_foundation_model(
    cfg: ScBridgeConfig,
    x_corpus: np.ndarray,
    coexpr_bias: np.ndarray | None,
    device: torch.device,
    organ_ids: np.ndarray | None = None,
    organ_valid_masks: np.ndarray | None = None,
    epochs: int = 8,
    batch_size: int = 48,
    grad_accum: int = 2,
    lr: float = 1e-3,
    mask_ratio: float = 0.25,
    use_contrastive: bool = True,
    contrastive_weight: float = 0.20,
    seed: int = 42,
    save_path: Path | None = None,
    gene_vocab: list[str] | None = None,
    verbose: bool = True,
    resume: bool = True,
) -> tuple[ScBridgeFM, dict[str, Any]]:
    """Stage-1 Self-Supervised Pretraining with atomic per-epoch checkpoint resume."""
    torch.manual_seed(seed)
    np.random.seed(seed)

    # Fast path: completed final checkpoint already exists
    if resume and save_path is not None and save_path.exists():
        ckpt = torch.load(save_path, map_location="cpu", weights_only=False)
        bias_t = torch.from_numpy(coexpr_bias) if (coexpr_bias is not None and cfg.use_graph_bias) else None
        model = ScBridgeFM(cfg, coexpr_bias=bias_t).to(device)
        model.load_state_dict(ckpt["state_dict"], strict=False)
        if verbose:
            print(f"  [RESUME-SKIP] Loaded completed pretrain checkpoint: {save_path.name}", flush=True)
        return model, ckpt["summary"]

    # Split 5% held-out cells (from organ 0 if multi-organ) for consistent imputation validation
    rng = np.random.default_rng(seed)
    if organ_ids is not None:
        primary_idx = np.where(organ_ids == 0)[0]
        rng.shuffle(primary_idx)
        n_val = min(max(int(0.08 * len(primary_idx)), 256), 1500)
        val_set = set(primary_idx[:n_val].tolist())
        val_idx = primary_idx[:n_val]
        tr_idx = np.array([i for i in range(len(x_corpus)) if i not in val_set], dtype=np.int64)
    else:
        perm = rng.permutation(len(x_corpus))
        n_val = min(max(int(0.05 * len(x_corpus)), 256), 1500)
        val_idx = perm[:n_val]
        tr_idx = perm[n_val:]

    x_tr = x_corpus[tr_idx]
    o_tr = organ_ids[tr_idx] if organ_ids is not None else np.zeros(len(tr_idx), dtype=np.int64)
    x_val = x_corpus[val_idx]

    valid_mask_table = (
        torch.from_numpy(organ_valid_masks).to(device=device, dtype=torch.bool)
        if organ_valid_masks is not None
        else None
    )

    bias_t = torch.from_numpy(coexpr_bias) if (coexpr_bias is not None and cfg.use_graph_bias) else None
    model = ScBridgeFM(cfg, coexpr_bias=bias_t).to(device)
    params = count_parameters(model)

    use_pin = device.type == "cuda"
    loader = DataLoader(
        SingleCellTensorDataset(x_tr, b=o_tr),
        batch_size=batch_size,
        shuffle=True,
        drop_last=True,
        pin_memory=use_pin,
        num_workers=0,
    )

    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=1e-2, betas=(0.9, 0.95))
    total_steps = max(epochs * (len(loader) // max(grad_accum, 1)), 1)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=total_steps, eta_min=lr * 0.05)

    use_fp16_scaler = device.type == "cuda" and not torch.cuda.is_bf16_supported()
    scaler = _make_grad_scaler(use_fp16_scaler)

    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats(device)

    history: list[dict[str, float]] = []
    start_epoch = 1
    elapsed_prev = 0.0
    total_cells_seen = 0
    peak_vram_prev = 0.0

    resume_path = save_path.with_suffix(".resume.pt") if save_path is not None else None
    if resume and resume_path is not None and resume_path.exists():
        state = torch.load(resume_path, map_location="cpu", weights_only=False)
        model.load_state_dict(state["state_dict"])
        opt.load_state_dict(state["opt_state_dict"])
        sched.load_state_dict(state["sched_state_dict"])
        if use_fp16_scaler and state.get("scaler_state_dict") is not None:
            scaler.load_state_dict(state["scaler_state_dict"])
        history = list(state.get("history", []))
        start_epoch = int(state.get("completed_epoch", 0)) + 1
        elapsed_prev = float(state.get("elapsed_sec", 0.0))
        total_cells_seen = int(state.get("total_cells_seen", 0))
        peak_vram_prev = float(state.get("peak_vram_gb", 0.0))
        if verbose:
            print(
                f"  [RESUME-EPOCH] Resuming {save_path.name} from epoch {start_epoch}/{epochs} "
                f"(prev elapsed={elapsed_prev:.1f}s)",
                flush=True,
            )

    t0 = time.time()

    for ep in range(start_epoch, epochs + 1):
        model.train()
        opt.zero_grad(set_to_none=True)
        ep_loss = 0.0
        ep_mse = 0.0
        ep_corr = 0.0
        ep_contra = 0.0
        n_steps = 0

        for step_idx, (xb, ob) in enumerate(loader, start=1):
            xb = xb.to(device, non_blocking=use_pin)
            ob = ob.to(device, non_blocking=use_pin)
            total_cells_seen += xb.shape[0]
            vmask = valid_mask_table[ob] if valid_mask_table is not None else None

            mask1 = _sample_gene_mask(xb, mask_ratio=mask_ratio, valid_mask=vmask)
            with amp_context(device, enabled=True):
                out1 = model.forward_pretrain(xb, mask=mask1)
                loss_mgm, mgm_stats = masked_gene_reconstruction_loss(out1["pred_expr"], xb, mask1)

                if use_contrastive:
                    # Dual-view SimCSE/dropout InfoNCE on half-batch to maximize throughput while preserving full-batch MGM
                    half = max(xb.shape[0] // 2, 2)
                    xb_h = xb[:half]
                    vm_h = vmask[:half] if vmask is not None else None
                    mask2 = _sample_gene_mask(xb_h, mask_ratio=mask_ratio, valid_mask=vm_h)
                    out2 = model.forward_pretrain(xb_h, mask=mask2)
                    loss_mgm2, _ = masked_gene_reconstruction_loss(out2["pred_expr"], xb_h, mask2)
                    loss_c = info_nce_contrastive_loss(out1["proj"][:half], out2["proj"], temperature=0.15)
                    loss = 0.65 * loss_mgm + 0.35 * loss_mgm2 + contrastive_weight * loss_c
                else:
                    loss_c = loss_mgm.new_zeros(())
                    loss = loss_mgm

                loss_scaled = loss / max(grad_accum, 1)

            if use_fp16_scaler:
                scaler.scale(loss_scaled).backward()
            else:
                loss_scaled.backward()

            if step_idx % grad_accum == 0 or step_idx == len(loader):
                if use_fp16_scaler:
                    scaler.unscale_(opt)
                torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                if use_fp16_scaler:
                    scaler.step(opt)
                    scaler.update()
                else:
                    opt.step()
                opt.zero_grad(set_to_none=True)
                sched.step()

            ep_loss += float(loss.detach().item())
            ep_mse += mgm_stats["mse"]
            ep_corr += mgm_stats["corr"]
            ep_contra += float(loss_c.detach().item())
            n_steps += 1

        imp = evaluate_imputation(model, x_val, device=device, batch_size=max(batch_size, 64))
        row = {
            "epoch": ep,
            "train_loss": round(ep_loss / max(n_steps, 1), 4),
            "train_mse": round(ep_mse / max(n_steps, 1), 4),
            "train_corr": round(ep_corr / max(n_steps, 1), 4),
            "contra_loss": round(ep_contra / max(n_steps, 1), 4),
            "val_imputation_pcc": imp["imputation_pcc"],
            "val_imputation_rmse": imp["imputation_rmse"],
        }
        history.append(row)
        if verbose:
            print(
                f"  [Pretrain Ep {ep:02d}/{epochs:02d}] loss={row['train_loss']:.4f} "
                f"mse={row['train_mse']:.4f} val_imp_pcc={row['val_imputation_pcc']:.4f} "
                f"val_imp_rmse={row['val_imputation_rmse']:.4f}",
                flush=True,
            )

        # Save rolling epoch checkpoint so interruption never loses finished epochs
        if resume_path is not None and ep < epochs:
            cur_vram = (
                round(torch.cuda.max_memory_allocated(device) / (1024**3), 3) if device.type == "cuda" else 0.0
            )
            _atomic_torch_save(
                {
                    "completed_epoch": ep,
                    "state_dict": {k: v.detach().cpu() for k, v in model.state_dict().items()},
                    "opt_state_dict": opt.state_dict(),
                    "sched_state_dict": sched.state_dict(),
                    "scaler_state_dict": scaler.state_dict() if use_fp16_scaler else None,
                    "history": history,
                    "elapsed_sec": round(elapsed_prev + (time.time() - t0), 2),
                    "total_cells_seen": total_cells_seen,
                    "peak_vram_gb": max(peak_vram_prev, cur_vram),
                },
                resume_path,
            )

        if ep < epochs:
            _maybe_stop_for_budget(
                f"Pretrain {save_path.name if save_path else ''} Ep {ep:02d}/{epochs:02d}",
                ep - start_epoch + 1,
                verbose=verbose,
            )

    elapsed = round(elapsed_prev + (time.time() - t0), 2)
    cur_vram = round(torch.cuda.max_memory_allocated(device) / (1024**3), 3) if device.type == "cuda" else 0.0
    peak_vram_gb = max(peak_vram_prev, cur_vram)
    throughput = round(total_cells_seen / max(elapsed, 1e-3), 1)

    summary = {
        "n_pretrain_cells": int(len(x_tr)),
        "n_val_cells": int(len(x_val)),
        "n_genes": int(cfg.n_genes),
        "d_model": int(cfg.d_model),
        "n_layers": int(cfg.n_layers),
        "use_graph_bias": bool(cfg.use_graph_bias),
        "use_rank_encoding": bool(cfg.use_rank_encoding),
        "use_contrastive": bool(use_contrastive),
        "params_total": params["total"],
        "epochs": epochs,
        "train_sec": elapsed,
        "peak_vram_gb": peak_vram_gb,
        "throughput_cells_per_sec": throughput,
        "final_imputation_pcc": history[-1]["val_imputation_pcc"],
        "final_imputation_rmse": history[-1]["val_imputation_rmse"],
        "history": history,
    }

    if save_path is not None:
        _atomic_torch_save(
            {
                "stage": "pretrain",
                "cfg": cfg.to_dict(),
                "gene_vocab": gene_vocab or [],
                "coexpr_bias": coexpr_bias,
                "state_dict": {k: v.detach().cpu() for k, v in model.state_dict().items()},
                "summary": summary,
            },
            save_path,
        )
        if resume_path is not None and resume_path.exists():
            resume_path.unlink(missing_ok=True)

    _maybe_stop_for_budget(
        f"Finalized {save_path.name if save_path else 'pretrain'}",
        max(epochs - start_epoch + 1, 1),
        verbose=verbose,
    )
    return model, summary


@torch.no_grad()
def predict_embeddings_and_logits(
    model: ScBridgeFM,
    x: np.ndarray,
    device: torch.device,
    batch_size: int = 64,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    model.eval()
    embs, logits_list, probs_list = [], [], []
    for s in range(0, len(x), batch_size):
        xb = torch.from_numpy(x[s : s + batch_size]).to(device)
        with amp_context(device, enabled=True):
            out = model.forward_classify(xb, return_cls_attn=False)
        embs.append(out["cell_emb"].float().cpu().numpy())
        lg = out["logits"].float()
        logits_list.append(lg.cpu().numpy())
        probs_list.append(F.softmax(lg, dim=-1).cpu().numpy())
    return (
        np.concatenate(embs, axis=0),
        np.concatenate(logits_list, axis=0),
        np.concatenate(probs_list, axis=0),
    )


def _subsample_stratified(y: np.ndarray, fraction: float, seed: int) -> np.ndarray:
    if fraction >= 0.999:
        return np.arange(len(y), dtype=np.int64)
    rng = np.random.default_rng(seed)
    chosen: list[int] = []
    for c in np.unique(y):
        idx = np.where(y == c)[0]
        rng.shuffle(idx)
        k = max(1, int(round(len(idx) * fraction)))
        chosen.extend(idx[:k].tolist())
    return np.array(sorted(chosen), dtype=np.int64)


def finetune_cross_platform(
    cfg: ScBridgeConfig,
    split: BenchmarkSplit,
    device: torch.device,
    pretrained_state_dict: dict[str, torch.Tensor] | None = None,
    finetune_mode: str = "full",  # "full" | "lora" | "linear"
    lora_rank: int = 8,
    alignment_mode: str = "coral",  # "none" | "coral" | "mmd" | "dann"
    align_weight: float = 0.12,
    use_class_balanced: bool = True,
    use_prototypical: bool = True,
    label_fraction: float = 1.0,
    epochs: int = 16,
    batch_size: int = 48,
    grad_accum: int = 1,
    lr: float = 4e-4,
    seed: int = 42,
    save_path: Path | None = None,
    verbose: bool = True,
    resume: bool = True,
) -> tuple[ScBridgeFM, dict[str, Any]]:
    """Stage-2 Cross-Platform Supervised Fine-Tuning with atomic per-epoch checkpoint resume."""
    torch.manual_seed(seed)
    np.random.seed(seed)

    cfg_local = copy.deepcopy(cfg)
    cfg_local.n_classes = len(split.class_names)
    cfg_local.n_batches = len(split.batch_names)

    # Fast path: completed fine-tuned checkpoint already exists
    if resume and save_path is not None and save_path.exists():
        ckpt = torch.load(save_path, map_location="cpu", weights_only=False)
        bias_t = torch.from_numpy(split.coexpr_bias) if cfg_local.use_graph_bias else None
        model = ScBridgeFM(cfg_local, coexpr_bias=bias_t).to(device)
        model.set_classifier(len(split.class_names), prototypical=bool(ckpt.get("use_prototypical", use_prototypical)))
        if ckpt.get("finetune_mode") == "lora":
            apply_lora_to_backbone(model, rank=int(ckpt.get("lora_rank", lora_rank)))
        model.load_state_dict(ckpt["state_dict"], strict=False)
        if verbose:
            print(f"  [RESUME-SKIP] Loaded completed finetune checkpoint: {save_path.name}", flush=True)
        return model, ckpt["metrics"]

    bias_t = torch.from_numpy(split.coexpr_bias) if cfg_local.use_graph_bias else None
    model = ScBridgeFM(cfg_local, coexpr_bias=bias_t).to(device)
    model.set_classifier(len(split.class_names), prototypical=use_prototypical)
    if alignment_mode == "dann":
        # Binary domain discriminator between source platform (0) and unlabeled target platform (1)
        model.set_domain_discriminator(2)

    if pretrained_state_dict is not None:
        # Load compatible backbone weights cleanly (ignoring classifier/domain_disc/bias mismatches)
        model_sd = model.state_dict()
        filtered = {
            k: v
            for k, v in pretrained_state_dict.items()
            if k in model_sd and model_sd[k].shape == v.shape and not k.startswith(("classifier.", "domain_disc.", "coexpr_bias_padded"))
        }
        model.load_state_dict(filtered, strict=False)

    if finetune_mode == "lora":
        apply_lora_to_backbone(model, rank=lora_rank, alpha=float(lora_rank * 2))
        lr_eff = max(lr * 2.5, 8e-4)
    elif finetune_mode == "linear":
        for p in model.parameters():
            p.requires_grad = False
        if model.classifier is not None:
            for p in model.classifier.parameters():
                p.requires_grad = True
        if model.domain_disc is not None:
            for p in model.domain_disc.parameters():
                p.requires_grad = True
        lr_eff = max(lr * 4.0, 1.5e-3)
    else:
        lr_eff = lr

    params = count_parameters(model)

    sub_idx = _subsample_stratified(split.y_train, label_fraction, seed=seed)
    x_tr = split.x_train[sub_idx]
    y_tr = split.y_train[sub_idx]
    b_tr = split.b_train[sub_idx]

    cls_weights = (
        build_class_weights(torch.from_numpy(y_tr), len(split.class_names)).to(device)
        if use_class_balanced
        else None
    )

    use_pin = device.type == "cuda"
    tr_loader = DataLoader(
        SingleCellTensorDataset(x_tr, y_tr, b_tr),
        batch_size=min(batch_size, max(len(x_tr), 1)),
        shuffle=True,
        drop_last=len(x_tr) > batch_size,
        pin_memory=use_pin,
        num_workers=0,
    )
    # Unlabeled target-platform cells for Unsupervised Domain Adaptation (zero target label leakage)
    tgt_bs = max(min(batch_size // 2, max(len(split.x_test), 1)), 8)
    tgt_loader = (
        DataLoader(
            SingleCellTensorDataset(split.x_test),
            batch_size=tgt_bs,
            shuffle=True,
            drop_last=len(split.x_test) > tgt_bs,
            pin_memory=use_pin,
            num_workers=0,
        )
        if alignment_mode != "none"
        else None
    )

    trainable_params = [p for p in model.parameters() if p.requires_grad]
    opt = torch.optim.AdamW(trainable_params, lr=lr_eff, weight_decay=1e-2)
    total_steps = max(epochs * max(len(tr_loader) // max(grad_accum, 1), 1), 1)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=total_steps, eta_min=lr_eff * 0.05)

    use_fp16_scaler = device.type == "cuda" and not torch.cuda.is_bf16_supported()
    scaler = _make_grad_scaler(use_fp16_scaler)

    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats(device)

    best_val_f1 = -1.0
    best_state: dict[str, torch.Tensor] | None = None
    history: list[dict[str, float]] = []
    start_epoch = 1
    elapsed_prev = 0.0
    peak_vram_prev = 0.0

    resume_path = save_path.with_suffix(".resume.pt") if save_path is not None else None
    if resume and resume_path is not None and resume_path.exists():
        state = torch.load(resume_path, map_location="cpu", weights_only=False)
        model.load_state_dict(state["state_dict"])
        opt.load_state_dict(state["opt_state_dict"])
        sched.load_state_dict(state["sched_state_dict"])
        if use_fp16_scaler and state.get("scaler_state_dict") is not None:
            scaler.load_state_dict(state["scaler_state_dict"])
        best_val_f1 = float(state.get("best_val_f1", -1.0))
        best_state = state.get("best_state")
        history = list(state.get("history", []))
        start_epoch = int(state.get("completed_epoch", 0)) + 1
        elapsed_prev = float(state.get("elapsed_sec", 0.0))
        peak_vram_prev = float(state.get("peak_vram_gb", 0.0))
        if verbose:
            print(
                f"  [RESUME-EPOCH] Resuming {save_path.name} from epoch {start_epoch}/{epochs} "
                f"(best_val_f1={best_val_f1:.4f})",
                flush=True,
            )

    t0 = time.time()

    for ep in range(start_epoch, epochs + 1):
        model.train()
        opt.zero_grad(set_to_none=True)
        ep_loss = 0.0
        n_steps = 0
        grl_lambda = min(1.0, ep / max(epochs * 0.5, 1.0)) if alignment_mode == "dann" else 0.0

        tgt_iter = iter(tgt_loader) if tgt_loader is not None else None
        for step_idx, (xb, yb, bb) in enumerate(tr_loader, start=1):
            xb = xb.to(device, non_blocking=use_pin)
            yb = yb.to(device, non_blocking=use_pin)
            bb = bb.to(device, non_blocking=use_pin)

            with amp_context(device, enabled=True):
                out = model.forward_classify(xb, grl_lambda=grl_lambda, return_cls_attn=False)
                loss_cls = F.cross_entropy(out["logits"], yb, weight=cls_weights, label_smoothing=0.03)

                loss_align = loss_cls.new_zeros(())
                if alignment_mode != "none" and tgt_iter is not None:
                    try:
                        (xt,) = next(tgt_iter)
                    except StopIteration:
                        tgt_iter = iter(tgt_loader)
                        (xt,) = next(tgt_iter)
                    xt = xt.to(device, non_blocking=use_pin)
                    out_t = model.forward_classify(xt, grl_lambda=grl_lambda, return_cls_attn=False)
                    z_comb = torch.cat([out["cell_emb"], out_t["cell_emb"]], dim=0)
                    dom_ids = torch.cat(
                        [
                            torch.zeros(xb.shape[0], dtype=torch.long, device=device),
                            torch.ones(xt.shape[0], dtype=torch.long, device=device),
                        ],
                        dim=0,
                    )
                    if alignment_mode == "coral":
                        loss_align = coral_alignment_loss(z_comb, dom_ids)
                    elif alignment_mode == "mmd":
                        loss_align = rbf_mmd_alignment_loss(z_comb, dom_ids)
                    elif alignment_mode == "dann" and out["domain_logits"] is not None and out_t["domain_logits"] is not None:
                        dom_logits = torch.cat([out["domain_logits"], out_t["domain_logits"]], dim=0)
                        loss_align = F.cross_entropy(dom_logits, dom_ids)

                loss = (loss_cls + align_weight * loss_align) / max(grad_accum, 1)

            if use_fp16_scaler:
                scaler.scale(loss).backward()
            else:
                loss.backward()

            if step_idx % grad_accum == 0 or step_idx == len(tr_loader):
                if use_fp16_scaler:
                    scaler.unscale_(opt)
                torch.nn.utils.clip_grad_norm_(trainable_params, 1.0)
                if use_fp16_scaler:
                    scaler.step(opt)
                    scaler.update()
                else:
                    opt.step()
                opt.zero_grad(set_to_none=True)
                sched.step()

            ep_loss += float(loss.detach().item()) * max(grad_accum, 1)
            n_steps += 1

        # Validation evaluation
        _, val_logits, _ = predict_embeddings_and_logits(model, split.x_val, device=device, batch_size=max(batch_size, 64))
        val_pred = val_logits.argmax(axis=1)
        val_f1 = float(f1_score(split.y_val, val_pred, average="macro", zero_division=0))
        val_acc = float((val_pred == split.y_val).mean())
        history.append({"epoch": ep, "train_loss": round(ep_loss / max(n_steps, 1), 4), "val_acc": round(val_acc, 4), "val_macro_f1": round(val_f1, 4)})

        if val_f1 >= best_val_f1:
            best_val_f1 = val_f1
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}

        if verbose and (ep == 1 or ep % 3 == 0 or ep == epochs):
            print(f"  [Finetune Ep {ep:02d}/{epochs:02d}] loss={history[-1]['train_loss']:.4f} val_acc={val_acc:.4f} val_f1={val_f1:.4f}", flush=True)

        if resume_path is not None and ep < epochs:
            cur_vram = (
                round(torch.cuda.max_memory_allocated(device) / (1024**3), 3) if device.type == "cuda" else 0.0
            )
            _atomic_torch_save(
                {
                    "completed_epoch": ep,
                    "state_dict": {k: v.detach().cpu() for k, v in model.state_dict().items()},
                    "opt_state_dict": opt.state_dict(),
                    "sched_state_dict": sched.state_dict(),
                    "scaler_state_dict": scaler.state_dict() if use_fp16_scaler else None,
                    "best_val_f1": best_val_f1,
                    "best_state": best_state,
                    "history": history,
                    "elapsed_sec": round(elapsed_prev + (time.time() - t0), 2),
                    "peak_vram_gb": max(peak_vram_prev, cur_vram),
                },
                resume_path,
            )

        if ep < epochs:
            _maybe_stop_for_budget(
                f"Finetune {save_path.name if save_path else ''} Ep {ep:02d}/{epochs:02d}",
                ep - start_epoch + 1,
                verbose=verbose,
            )

    if best_state is not None:
        model.load_state_dict(best_state)

    elapsed = round(elapsed_prev + (time.time() - t0), 2)
    cur_vram = round(torch.cuda.max_memory_allocated(device) / (1024**3), 3) if device.type == "cuda" else 0.0
    peak_vram_gb = max(peak_vram_prev, cur_vram)

    # Final held-out cross-platform test evaluation
    t_inf = time.time()
    z_te, te_logits, _ = predict_embeddings_and_logits(model, split.x_test, device=device, batch_size=max(batch_size, 64))
    inf_sec = max(time.time() - t_inf, 1e-4)
    te_pred = te_logits.argmax(axis=1)

    tr_counts = np.bincount(split.y_train, minlength=len(split.class_names))
    metrics = evaluate_predictions(split.y_test, te_pred, split.class_names, train_counts=tr_counts)

    # scIB-style batch-bio trade-off on combined val+test embeddings
    z_val, _, _ = predict_embeddings_and_logits(model, split.x_val, device=device, batch_size=max(batch_size, 64))
    z_all = np.concatenate([z_val, z_te], axis=0)
    y_all = np.concatenate([split.y_val, split.y_test], axis=0)
    b_all = np.concatenate([split.b_val, split.b_test], axis=0)
    # If dataset obs['batch'] uses a single string across train/test splits, evaluate true Source vs Target domain mixing
    if len(np.unique(b_all)) < 2:
        b_all = np.concatenate([np.zeros(len(z_val), dtype=np.int64), np.ones(len(z_te), dtype=np.int64)], axis=0)
    scib_metrics = compute_batch_bio_metrics(z_all, y_all, b_all, seed=seed)

    result: dict[str, Any] = {
        **metrics,
        **scib_metrics,
        "val_macro_f1": round(best_val_f1, 4),
        "finetune_mode": finetune_mode,
        "alignment_mode": alignment_mode,
        "use_pretrained": pretrained_state_dict is not None,
        "use_graph_bias": bool(cfg_local.use_graph_bias),
        "use_rank_encoding": bool(cfg_local.use_rank_encoding),
        "use_prototypical": bool(use_prototypical),
        "use_class_balanced": bool(use_class_balanced),
        "label_fraction": float(label_fraction),
        "n_train_cells_used": int(len(x_tr)),
        "params_total": params["total"],
        "params_trainable": params["trainable"],
        "train_sec": elapsed,
        "peak_vram_gb": peak_vram_gb,
        "infer_cells_per_sec": round(len(split.x_test) / inf_sec, 1),
        "history": history,
    }

    if save_path is not None:
        _atomic_torch_save(
            {
                "stage": "finetune",
                "dataset_name": split.dataset_name,
                "cfg": cfg_local.to_dict(),
                "finetune_mode": finetune_mode,
                "lora_rank": lora_rank,
                "use_prototypical": use_prototypical,
                "gene_vocab": split.gene_vocab,
                "class_names": split.class_names,
                "batch_names": split.batch_names,
                "coexpr_bias": split.coexpr_bias,
                "state_dict": {k: v.detach().cpu() for k, v in model.state_dict().items()},
                "metrics": result,
            },
            save_path,
        )
        if resume_path is not None and resume_path.exists():
            resume_path.unlink(missing_ok=True)

    cleanup_gpu_memory()
    _maybe_stop_for_budget(
        f"Finalized {save_path.name if save_path else 'finetune'}",
        max(epochs - start_epoch + 1, 1),
        verbose=verbose,
    )
    return model, result
