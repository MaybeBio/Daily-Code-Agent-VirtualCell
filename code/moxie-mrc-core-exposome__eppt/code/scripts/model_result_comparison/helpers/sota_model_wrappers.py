"""Faithful PyTorch wrappers for scBalFlow and chemCPA LODO comparisons.

Imports the official model classes directly from the cloned repositories under
``EPPT/scBalFlow`` and ``EPPT/chemCPA``:
  - scBalFlow: ``ResidualMLP`` + ``GAILossMD`` (Stage 1 response predictor) and
    ``Denoiser`` / ``FM`` (Stage 2 conditional flow matching with EMA + ODE).
  - chemCPA: ``ComPert`` autoencoder + drug/covariate adversaries with
    amortized doser for unseen-drug (LODO) generalization.

Both models are trained strictly on fold-train cells (over fold-train HVGs)
and evaluated prospectively from matched unperturbed control cells + the
held-out drug's RDKit molecular representation.
"""

from __future__ import annotations

import copy
import gc
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Sequence

import numpy as np
import torch
import torch.nn as nn
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from sklearn.metrics import r2_score
from sklearn.preprocessing import StandardScaler
from torch.utils.data import DataLoader, TensorDataset

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
SCBALFLOW_DIR = ROOT / "scBalFlow"
CHEMCPA_DIR = ROOT / "chemCPA"
for _repo in (SCBALFLOW_DIR, CHEMCPA_DIR):
    if str(_repo) not in sys.path:
        sys.path.insert(0, str(_repo))

# Official scBalFlow modules
from FM.denoiser import Denoiser  # noqa: E402
from response_predictor.loss import GAILossMD, get_gmm  # noqa: E402
from response_predictor.model import ResidualMLP  # noqa: E402
from util.MoleEmb import canonicalize_smiles, compute_morgan_count_embedding  # noqa: E402

# Official chemCPA module
from chemCPA.model import ComPert  # noqa: E402

from eppt.utils import compute_split_lfc_targets  # noqa: E402


# ── RDKit molecular representations (fit strictly on training drugs) ───


def build_scbalflow_drug_embeddings(
    all_drugs: Sequence[str],
    train_drugs: Sequence[str],
    smiles_map: Dict[str, str],
    n_bits: int = 2048,
    var_threshold: float = 0.01,
) -> np.ndarray:
    """Morgan count fingerprints (radius=2) matching scBalFlow/util/MoleEmb.py.

    Variance filtering is fit on ``train_drugs`` only so held-out drugs never
    influence feature selection.
    """
    raw_vecs = []
    missing = []
    for drug in all_drugs:
        smi = smiles_map.get(drug.strip())
        canon = canonicalize_smiles(smi) if smi else None
        emb = compute_morgan_count_embedding(canon, n_bits=n_bits) if canon else None
        if emb is None:
            missing.append(drug)
            emb = np.zeros((n_bits,), dtype=np.float32)
        raw_vecs.append(emb)
    if missing:
        print(
            f"    WARNING [scBalFlow]: {len(missing)} drug(s) missing SMILES "
            f"(using zero fingerprints): {missing[:5]}"
        )
    mat = np.stack(raw_vecs, axis=0)[:, 1:]  # drop bit 0, matching MoleEmb.py

    train_set = {d.strip() for d in train_drugs}
    train_mask = np.array([d.strip() in train_set for d in all_drugs], dtype=bool)
    stds = mat[train_mask].std(axis=0)
    keep = stds > var_threshold
    if not keep.any():
        keep = np.ones(mat.shape[1], dtype=bool)
    return mat[:, keep].astype(np.float32)


def build_chemcpa_drug_embeddings(
    all_drugs: Sequence[str],
    train_drugs: Sequence[str],
    smiles_map: Dict[str, str],
    var_threshold: float = 1e-6,
) -> np.ndarray:
    """RDKit 2D physicochemical descriptors standardized on ``train_drugs`` only."""
    desc_fns = [fn for _, fn in Descriptors._descList]
    n_desc = len(desc_fns)
    rows = []
    missing = []
    for drug in all_drugs:
        smi = smiles_map.get(drug.strip())
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            missing.append(drug)
            rows.append(np.zeros((n_desc,), dtype=np.float64))
            continue
        vals = []
        for fn in desc_fns:
            try:
                v = float(fn(mol))
                if not math.isfinite(v):
                    v = 0.0
            except Exception:
                v = 0.0
            vals.append(v)
        rows.append(np.asarray(vals, dtype=np.float64))
    if missing:
        print(
            f"    WARNING [chemCPA]: {len(missing)} drug(s) missing SMILES "
            f"(using zero descriptors): {missing[:5]}"
        )
    mat = np.clip(np.stack(rows, axis=0), -1e6, 1e6)

    train_set = {d.strip() for d in train_drugs}
    train_mask = np.array([d.strip() in train_set for d in all_drugs], dtype=bool)
    stds = mat[train_mask].std(axis=0)
    keep = stds > var_threshold
    if not keep.any():
        keep = np.ones(mat.shape[1], dtype=bool)
    mat = mat[:, keep]

    scaler = StandardScaler()
    scaler.fit(mat[train_mask])
    scaled = scaler.transform(mat)
    scaled = np.nan_to_num(scaled, nan=0.0, posinf=0.0, neginf=0.0)
    return scaled.astype(np.float32)


# ── Shared conversion: predicted post-perturbation expr -> EPPT LFC ────


def predicted_expr_to_split_lfc(
    pred_expr: np.ndarray,
    eval_adata_hvg,
    n_train_controls: int,
    condition_col: str,
    control_value: str,
    heldout_drug: str,
    sample_col: str,
    celltype_col: str,
    floor: float = 0.0324,
    cap: float = 2.5887,
) -> np.ndarray:
    """Convert predicted single-cell HVG expression to LFC via ``compute_split_lfc_targets``.

    Replaces the held-out rows of ``eval_adata_hvg`` with ``pred_expr`` while
    keeping the fold's exact train-only control rows and ``sample_col`` /
    ``celltype_col`` metadata intact, then runs ``eppt.utils.compute_split_lfc_targets``
    directly with the dataset-specific ``floor`` and ``cap``. This guarantees
    identical plate/sample pseudobulk averaging, train-only control reference,
    ``eps=1e-6``, and ``compress_lfc_tail`` with zero data leakage.
    """
    pred_adata = eval_adata_hvg.copy()
    x_ctrl = eval_adata_hvg.X[:n_train_controls]
    if hasattr(x_ctrl, "toarray"):
        x_ctrl = x_ctrl.toarray()
    x_ctrl = np.asarray(x_ctrl, dtype=np.float32)
    x_pred = np.clip(np.asarray(pred_expr, dtype=np.float32), 0.0, None)
    pred_adata.X = np.vstack([x_ctrl, x_pred])

    split_masks = {
        "train": np.arange(len(pred_adata)) < n_train_controls,
        "heldout": np.arange(len(pred_adata)) >= n_train_controls,
    }
    lfc_all = compute_split_lfc_targets(
        adata=pred_adata,
        condition_col=condition_col,
        control_value=control_value,
        perturbed_value=[heldout_drug],
        sample_col=sample_col,
        celltype_col=celltype_col,
        split_masks=split_masks,
        floor=floor,
        cap=cap,
    )
    return lfc_all[n_train_controls:].numpy()


# ── scBalFlow wrapper (Stage 1: ResidualMLP+GAI, Stage 2: FM Denoiser) ─


@dataclass
class ScBalFlowConfig:
    stage1_epochs: int = 120
    stage1_patience: int = 10
    stage1_lr: float = 3e-4
    stage1_noise_lr: float = 5e-4
    stage1_batch_size: int = 16
    stage1_hidden_dims: tuple[int, ...] = (1024, 512, 256)
    stage1_dropout: float = 0.2
    stage1_n_components: int = 5
    stage1_init_noise_sigma: float = 1.0
    r2_threshold: float = 0.8
    stage2_epochs: int = 40
    stage2_warmup_epochs: int = 5
    stage2_patience: int = 5
    stage2_min_delta: float = 1e-3
    stage2_batch_size: int = 32
    stage2_blr: float = 5e-4
    stage2_sampling_steps: int = 50
    stage2_sampling_method: str = "heun"
    stage2_gen_batch_size: int = 64  # keeps [B, 6, 2000, 2000] safely under MPS 2^31 kernel limit
    stage2_max_train_cells: int = 0  # 0 = use all responsive training cells
    seed: int = 42


def _make_denoiser_args(
    num_genes: int, drug_emb_dim: int, cfg: ScBalFlowConfig
) -> SimpleNamespace:
    return SimpleNamespace(
        num_genes=num_genes,
        drug_emb_dim=drug_emb_dim,
        label_drop_prob=0.1,
        P_mean=-0.8,
        P_std=0.8,
        t_eps=5e-2,
        noise_scale=1.0,
        ema_decay1=0.999,
        ema_decay2=0.9996,
        sampling_method=cfg.stage2_sampling_method,
        num_sampling_steps=cfg.stage2_sampling_steps,
        cfg=1.0,
        interval_min=0.0,
        interval_max=1.0,
    )


def _train_scbalflow_stage1(
    train_x: np.ndarray,
    train_y: np.ndarray,
    val_x: np.ndarray,
    val_y: np.ndarray,
    cfg: ScBalFlowConfig,
    device: torch.device,
) -> ResidualMLP:
    """Train Stage-1 ResidualMLP with GAILossMD using EPPT's exact train/val split."""
    x_tr = torch.as_tensor(train_x, dtype=torch.float32)
    y_tr = torch.as_tensor(train_y, dtype=torch.float32)
    if len(val_y) > 0:
        x_va = torch.as_tensor(val_x, dtype=torch.float32).to(device)
        y_va = torch.as_tensor(val_y, dtype=torch.float32).to(device)
    else:
        x_va = x_tr.to(device)
        y_va = y_tr.to(device)

    model = ResidualMLP(
        input_dim=train_x.shape[1],
        output_dim=1,
        hidden_dims=list(cfg.stage1_hidden_dims),
        dropout=cfg.stage1_dropout,
    ).to(device)

    # Fit GMM for GAILossMD on training R^2 distribution; fall back to MSE if too few samples
    use_gai = len(train_y) >= 12 and float(np.std(train_y)) > 1e-4
    optimizer = torch.optim.Adam(model.parameters(), lr=cfg.stage1_lr)
    if use_gai:
        n_comp = min(cfg.stage1_n_components, max(2, len(train_y) // 6))
        try:
            gmm = get_gmm(dist=y_tr, n_components=n_comp)
            criterion: nn.Module = GAILossMD(
                init_noise_sigma=cfg.stage1_init_noise_sigma, gmm=gmm
            ).to(device)
            optimizer.add_param_group(
                {"params": criterion.parameters(), "lr": cfg.stage1_noise_lr}
            )
        except Exception:
            criterion = nn.MSELoss()
    else:
        criterion = nn.MSELoss()

    loader = DataLoader(
        TensorDataset(x_tr, y_tr),
        batch_size=min(cfg.stage1_batch_size, len(train_y)),
        shuffle=True,
    )
    best_val = float("inf")
    best_state = copy.deepcopy(model.state_dict())
    bad_epochs = 0

    for _ in range(cfg.stage1_epochs):
        model.train()
        for bx, by in loader:
            bx, by = bx.to(device), by.to(device)
            pred = model(bx).view(-1, 1)
            loss = criterion(pred, by.view(-1, 1))
            if not torch.isfinite(loss):
                continue
            optimizer.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
            optimizer.step()

        model.eval()
        with torch.no_grad():
            va_pred = model(x_va).view(-1)
            val_mse = float(((va_pred - y_va) ** 2).mean().item())
        if val_mse < best_val - 1e-6:
            best_val = val_mse
            best_state = copy.deepcopy(model.state_dict())
            bad_epochs = 0
        else:
            bad_epochs += 1
            if bad_epochs >= cfg.stage1_patience:
                break

    model.load_state_dict(best_state)
    model.eval()
    return model


def train_and_predict_scbalflow(
    train_expr: np.ndarray,
    train_drugs: np.ndarray,
    train_cell_types: np.ndarray,
    val_expr: np.ndarray,
    val_drugs: np.ndarray,
    val_cell_types: np.ndarray,
    control_value: str,
    heldout_drug: str,
    heldout_cell_types: np.ndarray,
    drug_to_idx: Dict[str, int],
    drug_emb_matrix: np.ndarray,
    device: torch.device,
    cfg: ScBalFlowConfig,
) -> tuple[np.ndarray, dict]:
    """Train scBalFlow Stage 1 + Stage 2 using EPPT's exact train/val split."""
    torch.manual_seed(cfg.seed)
    rng = np.random.default_rng(cfg.seed)

    n_genes = train_expr.shape[1]
    drug_emb_dim = drug_emb_matrix.shape[1]
    is_ctrl = train_drugs == control_value

    # Per-cell-type control pools and mean expression (strictly train-split controls)
    ctrl_by_ct: Dict[str, np.ndarray] = {}
    ctrl_mean_by_ct: Dict[str, np.ndarray] = {}
    for ct in sorted(set(train_cell_types)):
        m = is_ctrl & (train_cell_types == ct)
        if m.any():
            ctrl_by_ct[ct] = train_expr[m]
            ctrl_mean_by_ct[ct] = train_expr[m].mean(axis=0).astype(np.float32)

    def _build_stage1_conditions(expr_arr, drugs_arr, cts_arr):
        xs, ys, r2_map = [], [], {}
        pert_idx = np.flatnonzero(drugs_arr != control_value)
        pairs = sorted(set(zip(cts_arr[pert_idx], drugs_arr[pert_idx])))
        for ct, drug in pairs:
            if ct not in ctrl_mean_by_ct or drug.strip() not in drug_to_idx:
                continue
            m = (cts_arr == ct) & (drugs_arr == drug)
            if m.sum() < 2:
                continue
            pert_mean = expr_arr[m].mean(axis=0)
            r2_val = float(np.clip(r2_score(ctrl_mean_by_ct[ct], pert_mean), -0.99, 0.99))
            r2_map[(ct, drug)] = r2_val
            d_emb = drug_emb_matrix[drug_to_idx[drug.strip()]]
            feat = np.concatenate(
                [d_emb, ctrl_mean_by_ct[ct], np.array([1.0], dtype=np.float32)]
            )
            xs.append(feat)
            ys.append(r2_val)
        if not xs:
            return np.zeros((0, drug_emb_dim + n_genes + 1), dtype=np.float32), np.zeros((0,), dtype=np.float32), r2_map
        return np.stack(xs, axis=0).astype(np.float32), np.asarray(ys, dtype=np.float32), r2_map

    # ── Stage 1: train on EPPT split=='train', early-stop on EPPT split=='val' ──
    cond_x_tr, cond_y_tr, cond_r2 = _build_stage1_conditions(
        train_expr, train_drugs, train_cell_types
    )
    cond_x_va, cond_y_va, val_cond_r2 = _build_stage1_conditions(
        val_expr, val_drugs, val_cell_types
    )
    stage1_model = _train_scbalflow_stage1(
        cond_x_tr, cond_y_tr, cond_x_va, cond_y_va, cfg, device
    )

    # Predict R^2 for each held-out (cell_type, heldout_drug)
    heldout_d_emb = drug_emb_matrix[drug_to_idx[heldout_drug.strip()]]
    heldout_pred_r2: Dict[str, float] = {}
    with torch.no_grad():
        for ct in sorted(set(heldout_cell_types)):
            if ct not in ctrl_mean_by_ct:
                continue
            feat = np.concatenate(
                [heldout_d_emb, ctrl_mean_by_ct[ct], np.array([1.0], dtype=np.float32)]
            )
            pred = stage1_model(
                torch.as_tensor(feat[None, :], dtype=torch.float32, device=device)
            )
            heldout_pred_r2[ct] = float(pred.item())

    # ── Stage 2: train FM Denoiser on responsive fold-train cells, validate on fold-val ──
    train_pert_idx = np.flatnonzero(~is_ctrl)
    cell_r2 = np.array(
        [
            cond_r2.get((ct, d), 1.0)
            for ct, d in zip(
                train_cell_types[train_pert_idx], train_drugs[train_pert_idx]
            )
        ],
        dtype=np.float32,
    )
    effective_th = float(cfg.r2_threshold)
    responsive_local = cell_r2 < effective_th
    if responsive_local.sum() < 256:
        effective_th = float(np.median(cond_y_tr))
        responsive_local = cell_r2 <= effective_th
        print(
            f"    [scBalFlow] Adapted R^2 threshold from {cfg.r2_threshold:.2f} "
            f"to median={effective_th:.4f} ({int(responsive_local.sum())} train cells)"
        )

    stage2_indices = train_pert_idx[responsive_local]
    if cfg.stage2_max_train_cells > 0 and len(stage2_indices) > cfg.stage2_max_train_cells:
        stage2_indices = rng.choice(
            stage2_indices, size=cfg.stage2_max_train_cells, replace=False
        )

    def _make_s2_loader(expr_arr, drugs_arr, cts_arr, indices, shuffle):
        ds = TensorDataset(
            torch.as_tensor(expr_arr[indices], dtype=torch.float32),
            torch.as_tensor(
                np.stack([ctrl_mean_by_ct[ct] for ct in cts_arr[indices]]),
                dtype=torch.float32,
            ),
            torch.as_tensor(
                np.stack(
                    [drug_emb_matrix[drug_to_idx[d.strip()]] for d in drugs_arr[indices]]
                ),
                dtype=torch.float32,
            ),
            torch.ones((len(indices),), dtype=torch.float32),
        )
        return DataLoader(
            ds,
            batch_size=min(cfg.stage2_batch_size, len(indices)),
            shuffle=shuffle,
            drop_last=shuffle and len(indices) >= cfg.stage2_batch_size,
        )

    s2_loader = _make_s2_loader(
        train_expr, train_drugs, train_cell_types, stage2_indices, shuffle=True
    )

    val_pert_idx = np.flatnonzero(
        (val_drugs != control_value)
        & np.array([ct in ctrl_mean_by_ct for ct in val_cell_types], dtype=bool)
        & np.array([d.strip() in drug_to_idx for d in val_drugs], dtype=bool)
    )
    val_cell_r2 = np.array(
        [
            val_cond_r2.get((ct, d), cond_r2.get((ct, d), 1.0))
            for ct, d in zip(val_cell_types[val_pert_idx], val_drugs[val_pert_idx])
        ],
        dtype=np.float32,
    )
    s2_val_indices = val_pert_idx[val_cell_r2 <= effective_th]
    if len(s2_val_indices) == 0:
        s2_val_indices = val_pert_idx
    if cfg.stage2_max_train_cells > 0 and len(s2_val_indices) > cfg.stage2_max_train_cells:
        s2_val_indices = rng.choice(
            s2_val_indices, size=cfg.stage2_max_train_cells, replace=False
        )
    s2_val_loader = (
        _make_s2_loader(
            val_expr, val_drugs, val_cell_types, s2_val_indices, shuffle=False
        )
        if len(s2_val_indices) > 0
        else None
    )

    denoiser = Denoiser(_make_denoiser_args(n_genes, drug_emb_dim, cfg)).to(device)
    denoiser.ema_params1 = copy.deepcopy(list(denoiser.parameters()))
    denoiser.ema_params2 = copy.deepcopy(list(denoiser.parameters()))

    lr = cfg.stage2_blr * cfg.stage2_batch_size / 256.0
    optimizer = torch.optim.AdamW(denoiser.parameters(), lr=lr, betas=(0.9, 0.95))
    use_amp = device.type == "cuda"

    best_loss = float("inf")
    best_ema = copy.deepcopy(denoiser.ema_params1)
    bad_epochs = 0

    for epoch in range(cfg.stage2_epochs):
        denoiser.train()
        if epoch < cfg.stage2_warmup_epochs:
            cur_lr = lr * float(epoch + 1) / float(max(1, cfg.stage2_warmup_epochs))
        else:
            cur_lr = lr
        for pg in optimizer.param_groups:
            pg["lr"] = cur_lr

        epoch_losses = []
        for b_pert, b_cemb, b_demb, b_dose in s2_loader:
            b_pert = b_pert.to(device)
            label = {
                "cell_emb": b_cemb.to(device),
                "drug_emb": b_demb.to(device),
                "dose": b_dose.to(device),
            }
            optimizer.zero_grad()
            if use_amp:
                with torch.amp.autocast("cuda", dtype=torch.bfloat16):
                    loss = denoiser(x=b_pert, label=label)
            else:
                loss = denoiser(x=b_pert, label=label)

            if not torch.isfinite(loss):
                continue
            loss.backward()
            torch.nn.utils.clip_grad_norm_(denoiser.parameters(), 5.0)
            optimizer.step()
            denoiser.update_ema()
            epoch_losses.append(float(loss.item()))

        if s2_val_loader is not None:
            denoiser.eval()
            val_losses = []
            with torch.no_grad():
                for b_pert, b_cemb, b_demb, b_dose in s2_val_loader:
                    b_pert = b_pert.to(device)
                    label = {
                        "cell_emb": b_cemb.to(device),
                        "drug_emb": b_demb.to(device),
                        "dose": b_dose.to(device),
                    }
                    if use_amp:
                        with torch.amp.autocast("cuda", dtype=torch.bfloat16):
                            vloss = denoiser(x=b_pert, label=label)
                    else:
                        vloss = denoiser(x=b_pert, label=label)
                    if torch.isfinite(vloss):
                        val_losses.append(float(vloss.item()))
            monitor_loss = float(np.mean(val_losses)) if val_losses else float("inf")
        else:
            monitor_loss = float(np.mean(epoch_losses)) if epoch_losses else float("inf")

        if monitor_loss < best_loss - cfg.stage2_min_delta:
            best_loss = monitor_loss
            best_ema = [p.detach().clone() for p in denoiser.ema_params1]
            bad_epochs = 0
        else:
            bad_epochs += 1
            if bad_epochs >= cfg.stage2_patience:
                break

    # Load EMA weights for inference (exact scBalFlow/FM/engine_jit.py protocol)
    with torch.no_grad():
        for p, ema_p in zip(denoiser.parameters(), best_ema):
            p.copy_(ema_p)
    denoiser.eval()

    # ── Held-out generation with Stage-1 gating ──
    pred_expr = np.zeros((len(heldout_cell_types), n_genes), dtype=np.float32)
    routed_to_fm = {}
    with torch.no_grad():
        for ct in sorted(set(heldout_cell_types)):
            ct_mask = heldout_cell_types == ct
            n_ct = int(ct_mask.sum())
            if n_ct == 0 or ct not in ctrl_by_ct:
                continue
            r2_hat = heldout_pred_r2.get(ct, 1.0)
            use_fm = r2_hat <= effective_th
            routed_to_fm[ct] = {"r2_pred": r2_hat, "routed_to_fm": use_fm}

            if not use_fm:
                # Weak-response bypass: sample matched control cells (exact scBalFlow rule)
                pool = ctrl_by_ct[ct]
                idx = rng.integers(0, len(pool), size=n_ct)
                pred_expr[ct_mask] = pool[idx]
            else:
                out_chunks = []
                cemb_t = torch.as_tensor(
                    ctrl_mean_by_ct[ct], dtype=torch.float32, device=device
                )
                demb_t = torch.as_tensor(
                    heldout_d_emb, dtype=torch.float32, device=device
                )
                for start in range(0, n_ct, cfg.stage2_gen_batch_size):
                    bsz = min(cfg.stage2_gen_batch_size, n_ct - start)
                    label = {
                        "device": device,
                        "bsz": bsz,
                        "l": n_genes,
                        "cell_emb": cemb_t.unsqueeze(0).expand(bsz, -1),
                        "drug_emb": demb_t.unsqueeze(0).expand(bsz, -1),
                        "dose": torch.ones((bsz,), dtype=torch.float32, device=device),
                    }
                    if use_amp:
                        with torch.amp.autocast("cuda", dtype=torch.bfloat16):
                            gen = denoiser.generate(label)
                    else:
                        gen = denoiser.generate(label)
                    out_chunks.append(gen.float().cpu().numpy())
                pred_expr[ct_mask] = np.concatenate(out_chunks, axis=0)

    del denoiser, stage1_model
    gc.collect()
    if device.type == "cuda":
        torch.cuda.empty_cache()
    elif device.type == "mps":
        torch.mps.empty_cache()

    pred_expr = np.clip(pred_expr, 0.0, None)
    info = {
        "effective_r2_threshold": effective_th,
        "n_stage2_train_cells": int(len(stage2_indices)),
        "stage2_best_loss": best_loss,
        "gating": routed_to_fm,
    }
    return pred_expr, info


# ── chemCPA wrapper (official ComPert + 3-optimizer adversarial loop) ──


class AmortizedControlComPert(ComPert):
    """Official ``chemCPA.model.ComPert`` with zero-dose masking for controls.

    Under ``doser_type='amortized'``, ``ComPert`` passes ``[drug_emb, dose]``
    through an MLP + sigmoid, which is non-zero even at ``dose == 0``. Masking
    by ``(dosages > 0)`` guarantees control cells receive zero drug shift so
    ``latent_basal`` learns the true unperturbed basal state.
    """

    def compute_drug_embeddings_(self, drugs=None, drugs_idx=None, dosages=None):
        combo_emb = super().compute_drug_embeddings_(
            drugs=drugs, drugs_idx=drugs_idx, dosages=dosages
        )
        if dosages is not None:
            d = dosages.to(combo_emb.device)
            if d.ndim == 2:
                active = (d.abs().sum(dim=1) > 0).float().unsqueeze(-1)
            else:
                active = (d.abs() > 0).float().unsqueeze(-1)
            combo_emb = combo_emb * active
        return combo_emb


@dataclass
class ChemCPAConfig:
    epochs: int = 80
    patience: int = 8
    batch_size: int = 128
    max_train_cells: int = 0  # 0 = use all fold-train cells
    seed: int = 42


def train_and_predict_chemcpa(
    train_expr: np.ndarray,
    train_drugs: np.ndarray,
    train_cell_types: np.ndarray,
    val_expr: np.ndarray,
    val_drugs: np.ndarray,
    val_cell_types: np.ndarray,
    control_value: str,
    heldout_drug: str,
    heldout_cell_types: np.ndarray,
    drug_to_idx: Dict[str, int],
    drug_emb_matrix: np.ndarray,
    device: torch.device,
    cfg: ChemCPAConfig,
) -> tuple[np.ndarray, dict]:
    """Train official chemCPA ComPert using EPPT's exact train/val split."""
    torch.manual_seed(cfg.seed)
    rng = np.random.default_rng(cfg.seed)

    n_genes = train_expr.shape[1]
    n_drugs = len(drug_emb_matrix)
    cell_types_sorted = sorted(
        set(train_cell_types) | set(val_cell_types) | set(heldout_cell_types)
    )
    ct_to_idx = {ct: i for i, ct in enumerate(cell_types_sorted)}
    n_cov = len(cell_types_sorted)

    def _prepare_split_loader(expr_arr, drugs_arr, cts_arr, max_cells, shuffle):
        valid_mask = (drugs_arr == control_value) | np.array(
            [d.strip() in drug_to_idx for d in drugs_arr], dtype=bool
        )
        idx = np.flatnonzero(valid_mask)
        if max_cells > 0 and len(idx) > max_cells:
            ctrl_local = idx[drugs_arr[idx] == control_value]
            pert_local = idx[drugs_arr[idx] != control_value]
            n_ctrl_keep = min(len(ctrl_local), max(128, max_cells // 5))
            n_pert_keep = max(1, max_cells - n_ctrl_keep)
            keep_c = rng.choice(ctrl_local, size=n_ctrl_keep, replace=False) if len(ctrl_local) else np.array([], dtype=np.int64)
            keep_p = rng.choice(pert_local, size=min(len(pert_local), n_pert_keep), replace=False) if len(pert_local) else np.array([], dtype=np.int64)
            idx = np.concatenate([keep_c, keep_p])
        e_sub = expr_arr[idx]
        d_sub = drugs_arr[idx]
        c_sub = cts_arr[idx]
        is_c = d_sub == control_value
        d_i = np.array(
            [0 if c else drug_to_idx[d.strip()] for c, d in zip(is_c, d_sub)],
            dtype=np.int64,
        )
        dos = np.where(is_c, 0.0, 1.0).astype(np.float32)
        cov_i = np.array([ct_to_idx[ct] for ct in c_sub], dtype=np.int64)
        ds = TensorDataset(
            torch.as_tensor(e_sub, dtype=torch.float32),
            torch.as_tensor(d_i, dtype=torch.long),
            torch.as_tensor(dos, dtype=torch.float32),
            torch.as_tensor(cov_i, dtype=torch.long),
        )
        return (
            DataLoader(
                ds,
                batch_size=min(cfg.batch_size, len(idx)),
                shuffle=shuffle,
                drop_last=shuffle and len(idx) >= cfg.batch_size,
            ),
            len(idx),
        )

    tr_loader, n_tr_cells = _prepare_split_loader(
        train_expr, train_drugs, train_cell_types, cfg.max_train_cells, shuffle=True
    )
    va_loader, _ = _prepare_split_loader(
        val_expr, val_drugs, val_cell_types, cfg.max_train_cells, shuffle=False
    )

    # Official chemCPA ComPert defaults with RDKit embeddings + amortized doser
    hparams = ComPert.defaults()
    hparams["embedding_encoder_depth"] = 1
    hparams["embedding_encoder_width"] = 512
    hparams["batch_size"] = cfg.batch_size

    drug_emb_layer = nn.Embedding.from_pretrained(
        torch.as_tensor(drug_emb_matrix, dtype=torch.float32), freeze=True
    )
    model = AmortizedControlComPert(
        num_genes=n_genes,
        num_drugs=n_drugs,
        num_covariates=[n_cov],
        device=device,
        seed=0,
        patience=cfg.patience,
        doser_type="amortized",
        decoder_activation="ReLU",
        hparams=hparams,
        drug_embeddings=drug_emb_layer,
        use_drugs_idx=True,
        enable_cpa_mode=False,
    ).to(device)

    # 3 optimizers matching chemCPA/lightning_module.py::configure_optimizers
    ae_params = (
        list(model.encoder.parameters())
        + list(model.decoder.parameters())
        + list(model.drug_embedding_encoder.parameters())
        + [p for emb in model.covariates_embeddings for p in emb.parameters()]
    )
    adv_params = list(model.adversary_drugs.parameters()) + [
        p for adv in model.adversary_covariates for p in adv.parameters()
    ]
    doser_params = list(model.dosers.parameters())

    opt_ae = torch.optim.Adam(
        ae_params, lr=hparams["autoencoder_lr"], weight_decay=hparams["autoencoder_wd"]
    )
    opt_adv = torch.optim.Adam(
        adv_params, lr=hparams["adversary_lr"], weight_decay=hparams["adversary_wd"]
    )
    opt_dos = torch.optim.Adam(
        doser_params, lr=hparams["dosers_lr"], weight_decay=hparams["dosers_wd"]
    )
    sched_ae = torch.optim.lr_scheduler.StepLR(opt_ae, step_size=hparams["step_size_lr"])
    sched_adv = torch.optim.lr_scheduler.StepLR(opt_adv, step_size=hparams["step_size_lr"])
    sched_dos = torch.optim.lr_scheduler.StepLR(opt_dos, step_size=hparams["step_size_lr"])

    adv_steps = int(hparams["adversary_steps"])
    reg_adv = float(hparams["reg_adversary"])
    pen_adv = float(hparams["penalty_adversary"])

    best_val = float("inf")
    best_state = copy.deepcopy(model.state_dict())
    bad_epochs = 0
    global_step = 0

    for _ in range(cfg.epochs):
        model.train()
        for b_genes, b_didx, b_dose, b_cov in tr_loader:
            b_genes = b_genes.to(device)
            b_didx = b_didx.to(device)
            b_dose = b_dose.to(device)
            b_cov = b_cov.to(device)
            b_cov_oh = torch.nn.functional.one_hot(b_cov, num_classes=n_cov).float()

            recon, _, (latent_basal, _, _) = model.predict(
                genes=b_genes,
                drugs_idx=b_didx,
                dosages=b_dose,
                covariates=[b_cov_oh],
                return_latent_basal=True,
            )
            mean = recon[:, :n_genes]
            var = recon[:, n_genes:].clamp_min(1e-6)
            recon_loss = model.loss_autoencoder(mean, b_genes, var)

            # Drug adversary target (multi-hot; zeros for control cells)
            adv_drug_pred = model.adversary_drugs(latent_basal)
            drug_targets = torch.zeros(
                b_genes.size(0), n_drugs, device=device, dtype=torch.float32
            )
            treated_rows = b_dose > 0
            if treated_rows.any():
                drug_targets[treated_rows, b_didx[treated_rows]] = 1.0
            adv_drug_loss = model.loss_adversary_drugs(adv_drug_pred, drug_targets)

            adv_cov_pred = model.adversary_covariates[0](latent_basal)
            adv_cov_loss = model.loss_adversary_covariates[0](adv_cov_pred, b_cov)

            if global_step % adv_steps == 0:
                opt_adv.zero_grad()
                g_drug = torch.autograd.grad(
                    adv_drug_pred.sum(), latent_basal, create_graph=True
                )[0]
                g_cov = torch.autograd.grad(
                    adv_cov_pred.sum(), latent_basal, create_graph=True
                )[0]
                loss_adv = (
                    adv_drug_loss
                    + adv_cov_loss
                    + pen_adv * ((g_drug**2).mean() + (g_cov**2).mean())
                )
                if torch.isfinite(loss_adv):
                    loss_adv.backward()
                    opt_adv.step()
            else:
                opt_ae.zero_grad()
                opt_dos.zero_grad()
                loss_ae = recon_loss - reg_adv * adv_drug_loss - adv_cov_loss
                if torch.isfinite(loss_ae):
                    loss_ae.backward()
                    torch.nn.utils.clip_grad_norm_(ae_params, 1.0)
                    torch.nn.utils.clip_grad_norm_(doser_params, 1.0)
                    opt_ae.step()
                    opt_dos.step()

            global_step += 1

        sched_ae.step()
        sched_adv.step()
        sched_dos.step()

        # Validation reconstruction loss
        model.eval()
        val_losses = []
        with torch.no_grad():
            for b_genes, b_didx, b_dose, b_cov in va_loader:
                b_genes = b_genes.to(device)
                b_didx = b_didx.to(device)
                b_dose = b_dose.to(device)
                b_cov = b_cov.to(device)
                b_cov_oh = torch.nn.functional.one_hot(b_cov, num_classes=n_cov).float()
                recon, _ = model.predict(
                    genes=b_genes,
                    drugs_idx=b_didx,
                    dosages=b_dose,
                    covariates=[b_cov_oh],
                )
                mean = recon[:, :n_genes]
                var = recon[:, n_genes:].clamp_min(1e-6)
                val_losses.append(float(model.loss_autoencoder(mean, b_genes, var).item()))
        val_loss = float(np.mean(val_losses)) if val_losses else float("inf")
        if val_loss < best_val - 1e-4:
            best_val = val_loss
            best_state = copy.deepcopy(model.state_dict())
            bad_epochs = 0
        else:
            bad_epochs += 1
            if bad_epochs >= cfg.patience:
                break

    model.load_state_dict(best_state)
    model.eval()

    # ── Prospective held-out prediction from matched unperturbed control cells ──
    ctrl_by_ct = {
        ct: train_expr[(train_drugs == control_value) & (train_cell_types == ct)]
        for ct in cell_types_sorted
        if ((train_drugs == control_value) & (train_cell_types == ct)).any()
    }
    heldout_d_idx = drug_to_idx[heldout_drug.strip()]
    pred_expr = np.zeros((len(heldout_cell_types), n_genes), dtype=np.float32)

    with torch.no_grad():
        for ct in sorted(set(heldout_cell_types)):
            ct_mask = heldout_cell_types == ct
            n_ct = int(ct_mask.sum())
            if n_ct == 0 or ct not in ctrl_by_ct:
                continue
            pool = ctrl_by_ct[ct]
            sampled_ctrl = pool[rng.integers(0, len(pool), size=n_ct)]
            ct_id = ct_to_idx[ct]

            out_chunks = []
            for start in range(0, n_ct, cfg.batch_size):
                end = min(start + cfg.batch_size, n_ct)
                bsz = end - start
                g_t = torch.as_tensor(
                    sampled_ctrl[start:end], dtype=torch.float32, device=device
                )
                d_t = torch.full((bsz,), heldout_d_idx, dtype=torch.long, device=device)
                dose_t = torch.ones((bsz,), dtype=torch.float32, device=device)
                cov_oh = torch.zeros((bsz, n_cov), dtype=torch.float32, device=device)
                cov_oh[:, ct_id] = 1.0
                recon, _ = model.predict(
                    genes=g_t, drugs_idx=d_t, dosages=dose_t, covariates=[cov_oh]
                )
                out_chunks.append(recon[:, :n_genes].cpu().numpy())
            pred_expr[ct_mask] = np.concatenate(out_chunks, axis=0)

    del model
    gc.collect()
    if device.type == "cuda":
        torch.cuda.empty_cache()
    elif device.type == "mps":
        torch.mps.empty_cache()

    pred_expr = np.clip(pred_expr, 0.0, None)
    return pred_expr, {"best_val_nll": best_val, "n_train_cells": int(n_tr_cells)}
