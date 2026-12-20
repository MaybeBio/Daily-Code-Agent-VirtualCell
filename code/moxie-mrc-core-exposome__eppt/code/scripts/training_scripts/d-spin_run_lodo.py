"""Leave-One-Drug-Out (LODO) evaluation for EPPT on D-SPIN PBMC.

Adaptation of scripts/training_scripts/sciplex-3_run_lodo.py to the d-spin
processed h5ad (obs: condition_merged / sample_batch / cell_type_bin) with
per-cell-type BulkFormer routing (CD8T / CD4T / Myeloid / BCell).

Differences from the SciPlex runner:
  * LFC vocabulary: condition_merged, CONTROL, sample_batch, cell_type_bin.
  * Single drug list from d-spin_drug_split.json (the 180 conditions with a
    CTD gene list).
  * CTD gene lists come straight from CTD_DIR: one CSV per drug named
    '<drug label>.csv' with a 'Gene Symbol' column (both asserted).
    No column renaming, no stem matching.

Usage:
    python scripts/training_scripts/d-spin_run_lodo.py
    python scripts/training_scripts/d-spin_run_lodo.py --drugs Dasatinib Gefitinib
    python scripts/training_scripts/d-spin_run_lodo.py --dry-run
    python scripts/training_scripts/d-spin_run_lodo.py --resume-from Dasatinib
"""

import argparse
import csv
import getpass
import json
import os
import sys
import time
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional

import numpy as np
import torch
import torch.nn as nn

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

from eppt.model import EPPTModel
from eppt.data import EPPTDataLoader, SplitConfig, LoaderConfig, assign_splits
from eppt.splits import build_perturbation_stratified_split
from eppt.train import TrainConfig, Trainer
from eppt.utils import compute_split_lfc_targets, load_scgpt_embeddings
from eppt.context_models.load_gnn_bulk import GNNBulkConfig, GNNBulkEmbedding

import wandb

# ── Paths
H5AD_PATH = "path/to/d-spin_processed.h5ad"
SPLIT_JSON = "path/to/d-spin_drug_split.json"
CHECKPOINT_DIR = "path/to/lodo"
CTD_DIR = "path/to/CTD_DIR"

# GNN embeddings
STRING_NPZ = "path/to/final_embeddings.npz"
TRRUST_NPZ = "path/to/final_embeddings.npz"

# BulkFormer embeddings per cell_type_bin (keys MUST match cell_type_bin values)
BULKFORMER_DIR = "path/to/ready"
BULKFORMER_PATHS = {
    ct: os.path.join(BULKFORMER_DIR, f"{ct}_gene_embeddings.npz")
    for ct in ("CD8T", "CD4T", "Myeloid", "B_cell")
}

# scGPT embeddings cache
SCGPT_CACHE = "path/to/dspin_scgpt_embeddings.npz"

# ── obs vocabulary of d-spin_processed.h5ad ───────────────────────────
CONDITION_COL = "condition_merged"
CONTROL_VALUE = "CONTROL"
SAMPLE_COL = "sample_batch"
CELLTYPE_COL = "cell_type_coarse"


# ── Result containers ──────────────────────────────────────────────────
@dataclass
class FoldResult:
    held_out_drug: str
    n_train_cells: int
    n_heldout_cells: int
    n_training_drugs: int
    heldout_mse: float
    heldout_huber: float
    heldout_mse_per_sample_mean: float
    heldout_mse_per_sample_std: float
    heldout_per_celltype: Dict[str, Dict[str, float]]
    baseline_zero_mse: float
    baseline_mean_mse: float
    train_drugs_test_mse: float
    train_seconds: float
    eval_seconds: float


# ── CTD gene lists ─────────────────────────────────────────────────────
def build_composite_dict(drug_names: List[str]) -> Dict[str, str]:
    """Map drug -> CTD csv path in CTD_DIR.

    CTD_DIR holds one CSV per drug, named '<drug label>.csv', with a
    'Gene Symbol' column. Both are asserted — no renaming, no stem matching.
    """
    composite_dict = {}
    problems = []
    for drug in drug_names:
        path = os.path.join(CTD_DIR, f"{drug}.csv")
        if not os.path.exists(path):
            problems.append(f"  missing file: {path}")
            continue
        with open(path, newline="", encoding="utf-8-sig") as fh:
            header = next(csv.reader(fh), [])
        if "Gene Symbol" not in header:
            problems.append(f"  missing 'Gene Symbol' column: {path} (has: {header})")
            continue
        composite_dict[drug] = path
    if problems:
        raise FileNotFoundError("CTD_DIR check failed:\n" + "\n".join(problems))
    return composite_dict


# ── Metrics ────────────────────────────────────────────────────────────
def compute_per_sample_mse(pred: torch.Tensor, target: torch.Tensor) -> np.ndarray:
    return ((pred - target) ** 2).mean(dim=1).cpu().numpy()


def _pearson(a: np.ndarray, b: np.ndarray) -> float:
    a = a.ravel().astype(np.float64)
    b = b.ravel().astype(np.float64)
    if a.size < 2 or a.std() == 0 or b.std() == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def evaluate_on_cells(
    model: EPPTModel,
    cell_x: torch.Tensor,
    cell_y: torch.Tensor,
    perturb_idx: torch.Tensor,
    gnn_x,
    device: torch.device,
    cell_line_idx: Optional[torch.Tensor] = None,
    idx_to_tissue: Optional[Dict[int, str]] = None,
    batch_size: int = 256,
    ctrl_matrix: Optional[torch.Tensor] = None,
) -> Dict[str, float]:
    """Run inference on a set of cells and compute metrics (per-cell-type
    Pearson/cosine included when cell_line_idx is provided)."""
    model.eval()
    mse_fn = nn.MSELoss(reduction="sum")
    huber_fn = nn.HuberLoss(reduction="sum")

    all_preds = []
    total_mse = 0.0
    total_huber = 0.0
    total_elements = 0

    has_bulkformer = isinstance(gnn_x, dict)

    with torch.no_grad():
        n = cell_x.size(0)
        for start in range(0, n, batch_size):
            end = min(start + batch_size, n)
            x = cell_x[start:end].to(device)
            y = cell_y[start:end].to(device)
            pidx = perturb_idx[start:end].to(device)

            ctrl = (
                ctrl_matrix[cell_line_idx[start:end]].to(device)
                if ctrl_matrix is not None and cell_line_idx is not None
                else None
            )
            if has_bulkformer and cell_line_idx is not None:
                cli = cell_line_idx[start:end].to(device)
                B = x.size(0)
                pred_out = x.new_empty(B, y.size(1))
                for cl_id in cli.unique():
                    mask = cli == cl_id
                    tissue = idx_to_tissue[cl_id.item()]
                    gnn_tissue = gnn_x[tissue]
                    pred_sub, _ = model(
                        x[mask],
                        gnn_tissue,
                        pidx[mask],
                        ctrl=ctrl[mask] if ctrl is not None else None,
                    )
                    pred_out[mask] = pred_sub
                pred = pred_out
            else:
                pred, _ = model(x, gnn_x, pidx, ctrl=ctrl)

            all_preds.append(pred.cpu())
            total_mse += mse_fn(pred, y).item()
            total_huber += huber_fn(pred, y).item()
            total_elements += y.numel()

    all_preds_cat = torch.cat(all_preds, dim=0)
    all_targets = cell_y
    per_sample = compute_per_sample_mse(all_preds_cat, all_targets)

    per_celltype: Dict[str, Dict[str, float]] = {}
    if cell_line_idx is not None and idx_to_tissue is not None:
        cli_np = np.asarray(cell_line_idx)
        for i, name in sorted(idx_to_tissue.items()):
            m = torch.from_numpy(cli_np == i)
            if not bool(m.any()):
                continue
            p = all_preds_cat[m].numpy()
            t = all_targets[m].numpy()
            mp, mt = p.mean(axis=0), t.mean(axis=0)
            denom = float(np.linalg.norm(mp) * np.linalg.norm(mt))
            per_celltype[name] = {
                "pearson": _pearson(p, t),
                "cosine": float(mp @ mt / denom) if denom > 0 else float("nan"),
            }

    return {
        "mse": total_mse / total_elements,
        "huber": total_huber / total_elements,
        "per_sample_mse_mean": float(per_sample.mean()),
        "per_sample_mse_std": float(per_sample.std()),
        "per_celltype": per_celltype,
    }


# ── One LODO fold ──────────────────────────────────────────────────────
def run_lodo_fold(
    held_out_drug: str,
    all_drugs: List[str],
    adata,
    sc_embeddings: np.ndarray,
    embedding_dim: int,
    split_labels_all: Optional[np.ndarray] = None,
    checkpoint_root: Optional[str] = None,
    n_epochs: int = 25,
    lr: float = 1e-4,
    batch_size: int = 64,
    dry_run: bool = False,
) -> Optional[FoldResult]:
    training_drugs = [d for d in all_drugs if d != held_out_drug]
    fold_dir = os.path.join(
        checkpoint_root or CHECKPOINT_DIR, _safe_name(held_out_drug)
    )
    os.makedirs(fold_dir, exist_ok=True)

    print(f"\n{'=' * 70}")
    print(f"LODO FOLD: held out = {held_out_drug}")
    print(f"Training on {len(training_drugs)} conditions")
    print(f"{'=' * 70}")

    if dry_run:
        drug_set = set(training_drugs)
        train_mask = (adata.obs[CONDITION_COL] == CONTROL_VALUE) | (
            adata.obs[CONDITION_COL].isin(drug_set)
        )
        heldout_mask = adata.obs[CONDITION_COL] == held_out_drug
        print(f"  Train cells: {train_mask.sum():,}")
        print(f"  Held-out cells: {heldout_mask.sum():,}")
        return None

    # ── 1. CTD dicts (all drugs — the eval needs the held-out column) ──
    all_composite_dict = build_composite_dict(all_drugs)

    # ── 2. Split into training / held-out ──────────────────────────────
    drug_set = set(training_drugs)
    train_mask = (adata.obs[CONDITION_COL] == CONTROL_VALUE) | (
        adata.obs[CONDITION_COL].isin(drug_set)
    )
    heldout_mask = adata.obs[CONDITION_COL] == held_out_drug

    train_idx = np.where(train_mask)[0]
    heldout_idx = np.where(heldout_mask)[0]
    print(f"  Training cells: {len(train_idx):,}")
    print(f"  Held-out cells: {len(heldout_idx):,}")
    if len(heldout_idx) == 0:
        raise ValueError(f"No cells found for held-out drug '{held_out_drug}'")

    adata_train = adata[train_idx].copy()
    adata_heldout = adata[heldout_idx].copy()
    sc_emb_train = sc_embeddings[train_idx]
    sc_emb_heldout = sc_embeddings[heldout_idx]

    # ── 3. GNN + BulkFormer bundle (all drugs' masks) ──────────────────
    gnn_config = GNNBulkConfig(
        main_gnn_embeddings_paths={"STRING GNN": STRING_NPZ, "TRRUST GNN": TRRUST_NPZ},
        composite_exposure_dictionary=all_composite_dict,
        bulkformer_embeddings_paths=BULKFORMER_PATHS,
    )
    gnn_model = GNNBulkEmbedding(gnn_config)
    gnn_bundle = gnn_model.load_filter_gnn()

    bf_gnn_x = {
        tissue: torch.cat([gnn_bundle.embeddings, bf_emb], dim=-1)
        for tissue, bf_emb in gnn_bundle.bulkformer_embeddings.items()
    }
    full_gnn_concat_dim = next(iter(bf_gnn_x.values())).shape[-1]

    obs_bins = set(adata.obs[CELLTYPE_COL].astype(str).unique())
    missing_bf = sorted(obs_bins - set(bf_gnn_x))
    if missing_bf:
        raise ValueError(
            f"No BulkFormer embeddings for cell_type_bin(s) {missing_bf}; "
            f"expected files {sorted(BULKFORMER_PATHS)}"
        )

    # ── 4. LFC targets (split-aware, train-only control reference) ─────
    split_config = SplitConfig(train_split=0.7, batch_size=batch_size, seed=42)
    train_sample_ids = np.asarray(adata_train.obs[SAMPLE_COL], dtype=str)
    # Per-cell stratified labels (balanced within every
    # condition x sample_batch x cell_type_bin stratum), computed ONCE over the
    # full dataset in main() and sliced here — so every LODO fold sees the
    # identical assignment for shared drugs and every perturbation keeps ~70%
    # of its cells in train (the sample-level shuffle cannot: 180/181
    # conditions have a single sample_batch, making it a drug-level split).
    if split_labels_all is not None:
        train_split_labels = split_labels_all[train_idx]
    else:
        # Legacy sample mode: seeded 70/15/15 over unique sample_batch IDs —
        # byte-identical to the pre-flag behaviour (one shuffle, same seed).
        train_split_labels = assign_splits(train_sample_ids, split_config)
    split_masks = {
        name: train_split_labels == name for name in ("train", "val", "test")
    }

    # Cells per (cell_type_bin x split) in the training pool — per-fold split
    # balance view (held-out drug cells are part of no split).
    train_ct = np.asarray(adata_train.obs[CELLTYPE_COL], dtype=str)
    print("  Cells per cell_type_bin x split (training pool):")
    for bin_name in sorted(set(train_ct)):
        bin_mask = train_ct == bin_name
        counts = {
            s: int((train_split_labels[bin_mask] == s).sum())
            for s in ("train", "val", "test")
        }
        print(
            f"    {bin_name:<10} train={counts['train']:>7,} "
            f"val={counts['val']:>6,} test={counts['test']:>6,}"
        )
    totals = {s: int((train_split_labels == s).sum()) for s in ("train", "val", "test")}
    print(
        f"    {'TOTAL':<10} train={totals['train']:>7,} "
        f"val={totals['val']:>6,} test={totals['test']:>6,}"
    )

    cell_y_train, ctrl_ref = compute_split_lfc_targets(
        adata=adata_train,
        condition_col=CONDITION_COL,
        control_value=CONTROL_VALUE,
        perturbed_value=training_drugs,
        sample_col=SAMPLE_COL,
        celltype_col=CELLTYPE_COL,
        split_masks=split_masks,
        return_control=True,
    )

    # Held-out LFC: held-out cells only, referenced to train-split controls.
    train_control_local = split_masks["train"] & (
        np.asarray(adata_train.obs[CONDITION_COL], dtype=str) == CONTROL_VALUE
    )
    train_control_idx = train_idx[train_control_local]
    eval_idx = np.concatenate([train_control_idx, heldout_idx])
    eval_adata = adata[eval_idx].copy()
    n_train_controls = len(train_control_idx)
    eval_split_masks = {
        "train": np.arange(len(eval_idx)) < n_train_controls,
        "heldout": np.arange(len(eval_idx)) >= n_train_controls,
    }
    eval_lfc = compute_split_lfc_targets(
        adata=eval_adata,
        condition_col=CONDITION_COL,
        control_value=CONTROL_VALUE,
        perturbed_value=[held_out_drug],
        sample_col=SAMPLE_COL,
        celltype_col=CELLTYPE_COL,
        split_masks=eval_split_masks,
    )
    cell_y_heldout = eval_lfc[n_train_controls:]

    # ── 5. Compound mask with control column ───────────────────────────
    compound_mask = gnn_bundle.compound_mask
    control_col = torch.zeros(compound_mask.shape[0], 1)
    compound_mask = torch.cat([compound_mask, control_col], dim=1)
    control_idx = compound_mask.shape[1] - 1

    perturb_name_to_idx = {name: i for i, name in enumerate(gnn_bundle.compound_names)}

    train_perturb_str = np.asarray(adata_train.obs[CONDITION_COL], dtype=str)
    train_perturb_idx = torch.tensor(
        [perturb_name_to_idx.get(d, control_idx) for d in train_perturb_str],
        dtype=torch.long,
    )
    heldout_perturb_str = np.asarray(adata_heldout.obs[CONDITION_COL], dtype=str)
    heldout_perturb_idx = torch.tensor(
        [perturb_name_to_idx.get(d, control_idx) for d in heldout_perturb_str],
        dtype=torch.long,
    )

    # ── 6. Cell-type-bin routing ───────────────────────────────────────
    bins = sorted(adata_train.obs[CELLTYPE_COL].dropna().astype(str).unique())
    cl_to_idx = {b: i for i, b in enumerate(bins)}

    train_cell_line_idx = torch.tensor(
        [cl_to_idx.get(str(b), 0) for b in adata_train.obs[CELLTYPE_COL]],
        dtype=torch.long,
    )
    heldout_cell_line_idx = torch.tensor(
        [cl_to_idx.get(str(b), 0) for b in adata_heldout.obs[CELLTYPE_COL]],
        dtype=torch.long,
    )
    idx_to_tissue = {i: b for b, i in cl_to_idx.items()}

    missing_ctrl = [b for b in bins if b not in ctrl_ref]
    if missing_ctrl:
        raise ValueError(
            f"No train-split {CONTROL_VALUE} reference for bins: {missing_ctrl}"
        )
    ctrl_matrix = torch.stack(
        [
            torch.as_tensor(ctrl_ref[b], dtype=torch.float32)
            for b in sorted(cl_to_idx, key=cl_to_idx.get)
        ]
    )  # [n_bins, n_genes]

    # ── 7. DataLoaders for training ────────────────────────────────────
    loader_config = LoaderConfig(pin_mem=True, num_workers=4)

    eppt_dataloader = EPPTDataLoader(
        cell_x=torch.tensor(sc_emb_train, dtype=torch.float32),
        cell_y=cell_y_train,
        perturb_idx=train_perturb_idx,
        sample_ids=train_sample_ids,
        split_config=split_config,
        loader_config=loader_config,
        metadata={
            "perturbation": train_perturb_str,
            CELLTYPE_COL: np.asarray(adata_train.obs[CELLTYPE_COL], dtype=str),
        },
        cell_line_idx=train_cell_line_idx,
        cell_split_labels=train_split_labels,
    )
    if not np.array_equal(
        eppt_dataloader._sample_split == "train", split_masks["train"]
    ) or not np.array_equal(
        eppt_dataloader._sample_split == "test", split_masks["test"]
    ):
        raise RuntimeError(
            "EPPTDataLoader split drifted from the split used to compute LFC targets."
        )
    eppt_dataloader.save_split_report(fold_dir)

    # MI weighting is being removed from the pipeline; Trainer accepts None.
    mi_weights = None

    # ── 8. Model ───────────────────────────────────────────────────────
    eppt_model = EPPTModel(
        compound_mask=compound_mask,
        embedding_dim=embedding_dim,
        gnn_concat_dim=full_gnn_concat_dim,
        n_genes=adata_train.n_vars,
    )

    # ── 9. Train (single phase) ────────────────────────────────────────
    t_train_start = time.time()

    checkpoint = os.path.join(fold_dir, "checkpoint.pt")
    train_config = TrainConfig(
        embedding_dim=embedding_dim,
        n_genes=adata_train.n_vars,
        n_epochs=n_epochs,
        learning_rate=lr,
    )

    print(f"\n  Training ({n_epochs} epochs, lr={lr})...")
    trainer = Trainer(
        model=eppt_model,
        dataloader=eppt_dataloader,
        gnn_x=bf_gnn_x,
        checkpoint_path=checkpoint,
        train_config=train_config,
        mi_weights=mi_weights,
        ctrl_matrix=ctrl_matrix,
    )
    trainer.idx_to_tissue = {i: b for b, i in cl_to_idx.items() if b in bf_gnn_x}
    trainer.train()
    wandb.unwatch(trainer.model)
    wandb.finish()

    t_train = time.time() - t_train_start

    # ── 10. Evaluate ───────────────────────────────────────────────────
    t_eval_start = time.time()

    eppt_model.load_state_dict(torch.load(checkpoint, weights_only=True))
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    eppt_model = eppt_model.to(device)
    bf_gnn_x_dev = {k: v.to(device) for k, v in bf_gnn_x.items()}

    heldout_metrics = evaluate_on_cells(
        model=eppt_model,
        cell_x=torch.tensor(sc_emb_heldout, dtype=torch.float32),
        cell_y=cell_y_heldout,
        perturb_idx=heldout_perturb_idx,
        gnn_x=bf_gnn_x_dev,
        device=device,
        cell_line_idx=heldout_cell_line_idx,
        idx_to_tissue=idx_to_tissue,
        ctrl_matrix=ctrl_matrix,
    )

    # Training-drugs test split (sanity check). 5 tensors => has cell_line_idx.
    test_ds = eppt_dataloader.test_dataset
    if len(test_ds) > 0:
        if len(test_ds.tensors) == 5:
            t_x, t_y, t_pidx, _, t_cli = test_ds.tensors
        else:
            t_x, t_y, t_pidx, _ = test_ds.tensors
            t_cli = None
        train_test_metrics = evaluate_on_cells(
            model=eppt_model,
            cell_x=t_x,
            cell_y=t_y,
            perturb_idx=t_pidx,
            gnn_x=bf_gnn_x_dev,
            device=device,
            cell_line_idx=t_cli,
            idx_to_tissue=idx_to_tissue,
            ctrl_matrix=ctrl_matrix,
        )
        train_test_mse = train_test_metrics["mse"]
    else:
        train_test_mse = float("nan")

    # Baselines on held-out drug
    baseline_zero_mse = float((cell_y_heldout**2).mean())
    train_perturbed_mask = train_perturb_str != CONTROL_VALUE
    if train_perturbed_mask.any():
        train_mean_lfc = cell_y_train[train_perturbed_mask].mean(dim=0)
        baseline_mean_mse = float(((cell_y_heldout - train_mean_lfc) ** 2).mean())
    else:
        baseline_mean_mse = float("nan")

    t_eval = time.time() - t_eval_start

    result = FoldResult(
        held_out_drug=held_out_drug,
        n_train_cells=len(train_idx),
        n_heldout_cells=len(heldout_idx),
        n_training_drugs=len(training_drugs),
        heldout_mse=heldout_metrics["mse"],
        heldout_huber=heldout_metrics["huber"],
        heldout_mse_per_sample_mean=heldout_metrics["per_sample_mse_mean"],
        heldout_mse_per_sample_std=heldout_metrics["per_sample_mse_std"],
        heldout_per_celltype=heldout_metrics["per_celltype"],
        baseline_zero_mse=baseline_zero_mse,
        baseline_mean_mse=baseline_mean_mse,
        train_drugs_test_mse=train_test_mse,
        train_seconds=t_train,
        eval_seconds=t_eval,
    )

    with open(os.path.join(fold_dir, "fold_result.json"), "w") as f:
        json.dump(asdict(result), f, indent=2)

    print(f"\n  ── {held_out_drug} Results ──")
    print(f"  Held-out MSE:       {result.heldout_mse:.6f}")
    print(f"  Held-out Huber:     {result.heldout_huber:.6f}")
    for ct, m in sorted(result.heldout_per_celltype.items()):
        print(f"    {ct:8s} pearson={m['pearson']:+.4f}  cosine={m['cosine']:+.4f}")
    print(f"  Baseline (zero):    {result.baseline_zero_mse:.6f}")
    print(f"  Baseline (mean):    {result.baseline_mean_mse:.6f}")
    print(f"  Train test MSE:     {result.train_drugs_test_mse:.6f}")
    print(f"  Train time:         {t_train:.0f}s | Eval time: {t_eval:.0f}s")

    return result


def _safe_name(drug: str) -> str:
    return (
        drug.strip()
        .replace("/", "_")
        .replace("?", "")
        .replace(" ", "_")
        .replace("(", "")
        .replace(")", "")[:60]
    )


def print_summary_table(results: List[FoldResult]):
    print(f"\n{'=' * 90}")
    print("LODO SUMMARY")
    print(f"{'=' * 90}")
    print(
        f"{'Drug':<40} {'EPPT MSE':>10} {'Zero MSE':>10} {'Mean MSE':>10} {'Δ vs Zero':>10}"
    )
    print(f"{'-' * 40} {'-' * 10} {'-' * 10} {'-' * 10} {'-' * 10}")

    for r in sorted(results, key=lambda x: x.heldout_mse):
        delta = r.heldout_mse - r.baseline_zero_mse
        marker = "✓" if r.heldout_mse < r.baseline_zero_mse else "✗"
        print(
            f"{r.held_out_drug:<40} {r.heldout_mse:>10.6f} {r.baseline_zero_mse:>10.6f} "
            f"{r.baseline_mean_mse:>10.6f} {delta:>+10.6f} {marker}"
        )

    eppt_mses = [r.heldout_mse for r in results]
    zero_mses = [r.baseline_zero_mse for r in results]
    mean_mses = [r.baseline_mean_mse for r in results]

    print(f"{'-' * 90}")
    print(
        f"{'MEAN':<40} {np.mean(eppt_mses):>10.6f} {np.mean(zero_mses):>10.6f} "
        f"{np.mean(mean_mses):>10.6f}"
    )
    print(
        f"{'STD':<40} {np.std(eppt_mses):>10.6f} {np.std(zero_mses):>10.6f} "
        f"{np.std(mean_mses):>10.6f}"
    )
    n_beat_zero = sum(1 for r in results if r.heldout_mse < r.baseline_zero_mse)
    n_beat_mean = sum(1 for r in results if r.heldout_mse < r.baseline_mean_mse)
    print(f"\nEPPT beats zero baseline: {n_beat_zero}/{len(results)} folds")
    print(f"EPPT beats mean baseline: {n_beat_mean}/{len(results)} folds")


def main():
    parser = argparse.ArgumentParser(description="EPPT LODO evaluation on D-SPIN")
    parser.add_argument("--drugs", nargs="*", default=None, help="Drugs to hold out")
    parser.add_argument("--resume-from", type=str, default=None)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--epochs", type=int, default=25)
    parser.add_argument("--lr", type=float, default=1e-4)
    parser.add_argument("--batch-size", type=int, default=64)
    parser.add_argument(
        "--split-mode",
        choices=["sample", "cell"],
        default="sample",
        help=(
            "'sample' = legacy seeded 70/15/15 over sample_batch IDs (default, "
            "pre-flag behaviour — sciplex-3-style per-sample splitting); "
            "'cell' = balanced per-cell stratified split with every "
            "perturbation present in train/val/test at ~70/15/15."
        ),
    )
    parser.add_argument(
        "--control-test-holdout",
        type=float,
        default=0.15,
        help=(
            "Only with --split-mode cell: fraction of CONTROL cells "
            "sequestered to the test split only (clean negative-control "
            "panel). The remaining controls follow the normal split so train "
            "keeps the control reference cells."
        ),
    )
    parser.add_argument(
        "--checkpoint-dir",
        default=CHECKPOINT_DIR,
        help=(
            "Root directory for per-fold outputs. Point cell-mode runs at a "
            "new directory so they do not overwrite sample-mode fold results."
        ),
    )
    args = parser.parse_args()

    # ── LODO candidates from d-spin_drug_split.json (single list) ──────
    with open(SPLIT_JSON) as f:
        split = json.load(f)
    eligible = sorted(split["drugs"])
    print(f"LODO drugs in {SPLIT_JSON}: {len(eligible)}")

    if args.drugs:
        holdout_drugs = args.drugs
        for d in holdout_drugs:
            if d not in eligible:
                print(f"WARNING: '{d}' not in drug list. Available drugs:")
                for ad in eligible:
                    print(f"  {ad}")
                return
    else:
        holdout_drugs = eligible

    if args.resume_from:
        holdout_drugs = [
            d for d in holdout_drugs if _safe_name(d) >= _safe_name(args.resume_from)
        ]

    print(f"LODO: {len(holdout_drugs)} folds")
    for i, d in enumerate(holdout_drugs):
        print(f"  [{i + 1}] {d}")

    if args.dry_run:
        print("\n(Dry run — checking cell counts...)")
    else:
        wandb.login(key=getpass.getpass("Enter W&B API key: "))

    print("\nLoading scGPT embeddings...")
    sc_embeddings, embedding_dim, adata = load_scgpt_embeddings(
        h5ad_path=H5AD_PATH,
        cache_path=SCGPT_CACHE,
    )

    if args.split_mode == "cell":
        # Balanced per-cell split, computed once so every fold shares it.
        print(
            f"Split mode: CELL — balanced stratified 70/15/15 per stratum, "
            f"{args.control_test_holdout:.0%} of CONTROL sequestered to test only"
        )
        split_labels_all = build_perturbation_stratified_split(
            perturbations=np.asarray(adata.obs[CONDITION_COL], dtype=str),
            sample_ids=np.asarray(adata.obs[SAMPLE_COL], dtype=str),
            cell_types=np.asarray(adata.obs[CELLTYPE_COL], dtype=str),
            cell_ids=np.asarray(adata.obs["cell_barcode"], dtype=str),
            seed=42,
            control_value=CONTROL_VALUE,
            control_test_holdout=args.control_test_holdout,
        )
    else:
        print(
            "Split mode: SAMPLE — legacy seeded 70/15/15 over sample_batch IDs "
            "(pre-flag behaviour)"
        )
        split_labels_all = None

    checkpoint_dir = args.checkpoint_dir
    os.makedirs(checkpoint_dir, exist_ok=True)

    results: List[FoldResult] = []
    for i, drug in enumerate(holdout_drugs):
        print(f"\n{'#' * 70}")
        print(f"FOLD {i + 1}/{len(holdout_drugs)}: {drug}")
        print(f"{'#' * 70}")

        result = run_lodo_fold(
            held_out_drug=drug,
            all_drugs=eligible,
            adata=adata,
            sc_embeddings=sc_embeddings,
            embedding_dim=embedding_dim,
            split_labels_all=split_labels_all,
            checkpoint_root=checkpoint_dir,
            n_epochs=args.epochs,
            lr=args.lr,
            batch_size=args.batch_size,
            dry_run=args.dry_run,
        )
        if result is not None:
            results.append(result)

    if results:
        print_summary_table(results)
        summary_path = os.path.join(checkpoint_dir, "lodo_summary.json")
        with open(summary_path, "w") as f:
            json.dump([asdict(r) for r in results], f, indent=2)
        print(f"\nResults saved to {summary_path}")


if __name__ == "__main__":
    main()
