"""Leave-One-Drug-Out (LODO) evaluation for EPPT.

For each drug in a selected subset, trains EPPT on all *other* drugs and
evaluates on the held-out drug's cells.  Reports per-drug MSE, Huber loss,
and comparison against trivial baselines (predict-zero, training-set mean).

Usage:
    # Run LODO on all high-data drugs (default)
    python scripts/training_scripts/run_lodo.py

    # Run on a custom subset
    python scripts/training_scripts/run_lodo.py --drugs "(+)-JQ1" "Resveratrol" "MC1568"

    # Skip MI weights for faster iteration
    python scripts/training_scripts/run_lodo.py --no-mi-weights

    # Resume from a specific fold
    python scripts/training_scripts/run_lodo.py --resume-from "Resveratrol"

    # Dry run — print plan without training
    python scripts/training_scripts/run_lodo.py --dry-run
"""

import json
import os
import sys
import argparse
import time
import re
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional

import numpy as np
import torch
import torch.nn as nn

# Add src to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

from eppt.model import EPPTModel
from eppt.data import EPPTDataLoader, SplitConfig, LoaderConfig, assign_splits
from eppt.train import TrainConfig, Trainer
from eppt.utils import (
    compute_split_lfc_targets,
    load_scgpt_embeddings,
)
from eppt.context_models.load_gnn_bulk import GNNBulkConfig, GNNBulkEmbedding

import wandb
import getpass

# Paths ──
H5AD_PATH = "path/to/sciplex3_processed.h5ad"
GENELIST_DIR = "path/to/ctd_genelists_renamed"
SPLIT_JSON = "path/to/sciplex_drug_split.json"
CHECKPOINT_DIR = "path/to/checkpoints"

# GNN embeddings
STRING_NPZ = "path/to/final_embeddings.npz"
TRRUST_NPZ = "path/to/final_embeddings.npz"

# Bulk embeddings
A549 = "path/to/A549_gene_embeddings.npz"
K562 = "path/to/K562_gene_embeddings.npz"
MCF7 = "path/to/MCF7_gene_embeddings.npz"

# scGPT embeddings
SCGPT_EMBEDDINGS_PATH = "path/to/scgpt_embeddings.npz"


# ── Result containers ──────────────────────────────────────────────────
@dataclass
class FoldResult:
    held_out_drug: str
    n_train_cells: int
    n_heldout_cells: int
    n_training_drugs: int
    # Held-out drug metrics
    heldout_mse: float
    heldout_huber: float
    heldout_mse_per_sample_mean: float
    heldout_mse_per_sample_std: float
    # Baselines on held-out drug
    baseline_zero_mse: float
    baseline_mean_mse: float
    # Training-set metrics (for sanity check)
    train_drugs_test_mse: float
    # Timing
    train_seconds: float
    eval_seconds: float


def build_gene_list_dicts(drug_names: List[str], genelist_dir: str) -> Dict[str, str]:
    """Build composite_exposure_dictionary for given drugs."""
    composite_dict = {}
    for drug in drug_names:
        base_drug = re.sub(r"_CD3$", "", drug)
        safe_name = base_drug.strip().replace("/", "_").replace("?", "")
        csv_path = os.path.join(genelist_dir, f"{safe_name}_genelist.csv")
        if os.path.exists(csv_path):
            composite_dict[drug] = csv_path
        else:
            print(f"  WARNING: No CTD gene list for '{drug}' at {csv_path}")
    return composite_dict


def compute_per_sample_mse(pred: torch.Tensor, target: torch.Tensor) -> np.ndarray:
    """Per-sample MSE: mean over genes for each cell. Returns numpy array."""
    return ((pred - target) ** 2).mean(dim=1).cpu().numpy()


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
    """Run inference on a set of cells and compute metrics.

    gnn_x should already be on the correct device (single tensor or dict of tensors).
    Returns dict with mse, huber, per_sample_mse_mean, per_sample_mse_std.
    """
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
                # Sub-batch by cell line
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

    return {
        "mse": total_mse / total_elements,
        "huber": total_huber / total_elements,
        "per_sample_mse_mean": float(per_sample.mean()),
        "per_sample_mse_std": float(per_sample.std()),
    }


def run_lodo_fold(
    held_out_drug: str,
    all_drugs: List[str],
    adata,
    sc_embeddings: np.ndarray,
    embedding_dim: int,
    use_mi: bool = True,
    n_epochs_phase1: int = 15,
    n_epochs_phase2: int = 10,
    lr_phase1: float = 1e-4,
    lr_phase2: float = 1e-5,
    batch_size: int = 64,
    dry_run: bool = False,
) -> FoldResult:
    """Run one LODO fold: train on all_drugs minus held_out_drug, evaluate on held_out_drug."""

    training_drugs = [d for d in all_drugs if d != held_out_drug]
    fold_dir = os.path.join(CHECKPOINT_DIR, _safe_name(held_out_drug))
    os.makedirs(fold_dir, exist_ok=True)

    print(f"\n{'=' * 70}")
    print(f"LODO FOLD: held out = {held_out_drug}")
    print(f"Training on {len(training_drugs)} drugs")
    print(f"{'=' * 70}")

    if dry_run:
        # Count cells
        drug_set = set(training_drugs)
        train_mask = (adata.obs["perturbation"] == "control") | (
            adata.obs["perturbation"].isin(drug_set)
        )
        heldout_mask = adata.obs["perturbation"] == held_out_drug
        print(f"  Train cells: {train_mask.sum():,}")
        print(f"  Held-out cells: {heldout_mask.sum():,}")
        return None

    # ── 1. Build CTD dict for training drugs only ──────────────────────
    composite_dict = build_gene_list_dicts(training_drugs, GENELIST_DIR)

    # ── 2. Split adata into training set and held-out set ──────────────
    drug_set = set(training_drugs)
    train_mask = (adata.obs["perturbation"] == "control") | (
        adata.obs["perturbation"].isin(drug_set)
    )
    heldout_mask = adata.obs["perturbation"] == held_out_drug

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

    # ── 3. GNN loading (includes ALL drugs' CTD masks — needed for eval) ─
    # We load with all drugs so the compound_mask has the held-out drug's column
    all_composite_dict = build_gene_list_dicts(all_drugs, GENELIST_DIR)
    gnn_config = GNNBulkConfig(
        main_gnn_embeddings_paths={"STRING GNN": STRING_NPZ, "TRRUST GNN": TRRUST_NPZ},
        composite_exposure_dictionary=all_composite_dict,
        bulkformer_embeddings_paths={"A549": A549, "K562": K562, "MCF7": MCF7},
    )
    gnn_model = GNNBulkEmbedding(gnn_config)
    gnn_bundle = gnn_model.load_filter_gnn()

    # Build BulkFormer concat dict
    bf_gnn_x = {
        tissue: torch.cat([gnn_bundle.embeddings, bf_emb], dim=-1)
        for tissue, bf_emb in gnn_bundle.bulkformer_embeddings.items()
    }
    full_gnn_concat_dim = next(iter(bf_gnn_x.values())).shape[-1]

    # ── 4. LFC targets ────────────────────────────────────────────────
    # Training LFC: split-aware — perturbed means per plate split from that
    # split's plates only, train-only control reference (issue #001).
    split_config = SplitConfig(train_split=0.7, batch_size=batch_size, seed=42)
    train_sample_ids = np.asarray(adata_train.obs["plate"], dtype=str)
    split_labels = assign_splits(train_sample_ids, split_config)
    split_masks = {name: split_labels == name for name in ("train", "val", "test")}
    # assign_splits consumed the seeded shuffle — reset so the loader replays
    # the identical random split (3b9acd1 behaviour); the guard below verifies.
    split_config.rng = np.random.default_rng(split_config.seed)
    # The held-out eval below reuses this reference (same train-split controls),
    # so the matrix built after the cell-line routing serves train + eval alike.
    cell_y_train, ctrl_ref = compute_split_lfc_targets(
        adata=adata_train,
        condition_col="perturbation",
        control_value="control",
        perturbed_value=training_drugs,
        sample_col="plate",
        celltype_col="cell_line",
        split_masks=split_masks,
        return_control=True,
    )

    # Held-out LFC: estimate the held-out drug effect using its cells only,
    # referenced to controls from the phase-2 training plates only. Do not
    # compute a global LFC matrix before the split: that would let validation
    # and test control plates affect the evaluation target.
    train_control_local = split_masks["train"] & (
        np.asarray(adata_train.obs["perturbation"], dtype=str) == "control"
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
        condition_col="perturbation",
        control_value="control",
        perturbed_value=[held_out_drug],
        sample_col="plate",
        celltype_col="cell_line",
        split_masks=eval_split_masks,
    )
    cell_y_heldout = eval_lfc[n_train_controls:]

    # ── 5. Compound mask with control column ──────────────────────────
    compound_mask = gnn_bundle.compound_mask
    control_col = torch.zeros(compound_mask.shape[0], 1)
    compound_mask = torch.cat([compound_mask, control_col], dim=1)
    control_idx = compound_mask.shape[1] - 1

    perturb_name_to_idx = {name: i for i, name in enumerate(gnn_bundle.compound_names)}

    # Training perturb_idx
    train_perturb_str = np.asarray(adata_train.obs["perturbation"], dtype=str)
    train_perturb_idx = torch.tensor(
        [perturb_name_to_idx.get(d, control_idx) for d in train_perturb_str],
        dtype=torch.long,
    )

    # Held-out perturb_idx
    heldout_perturb_str = np.asarray(adata_heldout.obs["perturbation"], dtype=str)
    heldout_perturb_idx = torch.tensor(
        [perturb_name_to_idx.get(d, control_idx) for d in heldout_perturb_str],
        dtype=torch.long,
    )

    # ── 6. Cell line routing ──────────────────────────────────────────
    cell_lines_train = sorted(adata_train.obs["cell_line"].dropna().unique())
    cl_to_idx = {cl: i for i, cl in enumerate(cell_lines_train)}

    train_cell_line_idx = torch.tensor(
        [cl_to_idx.get(cl, 0) for cl in adata_train.obs["cell_line"]],
        dtype=torch.long,
    )
    heldout_cell_line_idx = torch.tensor(
        [cl_to_idx.get(cl, 0) for cl in adata_heldout.obs["cell_line"]],
        dtype=torch.long,
    )
    idx_to_tissue = {i: cl for cl, i in cl_to_idx.items()}

    # Train-only control reference (issue #001) as per-cell-line matrix for the
    # control-conditioned decoder. Row i matches cell_line_idx == i — the FULL
    # cl_to_idx ordering (the trainers' idx_to_tissue is BulkFormer-filtered).
    ctrl_matrix = torch.stack(
        [
            torch.as_tensor(ctrl_ref[name], dtype=torch.float32)
            for name in sorted(cl_to_idx, key=cl_to_idx.get)
        ]
    )  # [n_cell_lines, n_genes]

    # ── 7. Build DataLoaders for training ─────────────────────────────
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
            "cell_line": np.asarray(adata_train.obs["cell_line"], dtype=str),
        },
        cell_line_idx=train_cell_line_idx,
    )
    # The targets were built from split_masks — verify the loader's internal
    # split matches it (guards against RNG drift making targets leak silently).
    if not np.array_equal(
        eppt_dataloader._sample_split == "train", split_masks["train"]
    ) or not np.array_equal(
        eppt_dataloader._sample_split == "test", split_masks["test"]
    ):
        raise RuntimeError(
            "EPPTDataLoader split drifted from the split used to compute LFC targets."
        )
    eppt_dataloader.save_split_report(fold_dir)

    # ── 8. MI gene weights (removed) ──────────────────────────────────
    # MI weighting is being removed from the pipeline; Trainer accepts None.
    mi_weights = None

    # ── 9. Model ──────────────────────────────────────────────────────
    eppt_model = EPPTModel(
        compound_mask=compound_mask,
        embedding_dim=embedding_dim,
        gnn_concat_dim=full_gnn_concat_dim,
        n_genes=adata_train.n_vars,
    )

    # ── 10. Train (Phase 1 + Phase 2) ─────────────────────────────────
    t_train_start = time.time()

    # Phase 1: high-data drugs minus held-out
    high_data_drugs_raw = json.load(open(SPLIT_JSON))["high_data_drugs"]
    phase1_drugs = [d for d in high_data_drugs_raw if d != held_out_drug]
    if len(phase1_drugs) < len(high_data_drugs_raw):
        print(
            f"  Phase 1: {len(phase1_drugs)} high-data drugs (removed {held_out_drug})"
        )
    else:
        print(
            f"  Phase 1: all {len(phase1_drugs)} high-data drugs (held-out was not in this set)"
        )

    # For phase 1, filter to high-data drugs only
    phase1_drug_set = set(phase1_drugs)
    phase1_mask = (adata_train.obs["perturbation"] == "control") | (
        adata_train.obs["perturbation"].isin(phase1_drug_set)
    )
    phase1_idx = np.where(phase1_mask)[0]

    phase1_composite_dict = build_gene_list_dicts(phase1_drugs, GENELIST_DIR)
    phase1_gnn_config = GNNBulkConfig(
        main_gnn_embeddings_paths={"STRING GNN": STRING_NPZ, "TRRUST GNN": TRRUST_NPZ},
        composite_exposure_dictionary=phase1_composite_dict,
        bulkformer_embeddings_paths={"A549": A549, "K562": K562, "MCF7": MCF7},
    )
    phase1_gnn_model = GNNBulkEmbedding(phase1_gnn_config)
    phase1_gnn_bundle = phase1_gnn_model.load_filter_gnn()

    phase1_bf_gnn_x = {
        tissue: torch.cat([phase1_gnn_bundle.embeddings, bf_emb], dim=-1)
        for tissue, bf_emb in phase1_gnn_bundle.bulkformer_embeddings.items()
    }
    phase1_full_dim = next(iter(phase1_bf_gnn_x.values())).shape[-1]

    # Phase 1 compound mask
    phase1_cm = phase1_gnn_bundle.compound_mask
    phase1_ctrl_col = torch.zeros(phase1_cm.shape[0], 1)
    phase1_cm = torch.cat([phase1_cm, phase1_ctrl_col], dim=1)
    phase1_ctrl_idx = phase1_cm.shape[1] - 1
    phase1_pn2i = {n: i for i, n in enumerate(phase1_gnn_bundle.compound_names)}

    adata_p1 = adata_train[phase1_idx].copy()
    sc_p1 = sc_emb_train[phase1_idx]
    p1_perturb_str = np.asarray(adata_p1.obs["perturbation"], dtype=str)
    p1_perturb_idx = torch.tensor(
        [phase1_pn2i.get(d, phase1_ctrl_idx) for d in p1_perturb_str], dtype=torch.long
    )
    p1_cl_idx = torch.tensor(
        [cl_to_idx.get(cl, 0) for cl in adata_p1.obs["cell_line"]], dtype=torch.long
    )

    p1_split = SplitConfig(train_split=0.7, batch_size=batch_size, seed=42)
    p1_sample_ids = np.asarray(adata_p1.obs["plate"], dtype=str)
    p1_labels = assign_splits(p1_sample_ids, p1_split)
    p1_split_masks = {name: p1_labels == name for name in ("train", "val", "test")}
    # same reset as phase 2 so p1_loader replays this identical shuffle
    p1_split.rng = np.random.default_rng(p1_split.seed)
    cell_y_p1 = compute_split_lfc_targets(
        adata=adata_p1,
        condition_col="perturbation",
        control_value="control",
        perturbed_value=phase1_drugs,
        sample_col="plate",
        celltype_col="cell_line",
        split_masks=p1_split_masks,
    )

    # Phase 1 model
    phase1_model = EPPTModel(
        compound_mask=phase1_cm,
        embedding_dim=embedding_dim,
        gnn_concat_dim=phase1_full_dim,
        n_genes=adata_train.n_vars,
    )

    p1_loader = EPPTDataLoader(
        cell_x=torch.tensor(sc_p1, dtype=torch.float32),
        cell_y=cell_y_p1,
        perturb_idx=p1_perturb_idx,
        sample_ids=p1_sample_ids,
        split_config=p1_split,
        loader_config=loader_config,
        metadata={
            "perturbation": p1_perturb_str,
            "cell_line": np.asarray(adata_p1.obs["cell_line"], dtype=str),
        },
        cell_line_idx=p1_cl_idx,
    )
    if not np.array_equal(
        p1_loader._sample_split == "train", p1_split_masks["train"]
    ) or not np.array_equal(p1_loader._sample_split == "test", p1_split_masks["test"]):
        raise RuntimeError(
            "Phase 1 EPPTDataLoader split drifted from the split used for LFC targets."
        )

    # MI weighting is being removed from the pipeline; Trainer accepts None.
    p1_mi = None

    p1_checkpoint = os.path.join(fold_dir, "phase1.pt")
    p1_config = TrainConfig(
        embedding_dim=embedding_dim,
        n_genes=adata_train.n_vars,
        n_epochs=n_epochs_phase1,
        learning_rate=lr_phase1,
    )

    print(f"\n  Phase 1 training ({n_epochs_phase1} epochs, lr={lr_phase1})...")
    p1_trainer = Trainer(
        model=phase1_model,
        dataloader=p1_loader,
        gnn_x=phase1_bf_gnn_x,
        checkpoint_path=p1_checkpoint,
        train_config=p1_config,
        mi_weights=p1_mi,
        ctrl_matrix=ctrl_matrix,
    )
    p1_trainer.idx_to_tissue = {
        i: cl for cl, i in cl_to_idx.items() if cl in phase1_bf_gnn_x
    }
    p1_trainer.train()
    wandb.unwatch(p1_trainer.model)
    wandb.finish()

    # Phase 2: all training drugs, fine-tune from phase 1
    phase2_checkpoint = os.path.join(fold_dir, "phase2.pt")
    phase2_config = TrainConfig(
        embedding_dim=embedding_dim,
        n_genes=adata_train.n_vars,
        n_epochs=n_epochs_phase2,
        learning_rate=lr_phase2,
    )

    # Reuse the full training dataloader (all training drugs) from step 7
    print(f"\n  Phase 2 training ({n_epochs_phase2} epochs, lr={lr_phase2})...")

    # Load phase 1 weights into the full model
    # But the full model has different compound_mask dimensions than phase1_model
    # So we need to build a new model and load compatible weights
    eppt_model = EPPTModel(
        compound_mask=compound_mask,
        embedding_dim=embedding_dim,
        gnn_concat_dim=full_gnn_concat_dim,
        n_genes=adata_train.n_vars,
    )

    # Load phase 1 checkpoint — shapes may differ in attn.compound_mask and
    # attn._auto_balancer.beta.  Copy only compatible parameters.
    p1_state = torch.load(p1_checkpoint, weights_only=True)
    p2_state = eppt_model.state_dict()
    loaded_keys = []
    skipped_keys = []
    for k, v in p1_state.items():
        if k in p2_state and p2_state[k].shape == v.shape:
            p2_state[k] = v
            loaded_keys.append(k)
        else:
            skipped_keys.append(k)
    eppt_model.load_state_dict(p2_state)
    print(
        f"  Phase 1 → Phase 2: loaded {len(loaded_keys)} params, skipped {len(skipped_keys)}"
    )

    p2_trainer = Trainer(
        model=eppt_model,
        dataloader=eppt_dataloader,
        gnn_x=bf_gnn_x,
        checkpoint_path=phase2_checkpoint,
        train_config=phase2_config,
        mi_weights=mi_weights,
        ctrl_matrix=ctrl_matrix,
    )
    p2_trainer.idx_to_tissue = {i: cl for cl, i in cl_to_idx.items() if cl in bf_gnn_x}
    p2_trainer.train()
    wandb.unwatch(p2_trainer.model)
    wandb.finish()

    t_train = time.time() - t_train_start

    # ── 11. Evaluate ──────────────────────────────────────────────────
    t_eval_start = time.time()

    # Load best checkpoint
    eppt_model.load_state_dict(torch.load(phase2_checkpoint, weights_only=True))
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    eppt_model = eppt_model.to(device)
    bf_gnn_x_dev = {k: v.to(device) for k, v in bf_gnn_x.items()}

    # Evaluate on held-out drug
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

    # Evaluate on training drugs' test set (sanity check)
    # Build a simple eval set from the training data's test split.
    # Detect BulkFormer routing by tensor count: 5 tensors => has cell_line_idx,
    # 4 tensors => no routing.  (EPPTDataLoader does NOT expose .cell_line_idx.)
    test_ds = eppt_dataloader.test_dataset
    if len(test_ds) > 0:
        t_cli = None
        if len(test_ds.tensors) == 5:
            t_x, t_y, t_pidx, _, t_cli = test_ds.tensors
        else:
            t_x, t_y, t_pidx, _ = test_ds.tensors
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
    # Baseline 1: predict zeros
    baseline_zero_mse = float((cell_y_heldout**2).mean())

    # Baseline 2: predict training-set mean LFC per gene
    # Compute mean LFC across all training perturbed cells (excluding control)
    train_perturbed_mask = train_perturb_str != "control"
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
        baseline_zero_mse=baseline_zero_mse,
        baseline_mean_mse=baseline_mean_mse,
        train_drugs_test_mse=train_test_mse,
        train_seconds=t_train,
        eval_seconds=t_eval,
    )

    # Save fold result
    with open(os.path.join(fold_dir, "fold_result.json"), "w") as f:
        json.dump(asdict(result), f, indent=2)

    print(f"\n  ── {held_out_drug} Results ──")
    print(f"  Held-out MSE:       {result.heldout_mse:.6f}")
    print(f"  Held-out Huber:     {result.heldout_huber:.6f}")
    print(f"  Baseline (zero):    {result.baseline_zero_mse:.6f}")
    print(f"  Baseline (mean):    {result.baseline_mean_mse:.6f}")
    print(f"  Train test MSE:     {result.train_drugs_test_mse:.6f}")
    print(f"  Train time:         {t_train:.0f}s | Eval time: {t_eval:.0f}s")

    return result


def _safe_name(drug: str) -> str:
    """Make a drug name filesystem-safe."""
    return (
        drug.strip()
        .replace("/", "_")
        .replace("?", "")
        .replace(" ", "_")
        .replace("(", "")
        .replace(")", "")[:60]
    )


def print_summary_table(results: List[FoldResult]):
    """Print a formatted summary table of all LODO folds."""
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

    # Aggregate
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
    parser = argparse.ArgumentParser(description="EPPT Leave-One-Drug-Out evaluation")
    parser.add_argument(
        "--drugs",
        nargs="*",
        default=None,
        help="Drugs to hold out (default: all high-data drugs)",
    )
    parser.add_argument(
        "--no-mi-weights",
        action="store_true",
        help="Disable MI-weighted loss for faster iteration",
    )
    parser.add_argument(
        "--resume-from",
        type=str,
        default=None,
        help="Skip folds before this drug (alphabetical)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print plan without training",
    )
    parser.add_argument(
        "--epochs-phase1",
        type=int,
        default=15,
        help="Phase 1 epochs (default: 15)",
    )
    parser.add_argument(
        "--epochs-phase2",
        type=int,
        default=10,
        help="Phase 2 epochs (default: 10)",
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=64,
        help="Batch size (default: 64)",
    )
    args = parser.parse_args()

    # Load drug split
    with open(SPLIT_JSON) as f:
        split = json.load(f)

    all_drugs = split["all_active_drugs"]
    high_data_drugs = split["high_data_drugs"]

    # Select drugs to hold out
    if args.drugs:
        holdout_drugs = args.drugs
        # Validate
        for d in holdout_drugs:
            if d not in all_drugs:
                print(f"WARNING: '{d}' not in all_active_drugs. Available drugs:")
                for ad in sorted(all_drugs):
                    print(f"  {ad}")
                return
    else:
        holdout_drugs = high_data_drugs

    # Resume filter
    if args.resume_from:
        holdout_drugs = [
            d for d in holdout_drugs if _safe_name(d) >= _safe_name(args.resume_from)
        ]

    print(f"LODO: {len(holdout_drugs)} folds")
    for i, d in enumerate(holdout_drugs):
        print(f"  [{i + 1}] {d}")

    if args.dry_run:
        print("\n(Dry run — checking cell counts...)")

    # W&B login
    if not args.dry_run:
        wandb.login(key=getpass.getpass("Enter W&B API key: "))

    # Load scGPT embeddings once
    print("\nLoading scGPT embeddings...")
    sc_embeddings, embedding_dim, adata = load_scgpt_embeddings(
        h5ad_path=H5AD_PATH,
        cache_path=SCGPT_EMBEDDINGS_PATH,
    )

    os.makedirs(CHECKPOINT_DIR, exist_ok=True)

    # Run folds
    results: List[FoldResult] = []
    for i, drug in enumerate(holdout_drugs):
        print(f"\n{'#' * 70}")
        print(f"FOLD {i + 1}/{len(holdout_drugs)}: {drug}")
        print(f"{'#' * 70}")

        result = run_lodo_fold(
            held_out_drug=drug,
            all_drugs=all_drugs,
            adata=adata,
            sc_embeddings=sc_embeddings,
            embedding_dim=embedding_dim,
            use_mi=not args.no_mi_weights,
            n_epochs_phase1=args.epochs_phase1,
            n_epochs_phase2=args.epochs_phase2,
            batch_size=args.batch_size,
            dry_run=args.dry_run,
        )
        if result is not None:
            results.append(result)

    # Summary
    if results:
        print_summary_table(results)

        # Save all results
        summary_path = os.path.join(CHECKPOINT_DIR, "lodo_summary.json")
        with open(summary_path, "w") as f:
            json.dump([asdict(r) for r in results], f, indent=2)
        print(f"\nResults saved to {summary_path}")


if __name__ == "__main__":
    main()
