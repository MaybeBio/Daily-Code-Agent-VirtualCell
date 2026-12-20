"""Baseline comparison script for EPPT.

Compares EPPT model predictions against simple ML baselines:
  1. No Change — predict zeros (no perturbation effect)
  2. Context Mean — predict training set mean LFC per gene
  3. scGPT → kNN — nearest neighbors in scGPT embedding space
  4. PCA → kNN — nearest neighbors in PCA (raw expression) space
  5. Random → kNN — nearest neighbors in random embedding space (negative control)

Uses the same train/test split and pseudobulk LFC targets as EPPT training.

Run: python scripts/compare_baselines.py

Usage (override defaults):
    python scripts/compare_baselines.py \
        --checkpoint /path/to/eppt_model.pt \
        --h5ad /path/to/data.h5ad
"""

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
import scanpy as sc
import torch
from scipy.stats import rankdata
from sklearn.decomposition import PCA
from sklearn.model_selection import GridSearchCV, KFold
from sklearn.neighbors import KNeighborsRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

from eppt.data import EPPTDataLoader, SplitConfig, LoaderConfig, assign_splits
from eppt.splits import SCIPLEX3_PLATE_SPLITS
from eppt.model import EPPTModel
from eppt.utils import compute_split_lfc_targets, load_scgpt_embeddings
from eppt.sc_model.gen_embeddings import ModelConfig, scGPTmodel
from eppt.context_models.load_gnn_bulk import GNNBulkConfig, GNNBulkEmbedding


# ── Defaults (override via CLI) ─────────────────────────────────────
H5AD_PATH = "path/to/sciplex3_processed.h5ad"
GENELIST_DIR = "path/to/ctd_genelists_renamed"
SPLIT_JSON = "path/to/sciplex_drug_split.json"

# GNN embeddings
STRING_NPZ = "path/to/final_embeddings.npz"
TRRUST_NPZ = "path/to/final_embeddings.npz"

# BulkFormer embeddings (cell-line specific)
BULKFORMER_PATHS = {
    "A549": "path/to/A549_gene_embeddings.npz",
    "K562": "path/to/K562_gene_embeddings.npz",
    "MCF7": "path/to/MCF7_gene_embeddings.npz",
}

# EPPT checkpoint
EPPT_CHECKPOINT = "path/to/v4_phase2_all_drugs.pt"
SCGPT_EMBEDDINGS_PATH = "path/to/scgpt_embeddings.npz"


def evaluate_eppt_on_loader(
    model,
    loader,
    gnn_x,
    device,
    idx_to_tissue,
    mi_weights=None,
    collect_preds=False,
    ctrl_matrix=None,
):
    """Run EPPT on a DataLoader, computing metrics per-batch to avoid OOM.

    Metrics are accumulated as 1-D per-sample arrays rather than storing the
    full [n_cells, n_genes] prediction and target tensors.

    Parameters
    ----------
    mi_weights : np.ndarray or None
        Per-gene MI weights, shape [n_genes]. If provided, MI-weighted MSE and
        Huber are also accumulated.
    collect_preds : bool
        If True, also return the full [n_test, n_genes] prediction matrix
        (needed for correlation / DEG metrics). Costs memory proportional to
        the test set, so it is opt-in.

    Returns
    -------
    dict with keys: 'mse', 'huber', and optionally 'mi_mse', 'mi_huber'
        Each value is a 1-D np.ndarray of per-sample losses.  When
        ``collect_preds`` is True the dict also contains 'preds', the
        [n_test, n_genes] float32 prediction matrix in loader order.
    """
    model.eval()
    has_bulkformer = isinstance(gnn_x, dict)

    if has_bulkformer:
        gnn_x_dev = {k: v.to(device) for k, v in gnn_x.items()}
        model._gnn_x_dict = gnn_x_dev
        model._gnn_x = None
        model._idx_to_tissue = idx_to_tissue
    else:
        model._gnn_x = gnn_x.to(device)
        model._gnn_x_dict = None
        model._idx_to_tissue = {}

    mi_weights_dev = (
        torch.tensor(mi_weights, dtype=torch.float32, device=device)
        if mi_weights is not None
        else None
    )
    ctrl_matrix_dev = ctrl_matrix.to(device) if ctrl_matrix is not None else None

    all_mse = []
    all_huber = []
    all_preds = []
    all_mi_mse = [] if mi_weights is not None else None
    all_mi_huber = [] if mi_weights is not None else None

    with torch.no_grad():
        for batch in loader:
            x, y, perturb_idx, _, cell_line_idx = batch
            x = x.to(device)
            y = y.to(device)
            perturb_idx = perturb_idx.to(device)

            ctrl = (
                ctrl_matrix_dev[cell_line_idx.to(device)]
                if ctrl_matrix_dev is not None and cell_line_idx is not None
                else None
            )
            if has_bulkformer:
                cell_line_idx = cell_line_idx.to(device)
                B = x.size(0)
                pred_out = torch.zeros(B, y.size(1), device=device)
                for cl_id in cell_line_idx.unique():
                    mask = cell_line_idx == cl_id
                    tissue = idx_to_tissue[cl_id.item()]
                    pred_sub, _ = model(
                        x[mask],
                        gnn_x_dev[tissue],
                        perturb_idx[mask],
                        ctrl=ctrl[mask] if ctrl is not None else None,
                    )
                    pred_out[mask] = pred_sub
                pred = pred_out
            else:
                pred, _ = model(x, model._gnn_x, perturb_idx, ctrl=ctrl)

            # Per-gene errors — shape [B, n_genes], computed and reduced in-place
            per_gene_mse = (pred - y) ** 2
            per_gene_huber = torch.nn.functional.huber_loss(
                pred, y, reduction="none", delta=1.0
            )

            # Reduce to per-sample scalars — shape [B] — before moving to CPU
            all_mse.append(per_gene_mse.mean(dim=-1).cpu())
            all_huber.append(per_gene_huber.mean(dim=-1).cpu())

            if mi_weights_dev is not None:
                all_mi_mse.append((per_gene_mse * mi_weights_dev).mean(dim=-1).cpu())
                all_mi_huber.append(
                    (per_gene_huber * mi_weights_dev).mean(dim=-1).cpu()
                )

            if collect_preds:
                all_preds.append(pred.detach().cpu().numpy())

            del pred, per_gene_mse, per_gene_huber, x, y

    result = {
        "mse": torch.cat(all_mse).numpy(),
        "huber": torch.cat(all_huber).numpy(),
    }
    if collect_preds:
        result["preds"] = np.concatenate(all_preds, axis=0)
    if all_mi_mse is not None:
        result["mi_mse"] = torch.cat(all_mi_mse).numpy()
        result["mi_huber"] = torch.cat(all_mi_huber).numpy()
    return result


def _row_ranks(a):
    """Rank values within each row (ties averaged where scipy allows)."""
    try:
        return rankdata(a, axis=1).astype(np.float64)
    except TypeError:  # scipy < 1.10 has no axis parameter
        return np.argsort(np.argsort(a, axis=1), axis=1).astype(np.float64) + 1.0


def per_sample_correlation(preds, y, method="pearson"):
    """Row-wise correlation between predictions and targets.

    Parameters
    ----------
    preds, y : np.ndarray
        Shape [n_samples, n_genes].
    method : str
        ``"pearson"`` or ``"spearman"`` (rank-based).

    Returns
    -------
    np.ndarray
        1-D array [n_samples].  Rows with zero variance in either input
        (e.g. the no-change baseline) receive 0.0.
    """
    if method == "spearman":
        a, b = _row_ranks(preds), _row_ranks(y)
    elif method == "pearson":
        a, b = preds, y
    else:
        raise ValueError(f"Unknown correlation method: {method}")

    ac = a - a.mean(axis=1, keepdims=True)
    bc = b - b.mean(axis=1, keepdims=True)
    num = (ac * bc).sum(axis=1)
    den = np.sqrt((ac * ac).sum(axis=1) * (bc * bc).sum(axis=1))
    out = np.zeros(a.shape[0], dtype=np.float64)
    valid = (preds.std(axis=1) > 1e-12) & (y.std(axis=1) > 1e-12) & (den > 1e-12)
    out[valid] = num[valid] / den[valid]
    return out


def _topk_deg_mask(mean_lfc, k, seed=0):
    """Boolean mask selecting the k genes with the largest |mean LFC|.

    Exact ties are broken by a seeded permutation instead of by gene index,
    so flat predictors (all-zero ``no_change``) and floor-pinned LFC plateaus
    land at the hypergeometric chance expectation rather than a fixed
    index-ordered gene block (2026-09-29: ``no_change`` spuriously posted the
    highest top-50 F1 this way).  Call with different seeds for the true and
    predicted sides — a shared permutation correlates the tie-breaks and
    inflates overlap whenever the true profile has exact ties.
    """
    n = mean_lfc.size
    if k <= 0 or k >= n:
        return np.ones(n, dtype=bool)
    perm = np.random.default_rng(seed).permutation(n)
    idx = perm[np.argsort(np.abs(mean_lfc)[perm], kind="stable")[-k:]]
    mask = np.zeros(n, dtype=bool)
    mask[idx] = True
    return mask


def compute_deg_metrics(
    preds, y, groups, deg_mode="topk", deg_topk=500, deg_lfc_thresh=0.5, min_cells=5
):
    """Per-drug pseudobulk DEG metrics.

    For each drug, average predicted and true LFC over its cells, then define
    the DEG sets either as the top ``deg_topk`` genes by |mean LFC|
    (``deg_mode="topk"`` — the GEARS/CPA evaluation convention, which needs no
    p-values) or by an effect-size cutoff ``|mean LFC| >= deg_lfc_thresh``
    (``deg_mode="threshold"``).  Then compute:

    * ``deg_pearson`` — Pearson r between mean predicted and mean true LFC,
      restricted to true DEGs.
    * ``deg_f1`` — F1 overlap between predicted and true DEG sets.
    * ``true_response`` / ``pred_response`` — signed mean LFC over true DEGs
      (one value per drug; used for the predicted-vs-true response scatter).

    Returns
    -------
    rows : list of dict
        One row per drug with at least ``min_cells`` cells.  Each row records
        the DEG definition used ('deg_mode' / 'deg_cutoff').
    cell_true_response, cell_pred_response : np.ndarray
        Per-cell signed mean LFC over the cell's drug true-DEG set, shape
        [n_samples].  Cells whose drug has fewer than ``min_cells`` cells stay
        NaN (consumed by the per-cell predicted-vs-true response scatter).
    """
    if deg_mode not in ("topk", "threshold"):
        raise ValueError(f"Unknown deg_mode: {deg_mode!r} (use 'topk' or 'threshold')")
    deg_cutoff = float(deg_topk if deg_mode == "topk" else deg_lfc_thresh)

    rows = []
    cell_true_response = np.full(len(groups), np.nan)
    cell_pred_response = np.full(len(groups), np.nan)
    for drug in sorted(set(groups)):
        mask = groups == drug
        if mask.sum() < min_cells:
            continue
        true_mean = y[mask].mean(axis=0)
        pred_mean = preds[mask].mean(axis=0)
        if deg_mode == "topk":
            true_deg = _topk_deg_mask(true_mean, deg_topk, seed=0)
            pred_deg = _topk_deg_mask(pred_mean, deg_topk, seed=1)
        else:
            true_deg = np.abs(true_mean) >= deg_lfc_thresh
            pred_deg = np.abs(pred_mean) >= deg_lfc_thresh
        n_true, n_pred = int(true_deg.sum()), int(pred_deg.sum())

        if n_true >= 3:
            deg_pearson = float(
                per_sample_correlation(
                    pred_mean[None, true_deg], true_mean[None, true_deg]
                )[0]
            )
            deg_spearman = float(
                per_sample_correlation(
                    pred_mean[None, true_deg],
                    true_mean[None, true_deg],
                    method="spearman",
                )[0]
            )
        else:
            deg_pearson = 0.0
            deg_spearman = 0.0

        tp = int((true_deg & pred_deg).sum())
        deg_precision = tp / n_pred if n_pred else 0.0
        deg_recall = tp / n_true if n_true else 0.0
        if n_true == 0 and n_pred == 0:
            deg_f1 = 1.0
        elif n_true == 0 or n_pred == 0:
            deg_f1 = 0.0
        else:
            deg_f1 = (
                2.0 * deg_precision * deg_recall / (deg_precision + deg_recall)
                if (deg_precision + deg_recall) > 0
                else 0.0
            )

        # Up-gene recovery: rank by predicted mean, ask for the true-up genes.
        true_up = true_mean > 1.0
        n_true_up = int(true_up.sum())
        k_up = max(n_true_up, 1)
        pred_up = np.zeros(pred_mean.shape, dtype=bool)
        pred_up[np.argsort(-pred_mean)[:k_up]] = True
        tp_up = int((pred_up & true_up).sum())

        # Down-gene recovery: mirror of the up side (CPA/GEARS report both).
        true_down = true_mean < -1.0
        n_true_down = int(true_down.sum())
        k_down = max(n_true_down, 1)
        pred_down = np.zeros(pred_mean.shape, dtype=bool)
        pred_down[np.argsort(pred_mean)[:k_down]] = True
        tp_down = int((pred_down & true_down).sum())

        # Per-perturbation vector scores (genbio pert-bench convention).
        vec_l2 = float(np.linalg.norm(pred_mean - true_mean))
        norms = float(np.linalg.norm(pred_mean) * np.linalg.norm(true_mean))
        vec_cosine = float(pred_mean @ true_mean / norms) if norms > 0 else np.nan

        rows.append(
            {
                "drug": drug,
                "n_cells": int(mask.sum()),
                "deg_mode": deg_mode,
                "deg_cutoff": deg_cutoff,
                "n_true_deg": n_true,
                "n_pred_deg": n_pred,
                "deg_pearson": deg_pearson,
                "deg_spearman": deg_spearman,
                "deg_precision": deg_precision,
                "deg_recall": deg_recall,
                "deg_f1": deg_f1,
                "n_true_up": n_true_up,
                "up_precision": tp_up / k_up,
                "up_recall": tp_up / n_true_up if n_true_up else np.nan,
                "n_true_down": n_true_down,
                "down_precision": tp_down / k_down,
                "down_recall": tp_down / n_true_down if n_true_down else np.nan,
                "vec_l2": vec_l2,
                "vec_cosine": vec_cosine,
                "true_response": float(true_mean[true_deg].mean()) if n_true else 0.0,
                "pred_response": float(pred_mean[true_deg].mean()) if n_true else 0.0,
            }
        )
        if n_true:
            cell_true_response[mask] = y[mask][:, true_deg].mean(axis=1)
            cell_pred_response[mask] = preds[mask][:, true_deg].mean(axis=1)
        else:
            cell_true_response[mask] = 0.0
            cell_pred_response[mask] = 0.0
    return rows, cell_true_response, cell_pred_response


def evaluate_predictions(
    preds, y, groups, mi_weights=None, deg_mode="topk", deg_topk=500, deg_lfc_thresh=0.5
):
    """Compute all per-sample metrics and per-drug DEG metrics for one method.

    Parameters
    ----------
    preds, y : np.ndarray
        Predicted and true LFC, shape [n_samples, n_genes].
    groups : np.ndarray
        Per-sample group label (drug name), shape [n_samples].
    mi_weights : np.ndarray or None
        Per-gene MI weights, shape [n_genes].
    deg_mode, deg_topk : str, int
        DEG definition for :func:`compute_deg_metrics`.  ``"topk"`` selects the
        ``deg_topk`` genes with the largest |mean LFC| per drug (GEARS/CPA
        convention); ``"threshold"`` uses ``deg_lfc_thresh`` instead.
    deg_lfc_thresh : float
        |mean LFC| cutoff used when ``deg_mode="threshold"``.

    Returns
    -------
    dict with per-sample arrays 'mse', 'huber', 'pearson', 'spearman'
        (plus 'mi_mse'/'mi_huber' when ``mi_weights`` is given),
        'cell_true_response'/'cell_pred_response' — per-cell mean LFC over the
        cell's drug true-DEG set (for the per-cell response scatter), and
        'drug_rows' — per-drug dicts from :func:`compute_deg_metrics`.
    """
    per_gene_mse = (preds - y) ** 2
    per_gene_huber = torch.nn.functional.huber_loss(
        torch.tensor(preds, dtype=torch.float32),
        torch.tensor(y, dtype=torch.float32),
        reduction="none",
        delta=1.0,
    ).numpy()

    out = {
        "mse": per_gene_mse.mean(axis=1),
        "huber": per_gene_huber.mean(axis=1),
        "pearson": per_sample_correlation(preds, y, method="pearson"),
        "spearman": per_sample_correlation(preds, y, method="spearman"),
    }
    # Changed-gene subset (|true| > 1): what the flat majority must not dilute.
    changed = np.abs(y) > 1.0
    n_changed = changed.sum(axis=1)
    safe_n = np.maximum(n_changed, 1)
    diff = preds - y
    out["changed_n"] = n_changed
    out["changed_mae"] = np.where(changed, np.abs(diff), 0.0).sum(axis=1) / safe_n
    out["changed_bias"] = np.where(changed, diff, 0.0).sum(axis=1) / safe_n
    out["changed_huber"] = np.where(changed, per_gene_huber, 0.0).sum(axis=1) / safe_n
    changed_spearman = np.full(y.shape[0], np.nan)
    for i in range(y.shape[0]):
        m = changed[i]
        if m.sum() >= 3 and np.std(preds[i][m]) > 0:
            changed_spearman[i] = float(
                np.corrcoef(rankdata(preds[i][m]), rankdata(y[i][m]))[0, 1]
            )
    out["changed_spearman"] = changed_spearman
    if mi_weights is not None:
        out["mi_mse"] = (per_gene_mse * mi_weights).mean(axis=1)
        out["mi_huber"] = (per_gene_huber * mi_weights).mean(axis=1)
    drug_rows, cell_true_response, cell_pred_response = compute_deg_metrics(
        preds,
        y,
        groups,
        deg_mode=deg_mode,
        deg_topk=deg_topk,
        deg_lfc_thresh=deg_lfc_thresh,
    )
    out["drug_rows"] = drug_rows
    out["cell_true_response"] = cell_true_response
    out["cell_pred_response"] = cell_pred_response
    return out


def write_per_cell_gene_table(
    out_dir, fold_name, method, genes, true_lfc, pred_lfc, perturbations, cell_lines
):
    """Write the raw per-cell x per-gene LFC table for one method.

    One row per evaluated cell; for EVERY gene a ``true_LFC_{gene}`` and a
    ``pred_LFC_{gene}`` column — the un-averaged [n_samples, n_genes] matrices
    that :func:`evaluate_predictions` reduces to scalars.  Saved as Parquet when
    pyarrow/fastparquet is installed, CSV otherwise (large: ~2 GB per 40k
    cells x 5k genes x 2 as CSV).

    Output: ``{out_dir}/per_cell_gene_lfc/{fold_name}__{method}.(parquet|csv)``.
    """
    genes = np.asarray(genes, dtype=str)
    true_lfc = np.asarray(true_lfc, dtype=np.float32)
    pred_lfc = np.asarray(pred_lfc, dtype=np.float32)
    if true_lfc.shape != pred_lfc.shape:
        raise ValueError(
            f"true_lfc {true_lfc.shape} and pred_lfc {pred_lfc.shape} must match"
        )
    if true_lfc.shape[1] != len(genes):
        raise ValueError(
            f"{true_lfc.shape[1]} value columns but {len(genes)} gene names"
        )

    columns = [f"true_LFC_{g}" for g in genes] + [f"pred_LFC_{g}" for g in genes]
    df = pd.DataFrame(np.concatenate([true_lfc, pred_lfc], axis=1), columns=columns)
    df.insert(0, "cell_line", np.asarray(cell_lines, dtype=str))
    df.insert(0, "perturbation", np.asarray(perturbations, dtype=str))
    df.insert(0, "method", method)

    safe_method = "".join(c if c.isalnum() or c in "._-" else "_" for c in method)
    out = os.path.join(out_dir, "per_cell_gene_lfc")
    os.makedirs(out, exist_ok=True)
    try:
        path = os.path.join(out, f"{fold_name}__{safe_method}.parquet")
        df.to_parquet(path, index=False)
    except (ImportError, ValueError):
        path = os.path.join(out, f"{fold_name}__{safe_method}.csv")
        df.to_csv(path, index=False)
    print(
        f"    Per-cell gene table: {path}  ({df.shape[0]} cells x {df.shape[1]} cols)"
    )
    return path


def compute_baseline_predictions(
    estimator_name,
    train_emb,
    train_y,
    test_emb,
    n_jobs=1,
):
    """Fit a baseline estimator and return predictions on test set.

    Parameters
    ----------
    estimator_name : str
        One of "no_change", "context_mean", "knn".
    train_emb : np.ndarray
        Training embeddings, shape [n_train, n_features].
    train_y : np.ndarray
        Training LFC targets, shape [n_train, n_genes].
    test_emb : np.ndarray
        Test embeddings, shape [n_test, n_features].

    Returns
    -------
    np.ndarray
        Predicted LFC, shape [n_test, n_genes].
    """
    n_genes = train_y.shape[1]

    if estimator_name == "no_change":
        # Predict zeros — no perturbation effect
        return np.zeros((test_emb.shape[0], n_genes))

    elif estimator_name == "context_mean":
        # Predict training mean LFC per gene
        mean_lfc = train_y.mean(axis=0)
        return np.tile(mean_lfc, (test_emb.shape[0], 1))

    elif estimator_name == "knn":
        # PCA(100) + kNN with grid search
        pipeline = Pipeline(
            [
                ("scaler", StandardScaler()),
                ("pca", PCA(n_components=100)),
                ("knn", KNeighborsRegressor()),
            ]
        )
        hparam_grid = {"knn__n_neighbors": [20, 40, 60, 80, 100]}

        estimator = GridSearchCV(
            pipeline,
            hparam_grid,
            cv=KFold(n_splits=5, shuffle=True, random_state=42),
            n_jobs=n_jobs,
        )
        estimator.fit(train_emb, train_y)
        print(f"    Best kNN params: {estimator.best_params_}")
        return estimator.predict(test_emb)

    else:
        raise ValueError(f"Unknown estimator: {estimator_name}")


def main():
    parser = argparse.ArgumentParser(description="EPPT baseline comparison")
    parser.add_argument("--h5ad", default=H5AD_PATH)
    parser.add_argument("--genelist-dir", default=GENELIST_DIR)
    parser.add_argument("--split-json", default=SPLIT_JSON)
    parser.add_argument(
        "--checkpoint", default=EPPT_CHECKPOINT, help="EPPT checkpoint (optional)"
    )
    parser.add_argument("--string-npz", default=STRING_NPZ)
    parser.add_argument("--trrust-npz", default=TRRUST_NPZ)
    parser.add_argument(
        "--bulkformer-path",
        action="append",
        dest="bulkformer_paths",
        metavar="CELL_LINE=PATH",
        help="BulkFormer gene embeddings .npz per cell line; repeat per cell line "
        "(e.g. --bulkformer-path A549=A549_gene_embeddings.npz). "
        "Defaults to the BULKFORMER_PATHS constant.",
    )
    parser.add_argument(
        "--skip-baselines",
        action="store_true",
        help="Evaluate EPPT only — skips the kNN/PCA baselines (fast local runs)",
    )
    parser.add_argument(
        "--gene-table",
        choices=["all", "eppt", "none"],
        default="all",
        help="Write raw per-cell x per-gene true/pred LFC tables under "
        "per_cell_gene_lfc/ (one file per method; large — use Parquet): "
        "'all' = every method, 'eppt' = EPPT only, 'none' = skip",
    )
    parser.add_argument(
        "--output-dir",
        default="model_output/baseline_comparison",
        help="Output directory",
    )
    parser.add_argument("--seed", type=int, default=42, help="Must match training seed")
    parser.add_argument(
        "--deg-mode",
        choices=["topk", "threshold"],
        default="topk",
        help="DEG definition for the DEG metrics: 'topk' = top-k genes by |mean LFC| "
        "per drug (GEARS/CPA convention, default), 'threshold' = |mean LFC| >= "
        "--deg-lfc-thresh",
    )
    parser.add_argument(
        "--deg-topk",
        type=int,
        default=500,
        help="k for --deg-mode topk (default 500 = chance-floor parity with "
        "GEARS/CPA top-50 on their ~5k panels: 500/38,221 ~ 0.013 vs 50/5,000 = 0.01)",
    )
    parser.add_argument(
        "--deg-lfc-thresh",
        type=float,
        default=0.5,
        help="|mean LFC| cutoff for --deg-mode threshold (sensitivity analysis)",
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=256,
        help="DataLoader batch size. Memory at the EPPT stage scales linearly "
        "(the attention projects [B, n_genes, 512] tensors — 4096 ≈ 1 TB spike, "
        "256 ≈ 40 GB); lower to 64/16 if constrained. Batch-invariant in eval "
        "mode, so it does not affect any metric.",
    )
    parser.add_argument("--n-jobs", type=int, default=1)
    args = parser.parse_args()

    if args.bulkformer_paths:
        args.bulkformer_paths = dict(p.split("=", 1) for p in args.bulkformer_paths)
    else:
        args.bulkformer_paths = BULKFORMER_PATHS

    os.makedirs(args.output_dir, exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}")

    # ── 1. Load data ─────────────────────────────────────────────────
    print("\n[1/6] Loading dataset...")
    adata = sc.read_h5ad(args.h5ad)
    n_genes = adata.n_vars
    print(f"  Cells: {adata.shape[0]}, Genes: {n_genes}")

    # ── 2. Load drug split ───────────────────────────────────────────
    print("\n[2/6] Loading drug split...")
    with open(args.split_json) as f:
        split = json.load(f)
    all_drugs = split["all_active_drugs"]
    high_data_drugs = split["high_data_drugs"]
    low_data_drugs = [d for d in all_drugs if d not in high_data_drugs]
    print(
        f"  Total drugs: {len(all_drugs)} | High-data: {len(high_data_drugs)} | Low-data: {len(low_data_drugs)}"
    )

    # ── 3. Compute scGPT embeddings ──────────────────────────────────
    print("\n[3/6] Getting scGPT embeddings...")
    if SCGPT_EMBEDDINGS_PATH:
        sc_embeddings, embedding_dim, _ = load_scgpt_embeddings(
            h5ad_path=args.h5ad, cache_path=SCGPT_EMBEDDINGS_PATH
        )
    else:
        sc_config = ModelConfig(anndata_path=args.h5ad, cell_batch_size=4)
        sc_model = scGPTmodel(sc_config)
        sc_embeddings, embedding_dim, _ = sc_model.run_model()
        print(f"  Embeddings: {sc_embeddings.shape}, dim={embedding_dim}")

    # ── 3b. Load STRING GNN embeddings for baseline ──────────────────
    print("  Loading STRING GNN embeddings...")
    string_obj = np.load(args.string_npz, allow_pickle=False)
    string_gene_to_emb = {k.strip().lower(): string_obj[k] for k in string_obj.files}
    string_emb_dim = next(iter(string_gene_to_emb.values())).shape[0]

    # Map STRING GNN embeddings to dataset genes
    dataset_genes = [g.strip().lower() for g in adata.var_names]
    string_emb_matrix = np.zeros((len(dataset_genes), string_emb_dim), dtype=np.float32)
    matched = 0
    for i, gene in enumerate(dataset_genes):
        if gene in string_gene_to_emb:
            string_emb_matrix[i] = string_gene_to_emb[gene]
            matched += 1
    print(f"    STRING GNN matched: {matched}/{len(dataset_genes)} genes")

    # Expand to per-cell embeddings (same embedding for all cells of same gene)
    # For kNN, we need per-cell embeddings — use mean of expressed gene embeddings
    X_dense = adata.X.toarray() if hasattr(adata.X, "toarray") else np.array(adata.X)
    # Weighted mean: expression-weighted average of gene embeddings per cell
    X_norm = X_dense / (X_dense.sum(axis=1, keepdims=True) + 1e-8)
    string_gnn_full = X_norm @ string_emb_matrix  # [n_cells, string_emb_dim]
    print(f"    STRING GNN cell embeddings: {string_gnn_full.shape}")
    del X_dense, X_norm  # free the dense expression copies (only needed here)

    # ── 4. Compute LFC targets ───────────────────────────────────────
    print("\n[4/6] Computing LFC targets...")
    perturb_str_array = np.asarray(adata.obs["perturbation"], dtype=str)
    cell_line_array = np.asarray(adata.obs["cell_line"], dtype=str)

    # Split plates first, then compute LFC per split so no held-out plate
    # contributes to a training target.  Targets and loader read the same
    # stratified plate table (docs/issues/001_lfc_target_leakage.md).
    split_config = SplitConfig(
        train_split=0.7, batch_size=args.batch_size, seed=args.seed
    )
    loader_config = LoaderConfig(pin_mem=True, num_workers=4)

    plate_array = np.asarray(adata.obs["plate"], dtype=str)
    split_labels = assign_splits(plate_array, split_config, SCIPLEX3_PLATE_SPLITS)
    split_masks = {name: split_labels == name for name in ("train", "val", "test")}

    # Perturbed means are per-split; the control reference is train-only.
    # Raises if any perturbed cell lacks a perturbed plate in its own split.
    cell_y_lfc, ctrl_ref = compute_split_lfc_targets(
        adata=adata,
        condition_col="perturbation",
        control_value="control",
        perturbed_value=list(all_drugs),
        sample_col="plate",
        celltype_col="cell_line",
        split_masks=split_masks,
        return_control=True,
    )
    # Val/test rows are re-referenced to their OWN split's controls ("controls
    # kept for test"), matching run_loso_sciplex_training.py. Those references
    # never enter training targets or ctrl_matrix, so the eval keys are
    # disjoint from everything the model saw and shared-reference inflation
    # (Nicol et al. 2026; issue A001) cannot touch the reported metrics.
    # The frozen SCIPLEX3_PLATE_SPLITS table guarantees every split holds
    # control plates from all three cell lines; the guard in
    # compute_split_lfc_targets raises otherwise.
    for eval_split in ("val", "test"):
        eval_mask = split_masks[eval_split]
        if not eval_mask.any():
            continue
        eval_targets = compute_split_lfc_targets(
            adata=adata[eval_mask].copy(),
            condition_col="perturbation",
            control_value="control",
            perturbed_value=list(all_drugs),
            sample_col="plate",
            celltype_col="cell_line",
            split_masks={"train": np.ones(int(eval_mask.sum()), dtype=bool)},
        )
        cell_y_lfc[torch.from_numpy(eval_mask)] = eval_targets
    print(f"  LFC targets: {cell_y_lfc.shape}")

    # ── 5. Build train/test split ────────────────────────────────────
    print("\n[5/6] Building train/test split...")

    # Build perturb_idx (needed for dataloader)

    composite_dict = {}
    for drug in all_drugs:
        safe_name = drug.strip().replace("/", "_").replace("?", "")
        csv_path = os.path.join(args.genelist_dir, f"{safe_name}_genelist.csv")
        if os.path.exists(csv_path):
            composite_dict[drug] = csv_path

    gnn_config = GNNBulkConfig(
        main_gnn_embeddings_paths={
            "STRING GNN": args.string_npz,
            "TRRUST GNN": args.trrust_npz,
        },
        composite_exposure_dictionary=composite_dict,
        bulkformer_embeddings_paths=args.bulkformer_paths,
    )
    gnn_model = GNNBulkEmbedding(gnn_config)
    gnn_bundle = gnn_model.load_filter_gnn()

    compound_mask = gnn_bundle.compound_mask
    control_col = torch.zeros(compound_mask.shape[0], 1)
    compound_mask = torch.cat([compound_mask, control_col], dim=1)
    control_idx = compound_mask.shape[1] - 1

    perturb_name_to_idx = {name: i for i, name in enumerate(gnn_bundle.compound_names)}
    perturb_idx = torch.tensor(
        [perturb_name_to_idx.get(d, control_idx) for d in perturb_str_array],
        dtype=torch.long,
    )

    # Build cell_line_idx for BulkFormer routing
    cell_lines = sorted(set(cell_line_array))
    cl_to_idx = {cl: i for i, cl in enumerate(cell_lines)}
    cell_line_idx = torch.tensor(
        [cl_to_idx.get(cl, 0) for cl in cell_line_array], dtype=torch.long
    )

    # Train-only control reference (issue #001) as per-cell-line matrix for the
    # decoder's gate x c conditioning. Row i matches cell_line_idx == i — the
    # FULL cl_to_idx ordering (idx_to_tissue is BulkFormer-filtered).
    ctrl_matrix = torch.stack(
        [
            torch.as_tensor(ctrl_ref[name], dtype=torch.float32)
            for name in sorted(cl_to_idx, key=cl_to_idx.get)
        ]
    )  # [n_cell_lines, n_genes]

    eppt_dataloader = EPPTDataLoader(
        cell_x=sc_embeddings,
        cell_y=cell_y_lfc,
        perturb_idx=perturb_idx,
        sample_ids=np.asarray(adata.obs["plate"], dtype=str),
        split_config=split_config,
        split_assignments=SCIPLEX3_PLATE_SPLITS,
        loader_config=loader_config,
        metadata={
            "perturbation": perturb_str_array,
            "cell_line": cell_line_array,
        },
        cell_line_idx=cell_line_idx,
    )

    # Reconstruct train/test masks from the split
    train_mask = eppt_dataloader._sample_split == "train"
    test_mask = eppt_dataloader._sample_split == "test"

    # The LFC targets were built from split_masks — if the loader's internal
    # split ever drifts from it (e.g. RNG misuse), targets would leak silently.
    assert np.array_equal(train_mask, split_masks["train"]) and np.array_equal(
        test_mask, split_masks["test"]
    ), "EPPTDataLoader split drifted from the split_masks used for LFC targets"

    train_emb = sc_embeddings[train_mask].numpy()
    test_emb = sc_embeddings[test_mask].numpy()
    train_y = cell_y_lfc[train_mask].numpy()
    test_y = cell_y_lfc[test_mask].numpy()

    test_perturb = perturb_str_array[test_mask]
    test_cell_line = cell_line_array[test_mask]

    # ── Score perturbed cells only (A005) ────────────────────────────
    # Control targets are structurally zero (compute_split_lfc_targets
    # assigns 0) and EPPT hard-gates the control attention residual to 0
    # (attn_hub.hub), so scoring controls only pays zero-predictors for a
    # tautology and can never be won against no_change. GEARS/CPA/GenBio
    # score perturbed conditions; controls remain the LFC reference.
    metric_mask = test_perturb != "control"
    test_y = test_y[metric_mask]
    test_perturb = test_perturb[metric_mask]
    test_cell_line = test_cell_line[metric_mask]

    print(f"  Train: {train_emb.shape[0]:,} cells | Test: {test_emb.shape[0]:,} cells")
    print(
        f"  Scoring {int(metric_mask.sum()):,} perturbed cells "
        f"({int((~metric_mask).sum()):,} control cells excluded — structurally zero targets)"
    )

    # Free memory that the baseline/EPPT stages never touch again: the full
    # LFC tensor (train_y/test_y already hold independent copies) and the
    # dataloader splits the script never iterates (only test_loader is used).
    del cell_y_lfc
    del eppt_dataloader.train_dataset, eppt_dataloader.val_dataset
    del eppt_dataloader.train_loader, eppt_dataloader.val_loader
    del eppt_dataloader.full_dataset, eppt_dataloader.inference_loader

    # ── 6. Run baselines ─────────────────────────────────────────────
    print("\n[6/6] Running baselines...\n")

    # Generate alternative embeddings
    print("  Generating PCA embeddings from raw expression...")
    raw_X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.array(adata.X)
    pca_full = PCA(n_components=100, random_state=42)
    # Fit PCA on train cells only — fitting on all cells would leak the test
    # set's covariance structure into the PCA baseline's features.
    pca_full.fit(raw_X[train_mask])
    pca_emb_full = pca_full.transform(raw_X)
    del raw_X  # free the second dense expression copy
    pca_train_emb = pca_emb_full[train_mask]
    pca_test_emb = pca_emb_full[test_mask]
    print(f"    PCA embeddings: {pca_emb_full.shape}")

    print("  Generating random embeddings...")
    rng = np.random.default_rng(42)
    random_emb_full = rng.standard_normal((adata.shape[0], 100)).astype(np.float32)
    random_train_emb = random_emb_full[train_mask]
    random_test_emb = random_emb_full[test_mask]
    print(f"    Random embeddings: {random_emb_full.shape}")

    # STRING GNN embeddings
    string_gnn_train_emb = string_gnn_full[train_mask]
    string_gnn_test_emb = string_gnn_full[test_mask]
    print(f"    STRING GNN embeddings: {string_gnn_full.shape}")
    # Train/test slices above are independent copies — release the full arrays
    del string_gnn_full, pca_emb_full, random_emb_full

    # Baselines: (name, embedding_source, estimator)
    # embedding_source: "scgpt", "pca", "random", "string_gnn", or None (for no_change/context_mean)
    baseline_configs = (
        []
        if args.skip_baselines
        else [
            ("no_change", None, None),
            ("context_mean", None, None),
            ("scGPT → kNN", "scgpt", "knn"),
            ("PCA → kNN", "pca", "knn"),
            ("Random → kNN", "random", "knn"),
            ("STRING GNN → kNN", "string_gnn", "knn"),
        ]
    )

    results_mse = {}
    results_huber = {}
    results_mi_mse = {}
    results_mi_huber = {}
    results_pearson = {}
    results_spearman = {}
    results_deg = {}
    per_sample_frames = []
    per_drug_rows = []
    gene_preds = {}  # raw per-cell x per-gene matrices, dumped at the end

    def category_of(drug):
        if drug == "control":
            return "control"
        return "high-data" if drug in high_data_drugs else "low-data"

    def register_method(name, metrics):
        """Store per-sample arrays and build CSV rows for one method."""
        results_mse[name] = metrics["mse"]
        results_huber[name] = metrics["huber"]
        results_pearson[name] = metrics["pearson"]
        results_spearman[name] = metrics["spearman"]
        if mi_weights is not None:
            results_mi_mse[name] = metrics["mi_mse"]
            results_mi_huber[name] = metrics["mi_huber"]
        results_deg[name] = {
            "deg_pearson": np.array([r["deg_pearson"] for r in metrics["drug_rows"]]),
            "deg_f1": np.array([r["deg_f1"] for r in metrics["drug_rows"]]),
        }
        per_sample_frames.append(
            pd.DataFrame(
                {
                    "method": name,
                    "perturbation": test_perturb,
                    "cell_line": test_cell_line,
                    "mse": metrics["mse"],
                    "huber": metrics["huber"],
                    "pearson": metrics["pearson"],
                    "spearman": metrics["spearman"],
                    "changed_n": metrics["changed_n"],
                    "changed_mae": metrics["changed_mae"],
                    "changed_bias": metrics["changed_bias"],
                    "changed_huber": metrics["changed_huber"],
                    "changed_spearman": metrics["changed_spearman"],
                    "cell_true_response": metrics["cell_true_response"],
                    "cell_pred_response": metrics["cell_pred_response"],
                }
            )
        )
        for row in metrics["drug_rows"]:
            mask = test_perturb == row["drug"]
            row["method"] = name
            row["category"] = category_of(row["drug"])
            row["mse"] = float(metrics["mse"][mask].mean())
            row["huber"] = float(metrics["huber"][mask].mean())
            row["changed_huber"] = float(np.nanmean(metrics["changed_huber"][mask]))
            row["pearson"] = float(metrics["pearson"][mask].mean())
            row["spearman"] = float(metrics["spearman"][mask].mean())
            per_drug_rows.append(row)

    # Load MI weights if available
    mi_weights_path = os.path.join(
        os.path.dirname(args.checkpoint) if args.checkpoint else args.output_dir,
        "mi_gene_weights.pt",
    )
    mi_weights = None
    if os.path.exists(mi_weights_path):
        mi_weights = torch.load(mi_weights_path, weights_only=True).numpy()
        print(f"  Loaded MI weights: {mi_weights.shape}")
    else:
        print("  No MI weights found — MI-weighted metrics will be skipped")

    for name, emb_source, estimator in baseline_configs:
        print(f"  Running: {name}")

        # Select embeddings
        if emb_source == "scgpt":
            tr_emb, te_emb = train_emb, test_emb
        elif emb_source == "pca":
            tr_emb, te_emb = pca_train_emb, pca_test_emb
        elif emb_source == "random":
            tr_emb, te_emb = random_train_emb, random_test_emb
        elif emb_source == "string_gnn":
            tr_emb, te_emb = string_gnn_train_emb, string_gnn_test_emb
        else:
            tr_emb, te_emb = None, None

        # Compute predictions
        if estimator is None:
            preds = compute_baseline_predictions(
                name, train_emb, train_y, test_emb, n_jobs=args.n_jobs
            )
        else:
            preds = compute_baseline_predictions(
                estimator, tr_emb, train_y, te_emb, n_jobs=args.n_jobs
            )
        preds = preds[metric_mask]  # perturbed cells only (see metric_mask)

        # Keep the raw [n_perturbed, n_genes] matrix for the per-cell gene table.
        gene_preds[name] = preds.astype(np.float32)

        # Per-sample metrics + per-drug DEG metrics (uniform metric path)
        metrics = evaluate_predictions(
            preds,
            test_y,
            test_perturb,
            mi_weights=mi_weights,
            deg_mode=args.deg_mode,
            deg_topk=args.deg_topk,
            deg_lfc_thresh=args.deg_lfc_thresh,
        )
        register_method(name, metrics)

        print(f"    MSE:      {metrics['mse'].mean():.6f} ± {metrics['mse'].std():.6f}")
        print(
            f"    Huber:    {metrics['huber'].mean():.6f} ± {metrics['huber'].std():.6f}"
        )
        print(
            f"    Pearson:  {metrics['pearson'].mean():.4f} ± {metrics['pearson'].std():.4f}"
        )
        print(
            f"    Spearman: {metrics['spearman'].mean():.4f} ± {metrics['spearman'].std():.4f}"
        )
        print(
            f"    DEG Pearson: {results_deg[name]['deg_pearson'].mean():.4f}"
            f" ± {results_deg[name]['deg_pearson'].std():.4f}"
            f" | DEG F1: {results_deg[name]['deg_f1'].mean():.4f}"
            f" ± {results_deg[name]['deg_f1'].std():.4f}"
        )
        if mi_weights is not None:
            print(
                f"    MI-MSE:   {metrics['mi_mse'].mean():.6f} ± {metrics['mi_mse'].std():.6f}"
            )
            print(
                f"    MI-Huber: {metrics['mi_huber'].mean():.6f} ± {metrics['mi_huber'].std():.6f}"
            )

    # The baseline stage is done — release its largest arrays before EPPT
    # (train_y alone is ~14 GB; leaving it live OOM-killed local runs at the
    # EPPT stage whenever --skip-baselines skipped this block).
    if not args.skip_baselines:
        del preds, tr_emb
    del train_y, train_emb
    del pca_train_emb, random_train_emb, string_gnn_train_emb

    # ── EPPT ─────────────────────────────────────────────────────────
    if args.checkpoint and os.path.exists(args.checkpoint):
        print("\n  Running: EPPT")

        # Build concatenated GNN + BulkFormer embeddings
        if gnn_bundle.bulkformer_embeddings:
            gnn_x = {
                tissue: torch.cat([gnn_bundle.embeddings, bf_emb], dim=-1)
                for tissue, bf_emb in gnn_bundle.bulkformer_embeddings.items()
            }
            full_gnn_concat_dim = next(iter(gnn_x.values())).shape[-1]
        else:
            gnn_x = gnn_bundle.embeddings
            full_gnn_concat_dim = gnn_bundle.embeddings.shape[-1]

        # Auto-detect BulkFormer from checkpoint
        state = torch.load(args.checkpoint, weights_only=True, map_location=device)
        ckpt_input_dim = state["attn.gnn_proj.weight"].shape[1]
        use_bulkformer = ckpt_input_dim == full_gnn_concat_dim

        if not use_bulkformer:
            gnn_x = gnn_bundle.embeddings  # drop BulkFormer

        model = EPPTModel(
            compound_mask=compound_mask,
            embedding_dim=embedding_dim,
            gnn_concat_dim=ckpt_input_dim,
            n_genes=n_genes,
        )
        model.load_state_dict(state)
        model.to(device)
        model.attn.compound_mask = model.attn.compound_mask.to(device)

        idx_to_tissue = {i: cl for i, cl in enumerate(cell_lines) if cl in gnn_x}

        eppt_raw = evaluate_eppt_on_loader(
            model,
            eppt_dataloader.test_loader,
            gnn_x,
            device,
            idx_to_tissue,
            mi_weights=mi_weights,
            collect_preds=True,
            ctrl_matrix=ctrl_matrix,
        )

        # Uniform metric path: same formulas as every baseline
        eppt_metrics = evaluate_predictions(
            eppt_raw["preds"][metric_mask],
            test_y,
            test_perturb,
            mi_weights=mi_weights,
            deg_mode=args.deg_mode,
            deg_topk=args.deg_topk,
            deg_lfc_thresh=args.deg_lfc_thresh,
        )
        gene_preds["eppt"] = eppt_raw["preds"][metric_mask].astype(np.float32)
        register_method("eppt", eppt_metrics)

        print(
            f"    MSE:      {eppt_metrics['mse'].mean():.6f} ± {eppt_metrics['mse'].std():.6f}"
        )
        print(
            f"    Huber:    {eppt_metrics['huber'].mean():.6f} ± {eppt_metrics['huber'].std():.6f}"
        )
        print(
            f"    Pearson:  {eppt_metrics['pearson'].mean():.4f} ± {eppt_metrics['pearson'].std():.4f}"
        )
        print(
            f"    Spearman: {eppt_metrics['spearman'].mean():.4f} ± {eppt_metrics['spearman'].std():.4f}"
        )

    # ── Perturbation-level scoreboard ─────────────────────────────────
    # Convention: GEARS (Pearson/Spearman on DE genes, top-k overlap), CPA
    # (up/down split), genbio pert-bench (per-perturbation L2 vs negative
    # controls).  One row per drug; the label is group-constant, so this is
    # the level the task lives at.
    print("\n" + "=" * 70)
    print("PERTURBATION-LEVEL SCOREBOARD (per-drug mean over drugs)")
    print("=" * 70)
    nc_l2 = {
        r["drug"]: r["vec_l2"] for r in per_drug_rows if r["method"] == "no_change"
    }
    header = (
        f"  {'Method':20s}  {'r_DE':>7s}  {'rho_DE':>7s}  {'UpRec':>7s}"
        f"  {'DnRec':>7s}  {'F1':>6s}  {'L2':>8s}  {'Huber':>13s}"
        f"  {'Huber(chg)':>13s}  {'beats0':>7s}"
    )
    print(header)
    print(
        f"  {'-' * 20}  {'-' * 7}  {'-' * 7}  {'-' * 7}  {'-' * 7}  {'-' * 6}  {'-' * 8}"
        f"  {'-' * 13}  {'-' * 13}  {'-' * 7}"
    )
    for name in results_mse:
        rows = [r for r in per_drug_rows if r["method"] == name]

        def _m(key):
            vals = [r[key] for r in rows if r[key] == r[key]]
            return float(np.mean(vals)) if vals else float("nan")

        def _sd(key):
            vals = [r[key] for r in rows if r[key] == r[key]]
            return float(np.std(vals)) if vals else float("nan")

        l2 = _m("vec_l2")
        hub = f"{_m('huber'):.3f}±{_sd('huber'):.3f}"
        hubc = f"{_m('changed_huber'):.3f}±{_sd('changed_huber'):.3f}"
        beats = sum(
            1 for r in rows if r["drug"] in nc_l2 and r["vec_l2"] < nc_l2[r["drug"]]
        )
        print(
            f"  {name:20s}  {_m('deg_pearson'):7.4f}  {_m('deg_spearman'):7.4f}"
            f"  {_m('up_recall'):7.4f}  {_m('down_recall'):7.4f}  {_m('deg_f1'):6.4f}"
            f"  {l2:8.3f}  {hub:>13s}  {hubc:>13s}  {beats:4d}/{len(nc_l2)}"
        )
    print(
        "  (r_DE/rho_DE = Pearson/Spearman on true DEGs; UpRec/DnRec = top-k"
        "\n  recovery; Huber/Huber(chg) = per-cell Huber mean±std over drugs,"
        "\n  all genes vs true-changed genes (|LFC| > 1); beats0 = drugs where"
        " L2 < no_change)"
    )

    # ── Per-cell x per-gene LFC tables (raw, un-averaged) ────────────
    if args.gene_table != "none":
        wanted = (
            gene_preds if args.gene_table == "all" else {"eppt": gene_preds.get("eppt")}
        )
        for name, pred_matrix in wanted.items():
            if pred_matrix is None:
                continue
            write_per_cell_gene_table(
                args.output_dir,
                "loso",
                name,
                adata.var_names,
                test_y,
                pred_matrix,
                test_perturb,
                test_cell_line,
            )

    # ── Build comparison tables ──────────────────────────────────────

    # Overall
    print("\n" + "=" * 70)
    print("OVERALL TEST LOSS")
    print("=" * 70)
    methods = list(results_mse.keys())

    print(
        f"  {'Method':20s}  {'MSE':>14s}  {'Huber':>14s}  {'Pearson':>14s}  {'Spearman':>14s}"
        f"  {'MAE(chg)':>9s}  {'bias(chg)':>9s}  {'rho(chg)':>9s}  {'UpRecall':>8s}"
    )
    print(
        f"  {'-' * 20}  {'-' * 14}  {'-' * 14}  {'-' * 14}  {'-' * 14}"
        f"  {'-' * 9}  {'-' * 9}  {'-' * 9}  {'-' * 8}"
    )
    ps_all = pd.concat(per_sample_frames, ignore_index=True)
    for name in methods:
        mse = results_mse[name]
        hub = results_huber[name]
        pea = results_pearson[name]
        spe = results_spearman[name]
        sub = ps_all[ps_all["method"] == name]
        up_vals = [
            r["up_recall"]
            for r in per_drug_rows
            if r["method"] == name and r["up_recall"] == r["up_recall"]
        ]
        up_rec = float(np.mean(up_vals)) if up_vals else float("nan")
        print(
            f"  {name:20s}  {mse.mean():.6f} ± {mse.std():.3f}  {hub.mean():.6f} ± {hub.std():.3f}"
            f"  {pea.mean():.4f} ± {pea.std():.3f}  {spe.mean():.4f} ± {spe.std():.3f}"
            f"  {sub['changed_mae'].mean():9.4f}  {sub['changed_bias'].mean():9.4f}"
            f"  {np.nanmean(sub['changed_spearman']):9.4f}  {up_rec:8.4f}"
        )

    # Per-drug
    print("\n" + "=" * 70)
    print("PER-DRUG TEST LOSS")
    print("=" * 70)
    drug_rows = []
    for drug in sorted(set(test_perturb)):
        mask = test_perturb == drug
        if mask.sum() < 5:
            continue
        row = {"drug": drug, "n_cells": mask.sum()}
        for name in methods:
            row[f"{name}_mse"] = results_mse[name][mask].mean()
            row[f"{name}_huber"] = results_huber[name][mask].mean()
        row["category"] = (
            "control"
            if drug == "control"
            else ("high-data" if drug in high_data_drugs else "low-data")
        )
        drug_rows.append(row)

    sort_key = "eppt_mse" if "eppt" in methods else "scGPT → kNN_mse"
    drug_df = pd.DataFrame(drug_rows).sort_values(sort_key)

    # Summary by category
    print("\n  By category:")
    for cat in ["high-data", "low-data", "control"]:
        sub = drug_df[drug_df["category"] == cat]
        if sub.empty:
            continue
        print(f"    {cat:10s}  drugs={len(sub):3d}  ", end="")
        for name in methods:
            print(
                f"{name} MSE={sub[f'{name}_mse'].mean():.4f} Huber={sub[f'{name}_huber'].mean():.4f}  ",
                end="",
            )
        print()

    # Top/bottom drugs by scGPT→kNN (most/least predictable)
    print(f"\n  Top 10 most predictable drugs (by {sort_key}):")
    for _, row in drug_df.head(10).iterrows():
        print(f"    {row['drug']:40s}  n={row['n_cells']:5d}  ", end="")
        for name in methods:
            print(
                f"{name} MSE={row[f'{name}_mse']:.4f} Huber={row[f'{name}_huber']:.4f}  ",
                end="",
            )
        print()

    print(f"\n  Top 10 least predictable drugs (by {sort_key}):")
    for _, row in drug_df.tail(10).iloc[::-1].iterrows():
        print(f"    {row['drug']:40s}  n={row['n_cells']:5d}  ", end="")
        for name in methods:
            print(
                f"{name} MSE={row[f'{name}_mse']:.4f} Huber={row[f'{name}_huber']:.4f}  ",
                end="",
            )
        print()

    # Per-cell-line
    print("\n" + "=" * 70)
    print("PER-CELL-LINE TEST LOSS")
    print("=" * 70)
    cl_rows = []
    for cl in sorted(set(test_cell_line)):
        mask = test_cell_line == cl
        if mask.sum() < 5:
            continue
        row = {"cell_line": cl, "n_cells": mask.sum()}
        for name in methods:
            row[f"{name}_mse"] = results_mse[name][mask].mean()
            row[f"{name}_huber"] = results_huber[name][mask].mean()
        cl_rows.append(row)

    cl_df = pd.DataFrame(cl_rows).sort_values("cell_line")
    for _, row in cl_df.iterrows():
        print(f"  {row['cell_line']:10s}  n={row['n_cells']:6,d}  ", end="")
        for name in methods:
            print(
                f"{name} MSE={row[f'{name}_mse']:.4f} Huber={row[f'{name}_huber']:.4f}  ",
                end="",
            )
        print()

    # ── Save CSVs ────────────────────────────────────────────────────
    drug_df.to_csv(os.path.join(args.output_dir, "per_drug_baselines.csv"), index=False)
    cl_df.to_csv(
        os.path.join(args.output_dir, "per_cellline_baselines.csv"), index=False
    )

    # Long-format metric tables used by the paper figure scripts
    per_sample_df = pd.concat(per_sample_frames, ignore_index=True)
    per_sample_df.to_csv(
        os.path.join(args.output_dir, "per_sample_metrics.csv"), index=False
    )
    per_drug_column_order = [
        "deg_mode",
        "deg_cutoff",
        "method",
        "drug",
        "category",
        "n_cells",
        "mse",
        "huber",
        "changed_huber",
        "pearson",
        "spearman",
        "deg_pearson",
        "deg_spearman",
        "deg_precision",
        "deg_recall",
        "deg_f1",
        "n_true_deg",
        "n_pred_deg",
        "n_true_up",
        "up_precision",
        "up_recall",
        "n_true_down",
        "down_precision",
        "down_recall",
        "true_response",
        "pred_response",
        "vec_l2",
        "vec_cosine",
    ]
    per_drug_metrics_df = pd.DataFrame(per_drug_rows)[per_drug_column_order]
    per_drug_metrics_df.to_csv(
        os.path.join(args.output_dir, "per_drug_metrics.csv"), index=False
    )

    # Save overall summary
    def _summ(values):
        return {"mean": float(np.mean(values)), "std": float(np.std(values))}

    summary = {}
    for name in methods:
        entry = {
            "mse": _summ(results_mse[name]),
            "huber": _summ(results_huber[name]),
            "pearson": _summ(results_pearson[name]),
            "spearman": _summ(results_spearman[name]),
            "deg_pearson": _summ(results_deg[name]["deg_pearson"]),
            "deg_f1": _summ(results_deg[name]["deg_f1"]),
        }
        if mi_weights is not None:
            entry["mi_mse"] = _summ(results_mi_mse[name])
            entry["mi_huber"] = _summ(results_mi_huber[name])
        summary[name] = entry
    with open(os.path.join(args.output_dir, "baseline_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\nResults saved to {args.output_dir}/")
    print("  per_drug_baselines.csv")
    print("  per_cellline_baselines.csv")
    print("  per_sample_metrics.csv")
    print("  per_drug_metrics.csv")
    print("  baseline_summary.json")


if __name__ == "__main__":
    main()
