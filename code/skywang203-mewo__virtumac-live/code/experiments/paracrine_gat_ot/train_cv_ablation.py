#!/usr/bin/env python3
"""Five-fold spatial CV and four-way ablation for the paracrine-GAT / OT branch.

Variants compared on the same folds:

* ``Paracrine_Full``   : GAT encoder + OT flow matching + 18h heads
* ``Paracrine_NoEdge`` : edge-cut ablation (self loops only, density zeroed)
* ``MLP_Baseline``     : single-cell MLP without graph or flow
* ``LogisticRegression``: linear baseline on the 12 z-scored features

Outputs (in ``--out-dir``)::

    paracrine_cv_results.xlsx
        Ablation_Benchmark, Group_Fate_Summary, FOV_Level_Predictions,
        OOF_M1_M2_SingleCell, Unseen_M0_SingleCell, Unseen_BLK_SingleCell
    paracrine_best_model.pt     (state dict of the best OOF fold)
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from scipy.stats import wasserstein_distance
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import ensure_dir, write_excel  # noqa: E402
from paracrine_gat_ot.features_and_truth import build_sparse_graph_bundle  # noqa: E402
from paracrine_gat_ot.models import (  # noqa: E402
    MLPBaseline,
    ParacrineFateModel,
    exact_1d_ot_loss,
    supervised_contrastive_loss,
    unbalanced_sinkhorn_ot,
)

SEED = 42
EPOCHS = 180
BATCH_PER_GROUP = 80
LR = 1.8e-3
WEIGHT_DECAY = 1e-4
LABEL_SMOOTH = 0.05


def sliced_wasserstein_distance(X_pred: np.ndarray, X_true: np.ndarray, n_proj: int = 120, seed: int = 42) -> float:
    rng = np.random.default_rng(seed)
    dirs = rng.normal(size=(X_pred.shape[1], n_proj))
    dirs /= np.linalg.norm(dirs, axis=0, keepdims=True)
    p_proj = X_pred @ dirs
    t_proj = X_true @ dirs
    return float(np.mean([wasserstein_distance(p_proj[:, k], t_proj[:, k]) for k in range(n_proj)]))


def train_paracrine_fold(g_train, pool_6h_tr, truth, device, use_edges: bool = True, seed: int = 42) -> ParacrineFateModel:
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = ParacrineFateModel(node_in_dim=13, state_dim=12, cond_dim=64, use_edges=use_edges).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    sch = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOCHS, eta_min=1e-5)
    idx_map = {grp: np.where(g_train["groups"] == grp)[0] for grp in ["M1", "M2"]}
    x0_all = g_train["x_cyto"]

    for _ in range(EPOCHS):
        model.train()
        opt.zero_grad()
        c_all = model.encode(g_train)
        l_cfm = l_end = l_mol = l_bce = 0.0
        sup_embs, sup_lbls = [], []

        for y_val, grp in [(0.0, "M1"), (1.0, "M2")]:
            idx_2h = idx_map[grp]
            sel_2h = np.random.choice(idx_2h, size=BATCH_PER_GROUP, replace=(len(idx_2h) < BATCH_PER_GROUP))
            x0_b, c0_b = x0_all[sel_2h], c_all[sel_2h]
            pool_6 = pool_6h_tr[grp]
            x6_b = pool_6[torch.randint(0, len(pool_6), (BATCH_PER_GROUP,), device=device)]

            pi = unbalanced_sinkhorn_ot(x0_b.detach(), x6_b.detach(), eps=0.08, rho=0.6)
            flat_p = pi.reshape(-1) + 1e-12
            flat_p = flat_p / flat_p.sum()
            pair_idx = torch.multinomial(flat_p, num_samples=BATCH_PER_GROUP, replacement=True)
            x0_p = x0_b[pair_idx // BATCH_PER_GROUP]
            c0_p = c0_b[pair_idx // BATCH_PER_GROUP]
            x6_p = x6_b[pair_idx % BATCH_PER_GROUP]

            tau = torch.rand((BATCH_PER_GROUP, 1), device=device)
            x_tau = (1.0 - tau) * x0_p + tau * x6_p + 0.03 * torch.randn_like(x0_p)
            pred_v = model.velocity_net(x_tau, tau, c0_p)
            l_cfm = l_cfm + F.mse_loss(pred_v, x6_p - x0_p)

            pred_x6 = model.integrate_2h_to_6h(x0_p, c0_p, steps=4)
            l_end = l_end + F.smooth_l1_loss(pred_x6, x6_p)

            pred_mol, fate_logit = model.predict_fates(pred_x6, c0_p)
            inos_pool, arg1_pool = truth["INOS"][grp], truth["ARG1"][grp]
            t_inos = inos_pool[torch.randint(0, len(inos_pool), (BATCH_PER_GROUP,), device=device)]
            t_arg1 = arg1_pool[torch.randint(0, len(arg1_pool), (BATCH_PER_GROUP,), device=device)]
            l_mol = l_mol + exact_1d_ot_loss(pred_mol[:, 0], t_inos) + exact_1d_ot_loss(pred_mol[:, 1], t_arg1)

            y_smooth = y_val * (1.0 - LABEL_SMOOTH) + 0.5 * LABEL_SMOOTH
            l_bce = l_bce + F.binary_cross_entropy_with_logits(fate_logit, torch.full((BATCH_PER_GROUP,), y_smooth, device=device))
            sup_embs.append(c0_p)
            sup_lbls.append(torch.full((BATCH_PER_GROUP,), int(y_val), dtype=torch.long, device=device))

        l_sup = supervised_contrastive_loss(torch.cat(sup_embs, dim=0), torch.cat(sup_lbls, dim=0))
        total = (l_cfm / 2.0) + 0.5 * (l_end / 2.0) + 1.0 * (l_mol / 2.0) + 0.8 * (l_bce / 2.0) + 0.25 * l_sup
        total.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        opt.step()
        sch.step()
    return model


def train_mlp_fold(g_train, pool_6h_tr, truth, device, seed: int = 42) -> MLPBaseline:
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = MLPBaseline(state_dim=12, hidden_dim=96).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    sch = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOCHS, eta_min=1e-5)
    idx_map = {grp: np.where(g_train["groups"] == grp)[0] for grp in ["M1", "M2"]}
    x0_all = g_train["x_cyto"]

    for _ in range(EPOCHS):
        model.train()
        opt.zero_grad()
        l_end = l_mol = l_bce = 0.0
        for y_val, grp in [(0.0, "M1"), (1.0, "M2")]:
            idx_2h = idx_map[grp]
            sel_2h = np.random.choice(idx_2h, size=BATCH_PER_GROUP, replace=(len(idx_2h) < BATCH_PER_GROUP))
            x0_b = x0_all[sel_2h]
            pool_6 = pool_6h_tr[grp]
            x6_b = pool_6[torch.randint(0, len(pool_6), (BATCH_PER_GROUP,), device=device)]
            pi = unbalanced_sinkhorn_ot(x0_b.detach(), x6_b.detach(), eps=0.08, rho=0.6)
            flat_p = pi.reshape(-1) + 1e-12
            flat_p = flat_p / flat_p.sum()
            pair_idx = torch.multinomial(flat_p, num_samples=BATCH_PER_GROUP, replacement=True)
            x0_p, x6_p = x0_b[pair_idx // BATCH_PER_GROUP], x6_b[pair_idx % BATCH_PER_GROUP]

            pred_x6, pred_mol, fate_logit = model(x0_p)
            l_end = l_end + F.smooth_l1_loss(pred_x6, x6_p)
            inos_pool, arg1_pool = truth["INOS"][grp], truth["ARG1"][grp]
            t_inos = inos_pool[torch.randint(0, len(inos_pool), (BATCH_PER_GROUP,), device=device)]
            t_arg1 = arg1_pool[torch.randint(0, len(arg1_pool), (BATCH_PER_GROUP,), device=device)]
            l_mol = l_mol + exact_1d_ot_loss(pred_mol[:, 0], t_inos) + exact_1d_ot_loss(pred_mol[:, 1], t_arg1)
            y_smooth = y_val * (1.0 - LABEL_SMOOTH) + 0.5 * LABEL_SMOOTH
            l_bce = l_bce + F.binary_cross_entropy_with_logits(fate_logit, torch.full((BATCH_PER_GROUP,), y_smooth, device=device))

        total = 0.5 * (l_end / 2.0) + 1.0 * (l_mol / 2.0) + 0.8 * (l_bce / 2.0)
        total.backward()
        opt.step()
        sch.step()
    return model


@torch.no_grad()
def infer_neural_model(model, graph_bundle, device, is_mlp: bool = False):
    model.eval()
    if is_mlp:
        x6, mol, logit = model(graph_bundle["x_cyto"])
    else:
        c0 = model.encode(graph_bundle)
        x6 = model.integrate_2h_to_6h(graph_bundle["x_cyto"], c0, steps=12)
        mol, logit = model.predict_fates(x6, c0)
    prob_m2 = torch.sigmoid(logit)
    return (
        x6.cpu().numpy(),
        mol[:, 0].cpu().numpy(),
        mol[:, 1].cpu().numpy(),
        logit.cpu().numpy(),
        prob_m2.cpu().numpy(),
    )


def fov_aggregate(meta_df: pd.DataFrame, prob: np.ndarray) -> pd.DataFrame:
    return (
        meta_df[["image_id", "group"]]
        .assign(prob_m2=prob)
        .groupby(["image_id", "group"], as_index=False)["prob_m2"]
        .mean()
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Paracrine-GAT 5-fold CV and ablation.")
    parser.add_argument("--dataset", type=Path, required=True, help="paracrine_dataset.pt from features_and_truth.py")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--epochs", type=int, default=EPOCHS)
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    global EPOCHS
    EPOCHS = args.epochs

    device = args.device
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device = torch.device(device)
    out_dir = ensure_dir(args.out_dir)

    data = torch.load(args.dataset, map_location="cpu", weights_only=False)
    df_2h_m12, df_6h_m12 = data["df_2h_m12"], data["df_6h_m12"]
    df_2h_m0, df_2h_blk = data["df_2h_m0"], data["df_2h_blk"]
    cyto_cols = data["cyto_z_cols"]
    radius_um = float(data["radius_um"])
    n_folds = int(data["n_folds"])
    truth = {mk: {g: v.to(device) for g, v in data["truth"][mk].items()} for mk in data["truth"]}
    truth_stats = data["truth_stats"]

    oof_records: Dict[str, List[pd.DataFrame]] = {k: [] for k in ["Paracrine_Full", "Paracrine_NoEdge", "MLP_Baseline", "LogisticRegression"]}
    extrap_records: Dict[str, Dict[str, List[pd.DataFrame]]] = {
        v: {"M0": [], "BLK": []} for v in ["Paracrine_Full", "Paracrine_NoEdge", "MLP_Baseline", "LogisticRegression"]
    }
    learned_lambdas: List[float] = []
    best_auc = -1.0
    weight_path = out_dir / "paracrine_best_model.pt"
    t0 = time.time()

    print(f"=== {n_folds}-fold spatial CV on {device} ===")
    for fold in range(n_folds):
        tr_df = df_2h_m12[df_2h_m12["fold"] != fold].reset_index(drop=True)
        va_df = df_2h_m12[df_2h_m12["fold"] == fold].reset_index(drop=True)
        tr_6h = df_6h_m12[df_6h_m12["fold"] != fold].reset_index(drop=True)

        g_tr = build_sparse_graph_bundle(tr_df, radius_um, str(device))
        g_va = build_sparse_graph_bundle(va_df, radius_um, str(device))
        g_m0 = build_sparse_graph_bundle(df_2h_m0, radius_um, str(device)) if len(df_2h_m0) else None
        g_blk = build_sparse_graph_bundle(df_2h_blk, radius_um, str(device)) if len(df_2h_blk) else None
        pool_6h_tr = {
            grp: torch.tensor(tr_6h[tr_6h["group"] == grp][cyto_cols].values, dtype=torch.float32, device=device)
            for grp in ["M1", "M2"]
        }

        m_full = train_paracrine_fold(g_tr, pool_6h_tr, truth, device, use_edges=True, seed=SEED + fold)
        lam_val = (F.softplus(m_full.gat1.raw_lambda) + 5.0).mean().item()
        learned_lambdas.append(lam_val)
        m_noedge = train_paracrine_fold(g_tr, pool_6h_tr, truth, device, use_edges=False, seed=SEED + fold)
        m_mlp = train_mlp_fold(g_tr, pool_6h_tr, truth, device, seed=SEED + fold)

        # Logistic regression baseline on the 12 z-scored cytoskeleton features.
        X_tr_lr = g_tr["x_cyto"].cpu().numpy()
        y_tr_lr = (g_tr["groups"] == "M2").astype(int)
        X_va_lr = g_va["x_cyto"].cpu().numpy()
        clf_lr = LogisticRegression(C=1.0, max_iter=1000, class_weight="balanced", random_state=SEED + fold)
        clf_lr.fit(X_tr_lr, y_tr_lr)

        for variant, model, is_mlp in (
            ("Paracrine_Full", m_full, False),
            ("Paracrine_NoEdge", m_noedge, False),
            ("MLP_Baseline", m_mlp, True),
        ):
            _x6, _inos, _arg1, logit, prob = infer_neural_model(model, g_va, device, is_mlp=is_mlp)
            oof_records[variant].append(
                g_va["meta_df"].assign(prob_m2=prob, logit=logit, fold=fold, variant=variant)
            )
            for grp_name, g_ext in (("M0", g_m0), ("BLK", g_blk)):
                if g_ext is None:
                    continue
                _x6e, _ie, _ae, _le, pe = infer_neural_model(model, g_ext, device, is_mlp=is_mlp)
                extrap_records[variant][grp_name].append(g_ext["meta_df"].assign(prob_m2=pe, fold=fold, variant=variant))

        prob_lr = clf_lr.predict_proba(X_va_lr)[:, 1]
        oof_records["LogisticRegression"].append(
            g_va["meta_df"].assign(prob_m2=prob_lr, logit=np.log(np.clip(prob_lr, 1e-6, 1 - 1e-6) / np.clip(1 - prob_lr, 1e-6, 1.0)), fold=fold, variant="LogisticRegression")
        )
        for grp_name, g_ext in (("M0", g_m0), ("BLK", g_blk)):
            if g_ext is None:
                continue
            pe = clf_lr.predict_proba(g_ext["x_cyto"].cpu().numpy())[:, 1]
            extrap_records["LogisticRegression"][grp_name].append(g_ext["meta_df"].assign(prob_m2=pe, fold=fold, variant="LogisticRegression"))

        y_va = (va_df["group"] == "M2").astype(int).values
        fold_auc = roc_auc_score(y_va, oof_records["Paracrine_Full"][-1]["prob_m2"].values)
        lr_auc = roc_auc_score(y_va, prob_lr)
        if fold_auc > best_auc:
            best_auc = fold_auc
            torch.save(m_full.state_dict(), weight_path)
        print(f"Fold {fold + 1}/{n_folds} | Paracrine_Full Val AUC = {fold_auc:.4f} | LR Val AUC = {lr_auc:.4f} | Lambda = {lam_val:.1f} um", flush=True)

    print(f"\nCV finished in {time.time() - t0:.1f}s | mean learned Lambda = {np.mean(learned_lambdas):.1f} um")

    # ---------------- metrics and tables ---------------- #
    bench_rows: List[Dict[str, Any]] = []
    fov_rows: List[Dict[str, Any]] = []
    for variant in oof_records:
        oof = pd.concat(oof_records[variant], ignore_index=True)
        y_true = (oof["group"] == "M2").astype(int).values
        prob = oof["prob_m2"].values
        cell_auc = roc_auc_score(y_true, prob)
        fov_oof = fov_aggregate(oof, prob)
        fov_auc = roc_auc_score((fov_oof["group"] == "M2").astype(int).values, fov_oof["prob_m2"].values)
        fov_hat = (fov_oof["prob_m2"].values >= 0.5).astype(int)
        fov_bacc = float(np.mean([accuracy_score((fov_oof["group"] == g).astype(int), fov_hat) for g in ["M1", "M2"]]))
        bench_rows.append(
            {
                "Variant": variant,
                "SingleCell_ROC_AUC": float(cell_auc),
                "FOV_Level_ROC_AUC": float(fov_auc),
                "FOV_F1": float(f1_score((fov_oof["group"] == "M2").astype(int), fov_hat)),
                "FOV_BalancedAcc": fov_bacc,
                "N_single_cells": int(len(oof)),
                "N_fields": int(len(fov_oof)),
            }
        )
        fov_rows.append(fov_oof.assign(variant=variant))

        for grp_name in ("M0", "BLK"):
            if extrap_records[variant][grp_name]:
                ext = pd.concat(extrap_records[variant][grp_name], ignore_index=True)
                ext_fov = fov_aggregate(ext, ext["prob_m2"].values)
                fov_rows.append(ext_fov.assign(variant=variant))
                print(f"  {variant:<20s} unseen {grp_name}: mean FOV P(M2) = {ext_fov['prob_m2'].mean():.3f}")

    df_bench = pd.DataFrame(bench_rows)
    df_fov = pd.concat(fov_rows, ignore_index=True)

    group_rows: List[Dict[str, Any]] = []
    for variant in df_fov["variant"].unique():
        for grp in ["M0", "M1", "M2", "BLK"]:
            sub = df_fov[(df_fov["variant"] == variant) & (df_fov["group"] == grp)]
            if len(sub):
                group_rows.append(
                    {
                        "Variant": variant, "Group": grp, "N_fields": len(sub),
                        "Mean_P_M2": float(sub["prob_m2"].mean()),
                        "SD_P_M2": float(sub["prob_m2"].std(ddof=0)),
                    }
                )
    df_group = pd.DataFrame(group_rows)

    oof_full = pd.concat([pd.concat(oof_records[v], ignore_index=True) for v in oof_records], ignore_index=True)
    unseen_m0 = pd.concat([pd.concat(extrap_records[v]["M0"], ignore_index=True) for v in extrap_records if extrap_records[v]["M0"]], ignore_index=True) if any(extrap_records[v]["M0"] for v in extrap_records) else pd.DataFrame()
    unseen_blk = pd.concat([pd.concat(extrap_records[v]["BLK"], ignore_index=True) for v in extrap_records if extrap_records[v]["BLK"]], ignore_index=True) if any(extrap_records[v]["BLK"] for v in extrap_records) else pd.DataFrame()

    sheets = {
        "Ablation_Benchmark": df_bench,
        "Group_Fate_Summary": df_group,
        "FOV_Level_Predictions": df_fov,
        "OOF_M1_M2_SingleCell": oof_full,
    }
    if len(unseen_m0):
        sheets["Unseen_M0_SingleCell"] = unseen_m0
    if len(unseen_blk):
        sheets["Unseen_BLK_SingleCell"] = unseen_blk
    xlsx = write_excel(out_dir / "paracrine_cv_results.xlsx", sheets)
    print("\n=== four-way ablation benchmark ===")
    print(df_bench.to_string(index=False))
    print(f"\nResults written: {xlsx}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
