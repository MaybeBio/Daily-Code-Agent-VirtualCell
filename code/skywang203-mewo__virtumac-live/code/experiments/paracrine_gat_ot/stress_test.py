#!/usr/bin/env python3
"""Shortcut / confounder stress test with strict whole-field cross-validation.

Every split keeps all cells of one field inside a single fold, so the model can
never memorize field-level style. The script reports:

1. Univariate discriminative power of every feature (direction-adjusted AUC).
2. Feature-subset LR baselines: intensity-only shortcut, density-only shortcut,
   full 13-D input and the clean 10-D morphology/skeleton subset.
3. Architecture subtraction ablation (GAT+OT flow / GAT only / pure MLP) with
   ``--skip-neural`` to skip the neural part.
4. Per-field Simpson audit: cell count vs mean predicted probability, plus
   Spearman correlations between prediction, cell count and local density.

Outputs (in ``--out-dir``)::

    paracrine_stress_test.xlsx
    paracrine_stress_dashboard.png
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict, List, Sequence

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.io_utils import ensure_dir, write_excel  # noqa: E402
from paracrine_gat_ot.features_and_truth import CYTO_Z_COLS, build_sparse_graph_bundle  # noqa: E402
from paracrine_gat_ot.models import (  # noqa: E402
    SparseParacrineGATLayer,
    VelocityFieldNet,
    exact_1d_ot_loss,
    supervised_contrastive_loss,
    unbalanced_sinkhorn_ot,
)

SEED = 42
INTENSITY_Z = ["phalloidin_mean_norm_z", "phalloidin_std_norm_z"]
PURE_COLS = [c for c in CYTO_Z_COLS if c not in INTENSITY_Z]


def assign_strict_whole_fov_folds(df_sub: pd.DataFrame, max_folds: int = 5) -> pd.DataFrame:
    """Round-robin fold assignment over whole fields (never splits a field)."""
    df = df_sub.copy()
    rng = np.random.default_rng(SEED)
    parts = []
    for _grp, gdf in df.groupby("group"):
        gdf = gdf.copy()
        fovs = sorted(gdf["image_id"].unique().tolist())
        rng.shuffle(fovs)
        n_folds = min(max_folds, max(2, len(fovs)))
        fold_map = {fid: i % n_folds for i, fid in enumerate(fovs)}
        gdf["fold"] = gdf["image_id"].map(fold_map)
        parts.append(gdf)
    return pd.concat(parts, ignore_index=True)


def eval_lr_strict_fov(df: pd.DataFrame, feat_cols: Sequence[str]) -> Dict[str, float]:
    oof = np.zeros(len(df), dtype=np.float32)
    for fold in sorted(df["fold"].unique()):
        tr = df["fold"].values != fold
        va = ~tr
        clf = LogisticRegression(C=1.0, max_iter=1000, class_weight="balanced", random_state=SEED)
        clf.fit(df.loc[tr, feat_cols].values, (df.loc[tr, "group"] == "M2").astype(int).values)
        oof[va] = clf.predict_proba(df.loc[va, feat_cols].values)[:, 1]
    y = (df["group"] == "M2").astype(int).values
    cell_auc = float(roc_auc_score(y, oof))
    fov_df = df[["image_id", "group"]].assign(prob_m2=oof).groupby(["image_id", "group"], as_index=False)["prob_m2"].mean()
    fov_auc = float(roc_auc_score((fov_df["group"] == "M2").astype(int).values, fov_df["prob_m2"].values)) if fov_df["group"].nunique() == 2 else float("nan")
    return {"Strict_Cell_AUC": cell_auc, "Strict_FOV_AUC": fov_auc}


class UnifiedStressNet(nn.Module):
    """Configurable ablation network: optional graph edges, optional velocity field."""

    def __init__(self, node_in_dim: int, use_edges: bool = True, use_flow: bool = True, cond_dim: int = 64):
        super().__init__()
        self.use_edges = use_edges
        self.use_flow = use_flow
        self.gat1 = SparseParacrineGATLayer(node_in_dim, 64, num_heads=4, dropout=0.15)
        self.gat2 = SparseParacrineGATLayer(64, cond_dim, num_heads=4, dropout=0.15)
        self.velocity_net = VelocityFieldNet(state_dim=12, cond_dim=cond_dim) if use_flow else None
        self.cls = nn.Sequential(nn.Linear(12 + cond_dim, 48), nn.LayerNorm(48), nn.SiLU(), nn.Linear(48, 1))

    def encode(self, bundle):
        if self.use_edges:
            feat, src, dst, dist = bundle["node_feat"], bundle["edge_src"], bundle["edge_dst"], bundle["edge_dist"]
        else:
            feat = bundle["node_feat"].clone()
            feat[:, -1] = 0.0
            n = feat.shape[0]
            src = torch.arange(n, dtype=torch.long, device=feat.device)
            dst, dist = src, torch.zeros(n, dtype=torch.float32, device=feat.device)
        return self.gat2(self.gat1(feat, src, dst, dist), src, dst, dist)

    def integrate(self, x0, cond, steps: int = 4):
        dt = 1.0 / steps
        x = x0
        n = x.shape[0]
        for s in range(steps):
            t0 = torch.full((n, 1), s * dt, device=x.device)
            tm = torch.full((n, 1), (s + 0.5) * dt, device=x.device)
            t1 = torch.full((n, 1), (s + 1.0) * dt, device=x.device)
            k1 = self.velocity_net(x, t0, cond)
            k2 = self.velocity_net(x + 0.5 * dt * k1, tm, cond)
            k3 = self.velocity_net(x + 0.5 * dt * k2, tm, cond)
            k4 = self.velocity_net(x + dt * k3, t1, cond)
            x = x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        return x

    def forward(self, bundle, steps: int = 4):
        cond = self.encode(bundle)
        x0 = bundle["x_cyto"]
        x6 = self.integrate(x0, cond, steps=steps) if self.use_flow else x0
        logit = self.cls(torch.cat([x6, cond], dim=-1)).squeeze(-1)
        return x6, logit


def run_strict_neural_cv(
    df: pd.DataFrame,
    state_cols: Sequence[str],
    include_density: bool,
    use_edges: bool,
    use_flow: bool,
    epochs: int,
    device: torch.device,
) -> Dict[str, float]:
    """Whole-FOV CV for one architecture variant; returns cell and FOV AUC."""
    # node features: selected state columns (+ local density appended by the graph builder when requested)
    work = df.copy()
    keep = ["image_id", "group", "pos_x", "pos_y", "fold"]
    if "block_id" not in work.columns:
        work["block_id"] = work["group"] + "_" + work["image_id"]
    node_cols = list(state_cols)
    node_in_dim = len(node_cols) + 1
    oof = np.zeros(len(work), dtype=np.float32)
    work["_row"] = np.arange(len(work))

    for fold in sorted(work["fold"].unique()):
        tr_df = work[work["fold"] != fold].reset_index(drop=True)
        va_df = work[work["fold"] == fold].reset_index(drop=True)
        # Build graphs with the requested columns by temporarily swapping CYTO_Z_COLS order.
        g_tr = _graph_with_cols(tr_df, node_cols, include_density, device)
        g_va = _graph_with_cols(va_df, node_cols, include_density, device)

        torch.manual_seed(SEED + fold)
        rng = np.random.default_rng(SEED + fold)
        model = UnifiedStressNet(node_in_dim=node_in_dim, use_edges=use_edges, use_flow=use_flow).to(device)
        opt = torch.optim.AdamW(model.parameters(), lr=1.8e-3, weight_decay=1e-4)
        y_tr = torch.tensor((g_tr["groups"] == "M2").astype(np.float32), device=device)

        for _ in range(epochs):
            model.train()
            opt.zero_grad()
            x6, logit = model(g_tr, steps=4)
            loss = F.binary_cross_entropy_with_logits(logit, y_tr)
            if use_flow:
                # flow matching toward a shuffled same-group partner
                perm = np.concatenate([rng.permutation(np.where(g_tr["groups"] == g)[0]) for g in ["M1", "M2"]])
                x0 = g_tr["x_cyto"]
                x1 = x0[torch.tensor(perm, device=device)]
                cond = model.encode(g_tr)
                tau = torch.rand((len(x0), 1), device=device)
                x_tau = (1 - tau) * x0 + tau * x1 + 0.03 * torch.randn_like(x0)
                loss = loss + 0.5 * F.mse_loss(model.velocity_net(x_tau, tau, cond), x1 - x0)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
            opt.step()

        model.eval()
        with torch.no_grad():
            _x6, logit_va = model(g_va, steps=4)
            prob = torch.sigmoid(logit_va).cpu().numpy()
        oof[work.loc[work["fold"] == fold, "_row"].values] = prob

    y = (work["group"] == "M2").astype(int).values
    cell_auc = float(roc_auc_score(y, oof))
    fov_df = work[["image_id", "group"]].assign(prob_m2=oof).groupby(["image_id", "group"], as_index=False)["prob_m2"].mean()
    fov_auc = float(roc_auc_score((fov_df["group"] == "M2").astype(int).values, fov_df["prob_m2"].values))
    return {"Strict_Cell_AUC": cell_auc, "Strict_FOV_AUC": fov_auc}


def _graph_with_cols(df_sub: pd.DataFrame, state_cols: Sequence[str], include_density: bool, device: torch.device) -> Dict[str, Any]:
    """Build a paracrine graph using an arbitrary subset of z-features."""
    tmp = df_sub.copy()
    # build_sparse_graph_bundle expects CYTO_Z_COLS; provide dummy columns for the rest.
    for c in CYTO_Z_COLS:
        if c not in state_cols:
            tmp[c] = 0.0
    g = build_sparse_graph_bundle(tmp, radius_um=100.0, device=str(device))
    keep_idx = [CYTO_Z_COLS.index(c) for c in state_cols]
    x_cyto = g["x_cyto"][:, keep_idx]
    node_feat = torch.cat([g["node_feat"][:, keep_idx], g["node_feat"][:, -1:]], dim=1)
    if not include_density:
        node_feat = node_feat.clone()
        node_feat[:, -1] = 0.0
    g["x_cyto"] = x_cyto
    g["node_feat"] = node_feat
    return g


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Shortcut and confounder stress test.")
    parser.add_argument("--dataset", type=Path, required=True, help="paracrine_dataset.pt")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--epochs", type=int, default=120)
    parser.add_argument("--skip-neural", action="store_true")
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    device = args.device
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device = torch.device(device)
    out_dir = ensure_dir(args.out_dir)

    data = torch.load(args.dataset, map_location="cpu", weights_only=False)
    df_2h = pd.concat(
        [data["df_2h_m12"], data["df_2h_m0"], data["df_2h_blk"]], ignore_index=True
    )
    df_2h = df_2h[df_2h["group"].isin(["M1", "M2"])].copy()

    # Recompute a per-cell local density feature (within each field) on the 2h table.
    density_rows = []
    for (_img, _grp), gdf in df_2h.groupby(["image_id", "group"]):
        coords = gdf[["pos_x", "pos_y"]].values.astype(np.float32)
        if len(coords) > 1:
            from scipy.spatial import cKDTree

            tree = cKDTree(coords)
            deg = np.array([len(tree.query_ball_point(c, r=100.0)) - 1 for c in coords], dtype=np.float32)
        else:
            deg = np.zeros(len(coords), dtype=np.float32)
        density_rows.append(pd.Series(np.log1p(deg), index=gdf.index))
    df_2h["local_density"] = pd.concat(density_rows).sort_index().values

    df = assign_strict_whole_fov_folds(df_2h, max_folds=5)
    print("=== strict whole-field folds ===")
    for grp in ["M1", "M2"]:
        sub = df[df["group"] == grp]
        print(f"2h {grp}: {sub['image_id'].nunique()} fields ({len(sub)} cells)")

    all_feats = list(CYTO_Z_COLS) + ["local_density"]
    uni_rows: List[Dict[str, Any]] = []
    y_all = (df["group"] == "M2").astype(int).values
    for feat in all_feats:
        auc = float(roc_auc_score(y_all, df[feat].values))
        uni_rows.append({"Feature": feat, "Raw_AUC": auc, "Univariate_AUC": max(auc, 1.0 - auc)})
    df_uni = pd.DataFrame(uni_rows).sort_values("Univariate_AUC", ascending=False).reset_index(drop=True)

    subsets = [
        ("All_13D_With_Intensity_Density", list(CYTO_Z_COLS) + ["local_density"]),
        ("Intensity_Only_2D_Shortcut", INTENSITY_Z),
        ("Density_Only_1D_Shortcut", ["local_density"]),
        ("Pure_Morph_Skel_10D_Clean", PURE_COLS),
    ]
    sub_rows: List[Dict[str, Any]] = []
    for name, cols in subsets:
        res = eval_lr_strict_fov(df, cols)
        sub_rows.append({"Feature_Subset": name, "N_features": len(cols), **res})
        print(f"  LR  {name:<34s} | CellAUC={res['Strict_Cell_AUC']:.4f} | FOVAUC={res['Strict_FOV_AUC']:.4f}")
    df_subset = pd.DataFrame(sub_rows)

    arch_rows: List[Dict[str, Any]] = []
    if not args.skip_neural:
        for feat_label, cols, inc_density in (
            ("All_13D_With_Intensity_Density", list(CYTO_Z_COLS), True),
            ("Pure_Morph_Skel_10D_Clean", PURE_COLS, False),
        ):
            for arch_name, use_edges, use_flow in (
                ("GAT_Plus_OTCFM", True, True),
                ("GAT_Only_NoFlow", True, False),
                ("Pure_MLP_NoGraph_NoFlow", False, False),
            ):
                res = run_strict_neural_cv(df, cols, inc_density, use_edges, use_flow, args.epochs, device)
                arch_rows.append({"Feature_Label": feat_label, "Arch": arch_name, **res})
                print(f"  NN  {feat_label:<32s} | {arch_name:<24s} | CellAUC={res['Strict_Cell_AUC']:.4f} | FOVAUC={res['Strict_FOV_AUC']:.4f}")
    df_arch = pd.DataFrame(arch_rows)

    # Simpson audit: per-field cell count vs mean predicted probability (LR full input as proxy).
    oof_full = np.zeros(len(df), dtype=np.float32)
    for fold in sorted(df["fold"].unique()):
        tr = df["fold"].values != fold
        clf = LogisticRegression(C=1.0, max_iter=1000, class_weight="balanced", random_state=SEED)
        clf.fit(df.loc[tr, all_feats].values, y_all[tr])
        oof_full[~tr] = clf.predict_proba(df.loc[~tr, all_feats].values)[:, 1]
    fov_audit = (
        df[["image_id", "group", "local_density"]]
        .assign(prob_m2=oof_full)
        .groupby(["image_id", "group"], as_index=False)
        .agg(cell_count=("prob_m2", "size"), mean_prob_m2=("prob_m2", "mean"), mean_local_density=("local_density", "mean"))
    )
    corr_rows = []
    for grp in ["M1", "M2"]:
        sub = fov_audit[fov_audit["group"] == grp]
        if len(sub) >= 3:
            rho_cnt, p_cnt = spearmanr(sub["cell_count"], sub["mean_prob_m2"])
            rho_den, p_den = spearmanr(sub["mean_local_density"], sub["mean_prob_m2"])
            corr_rows.append({"Group": grp, "Spearman_cellcount_vs_prob": float(rho_cnt), "p_count": float(p_cnt),
                              "Spearman_density_vs_prob": float(rho_den), "p_density": float(p_den)})
    df_corr = pd.DataFrame(corr_rows)

    print("\n=== objective stress-test summary ===")
    int_auc = float(df_subset.loc[df_subset["Feature_Subset"] == "Intensity_Only_2D_Shortcut", "Strict_Cell_AUC"].iloc[0])
    den_auc = float(df_subset.loc[df_subset["Feature_Subset"] == "Density_Only_1D_Shortcut", "Strict_Cell_AUC"].iloc[0])
    pure_auc = float(df_subset.loc[df_subset["Feature_Subset"] == "Pure_Morph_Skel_10D_Clean", "Strict_Cell_AUC"].iloc[0])
    print(f"Intensity_Only AUC = {int_auc:.4f} | Density_Only AUC = {den_auc:.4f} | Pure_Morph_Skel_10D LR AUC = {pure_auc:.4f}")

    sheets = {
        "Single_Feature_AUC": df_uni,
        "Feature_Subset_Shortcut": df_subset,
        "Strict_Arch_Ablation": df_arch if len(df_arch) else pd.DataFrame(columns=["Feature_Label", "Arch", "Strict_Cell_AUC", "Strict_FOV_AUC"]),
        "FOV_Simpson_Audit": fov_audit,
        "Confounder_Correlation": df_corr if len(df_corr) else pd.DataFrame(columns=["Group"]),
    }
    xlsx = write_excel(out_dir / "paracrine_stress_test.xlsx", sheets)
    print(f"Stress-test report -> {xlsx}")

    # Four-panel dashboard.
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(15, 11), constrained_layout=True)
    ax = axes[0, 0]
    top = df_uni.head(10).iloc[::-1]
    ax.barh(top["Feature"], top["Univariate_AUC"], color="#4C72B0")
    ax.set_xlabel("Univariate ROC AUC")
    ax.set_title("A. Single-feature discriminative power")

    ax = axes[0, 1]
    x = np.arange(len(df_subset))
    ax.bar(x - 0.2, df_subset["Strict_Cell_AUC"], width=0.4, label="Cell AUC", color="#4C72B0")
    ax.bar(x + 0.2, df_subset["Strict_FOV_AUC"], width=0.4, label="FOV AUC", color="#55A868")
    ax.set_xticks(x)
    ax.set_xticklabels(df_subset["Feature_Subset"], rotation=18, ha="right", fontsize=8)
    ax.set_ylabel("ROC AUC")
    ax.set_title("B. Feature-subset shortcut test (strict whole-field CV)")
    ax.legend(frameon=False)

    ax = axes[1, 0]
    if len(df_arch):
        labels = [f"{r.Feature_Label.split('_')[0]}\n{r.Arch}" for r in df_arch.itertuples()]
        ax.bar(range(len(df_arch)), df_arch["Strict_Cell_AUC"], color="#E76F51")
        ax.set_xticks(range(len(df_arch)))
        ax.set_xticklabels(labels, fontsize=7)
        ax.set_ylabel("Strict whole-field cell ROC AUC")
        ax.set_title("C. Architecture subtraction ablation")
    else:
        ax.axis("off")
        ax.set_title("C. Architecture ablation skipped (--skip-neural)")

    ax = axes[1, 1]
    for grp, color in (("M1", "#D62728"), ("M2", "#1F77B4")):
        sub = fov_audit[fov_audit["group"] == grp]
        ax.scatter(sub["cell_count"], sub["mean_prob_m2"], color=color, label=grp, s=30, alpha=0.85)
    ax.set_xlabel("Cells per field")
    ax.set_ylabel("Mean P(M2)")
    ax.set_title("D. Simpson audit: field size vs prediction")
    ax.legend(frameon=False)
    for a in axes.ravel():
        a.spines["top"].set_visible(False)
        a.spines["right"].set_visible(False)
    fig.savefig(out_dir / "paracrine_stress_dashboard.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Dashboard -> {out_dir / 'paracrine_stress_dashboard.png'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
