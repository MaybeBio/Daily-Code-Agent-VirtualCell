"""Directive 0226b: Train & Falsify CellGemma ⋉ sgc_sheaf across all 3 axes on Norman CRISPRa (ZERO LLM re-inference).

Compares 6 models on strict leakage-free held-out splits (both_genes_seen=33, one_gene_seen=54, both_genes_unseen=11):
  1. mean_shift
  2. additive
  3. cellgemma (frozen A_prior)
  4. linear_ridge_fusion (train-CV scalar linear ridge blending denoised CellGemma + seen anchors)
  5. sgc_k0_only (mean-only K=1 ablation: isolates distributional gain of k=1..7)
  6. sgc_sheaf (K=8 Hermite-Gaussian distributional fibers + Cayley orthogonal sheaf + bilinear epistasis, 3 seeds)

Saves under results/0226b_sgc_sheaf/:
  summary.json, summary.csv, epistasis_and_emd_comparison.png, bimodal_recovery_gallery.png, b1_abstention_curve.png
"""

from __future__ import annotations

import csv
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import torch
import torch.nn.functional as F
from scipy.stats import spearmanr, wasserstein_distance
from sklearn.linear_model import RidgeCV

from sgc_bio.b1_radar import B1AbstentionRadar, evaluate_b1_abstention
from sgc_bio.eval_harness import (
    assert_zero_split_leakage,
    compute_additive_prediction,
    compute_train_mean_shift,
    evaluate_prediction_dict,
    parse_perturbation_genes,
    pearson_delta,
    top_de_indices,
)
from sgc_bio.paths import repo_root
from sgc_bio.sgc_sheaf import (
    CellGemmaSGCModel,
    HermiteQuantileFiber,
    fit_train_manifold_and_sheaf,
)
from sgc_bio.truth_proxy import sarle_bimodality_coefficient

ROOT = repo_root()
CACHE_NPZ = ROOT / "results/0226a_norman_baseline/cellgemma_aprior_cache.npz"
H5AD_PATH = ROOT / "data/NormanWeissman2019_filtered.h5ad"
OUT_DIR = ROOT / "results/0226b_sgc_sheaf"
OUT_DIR.mkdir(parents=True, exist_ok=True)
NAMED_SILENT_FAILURES = ["BCL2L11_BAK1", "MAP2K6_SPI1", "TGFBR2_ETS2", "MAP2K3_MAP2K6", "MAP2K3_ELMSAN1"]


def build_causal_inputs(
    perts: list[str],
    cg_deltas: dict[str, np.ndarray],
    train_single_deltas: dict[str, np.ndarray],
    n_genes: int,
    mask_self_for_singles: bool = False,
) -> dict[str, np.ndarray]:
    """Build strictly causal, zero-leakage model inputs for each perturbation."""
    B = len(perts)
    dcg_ab = np.zeros((B, n_genes), dtype=np.float32)
    dcg_a = np.zeros((B, n_genes), dtype=np.float32)
    dcg_b = np.zeros((B, n_genes), dtype=np.float32)
    sa = np.zeros((B, n_genes), dtype=np.float32)
    sb = np.zeros((B, n_genes), dtype=np.float32)
    ha = np.zeros((B, 1), dtype=np.float32)
    hb = np.zeros((B, 1), dtype=np.float32)
    is_dbl = np.zeros((B, 1), dtype=np.float32)

    # Single-gene frozen CellGemma lookup (zero label access — purely frozen A_prior!)
    cg_singles = {parse_perturbation_genes(p)[0]: cg_deltas[p] for p in cg_deltas if len(parse_perturbation_genes(p)) == 1}

    for i, p in enumerate(perts):
        dcg_ab[i] = cg_deltas[p]
        gs = parse_perturbation_genes(p)
        if len(gs) >= 2:
            is_dbl[i, 0] = 1.0
            ga, gb = gs[0], gs[1]
            dcg_a[i] = cg_singles.get(ga, cg_deltas[p])
            dcg_b[i] = cg_singles.get(gb, cg_deltas[p])
            if ga in train_single_deltas:
                sa[i] = train_single_deltas[ga]
                ha[i, 0] = 1.0
            if gb in train_single_deltas:
                sb[i] = train_single_deltas[gb]
                hb[i, 0] = 1.0
        elif len(gs) == 1:
            ga = gs[0]
            dcg_a[i] = cg_singles.get(ga, cg_deltas[p])
            if not mask_self_for_singles and ga in train_single_deltas:
                sa[i] = train_single_deltas[ga]
                ha[i, 0] = 1.0

    return {
        "delta_cg_ab": dcg_ab,
        "delta_cg_a": dcg_a,
        "delta_cg_b": dcg_b,
        "seen_anchor_a": sa,
        "seen_anchor_b": sb,
        "has_seen_a": ha,
        "has_seen_b": hb,
        "is_double": is_dbl,
    }


def fit_linear_ridge_fusion(
    train_perts: list[str],
    all_perts: list[str],
    cg_deltas: dict[str, np.ndarray],
    true_deltas: dict[str, np.ndarray],
    train_single_deltas: dict[str, np.ndarray],
    U_r: np.ndarray,
) -> dict[str, np.ndarray]:
    """Honest comparator: closed-form RidgeCV linear blending of denoised CellGemma + seen-single anchors
    fitted strictly on train (with LOO masking on train singles so ridge never cheats on single-gene identity!)."""
    r = U_r.shape[1]
    cg_singles = {parse_perturbation_genes(p)[0]: cg_deltas[p] for p in cg_deltas if len(parse_perturbation_genes(p)) == 1}

    def _feats_for(perts: list[str], is_train: bool) -> np.ndarray:
        rows = []
        for p in perts:
            gs = parse_perturbation_genes(p)
            z_cg = cg_deltas[p] @ U_r
            if len(gs) >= 2:
                ga, gb = gs[0], gs[1]
                z_sa = (train_single_deltas[ga] @ U_r) if ga in train_single_deltas else np.zeros(r, dtype=np.float32)
                z_sb = (train_single_deltas[gb] @ U_r) if gb in train_single_deltas else np.zeros(r, dtype=np.float32)
                z_ca = cg_singles.get(ga, cg_deltas[p]) @ U_r
                z_cb = cg_singles.get(gb, cg_deltas[p]) @ U_r
                z_seen_sum = z_sa + z_sb
                z_unseen_cg = (0.0 if ga in train_single_deltas else 1.0) * z_ca + (0.0 if gb in train_single_deltas else 1.0) * z_cb
                n_s = float((ga in train_single_deltas) + (gb in train_single_deltas))
                rows.append(np.concatenate([z_cg, z_seen_sum, z_unseen_cg, [n_s / 2.0, 1.0]]))
            else:
                # For train singles, mask self to zero so ridge learns CellGemma denoising cleanly without trivial identity!
                z_seen_sum = np.zeros(r, dtype=np.float32) if is_train else ((train_single_deltas[gs[0]] @ U_r) if gs[0] in train_single_deltas else np.zeros(r, dtype=np.float32))
                rows.append(np.concatenate([z_cg, z_seen_sum, z_cg, [0.0, 0.0]]))
        return np.stack(rows, axis=0)

    # Augment train doubles with masked versions (1-seen and 0-seen) strictly inside train so RidgeCV handles all 3 test regimes!
    X_list = [_feats_for(train_perts, is_train=True)]
    Y_list = [np.stack([true_deltas[p] @ U_r for p in train_perts], axis=0)]
    train_doubles = [p for p in train_perts if len(parse_perturbation_genes(p)) >= 2]
    for mode in ("drop_a", "drop_b", "drop_both"):
        sub_x = []
        sub_y = []
        for p in train_doubles:
            ga, gb = parse_perturbation_genes(p)[:2]
            z_cg = cg_deltas[p] @ U_r
            z_sa = (train_single_deltas[ga] @ U_r) if (mode != "drop_a" and mode != "drop_both" and ga in train_single_deltas) else np.zeros(r, dtype=np.float32)
            z_sb = (train_single_deltas[gb] @ U_r) if (mode != "drop_b" and mode != "drop_both" and gb in train_single_deltas) else np.zeros(r, dtype=np.float32)
            z_ca = cg_singles.get(ga, cg_deltas[p]) @ U_r
            z_cb = cg_singles.get(gb, cg_deltas[p]) @ U_r
            has_a = (mode not in ("drop_a", "drop_both")) and (ga in train_single_deltas)
            has_b = (mode not in ("drop_b", "drop_both")) and (gb in train_single_deltas)
            z_unseen_cg = (0.0 if has_a else 1.0) * z_ca + (0.0 if has_b else 1.0) * z_cb
            sub_x.append(np.concatenate([z_cg, z_sa + z_sb, z_unseen_cg, [(float(has_a) + float(has_b)) / 2.0, 1.0]]))
            sub_y.append(true_deltas[p] @ U_r)
        if sub_x:
            X_list.append(np.stack(sub_x, axis=0))
            Y_list.append(np.stack(sub_y, axis=0))

    X_tr = np.concatenate(X_list, axis=0)
    Y_tr = np.concatenate(Y_list, axis=0)
    ridge = RidgeCV(alphas=np.logspace(-1, 4, 15))
    ridge.fit(X_tr, Y_tr)

    X_all = _feats_for(all_perts, is_train=False)
    Z_hat = ridge.predict(X_all).astype(np.float32)
    D_hat = Z_hat @ U_r.T
    return {p: D_hat[i].astype(np.float32) for i, p in enumerate(all_perts)}


def train_sgc_sheaf(
    manifold,
    train_perts: list[str],
    cg_deltas: dict[str, np.ndarray],
    true_deltas: dict[str, np.ndarray],
    train_single_deltas: dict[str, np.ndarray],
    true_alphas_active: dict[str, np.ndarray],
    ctrl_alpha_active: np.ndarray,
    device: torch.device,
    seed: int = 0,
    k0_only: bool = False,
    epochs: int = 240,
    lr: float = 3e-3,
    weight_decay: float = 1e-2,
    lambda_sheaf: float = 0.03,
    lambda_w2: float = 1.5,
) -> CellGemmaSGCModel:
    torch.manual_seed(seed)
    np.random.seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)

    model = CellGemmaSGCModel(
        svd_basis=manifold.svd_basis,
        active_gene_idx=manifold.active_gene_idx,
        module_assign=manifold.module_assign,
        edge_src=manifold.edge_src,
        edge_dst=manifold.edge_dst,
        edge_weights=manifold.edge_weights,
        ctrl_alpha_active=ctrl_alpha_active,
        train_mean_delta=manifold.train_mean_delta,
        k_modes=ctrl_alpha_active.shape[1],
        hidden_dim=128,
        k0_only=k0_only,
    ).to(device)

    # Strict zero-leakage training inputs: mask self on train singles so the model genuinely trains on
    # denoised CellGemma (for unseen regime), and dynamically mask 0/1/2 anchors on train doubles!
    inp_np = build_causal_inputs(train_perts, cg_deltas, train_single_deltas, manifold.svd_basis.shape[0], mask_self_for_singles=True)
    inp_t = {k: torch.tensor(v, dtype=torch.float32, device=device) for k, v in inp_np.items()}
    y_mean = torch.tensor(np.stack([true_deltas[p] for p in train_perts], axis=0), dtype=torch.float32, device=device)
    y_alpha = torch.tensor(np.stack([true_alphas_active[p] for p in train_perts], axis=0), dtype=torch.float32, device=device)

    # Train-only active gene weight emphasizes strong biological movers without touching any test data
    act_idx = manifold.active_gene_idx
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)

    is_dbl_mask = inp_t["is_double"][:, 0] > 0.5
    rng = np.random.default_rng(seed + 100)

    model.train()
    for ep in range(epochs):
        opt.zero_grad()
        # Stochastic anchor masking strictly on training doubles (40% keep both, 35% drop one, 25% drop both)
        ha = inp_t["has_seen_a"].clone()
        hb = inp_t["has_seen_b"].clone()
        sa = inp_t["seen_anchor_a"].clone()
        sb = inp_t["seen_anchor_b"].clone()
        u = rng.random(len(train_perts))
        for i in range(len(train_perts)):
            if not bool(is_dbl_mask[i]):
                continue
            if u[i] < 0.18:
                ha[i, 0] = 0.0
                sa[i].zero_()
            elif u[i] < 0.36:
                hb[i, 0] = 0.0
                sb[i].zero_()
            elif u[i] < 0.58:
                ha[i, 0] = 0.0
                hb[i, 0] = 0.0
                sa[i].zero_()
                sb[i].zero_()

        out = model(
            delta_cg_ab=inp_t["delta_cg_ab"],
            delta_cg_a=inp_t["delta_cg_a"],
            delta_cg_b=inp_t["delta_cg_b"],
            seen_anchor_a=sa,
            seen_anchor_b=sb,
            has_seen_a=ha,
            has_seen_b=hb,
            is_double=inp_t["is_double"],
        )

        # Full-17k mean MSE + active-gene mean MSE (exact Parseval k=0)
        loss_mean_all = F.mse_loss(out["pred_delta_mean"], y_mean)
        loss_mean_act = F.mse_loss(out["pred_delta_mean"][:, act_idx], y_mean[:, act_idx])
        # Exact Parseval W_2^2 loss on Hermite-Gaussian modes k=1..K-1!
        loss_w2_higher = F.mse_loss(out["pred_alpha_active"][:, :, 1:], y_alpha[:, :, 1:]) if not k0_only else torch.tensor(0.0, device=device)
        loss_sheaf = out["sheaf_energy"].mean()

        loss = 10.0 * loss_mean_all + 2.0 * loss_mean_act + lambda_w2 * loss_w2_higher + lambda_sheaf * loss_sheaf
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        opt.step()
        sched.step()

    model.eval()
    return model


@torch.no_grad()
def predict_sgc_sheaf(
    model: CellGemmaSGCModel,
    perts: list[str],
    cg_deltas: dict[str, np.ndarray],
    train_single_deltas: dict[str, np.ndarray],
    device: torch.device,
    mask_self_for_singles: bool = False,
) -> dict[str, Any]:
    inp_np = build_causal_inputs(perts, cg_deltas, train_single_deltas, model.n_genes, mask_self_for_singles=mask_self_for_singles)
    inp_t = {k: torch.tensor(v, dtype=torch.float32, device=device) for k, v in inp_np.items()}
    out = model(**inp_t)
    stalks = out["stalks_refined"]
    stalk_energy = (stalks ** 2).sum(dim=-1).mean(dim=-1)
    return {
        "pred_delta_mean": out["pred_delta_mean"].cpu().numpy(),
        "pred_alpha_active": out["pred_alpha_active"].cpu().numpy(),
        "sheaf_energy": out["sheaf_energy"].cpu().numpy(),
        "stalk_energy": stalk_energy.cpu().numpy(),
    }


def evaluate_distributional_axis(
    perts: list[str],
    X_norm: np.ndarray,
    pert_labels: np.ndarray,
    ctrl_sample: np.ndarray,
    true_deltas: dict[str, np.ndarray],
    pred_deltas_full: dict[str, np.ndarray],
    pred_alphas_active: dict[str, np.ndarray] | None,
    active_idx_map: dict[int, int],
    fiber: HermiteQuantileFiber,
    de_k: int = 20,
    bimod_thresh: float = 5.0 / 9.0,
) -> dict[str, Any]:
    """Axis 2 Distributional Audit: 1D Wasserstein/EMD, Variance-Ratio Spearman/MAE, Bimodal Detection F1 & Sarle-b rho."""
    emds = []
    true_vrs, pred_vrs = [], []
    true_bcs, pred_bcs = [], []
    tp = fp = fn = 0
    per_pert_out = {}

    for p in perts:
        p_idx = np.where(pert_labels == p)[0]
        if len(p_idx) < 10:
            continue
        X_p = X_norm[p_idx]
        de_idx = top_de_indices(true_deltas[p], k=de_k)
        pd = pred_deltas_full[p]

        p_emds = []
        p_t_vrs, p_p_vrs = [], []
        p_t_bcs, p_p_bcs = [], []

        for gi in de_idx:
            t_vals = X_p[:, gi]
            c_vals = ctrl_sample[:, gi]
            if pred_alphas_active is not None and int(gi) in active_idx_map:
                loc = active_idx_map[int(gi)]
                alpha_g = torch.tensor(pred_alphas_active[p][loc : loc + 1], dtype=torch.float32)
                pred_samples = fiber.decode_quantiles(alpha_g)[0].numpy()
            else:
                pred_samples = np.maximum(0.0, c_vals + float(pd[gi]))

            emd = float(wasserstein_distance(t_vals, pred_samples))
            p_emds.append(emd)

            cv = float(np.var(c_vals)) + 1e-4
            tvr = float(np.var(t_vals)) / cv
            pvr = float(np.var(pred_samples)) / cv
            p_t_vrs.append(tvr)
            p_p_vrs.append(pvr)

            tbc = sarle_bimodality_coefficient(t_vals) if np.std(t_vals) > 0.25 else 0.0
            pbc = sarle_bimodality_coefficient(pred_samples) if np.std(pred_samples) > 0.25 else 0.0
            p_t_bcs.append(tbc)
            p_p_bcs.append(pbc)

            t_bi = tbc > bimod_thresh
            p_bi = pbc > bimod_thresh
            if t_bi and p_bi:
                tp += 1
            elif (not t_bi) and p_bi:
                fp += 1
            elif t_bi and (not p_bi):
                fn += 1

        emds.append(float(np.mean(p_emds)))
        true_vrs.extend(p_t_vrs)
        pred_vrs.extend(p_p_vrs)
        true_bcs.extend(p_t_bcs)
        pred_bcs.extend(p_p_bcs)
        per_pert_out[p] = {
            "mean_emd": round(float(np.mean(p_emds)), 4),
            "median_true_vr": round(float(np.median(p_t_vrs)), 3),
            "median_pred_vr": round(float(np.median(p_p_vrs)), 3),
            "max_true_bc": round(float(np.max(p_t_bcs)), 3),
            "max_pred_bc": round(float(np.max(p_p_bcs)), 3),
        }

    vr_rho = float(spearmanr(true_vrs, pred_vrs)[0]) if len(true_vrs) > 2 and np.std(pred_vrs) > 1e-9 else 0.0
    vr_mae = float(np.mean(np.abs(np.array(true_vrs) - np.array(pred_vrs)))) if true_vrs else 0.0
    bc_rho = float(spearmanr(true_bcs, pred_bcs)[0]) if len(true_bcs) > 2 and np.std(pred_bcs) > 1e-9 else 0.0
    f1 = (2.0 * tp) / max(2.0 * tp + fp + fn, 1.0)
    return {
        "n": len(emds),
        "mean_emd": round(float(np.mean(emds)), 4) if emds else 0.0,
        "var_ratio_spearman": round(vr_rho, 4) if np.isfinite(vr_rho) else 0.0,
        "var_ratio_mae": round(vr_mae, 4),
        "bimodal_f1": round(float(f1), 4),
        "sarle_b_spearman": round(bc_rho, 4) if np.isfinite(bc_rho) else 0.0,
        "per_pert": per_pert_out,
    }


def main() -> None:
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"=== Directive 0226b: CellGemma x sgc_sheaf on {device} (ZERO LLM re-inference) ===", flush=True)

    # 1) Load cached 0226a A_prior NPZ + full single-cell Norman matrix
    cache = np.load(CACHE_NPZ, allow_pickle=True)
    pert_names = [str(x) for x in cache["pert_names"]]
    pert_splits_arr = [str(x) for x in cache["pert_splits"]]
    gene_names = [str(x) for x in cache["gene_names"]]
    ctrl_expr = cache["ctrl_expr"].astype(np.float32)
    true_deltas_arr = cache["true_deltas"].astype(np.float32)
    cg_deltas_arr = cache["cg_pred_deltas"].astype(np.float32)
    add_deltas_arr = cache["add_pred_deltas"].astype(np.float32)

    splits: dict[str, list[str]] = {}
    for p, sp in zip(pert_names, pert_splits_arr):
        splits.setdefault(sp, []).append(p)
    assert_zero_split_leakage(splits)

    p2i = {p: i for i, p in enumerate(pert_names)}
    true_deltas = {p: true_deltas_arr[p2i[p]] for p in pert_names}
    cg_deltas = {p: cg_deltas_arr[p2i[p]] for p in pert_names}
    add_deltas = {p: add_deltas_arr[p2i[p]] for p in pert_names}

    train_perts = splits["train"]
    eval_splits = ["both_genes_seen", "one_gene_seen", "both_genes_unseen"]
    test_doubles = splits["both_genes_seen"] + splits["one_gene_seen"] + splits["both_genes_unseen"]
    forbidden_test = set(test_doubles) | set(splits.get("unseen_single", []))

    # Load full single-cell matrix aligned to cached gene_names
    adata = ad.read_h5ad(H5AD_PATH)
    ad_g2i = {str(g).upper(): i for i, g in enumerate(adata.var_names)}
    X = adata.X[:, [ad_g2i[g] for g in gene_names]]
    if hasattr(X, "toarray"):
        X = X.toarray()
    X = np.asarray(X, dtype=np.float32)
    row_sums = np.maximum(X.sum(axis=1, keepdims=True), 1.0)
    X_norm = np.log1p(X / row_sums * 1e4).astype(np.float32)
    pert_labels = adata.obs["perturbation"].astype(str).values

    ctrl_idx = np.where(pert_labels == "control")[0]
    rng_ctrl = np.random.default_rng(42)
    ctrl_sub = ctrl_idx if len(ctrl_idx) <= 2000 else rng_ctrl.choice(ctrl_idx, size=2000, replace=False)
    X_ctrl_sub = X_norm[ctrl_sub]
    ctrl_std = X_ctrl_sub.std(axis=0).astype(np.float32)

    # 2) Fit train-only SVD manifold, top-2000 active genes, and 64-module sheaf graph (ZERO test leakage!)
    train_true_mat = np.stack([true_deltas[p] for p in train_perts], axis=0)
    manifold = fit_train_manifold_and_sheaf(
        train_pert_names=train_perts,
        train_true_deltas=train_true_mat,
        ctrl_std=ctrl_std,
        forbidden_test_perts=forbidden_test,
        svd_rank=40,
        n_active_genes=2000,
        n_modules=64,
        knn_k=6,
        seed=42,
    )
    active_idx = manifold.active_gene_idx
    active_idx_map = {int(g): loc for loc, g in enumerate(active_idx)}

    # Encode single-cell Hermite-Gaussian fibers (K=8, M=64) strictly for control + train (and for evaluation)
    fiber = HermiteQuantileFiber(k_modes=8, m_grid=64)
    _, ctrl_alpha_active = fiber.encode_empirical_numpy(X_ctrl_sub[:, active_idx])
    true_alphas_active: dict[str, np.ndarray] = {}
    for p in train_perts:
        p_idx = np.where(pert_labels == p)[0]
        _, al = fiber.encode_empirical_numpy(X_norm[p_idx][:, active_idx])
        true_alphas_active[p] = al

    # 3) Leakage-free comparators (mean_shift, additive, cellgemma, linear_ridge_fusion)
    train_mean_delta = compute_train_mean_shift(true_deltas, train_perts)
    train_single_deltas = {parse_perturbation_genes(p)[0]: true_deltas[p] for p in train_perts if len(parse_perturbation_genes(p)) == 1}
    ms_preds = {p: train_mean_delta for p in pert_names}
    ridge_preds = fit_linear_ridge_fusion(train_perts, pert_names, cg_deltas, true_deltas, train_single_deltas, manifold.svd_basis)

    # 4) Train-only 5-fold CV to pick (weight_decay, lambda_sheaf) without EVER touching held-out test splits!
    t_train0 = time.time()
    rng_cv = np.random.default_rng(42)
    cv_perm = rng_cv.permutation(len(train_perts))
    cv_folds = np.array_split(cv_perm, 5)
    best_hp = (1e-2, 0.03)
    best_cv_score = -1e9
    for wd_c, ls_c in ((5e-3, 0.02), (2e-2, 0.03), (5e-2, 0.05)):
        fold_rs = []
        for f_i in range(5):
            val_idx_f = set(cv_folds[f_i].tolist())
            tr_f = [train_perts[i] for i in range(len(train_perts)) if i not in val_idx_f]
            va_f = [train_perts[i] for i in range(len(train_perts)) if i in val_idx_f]
            tr_s_f = {parse_perturbation_genes(p)[0]: true_deltas[p] for p in tr_f if len(parse_perturbation_genes(p)) == 1}
            mf_m = train_sgc_sheaf(
                manifold, tr_f, cg_deltas, true_deltas, tr_s_f,
                true_alphas_active, ctrl_alpha_active, device=device, seed=0, k0_only=False,
                epochs=120, weight_decay=wd_c, lambda_sheaf=ls_c,
            )
            o_va = predict_sgc_sheaf(mf_m, va_f, cg_deltas, tr_s_f, device=device, mask_self_for_singles=True)
            fold_rs.extend([pearson_delta(o_va["pred_delta_mean"][j], true_deltas[p]) for j, p in enumerate(va_f)])
        sc = float(np.mean(fold_rs))
        if sc > best_cv_score:
            best_cv_score = sc
            best_hp = (wd_c, ls_c)
    best_wd, best_ls = best_hp
    print(f"Train-only 5-fold CV selected weight_decay={best_wd}, lambda_sheaf={best_ls} (CV r={best_cv_score:.4f})", flush=True)

    # Train sgc_k0_only (K=1 ablation) + 3-seed sgc_sheaf (K=8) on RTX 5090
    model_k0 = train_sgc_sheaf(
        manifold, train_perts, cg_deltas, true_deltas, train_single_deltas,
        true_alphas_active, ctrl_alpha_active, device=device, seed=0, k0_only=True,
        weight_decay=best_wd, lambda_sheaf=best_ls,
    )
    out_k0_all = predict_sgc_sheaf(model_k0, pert_names, cg_deltas, train_single_deltas, device=device)
    k0_preds = {p: out_k0_all["pred_delta_mean"][i] for i, p in enumerate(pert_names)}

    sheaf_models = []
    sheaf_seed_preds = []
    sheaf_seed_alphas = []
    sheaf_seed_energies = []
    sheaf_seed_stalks = []
    for sd in (0, 1, 2):
        m = train_sgc_sheaf(
            manifold, train_perts, cg_deltas, true_deltas, train_single_deltas,
            true_alphas_active, ctrl_alpha_active, device=device, seed=sd, k0_only=False,
            weight_decay=best_wd, lambda_sheaf=best_ls,
        )
        o_all = predict_sgc_sheaf(m, pert_names, cg_deltas, train_single_deltas, device=device)
        sheaf_models.append(m)
        sheaf_seed_preds.append({p: o_all["pred_delta_mean"][i] for i, p in enumerate(pert_names)})
        sheaf_seed_alphas.append({p: o_all["pred_alpha_active"][i] for i, p in enumerate(pert_names)})
        sheaf_seed_energies.append(o_all["sheaf_energy"])
        sheaf_seed_stalks.append(o_all["stalk_energy"])
    train_wall_s = round(time.time() - t_train0, 2)
    print(f"Trained sgc_k0_only + 3-seed sgc_sheaf on {device} in {train_wall_s:.2f}s!", flush=True)

    # Seed-averaged sgc_sheaf prediction for gallery/ensemble audit, PLUS exact mean +/- std across the 3 seeds!
    sheaf_mean_preds = {p: np.mean([sp[p] for sp in sheaf_seed_preds], axis=0).astype(np.float32) for p in pert_names}
    sheaf_mean_alphas = {p: np.mean([sa[p] for sa in sheaf_seed_alphas], axis=0).astype(np.float32) for p in pert_names}

    # 5) AXIS 1 — Mean & Non-Additive Epistasis Scoreboard
    # Identify top-15 most non-additive held-out doubles (using full single-gene reference strictly for evaluation metric!)
    all_single_deltas = {parse_perturbation_genes(p)[0]: true_deltas[p] for p in pert_names if len(parse_perturbation_genes(p)) == 1}
    epi_ranked = []
    for p in test_doubles:
        gs = parse_perturbation_genes(p)
        if len(gs) == 2 and gs[0] in all_single_deltas and gs[1] in all_single_deltas:
            add_oracle = all_single_deltas[gs[0]] + all_single_deltas[gs[1]]
            epi_vec = true_deltas[p] - add_oracle
            epi_ranked.append((float(np.linalg.norm(epi_vec)), p, add_oracle, epi_vec))
    epi_ranked.sort(key=lambda x: -x[0])
    top15_epi = epi_ranked[:15]

    def _eval_top15_epistasis(pred_dict: dict[str, np.ndarray]) -> dict[str, float]:
        rs, mses = [], []
        for _, p, add_oracle, true_epi in top15_epi:
            pred_epi = pred_dict[p] - add_oracle
            rs.append(pearson_delta(pred_epi, true_epi))
            mses.append(float(np.mean((pred_epi - true_epi) ** 2)))
        return {"epi_pearson_top15": round(float(np.mean(rs)), 4), "epi_mse_top15": round(float(np.mean(mses)), 6)}

    axis1_rows = []
    for sp in eval_splits:
        perts_sp = splits[sp]
        for mname, pdict in (
            ("mean_shift", ms_preds),
            ("additive", add_preds := add_deltas),
            ("cellgemma", cg_deltas),
            ("linear_ridge_fusion", ridge_preds),
            ("sgc_k0_only", k0_preds),
        ):
            ev = evaluate_prediction_dict(perts_sp, pdict, true_deltas, de_k=20)
            axis1_rows.append({
                "split": sp, "method": mname, "n": ev["n"],
                "pearson_all": ev["pearson_all"], "pearson_all_std": 0.0,
                "pearson_de20": ev["pearson_de20"], "mse_all": ev["mse_all"], "mse_de20": ev["mse_de20"],
                "dir_acc_de20": ev["dir_acc_de20"],
            })
        # 3-seed sgc_sheaf mean +/- std
        seed_evs = [evaluate_prediction_dict(perts_sp, sp_d, true_deltas, de_k=20) for sp_d in sheaf_seed_preds]
        axis1_rows.append({
            "split": sp, "method": "sgc_sheaf", "n": seed_evs[0]["n"],
            "pearson_all": round(float(np.mean([e["pearson_all"] for e in seed_evs])), 4),
            "pearson_all_std": round(float(np.std([e["pearson_all"] for e in seed_evs])), 4),
            "pearson_de20": round(float(np.mean([e["pearson_de20"] for e in seed_evs])), 4),
            "mse_all": round(float(np.mean([e["mse_all"] for e in seed_evs])), 6),
            "mse_de20": round(float(np.mean([e["mse_de20"] for e in seed_evs])), 5),
            "dir_acc_de20": round(float(np.mean([e["dir_acc_de20"] for e in seed_evs])), 4),
        })

    top15_epi_summary = {
        mname: _eval_top15_epistasis(pdict)
        for mname, pdict in (
            ("mean_shift", ms_preds),
            ("additive", add_deltas),
            ("cellgemma", cg_deltas),
            ("linear_ridge_fusion", ridge_preds),
            ("sgc_k0_only", k0_preds),
            ("sgc_sheaf", sheaf_mean_preds),
        )
    }

    # 6) AXIS 2 — Single-Cell Distributional & Bimodal Scoreboard
    axis2_rows = []
    gallery_models: dict[str, Any] = {}
    for sp in eval_splits:
        perts_sp = splits[sp]
        for mname, pdict, adict in (
            ("scalar_cellgemma", cg_deltas, None),
            ("scalar_additive", add_deltas, None),
            ("sgc_k0_only", k0_preds, None),
        ):
            d_ev = evaluate_distributional_axis(perts_sp, X_norm, pert_labels, X_ctrl_sub, true_deltas, pdict, adict, active_idx_map, fiber)
            axis2_rows.append({"split": sp, "method": mname, **{k: v for k, v in d_ev.items() if k != "per_pert"}})
            if sp == "both_genes_seen":
                gallery_models[mname] = d_ev["per_pert"]
        # 3-seed sgc_sheaf (K=8)
        d_seeds = [
            evaluate_distributional_axis(perts_sp, X_norm, pert_labels, X_ctrl_sub, true_deltas, sp_d, sa_d, active_idx_map, fiber)
            for sp_d, sa_d in zip(sheaf_seed_preds, sheaf_seed_alphas)
        ]
        axis2_rows.append({
            "split": sp,
            "method": "sgc_sheaf",
            "n": d_seeds[0]["n"],
            "mean_emd": round(float(np.mean([x["mean_emd"] for x in d_seeds])), 4),
            "mean_emd_std": round(float(np.std([x["mean_emd"] for x in d_seeds])), 4),
            "var_ratio_spearman": round(float(np.mean([x["var_ratio_spearman"] for x in d_seeds])), 4),
            "var_ratio_mae": round(float(np.mean([x["var_ratio_mae"] for x in d_seeds])), 4),
            "bimodal_f1": round(float(np.mean([x["bimodal_f1"] for x in d_seeds])), 4),
            "sarle_b_spearman": round(float(np.mean([x["sarle_b_spearman"] for x in d_seeds])), 4),
        })

    # Concrete numbers on CEBPE_CEBPA (train) & KLF1_CEBPA / CEBPB_CEBPA (held-out!)
    showcase_perts = [p for p in ("CEBPB_CEBPA", "KLF1_CEBPA", "CEBPE_CEBPA", "ZC3HAV1_CEBPA") if p in p2i]
    showcase_audit = {}
    for p in showcase_perts:
        sp_tag = next((k for k, v in splits.items() if p in v), "other")
        s_cg = evaluate_distributional_axis([p], X_norm, pert_labels, X_ctrl_sub, true_deltas, cg_deltas, None, active_idx_map, fiber)["per_pert"].get(p, {})
        s_sh = evaluate_distributional_axis([p], X_norm, pert_labels, X_ctrl_sub, true_deltas, sheaf_mean_preds, sheaf_mean_alphas, active_idx_map, fiber)["per_pert"].get(p, {})
        showcase_audit[p] = {"split": sp_tag, "scalar_cellgemma": s_cg, "sgc_sheaf_k8": s_sh}

    # 7) AXIS 3 — Zero-Label B1 Out-of-Manifold & Coboundary Abstention Audit
    tr_idx = [p2i[p] for p in train_perts]
    te_idx = [p2i[p] for p in test_doubles]
    mean_sheaf_e = np.mean(sheaf_seed_energies, axis=0)
    mean_stalk_e = np.mean(sheaf_seed_stalks, axis=0)

    train_latent = train_true_mat @ manifold.svd_basis
    radar = B1AbstentionRadar(manifold.svd_basis, manifold.train_latent_mean, manifold.train_latent_cov_inv, train_latent)
    radar.fit_calibration(
        train_delta_cg=cg_deltas_arr[tr_idx],
        train_sheaf_energy=mean_sheaf_e[tr_idx],
        train_stalk_energy=mean_stalk_e[tr_idx],
        train_anchor_delta=add_deltas_arr[tr_idx],
    )
    te_defects, te_comps = radar.score(
        delta_cg=cg_deltas_arr[te_idx],
        sheaf_energy=mean_sheaf_e[te_idx],
        stalk_energy=mean_stalk_e[te_idx],
        anchor_delta=add_deltas_arr[te_idx],
    )
    te_cg_pearsons = np.array([pearson_delta(cg_deltas[p], true_deltas[p]) for p in test_doubles], dtype=np.float64)
    b1_audit = evaluate_b1_abstention(test_doubles, te_cg_pearsons, te_defects, NAMED_SILENT_FAILURES, fail_thresh=0.35)

    # 8) Save Artifacts + 3 Publication-Grade Figures
    summary = {
        "directive": "0226b",
        "device": str(device),
        "train_wall_s": train_wall_s,
        "total_wall_s": round(time.time() - t0, 2),
        "axis1_mean_scoreboard": axis1_rows,
        "axis1_top15_epistasis": top15_epi_summary,
        "axis2_distributional_scoreboard": axis2_rows,
        "axis2_bimodal_showcase": showcase_audit,
        "axis3_b1_abstention": b1_audit,
    }
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2), encoding="ascii")
    with (OUT_DIR / "summary.csv").open("w", newline="", encoding="ascii") as f:
        w = csv.DictWriter(f, fieldnames=list(axis1_rows[0].keys()))
        w.writeheader()
        w.writerows(axis1_rows)

    # --- Figure 1: epistasis_and_emd_comparison.png ---
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
    ax = axes[0]
    x = np.arange(len(eval_splits))
    bw = 0.16
    methods_p1 = [("mean_shift", "#888"), ("additive", "#1f77b4"), ("cellgemma", "#d62728"), ("linear_ridge_fusion", "#ff7f0e"), ("sgc_sheaf", "#2ca02c")]
    for j, (m, col) in enumerate(methods_p1):
        vals = [next(r["pearson_all"] for r in axis1_rows if r["split"] == sp and r["method"] == m) for sp in eval_splits]
        ax.bar(x + (j - 2) * bw, vals, width=bw, label=m, color=col, alpha=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(["Both Seen (33)", "One Seen (54)", "Both Unseen (11)"])
    ax.set_ylabel("Mean Pearson Delta (All 17,169 genes)")
    ax.set_title("Axis 1: Mean & Epistasis Generalization")
    ax.set_ylim(0.0, 0.96)
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.25)

    ax = axes[1]
    methods_p2 = [("scalar_cellgemma", "#d62728"), ("scalar_additive", "#1f77b4"), ("sgc_k0_only", "#ff7f0e"), ("sgc_sheaf", "#2ca02c")]
    bw2 = 0.20
    for j, (m, col) in enumerate(methods_p2):
        vals = [next(r["mean_emd"] for r in axis2_rows if r["split"] == sp and r["method"] == m) for sp in eval_splits]
        ax.bar(x + (j - 1.5) * bw2, vals, width=bw2, label=m, color=col, alpha=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(["Both Seen (33)", "One Seen (54)", "Both Unseen (11)"])
    ax.set_ylabel("Mean 1D Wasserstein / EMD (Lower = Better)")
    ax.set_title("Axis 2: Single-Cell Distributional Recovery (K=8 Hermite Sheaf)")
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.25)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "epistasis_and_emd_comparison.png", dpi=150)
    plt.close(fig)

    # --- Figure 2: bimodal_recovery_gallery.png (CEBPE_CEBPA [CLC] & KLF1_CEBPA [GYPA, CLC]) ---
    g2i = {g: i for i, g in enumerate(gene_names)}
    gallery_pairs = [("CEBPE_CEBPA", "CLC"), ("KLF1_CEBPA", "GYPA"), ("KLF1_CEBPA", "CLC"), ("CEBPB_CEBPA", "CLC")]
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.2))
    for ax, (p, gname) in zip(axes.flat, gallery_pairs):
        if p not in p2i or gname not in g2i:
            continue
        gi = g2i[gname]
        p_cells = X_norm[pert_labels == p, gi]
        c_cells = X_ctrl_sub[:, gi]
        sc_cg = np.maximum(0.0, c_cells + float(cg_deltas[p][gi]))
        if gi in active_idx_map:
            al_g = torch.tensor(sheaf_mean_alphas[p][active_idx_map[gi] : active_idx_map[gi] + 1], dtype=torch.float32)
            sh_q = fiber.decode_quantiles(al_g)[0].numpy()
        else:
            sh_q = np.maximum(0.0, c_cells + float(sheaf_mean_preds[p][gi]))
        bins = np.linspace(0.0, max(float(np.percentile(p_cells, 99)), float(np.max(sh_q)), 2.5), 28)
        ax.hist(p_cells, bins=bins, density=True, alpha=0.38, color="#333333", label=f"True cells (b={sarle_bimodality_coefficient(p_cells):.2f})")
        ax.hist(sc_cg, bins=bins, density=True, histtype="step", linewidth=1.8, color="#d62728", linestyle="--", label=f"Scalar CellGemma (EMD={wasserstein_distance(p_cells, sc_cg):.2f})")
        ax.hist(sh_q, bins=bins, density=True, histtype="step", linewidth=2.2, color="#2ca02c", label=f"sgc_sheaf K=8 (EMD={wasserstein_distance(p_cells, sh_q):.2f}, b={sarle_bimodality_coefficient(sh_q):.2f})")
        sp_tag = next((k for k, v in splits.items() if p in v), "")
        ax.set_title(f"{p} [{sp_tag}] — {gname}")
        ax.set_xlabel("log1p expression")
        ax.set_ylabel("Density")
        ax.legend(fontsize=7.5)
        ax.grid(alpha=0.22)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "bimodal_recovery_gallery.png", dpi=150)
    plt.close(fig)

    # --- Figure 3: b1_abstention_curve.png ---
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    ax = axes[0]
    ax.scatter(te_defects, te_cg_pearsons, alpha=0.65, color="#1f77b4", s=38, label="Held-out doubles (n=98)")
    p_te_idx = {p: i for i, p in enumerate(test_doubles)}
    for nm in NAMED_SILENT_FAILURES:
        if nm in p_te_idx:
            i = p_te_idx[nm]
            ax.scatter([te_defects[i]], [te_cg_pearsons[i]], color="#d62728", s=85, marker="X", zorder=5)
            ax.annotate(nm, (te_defects[i], te_cg_pearsons[i]), fontsize=7, xytext=(4, 4), textcoords="offset points")
    ax.axhline(0.35, color="#d62728", linestyle="--", linewidth=1.0, label="Failure thresh (r=0.35)")
    ax.set_xlabel("Zero-Label B1 Defect Score (Spectral D_O + Sheaf + Tension)")
    ax.set_ylabel("Frozen CellGemma Pearson Delta")
    ax.set_title(f"Axis 3: B1 Unsupervised Radar (rho={b1_audit['spearman_rho_vs_neg_pearson']:.3f}, AUROC<0.35={b1_audit['auroc_pearson_lt_035']})")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    ax = axes[1]
    ab_pcts = [r["abstain_pct"] for r in b1_audit["risk_coverage"]]
    means = [r["mean_cg_pearson"] for r in b1_audit["risk_coverage"]]
    ax.plot(ab_pcts, means, marker="o", linewidth=2.2, color="#2ca02c")
    ax.set_xlabel("Abstention Rate (% highest B1 defect dropped)")
    ax.set_ylabel("Retained Mean CellGemma Pearson Delta")
    ax.set_title("B1 Risk-Coverage Curve (98 Held-Out Doubles)")
    ax.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "b1_abstention_curve.png", dpi=150)
    plt.close(fig)

    print("=== DONE 0226b SUMMARY ===", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
