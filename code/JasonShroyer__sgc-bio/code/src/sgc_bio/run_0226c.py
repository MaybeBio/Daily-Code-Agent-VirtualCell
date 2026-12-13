"""Directive 0226c: Close both_unseen / B1 Apathy Seams + 5-Seed Closed-Loop Active CEGIS Virtual Lab.

ZERO LLM re-inference (reuses cached results/0226a_norman_baseline/cellgemma_aprior_cache.npz + Norman h5ad).
Saves under results/0226c_active_cegis/:
  - summary.json
  - summary.csv
  - v2_seam_audit.png
  - b1_twosided_curve.png
  - active_cegis_learning_curves.png
"""

from __future__ import annotations

import csv
import json
import time
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import torch
import torch.nn.functional as F
from scipy.stats import spearmanr, ttest_rel, wasserstein_distance, wilcoxon

from sgc_bio.active_cegis import compute_aulc, screens_to_threshold, select_next_batch
from sgc_bio.b1_radar import B1AbstentionRadar, evaluate_b1_abstention
from sgc_bio.eval_harness import (
    assert_zero_split_leakage,
    evaluate_prediction_dict,
    parse_perturbation_genes,
    pearson_delta,
    top_de_indices,
)
from sgc_bio.paths import repo_root
from sgc_bio.run_0226b import build_causal_inputs, predict_sgc_sheaf
from sgc_bio.sgc_sheaf import (
    CellGemmaSGCModel,
    HermiteQuantileFiber,
    fit_train_manifold_and_sheaf,
)
from sgc_bio.truth_proxy import sarle_bimodality_coefficient

ROOT = repo_root()
CACHE_NPZ = ROOT / "results/0226a_norman_baseline/cellgemma_aprior_cache.npz"
PREV_B_JSON = ROOT / "results/0226b_sgc_sheaf/summary.json"
H5AD_PATH = ROOT / "data/NormanWeissman2019_filtered.h5ad"
OUT_DIR = ROOT / "results/0226c_active_cegis"
OUT_DIR.mkdir(parents=True, exist_ok=True)
NAMED_SILENT_FAILURES = ["BCL2L11_BAK1", "TGFBR2_ETS2", "MAP2K3_MAP2K6", "MAP2K3_ELMSAN1", "MAP2K6_SPI1"]


def train_sheaf_v2(
    manifold,
    train_perts: list[str],
    cg_deltas: dict[str, np.ndarray],
    true_deltas: dict[str, np.ndarray],
    train_single_deltas: dict[str, np.ndarray],
    true_alphas_active: dict[str, np.ndarray],
    ctrl_alpha_active: np.ndarray,
    device: torch.device,
    seed: int = 0,
    epochs: int = 200,
    lr: float = 3e-3,
    weight_decay: float = 2e-2,
    lambda_sheaf: float = 0.03,
    lambda_w2: float = 1.5,
    ortho_gamma: float = 0.0,
    ortho_tau: float = 0.05,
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
        k0_only=False,
        ortho_gamma=ortho_gamma,
        ortho_tau=ortho_tau,
    ).to(device)

    inp_np = build_causal_inputs(train_perts, cg_deltas, train_single_deltas, manifold.svd_basis.shape[0], mask_self_for_singles=True)
    inp_t = {k: torch.tensor(v, dtype=torch.float32, device=device) for k, v in inp_np.items()}
    y_mean = torch.tensor(np.stack([true_deltas[p] for p in train_perts], axis=0), dtype=torch.float32, device=device)
    y_alpha = torch.tensor(np.stack([true_alphas_active[p] for p in train_perts], axis=0), dtype=torch.float32, device=device)

    act_idx = manifold.active_gene_idx
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    is_dbl_mask = inp_t["is_double"][:, 0] > 0.5
    rng = np.random.default_rng(seed + 100)

    model.train()
    for _ in range(epochs):
        opt.zero_grad()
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
        loss_mean_all = F.mse_loss(out["pred_delta_mean"], y_mean)
        loss_mean_act = F.mse_loss(out["pred_delta_mean"][:, act_idx], y_mean[:, act_idx])
        loss_w2_higher = F.mse_loss(out["pred_alpha_active"][:, :, 1:], y_alpha[:, :, 1:])
        loss_sheaf = out["sheaf_energy"].mean()
        loss = 10.0 * loss_mean_all + 2.0 * loss_mean_act + lambda_w2 * loss_w2_higher + lambda_sheaf * loss_sheaf
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        opt.step()
        sched.step()

    model.eval()
    return model


def fast_dist_eval(
    perts: list[str],
    per_pert_de20_idx: dict[str, np.ndarray],
    per_pert_de20_cells: dict[str, np.ndarray],
    X_ctrl_sub: np.ndarray,
    pred_deltas: dict[str, np.ndarray],
    pred_alphas_active: dict[str, np.ndarray],
    active_idx_map: dict[int, int],
    fiber: HermiteQuantileFiber,
    bimod_thresh: float = 5.0 / 9.0,
) -> dict[str, float]:
    """Ultra-fast distributional evaluation using pre-sliced per-perturbation DE20 single-cell matrices."""
    emds = []
    t_vrs, p_vrs = [], []
    t_bcs, p_bcs = [], []
    tp = fp = fn = 0

    for p in perts:
        de_idx = per_pert_de20_idx[p]
        X_p_de = per_pert_de20_cells[p]  # (n_cells, 20)
        pd = pred_deltas[p]
        pa = pred_alphas_active[p]
        p_emds = []
        for k, gi in enumerate(de_idx):
            t_vals = X_p_de[:, k]
            c_vals = X_ctrl_sub[:, gi]
            if int(gi) in active_idx_map:
                loc = active_idx_map[int(gi)]
                alpha_g = torch.tensor(pa[loc : loc + 1], dtype=torch.float32)
                pred_s = fiber.decode_quantiles(alpha_g)[0].numpy()
            else:
                pred_s = np.maximum(0.0, c_vals + float(pd[gi]))
            p_emds.append(float(wasserstein_distance(t_vals, pred_s)))
            cv = float(np.var(c_vals)) + 1e-4
            t_vrs.append(float(np.var(t_vals)) / cv)
            p_vrs.append(float(np.var(pred_s)) / cv)
            tbc = sarle_bimodality_coefficient(t_vals) if np.std(t_vals) > 0.25 else 0.0
            pbc = sarle_bimodality_coefficient(pred_s) if np.std(pred_s) > 0.25 else 0.0
            t_bcs.append(tbc)
            p_bcs.append(pbc)
            tb, pb = tbc > bimod_thresh, pbc > bimod_thresh
            if tb and pb:
                tp += 1
            elif (not tb) and pb:
                fp += 1
            elif tb and (not pb):
                fn += 1
        emds.append(float(np.mean(p_emds)))

    vr_rho = float(spearmanr(t_vrs, p_vrs)[0]) if len(t_vrs) > 2 and np.std(p_vrs) > 1e-9 else 0.0
    bc_rho = float(spearmanr(t_bcs, p_bcs)[0]) if len(t_bcs) > 2 and np.std(p_bcs) > 1e-9 else 0.0
    f1 = (2.0 * tp) / max(2.0 * tp + fp + fn, 1.0)
    return {
        "mean_emd": round(float(np.mean(emds)), 4),
        "var_ratio_spearman": round(vr_rho, 4) if np.isfinite(vr_rho) else 0.0,
        "bimodal_f1": round(float(f1), 4),
        "sarle_b_spearman": round(bc_rho, 4) if np.isfinite(bc_rho) else 0.0,
    }


def main() -> None:
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"=== Directive 0226c: Seam Closure + 5-Seed Active CEGIS Virtual Lab ({device}) ===", flush=True)

    # Load cached 0226a A_prior + Norman single-cell data
    cache = np.load(CACHE_NPZ, allow_pickle=True)
    prev_b = json.loads(PREV_B_JSON.read_text(encoding="ascii"))
    pert_names = [str(x) for x in cache["pert_names"]]
    pert_splits_arr = [str(x) for x in cache["pert_splits"]]
    gene_names = [str(x) for x in cache["gene_names"]]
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
    X_ctrl_sub = X_norm[np.random.default_rng(42).choice(ctrl_idx, size=min(2000, len(ctrl_idx)), replace=False)]
    ctrl_std = X_ctrl_sub.std(axis=0).astype(np.float32)

    # Pre-slice DE20 cell matrices & per-pert cell indices ONCE (huge speedup for 5-seed Active CEGIS!)
    per_pert_cell_idx = {p: np.where(pert_labels == p)[0] for p in pert_names}
    per_pert_de20_idx = {p: top_de_indices(true_deltas[p], k=20) for p in pert_names}
    per_pert_de20_cells = {p: X_norm[per_pert_cell_idx[p]][:, per_pert_de20_idx[p]] for p in pert_names}

    # =========================================================================
    # STEP 1: CLOSE BOTH 0226b SEAMS (STRICT TRAIN-ONLY CV — ZERO TEST LEAKAGE)
    # =========================================================================
    print("\n--- STEP 1: Closing both_unseen orthogonal pass-through & two-sided B1 apathy seams ---", flush=True)
    train_perts = splits["train"]
    eval_splits = ["both_genes_seen", "one_gene_seen", "both_genes_unseen"]
    test_doubles = splits["both_genes_seen"] + splits["one_gene_seen"] + splits["both_genes_unseen"]
    forbidden_test = set(test_doubles) | set(splits.get("unseen_single", []))

    train_true_mat = np.stack([true_deltas[p] for p in train_perts], axis=0)
    manifold = fit_train_manifold_and_sheaf(
        train_perts, train_true_mat, ctrl_std, forbidden_test_perts=forbidden_test,
        svd_rank=40, n_active_genes=2000, n_modules=64, knn_k=6, seed=42,
    )
    act_idx = manifold.active_gene_idx
    act_map = {int(g): loc for loc, g in enumerate(act_idx)}

    fiber = HermiteQuantileFiber(k_modes=8, m_grid=64)
    _, ctrl_alpha_act = fiber.encode_empirical_numpy(X_ctrl_sub[:, act_idx])
    true_alphas_act = {p: fiber.encode_empirical_numpy(X_norm[per_pert_cell_idx[p]][:, act_idx])[1] for p in train_perts}
    train_single_deltas = {parse_perturbation_genes(p)[0]: true_deltas[p] for p in train_perts if len(parse_perturbation_genes(p)) == 1}

    # Train-only 5-fold CV for (ortho_gamma, ortho_tau) using FOLD-SPECIFIC U_r_f (strictly on tr_f ONLY!)
    # so held-out fold genes genuinely lie outside U_r_f just like both_unseen!
    cv_folds = np.array_split(np.random.default_rng(42).permutation(len(train_perts)), 5)
    cv_base_preds, cv_cg_orth, cv_true_list, cv_val_perts = [], [], [], []
    for fi in range(5):
        vset = set(cv_folds[fi].tolist())
        tr_f = [train_perts[i] for i in range(len(train_perts)) if i not in vset]
        va_f = [train_perts[i] for i in range(len(train_perts)) if i in vset]
        tr_s_f = {parse_perturbation_genes(p)[0]: true_deltas[p] for p in tr_f if len(parse_perturbation_genes(p)) == 1}
        tr_mat_f = np.stack([true_deltas[p] for p in tr_f], axis=0)
        man_f = fit_train_manifold_and_sheaf(
            tr_f, tr_mat_f, ctrl_std, forbidden_test_perts=forbidden_test | set(va_f),
            svd_rank=40, n_active_genes=2000, n_modules=64, knn_k=6, seed=42,
        )
        act_f = man_f.active_gene_idx
        ctrl_a_f = fiber.encode_empirical_numpy(X_ctrl_sub[:, act_f])[1]
        tr_a_f = {p: fiber.encode_empirical_numpy(X_norm[per_pert_cell_idx[p]][:, act_f])[1] for p in tr_f}
        mf = train_sheaf_v2(
            man_f, tr_f, cg_deltas, true_deltas, tr_s_f, tr_a_f, ctrl_a_f,
            device=device, seed=0, epochs=130, ortho_gamma=0.0,
        )
        o_va = predict_sgc_sheaf(mf, va_f, cg_deltas, {}, device=device, mask_self_for_singles=True)
        U_f = man_f.svd_basis
        for j, p in enumerate(va_f):
            dcg = cg_deltas[p]
            orth = dcg - (dcg @ U_f) @ U_f.T
            cv_base_preds.append(o_va["pred_delta_mean"][j])
            cv_cg_orth.append(orth)
            cv_true_list.append(true_deltas[p])
            cv_val_perts.append(p)

    best_og, best_ot, best_cv_obj = 0.0, 0.15, -1e9
    for og in (0.0, 0.3, 0.5, 0.75, 1.0):
        for ot in (0.05, 0.10, 0.18, 0.30):
            rs_all, rs_de, mses_de = [], [], []
            for base_p, orth_p, td_p, p in zip(cv_base_preds, cv_cg_orth, cv_true_list, cv_val_perts):
                soft_o = np.sign(orth_p) * np.maximum(np.abs(orth_p) - ot, 0.0)
                pred_p = base_p + og * soft_o
                de_i = per_pert_de20_idx[p]
                rs_all.append(pearson_delta(pred_p, td_p))
                rs_de.append(pearson_delta(pred_p[de_i], td_p[de_i]))
                mses_de.append(float(np.mean((pred_p[de_i] - td_p[de_i]) ** 2)))
            obj = float(np.mean(rs_all)) + 1.2 * float(np.mean(rs_de)) - 1.5 * float(np.mean(mses_de))
            if obj > best_cv_obj:
                best_cv_obj = obj
                best_og, best_ot = og, ot
    print(f"Train-only fold-SVD 5-fold CV selected ortho_gamma={best_og}, ortho_tau={best_ot} (CV obj={best_cv_obj:.4f})", flush=True)

    # Train 3-seed sgc_sheaf v2 with CV-selected (best_og, best_ot)
    t_s1 = time.time()
    v2_seed_preds, v2_seed_alphas, v2_seed_e, v2_seed_st = [], [], [], []
    for sd in (0, 1, 2):
        m = train_sheaf_v2(
            manifold, train_perts, cg_deltas, true_deltas, train_single_deltas,
            true_alphas_act, ctrl_alpha_act, device=device, seed=sd, epochs=220,
            ortho_gamma=best_og, ortho_tau=best_ot,
        )
        o_all = predict_sgc_sheaf(m, pert_names, cg_deltas, train_single_deltas, device=device)
        v2_seed_preds.append({p: o_all["pred_delta_mean"][i] for i, p in enumerate(pert_names)})
        v2_seed_alphas.append({p: o_all["pred_alpha_active"][i] for i, p in enumerate(pert_names)})
        v2_seed_e.append(o_all["sheaf_energy"])
        v2_seed_st.append(o_all["stalk_energy"])
    step1_train_s = round(time.time() - t_s1, 2)

    seam_audit = {}
    for sp in eval_splits:
        perts_sp = splits[sp]
        evs = [evaluate_prediction_dict(perts_sp, sp_d, true_deltas, de_k=20) for sp_d in v2_seed_preds]
        devs = [fast_dist_eval(perts_sp, per_pert_de20_idx, per_pert_de20_cells, X_ctrl_sub, sp_d, sa_d, act_map, fiber) for sp_d, sa_d in zip(v2_seed_preds, v2_seed_alphas)]
        prev_a1 = next(r for r in prev_b["axis1_mean_scoreboard"] if r["split"] == sp and r["method"] == "sgc_sheaf")
        prev_a2 = next(r for r in prev_b["axis2_distributional_scoreboard"] if r["split"] == sp and r["method"] == "sgc_sheaf")
        seam_audit[sp] = {
            "before_0226b": {
                "pearson_all": prev_a1["pearson_all"],
                "pearson_de20": prev_a1["pearson_de20"],
                "mse_de20": prev_a1["mse_de20"],
                "mean_emd": prev_a2["mean_emd"],
                "var_ratio_spearman": prev_a2["var_ratio_spearman"],
            },
            "after_0226c_v2": {
                "pearson_all": round(float(np.mean([e["pearson_all"] for e in evs])), 4),
                "pearson_all_std": round(float(np.std([e["pearson_all"] for e in evs])), 4),
                "pearson_de20": round(float(np.mean([e["pearson_de20"] for e in evs])), 4),
                "mse_de20": round(float(np.mean([e["mse_de20"] for e in evs])), 5),
                "mean_emd": round(float(np.mean([d["mean_emd"] for d in devs])), 4),
                "mean_emd_std": round(float(np.std([d["mean_emd"] for d in devs])), 4),
                "var_ratio_spearman": round(float(np.mean([d["var_ratio_spearman"] for d in devs])), 4),
                "bimodal_f1": round(float(np.mean([d["bimodal_f1"] for d in devs])), 4),
            },
        }
    print("SEAM_AUDIT:", json.dumps(seam_audit, indent=1), flush=True)

    # Two-Sided B1 Radar Audit (train-only CV calibration of apathy_weight on train CellGemma residuals!)
    tr_idx = [p2i[p] for p in train_perts]
    te_idx = [p2i[p] for p in test_doubles]
    mean_e = np.mean(v2_seed_e, axis=0)
    mean_st = np.mean(v2_seed_st, axis=0)
    train_latent = train_true_mat @ manifold.svd_basis
    tr_cg_pearsons = np.array([pearson_delta(cg_deltas[p], true_deltas[p]) for p in train_perts], dtype=np.float64)

    best_aw, best_tr_rho = 1.0, -1e9
    for aw in (0.5, 0.8, 1.0, 1.25, 1.5):
        r_tmp = B1AbstentionRadar(manifold.svd_basis, manifold.train_latent_mean, manifold.train_latent_cov_inv, train_latent, apathy_weight=aw)
        r_tmp.fit_calibration(cg_deltas_arr[tr_idx], mean_e[tr_idx], mean_st[tr_idx], train_anchor_delta=add_deltas_arr[tr_idx])
        s_tr, _ = r_tmp.score(cg_deltas_arr[tr_idx], mean_e[tr_idx], mean_st[tr_idx], anchor_delta=add_deltas_arr[tr_idx])
        rho_tr = float(spearmanr(s_tr, -tr_cg_pearsons)[0])
        if np.isfinite(rho_tr) and rho_tr > best_tr_rho:
            best_tr_rho = rho_tr
            best_aw = aw

    radar_v2 = B1AbstentionRadar(manifold.svd_basis, manifold.train_latent_mean, manifold.train_latent_cov_inv, train_latent, apathy_weight=best_aw)
    radar_v2.fit_calibration(cg_deltas_arr[tr_idx], mean_e[tr_idx], mean_st[tr_idx], train_anchor_delta=add_deltas_arr[tr_idx])
    te_defects_v2, te_comps_v2 = radar_v2.score(cg_deltas_arr[te_idx], mean_e[te_idx], mean_st[te_idx], anchor_delta=add_deltas_arr[te_idx])
    te_cg_pearsons = np.array([pearson_delta(cg_deltas[p], true_deltas[p]) for p in test_doubles], dtype=np.float64)
    b1_v2_audit = evaluate_b1_abstention(test_doubles, te_cg_pearsons, te_defects_v2, NAMED_SILENT_FAILURES, fail_thresh=0.35)
    b1_v2_audit["train_selected_apathy_weight"] = best_aw
    print("TWO_SIDED_B1_AUDIT:", json.dumps(b1_v2_audit, indent=1), flush=True)

    # =========================================================================
    # STEP 2: 5-SEED CLOSED-LOOP ACTIVE CEGIS VIRTUAL LAB (131 NORMAN DOUBLES)
    # =========================================================================
    print("\n--- STEP 2: 5-Seed Closed-Loop Active CEGIS Virtual Lab (10 -> 60 doubles, 4 policies) ---", flush=True)
    t_al0 = time.time()
    all_singles = sorted([p for p in pert_names if len(parse_perturbation_genes(p)) == 1])
    all_single_deltas = {parse_perturbation_genes(p)[0]: true_deltas[p] for p in all_singles}
    all_doubles = sorted([p for p in pert_names if len(parse_perturbation_genes(p)) == 2 and all(g in all_single_deltas for g in parse_perturbation_genes(p))])
    print(f"Active Lab Universe: {len(all_singles)} observed singles, {len(all_doubles)} doubles (30 held-out test, 10 seed, {len(all_doubles)-40} unlabeled wet-lab pool)", flush=True)

    # Precompute oracle epistasis L2 & bimodality flag strictly for stratified held-out benchmark creation (NEVER used for acquisition!)
    epi_norms = {}
    epi_oracles = {}
    for p in all_doubles:
        g1, g2 = parse_perturbation_genes(p)
        add_o = all_single_deltas[g1] + all_single_deltas[g2]
        epi_v = true_deltas[p] - add_o
        epi_oracles[p] = (add_o, epi_v)
        epi_norms[p] = float(np.linalg.norm(epi_v))

    # Stratify doubles into 3 epistasis tertiles so every seed's 30-double test benchmark spans strong epistasis & bimodal splits
    sorted_by_epi = sorted(all_doubles, key=lambda p: epi_norms[p])
    tertiles = np.array_split(sorted_by_epi, 3)

    policies = ["random", "cellgemma_magnitude", "additive_disagreement", "sgc_active_cegis"]
    rounds_n = [10 + 5 * r for r in range(11)]  # [10, 15, 20, ..., 60]
    seeds = [0, 1, 2, 3, 4]
    raw_curves: dict[str, dict[int, list[dict[str, float]]]] = {pol: {sd: [] for sd in seeds} for pol in policies}

    # Precompute full-gene alphas on a fixed reference active set? NO — fit manifold strictly on acquired set per round (zero leakage!),
    # and cache single-cell quantiles for all genes in a fast float32 array? Wait: encoding 170 perts x 2000 active genes takes 0.4s per fit,
    # OR precompute per-pert (236, G, 8) Hermite coefficients ONCE on GPU/CPU in 3 seconds so EVERY round slices [:, active_idx, :] in 0.001s!
    t_enc = time.time()
    u_np = fiber.u_grid.cpu().numpy()
    B_np = fiber.basis.cpu().numpy()  # (64, 8)
    M_f = float(fiber.m_grid)
    all_alphas_full: dict[str, np.ndarray] = {}
    ctrl_alpha_full = (np.quantile(X_ctrl_sub, u_np, axis=0, method="linear").T @ B_np / M_f).astype(np.float32)
    for p in pert_names:
        Xp = X_norm[per_pert_cell_idx[p]]
        Qp = np.quantile(Xp, u_np, axis=0, method="linear").T.astype(np.float32)
        all_alphas_full[p] = (Qp @ B_np / M_f).astype(np.float32)
    print(f"Pre-encoded exact K=8 Hermite fibers for all 236 perts in {time.time()-t_enc:.1f}s!", flush=True)

    for sd in seeds:
        rng_sp = np.random.default_rng(1000 + sd)
        test_30: list[str] = []
        rem_pool: list[str] = []
        for tert in tertiles:
            t_list = list(tert)
            rng_sp.shuffle(t_list)
            test_30.extend(t_list[:10])
            rem_pool.extend(t_list[10:])
        test_30 = sorted(test_30)
        rng_sp.shuffle(rem_pool)
        seed_10 = sorted(rem_pool[:10])
        init_pool = sorted(rem_pool[10:])

        # Top-15 most non-additive doubles inside this seed's untouched 30-double benchmark
        top15_test = sorted(test_30, key=lambda p: -epi_norms[p])[:15]

        for pol in policies:
            acquired = list(seed_10)
            pool = list(init_pool)
            rng_pol = np.random.default_rng(5000 + sd * 17)

            for r_idx in range(11):
                cur_train = all_singles + acquired
                cur_true_mat = np.stack([true_deltas[p] for p in cur_train], axis=0)
                cur_man = fit_train_manifold_and_sheaf(
                    cur_train, cur_true_mat, ctrl_std,
                    forbidden_test_perts=set(test_30) | set(pool),
                    svd_rank=40, n_active_genes=2000, n_modules=64, knn_k=6, seed=42,
                )
                c_act = cur_man.active_gene_idx
                c_act_map = {int(g): loc for loc, g in enumerate(c_act)}
                c_ctrl_a = ctrl_alpha_full[c_act]
                c_tr_a = {p: all_alphas_full[p][c_act] for p in cur_train}

                # Fit evaluation sgc_sheaf cleanly on cur_train (identical architecture across all 4 policies!)
                m_eval = train_sheaf_v2(
                    cur_man, cur_train, cg_deltas, true_deltas, all_single_deltas,
                    c_tr_a, c_ctrl_a, device=device, seed=sd, epochs=150,
                    ortho_gamma=best_og, ortho_tau=best_ot,
                )
                o_te = predict_sgc_sheaf(m_eval, test_30, cg_deltas, all_single_deltas, device=device)
                te_pdict = {p: o_te["pred_delta_mean"][i] for i, p in enumerate(test_30)}
                te_adict = {p: o_te["pred_alpha_active"][i] for i, p in enumerate(test_30)}

                # Evaluate strictly on untouched 30-double test set
                all17k_r = float(np.mean([pearson_delta(te_pdict[p], true_deltas[p]) for p in test_30]))
                epi15_r = float(np.mean([pearson_delta(te_pdict[p] - epi_oracles[p][0], epi_oracles[p][1]) for p in top15_test]))
                d_m = fast_dist_eval(test_30, per_pert_de20_idx, per_pert_de20_cells, X_ctrl_sub, te_pdict, te_adict, c_act_map, fiber)

                raw_curves[pol][sd].append({
                    "round": r_idx,
                    "n_doubles": len(acquired),
                    "epi15_r": round(epi15_r, 4),
                    "pearson_all": round(all17k_r, 4),
                    "mean_emd": d_m["mean_emd"],
                    "var_ratio_spearman": d_m["var_ratio_spearman"],
                })

                if r_idx == 10 or not pool:
                    break

                # Select next batch of 5 strictly WITHOUT touching pool/test labels!
                ens_outs = None
                cur_radar = None
                if pol == "sgc_active_cegis":
                    # 3-member bootstrap/seed ensemble on cur_train ONLY
                    ens_models = [m_eval]
                    for esd in (sd + 31, sd + 67):
                        ens_models.append(
                            train_sheaf_v2(
                                cur_man, cur_train, cg_deltas, true_deltas, all_single_deltas,
                                c_tr_a, c_ctrl_a, device=device, seed=esd, epochs=110,
                                ortho_gamma=best_og, ortho_tau=best_ot,
                            )
                        )
                    ens_outs = [predict_sgc_sheaf(em, pool, cg_deltas, all_single_deltas, device=device) for em in ens_models]
                    o_tr = predict_sgc_sheaf(m_eval, cur_train, cg_deltas, all_single_deltas, device=device)
                    tr_cg = np.stack([cg_deltas[p] for p in cur_train], axis=0)
                    tr_add = np.stack([sum((all_single_deltas[g] for g in parse_perturbation_genes(p) if g in all_single_deltas), np.zeros_like(cg_deltas[p])) for p in cur_train], axis=0)
                    cur_radar = B1AbstentionRadar(cur_man.svd_basis, cur_man.train_latent_mean, cur_man.train_latent_cov_inv, cur_true_mat @ cur_man.svd_basis, apathy_weight=best_aw)
                    cur_radar.fit_calibration(tr_cg, o_tr["sheaf_energy"], o_tr["stalk_energy"], train_anchor_delta=tr_add)

                chosen = select_next_batch(
                    policy=pol,
                    pool_perts=pool,
                    cg_deltas=cg_deltas,
                    obs_single_deltas=all_single_deltas,
                    batch_size=5,
                    rng=rng_pol,
                    sgc_ensemble_outputs=ens_outs,
                    manifold=cur_man,
                    b1_radar=cur_radar,
                )
                assert len(chosen) == len(set(chosen)) and all(p in pool for p in chosen)
                acquired.extend(chosen)
                chosen_set = set(chosen)
                pool = [p for p in pool if p not in chosen_set]

        print(f"  Completed Active CEGIS seed {sd}/4 (elapsed={time.time()-t_al0:.1f}s)", flush=True)

    al_wall_s = round(time.time() - t_al0, 2)

    # Aggregate 5-seed learning curves, AULC, Screen-Savings Ratio, & paired t-test / Wilcoxon p-values!
    milestone_ns = [10, 25, 40, 60]
    al_summary: dict[str, Any] = {"policies": {}, "paired_tests_vs_sgc": {}, "screen_savings": {}}

    # Compute per-seed AULCs and reference 90% improvement targets (relative to mean full-budget 60-double performance across policies)
    aulc_by_pol: dict[str, dict[str, list[float]]] = {p: {"epi15_r": [], "mean_emd": [], "var_ratio_spearman": [], "pearson_all": []} for p in policies}
    for pol in policies:
        for sd in seeds:
            cs = raw_curves[pol][sd]
            for metric in ("epi15_r", "mean_emd", "var_ratio_spearman", "pearson_all"):
                aulc_by_pol[pol][metric].append(compute_aulc(rounds_n, [c[metric] for c in cs]))

        milestones_out = {}
        for m_n in milestone_ns:
            r_i = rounds_n.index(m_n)
            milestones_out[str(m_n)] = {
                metric: {
                    "mean": round(float(np.mean([raw_curves[pol][sd][r_i][metric] for sd in seeds])), 4),
                    "std": round(float(np.std([raw_curves[pol][sd][r_i][metric] for sd in seeds])), 4),
                }
                for metric in ("epi15_r", "pearson_all", "mean_emd", "var_ratio_spearman")
            }

        al_summary["policies"][pol] = {
            "milestones": milestones_out,
            "aulc": {
                metric: {
                    "mean": round(float(np.mean(aulc_by_pol[pol][metric])), 4),
                    "std": round(float(np.std(aulc_by_pol[pol][metric])), 4),
                }
                for metric in ("epi15_r", "pearson_all", "mean_emd", "var_ratio_spearman")
            },
            "curve_mean": [
                {
                    "n_doubles": rounds_n[ri],
                    "epi15_r": round(float(np.mean([raw_curves[pol][sd][ri]["epi15_r"] for sd in seeds])), 4),
                    "epi15_r_std": round(float(np.std([raw_curves[pol][sd][ri]["epi15_r"] for sd in seeds])), 4),
                    "mean_emd": round(float(np.mean([raw_curves[pol][sd][ri]["mean_emd"] for sd in seeds])), 4),
                    "mean_emd_std": round(float(np.std([raw_curves[pol][sd][ri]["mean_emd"] for sd in seeds])), 4),
                    "var_ratio_spearman": round(float(np.mean([raw_curves[pol][sd][ri]["var_ratio_spearman"] for sd in seeds])), 4),
                    "pearson_all": round(float(np.mean([raw_curves[pol][sd][ri]["pearson_all"] for sd in seeds])), 4),
                }
                for ri in range(len(rounds_n))
            ],
        }

    # Screen-savings ratio: screens required to hit 90% of random-60 improvement (or best-60 improvement)
    for metric, higher in (("epi15_r", True), ("mean_emd", False)):
        s_to_90: dict[str, list[float]] = {pol: [] for pol in policies}
        for sd in seeds:
            y0 = raw_curves["random"][sd][0][metric]
            # Target = 90% of improvement achieved by random at n=60 (or max across policies at n=60 if random didn't move)
            y60_ref = raw_curves["random"][sd][-1][metric]
            if (higher and y60_ref <= y0 + 1e-4) or ((not higher) and y60_ref >= y0 - 1e-4):
                y60_ref = max(raw_curves[p][sd][-1][metric] for p in policies) if higher else min(raw_curves[p][sd][-1][metric] for p in policies)
            target = y0 + 0.90 * (y60_ref - y0)
            for pol in policies:
                ys = [c[metric] for c in raw_curves[pol][sd]]
                s_to_90[pol].append(screens_to_threshold(rounds_n, ys, target, higher_is_better=higher))
        sgc_s = float(np.mean(s_to_90["sgc_active_cegis"]))
        al_summary["screen_savings"][metric] = {
            "mean_screens_to_90pct": {pol: round(float(np.mean(s_to_90[pol])), 2) for pol in policies},
            "savings_ratio_vs_random": round(float(np.mean(s_to_90["random"])) / max(sgc_s, 1e-6), 3),
            "savings_ratio_vs_cellgemma_mag": round(float(np.mean(s_to_90["cellgemma_magnitude"])) / max(sgc_s, 1e-6), 3),
        }

    # Paired t-test & Wilcoxon p-values on 5-seed AULCs (sgc_active_cegis vs each comparator)
    for comp in ("random", "cellgemma_magnitude", "additive_disagreement"):
        al_summary["paired_tests_vs_sgc"][comp] = {}
        for metric, higher in (("epi15_r", True), ("mean_emd", False), ("var_ratio_spearman", True)):
            a = np.array(aulc_by_pol["sgc_active_cegis"][metric])
            b = np.array(aulc_by_pol[comp][metric])
            diff = (a - b) if higher else (b - a)  # positive = sgc_active_cegis better!
            t_stat, p_t = ttest_rel(a, b)
            try:
                _, p_w = wilcoxon(a, b)
            except Exception:
                p_w = 1.0
            al_summary["paired_tests_vs_sgc"][comp][metric] = {
                "mean_gain_sgc": round(float(np.mean(diff)), 4),
                "paired_t_pval": round(float(p_t), 5) if np.isfinite(p_t) else 1.0,
                "wilcoxon_pval": round(float(p_w), 5) if np.isfinite(p_w) else 1.0,
            }

    # =========================================================================
    # STEP 4: SAVE ARTIFACTS & 3 PUBLICATION-GRADE FIGURES
    # =========================================================================
    summary = {
        "directive": "0226c",
        "device": str(device),
        "step1_train_wall_s": step1_train_s,
        "step2_active_cegis_wall_s": al_wall_s,
        "total_wall_s": round(time.time() - t0, 2),
        "cv_ortho_passthrough": {"ortho_gamma": best_og, "ortho_tau": best_ot, "cv_obj": round(best_cv_obj, 4)},
        "seam_fix_audit": seam_audit,
        "twosided_b1_audit": b1_v2_audit,
        "active_cegis_virtual_lab": al_summary,
    }
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2), encoding="ascii")

    csv_rows = []
    for pol in policies:
        for pt in al_summary["policies"][pol]["curve_mean"]:
            csv_rows.append({"policy": pol, **pt})
    with (OUT_DIR / "summary.csv").open("w", newline="", encoding="ascii") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Figure 1: v2_seam_audit.png
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.5))
    x = np.arange(3)
    bw = 0.28
    for ax, metric, title in (
        (axes[0], "pearson_all", "All-17k Pearson Delta"),
        (axes[1], "pearson_de20", "Top-20 DE Pearson Delta"),
        (axes[2], "mean_emd", "Single-Cell 1D EMD (Lower = Better)"),
    ):
        b_vals = [seam_audit[sp]["before_0226b"][metric] for sp in eval_splits]
        a_vals = [seam_audit[sp]["after_0226c_v2"][metric] for sp in eval_splits]
        ax.bar(x - bw / 2, b_vals, width=bw, label="0226b (before)", color="#777777", alpha=0.85)
        ax.bar(x + bw / 2, a_vals, width=bw, label="0226c-v2 (ortho pass-through)", color="#2ca02c", alpha=0.92)
        ax.set_xticks(x)
        ax.set_xticklabels(["Both Seen", "One Seen", "Both Unseen"])
        ax.set_title(title)
        ax.legend(fontsize=8)
        ax.grid(axis="y", alpha=0.25)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "v2_seam_audit.png", dpi=150)
    plt.close(fig)

    # Figure 2: b1_twosided_curve.png
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    ax = axes[0]
    ax.scatter(te_defects_v2, te_cg_pearsons, alpha=0.65, color="#1f77b4", s=38, label="Held-out doubles (n=98)")
    p_te_idx = {p: i for i, p in enumerate(test_doubles)}
    for nm in NAMED_SILENT_FAILURES:
        if nm in p_te_idx:
            i = p_te_idx[nm]
            ax.scatter([te_defects_v2[i]], [te_cg_pearsons[i]], color="#d62728", s=90, marker="X", zorder=5)
            ax.annotate(nm, (te_defects_v2[i], te_cg_pearsons[i]), fontsize=7.5, xytext=(4, 4), textcoords="offset points")
    ax.axhline(0.35, color="#d62728", linestyle="--", linewidth=1.0, label="Failure thresh (r=0.35)")
    ax.set_xlabel("Two-Sided B1 Defect = max(z_OOD_halluc, z_apathy_collapse)")
    ax.set_ylabel("Frozen CellGemma Pearson Delta")
    ax.set_title(f"Two-Sided B1 (rho={b1_v2_audit['spearman_rho_vs_neg_pearson']:.3f}, AUROC<0.35={b1_v2_audit['auroc_pearson_lt_035']}, bot20={b1_v2_audit['auroc_bottom20pct']})")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    ax = axes[1]
    rc_old = prev_b["axis3_b1_abstention"]["risk_coverage"]
    rc_new = b1_v2_audit["risk_coverage"]
    ax.plot([r["abstain_pct"] for r in rc_old], [r["mean_cg_pearson"] for r in rc_old], marker="s", linestyle="--", color="#777777", label="0226b one-sided B1")
    ax.plot([r["abstain_pct"] for r in rc_new], [r["mean_cg_pearson"] for r in rc_new], marker="o", linewidth=2.3, color="#2ca02c", label="0226c two-sided B1")
    ax.set_xlabel("Abstention Rate (%)")
    ax.set_ylabel("Retained Mean CellGemma Pearson Delta")
    ax.set_title("Two-Sided B1 Risk-Coverage Lift")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "b1_twosided_curve.png", dpi=150)
    plt.close(fig)

    # Figure 3: active_cegis_learning_curves.png
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    p_styles = {
        "random": ("#777777", "--"),
        "cellgemma_magnitude": ("#d62728", "-."),
        "additive_disagreement": ("#1f77b4", ":"),
        "sgc_active_cegis": ("#2ca02c", "-"),
    }
    for ax, metric, std_k, ylabel, title in (
        (axes[0], "epi15_r", "epi15_r_std", "Top-15 Epistasis Pearson r", "Epistasis Discovery Curve"),
        (axes[1], "mean_emd", "mean_emd_std", "Single-Cell 1D EMD (Lower = Better)", "Single-Cell Distributional Recovery"),
        (axes[2], "var_ratio_spearman", None, "Variance-Ratio Spearman rho", "Variance Expansion Recovery"),
    ):
        for pol in policies:
            c, ls = p_styles[pol]
            pts = al_summary["policies"][pol]["curve_mean"]
            xs_p = [pt["n_doubles"] for pt in pts]
            ys_p = [pt[metric] for pt in pts]
            lw = 2.4 if pol == "sgc_active_cegis" else 1.5
            ax.plot(xs_p, ys_p, color=c, linestyle=ls, linewidth=lw, marker="o", markersize=3.5, label=pol)
            if std_k:
                sd_v = np.array([pt[std_k] for pt in pts])
                ax.fill_between(xs_p, np.array(ys_p) - sd_v, np.array(ys_p) + sd_v, color=c, alpha=0.12)
        ax.set_xlabel("Labeled Double Perturbations (Wet-Lab Budget)")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.legend(fontsize=7.5)
        ax.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "active_cegis_learning_curves.png", dpi=150)
    plt.close(fig)

    print("=== DONE 0226c SUMMARY ===", flush=True)
    print(json.dumps({k: v for k, v in summary.items() if k != "active_cegis_virtual_lab"}, indent=2), flush=True)
    print("ACTIVE_CEGIS_SUMMARY:", json.dumps({
        "aulc": {p: al_summary["policies"][p]["aulc"] for p in policies},
        "milestones": {p: al_summary["policies"][p]["milestones"] for p in policies},
        "screen_savings": al_summary["screen_savings"],
        "paired_tests_vs_sgc": al_summary["paired_tests_vs_sgc"],
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
