"""Strong-Accept CPU Experiment Suite & Numerical Consistency Audit (Modular Per-Assay Runner).

Usage:
  python3 experiments/sa_cpu_baselines_and_loao_audit.py --mode base
  python3 experiments/sa_cpu_baselines_and_loao_audit.py --mode norman
  python3 experiments/sa_cpu_baselines_and_loao_audit.py --mode hepg2
  python3 experiments/sa_cpu_baselines_and_loao_audit.py --mode jurkat
  python3 experiments/sa_cpu_baselines_and_loao_audit.py --mode merge
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import torch
from scipy.stats import pearsonr, wilcoxon

REPO_ROOT = Path(__file__).resolve().parent.parent
EXP_ROOT = Path(os.environ.get("CELLGEMMA_EXP_ROOT", str(REPO_ROOT / "data")))
STAGE_DIR = Path(os.environ.get("SA_CPU_STAGE_DIR", "/tmp/sa_cpu_stage"))
STAGE_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(REPO_ROOT / "src"))

from token_occupancy.film_readout import (
    ControlSetFiLMReadout,
    build_occupancy_features,
    combined_readout_loss,
    compute_control_context,
    prior_scale_norm,
    project_nonnegative,
)


def load_cache(path: Path, pmi_center: bool = True, m_trunc: int | None = None, zero_prior: bool = False) -> dict:
    d = np.load(path)
    Pp = d["p_plus"].astype(np.float32)
    Pm = d["p_minus"].astype(np.float32)
    Lp = d["logit_plus"].astype(np.float32)
    Lm = d["logit_minus"].astype(np.float32)
    if m_trunc is not None:
        Pp, Pm, Lp, Lm = Pp[:, :m_trunc, :], Pm[:, :m_trunc, :], Lp[:, :m_trunc, :], Lm[:, :m_trunc, :]
    TD = d["true_delta"].astype(np.float32)
    PD = np.zeros_like(TD) if zero_prior else d["prior_delta"].astype(np.float32)
    TR = TD - PD
    C = d["ctrls"].astype(np.float32)
    base = np.maximum(0.0, C + PD)
    X = build_occupancy_features(Pp, Pm, Lp, Lm, C, PD, pmi_center=pmi_center)
    assay_ctx = compute_control_context(C)
    Op_g95 = d["Op_g95"].astype(np.float32) if ("Op_g95" in d and m_trunc is None) else None
    Om_g95 = d["Om_g95"].astype(np.float32) if ("Om_g95" in d and m_trunc is None) else None
    top128 = np.argpartition(np.abs(TR), -128, axis=1)[:, -128:]
    return {
        "X": X, "base": base, "TD": TD, "PD": PD, "TR": TR, "C": C,
        "Pp": Pp, "Pm": Pm, "Lp": Lp, "Lm": Lm,
        "Op_g95": Op_g95, "Om_g95": Om_g95, "assay_ctx": assay_ctx, "top128": top128,
    }


def subset_ds(ds: dict, idxs: np.ndarray) -> dict:
    N = ds["X"].shape[0]
    return {k: (v[idxs] if isinstance(v, np.ndarray) and v.ndim >= 2 and v.shape[0] == N else v) for k, v in ds.items()}


def fast_mean_pearson_delta(pred_res: np.ndarray, ds: dict) -> float:
    tot = ds["PD"] + pred_res
    td = ds["TD"]
    tc = tot - tot.mean(axis=1, keepdims=True)
    dc = td - td.mean(axis=1, keepdims=True)
    num = np.sum(tc * dc, axis=1)
    den = np.sqrt(np.sum(tc * tc, axis=1) * np.sum(dc * dc, axis=1)) + 1e-12
    return float(np.mean(num / den))


def fast_dir_auroc_ap(sc: np.ndarray, truth: np.ndarray, top_k: int = 100) -> tuple[float, float]:
    G = len(truth)
    pos_up = np.argpartition(truth, -top_k)[-top_k:]
    pos_dn = np.argpartition(truth, top_k)[:top_k]

    def _one(scores, pos_idx):
        order = np.argsort(-scores, kind="mergesort")
        ranks = np.empty(G, dtype=np.int64)
        ranks[order] = np.arange(1, G + 1)
        pos_ranks = np.sort(ranks[pos_idx])
        k = len(pos_ranks)
        auc = 1.0 - (float(pos_ranks.sum()) - 0.5 * k * (k + 1)) / (k * (G - k))
        ap = float(np.mean(np.arange(1, k + 1, dtype=np.float64) / pos_ranks))
        return auc, ap

    auc_u, ap_u = _one(sc, pos_up)
    auc_d, ap_d = _one(-sc, pos_dn)
    return 0.5 * (auc_u + auc_d), 0.5 * (ap_u + ap_d)


def eval_per_condition(pred_res: np.ndarray, ds: dict, top_k: int = 100) -> list[dict]:
    TD, PD, TR, base = ds["TD"], ds["PD"], ds["TR"], ds["base"]
    N, G = TD.shape
    rows = []
    for i in range(N):
        pr = pred_res[i]
        pd_tot = PD[i] + pr
        td, tr = TD[i], TR[i]
        p_d = float(pearsonr(pd_tot, td).statistic) if np.std(pd_tot) > 1e-12 else 0.0
        p_r = float(pearsonr(pr, tr).statistic) if np.std(pr) > 1e-12 else 0.0
        idx20 = np.argpartition(np.abs(td), -20)[-20:]
        r2_20 = float((pearsonr(pd_tot[idx20], td[idx20]).statistic) ** 2) if np.std(pd_tot[idx20]) > 1e-12 else 0.0
        idx100 = np.argpartition(np.abs(td), -100)[-100:]
        r2_100 = float((pearsonr(pd_tot[idx100], td[idx100]).statistic) ** 2) if np.std(pd_tot[idx100]) > 1e-12 else 0.0
        if np.std(pr) <= 1e-12:
            auc_r, pr_r = 0.5, float(top_k / G)
        else:
            auc_r, pr_r = fast_dir_auroc_ap(pr, tr, top_k=top_k)
        auc_t = 0.5 if np.std(pd_tot) <= 1e-12 else fast_dir_auroc_ap(pd_tot, td, top_k=top_k)[0]
        rows.append({
            "pearson_delta": p_d, "r2_20": r2_20, "r2_100": r2_100,
            "auc_tot": auc_t, "auc_res": auc_r, "pr_res": pr_r,
            "p_res": p_r, "min_expr": float(np.min(base[i] + pr)),
        })
    return rows


def mean_rows(rows: list[dict]) -> dict:
    out = {k: float(np.mean([r[k] for r in rows])) for k in rows[0] if k != "min_expr"}
    out["min_expr"] = float(np.min([r["min_expr"] for r in rows]))
    return out


def safe_wilcoxon(a, b) -> dict:
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    diff = a - b
    wins = int(np.sum(diff > 0))
    n = len(diff)
    if np.all(np.abs(diff) < 1e-12):
        return {"mean_diff": 0.0, "wins": wins, "n": n, "p_two_sided": 1.0, "p_greater": 0.5}
    return {
        "mean_diff": float(np.mean(diff)), "wins": wins, "n": n,
        "p_two_sided": float(wilcoxon(diff, alternative="two-sided").pvalue),
        "p_greater": float(wilcoxon(diff, alternative="greater").pvalue),
    }


def train_readout(train_sets: list[dict], use_film: bool = True, epochs: int = 25, lr: float = 3e-3, seed: int = 42) -> ControlSetFiLMReadout:
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = ControlSetFiLMReadout(in_dim=train_sets[0]["X"].shape[-1], assay_dim=12, hidden=48, use_film=use_film)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=1e-2)
    model.train()
    for _ in range(epochs):
        for _ in range(6):
            for ds in train_sets:
                N, G, _ = ds["X"].shape
                idx = np.random.choice(N, size=min(12, N), replace=False)
                B = len(idx)
                top_g = np.unique(ds["top128"][idx].ravel())
                rem = np.random.choice(G, size=min(1024, G), replace=False)
                g_sub = np.unique(np.concatenate([top_g, rem]))
                xb = torch.from_numpy(ds["X"][idx][:, g_sub, :])
                bb = torch.from_numpy(ds["base"][idx][:, g_sub])
                yb = torch.from_numpy(ds["TR"][idx][:, g_sub])
                cb = torch.from_numpy(ds["assay_ctx"]).unsqueeze(0).expand(B, -1)
                opt.zero_grad(set_to_none=True)
                pred = model(xb, bb, cb, project=True)
                loss = combined_readout_loss(pred, yb, lambda_rank=0.35)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                opt.step()
    model.eval()
    return model


@torch.no_grad()
def predict_raw_and_calibrated(model: ControlSetFiLMReadout, ds: dict, kappa: float = 0.35) -> tuple[np.ndarray, np.ndarray]:
    N = ds["X"].shape[0]
    ctx_t = torch.from_numpy(ds["assay_ctx"]).unsqueeze(0)
    raw_logits = np.stack([model.raw_logits(torch.from_numpy(ds["X"][i : i + 1]), ctx_t).numpy()[0] for i in range(N)], axis=0)
    pred_raw = project_nonnegative(raw_logits, ds["base"])
    pred_sn = prior_scale_norm(raw_logits, ds["PD"], kappa=kappa, ctrl_expr=ds["C"], base_expr=ds["base"])
    assert float(np.min(ds["base"] + pred_raw)) >= -1e-5
    assert float(np.min(ds["base"] + pred_sn)) >= -1e-5
    return pred_raw, pred_sn


def zero_shot_occ_pred(ds: dict, kappa: float = 0.30, pmi_center: bool = True) -> np.ndarray:
    if ds["Op_g95"] is not None:
        Op, Om = ds["Op_g95"], ds["Om_g95"]
    else:
        disc = (0.95 ** np.arange(ds["Pp"].shape[1], dtype=np.float32))[None, :, None]
        Op, Om = np.sum(disc * ds["Pp"], axis=1), np.sum(disc * ds["Pm"], axis=1)
    lr = np.log((Op + 1e-8) / (Om + 1e-8))
    if pmi_center and lr.shape[0] >= 30:
        lr = lr - lr.mean(axis=0, keepdims=True)
    return prior_scale_norm(lr, ds["PD"], kappa=kappa, ctrl_expr=ds["C"], base_expr=ds["base"])


def run_non_asfm_ridge(ds: dict, n_folds: int = 4, alpha: float = 100.0, n_pcs: int = 32) -> dict:
    N, G = ds["C"].shape
    preds_ctrl_ridge = np.zeros((N, G), dtype=np.float32)
    preds_mean_shrink = np.zeros((N, G), dtype=np.float32)
    folds = np.array_split(np.arange(N), min(n_folds, N))
    for fi, va in enumerate(folds):
        tr = np.concatenate([f for j, f in enumerate(folds) if j != fi])
        C_tr, Y_tr, C_va = ds["C"][tr], ds["TR"][tr], ds["C"][va]
        mu_tr = Y_tr.mean(axis=0, keepdims=True)
        preds_mean_shrink[va] = project_nonnegative(np.repeat(mu_tr, len(va), axis=0), ds["base"][va])
        c_mean = C_tr.mean(axis=0, keepdims=True)
        U, S, Vt = np.linalg.svd(C_tr - c_mean, full_matrices=False)
        k = min(n_pcs, len(S))
        Z_tr, Z_va = U[:, :k] * S[:k], (C_va - c_mean) @ Vt[:k].T
        W = np.linalg.solve(Z_tr.T @ Z_tr + alpha * np.eye(k, dtype=np.float32), Z_tr.T @ (Y_tr - mu_tr))
        preds_ctrl_ridge[va] = project_nonnegative(mu_tr + Z_va @ W, ds["base"][va])
    return {
        "prior_only": mean_rows(eval_per_condition(np.zeros_like(ds["TD"]), ds)),
        "train_mean_residual": mean_rows(eval_per_condition(preds_mean_shrink, ds)),
        "control_pca_ridge": mean_rows(eval_per_condition(preds_ctrl_ridge, ds)),
    }


def run_base():
    t0 = time.perf_counter()
    paths = [
        ("norman_seen", EXP_ROOT / "norman_seen_cache.npz", "total"),
        ("norman_unseen", EXP_ROOT / "norman_unseen_cache.npz", "both"),
        ("norman_one_gene_seen", EXP_ROOT / "norman_one_gene_seen_cache.npz", "both"),
        ("nadig_hepg2", EXP_ROOT / "results_hepg2_m3" / "hepg2_m3_out" / "hepg2_cache.npz", "both"),
        ("nadig_jurkat", EXP_ROOT / "results_jurkat" / "jurkat_out" / "jurkat_cache.npz", "both"),
    ]
    horizon_audit = {}
    for name, path, mode in paths:
        d = np.load(path)
        Pp, Pm = d["p_plus"].astype(np.float32), d["p_minus"].astype(np.float32)
        Lp, Lm = d["logit_plus"].astype(np.float32), d["logit_minus"].astype(np.float32)
        TD, TR = d["true_delta"].astype(np.float32), d["true_res"].astype(np.float32)
        N, M, G = Pp.shape
        has_op32 = ("Op_g95" in d)

        def mean_auc(sc_mat, truth_mat):
            return float(np.mean([fast_dir_auroc_ap(sc_mat[i], truth_mat[i])[0] for i in range(N)]))

        curves = {}
        for m in [1, 4, 8, 16, 32]:
            if m == 32 and has_op32:
                Op, Om = d["Op_g95"].astype(np.float32), d["Om_g95"].astype(np.float32)
            else:
                disc = (0.95 ** np.arange(m, dtype=np.float32))[None, :, None]
                Op, Om = np.sum(disc * Pp[:, :m, :], axis=1), np.sum(disc * Pm[:, :m, :], axis=1)
            lr = np.log((Op + 1e-8) / (Om + 1e-8))
            lg = np.mean(Lp[:, :m, :] - Lm[:, :m, :], axis=1)
            entry = {"lr_auc_tot": mean_auc(lr, TD), "lg_auc_tot": mean_auc(lg, TD)}
            if mode == "both":
                entry["lr_auc_res"] = mean_auc(lr, TR)
                entry["lg_auc_res"] = mean_auc(lg, TR)
            curves[str(m)] = entry

        Op32 = d["Op_g95"].astype(np.float32) if has_op32 else np.sum((0.95 ** np.arange(M, dtype=np.float32))[None, :, None] * Pp, axis=1)
        Om32 = d["Om_g95"].astype(np.float32) if has_op32 else np.sum((0.95 ** np.arange(M, dtype=np.float32))[None, :, None] * Pm, axis=1)
        lr32_raw = np.log((Op32 + 1e-8) / (Om32 + 1e-8))
        lr32_pmi = lr32_raw - lr32_raw.mean(axis=0, keepdims=True)
        pmi_check = {"raw_auc_tot": mean_auc(lr32_raw, TD), "pmi_auc_tot": mean_auc(lr32_pmi, TD)}
        if mode == "both":
            pmi_check["raw_auc_res"] = mean_auc(lr32_raw, TR)
            pmi_check["pmi_auc_res"] = mean_auc(lr32_pmi, TR)
        horizon_audit[name] = {"N": N, "mode": mode, "has_fp32_op32": has_op32, "horizon": curves, "pmi_impact_m32": pmi_check}
        print(f"  {name:22s} | m1->32 Tot: {curves['1']['lr_auc_tot']:.4f}->{curves['32']['lr_auc_tot']:.4f} | PMI Res: {pmi_check.get('raw_auc_res', 0):.4f}->{pmi_check.get('pmi_auc_res', 0):.4f}", flush=True)

    cpaths = {
        "norman": EXP_ROOT / "norman_one_gene_seen_cache.npz",
        "hepg2": EXP_ROOT / "results_hepg2_m3" / "hepg2_m3_out" / "hepg2_cache.npz",
        "jurkat": EXP_ROOT / "results_jurkat" / "jurkat_out" / "jurkat_cache.npz",
        "norman_unseen": EXP_ROOT / "norman_unseen_cache.npz",
    }
    non_asfm = {}
    for k in ["norman", "hepg2", "jurkat"]:
        ds = load_cache(cpaths[k], pmi_center=True)
        non_asfm[k] = run_non_asfm_ridge(ds)
        print(f"  [Non-ASFM {k}] Prior={non_asfm[k]['prior_only']['pearson_delta']:.4f} MeanShift={non_asfm[k]['train_mean_residual']['pearson_delta']:.4f} Ridge={non_asfm[k]['control_pca_ridge']['pearson_delta']:.4f} (AUC_res={non_asfm[k]['control_pca_ridge']['auc_res']:.4f})", flush=True)

    # OOD global-prior transfer on norman/both_genes_unseen (N=10, zero K562 data!)
    ds_h_np = load_cache(cpaths["hepg2"], pmi_center=False)
    ds_j_np = load_cache(cpaths["jurkat"], pmi_center=False)
    ds_un = load_cache(cpaths["norman_unseen"], pmi_center=False)
    m_nf = train_readout([ds_h_np, ds_j_np], use_film=False, seed=42)
    m_fl = train_readout([ds_h_np, ds_j_np], use_film=True, seed=42)
    _, p_nf = predict_raw_and_calibrated(m_nf, ds_un, kappa=0.35)
    _, p_fl = predict_raw_and_calibrated(m_fl, ds_un, kappa=0.35)
    unseen_out = {
        "prior_only": mean_rows(eval_per_condition(np.zeros_like(ds_un["TD"]), ds_un)),
        "zs_occ_no_pmi": mean_rows(eval_per_condition(zero_shot_occ_pred(ds_un, kappa=0.30, pmi_center=False), ds_un)),
        "loao_nofilm_sn_no_pmi": mean_rows(eval_per_condition(p_nf, ds_un)),
        "loao_film_sn_no_pmi": mean_rows(eval_per_condition(p_fl, ds_un)),
    }
    print("  [OOD Global-Prior Norman Unseen N=10]", {k: round(v["pearson_delta"], 4) for k, v in unseen_out.items()}, flush=True)
    (STAGE_DIR / "base.json").write_text(json.dumps({
        "unified_horizon_audit": horizon_audit,
        "non_asfm_baselines": non_asfm,
        "ood_global_prior_norman_unseen": unseen_out,
        "elapsed_s": time.perf_counter() - t0,
    }, indent=2))
    print(f"Saved base.json in {time.perf_counter()-t0:.1f}s", flush=True)


def run_target(tgt: str):
    t0 = time.perf_counter()
    cpaths = {
        "norman": EXP_ROOT / "norman_one_gene_seen_cache.npz",
        "hepg2": EXP_ROOT / "results_hepg2_m3" / "hepg2_m3_out" / "hepg2_cache.npz",
        "jurkat": EXP_ROOT / "results_jurkat" / "jurkat_out" / "jurkat_cache.npz",
    }
    assays = ["norman", "hepg2", "jurkat"]
    srcs = [a for a in assays if a != tgt]
    ds_pmi = {k: load_cache(cpaths[k], pmi_center=True) for k in assays}
    ds_nopmi = {k: load_cache(cpaths[k], pmi_center=False) for k in assays}
    ds_m1 = {k: load_cache(cpaths[k], pmi_center=True, m_trunc=1) for k in assays}
    ds_zp = load_cache(cpaths[tgt], pmi_center=True, zero_prior=True)

    seeds = [42, 123, 777]
    kappas = [0.15, 0.25, 0.35, 0.45, 0.55]

    res_t = {}
    prior_rows = eval_per_condition(np.zeros_like(ds_pmi[tgt]["TD"]), ds_pmi[tgt])
    zs_rows = eval_per_condition(zero_shot_occ_pred(ds_pmi[tgt], kappa=0.30, pmi_center=True), ds_pmi[tgt])
    res_t["prior_only"] = mean_rows(prior_rows)
    res_t["zs_occ"] = mean_rows(zs_rows)
    res_t["zs_occ_zprior"] = mean_rows(eval_per_condition(zero_shot_occ_pred(ds_zp, kappa=0.30, pmi_center=True), ds_zp))

    # Inner source-domain CV for kappa (zero target peeking!)
    inner_scores = {kp: [] for kp in kappas}
    for val_s in srcs:
        tr_s = [a for a in srcs if a != val_s]
        m_in = train_readout([ds_pmi[a] for a in tr_s], use_film=False, seed=42)
        for kp in kappas:
            _, pr_in = predict_raw_and_calibrated(m_in, ds_pmi[val_s], kappa=kp)
            inner_scores[kp].append(fast_mean_pearson_delta(pr_in, ds_pmi[val_s]))
    inner_mean = {str(kp): float(np.mean(inner_scores[kp])) for kp in kappas}
    chosen_kappa = max(kappas, key=lambda kp: np.mean(inner_scores[kp]))
    print(f"[{tgt}] Inner-CV kappa: {inner_mean} -> {chosen_kappa}", flush=True)

    tags = ["nofilm_raw", "nofilm_sn", "film_raw", "film_sn", "nofilm_nopmi_sn", "film_nopmi_sn", "m2_m1_sn", "film_zprior_sn", "nofilm_zprior_sn"]
    preds_store = {tag: [] for tag in tags}
    seed_metrics = {tag: [] for tag in tags}
    per_seed_cond = {"nofilm_sn": {}, "film_sn": {}}
    kappa_target_curve = {str(kp): [] for kp in kappas}

    for s in seeds:
        ts = time.perf_counter()
        m_nf = train_readout([ds_pmi[a] for a in srcs], use_film=False, seed=s)
        m_fl = train_readout([ds_pmi[a] for a in srcs], use_film=True, seed=s)
        p_nf_raw, p_nf_sn = predict_raw_and_calibrated(m_nf, ds_pmi[tgt], kappa=0.35)
        p_fl_raw, p_fl_sn = predict_raw_and_calibrated(m_fl, ds_pmi[tgt], kappa=0.35)
        preds_store["nofilm_raw"].append(p_nf_raw); preds_store["nofilm_sn"].append(p_nf_sn)
        preds_store["film_raw"].append(p_fl_raw); preds_store["film_sn"].append(p_fl_sn)
        per_seed_cond["nofilm_sn"][str(s)] = eval_per_condition(p_nf_sn, ds_pmi[tgt])
        per_seed_cond["film_sn"][str(s)] = eval_per_condition(p_fl_sn, ds_pmi[tgt])

        for kp in kappas:
            _, p_kp = predict_raw_and_calibrated(m_fl, ds_pmi[tgt], kappa=kp)
            kappa_target_curve[str(kp)].append(fast_mean_pearson_delta(p_kp, ds_pmi[tgt]))

        m_nf_np = train_readout([ds_nopmi[a] for a in srcs], use_film=False, seed=s)
        m_fl_np = train_readout([ds_nopmi[a] for a in srcs], use_film=True, seed=s)
        _, p_nf_np = predict_raw_and_calibrated(m_nf_np, ds_nopmi[tgt], kappa=0.35)
        _, p_fl_np = predict_raw_and_calibrated(m_fl_np, ds_nopmi[tgt], kappa=0.35)
        preds_store["nofilm_nopmi_sn"].append(p_nf_np); preds_store["film_nopmi_sn"].append(p_fl_np)

        m_m1 = train_readout([ds_m1[a] for a in srcs], use_film=True, seed=s)
        _, p_m1 = predict_raw_and_calibrated(m_m1, ds_m1[tgt], kappa=0.35)
        preds_store["m2_m1_sn"].append(p_m1)

        _, p_fl_zp = predict_raw_and_calibrated(m_fl, ds_zp, kappa=0.35)
        _, p_nf_zp = predict_raw_and_calibrated(m_nf, ds_zp, kappa=0.35)
        preds_store["film_zprior_sn"].append(p_fl_zp); preds_store["nofilm_zprior_sn"].append(p_nf_zp)

        for tag in tags:
            ds_ev = ds_zp if "zprior" in tag else (ds_nopmi[tgt] if "nopmi" in tag else (ds_m1[tgt] if "m1" in tag else ds_pmi[tgt]))
            seed_metrics[tag].append(mean_rows(eval_per_condition(preds_store[tag][-1], ds_ev)))
        print(f"  [{tgt} seed={s} done in {time.perf_counter()-ts:.1f}s] No-FiLM+SN={seed_metrics['nofilm_sn'][-1]['pearson_delta']:.4f} FiLM+SN={seed_metrics['film_sn'][-1]['pearson_delta']:.4f} No-FiLM(noPMI)={seed_metrics['nofilm_nopmi_sn'][-1]['pearson_delta']:.4f} FiLM(noPMI)={seed_metrics['film_nopmi_sn'][-1]['pearson_delta']:.4f}", flush=True)

    ens_per_cond = {"prior": prior_rows, "zs_occ": zs_rows}
    for tag in tags:
        ds_ev = ds_zp if "zprior" in tag else (ds_nopmi[tgt] if "nopmi" in tag else (ds_m1[tgt] if "m1" in tag else ds_pmi[tgt]))
        avg_m = {k: float(np.mean([m[k] for m in seed_metrics[tag]])) for k in seed_metrics[tag][0] if k != "min_expr"}
        for k in ["pearson_delta", "r2_20", "auc_res", "pr_res"]:
            avg_m[f"{k}_std"] = float(np.std([m[k] for m in seed_metrics[tag]]))
        avg_m["min_expr"] = float(np.min([m["min_expr"] for m in seed_metrics[tag]]))
        res_t[tag] = avg_m
        ens_rows = eval_per_condition(np.mean(preds_store[tag], axis=0), ds_ev)
        res_t[f"{tag}_ens3"] = mean_rows(ens_rows)
        if tag in ["nofilm_sn", "film_sn", "nofilm_nopmi_sn", "film_nopmi_sn", "m2_m1_sn"]:
            ens_per_cond[tag] = ens_rows

    matched = {}
    if tgt == "hepg2":
        sub = subset_ds(ds_pmi["hepg2"], np.arange(10))
        matched = {
            "prior": mean_rows(eval_per_condition(np.zeros_like(sub["TD"]), sub)),
            "zs_occ": mean_rows(eval_per_condition(zero_shot_occ_pred(ds_pmi["hepg2"], kappa=0.30)[:10], sub)),
            "loao_nofilm_sn": mean_rows(eval_per_condition(np.mean(preds_store["nofilm_sn"], axis=0)[:10], sub)),
            "loao_film_sn": mean_rows(eval_per_condition(np.mean(preds_store["film_sn"], axis=0)[:10], sub)),
            "loao_film_raw": mean_rows(eval_per_condition(np.mean(preds_store["film_raw"], axis=0)[:10], sub)),
            "loao_nofilm_raw": mean_rows(eval_per_condition(np.mean(preds_store["nofilm_raw"], axis=0)[:10], sub)),
        }
    elif tgt == "jurkat":
        sub = subset_ds(ds_pmi["jurkat"], np.arange(5))
        matched = {
            "prior": mean_rows(eval_per_condition(np.zeros_like(sub["TD"]), sub)),
            "zs_occ": mean_rows(eval_per_condition(zero_shot_occ_pred(ds_pmi["jurkat"], kappa=0.30)[:5], sub)),
            "loao_nofilm_sn": mean_rows(eval_per_condition(np.mean(preds_store["nofilm_sn"], axis=0)[:5], sub)),
            "loao_film_sn": mean_rows(eval_per_condition(np.mean(preds_store["film_sn"], axis=0)[:5], sub)),
            "loao_film_raw": mean_rows(eval_per_condition(np.mean(preds_store["film_raw"], axis=0)[:5], sub)),
            "loao_nofilm_raw": mean_rows(eval_per_condition(np.mean(preds_store["nofilm_raw"], axis=0)[:5], sub)),
        }

    out = {
        "target": tgt,
        "summary": res_t,
        "kappa_cv": {"inner_cv_source_only": inner_mean, "inner_cv_chosen_kappa": chosen_kappa, "target_kappa_curve": {k: float(np.mean(v)) for k, v in kappa_target_curve.items()}},
        "ens_per_cond": ens_per_cond,
        "per_seed_cond": per_seed_cond,
        "matched": matched,
        "elapsed_s": time.perf_counter() - t0,
    }
    (STAGE_DIR / f"target_{tgt}.json").write_text(json.dumps(out, indent=2))
    print(f"Saved target_{tgt}.json in {time.perf_counter()-t0:.1f}s | min_expr={res_t['film_sn']['min_expr']:.6f}", flush=True)


def run_merge():
    base = json.loads((STAGE_DIR / "base.json").read_text())
    tgts = {a: json.loads((STAGE_DIR / f"target_{a}.json").read_text()) for a in ["norman", "hepg2", "jurkat"]}
    all_pc = {k: [] for k in ["prior", "zs_occ", "m2_m1_sn", "nofilm_sn", "film_sn", "nofilm_nopmi_sn", "film_nopmi_sn"]}
    per_seed = {s: {"nofilm_sn": [], "film_sn": []} for s in ["42", "123", "777"]}
    for a in ["norman", "hepg2", "jurkat"]:
        for k in all_pc:
            all_pc[k].extend(tgts[a]["ens_per_cond"][k])
        for s in per_seed:
            per_seed[s]["nofilm_sn"].extend(tgts[a]["per_seed_cond"]["nofilm_sn"][s])
            per_seed[s]["film_sn"].extend(tgts[a]["per_seed_cond"]["film_sn"][s])

    wilcoxon_3seed = {}
    for label, ka, kb in [
        ("nofilm_sn_vs_prior", "nofilm_sn", "prior"),
        ("film_sn_vs_prior", "film_sn", "prior"),
        ("film_sn_vs_m2_m1", "film_sn", "m2_m1_sn"),
        ("nofilm_sn_vs_m2_m1", "nofilm_sn", "m2_m1_sn"),
        ("film_sn_vs_nofilm_sn", "film_sn", "nofilm_sn"),
        ("film_nopmi_sn_vs_nofilm_nopmi_sn", "film_nopmi_sn", "nofilm_nopmi_sn"),
        ("nofilm_nopmi_sn_vs_prior", "nofilm_nopmi_sn", "prior"),
    ]:
        wilcoxon_3seed[label] = {mk: safe_wilcoxon([r[mk] for r in all_pc[ka]], [r[mk] for r in all_pc[kb]]) for mk in ["pearson_delta", "r2_20", "auc_tot", "auc_res", "pr_res"]}
        pd, pr = wilcoxon_3seed[label]["pearson_delta"], wilcoxon_3seed[label]["pr_res"]
        print(f"  [3-Seed Ens N=169] {label:36s} | P_d: {pd['mean_diff']:+.4f} ({pd['wins']}/169, p={pd['p_two_sided']:.2e}) | PR_res: {pr['mean_diff']:+.4f} ({pr['wins']}/169, p={pr['p_two_sided']:.2e})")

    per_seed_w = {
        s: {mk: safe_wilcoxon([r[mk] for r in per_seed[s]["film_sn"]], [r[mk] for r in per_seed[s]["nofilm_sn"]]) for mk in ["pearson_delta", "pr_res"]}
        for s in per_seed
    }

    merged = {
        "unified_horizon_audit": base["unified_horizon_audit"],
        "non_asfm_baselines": base["non_asfm_baselines"],
        "ood_global_prior_norman_unseen": base["ood_global_prior_norman_unseen"],
        "fixed_module2_loao": {a: tgts[a]["summary"] for a in ["norman", "hepg2", "jurkat"]},
        "kappa_cv_and_sensitivity": {a: tgts[a]["kappa_cv"] for a in ["norman", "hepg2", "jurkat"]},
        "wilcoxon_3seed_averaged_n169": wilcoxon_3seed,
        "per_seed_film_vs_nofilm_n169": per_seed_w,
        "matched_hepg2_10_fixed": tgts["hepg2"]["matched"],
        "matched_jurkat_5_fixed": tgts["jurkat"]["matched"],
    }
    out_path = REPO_ROOT / "results" / "sa_cpu_strong_accept_audit.json"
    out_path.write_text(json.dumps(merged, indent=2))
    print(f"MERGED COMPLETE -> {out_path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=["base", "norman", "hepg2", "jurkat", "merge"])
    args = ap.parse_args()
    if args.mode == "base":
        run_base()
    elif args.mode == "merge":
        run_merge()
    else:
        run_target(args.mode)
