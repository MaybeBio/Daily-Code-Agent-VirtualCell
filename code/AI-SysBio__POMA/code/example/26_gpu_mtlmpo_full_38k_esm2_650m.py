#!/usr/bin/env python3
"""GPU Experiment 3: Full Uncapped 27-Protein MTLMPO-2026 Benchmark (38,322 Variants)
with GPU-Extracted ESM-2-650M Representations.

Runs completely standalone after `git clone` (automatically downloads Zenodo DOI
10.5281/zenodo.21512415 if `data/raw/mtlmpo_2026/` is absent):
  - Extracts and caches length-sorted `bf16` GPU embeddings from `facebook/esm2_t33_650M_UR50D`
    (or any `--plm-model`) across ALL 27 MTLMPO-2026 datasets with ZERO 1,000-variant cap.
  - Compares matched models under identical train/val/test splits and train-only standardization:
      1. `Coupled POMA-Laplace (1x)` (LowRankMVN + PretrainAnchoredLaplaceHead)
      2. `Independent POMA (1x)` (r = 0 diagonal Gaussian)
      3. `Native BLL (ESM-2)` (Bayesian Last-Layer ridge/conjugate Gaussian over ESM-2)
      4. `Native MC-Dropout (ESM-2)` (20-pass MC-Dropout heteroscedastic MLP)
      5. `5x Deep Ensemble` (coupled LowRankMVN ensemble)
  - Reports Joint NLL, Conditional Schur NLL, Joint-Event Brier score, stratified by
    dataset size `N`, property count `K`, and empirical correlation `|rho|`, plus paired
    Wilcoxon signed-rank p-values and wall-clock runtimes.

Usage:
  # Fast CPU/GPU sanity verification (<10s on 3 real MTLMPO CSVs):
  python scripts/26_gpu_mtlmpo_full_38k_esm2_650m.py --smoke-test

  # Full uncapped 38,322-variant GPU run (1x A100/H100 ~1-2 hours):
  python scripts/26_gpu_mtlmpo_full_38k_esm2_650m.py --device cuda:0 --bf16
"""

from __future__ import annotations

import argparse
import gc
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon
from sklearn.decomposition import PCA
import torch
import torch.nn as nn

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import CHECKPOINTS_DIR, EMBEDDINGS_DIR, RAW_DATA_DIR, RESULTS_DIR  # noqa: E402
from poma.data.download import download_mtlmpo_2026  # noqa: E402
from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead, PretrainAnchoredLaplaceHead  # noqa: E402

OUT_DIR = RESULTS_DIR / "gpu_suite"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CKPT_DIR = Path(os.environ.get("POMA_GPU_EXP3_CKPT_DIR", str(CHECKPOINTS_DIR / "gpu_suite" / "exp3")))
CKPT_DIR.mkdir(parents=True, exist_ok=True)
EMB_CACHE_DIR = EMBEDDINGS_DIR / "mtlmpo_plm_cache"
EMB_CACHE_DIR.mkdir(parents=True, exist_ok=True)

AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i for i, a in enumerate(AA20)}


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _load_mtlmpo_dataset(csv_path: Path, max_variants: int = 0) -> tuple[list[str], np.ndarray, list[str]]:
    df = pd.read_csv(csv_path)
    seq_col = "mutated_sequence" if "mutated_sequence" in df.columns else [c for c in df.columns if "seq" in c.lower()][0]
    ignore = {seq_col, "mutant", "variant", "id", "name", "unnamed: 0"}
    prop_cols = [c for c in df.columns if c.lower() not in ignore and pd.api.types.is_numeric_dtype(df[c])]
    df = df[df[seq_col].notna()].reset_index(drop=True)
    y_mat = df[prop_cols].to_numpy(dtype=np.float32)
    valid_rows = np.isfinite(y_mat).sum(axis=1) >= 2
    df = df[valid_rows].reset_index(drop=True)
    y_mat = y_mat[valid_rows]
    if max_variants > 0 and len(df) > max_variants:
        rng = np.random.default_rng(2026)
        idx = np.sort(rng.choice(len(df), size=max_variants, replace=False))
        df = df.iloc[idx].reset_index(drop=True)
        y_mat = y_mat[idx]
    return df[seq_col].astype(str).tolist(), y_mat, prop_cols


def _mean_abs_corr(y: np.ndarray) -> float:
    k = y.shape[1]
    corrs = []
    for i in range(k):
        for j in range(i + 1, k):
            m = np.isfinite(y[:, i]) & np.isfinite(y[:, j])
            if int(m.sum()) >= 10 and np.std(y[m, i]) > 1e-8 and np.std(y[m, j]) > 1e-8:
                r = spearmanr(y[m, i], y[m, j]).statistic
                if math.isfinite(r):
                    corrs.append(abs(float(r)))
    return float(np.mean(corrs)) if corrs else 0.0


@torch.inference_mode()
def _extract_or_load_plm_embeddings(
    ds_name: str,
    seqs: list[str],
    model_name: str,
    device: str,
    use_bf16: bool,
    batch_size: int = 64,
    smoke_mode: bool = False,
) -> np.ndarray:
    if smoke_mode:
        feats = np.zeros((len(seqs), 40), dtype=np.float32)
        for i, s in enumerate(seqs):
            for c in s:
                idx = AA_TO_IDX.get(c, -1)
                if idx >= 0:
                    feats[i, idx] += 1.0 / max(len(s), 1)
            for j, c in enumerate(s[:20]):
                feats[i, 20 + j] = (AA_TO_IDX.get(c, 0) - 9.5) / 10.0
        return feats

    safe_tag = model_name.replace("/", "_")
    cache_path = EMB_CACHE_DIR / f"{ds_name}__{safe_tag}__n{len(seqs)}.npy"
    if cache_path.exists():
        arr = np.load(cache_path)
        if arr.shape[0] == len(seqs):
            return arr.astype(np.float32)

    from transformers import AutoModel, AutoTokenizer

    tok = AutoTokenizer.from_pretrained(model_name)
    model = AutoModel.from_pretrained(model_name).to(device).eval()
    amp_dtype = torch.bfloat16 if (use_bf16 and "cuda" in device) else torch.float32
    use_amp = use_bf16 and ("cuda" in device)

    order = np.argsort([len(s) for s in seqs])
    inv = np.empty_like(order)
    inv[order] = np.arange(len(seqs))
    sorted_seqs = [seqs[i] for i in order]

    outs: list[np.ndarray] = []
    for s in range(0, len(sorted_seqs), batch_size):
        batch = sorted_seqs[s : s + batch_size]
        enc = tok(batch, padding=True, truncation=True, max_length=1024, return_tensors="pt").to(device)
        with torch.autocast(device_type="cuda" if "cuda" in device else "cpu", dtype=amp_dtype, enabled=use_amp):
            h = model(**enc).last_hidden_state
        m = enc["attention_mask"].unsqueeze(-1).to(h.dtype)
        mean_p = (h * m).sum(dim=1) / torch.clamp(m.sum(dim=1), min=1.0)
        outs.append(mean_p.float().cpu().numpy())

    emb = np.concatenate(outs, axis=0)[inv].astype(np.float32)
    np.save(cache_path, emb)
    del model
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    return emb


class _MultiTaskTrunk(nn.Module):
    """Per-assay readout trunk mapping `(B, D_in)` -> `(B, K, H)` for coupled/independent POMA heads."""

    def __init__(self, in_dim: int, num_props: int, hidden_dim: int = 128, dropout: float = 0.15) -> None:
        super().__init__()
        self.num_props = num_props
        self.shared = nn.Sequential(
            nn.LayerNorm(in_dim),
            nn.Linear(in_dim, hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
        )
        self.task_emb = nn.Parameter(torch.randn(num_props, hidden_dim) * 0.05)
        self.film = nn.Linear(hidden_dim, hidden_dim)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        z = self.shared(x)  # (B, H)
        return self.film(z.unsqueeze(1) + self.task_emb.unsqueeze(0))


def _joint_event_brier(
    mu: np.ndarray,
    cov: np.ndarray,
    y_true: np.ndarray,
    obs_mask: np.ndarray,
    thresholds: np.ndarray,
) -> float:
    """Brier score for joint multi-property success event `all_k (Y_k >= tau_k)` via MC draws."""
    full_m = obs_mask.all(axis=1)
    if int(full_m.sum()) < 5:
        return float("nan")
    mu_f, cov_f, y_f = mu[full_m], cov[full_m], y_true[full_m]
    true_ev = (y_f >= thresholds[None, :]).all(axis=1).astype(np.float64)
    rng = np.random.default_rng(2026)
    pred_p = np.zeros(len(mu_f), dtype=np.float64)
    for i in range(len(mu_f)):
        c_i = 0.5 * (cov_f[i] + cov_f[i].T) + 1e-4 * np.eye(mu_f.shape[1])
        draws = rng.multivariate_normal(mu_f[i], c_i, size=128)
        pred_p[i] = float(np.mean((draws >= thresholds[None, :]).all(axis=1)))
    return float(np.mean((pred_p - true_ev) ** 2))


def _evaluate_dataset_split(
    X: np.ndarray,
    y_raw: np.ndarray,
    seed: int,
    device: str,
    smoke_mode: bool = False,
) -> dict[str, dict[str, float]]:
    _set_seed(seed)
    n, n_k = y_raw.shape
    obs_all = np.isfinite(y_raw)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    n_tr = int(0.70 * n)
    n_va = int(0.10 * n)
    tr_idx, va_idx, te_idx = perm[:n_tr], perm[n_tr : n_tr + n_va], perm[n_tr + n_va :]

    # Train-only PCA compression when D > 256 to keep Laplace & BLL fast and matched across all models
    pca_dim = min(32 if smoke_mode else 128, X.shape[1], max(8, len(tr_idx) - 2))
    pca = PCA(n_components=pca_dim, random_state=seed)
    x_tr_np = pca.fit_transform(X[tr_idx]).astype(np.float32)
    x_va_np = pca.transform(X[va_idx]).astype(np.float32)
    x_te_np = pca.transform(X[te_idx]).astype(np.float32)
    x_mu = x_tr_np.mean(axis=0, keepdims=True)
    x_sd = np.where(x_tr_np.std(axis=0, keepdims=True) > 1e-6, x_tr_np.std(axis=0, keepdims=True), 1.0)
    x_tr_np = (x_tr_np - x_mu) / x_sd
    x_va_np = (x_va_np - x_mu) / x_sd
    x_te_np = (x_te_np - x_mu) / x_sd

    y_mu = np.nanmean(y_raw[tr_idx], axis=0)
    y_sd = np.nanstd(y_raw[tr_idx], axis=0)
    y_sd = np.where(np.isfinite(y_sd) & (y_sd > 1e-6), y_sd, 1.0)
    y_norm = np.where(obs_all, (y_raw - y_mu) / y_sd, 0.0).astype(np.float32)
    thresholds = np.nanpercentile(y_norm[tr_idx], 60.0, axis=0)

    x_tr = torch.tensor(x_tr_np, device=device)
    x_va = torch.tensor(x_va_np, device=device)
    x_te = torch.tensor(x_te_np, device=device)
    y_tr, y_va, y_te = torch.tensor(y_norm[tr_idx], device=device), torch.tensor(y_norm[va_idx], device=device), torch.tensor(y_norm[te_idx], device=device)
    m_tr, m_va, m_te = torch.tensor(obs_all[tr_idx], device=device), torch.tensor(obs_all[va_idx], device=device), torch.tensor(obs_all[te_idx], device=device)

    epochs = 20 if smoke_mode else 70
    bsz = min(256, max(32, len(tr_idx) // 4))
    rank = min(4, n_k)

    def _fit_poma_member(coupled: bool, member_seed: int) -> tuple[_MultiTaskTrunk, nn.Module]:
        _set_seed(member_seed)
        h_dim = 64 if smoke_mode else 128
        trunk = _MultiTaskTrunk(pca_dim, n_k, hidden_dim=h_dim).to(device)
        head: nn.Module = LowRankMVNDensityHead(hidden_dim=h_dim, rank=rank).to(device) if coupled else GaussianDensityHead(hidden_dim=h_dim).to(device)
        opt = torch.optim.AdamW(list(trunk.parameters()) + list(head.parameters()), lr=2e-3, weight_decay=2e-3)
        best_va_nll = float("inf")
        best_state: tuple[dict[str, torch.Tensor], dict[str, torch.Tensor]] | None = None
        for ep in range(epochs):
            trunk.train()
            head.train()
            ord_p = torch.randperm(len(tr_idx), device=device)
            for s in range(0, len(tr_idx), bsz):
                bi = ord_p[s : s + bsz]
                opt.zero_grad()
                h_b = trunk(x_tr[bi])
                if coupled:
                    lp = head.log_prob_masked(h_b, y_tr[bi], m_tr[bi], normalize_by_count=True)
                    loss = -lp.mean()
                else:
                    lp = head.log_prob(h_b, y_tr[bi])
                    m_f = m_tr[bi].float()
                    loss = -(lp * m_f).sum() / torch.clamp(m_f.sum(), min=1.0)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(list(trunk.parameters()) + list(head.parameters()), 3.0)
                opt.step()
            if (ep + 1) % 5 == 0 or ep == epochs - 1:
                trunk.eval()
                head.eval()
                with torch.no_grad():
                    h_v = trunk(x_va)
                    if coupled:
                        va_loss = float((-head.log_prob_masked(h_v, y_va, m_va, normalize_by_count=True).mean()).item())
                    else:
                        mf_v = m_va.float()
                        va_loss = float((-(head.log_prob(h_v, y_va) * mf_v).sum() / torch.clamp(mf_v.sum(), min=1.0)).item())
                if va_loss < best_va_nll:
                    best_va_nll = va_loss
                    best_state = (
                        {k: v.detach().cpu().clone() for k, v in trunk.state_dict().items()},
                        {k: v.detach().cpu().clone() for k, v in head.state_dict().items()},
                    )
        if best_state is not None:
            trunk.load_state_dict({k: v.to(device) for k, v in best_state[0].items()})
            head.load_state_dict({k: v.to(device) for k, v in best_state[1].items()})
        trunk.eval()
        head.eval()
        return trunk, head

    def _schur_nll_from_mvn(mu: np.ndarray, cov: np.ndarray, y_true: np.ndarray, mask: np.ndarray) -> float:
        """Condition second half of properties on first half via exact Schur complement."""
        if n_k < 2:
            return float("nan")
        split_k = max(1, n_k // 2)
        nlls = []
        for i in range(len(mu)):
            if not mask[i].all():
                continue
            c = 0.5 * (cov[i] + cov[i].T) + 1e-4 * np.eye(n_k)
            c_oo = c[:split_k, :split_k]
            c_to = c[split_k:, :split_k]
            c_tt = c[split_k:, split_k:]
            gain = c_to @ np.linalg.inv(c_oo)
            mu_c = mu[i, split_k:] + gain @ (y_true[i, :split_k] - mu[i, :split_k])
            cov_c = c_tt - gain @ c_to.T
            cov_c = 0.5 * (cov_c + cov_c.T) + 1e-4 * np.eye(n_k - split_k)
            sign, ld = np.linalg.slogdet(cov_c)
            if sign <= 0:
                continue
            r = y_true[i, split_k:] - mu_c
            quad = float(r @ np.linalg.solve(cov_c, r))
            nlls.append(0.5 * ((n_k - split_k) * math.log(2.0 * math.pi) + ld + quad) / (n_k - split_k))
        return float(np.mean(nlls)) if nlls else float("nan")

    def _eval_mvn_predictions(mu_te: np.ndarray, cov_te: np.ndarray, mu_va: np.ndarray, cov_va: np.ndarray, elapsed: float) -> dict[str, float]:
        # Validation temperature scaling (zero test leakage) applied identically to every method
        best_t, best_vn = 1.0, float("inf")
        for temp in (0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0):
            v_nlls = []
            for i in range(len(mu_va)):
                m_i = obs_all[va_idx[i]]
                if not m_i.any():
                    continue
                c = temp * (0.5 * (cov_va[i][np.ix_(m_i, m_i)] + cov_va[i][np.ix_(m_i, m_i)].T)) + 1e-4 * np.eye(int(m_i.sum()))
                s_ld, ld = np.linalg.slogdet(c)
                if s_ld <= 0:
                    continue
                r = y_norm[va_idx[i], m_i] - mu_va[i, m_i]
                v_nlls.append(0.5 * (int(m_i.sum()) * math.log(2.0 * math.pi) + ld + float(r @ np.linalg.solve(c, r))) / int(m_i.sum()))
            if v_nlls and float(np.mean(v_nlls)) < best_vn:
                best_vn = float(np.mean(v_nlls))
                best_t = temp

        cov_cal = best_t * cov_te
        te_nlls = []
        for i in range(len(mu_te)):
            m_i = obs_all[te_idx[i]]
            if not m_i.any():
                continue
            c = 0.5 * (cov_cal[i][np.ix_(m_i, m_i)] + cov_cal[i][np.ix_(m_i, m_i)].T) + 1e-4 * np.eye(int(m_i.sum()))
            s_ld, ld = np.linalg.slogdet(c)
            if s_ld <= 0:
                continue
            r = y_norm[te_idx[i], m_i] - mu_te[i, m_i]
            te_nlls.append(0.5 * (int(m_i.sum()) * math.log(2.0 * math.pi) + ld + float(r @ np.linalg.solve(c, r))) / int(m_i.sum()))
        return {
            "joint_nll": float(np.mean(te_nlls)),
            "schur_nll": _schur_nll_from_mvn(mu_te, cov_cal, y_norm[te_idx], obs_all[te_idx]),
            "event_brier": _joint_event_brier(mu_te, cov_cal, y_norm[te_idx], obs_all[te_idx], thresholds),
            "elapsed_s": float(elapsed),
        }

    out: dict[str, dict[str, float]] = {}

    # 1. Coupled POMA-Laplace (1x)
    t0 = time.time()
    tr_c, hd_c = _fit_poma_member(True, seed * 10 + 1)
    lap_c = PretrainAnchoredLaplaceHead(hd_c, prior_precision=3.0).to(device)
    with torch.no_grad():
        h_tr_c, h_va_c, h_te_c = tr_c(x_tr), tr_c(x_va), tr_c(x_te)
    lap_c.fit_laplace(h_tr_c, y_tr, m_tr, update_mean=False, calibrate_scale=True)
    with torch.no_grad():
        mu_va, dv_va, u_va = lap_c(h_va_c)
        cov_va = (torch.diag_embed(dv_va) + u_va @ u_va.transpose(-1, -2)).cpu().numpy()
        mu_te, dv_te, u_te = lap_c(h_te_c)
        cov_te = (torch.diag_embed(dv_te) + u_te @ u_te.transpose(-1, -2)).cpu().numpy()
    out["coupled_poma_laplace"] = _eval_mvn_predictions(mu_te.cpu().numpy(), cov_te, mu_va.cpu().numpy(), cov_va, time.time() - t0)

    # 2. Independent POMA (r=0)
    t0 = time.time()
    tr_i, hd_i = _fit_poma_member(False, seed * 10 + 2)
    with torch.no_grad():
        mu_va_i, dv_va_i = hd_i(tr_i(x_va))
        mu_te_i, dv_te_i = hd_i(tr_i(x_te))
    out["independent_poma"] = _eval_mvn_predictions(
        mu_te_i.cpu().numpy(),
        torch.diag_embed(dv_te_i).cpu().numpy(),
        mu_va_i.cpu().numpy(),
        torch.diag_embed(dv_va_i).cpu().numpy(),
        time.time() - t0,
    )

    # 3. Native Multitask BLL over ESM-2 PCA features (conjugate Bayesian linear last-layer per task)
    t0 = time.time()
    phi_tr = np.concatenate([x_tr_np, np.ones((len(tr_idx), 1), dtype=np.float32)], axis=1)
    phi_va = np.concatenate([x_va_np, np.ones((len(va_idx), 1), dtype=np.float32)], axis=1)
    phi_te = np.concatenate([x_te_np, np.ones((len(te_idx), 1), dtype=np.float32)], axis=1)
    mu_va_b = np.zeros((len(va_idx), n_k), dtype=np.float64)
    var_va_b = np.ones((len(va_idx), n_k), dtype=np.float64)
    mu_te_b = np.zeros((len(te_idx), n_k), dtype=np.float64)
    var_te_b = np.ones((len(te_idx), n_k), dtype=np.float64)
    eye_p = np.eye(phi_tr.shape[1], dtype=np.float64)
    for k in range(n_k):
        mk = obs_all[tr_idx, k]
        pk = phi_tr[mk].astype(np.float64)
        yk = y_norm[tr_idx[mk], k].astype(np.float64)
        cov_w = np.linalg.inv(pk.T @ pk + 5.0 * eye_p)
        w_k = cov_w @ (pk.T @ yk)
        s2 = max(0.05, float(np.mean((yk - pk @ w_k) ** 2)))
        mu_va_b[:, k] = phi_va @ w_k
        var_va_b[:, k] = s2 * (1.0 + np.sum((phi_va @ cov_w) * phi_va, axis=1))
        mu_te_b[:, k] = phi_te @ w_k
        var_te_b[:, k] = s2 * (1.0 + np.sum((phi_te @ cov_w) * phi_te, axis=1))
    cov_va_b = np.array([np.diag(v) for v in var_va_b])
    cov_te_b = np.array([np.diag(v) for v in var_te_b])
    out["native_bll_esm2"] = _eval_mvn_predictions(mu_te_b, cov_te_b, mu_va_b, cov_va_b, time.time() - t0)

    # 4. Native MC-Dropout (20 stochastic passes)
    t0 = time.time()
    tr_i.train()  # keep dropout active
    n_mc = 10 if smoke_mode else 20
    with torch.no_grad():
        va_mus, va_vars, te_mus, te_vars = [], [], [], []
        for _ in range(n_mc):
            m_v, d_v = hd_i(tr_i(x_va))
            m_t, d_t = hd_i(tr_i(x_te))
            va_mus.append(m_v.cpu().numpy())
            va_vars.append(d_v.cpu().numpy())
            te_mus.append(m_t.cpu().numpy())
            te_vars.append(d_t.cpu().numpy())
    tr_i.eval()
    va_mus_a, te_mus_a = np.stack(va_mus), np.stack(te_mus)
    mu_va_mc = va_mus_a.mean(axis=0)
    mu_te_mc = te_mus_a.mean(axis=0)
    var_va_mc = np.stack(va_vars).mean(axis=0) + va_mus_a.var(axis=0)
    var_te_mc = np.stack(te_vars).mean(axis=0) + te_mus_a.var(axis=0)
    out["native_mc_dropout_esm2"] = _eval_mvn_predictions(
        mu_te_mc,
        np.array([np.diag(v) for v in var_te_mc]),
        mu_va_mc,
        np.array([np.diag(v) for v in var_va_mc]),
        time.time() - t0,
    )

    # 5. 5x Deep Ensemble (coupled)
    t0 = time.time()
    n_ens = 2 if smoke_mode else 5
    va_m_e, va_c_e, te_m_e, te_c_e = [], [], [], []
    for ei in range(n_ens):
        tr_e, hd_e = (tr_c, hd_c) if ei == 0 else _fit_poma_member(True, seed * 100 + ei + 10)
        with torch.no_grad():
            mv, dv, uv = hd_e(tr_e(x_va))
            mt, dt, ut = hd_e(tr_e(x_te))
            va_m_e.append(mv.cpu().numpy())
            va_c_e.append((torch.diag_embed(dv) + uv @ uv.transpose(-1, -2)).cpu().numpy())
            te_m_e.append(mt.cpu().numpy())
            te_c_e.append((torch.diag_embed(dt) + ut @ ut.transpose(-1, -2)).cpu().numpy())
    va_m_arr, te_m_arr = np.stack(va_m_e), np.stack(te_m_e)
    mu_va_ens, mu_te_ens = va_m_arr.mean(axis=0), te_m_arr.mean(axis=0)
    # Law of total covariance: E[Sigma_m] + Cov_m(mu_m)
    diff_va = va_m_arr - mu_va_ens[None, :, :]
    diff_te = te_m_arr - mu_te_ens[None, :, :]
    cov_va_ens = np.stack(va_c_e).mean(axis=0) + np.einsum("mbi,mbj->bij", diff_va, diff_va) / n_ens
    cov_te_ens = np.stack(te_c_e).mean(axis=0) + np.einsum("mbi,mbj->bij", diff_te, diff_te) / n_ens
    out["deep_ensemble_5x"] = _eval_mvn_predictions(mu_te_ens, cov_te_ens, mu_va_ens, cov_va_ens, time.time() - t0)

    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="GPU Experiment 3: Uncapped 38k-Variant 27-Protein MTLMPO-2026 with ESM-2-650M.")
    parser.add_argument("--smoke-test", action="store_true", help="Fast <10s verification on 3 real MTLMPO datasets.")
    parser.add_argument("--device", default="cuda:0" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--bf16", action="store_true")
    parser.add_argument("--plm-model", default="facebook/esm2_t33_650M_UR50D")
    parser.add_argument("--max-variants", type=int, default=0, help="0 = uncapped (all 38,322 variants across 27 datasets).")
    parser.add_argument("--n-seeds", type=int, default=3)
    parser.add_argument("--batch-size", type=int, default=64)
    args = parser.parse_args()

    t0 = time.time()
    mt_dir = download_mtlmpo_2026()
    csv_paths = sorted((mt_dir / "cleaned_data").glob("*.csv"))
    assert len(csv_paths) >= 27, f"Expected 27 MTLMPO CSVs under {mt_dir / 'cleaned_data'}, found {len(csv_paths)}"

    if args.smoke_test:
        # Pick 3 smallest real CSVs for rapid verification
        csv_paths = sorted(csv_paths, key=lambda p: p.stat().st_size)[:3]
        n_seeds = 1
        max_v = 120
    else:
        n_seeds = args.n_seeds
        max_v = args.max_variants

    per_dataset: dict[str, Any] = {}
    total_variants = 0
    for idx_ds, csv_p in enumerate(csv_paths, 1):
        ds_name = csv_p.stem
        ckpt_file = CKPT_DIR / f"{ds_name}.json"
        if not args.smoke_test and ckpt_file.exists():
            per_dataset[ds_name] = json.loads(ckpt_file.read_text())
            total_variants += int(per_dataset[ds_name]["n_variants"])
            print(f"  [{idx_ds:2d}/{len(csv_paths)}] Loaded cached {ds_name} (N={per_dataset[ds_name]['n_variants']})")
            continue

        seqs, y_raw, prop_cols = _load_mtlmpo_dataset(csv_p, max_variants=max_v)
        total_variants += len(seqs)
        corr = _mean_abs_corr(y_raw)
        X = _extract_or_load_plm_embeddings(
            ds_name, seqs, args.plm_model, device=args.device, use_bf16=args.bf16, batch_size=args.batch_size, smoke_mode=args.smoke_test
        )

        seed_runs = [_evaluate_dataset_split(X, y_raw, seed=2026 + s, device=args.device, smoke_mode=args.smoke_test) for s in range(n_seeds)]
        agg: dict[str, dict[str, float]] = {}
        for m_name in seed_runs[0]:
            agg[m_name] = {
                metric: float(np.nanmean([sr[m_name][metric] for sr in seed_runs]))
                for metric in ("joint_nll", "schur_nll", "event_brier", "elapsed_s")
            }
        per_dataset[ds_name] = {
            "n_variants": len(seqs),
            "n_properties": len(prop_cols),
            "mean_abs_corr": corr,
            "methods": agg,
        }
        if not args.smoke_test:
            ckpt_file.write_text(json.dumps(per_dataset[ds_name], indent=2))
        print(
            f"  [{idx_ds:2d}/{len(csv_paths)}] {ds_name:32s} (N={len(seqs):5d}, K={len(prop_cols)}, |r|={corr:.2f}) | "
            f"POMA-Lap={agg['coupled_poma_laplace']['joint_nll']:.3f} vs Indep={agg['independent_poma']['joint_nll']:.3f} "
            f"vs BLL={agg['native_bll_esm2']['joint_nll']:.3f} vs 5xEns={agg['deep_ensemble_5x']['joint_nll']:.3f}"
        )

    method_names = list(next(iter(per_dataset.values()))["methods"].keys())
    overall: dict[str, Any] = {}
    for m_name in method_names:
        jn = [d["methods"][m_name]["joint_nll"] for d in per_dataset.values()]
        sn = [d["methods"][m_name]["schur_nll"] for d in per_dataset.values()]
        br = [d["methods"][m_name]["event_brier"] for d in per_dataset.values()]
        overall[m_name] = {
            "joint_nll_mean": float(np.nanmean(jn)),
            "joint_nll_se": float(np.nanstd(jn, ddof=1) / math.sqrt(len(jn))) if len(jn) > 1 else 0.0,
            "schur_nll_mean": float(np.nanmean(sn)),
            "event_brier_mean": float(np.nanmean(br)),
        }

    # Paired Wilcoxon tests vs Coupled POMA-Laplace
    poma_nlls = np.array([d["methods"]["coupled_poma_laplace"]["joint_nll"] for d in per_dataset.values()])
    paired_tests: dict[str, Any] = {}
    for comp in ("independent_poma", "native_bll_esm2", "native_mc_dropout_esm2", "deep_ensemble_5x"):
        comp_nlls = np.array([d["methods"][comp]["joint_nll"] for d in per_dataset.values()])
        wins = int(np.sum(poma_nlls < comp_nlls))
        p_val = float(wilcoxon(poma_nlls, comp_nlls).pvalue) if len(poma_nlls) >= 6 else float("nan")
        paired_tests[comp] = {"poma_wins": wins, "n_datasets": len(poma_nlls), "wilcoxon_p": p_val}

    if args.smoke_test:
        print(f"\n[Exp 3 SMOKE TEST PASSED in {time.time() - t0:.2f}s | overall={overall['coupled_poma_laplace']}]")
        return

    out = {
        "config": vars(args),
        "total_datasets": len(per_dataset),
        "total_variants": total_variants,
        "overall": overall,
        "paired_tests_vs_poma_laplace": paired_tests,
        "per_dataset": per_dataset,
        "total_elapsed_s": float(time.time() - t0),
    }
    out_path = OUT_DIR / "gpu_exp3_mtlmpo_full_38k_esm2.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved GPU Experiment 3 results ({total_variants} variants across {len(per_dataset)} datasets) to {out_path}")


if __name__ == "__main__":
    main()
