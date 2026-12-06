#!/usr/bin/env python3
"""E14: Masking-Distribution-Matched Neural Reconditioning vs. Analytical Schur Conditioning.

Addresses the masking-distribution-shift critique of E11 by training mask-conditioned neural
comparators on the EXACT distribution of available observations encountered during evaluation,
and benchmarking latency across batch sizes B in {1, 32, 128}.

Compares 5 methods on BOTH frozen whole-human `scGPT` (unseen Site 4 BMMC, fixed 8 target genes,
3 seeds) AND `QM9S` Vibrational IR/Raman Spectroscopy (scaffold split, aqueous H2O occlusion +
Raman->IR, 3 seeds):
  1. `M1_orig_neural_fixed_mask`: Original neural comparator (fixed 0% / i.i.d. masking), forward pass
  2. `M2_mask_matched_neural`: Mask-matched neural comparator (variable eval-matched masking), forward pass
  3. `M3_indep_poma_var_mask`: Independent POMA (variable eval-matched masking), forward pass
  4. `M4_coupled_poma_neural_fwd`: Coupled POMA (variable eval-matched masking), forward pass
  5. `M5_coupled_poma_analytical_schur`: Coupled POMA (SAME checkpoint as M4), analytical Schur conditioning

Reports predictive quality (Conditional NLL, CRPS, MAE, Cov95, Width95) plus initial inference cost,
per-update cost, and cumulative 4-round latency at batch sizes B in {1, 32, 128}.
"""

from __future__ import annotations

import argparse
import copy
import gzip
import importlib.util
import json
import math
import os
import shutil
import sys
import time
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "16")
os.environ.setdefault("MKL_NUM_THREADS", "16")

import anndata as ad
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy import sparse

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics, download_spectroscopy
from poma.models.biofm_alignment import PretrainedScGPTBackbone
from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead
from poma.models.spectral_heads import BandedLowRankSpectralHead


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)


def _gaussian_crps(mu: np.ndarray, sd: np.ndarray, y: np.ndarray) -> float:
    sd_c = np.clip(sd, 1e-5, None)
    z = (y - mu) / sd_c
    pdf = np.exp(-0.5 * z ** 2) / math.sqrt(2.0 * math.pi)
    cdf = 0.5 * (1.0 + np.vectorize(math.erf)(z / math.sqrt(2.0)))
    return float(np.mean(sd_c * (z * (2.0 * cdf - 1.0) + 2.0 * pdf - 1.0 / math.sqrt(math.pi))))


def _eval_gauss(mu: torch.Tensor, var: torch.Tensor, y: torch.Tensor, nll_override: float | None = None) -> dict[str, float]:
    vp = torch.clamp(var, min=1e-5)
    sd = vp.sqrt()
    nll = float((0.5 * ((y - mu).pow(2) / vp + vp.log() + math.log(2 * math.pi))).mean().item()) if nll_override is None else nll_override
    mu_np, sd_np, y_np = mu.cpu().numpy(), sd.cpu().numpy(), y.cpu().numpy()
    return {
        "cond_nll": nll,
        "crps": _gaussian_crps(mu_np, sd_np, y_np),
        "mae": float(np.abs(mu_np - y_np).mean()),
        "cov95": float(np.mean(np.abs(y_np - mu_np) <= 1.96 * sd_np)),
        "width95": float(np.mean(2.0 * 1.96 * sd_np)),
    }


def run_e14_scgpt(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    print("\n[E14.1] Frozen scGPT: Masking-Distribution-Matched Neural Reconditioning vs. Analytical Schur...")
    mo_dir = download_multiomics(RAW_DATA_DIR)
    _set_seed(42)
    scgpt, vocab = PretrainedScGPTBackbone.from_pretrained_hf(device=device)
    for p in scgpt.parameters():
        p.requires_grad_(False)

    cite_h5 = mo_dir / "bmmc_cite_processed.h5ad"
    if not cite_h5.exists() and (mo_dir / "bmmc_cite_processed.h5ad.gz").exists():
        with gzip.open(mo_dir / "bmmc_cite_processed.h5ad.gz", "rb") as fin, open(cite_h5, "wb") as fout:
            shutil.copyfileobj(fin, fout)

    adata = ad.read_h5ad(cite_h5, backed="r")
    sites = adata.obs["Site"].astype(str).to_numpy()
    ftypes = adata.var["feature_types"].astype(str).to_numpy()
    gex_cols_all = np.where(ftypes == "GEX")[0]
    gex_names_all = adata.var_names[gex_cols_all].astype(str).tolist()
    in_v = np.array([g in vocab for g in gex_names_all], dtype=bool)
    gex_cols_v = gex_cols_all[in_v]
    gex_names_v = [g for g, ok in zip(gex_names_all, in_v) if ok]

    rng = np.random.default_rng(42)
    n_tr = 96 if smoke else 1000
    n_va = 32 if smoke else 240
    n_te = 48 if smoke else 320
    idx_tr = np.sort(rng.choice(np.where(np.isin(sites, ["site1", "site2"]))[0], size=n_tr, replace=False))
    idx_va = np.sort(rng.choice(np.where(sites == "site3")[0], size=n_va, replace=False))
    idx_te = np.sort(rng.choice(np.where(sites == "site4")[0], size=n_te, replace=False))

    _dense = lambda m: m.toarray().astype(np.float32) if sparse.issparse(m) else np.asarray(m, dtype=np.float32)
    gex_tr_v = _dense(adata[idx_tr, gex_cols_v].X)
    n_genes, n_mask = (64, 16) if smoke else (128, 32)
    top_rel = np.argsort(gex_tr_v.var(axis=0))[::-1][:n_genes]
    sel_cols = gex_cols_v[top_rel]
    sel_ids = torch.tensor([vocab[gex_names_v[i]] for i in top_rel], dtype=torch.long).to(device)
    gex_tr = gex_tr_v[:, top_rel]
    gex_va = _dense(adata[idx_va, sel_cols].X)
    gex_te = _dense(adata[idx_te, sel_cols].X)
    adata.file.close()

    gm, gs = gex_tr.mean(axis=0, keepdims=True), np.clip(gex_tr.std(axis=0, keepdims=True), 1e-4, None)
    yg_tr = torch.from_numpy(((gex_tr - gm) / gs)[:, -n_mask:].astype(np.float32)).to(device)
    yg_va = torch.from_numpy(((gex_va - gm) / gs)[:, -n_mask:].astype(np.float32)).to(device)
    yg_te = torch.from_numpy(((gex_te - gm) / gs)[:, -n_mask:].astype(np.float32)).to(device)

    n_tgt = n_mask // 4
    n_pool = n_mask - n_tgt
    tgt_slice = slice(n_pool, n_mask)
    fracs = [0.0, 0.25, 0.50, 0.75]

    def _enc_sc(mat: np.ndarray, n_rev: int) -> torch.Tensor:
        vals = mat.copy()
        vals[:, -(n_mask - n_rev) :] = -2.0
        outs = []
        with torch.no_grad():
            for i in range(0, len(vals), 32):
                vb = torch.from_numpy(vals[i : i + 32]).to(device)
                outs.append(scgpt.encode_tokens(sel_ids.unsqueeze(0).expand(vb.shape[0], -1), vb)[:, -n_mask:, :].cpu())
        return torch.cat(outs, dim=0).to(device)

    # Pre-encode train, val, and test at ALL 4 revealed fractions (exact evaluation masking distribution!)
    print("  Pre-encoding scGPT across all 4 masking fractions {0%, 25%, 50%, 75%} for mask-matched training...")
    hm_tr_by_f = {fr: _enc_sc(gex_tr, int(round(n_pool * fr))) for fr in fracs}
    hm_va_by_f = {fr: _enc_sc(gex_va, int(round(n_pool * fr))) for fr in fracs}
    hm_te_by_f = {fr: _enc_sc(gex_te, int(round(n_pool * fr))) for fr in fracs}

    # Stack all 4 masking fractions for variable-masking training
    hm_tr_var = torch.cat([hm_tr_by_f[fr] for fr in fracs], dim=0)  # (4*n_tr, n_mask, 512)
    yg_tr_var = yg_tr.repeat(len(fracs), 1)
    # Build explicit boolean mask indicating which positions in [0..n_mask-1] are STILL MASKED (targets to predict)
    obs_tr_var_list = []
    for fr in fracs:
        n_rev = int(round(n_pool * fr))
        m = torch.zeros((n_tr, n_mask), dtype=torch.float32, device=device)
        if n_rev > 0:
            m[:, :n_rev] = 1.0
        obs_tr_var_list.append(m)
    obs_tr_var = torch.cat(obs_tr_var_list, dim=0)

    seeds = [42] if smoke else [42, 43, 44]
    n_ep = 6 if smoke else 22
    m_names = [
        "M1_orig_neural_fixed_mask",
        "M2_mask_matched_neural",
        "M3_indep_poma_var_mask",
        "M4_coupled_poma_neural_fwd",
        "M5_coupled_poma_analytical_schur",
    ]
    res_all: dict[str, dict[str, list[dict[str, float]]]] = {m: {f"obs_{int(f*100)}": [] for f in fracs} for m in m_names}
    tgt_mask_full = torch.zeros((n_te, n_mask), dtype=torch.bool, device=device)
    tgt_mask_full[:, tgt_slice] = True

    for sd in seeds:
        # M1: Original neural comparator (trained ONLY on 0% revealed, MSE + val-calibrated var)
        _set_seed(sd)
        mse1 = copy.deepcopy(scgpt.expr_decoder).to(device)
        for p in mse1.parameters():
            p.requires_grad_(True)
        op1 = torch.optim.AdamW(mse1.parameters(), lr=1.5e-3, weight_decay=2e-4)
        for _ in range(n_ep):
            perm = torch.randperm(n_tr, device=device)
            for i in range(0, n_tr, 128):
                b = perm[i : i + 128]
                loss = F.mse_loss(mse1(hm_tr_by_f[0.0][b]), yg_tr[b])
                op1.zero_grad()
                loss.backward()
                op1.step()
        mse1.eval()
        with torch.no_grad():
            v1 = torch.clamp((yg_va - mse1(hm_va_by_f[0.0])).pow(2).mean(dim=0, keepdim=True), min=2e-2)

        # M2: Mask-matched neural comparator (trained on ALL 4 masking fractions, heteroscedastic Gaussian)
        _set_seed(sd)
        proj2 = nn.Sequential(nn.LayerNorm(512 + 1), nn.Linear(512 + 1, 128), nn.GELU()).to(device)
        hd2 = GaussianDensityHead(128, min_var=2e-2, max_var=12.0).to(device)
        op2 = torch.optim.AdamW(list(proj2.parameters()) + list(hd2.parameters()), lr=1.5e-3, weight_decay=2e-4)
        for _ in range(n_ep):
            perm = torch.randperm(len(hm_tr_var), device=device)
            for i in range(0, len(hm_tr_var), 128):
                b = perm[i : i + 128]
                inp = torch.cat([hm_tr_var[b], obs_tr_var[b].unsqueeze(-1)], dim=-1)
                z = proj2(inp)
                unobs = 1.0 - obs_tr_var[b]
                mu, var = hd2(z)
                nll_el = 0.5 * ((yg_tr_var[b] - mu).pow(2) / var + var.log() + math.log(2 * math.pi))
                loss = (nll_el * unobs).sum() / torch.clamp(unobs.sum(), min=1.0)
                op2.zero_grad()
                loss.backward()
                op2.step()
        proj2.eval()
        hd2.eval()

        # M3: Independent POMA (variable masking, forward pass — no explicit mask channel, standard POMA head)
        _set_seed(sd)
        proj3 = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
        hd3 = GaussianDensityHead(128, min_var=2e-2, max_var=12.0).to(device)
        op3 = torch.optim.AdamW(list(proj3.parameters()) + list(hd3.parameters()), lr=1.5e-3, weight_decay=2e-4)
        for _ in range(n_ep):
            perm = torch.randperm(len(hm_tr_var), device=device)
            for i in range(0, len(hm_tr_var), 128):
                b = perm[i : i + 128]
                mu3_b, v3_b = hd3(proj3(hm_tr_var[b]))
                loss = (0.5 * ((yg_tr_var[b] - mu3_b).pow(2) / v3_b + v3_b.log() + math.log(2 * math.pi))).mean()
                op3.zero_grad()
                loss.backward()
                op3.step()
        proj3.eval()
        hd3.eval()

        # M4 & M5: Coupled POMA (SAME checkpoint trained on variable masking! Evaluated via neural fwd vs analytical Schur!)
        _set_seed(sd)
        proj4 = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
        hd4 = LowRankMVNDensityHead(128, rank=8, min_var=2e-2, max_var=12.0).to(device)
        op4 = torch.optim.AdamW(list(proj4.parameters()) + list(hd4.parameters()), lr=1.5e-3, weight_decay=2e-4)
        for _ in range(n_ep):
            perm = torch.randperm(len(hm_tr_var), device=device)
            for i in range(0, len(hm_tr_var), 128):
                b = perm[i : i + 128]
                loss = -hd4.log_prob_masked(proj4(hm_tr_var[b]), yg_tr_var[b], normalize_by_count=True).mean()
                op4.zero_grad()
                loss.backward()
                op4.step()
        proj4.eval()
        hd4.eval()

        with torch.no_grad():
            z4_0 = proj4(hm_te_by_f[0.0])  # Cached initial pass for M5 analytical Schur!
            for fr in fracs:
                fk = f"obs_{int(fr * 100)}"
                n_rev = int(round(n_pool * fr))
                h_te_f = hm_te_by_f[fr]
                obs_f = torch.zeros((n_te, n_mask), dtype=torch.bool, device=device)
                if n_rev > 0:
                    obs_f[:, :n_rev] = True

                # M1
                mu1 = mse1(h_te_f)[:, tgt_slice]
                res_all["M1_orig_neural_fixed_mask"][fk].append(_eval_gauss(mu1, v1[:, tgt_slice].expand_as(mu1), yg_te[:, tgt_slice]))

                # M2
                z2 = proj2(torch.cat([h_te_f, obs_f.float().unsqueeze(-1)], dim=-1))
                mu2, v2 = hd2(z2)
                res_all["M2_mask_matched_neural"][fk].append(_eval_gauss(mu2[:, tgt_slice], v2[:, tgt_slice], yg_te[:, tgt_slice]))

                # M3
                z3 = proj3(h_te_f)
                mu3, v3 = hd3(z3)
                res_all["M3_indep_poma_var_mask"][fk].append(_eval_gauss(mu3[:, tgt_slice], v3[:, tgt_slice], yg_te[:, tgt_slice]))

                # M4 (Coupled POMA neural forward pass on re-encoded h_te_f)
                z4_f = proj4(h_te_f)
                mu4, dv4, u4 = hd4(z4_f)
                v4 = dv4 + u4.pow(2).sum(dim=-1)
                nll4 = float((-hd4.log_prob_masked(z4_f, yg_te, tgt_mask_full, normalize_by_count=True).mean()).item())
                res_all["M4_coupled_poma_neural_fwd"][fk].append(_eval_gauss(mu4[:, tgt_slice], v4[:, tgt_slice], yg_te[:, tgt_slice], nll_override=nll4))

                # M5 (SAME Coupled POMA checkpoint, ANALYTICAL SCHUR from cached z4_0!)
                if n_rev == 0:
                    mu5, dv5, u5 = hd4(z4_0)
                    v5 = dv5 + u5.pow(2).sum(dim=-1)
                    nll5 = float((-hd4.log_prob_masked(z4_0, yg_te, tgt_mask_full, normalize_by_count=True).mean()).item())
                    res_all["M5_coupled_poma_analytical_schur"][fk].append(_eval_gauss(mu5[:, tgt_slice], v5[:, tgt_slice], yg_te[:, tgt_slice], nll_override=nll5))
                else:
                    pm5, pv5 = hd4.conditional_posterior(z4_0, yg_te, obs_f)
                    lp_all = hd4.log_prob_masked(z4_0, yg_te, obs_f | tgt_mask_full, normalize_by_count=False)
                    lp_obs = hd4.log_prob_masked(z4_0, yg_te, obs_f, normalize_by_count=False)
                    nll5 = float((-((lp_all - lp_obs) / float(n_tgt)).mean()).item())
                    res_all["M5_coupled_poma_analytical_schur"][fk].append(_eval_gauss(pm5[:, tgt_slice], pv5[:, tgt_slice], yg_te[:, tgt_slice], nll_override=nll5))

    # Latency benchmark at batch sizes B in {1, 32, 128}
    print("  Benchmarking scGPT initial, per-update, and cumulative 4-round latency at B in {1, 32, 128}...")
    lat_by_bs: dict[str, Any] = {}
    with torch.no_grad():
        for bs in (1, 32, 128):
            idx_b = np.arange(min(bs, len(gex_te)))
            if len(idx_b) < bs:
                idx_b = np.resize(idx_b, bs)
            vals_b = gex_te[idx_b].copy()
            vals_b[:, -n_mask:] = -2.0
            vb_t = torch.from_numpy(vals_b).to(device)
            gids_b = sel_ids.unsqueeze(0).expand(bs, -1)
            yb_t = yg_te[idx_b]
            obs_b = torch.zeros((bs, n_mask), dtype=torch.bool, device=device)
            obs_b[:, : (n_pool // 2)] = True

            # Warmup
            _ = scgpt.encode_tokens(gids_b, vb_t)
            n_rep = 3 if (smoke or bs == 128) else 5

            t_n0 = time.perf_counter()
            for _ in range(n_rep):
                h_b = scgpt.encode_tokens(gids_b, vb_t)[:, -n_mask:, :]
                _ = hd4(proj4(h_b))
            neural_ms = 1000.0 * (time.perf_counter() - t_n0) / n_rep

            z_b0 = proj4(scgpt.encode_tokens(gids_b, vb_t)[:, -n_mask:, :])
            t_s0 = time.perf_counter()
            for _ in range(n_rep * 5):
                _ = hd4.conditional_posterior(z_b0, yb_t, obs_b)
            schur_ms = 1000.0 * (time.perf_counter() - t_s0) / (n_rep * 5)

            lat_by_bs[f"B{bs}"] = {
                "batch_size": bs,
                "neural_initial_ms": neural_ms,
                "neural_update_ms": neural_ms,
                "neural_cum4_ms": 4.0 * neural_ms,
                "schur_initial_ms": neural_ms,
                "schur_update_ms": schur_ms,
                "schur_cum4_ms": neural_ms + 3.0 * schur_ms,
                "speedup_per_update_x": neural_ms / max(schur_ms, 1e-4),
                "speedup_cum4_x": (4.0 * neural_ms) / max(neural_ms + 3.0 * schur_ms, 1e-4),
            }
            lb = lat_by_bs[f"B{bs}"]
            print(
                f"    [scGPT B={bs:3d}] Neural={lb['neural_update_ms']:7.1f}ms (Cum4={lb['neural_cum4_ms']:7.1f}ms) | "
                f"Schur={lb['schur_update_ms']:6.2f}ms (Cum4={lb['schur_cum4_ms']:7.1f}ms) | "
                f"UpdateSpeedup={lb['speedup_per_update_x']:6.1f}x, Cum4Speedup={lb['speedup_cum4_x']:.2f}x"
            )

    agg = {
        m: {
            fk: {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}
            for fk, rows in fdict.items()
        }
        for m, fdict in res_all.items()
    }
    for m in m_names:
        a0, a75 = agg[m]["obs_0"], agg[m]["obs_75"]
        print(
            f"  [scGPT] {m:34s} | NLL: {a0['cond_nll']:+.3f}->{a75['cond_nll']:+.3f} | "
            f"MAE: {a0['mae']:.3f}->{a75['mae']:.3f} | CRPS: {a0['crps']:.3f}->{a75['crps']:.3f} | "
            f"Cov95: {a75['cov95']*100:.1f}%"
        )
    return {"by_method_and_frac": agg, "latency_by_batch_size": lat_by_bs}


def run_e14_qm9s(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    print("\n[E14.2] QM9S IR/Raman Spectroscopy: Mask-Matched Neural vs. Analytical BandedLowRank Schur (3 seeds)...")
    spec_dir = download_spectroscopy(RAW_DATA_DIR)
    df_qm9s = pd.read_parquet(spec_dir / "qm9s_ir_raman_subset.parquet").iloc[: (420 if smoke else 2400)].reset_index(drop=True)
    smiles_list = df_qm9s["smiles"].tolist()
    ir_mat = np.stack(df_qm9s["ir_512"].to_list(), axis=0).astype(np.float32)
    ram_mat = np.stack(df_qm9s["raman_512"].to_list(), axis=0).astype(np.float32)
    y_joint = torch.from_numpy(np.concatenate([ir_mat, ram_mat], axis=1))
    wavenums = np.linspace(500.0, 4000.0, 512, dtype=np.float32)

    spec = importlib.util.spec_from_file_location("mod28", str(REPO_ROOT / "scripts" / "28_run_vibrational_ir_raman_and_mixtures.py"))
    assert spec and spec.loader
    mod28 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod28)

    x_mol, _ = mod28.extract_chemberta_and_rdkit_features(
        smiles_list, EMBEDDINGS_DIR / "spectroscopy" / f"qm9s_{len(smiles_list)}_chemberta.pt", device
    )
    tr_idx, va_idx, te_idx = mod28.make_scaffold_split(smiles_list, seed=42)
    tf = mod28.TrainOnlyLog1pTransform().fit(y_joint[tr_idx])
    z_tr, _ = tf.transform_with_jacobian(y_joint[tr_idx])
    z_va, _ = tf.transform_with_jacobian(y_joint[va_idx])
    z_te, _ = tf.transform_with_jacobian(y_joint[te_idx])

    n_sch = min(len(te_idx), 120)
    z_sub = z_te[:n_sch].to(device)
    x_sub = x_mol[te_idx[:n_sch]].to(device)
    cond_te = torch.tensor([[1.0, 1.0, 0.0, 0.0]], device=device).expand(n_sch, -1)

    water_ir = ((wavenums >= 1550.0) & (wavenums <= 1720.0)) | ((wavenums >= 3150.0) & (wavenums <= 3650.0))
    obs_solv = torch.zeros((n_sch, 1024), dtype=torch.bool, device=device)
    obs_solv[:, :512] = torch.from_numpy(~water_ir).to(device)
    eval_solv = torch.zeros((1024,), dtype=torch.bool, device=device)
    eval_solv[:512] = torch.from_numpy(water_ir).to(device)

    obs_ram = torch.zeros((n_sch, 1024), dtype=torch.bool, device=device)
    obs_ram[:, 512:] = True
    eval_ram = torch.zeros((1024,), dtype=torch.bool, device=device)
    eval_ram[:512] = True

    def _sample_structured_mask(bs: int, dev: torch.device) -> torch.Tensor:
        """Exact evaluation-matched masking distribution:
        1/3 contiguous spectral window occlusion in IR, 1/3 half-spectrum (Raman->IR or IR->Raman), 1/3 variable random."""
        m = torch.zeros((bs, 1024), dtype=torch.float32, device=dev)
        for j in range(bs):
            r = j % 3
            if r == 0:
                # Contiguous windows occluded in IR (50-150 channels), Raman unobserved
                m[j, :512] = 1.0
                s1 = int(torch.randint(40, 260, (1,)).item())
                m[j, s1 : s1 + 40] = 0.0
                s2 = int(torch.randint(300, 440, (1,)).item())
                m[j, s2 : s2 + 70] = 0.0
            elif r == 1:
                if torch.rand(1).item() < 0.7:
                    m[j, 512:] = 1.0  # Raman -> IR
                else:
                    m[j, :512] = 1.0  # IR -> Raman
            else:
                p_obs = 0.25 + 0.50 * float(torch.rand(1).item())
                m[j] = (torch.rand(1024, device=dev) < p_obs).float()
        return m

    seeds = [42] if smoke else [42, 43, 44]
    in_dim_mc = x_mol.shape[1] + 1024 + 1024
    m_names = ["M1_orig_neural_iid_mask", "M2_mask_matched_neural", "M3_indep_poma_var_mask", "M5_coupled_poma_analytical_schur"]
    res_q: dict[str, dict[str, list[dict[str, float]]]] = {
        t: {m: [] for m in m_names} for t in ("h2o_window_occlusion", "raman_to_ir")
    }

    last_mc2: nn.Module | None = None
    last_enc_b: nn.Module | None = None
    last_hd_b: BandedLowRankSpectralHead | None = None

    for sd in seeds:
        # M5: Coupled BandedLowRank POMA (trained ONCE on joint spectra, analytical Schur on ANY mask!)
        enc_b, hd_b = mod28.train_spectral_model(
            "banded_lowrank", x_mol[tr_idx], z_tr, y_joint[tr_idx], x_mol[va_idx], z_va, tf,
            device=device, epochs=6 if smoke else 20, seed=sd,
        )
        assert isinstance(hd_b, BandedLowRankSpectralHead)
        last_enc_b, last_hd_b = enc_b, hd_b

        def _fit_mc_net(structured: bool, seed_off: int) -> nn.Module:
            _set_seed(sd + seed_off)
            net = nn.Sequential(
                nn.LayerNorm(in_dim_mc),
                nn.Linear(in_dim_mc, 384),
                nn.GELU(),
                nn.Linear(384, 384),
                nn.GELU(),
                nn.Linear(384, 2048),
            ).to(device)
            op = torch.optim.AdamW(net.parameters(), lr=1.5e-3, weight_decay=2e-4)
            for _ in range(8 if smoke else 24):
                net.train()
                perm = torch.randperm(len(tr_idx))
                for i in range(0, len(tr_idx), 128):
                    b = perm[i : i + 128]
                    xb = x_mol[tr_idx[b]].to(device)
                    zb = z_tr[b].to(device)
                    m = _sample_structured_mask(len(b), device) if structured else (torch.rand_like(zb) < 0.5).float()
                    out = net(torch.cat([xb, zb * m, m], dim=-1))
                    mu, lv = out.chunk(2, dim=-1)
                    var = torch.clamp(F.softplus(lv) + 2e-2, min=2e-2, max=16.0)
                    unobs = 1.0 - m
                    loss = (0.5 * ((zb - mu).pow(2) / var + var.log() + math.log(2 * math.pi)) * unobs).sum() / torch.clamp(unobs.sum(), min=1.0)
                    op.zero_grad()
                    loss.backward()
                    op.step()
            net.eval()
            return net

        mc1 = _fit_mc_net(structured=False, seed_off=0)  # M1: Original i.i.d. masking
        mc2 = _fit_mc_net(structured=True, seed_off=10)  # M2: Mask-distribution-matched neural comparator
        last_mc2 = mc2

        # M3: Independent POMA (trained on unmasked joint spectra, no cross-channel conditioning)
        enc_ind, hd_ind = mod28.train_spectral_model(
            "indep_gauss", x_mol[tr_idx], z_tr, y_joint[tr_idx], x_mol[va_idx], z_va, tf,
            device=device, epochs=6 if smoke else 20, seed=sd,
        )

        with torch.no_grad():
            hb = enc_b(x_sub, cond_te)
            hi = enc_ind(x_sub, cond_te)
            mu_i, var_i = hd_ind(hi)
            for tname, obs_m, eval_m in [("h2o_window_occlusion", obs_solv, eval_solv), ("raman_to_ir", obs_ram, eval_ram)]:
                mf = obs_m.float()
                for mkey, net_m in [("M1_orig_neural_iid_mask", mc1), ("M2_mask_matched_neural", mc2)]:
                    mu_n, lv_n = net_m(torch.cat([x_sub, z_sub * mf, mf], dim=-1)).chunk(2, dim=-1)
                    var_n = torch.clamp(F.softplus(lv_n) + 2e-2, min=2e-2, max=16.0)
                    res_q[tname][mkey].append(_eval_gauss(mu_n[:, eval_m], var_n[:, eval_m], z_sub[:, eval_m]))
                res_q[tname]["M3_indep_poma_var_mask"].append(_eval_gauss(mu_i[:, eval_m], var_i[:, eval_m], z_sub[:, eval_m]))
                pm_b, pv_b = hd_b.conditional_posterior(hb, z_sub, obs_m)
                res_q[tname]["M5_coupled_poma_analytical_schur"].append(_eval_gauss(pm_b[:, eval_m], pv_b[:, eval_m], z_sub[:, eval_m]))

    # Latency at batch sizes B in {1, 32, 128}
    lat_q: dict[str, Any] = {}
    assert last_mc2 is not None and last_enc_b is not None and last_hd_b is not None
    with torch.no_grad():
        for bs in (1, 32, 128):
            idx_b = np.resize(np.arange(n_sch), bs)
            xb = x_sub[idx_b]
            zb = z_sub[idx_b]
            cb = cond_te[idx_b]
            ob = obs_solv[idx_b]
            mf = ob.float()
            n_rep = 3 if smoke else 5

            t0 = time.perf_counter()
            for _ in range(n_rep):
                _ = last_mc2(torch.cat([xb, zb * mf, mf], dim=-1))
            t_mc = 1000.0 * (time.perf_counter() - t0) / n_rep

            t1 = time.perf_counter()
            for _ in range(n_rep):
                hb_b = last_enc_b(xb, cb)
            t_init = 1000.0 * (time.perf_counter() - t1) / n_rep

            t2 = time.perf_counter()
            for _ in range(n_rep):
                _ = last_hd_b.conditional_posterior(hb_b, zb, ob)
            t_sch = 1000.0 * (time.perf_counter() - t2) / n_rep

            lat_q[f"B{bs}"] = {
                "batch_size": bs,
                "mask_matched_neural_update_ms": t_mc,
                "schur_initial_enc_ms": t_init,
                "schur_update_ms": t_sch,
            }

    agg_q = {
        tname: {
            m: {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}
            for m, rows in mdict.items()
        }
        for tname, mdict in res_q.items()
    }
    for tname in ("h2o_window_occlusion", "raman_to_ir"):
        for m in m_names:
            a = agg_q[tname][m]
            print(f"  [QM9S {tname:20s}] {m:34s} | NLL={a['cond_nll']:.3f} | MAE={a['mae']:.3f} | CRPS={a['crps']:.3f} | Cov95={a['cov95']*100:.1f}%")
    return {"by_task_and_method": agg_q, "latency_by_batch_size": lat_q}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "e14_mask_matched_neural_reconditioning.json"))
    args = parser.parse_args()
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    out = {
        "config": {"smoke_test": args.smoke_test, "device": str(device)},
        "e14_scgpt": run_e14_scgpt(device=device, smoke=args.smoke_test),
        "e14_qm9s": run_e14_qm9s(device=device, smoke=args.smoke_test),
    }
    out["config"]["elapsed_sec"] = time.time() - t0
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved E14 results to {out_path} in {out['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
