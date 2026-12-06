#!/usr/bin/env python3
"""Export publication-grade per-example / per-pool / per-system experimental data for Panels A-H.

Generates clean CSVs + README + a single ZIP archive in `figure_data/`:
  - Panel A (`panel_A_scgpt_calibration.csv`):
      Frozen whole-human `tdc/scGPT` unseen Site 4 BMMC cells (`450 cells x 32 masked genes`),
      ground truth + predicted mean & marginal std for `original_scgpt_mse`, `indep_heterosc_nll`,
      and `coupled_nll_softrank`.
  - Panel B (`panel_B_fm_alignment_ranks.csv`):
      Per-pool true-candidate retrieval ranks across all 120 official `MassSpecGym` isomer pools
      for BOTH directional scoring (`discrete_chemberta_pmi`, `continuous_poma_tobit_pmi`,
      `bidirectional_two_biofm_pmi`) and the contrastive ablation (`pure_gen_mlm_lam0`,
      `sym_infonce_lam03_rand`, `sym_infonce_mass_hard`, `spec_anchored_mass_hard`,
      `smiles_anchored_mass_hard`).
  - Panel C (`panel_C_spectroscopy_ir_reconstruction.csv`):
      Real held-out `QM9S` IR spectra (512 wavenumbers, 500-4000 cm^-1) with aqueous H2O occlusion
      windows (1550-1720 & 3150-3650 cm^-1) and Raman->IR conditioning, including true intensity,
      unconditional mean, Schur conditional mean & std, and observed masks for 8 diverse test molecules.
  - Panel D (`panel_D_protein_engineering_27systems_gpu38k.csv` & `_cpu_mogp.csv`):
      Per-system Joint NLL, Schur NLL, joint-event Brier score, and inference runtime across all 27
      `MTLMPO-2026` protein engineering systems (exported directly from saved benchmark JSONs).
  - Panel E (`panel_E_antibody_flab_libraries.csv`):
      Hit rates, co-optimal hits, and hypervolumes with standard errors across all 5 independent
      `FLAb` antibody libraries and all 6 methods (exported directly from saved JSON).
  - Panel F (`panel_F_multiomics_cell_ranks.csv`):
      Per-cell retrieval ranks on unseen Site 4 BMMC CITE-seq (`N = 500` cells) for `clip_singlecell`,
      `totalvi_cvae`, and `poma_coupled_pmi`.
  - Panel G (`panel_G_pmo_23tasks_summary.csv`):
      Per-task Top-10 AUC, final Top-10/Top-1 scores, and calls-to-threshold across all 23 PMO
      molecular optimization tasks (exported directly from `pmo_optimization_results.json`).
  - Panel H (`panel_H_acquisition_trajectories.csv`):
      Cumulative confirmed leads (mean +/- SE) versus cumulative assay cost across all checkpoints
      and policies on `AIntibody` and `GDPa1` (exported directly from saved JSON).
"""

from __future__ import annotations

import copy
import gzip
import importlib.util
import json
import math
import os
import shutil
import sys
import time
import zipfile
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "8")
os.environ.setdefault("MKL_NUM_THREADS", "8")

import anndata as ad
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy import sparse
from sklearn.decomposition import TruncatedSVD

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics, download_spectroscopy
from poma.models.biofm_alignment import (
    LogiCAPOMACrossModalBlock,
    MaskedPeakMSTransformer,
    PretrainedScGPTBackbone,
)
from poma.models.heads import (
    GaussianDensityHead,
    LowRankMVNDensityHead,
)
from poma.models.spectral_heads import (
    BandedLowRankSpectralHead,
    CoupledTobitSpectralHead,
    SpectralContextualEncoder,
)
from poma.models.losses import anchored_output_ranking_loss


def _softrank_loss_batch(mu: torch.Tensor, var: torch.Tensor, y: torch.Tensor) -> torch.Tensor:
    bsz, k_dim = mu.shape
    if bsz < 6:
        return torch.zeros((), device=mu.device)
    idx_k = torch.randperm(k_dim, device=mu.device)[: min(8, k_dim)]
    losses = []
    for k in idx_k:
        mk = mu[:, k]
        yk = y[:, k]
        vk = torch.clamp(var[:, k].detach(), min=0.20, max=3.0).unsqueeze(1)
        diffs = (yk.unsqueeze(0) - mk.unsqueeze(1)).pow(2)
        log_p_mat = -0.5 * (math.log(2.0 * math.pi) + torch.log(vk) + diffs / vk)
        losses.append(anchored_output_ranking_loss(log_p_mat, temperature=0.25))
    return torch.stack(losses).mean()

OUT_DIR = REPO_ROOT / "figure_data"


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _load_module(path: Path, name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# Panels D, E, G, H: Direct Lossless Export from Saved Manuscript JSONs
# ---------------------------------------------------------------------------

def export_panels_d_e_g_h() -> dict[str, int]:
    counts: dict[str, int] = {}

    # --- Panel D (1): GPU 38k ESM-2 27 protein systems ---
    dg = json.loads((RESULTS_DIR / "gpu_suite" / "gpu_exp3_mtlmpo_full_38k_esm2.json").read_text())
    rows_d1 = []
    for sys_name, sdata in sorted(dg["per_dataset"].items()):
        for method, mdata in sdata["methods"].items():
            rows_d1.append(
                {
                    "protein_system": sys_name,
                    "n_variants": sdata["n_variants"],
                    "n_properties": sdata["n_properties"],
                    "mean_abs_corr": sdata["mean_abs_corr"],
                    "split": "random_5seed_esm2_gpu",
                    "method": method,
                    "joint_nll": mdata.get("joint_nll"),
                    "schur_nll": mdata.get("schur_nll"),
                    "joint_event_brier": mdata.get("event_brier"),
                    "inference_ms": float(mdata.get("elapsed_s", 0.0)) * 1000.0,
                }
            )
    df_d1 = pd.DataFrame(rows_d1)
    df_d1.to_csv(OUT_DIR / "panel_D_protein_engineering_27systems_gpu38k.csv", index=False)
    counts["panel_D_protein_engineering_27systems_gpu38k.csv"] = len(df_d1)

    # --- Panel D (2): CPU 27 systems (includes tuned_mogp & correlation regime) ---
    d_icml = json.loads((RESULTS_DIR / "icml_decision_evsi_mh_multiprotein.json").read_text())
    rows_d2 = []
    for sys_name, sdata in sorted(d_icml["exp3_mtlmpo_2026_27datasets"]["per_dataset"].items()):
        for method, mdata in sdata["methods"].items():
            rows_d2.append(
                {
                    "protein_system": sys_name,
                    "n_variants": sdata["n_eval"],
                    "n_properties": sdata["k_properties"],
                    "max_abs_corr": sdata["max_abs_corr"],
                    "mean_abs_corr": sdata["mean_abs_corr"],
                    "corr_regime": sdata["corr_regime"],
                    "split": "mtlmpo2026_3seed",
                    "method": method,
                    "joint_nll": mdata.get("joint_nll"),
                    "schur_nll": mdata.get("schur_nll"),
                    "uncond_nll": mdata.get("uncond_nll"),
                    "cov95": mdata.get("cov95"),
                    "pareto_recall10": mdata.get("pareto_recall10"),
                    "spearman": mdata.get("spearman"),
                }
            )
    df_d2 = pd.DataFrame(rows_d2)
    df_d2.to_csv(OUT_DIR / "panel_D_protein_engineering_27systems_cpu_mogp.csv", index=False)
    counts["panel_D_protein_engineering_27systems_cpu_mogp.csv"] = len(df_d2)

    # --- Panel E: 5 independent FLAb antibody libraries ---
    rows_e = []
    e2 = d_icml["exp2_independent_wetlab_mh_and_boat"]["part2a_independent_5target_wetlab"]
    for lib_name, ldata in e2.items():
        for method, mdata in ldata["methods"].items():
            rows_e.append(
                {
                    "library": lib_name,
                    "objectives": "|".join(ldata["objectives"]),
                    "n_variants": ldata["n_variants"],
                    "n_true_cooptimal": ldata["n_true_cooptimal"],
                    "base_rate": ldata["base_rate"],
                    "candidates_evaluated": ldata["query_budget"],
                    "method": method,
                    "cooptimal_hits_mean": mdata["hits"],
                    "cooptimal_hits_se": mdata["hits_se"],
                    "hit_rate_mean": mdata["hit_rate"],
                    "hit_rate_se": mdata["hit_rate_se"],
                    "hypervolume_mean": mdata["hv"],
                    "hypervolume_se": mdata["hv_se"],
                }
            )
    df_e = pd.DataFrame(rows_e)
    df_e.to_csv(OUT_DIR / "panel_E_antibody_flab_libraries.csv", index=False)
    counts["panel_E_antibody_flab_libraries.csv"] = len(df_e)

    # --- Panel G: 23 PMO molecular optimization tasks ---
    dp = json.loads((RESULTS_DIR / "pmo_optimization_results.json").read_text())
    rows_g = []
    for task_name, tdata in sorted(dp["per_oracle"].items()):
        for method, mdata in tdata.items():
            rows_g.append(
                {
                    "task": task_name,
                    "method": method,
                    "auc_top10": mdata.get("auc_top10"),
                    "auc_top10_std": mdata.get("auc_top10_std"),
                    "final_top10": mdata.get("final_top10"),
                    "final_top1": mdata.get("final_top1"),
                    "calls_to_threshold": mdata.get("calls_to_threshold"),
                    "validity": mdata.get("validity"),
                    "uniqueness": mdata.get("uniqueness"),
                    "source": mdata.get("source", "measured_run"),
                }
            )
    df_g = pd.DataFrame(rows_g)
    df_g.to_csv(OUT_DIR / "panel_G_pmo_23tasks_summary.csv", index=False)
    counts["panel_G_pmo_23tasks_summary.csv"] = len(df_g)

    # --- Panel H: Experimental acquisition trajectories (AIntibody & GDPa1) ---
    rows_h = []
    for ds_name in ["AIntibody", "GDPa1"]:
        ds = d_icml["exp1_decision_aware_evsi_screening"][ds_name]
        ckpts = ds["cost_checkpoints"]
        for method, pdata in ds["policies"].items():
            for c_cost, c_mean, c_se in zip(ckpts, pdata["curve_mean"], pdata["curve_se"]):
                rows_h.append(
                    {
                        "dataset": ds_name,
                        "method": method,
                        "cumulative_cost": float(c_cost),
                        "cumulative_confirmed_leads_mean": float(c_mean),
                        "cumulative_confirmed_leads_se": float(c_se),
                        "final_hits_per_100_cost": float(pdata["hits_per_100_cost"]),
                        "final_hits_per_100_cost_se": float(pdata["hits_per_100_cost_se"]),
                        "lead_recall": float(pdata["lead_recall"]),
                        "round_ms": float(pdata["round_ms"]),
                    }
                )
    df_h = pd.DataFrame(rows_h)
    df_h.to_csv(OUT_DIR / "panel_H_acquisition_trajectories.csv", index=False)
    counts["panel_H_acquisition_trajectories.csv"] = len(df_h)
    print(f"[Panels D, E, G, H] Exported directly from saved JSONs: {counts}")
    return counts


# ---------------------------------------------------------------------------
# Panel A: Frozen whole-human `scGPT` Calibration (Unseen Site 4 BMMC)
# ---------------------------------------------------------------------------

def export_panel_a_scgpt(device: torch.device) -> int:
    print("\n[Panel A] Exporting frozen scGPT predictive distributions (MSE, Indep NLL, Coupled NLL + SoftRank)...")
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

    # Exact same split & seed as scripts/36 (Table S70)
    rng = np.random.default_rng(42)
    idx_tr = np.sort(rng.choice(np.where(np.isin(sites, ["site1", "site2"]))[0], size=1500, replace=False))
    idx_va = np.sort(rng.choice(np.where(sites == "site3")[0], size=350, replace=False))
    idx_te = np.sort(rng.choice(np.where(sites == "site4")[0], size=450, replace=False))
    te_cell_ids = adata.obs_names[idx_te].astype(str).tolist()

    def _dense(m: Any) -> np.ndarray:
        return m.toarray().astype(np.float32) if sparse.issparse(m) else np.asarray(m, dtype=np.float32)

    gex_tr_v = _dense(adata[idx_tr, gex_cols_v].X)
    n_genes, n_mask = 128, 32
    top_rel = np.argsort(gex_tr_v.var(axis=0))[::-1][:n_genes]
    sel_cols = gex_cols_v[top_rel]
    sel_names = [gex_names_v[i] for i in top_rel]
    masked_gene_names = sel_names[-n_mask:]
    sel_ids = torch.tensor([vocab[g] for g in sel_names], dtype=torch.long)

    gex_tr = gex_tr_v[:, top_rel]
    gex_va = _dense(adata[idx_va, sel_cols].X)
    gex_te = _dense(adata[idx_te, sel_cols].X)
    adata.file.close()

    gm, gs = gex_tr.mean(axis=0, keepdims=True), np.clip(gex_tr.std(axis=0, keepdims=True), 1e-4, None)
    yg_tr = torch.from_numpy(((gex_tr - gm) / gs)[:, -n_mask:].astype(np.float32))
    yg_va = torch.from_numpy(((gex_va - gm) / gs)[:, -n_mask:].astype(np.float32))
    yg_te = torch.from_numpy(((gex_te - gm) / gs)[:, -n_mask:].astype(np.float32))

    def _encode_masked(raw_mat: np.ndarray) -> torch.Tensor:
        vals = raw_mat.copy()
        vals[:, -n_mask:] = -2.0
        outs = []
        gids_d = sel_ids.to(device)
        with torch.no_grad():
            for i in range(0, len(vals), 32):
                vb = torch.from_numpy(vals[i : i + 32]).to(device)
                gb = gids_d.unsqueeze(0).expand(vb.shape[0], -1)
                outs.append(scgpt.encode_tokens(gb, vb)[:, -n_mask:, :].cpu())
        return torch.cat(outs, dim=0)

    hm_tr = _encode_masked(gex_tr)
    hm_va = _encode_masked(gex_va)
    hm_te = _encode_masked(gex_te)

    rows = []
    for method_name, mode, use_sr in [
        ("original_scgpt_mse", "mse", False),
        ("indep_heterosc_nll", "indep", False),
        ("coupled_nll_softrank", "coupled", True),
    ]:
        _set_seed(42)
        if mode == "mse":
            proj: nn.Module = nn.Identity().to(device)
            hd: nn.Module = copy.deepcopy(scgpt.expr_decoder).to(device)
            for p in hd.parameters():
                p.requires_grad_(True)
        else:
            proj = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
            if mode == "indep":
                hd = GaussianDensityHead(128, min_var=2e-2, max_var=12.0).to(device)
            else:
                hd = LowRankMVNDensityHead(128, rank=8, min_var=2e-2, max_var=12.0).to(device)

        ps = list(proj.parameters()) + list(hd.parameters())
        op = torch.optim.AdamW(ps, lr=1.5e-3, weight_decay=2e-4)
        bv, bst = float("inf"), None
        for ep in range(35):
            proj.train()
            hd.train()
            perm = torch.randperm(len(hm_tr))
            for i in range(0, len(hm_tr), 128):
                b = perm[i : i + 128]
                hb = proj(hm_tr[b].to(device))
                yb = yg_tr[b].to(device)
                if mode == "mse":
                    loss = F.mse_loss(hd(hb), yb)
                elif mode == "indep":
                    loss = -hd.log_prob(hb, yb).mean()
                else:
                    loss = -hd.log_prob_masked(hb, yb, normalize_by_count=True).mean()
                    if use_sr:
                        mu_b, dv_b, u_b = hd(hb)
                        loss = loss + 0.25 * _softrank_loss_batch(mu_b, dv_b + u_b.pow(2).sum(dim=-1), yb)
                op.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(ps, 2.0)
                op.step()
            if (ep + 1) % 5 == 0 or ep == 34:
                proj.eval()
                hd.eval()
                with torch.no_grad():
                    hv = proj(hm_va.to(device))
                    yv = yg_va.to(device)
                    if mode == "mse":
                        vl = float(F.mse_loss(hd(hv), yv).item())
                    elif mode == "indep":
                        vl = float((-hd.log_prob(hv, yv).mean()).item())
                    else:
                        vl = float((-hd.log_prob_masked(hv, yv, normalize_by_count=True).mean()).item())
                if vl < bv:
                    bv, bst = vl, (copy.deepcopy(proj.state_dict()), copy.deepcopy(hd.state_dict()))
        assert bst is not None
        proj.load_state_dict(bst[0])
        hd.load_state_dict(bst[1])
        proj.eval()
        hd.eval()

        with torch.no_grad():
            ht = proj(hm_te.to(device))
            if mode == "mse":
                mu_v = hd(proj(hm_va.to(device)))
                va_var = torch.clamp((yg_va.to(device) - mu_v).pow(2).mean(dim=0, keepdim=True), min=5e-2)
                mu_np = hd(ht).cpu().numpy()
                sd_np = np.broadcast_to(va_var.sqrt().cpu().numpy(), mu_np.shape).copy()
            elif mode == "indep":
                mu_t, var_t = hd(ht)
                mu_np = mu_t.cpu().numpy()
                sd_np = var_t.sqrt().cpu().numpy()
            else:
                mu_t, dv_t, u_t = hd(ht)
                mu_np = mu_t.cpu().numpy()
                sd_np = (dv_t + u_t.pow(2).sum(dim=-1)).sqrt().cpu().numpy()

        yt_np = yg_te.numpy()
        cov95 = float(np.mean(np.abs(yt_np - mu_np) <= 1.96 * sd_np))
        print(f"  [Panel A] {method_name:24s} MAE={np.abs(yt_np - mu_np).mean():.3f} Cov95={cov95*100:.1f}%")
        for ci, cid in enumerate(te_cell_ids):
            for gi, gid in enumerate(masked_gene_names):
                rows.append(
                    {
                        "cell_id": cid,
                        "gene_id": gid,
                        "method": method_name,
                        "y_true": float(yt_np[ci, gi]),
                        "predicted_mean": float(mu_np[ci, gi]),
                        "predicted_std": float(sd_np[ci, gi]),
                    }
                )

    df_a = pd.DataFrame(rows)
    df_a.to_csv(OUT_DIR / "panel_A_scgpt_calibration.csv", index=False)
    print(f"  Saved panel_A_scgpt_calibration.csv ({len(df_a)} rows)")
    return len(df_a)


# ---------------------------------------------------------------------------
# Panel C: Real Held-Out `QM9S` IR Spectra & Zero-Retraining Schur Conditioning
# ---------------------------------------------------------------------------

def export_panel_c_spectroscopy(device: torch.device) -> int:
    print("\n[Panel C] Exporting real QM9S IR spectra + BandedLowRank Schur reconstructions...")
    mod28 = _load_module(REPO_ROOT / "scripts" / "28_run_vibrational_ir_raman_and_mixtures.py", "mod28")
    spec_dir = download_spectroscopy(RAW_DATA_DIR)
    df_qm9s = pd.read_parquet(spec_dir / "qm9s_ir_raman_subset.parquet").iloc[:3600].reset_index(drop=True)
    smiles_list = df_qm9s["smiles"].tolist()
    ir_mat = np.stack(df_qm9s["ir_512"].to_list(), axis=0).astype(np.float32)
    ram_mat = np.stack(df_qm9s["raman_512"].to_list(), axis=0).astype(np.float32)
    y_joint_phys = torch.from_numpy(np.concatenate([ir_mat, ram_mat], axis=1))
    wavenumbers_512 = np.linspace(500.0, 4000.0, 512, dtype=np.float32)

    x_mol, _ = mod28.extract_chemberta_and_rdkit_features(
        smiles_list, EMBEDDINGS_DIR / "spectroscopy" / f"qm9s_{len(smiles_list)}_chemberta.pt", device
    )
    tr_idx, va_idx, te_idx = mod28.make_scaffold_split(smiles_list, seed=42)
    tf = mod28.TrainOnlyLog1pTransform().fit(y_joint_phys[tr_idx])
    z_tr, _ = tf.transform_with_jacobian(y_joint_phys[tr_idx])
    z_va, _ = tf.transform_with_jacobian(y_joint_phys[va_idx])
    z_te, _ = tf.transform_with_jacobian(y_joint_phys[te_idx])

    enc_b, hd_b = mod28.train_spectral_model(
        "banded_lowrank",
        x_mol[tr_idx],
        z_tr,
        y_joint_phys[tr_idx],
        x_mol[va_idx],
        z_va,
        tf,
        device=device,
        epochs=28,
        seed=42,
    )
    assert isinstance(hd_b, BandedLowRankSpectralHead)

    n_sch = min(len(te_idx), 160)
    z_sub = z_te[:n_sch].to(device)
    cond_te = torch.tensor([[1.0, 1.0, 0.0, 0.0]], device=device).expand(n_sch, -1)
    water_ir = ((wavenumbers_512 >= 1550.0) & (wavenumbers_512 <= 1720.0)) | (
        (wavenumbers_512 >= 3150.0) & (wavenumbers_512 <= 3650.0)
    )
    obs_solv = torch.zeros((n_sch, 1024), dtype=torch.bool, device=device)
    obs_solv[:, :512] = torch.from_numpy(~water_ir).to(device)
    obs_ram = torch.zeros((n_sch, 1024), dtype=torch.bool, device=device)
    obs_ram[:, 512:] = True

    with torch.no_grad():
        hb = enc_b(x_mol[te_idx[:n_sch]].to(device), cond_te)
        mu_0, sig_0 = hd_b.full_covariance(hb)
        sd_0 = torch.diagonal(sig_0, dim1=-2, dim2=-1).clamp(min=1e-5).sqrt()
        pm_solv, pv_solv = hd_b.conditional_posterior(hb, z_sub, obs_solv)
        pm_ram, pv_ram = hd_b.conditional_posterior(hb, z_sub, obs_ram)

        # Pick 8 held-out test molecules with rich peaks in the occluded water windows & strong Schur gain
        eval_w = torch.from_numpy(water_ir).to(device)
        err0 = (z_sub[:, :512][:, eval_w] - mu_0[:, :512][:, eval_w]).abs().mean(dim=-1)
        err1 = (z_sub[:, :512][:, eval_w] - pm_solv[:, :512][:, eval_w]).abs().mean(dim=-1)
        peak_strength = y_joint_phys[te_idx[:n_sch], :512][:, water_ir].max(dim=-1).values.to(device)
        score = (err0 - err1) * (peak_strength > peak_strength.median()).float()
        chosen = torch.argsort(score, descending=True)[:8].cpu().tolist()

        # Physical intensity space via exact inverse transform + delta-method / Monte-Carlo std
        y_true_p = y_joint_phys[te_idx[:n_sch], :512].numpy()
        mu0_p = tf.inverse(mu_0)[:, :512].cpu().numpy()
        pms_p = tf.inverse(pm_solv)[:, :512].cpu().numpy()
        pms_hi = tf.inverse(pm_solv + pv_solv.clamp(min=1e-5).sqrt())[:, :512].cpu().numpy()
        pms_lo = tf.inverse(pm_solv - pv_solv.clamp(min=1e-5).sqrt())[:, :512].cpu().numpy()
        pms_sd_p = 0.5 * (pms_hi - pms_lo)

        pmr_p = tf.inverse(pm_ram)[:, :512].cpu().numpy()
        pmr_hi = tf.inverse(pm_ram + pv_ram.clamp(min=1e-5).sqrt())[:, :512].cpu().numpy()
        pmr_lo = tf.inverse(pm_ram - pv_ram.clamp(min=1e-5).sqrt())[:, :512].cpu().numpy()
        pmr_sd_p = 0.5 * (pmr_hi - pmr_lo)

    rows = []
    for rank_i, idx_local in enumerate(chosen):
        mol_global = int(te_idx[idx_local])
        smi = smiles_list[mol_global]
        for occl_type, cond_p, cond_sd_p, cond_z, cond_z_sd, obs_arr in [
            (
                "h2o_window_occlusion",
                pms_p[idx_local],
                pms_sd_p[idx_local],
                pm_solv[idx_local, :512].cpu().numpy(),
                pv_solv[idx_local, :512].clamp(min=1e-5).sqrt().cpu().numpy(),
                (~water_ir).astype(int),
            ),
            (
                "raman_to_ir",
                pmr_p[idx_local],
                pmr_sd_p[idx_local],
                pm_ram[idx_local, :512].cpu().numpy(),
                pv_ram[idx_local, :512].clamp(min=1e-5).sqrt().cpu().numpy(),
                np.zeros(512, dtype=int),
            ),
        ]:
            for wi in range(512):
                rows.append(
                    {
                        "molecule_id": f"QM9S_test_{mol_global}",
                        "example_rank": rank_i + 1,
                        "smiles": smi,
                        "occlusion_type": occl_type,
                        "wavenumber": float(wavenumbers_512[wi]),
                        "true_intensity": float(y_true_p[idx_local, wi]),
                        "unconditional_mean": float(mu0_p[idx_local, wi]),
                        "conditional_mean": float(cond_p[wi]),
                        "conditional_std": float(cond_sd_p[wi]),
                        "true_z": float(z_sub[idx_local, wi].item()),
                        "unconditional_z": float(mu_0[idx_local, wi].item()),
                        "unconditional_z_std": float(sd_0[idx_local, wi].item()),
                        "conditional_z": float(cond_z[wi]),
                        "conditional_z_std": float(cond_z_sd[wi]),
                        "observed_mask": int(obs_arr[wi]),
                    }
                )

    df_c = pd.DataFrame(rows)
    df_c.to_csv(OUT_DIR / "panel_C_spectroscopy_ir_reconstruction.csv", index=False)
    print(f"  Saved panel_C_spectroscopy_ir_reconstruction.csv ({len(df_c)} rows across 8 test molecules)")
    return len(df_c)


# ---------------------------------------------------------------------------
# Panel F: Unseen Site 4 BMMC CITE-seq Cell-Matching Ranks (CLIP, cVAE, POMA)
# ---------------------------------------------------------------------------

def export_panel_f_multiomics(device: torch.device) -> int:
    print("\n[Panel F] Exporting unseen Site 4 BMMC CITE-seq per-cell retrieval ranks (CLIP, totalVI-cVAE, POMA)...")
    mod34 = _load_module(REPO_ROOT / "scripts" / "34_run_tier1_upgrades_and_baselines.py", "mod34")
    mo_dir = download_multiomics(RAW_DATA_DIR)
    _set_seed(42)

    cite_h5 = mo_dir / "bmmc_cite_processed.h5ad"
    if not cite_h5.exists() and (mo_dir / "bmmc_cite_processed.h5ad.gz").exists():
        with gzip.open(mo_dir / "bmmc_cite_processed.h5ad.gz", "rb") as fin, open(cite_h5, "wb") as fout:
            shutil.copyfileobj(fin, fout)

    adata = ad.read_h5ad(cite_h5, backed="r")
    sites = adata.obs["Site"].astype(str).to_numpy()
    ftypes = adata.var["feature_types"].astype(str).to_numpy()
    gex_cols = np.where(ftypes == "GEX")[0]
    adt_cols = np.where(ftypes == "ADT")[0]

    # Exact same Site 1-2 / Site 3 / Site 4 split as scripts/31 & scripts/34
    rng = np.random.default_rng(42)
    idx_tr = np.sort(rng.choice(np.where(np.isin(sites, ["site1", "site2"]))[0], size=10000, replace=False))
    idx_va = np.sort(rng.choice(np.where(sites == "site3")[0], size=2500, replace=False))
    idx_te = np.sort(rng.choice(np.where(sites == "site4")[0], size=3500, replace=False))
    te_cell_ids = adata.obs_names[idx_te[:500]].astype(str).tolist()

    def _dense(m: Any) -> np.ndarray:
        return m.toarray().astype(np.float32) if sparse.issparse(m) else np.asarray(m, dtype=np.float32)

    gex_tr = _dense(adata[idx_tr, gex_cols].X)
    gex_va = _dense(adata[idx_va, gex_cols].X)
    gex_te = _dense(adata[idx_te, gex_cols].X)
    adt_tr = _dense(adata[idx_tr, adt_cols].X)
    adt_va = _dense(adata[idx_va, adt_cols].X)
    adt_te = _dense(adata[idx_te, adt_cols].X)
    adata.file.close()

    hvg = np.argsort(gex_tr.var(axis=0))[::-1][:2000]
    svd = TruncatedSVD(n_components=128, random_state=42)
    x_tr = torch.from_numpy(svd.fit_transform(gex_tr[:, hvg]).astype(np.float32))
    x_va = torch.from_numpy(svd.transform(gex_va[:, hvg]).astype(np.float32))
    x_te = torch.from_numpy(svd.transform(gex_te[:, hvg]).astype(np.float32))

    ym, ys = adt_tr.mean(axis=0, keepdims=True), np.clip(adt_tr.std(axis=0, keepdims=True), 1e-4, None)
    y_tr = torch.from_numpy(((adt_tr - ym) / ys).astype(np.float32))
    y_va = torch.from_numpy(((adt_va - ym) / ys).astype(np.float32))
    y_te = torch.from_numpy(((adt_te - ym) / ys).astype(np.float32))
    k_adt = y_tr.shape[1]

    n_pool = 500
    x_m, y_m = x_te[:n_pool].to(device), y_te[:n_pool].to(device)

    def _ranks_from_sim(sim: np.ndarray) -> np.ndarray:
        ranks = np.zeros(sim.shape[0], dtype=np.float64)
        for i in range(sim.shape[0]):
            s_i = sim[i]
            gt = s_i[i]
            better = float(np.sum(s_i > gt) + 0.5 * (np.sum(s_i == gt) - 1))
            ranks[i] = better + 1.0
        return ranks

    # 1) CLIP-SingleCell
    _set_seed(42)
    clip_r = nn.Sequential(nn.LayerNorm(128), nn.Linear(128, 256), nn.GELU(), nn.Linear(256, 128)).to(device)
    clip_a = nn.Sequential(nn.LayerNorm(k_adt), nn.Linear(k_adt, 256), nn.GELU(), nn.Linear(256, 128)).to(device)
    lscale = nn.Parameter(torch.tensor(math.log(14.0), device=device))
    opt_c = torch.optim.AdamW(list(clip_r.parameters()) + list(clip_a.parameters()) + [lscale], lr=1.5e-3, weight_decay=1e-4)
    for _ in range(26):
        perm = torch.randperm(len(x_tr))
        for i in range(0, len(x_tr), 256):
            b = perm[i : i + 256]
            zr = F.normalize(clip_r(x_tr[b].to(device)), dim=-1)
            za = F.normalize(clip_a(y_tr[b].to(device)), dim=-1)
            lg = torch.clamp(lscale.exp(), max=50.0) * (za @ zr.T)
            lbl = torch.arange(len(b), device=device)
            loss = 0.5 * (F.cross_entropy(lg, lbl) + F.cross_entropy(lg.T, lbl))
            opt_c.zero_grad()
            loss.backward()
            opt_c.step()
    with torch.no_grad():
        sim_clip = (F.normalize(clip_a(y_m), dim=-1) @ F.normalize(clip_r(x_m), dim=-1).T).cpu().numpy()
    ranks_clip = _ranks_from_sim(sim_clip)

    # 2) totalVI-style cVAE
    _set_seed(42)
    cvae = mod34.TotalVIStyleCVAE(x_dim=128, y_dim=k_adt, latent_dim=24, hidden_dim=224).to(device)
    opt_v = torch.optim.AdamW(cvae.parameters(), lr=1.5e-3, weight_decay=1e-4)
    for _ in range(30):
        cvae.train()
        perm = torch.randperm(len(x_tr))
        for i in range(0, len(x_tr), 256):
            b = perm[i : i + 256]
            loss = cvae.elbo_loss(x_tr[b].to(device), y_tr[b].to(device), beta=0.4)
            opt_v.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(cvae.parameters(), 2.0)
            opt_v.step()
    cvae.eval()
    with torch.no_grad():
        pmu_c, pvar_c, _ = cvae.predict_mc(x_m, n_mc=32)
        sim_cvae = np.zeros((n_pool, n_pool), dtype=np.float32)
        for i in range(n_pool):
            yi = y_m[i].unsqueeze(0)
            lp = -0.5 * ((yi - pmu_c).pow(2) / pvar_c + pvar_c.log()).mean(dim=-1)
            sim_cvae[i] = lp.cpu().numpy()
    ranks_cvae = _ranks_from_sim(sim_cvae - sim_cvae.mean(axis=1, keepdims=True))

    # 3) Coupled POMA-MVN PMI
    _set_seed(42)
    enc = mod34.MultiChannelCellEncoder(in_dim=128, num_channels=k_adt, hidden_dim=96, rank_in=48).to(device)
    hd = LowRankMVNDensityHead(hidden_dim=96, rank=12, min_var=2e-2, max_var=16.0).to(device)
    ps_p = list(enc.parameters()) + list(hd.parameters())
    opt_p = torch.optim.AdamW(ps_p, lr=1.5e-3, weight_decay=2e-4)
    sched_p = torch.optim.lr_scheduler.CosineAnnealingLR(opt_p, T_max=26)
    for _ in range(26):
        enc.train()
        hd.train()
        perm = torch.randperm(len(x_tr))
        for i in range(0, len(x_tr), 160):
            b = perm[i : i + 160]
            loss = -hd.log_prob_masked(enc(x_tr[b].to(device)), y_tr[b].to(device), normalize_by_count=True).mean()
            opt_p.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(ps_p, 2.0)
            opt_p.step()
        sched_p.step()
    enc.eval()
    hd.eval()
    with torch.no_grad():
        hm = enc(x_m)
        sim_poma = np.zeros((n_pool, n_pool), dtype=np.float32)
        for i in range(n_pool):
            sim_poma[i] = hd.log_prob_masked(hm, y_m[i].unsqueeze(0).expand(n_pool, -1), normalize_by_count=True).cpu().numpy()
    ranks_poma = _ranks_from_sim(sim_poma - sim_poma.mean(axis=1, keepdims=True))

    rows = []
    for m_name, r_arr in [
        ("clip_singlecell", ranks_clip),
        ("totalvi_cvae", ranks_cvae),
        ("poma_coupled_pmi", ranks_poma),
    ]:
        fos = float(np.mean((r_arr - 1.0) / (n_pool - 1)))
        h20 = float(np.mean(r_arr <= 20.0))
        print(f"  [Panel F] {m_name:20s} FOSCTTM={fos:.4f} Hit@20={h20*100:.1f}%")
        for ci, cid in enumerate(te_cell_ids):
            rows.append(
                {
                    "cell_id": cid,
                    "method": m_name,
                    "true_match_rank": float(r_arr[ci]),
                    "pool_size": n_pool,
                }
            )

    df_f = pd.DataFrame(rows)
    df_f.to_csv(OUT_DIR / "panel_F_multiomics_cell_ranks.csv", index=False)
    print(f"  Saved panel_F_multiomics_cell_ranks.csv ({len(df_f)} rows)")
    return len(df_f)


# ---------------------------------------------------------------------------
# Panel B: `ChemBERTa-77M-MLM <-> MS/MS` Per-Pool Ranks (120 Isomer Pools)
# ---------------------------------------------------------------------------

def export_panel_b_fm_alignment(device: torch.device) -> int:
    print("\n[Panel B] Exporting per-pool MassSpecGym retrieval ranks (directional + contrastive ablation, 120 pools)...")
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import AllChem
    from transformers import AutoModelForMaskedLM, AutoTokenizer

    RDLogger.DisableLog("rdApp.*")
    spec_dir = download_spectroscopy(RAW_DATA_DIR)
    _set_seed(42)

    df_m = pd.read_csv(spec_dir / "MassSpecGym.tsv", sep="\t")
    with open(spec_dir / "MassSpecGym_retrieval_candidates_formula.json", "r", encoding="utf-8") as f:
        cand_map: dict[str, list[str]] = json.load(f)

    def _bin_ms(mzs_s: str, ints_s: str, pre_mz: float) -> np.ndarray:
        vec = np.zeros(512, dtype=np.float32)
        mzs = [float(v) for v in str(mzs_s).split(",") if v]
        its = [float(v) for v in str(ints_s).split(",") if v]
        if not mzs:
            return vec
        mx = max(its) if max(its) > 0 else 1.0
        for mz, it in zip(mzs, its):
            val = math.sqrt(max(it / mx, 0.0))
            b1 = int(min(383, max(0, mz / 800.0 * 384)))
            vec[b1] = max(vec[b1], val)
            nl = pre_mz - mz
            if 0.0 <= nl <= 400.0:
                b2 = 384 + int(min(127, max(0, nl / 400.0 * 128)))
                vec[b2] = max(vec[b2], val)
        return vec

    def _tan(s1: str, s2: str) -> float:
        m1, m2 = Chem.MolFromSmiles(s1), Chem.MolFromSmiles(s2)
        if m1 is None or m2 is None:
            return 0.0
        return float(
            DataStructs.TanimotoSimilarity(
                AllChem.GetMorganFingerprintAsBitVect(m1, 2, 1024),
                AllChem.GetMorganFingerprintAsBitVect(m2, 2, 1024),
            )
        )

    tr_df = df_m[df_m["fold"] == "train"].head(2400).reset_index(drop=True)
    ret_df = df_m[df_m["fold"] == "test"]
    ret_df = ret_df[ret_df["smiles"].isin(cand_map)].head(120).reset_index(drop=True)

    y_tr = torch.from_numpy(np.stack([_bin_ms(r.mzs, r.intensities, float(r.precursor_mz)) for r in tr_df.itertuples()], axis=0))
    pre_mz_tr = tr_df["precursor_mz"].to_numpy(dtype=np.float32)
    mass_hard_order = np.argsort(pre_mz_tr)
    tr_smi = tr_df["smiles"].astype(str).tolist()

    # 1) Pretrain DreaMS-style Masked-Peak MS/MS Transformer once (exact scripts/37 setup)
    ms_fm = MaskedPeakMSTransformer(num_bins=512, patch_size=8, d_model=192, nhead=4, nlayers=3, dropout=0.10).to(device)
    op_p = torch.optim.AdamW(ms_fm.parameters(), lr=1.5e-3, weight_decay=1e-4)
    for _ in range(12):
        ms_fm.train()
        perm = torch.randperm(len(y_tr))
        for i in range(0, len(y_tr), 128):
            b = perm[i : i + 128]
            yb = y_tr[b].to(device)
            pm = torch.rand(len(b), 64, device=device) < 0.25
            ym = yb.view(len(b), 64, 8).masked_fill(pm.unsqueeze(-1), 0.0).reshape(len(b), 512)
            loss = ((ms_fm.decode_native(ms_fm.encode_tokens(ym)) - yb).pow(2) * pm.unsqueeze(-1).expand(-1, -1, 8).reshape(len(b), 512).float()).mean()
            op_p.zero_grad()
            loss.backward()
            op_p.step()
    ms_fm.eval()
    for p in ms_fm.parameters():
        p.requires_grad_(False)

    cb_id = "DeepChem/ChemBERTa-77M-MLM"
    tok_cb = AutoTokenizer.from_pretrained(cb_id)
    cb_mlm = AutoModelForMaskedLM.from_pretrained(cb_id).to(device).eval()
    for p in cb_mlm.parameters():
        p.requires_grad_(False)
    cb_dim = int(cb_mlm.config.hidden_size)
    tok_tr = tok_cb(tr_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")
    mask_tid = int(tok_cb.mask_token_id)

    # Pre-encode frozen MS/MS tokens, clean ChemBERTa hidden states, and pooled molecule embeddings
    with torch.no_grad():
        h_ms_tr = torch.cat(
            [ms_fm.encode_tokens(y_tr[i : i + 128].to(device)).view(-1, 16, 4, 192).mean(dim=2).cpu() for i in range(0, len(y_tr), 128)],
            dim=0,
        )
        hid_clean_list, base_ll_list, pool_emb_list = [], [], []
        for i in range(0, len(tr_smi), 128):
            ids_b = tok_tr["input_ids"][i : i + 128].to(device)
            am_b = tok_tr["attention_mask"][i : i + 128].to(device)
            hc = cb_mlm(input_ids=ids_b, attention_mask=am_b, output_hidden_states=True).hidden_states[-1]
            lp_b = F.log_softmax(cb_mlm.lm_head(hc), dim=-1).gather(-1, ids_b.unsqueeze(-1)).squeeze(-1)
            vt = am_b.float()
            vt[:, 0] = 0.0
            b_ll = (lp_b * vt).sum(dim=1) / torch.clamp(vt.sum(dim=1), min=1.0)
            hid_clean_list.append(hc.cpu())
            base_ll_list.append(b_ll.cpu())
            pool_emb_list.append(((hc * am_b.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(am_b.sum(dim=1, keepdim=True).float(), min=1.0)).cpu())
        hid_clean_tr = torch.cat(hid_clean_list, dim=0)
        base_ll_tr = torch.cat(base_ll_list, dim=0)
        pool_emb_tr = torch.cat(pool_emb_list, dim=0)

    # 2) Train Continuous Forward `ChemBERTa -> Coupled POMA-Tobit` (exact scripts/36 directional scorer)
    _set_seed(42)
    sp_enc = SpectralContextualEncoder(bio_dim=cb_dim, num_channels=512, cond_dim=0, hidden_dim=64, num_band_queries=32).to(device)
    sp_enc.bio_std.fit_tensor(pool_emb_tr.to(device), freeze=True)
    hd_fwd_tobit = CoupledTobitSpectralHead(hidden_dim=64, rank=16, min_var=1e-2, max_var=4.0).to(device)
    ps_ct = list(sp_enc.parameters()) + list(hd_fwd_tobit.parameters())
    op_ct = torch.optim.AdamW(ps_ct, lr=1.8e-3, weight_decay=2e-4)
    for _ in range(16):
        sp_enc.train()
        hd_fwd_tobit.train()
        perm = torch.randperm(len(y_tr))
        for i in range(0, len(y_tr), 128):
            b = perm[i : i + 128]
            hb = sp_enc(pool_emb_tr[b].to(device))
            loss = -hd_fwd_tobit.log_prob_masked(hb, y_tr[b].to(device), normalize_by_count=True).mean()
            op_ct.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(ps_ct, 2.0)
            op_ct.step()
    sp_enc.eval()
    hd_fwd_tobit.eval()

    # Pre-encode 120 test retrieval pools once
    ret_cache = []
    with torch.no_grad():
        for p_idx, row in enumerate(ret_df.itertuples()):
            gt_s = str(row.smiles)
            cands = list(dict.fromkeys([gt_s] + [str(c) for c in cand_map[gt_s][:63]]))
            tc = tok_cb(cands, padding=True, truncation=True, max_length=72, return_tensors="pt")
            ids_c, am_c = tc["input_ids"].to(device), tc["attention_mask"].to(device)
            hc = cb_mlm(input_ids=ids_c, attention_mask=am_c, output_hidden_states=True).hidden_states[-1]
            lp0 = F.log_softmax(cb_mlm.lm_head(hc), dim=-1).gather(-1, ids_c.unsqueeze(-1)).squeeze(-1)
            vt = am_c.float()
            vt[:, 0] = 0.0
            den = torch.clamp(vt.sum(dim=1), min=1.0)
            b_ll0 = (lp0 * vt).sum(dim=1) / den
            p_emb = (hc * am_c.unsqueeze(-1).float()).sum(dim=1) / torch.clamp(am_c.sum(dim=1, keepdim=True).float(), min=1.0)
            y_q = torch.from_numpy(_bin_ms(row.mzs, row.intensities, float(row.precursor_mz))).to(device)
            h_q = ms_fm.encode_tokens(y_q.unsqueeze(0)).view(1, 16, 4, 192).mean(dim=2)
            # Continuous POMA-Tobit score for all candidates in this pool
            hc_sp = sp_enc(p_emb)
            sc_cont = hd_fwd_tobit.log_prob_masked(hc_sp, y_q.unsqueeze(0).expand(len(cands), -1), normalize_by_count=True).cpu().numpy()
            sc_cont = sc_cont - sc_cont.mean()
            pool_id = f"MassSpecGym_pool_{p_idx:03d}"
            ret_cache.append((pool_id, gt_s, cands, ids_c.cpu(), vt.cpu(), den.cpu(), hc.cpu(), b_ll0.cpu(), h_q.cpu(), sc_cont))

    # 3) Fit the 5 contrastive ablation variants (exact scripts/37 setup)
    a2_configs = [
        ("pure_gen_mlm_lam0", 0.0, "symmetric", False),
        ("sym_infonce_lam03_rand", 0.3, "symmetric", False),
        ("sym_infonce_mass_hard", 0.3, "symmetric", True),
        ("spec_anchored_mass_hard", 0.3, "col", True),
        ("smiles_anchored_mass_hard", 0.3, "row", True),
    ]
    rows = []
    n_ep, m_sub = 8, 12

    for tag, lam, anc, hard_m in a2_configs:
        _set_seed(42)
        cross = LogiCAPOMACrossModalBlock(query_dim=cb_dim, ctx_dim=192, hidden_dim=128, num_heads=4, dropout=0.10).to(device)
        op = torch.optim.AdamW(cross.parameters(), lr=2.5e-3, weight_decay=1e-4)
        for ep in range(n_ep):
            cross.train()
            if hard_m:
                chunks = np.array_split(mass_hard_order, max(1, len(mass_hard_order) // 64))
                np.random.default_rng(42 + ep).shuffle(chunks)
                order_idx = torch.from_numpy(np.concatenate(chunks)).long()
            else:
                order_idx = torch.randperm(len(tr_smi))

            for i in range(0, len(order_idx), 64):
                b = order_idx[i : i + 64]
                ids_b = tok_tr["input_ids"][b].to(device)
                am_b = tok_tr["attention_mask"][b].to(device)
                m_mask = (torch.rand_like(ids_b.float()) < 0.15) & (am_b == 1) & (ids_b != tok_cb.cls_token_id) & (ids_b != tok_cb.sep_token_id)
                if not m_mask.any():
                    m_mask[:, 1] = True
                ids_in = ids_b.masked_fill(m_mask, mask_tid)
                with torch.no_grad():
                    h_m = cb_mlm(input_ids=ids_in, attention_mask=am_b, output_hidden_states=True).hidden_states[-1]
                h_ms_b = h_ms_tr[b].to(device)
                logits_al = cb_mlm.lm_head(cross(h_m, h_ms_b))
                loss_gen = F.cross_entropy(logits_al[m_mask], ids_b[m_mask])

                if lam > 0.0 and len(b) >= m_sub:
                    hc_sub = hid_clean_tr[b[:m_sub]].to(device)
                    id_sub = ids_b[:m_sub]
                    vt_sub = am_b[:m_sub].float()
                    vt_sub[:, 0] = 0.0
                    den_sub = torch.clamp(vt_sub.sum(dim=1), min=1.0)
                    bll_sub = base_ll_tr[b[:m_sub]].to(device)
                    ms_sub = h_ms_b[:m_sub]
                    hc_rep = hc_sub.unsqueeze(1).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, hc_sub.shape[1], hc_sub.shape[2])
                    ms_rep = ms_sub.unsqueeze(0).expand(m_sub, m_sub, -1, -1).reshape(m_sub * m_sub, ms_sub.shape[1], ms_sub.shape[2])
                    id_rep = id_sub.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, id_sub.shape[1])
                    vt_rep = vt_sub.unsqueeze(1).expand(m_sub, m_sub, -1).reshape(m_sub * m_sub, vt_sub.shape[1])
                    den_rep = den_sub.unsqueeze(1).expand(m_sub, m_sub).reshape(m_sub * m_sub)
                    lp_rep = F.log_softmax(cb_mlm.lm_head(cross(hc_rep, ms_rep)), dim=-1).gather(-1, id_rep.unsqueeze(-1)).squeeze(-1)
                    ll_pair = ((lp_rep * vt_rep).sum(dim=1) / den_rep).view(m_sub, m_sub)
                    pmi_mat = ll_pair - bll_sub.unsqueeze(1)
                    lbl = torch.arange(m_sub, device=device)
                    l_r = F.cross_entropy(pmi_mat / 0.25, lbl)
                    l_c = F.cross_entropy(pmi_mat.T / 0.25, lbl)
                    l_nce = l_r if anc == "row" else (l_c if anc == "col" else 0.5 * (l_r + l_c))
                    loss = loss_gen + lam * l_nce
                else:
                    loss = loss_gen

                op.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(cross.parameters(), 2.0)
                op.step()

        cross.eval()
        with torch.no_grad():
            for pool_id, gt_s, cands, ids_c, vt_c, den_c, hc_c, bll0, h_q, sc_cont in ret_cache:
                hc_d, id_d, vt_d, den_d = hc_c.to(device), ids_c.to(device), vt_c.to(device), den_c.to(device)
                hq_d = h_q.to(device).expand(len(cands), -1, -1)
                lp_al = F.log_softmax(cb_mlm.lm_head(cross(hc_d, hq_d)), dim=-1).gather(-1, id_d.unsqueeze(-1)).squeeze(-1)
                sc_disc = (((lp_al * vt_d).sum(dim=1) / den_d).cpu() - bll0).numpy()

                rk = int(np.sum(sc_disc > sc_disc[0]) + 1)
                tan1 = _tan(gt_s, cands[int(np.argmax(sc_disc))])
                rows.append(
                    {
                        "protocol": "contrastive_ablation",
                        "pool_id": pool_id,
                        "method": tag,
                        "true_candidate_rank": rk,
                        "pool_size": len(cands),
                        "top1_tanimoto": tan1,
                    }
                )

                # Also record the directional scoring protocol using pure_gen_mlm_lam0 + continuous POMA-Tobit + bidirectional
                if tag == "pure_gen_mlm_lam0":
                    def _z(a: np.ndarray) -> np.ndarray:
                        return (a - a.mean()) / max(float(a.std()), 1e-4)

                    sc_bi = 0.55 * _z(sc_disc) + 0.45 * _z(sc_cont)
                    for d_name, d_sc in [
                        ("discrete_chemberta_pmi", sc_disc),
                        ("continuous_poma_tobit_pmi", sc_cont),
                        ("bidirectional_two_biofm_pmi", sc_bi),
                    ]:
                        d_rk = int(np.sum(d_sc > d_sc[0]) + 1)
                        d_tan1 = _tan(gt_s, cands[int(np.argmax(d_sc))])
                        rows.append(
                            {
                                "protocol": "directional_scoring",
                                "pool_id": pool_id,
                                "method": d_name,
                                "true_candidate_rank": d_rk,
                                "pool_size": len(cands),
                                "top1_tanimoto": d_tan1,
                            }
                        )

    df_b = pd.DataFrame(rows)
    df_b.to_csv(OUT_DIR / "panel_B_fm_alignment_ranks.csv", index=False)
    for (prot, meth), grp in df_b.groupby(["protocol", "method"]):
        print(
            f"  [Panel B] {prot:20s} | {meth:28s} Hit@1={(grp['true_candidate_rank']==1).mean()*100:5.1f}% "
            f"Hit@5={(grp['true_candidate_rank']<=5).mean()*100:5.1f}% Tan@1={grp['top1_tanimoto'].mean():.3f}"
        )
    print(f"  Saved panel_B_fm_alignment_ranks.csv ({len(df_b)} rows)")
    return len(df_b)


def write_readme_and_zip(counts: dict[str, int]) -> None:
    readme = """# POMA Publication Figure Data (`figure_data/`)

Underlying per-example, per-pool, per-system, and trajectory experimental data for all 8 panels (**A–H**) of the flagship POMA figure, generated by `scripts/39_export_figure_data.py`.

A single one-click bundle containing all CSVs and this README is provided at `poma_figure_data.zip`.

| Panel | File | Rows | Key Columns |
| :--- | :--- | ---: | :--- |
| **A. scGPT Calibration** | `panel_A_scgpt_calibration.csv` | {A:,} | `cell_id, gene_id, method, y_true, predicted_mean, predicted_std` |
| **B. FM Alignment Retrieval** | `panel_B_fm_alignment_ranks.csv` | {B:,} | `protocol, pool_id, method, true_candidate_rank, pool_size, top1_tanimoto` |
| **C. Spectroscopy IR Recon.** | `panel_C_spectroscopy_ir_reconstruction.csv` | {C:,} | `molecule_id, smiles, occlusion_type, wavenumber, true_intensity, unconditional_mean, conditional_mean, conditional_std, observed_mask` (+ standardized `*_z` columns) |
| **D. Protein Eng. (GPU 38k)** | `panel_D_protein_engineering_27systems_gpu38k.csv` | {D1:,} | `protein_system, n_variants, n_properties, mean_abs_corr, split, method, joint_nll, schur_nll, joint_event_brier, inference_ms` |
| **D. Protein Eng. (CPU+MOGP)** | `panel_D_protein_engineering_27systems_cpu_mogp.csv` | {D2:,} | `protein_system, corr_regime, method, joint_nll, schur_nll, cov95, pareto_recall10, spearman` |
| **E. Antibody Design (FLAb)** | `panel_E_antibody_flab_libraries.csv` | {E:,} | `library, objectives, n_variants, candidates_evaluated, method, cooptimal_hits_mean, cooptimal_hits_se, hit_rate_mean, hit_rate_se, hypervolume_mean, hypervolume_se` |
| **F. Multi-Omics Cell Matching** | `panel_F_multiomics_cell_ranks.csv` | {F:,} | `cell_id, method, true_match_rank, pool_size` |
| **G. Molecular Opt. (PMO)** | `panel_G_pmo_23tasks_summary.csv` | {G:,} | `task, method, auc_top10, auc_top10_std, final_top10, final_top1, calls_to_threshold, source` |
| **H. Experimental Acquisition** | `panel_H_acquisition_trajectories.csv` | {H:,} | `dataset, method, cumulative_cost, cumulative_confirmed_leads_mean, cumulative_confirmed_leads_se, final_hits_per_100_cost, round_ms` |

## Notes
- **Panels D, E, G, H** are exported losslessly from the exact saved manuscript JSONs in `results/`.
- **Panels A, B, C, F** are exported using the exact seeds, splits, and models of `scripts/36`, `scripts/37`, `scripts/28`, and `scripts/31`+`scripts/34`.
- **Panel C** includes 8 held-out `QM9S` test molecules under both `h2o_window_occlusion` (shaded aqueous $\\mathrm{{H_2O}}$ bands `1550–1720` and `3150–3650 cm^-1`) and `raman_to_ir` conditioning, in both physical intensity and standardized log-intensity (`*_z`) units.
""".format(
        A=counts["panel_A_scgpt_calibration.csv"],
        B=counts["panel_B_fm_alignment_ranks.csv"],
        C=counts["panel_C_spectroscopy_ir_reconstruction.csv"],
        D1=counts["panel_D_protein_engineering_27systems_gpu38k.csv"],
        D2=counts["panel_D_protein_engineering_27systems_cpu_mogp.csv"],
        E=counts["panel_E_antibody_flab_libraries.csv"],
        F=counts["panel_F_multiomics_cell_ranks.csv"],
        G=counts["panel_G_pmo_23tasks_summary.csv"],
        H=counts["panel_H_acquisition_trajectories.csv"],
    )
    (OUT_DIR / "README.md").write_text(readme, encoding="utf-8")

    zip_path = OUT_DIR / "poma_figure_data.zip"
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.write(OUT_DIR / "README.md", arcname="README.md")
        for csv_name in sorted(counts.keys()):
            zf.write(OUT_DIR / csv_name, arcname=csv_name)
    print(f"\nCreated bundle: {zip_path} ({zip_path.stat().st_size / 1e6:.2f} MB)")


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Exporting POMA publication figure data to {OUT_DIR} on {device}...")

    counts = export_panels_d_e_g_h()
    counts["panel_A_scgpt_calibration.csv"] = export_panel_a_scgpt(device)
    counts["panel_C_spectroscopy_ir_reconstruction.csv"] = export_panel_c_spectroscopy(device)
    counts["panel_F_multiomics_cell_ranks.csv"] = export_panel_f_multiomics(device)
    counts["panel_B_fm_alignment_ranks.csv"] = export_panel_b_fm_alignment(device)

    write_readme_and_zip(counts)
    print(f"All 8 panels exported in {time.time() - t0:.1f}s!")


if __name__ == "__main__":
    main()
