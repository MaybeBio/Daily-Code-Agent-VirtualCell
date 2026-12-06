#!/usr/bin/env python3
"""Track A: Vibrational (IR + Raman) & Multimodal Spectroscopy + Mixture Deconvolution.

Evaluates POMA (`BandedLowRankSpectralHead`, `LowRankMVNDensityHead`, `PretrainAnchoredLaplaceHead`)
on real public vibrational & multimodal spectroscopy benchmarks:
  - Exp A1 (`QM9S` aligned IR + Raman, K = 1024 wavenumbers, 3 scaffold seeds):
    Forward joint density calibration, Cosine/SID accuracy, and horizontal peak-shift robustness
    (±6 cm^-1 and ±12 cm^-1 calibration jitter).
  - Exp A2 (Zero-retraining Schur conditioning):
    (i) Aqueous H2O solvent-window imputation in IR (1550-1720 & 3150-3650 cm^-1 masked),
    (ii) Raman -> IR cross-modality conditioning on QM9S, and
    (iii) IR -> 13C-NMR + MS/MS cross-modality conditioning on Alberts et al. (NeurIPS 2024).
  - Exp A3 (Bidirectional inverse elucidation: IR/Raman -> Molecule):
    Held-out scaffold candidate retrieval (IR-only, Raman-only, Dual IR+Raman) via POMA-PMI vs.
    Cosine, CLIP-Spectra Contrastive, and Indep. Gaussian, plus Exact-Target SELFIES MH refinement.
  - Exp A4 (Beer-Lambert mixture deconvolution & real experimental `RamanBench` mixtures):
    Covariance-weighted multi-component unmixing on QM9S 2/3-component mixtures + inverse
    concentration density modeling & few-shot POMA-Laplace adaptation on real noisy `RamanBench`
    (`sugar_mixtures_low_snr` [7,840 spectra] and `bioprocess_substrates` [6,960 spectra]).
  - Exp A5 (Analytical substructure -> wavenumber counterfactual KL attribution `D_{i->nu}`).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

import numpy as np
import pandas as pd
import selfies as sf
import torch
import torch.nn as nn
import torch.nn.functional as F
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, MACCSkeys
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import spearmanr, wilcoxon
from sklearn.cross_decomposition import PLSRegression
from sklearn.linear_model import Ridge

RDLogger.DisableLog("rdApp.*")

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_spectroscopy
from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead, PretrainAnchoredLaplaceHead
from poma.models.spectral_heads import (
    BandedLowRankSpectralHead,
    SpectralContextualEncoder,
    deconvolve_beer_lambert_mixture,
    spectral_exact_mh_chain,
)


SMARTS_GROUPS: dict[str, tuple[str, tuple[float, float]]] = {
    "carbonyl_CO": ("[CX3]=[OX1]", (1660.0, 1810.0)),
    "hydroxyl_amine_OH_NH": ("[OX2H,NX3H2,NX3H1]", (3200.0, 3650.0)),
    "nitrile_alkyne_CN_CC": ("[CX2]#[NX1,CX2]", (2080.0, 2320.0)),
    "ether_ester_CO": ("[#6][OX2][#6]", (1000.0, 1280.0)),
}


def canonical_scaffold(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    try:
        scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
        return scaf if scaf else Chem.MolToSmiles(mol, isomericSmiles=False)
    except Exception:
        return smiles


def make_scaffold_split(
    smiles_list: list[str], seed: int, frac_train: float = 0.75, frac_val: float = 0.10
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    scaf_to_idx: dict[str, list[int]] = {}
    for i, smi in enumerate(smiles_list):
        scaf_to_idx.setdefault(canonical_scaffold(smi), []).append(i)
    groups = list(scaf_to_idx.values())
    rng.shuffle(groups)
    n = len(smiles_list)
    n_tr = int(n * frac_train)
    n_va = int(n * frac_val)
    tr, va, te = [], [], []
    for g in groups:
        if len(tr) + len(g) <= n_tr or not tr:
            tr.extend(g)
        elif len(va) + len(g) <= n_va or not va:
            va.extend(g)
        else:
            te.extend(g)
    return np.array(tr, dtype=int), np.array(va, dtype=int), np.array(te, dtype=int)


_HF_CHEMBERTA_CACHE: dict[str, tuple[Any, Any]] = {}


def _get_chemberta(device: torch.device) -> tuple[Any, Any]:
    key = str(device)
    if key not in _HF_CHEMBERTA_CACHE:
        from transformers import AutoModel, AutoTokenizer

        model_id = "DeepChem/ChemBERTa-77M-MTR"
        tok = AutoTokenizer.from_pretrained(model_id)
        mdl = AutoModel.from_pretrained(model_id).to(device).eval()
        _HF_CHEMBERTA_CACHE[key] = (tok, mdl)
    return _HF_CHEMBERTA_CACHE[key]


def extract_chemberta_and_rdkit_features(
    smiles_list: list[str], cache_path: Path | None, device: torch.device
) -> tuple[torch.Tensor, list[DataStructs.ExplicitBitVect]]:
    """Compute & cache concatenated ChemBERTa-77M-MTR + Morgan/MACCS/SMARTS molecular features."""
    fps: list[DataStructs.ExplicitBitVect] = []
    rdkit_rows: list[np.ndarray] = []
    smarts_mols = [(k, Chem.MolFromSmarts(pat)) for k, (pat, _) in SMARTS_GROUPS.items()]

    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            mol = Chem.MolFromSmiles("C")
        fp2 = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=512)
        fps.append(fp2)
        arr_fp = np.zeros((512,), dtype=np.float32)
        DataStructs.ConvertToNumpyArray(fp2, arr_fp)
        maccs = MACCSkeys.GenMACCSKeys(mol)
        arr_mc = np.zeros((167,), dtype=np.float32)
        DataStructs.ConvertToNumpyArray(maccs, arr_mc)
        fg_counts = np.array(
            [float(len(mol.GetSubstructMatches(q))) for _, q in smarts_mols],
            dtype=np.float32,
        )
        heavy = float(mol.GetNumHeavyAtoms())
        rings = float(mol.GetRingInfo().NumRings())
        arom = float(sum(1 for a in mol.GetAtoms() if a.GetIsAromatic()))
        extra = np.array([heavy / 10.0, rings / 4.0, arom / 6.0], dtype=np.float32)
        rdkit_rows.append(np.concatenate([arr_fp, arr_mc, fg_counts, extra], axis=0))

    rdkit_mat = torch.from_numpy(np.stack(rdkit_rows, axis=0))  # (N, 686)

    if cache_path is not None and cache_path.exists():
        saved = torch.load(cache_path, map_location="cpu", weights_only=False)
        if saved.get("smiles") == smiles_list:
            return torch.cat([saved["chemberta"].float(), rdkit_mat], dim=-1), fps

    tok, mdl = _get_chemberta(device)
    chunks: list[torch.Tensor] = []
    bs = 256
    with torch.no_grad():
        for i in range(0, len(smiles_list), bs):
            enc = tok(
                smiles_list[i : i + bs],
                padding=True,
                truncation=True,
                max_length=96,
                return_tensors="pt",
            ).to(device)
            out = mdl(**enc).last_hidden_state
            mask = enc["attention_mask"].unsqueeze(-1).float()
            pooled = (out * mask).sum(dim=1) / torch.clamp(mask.sum(dim=1), min=1.0)
            chunks.append(pooled.cpu().to(torch.float16))
    cb_mat = torch.cat(chunks, dim=0)
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        torch.save({"smiles": smiles_list, "chemberta": cb_mat}, cache_path)
    return torch.cat([cb_mat.float(), rdkit_mat], dim=-1), fps


class TrainOnlyLog1pTransform:
    """Strictly train-fitted monotone spectral transform `z = (log(y + tau) - m) / s` with exact Jacobian."""

    def __init__(self) -> None:
        self.tau: torch.Tensor | None = None
        self.mean: torch.Tensor | None = None
        self.std: torch.Tensor | None = None

    def fit(self, y_train: torch.Tensor) -> "TrainOnlyLog1pTransform":
        y_pos = torch.clamp(y_train.float(), min=0.0)
        # Scale tau to 10% of median channel intensity so baseline and peaks are smoothly resolved
        med = torch.quantile(y_pos, 0.75, dim=0)
        tau = torch.clamp(0.10 * med, min=1e-4)
        raw_z = torch.log(y_pos + tau.unsqueeze(0))
        self.tau = tau
        self.mean = raw_z.mean(dim=0)
        self.std = torch.clamp(raw_z.std(dim=0, unbiased=False), min=1e-3)
        return self

    def transform_with_jacobian(self, y: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        assert self.tau is not None and self.mean is not None and self.std is not None
        tau = self.tau.to(y.device)
        mean = self.mean.to(y.device)
        std = self.std.to(y.device)
        y_pos = torch.clamp(y.float(), min=0.0)
        z = (torch.log(y_pos + tau.unsqueeze(0)) - mean.unsqueeze(0)) / std.unsqueeze(0)
        # dz_k / dy_k = 1 / ((y_k + tau_k) * std_k)
        log_jac = -torch.log(y_pos + tau.unsqueeze(0)) - torch.log(std.unsqueeze(0))
        return z, log_jac

    def inverse(self, z: torch.Tensor) -> torch.Tensor:
        assert self.tau is not None and self.mean is not None and self.std is not None
        tau = self.tau.to(z.device)
        mean = self.mean.to(z.device)
        std = self.std.to(z.device)
        raw = torch.clamp(z.float() * std.unsqueeze(0) + mean.unsqueeze(0), max=20.0)
        return torch.clamp(torch.exp(raw) - tau.unsqueeze(0), min=0.0)


def spectral_cosine_and_sid(pred_phys: torch.Tensor, true_phys: torch.Tensor) -> tuple[float, float]:
    """Compute mean Cosine Similarity (up) and Spectral Information Divergence SID (down)."""
    p = torch.clamp(pred_phys.float(), min=0.0) + 1e-6
    q = torch.clamp(true_phys.float(), min=0.0) + 1e-6
    cos = F.cosine_similarity(pred_phys.float(), true_phys.float(), dim=-1).mean().item()
    p_prob = p / p.sum(dim=-1, keepdim=True)
    q_prob = q / q.sum(dim=-1, keepdim=True)
    sid = (p_prob * (p_prob.log() - q_prob.log()) + q_prob * (q_prob.log() - p_prob.log())).sum(dim=-1).mean().item()
    return float(cos), float(sid)


def gaussian_crps(mu: torch.Tensor, std: torch.Tensor, target: torch.Tensor) -> float:
    z = (target - mu) / torch.clamp(std, min=1e-5)
    pdf = torch.exp(-0.5 * z.pow(2)) / math.sqrt(2.0 * math.pi)
    cdf = 0.5 * (1.0 + torch.erf(z / math.sqrt(2.0)))
    crps = std * (z * (2.0 * cdf - 1.0) + 2.0 * pdf - 1.0 / math.sqrt(math.pi))
    return float(crps.mean().item())


def shift_spectrum_bins(y: torch.Tensor, shift_bins: int) -> torch.Tensor:
    """Simulate realistic spectrometer wavenumber calibration jitter along each 512-bin half."""
    if shift_bins == 0:
        return y
    k_half = y.shape[-1] // 2
    parts = []
    for sub in (y[..., :k_half], y[..., k_half:]):
        if shift_bins > 0:
            parts.append(F.pad(sub[..., :-shift_bins], (shift_bins, 0), mode="replicate"))
        else:
            s = -shift_bins
            parts.append(F.pad(sub[..., s:], (0, s), mode="replicate"))
    return torch.cat(parts, dim=-1)


class ClipSpectraContrastive(nn.Module):
    """Symmetric InfoNCE latent contrastive baseline (`CLIP-Spectra`)."""

    def __init__(self, bio_dim: int, spec_dim: int, proj_dim: int = 192) -> None:
        super().__init__()
        self.mol_enc = nn.Sequential(
            nn.LayerNorm(bio_dim),
            nn.Linear(bio_dim, 256),
            nn.GELU(),
            nn.Linear(256, proj_dim),
        )
        self.spec_enc = nn.Sequential(
            nn.LayerNorm(spec_dim),
            nn.Linear(spec_dim, 256),
            nn.GELU(),
            nn.Linear(256, proj_dim),
        )
        self.logit_scale = nn.Parameter(torch.tensor(math.log(14.0)))

    def encode_mol(self, x: torch.Tensor) -> torch.Tensor:
        return F.normalize(self.mol_enc(x), dim=-1)

    def encode_spec(self, y: torch.Tensor) -> torch.Tensor:
        return F.normalize(self.spec_enc(y), dim=-1)

    def loss(self, x: torch.Tensor, y: torch.Tensor) -> torch.Tensor:
        zm = self.encode_mol(x)
        zs = self.encode_spec(y)
        scale = torch.clamp(self.logit_scale.exp(), max=50.0)
        logits = scale * (zm @ zs.T)
        labels = torch.arange(x.shape[0], device=x.device)
        return 0.5 * (F.cross_entropy(logits, labels) + F.cross_entropy(logits.T, labels))


def train_spectral_model(
    mode: str,
    x_tr: torch.Tensor,
    z_tr: torch.Tensor,
    y_tr_phys: torch.Tensor,
    x_va: torch.Tensor,
    z_va: torch.Tensor,
    tf: TrainOnlyLog1pTransform,
    device: torch.device,
    epochs: int = 30,
    batch_size: int = 128,
    hidden_dim: int = 96,
    seed: int = 42,
) -> tuple[SpectralContextualEncoder, nn.Module]:
    torch.manual_seed(seed)
    k_dim = z_tr.shape[1]
    enc = SpectralContextualEncoder(
        bio_dim=x_tr.shape[1], num_channels=k_dim, cond_dim=4, hidden_dim=hidden_dim, num_latents=8
    ).to(device)
    enc.bio_std.fit_tensor(x_tr.to(device), freeze=True)

    if mode in ("mse", "cosine"):
        head: nn.Module = nn.Linear(hidden_dim, 1).to(device)
    elif mode == "indep_gauss":
        head = GaussianDensityHead(hidden_dim=hidden_dim, min_var=2e-2, max_var=16.0).to(device)
    elif mode == "lowrank_mvn":
        head = LowRankMVNDensityHead(hidden_dim=hidden_dim, rank=16, min_var=2e-2, max_var=16.0).to(device)
    elif mode == "banded_lowrank":
        head = BandedLowRankSpectralHead(hidden_dim=hidden_dim, bandwidth=2, rank=16).to(device)
    else:
        raise ValueError(f"Unknown mode: {mode}")

    params = list(enc.parameters()) + list(head.parameters())
    opt = torch.optim.AdamW(params, lr=1.5e-3, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)

    # Modality condition vector indicating joint IR+Raman [1, 1, 0, 0]
    cond_tr = torch.tensor([[1.0, 1.0, 0.0, 0.0]], device=device).expand(x_tr.shape[0], -1)
    cond_va = torch.tensor([[1.0, 1.0, 0.0, 0.0]], device=device).expand(x_va.shape[0], -1)

    best_val = float("inf")
    best_state = None
    n_tr = x_tr.shape[0]

    for ep in range(epochs):
        enc.train()
        head.train()
        perm = torch.randperm(n_tr)
        for i in range(0, n_tr, batch_size):
            idx = perm[i : i + batch_size]
            xb = x_tr[idx].to(device)
            zb = z_tr[idx].to(device)
            yb = y_tr_phys[idx].to(device)
            cb = cond_tr[: xb.shape[0]]

            h = enc(xb, cb)
            if mode == "mse":
                pred_z = head(h).squeeze(-1)
                loss = F.mse_loss(pred_z, zb)
            elif mode == "cosine":
                pred_z = head(h).squeeze(-1)
                pred_p = tf.inverse(pred_z)
                cos_l = 1.0 - F.cosine_similarity(pred_p, yb, dim=-1).mean()
                loss = cos_l + 0.15 * F.mse_loss(pred_z, zb)
            elif mode == "indep_gauss":
                loss = -head.log_prob(h, zb).mean()
            elif mode == "lowrank_mvn":
                loss = -head.log_prob_masked(h, zb, normalize_by_count=True).mean()
            elif mode == "banded_lowrank":
                loss = -head.log_prob(h, zb, normalize_by_count=True).mean()

            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(params, 2.0)
            opt.step()
        sched.step()

        # Validation check every 4 epochs + final epoch
        if (ep + 1) % 4 == 0 or ep == epochs - 1:
            enc.eval()
            head.eval()
            with torch.no_grad():
                h_v = enc(x_va.to(device), cond_va)
                zv = z_va.to(device)
                if mode in ("mse", "cosine"):
                    v_loss = float(F.mse_loss(head(h_v).squeeze(-1), zv).item())
                elif mode == "indep_gauss":
                    v_loss = float((-head.log_prob(h_v, zv).mean()).item())
                elif mode == "lowrank_mvn":
                    v_loss = float((-head.log_prob_masked(h_v, zv, normalize_by_count=True).mean()).item())
                else:
                    v_loss = float((-head.log_prob(h_v, zv, normalize_by_count=True).mean()).item())
            if v_loss < best_val:
                best_val = v_loss
                best_state = (
                    {k: v.detach().cpu().clone() for k, v in enc.state_dict().items()},
                    {k: v.detach().cpu().clone() for k, v in head.state_dict().items()},
                )

    if best_state is not None:
        enc.load_state_dict(best_state[0])
        head.load_state_dict(best_state[1])
    enc.eval()
    head.eval()
    return enc, head


def run_alberts_multimodal_schur(spec_dir: Path, device: torch.device, smoke: bool = False) -> dict[str, Any]:
    """Evaluate cross-modality Schur conditioning (IR -> 13C-NMR + MS/MS) on Alberts et al. (NeurIPS 2024)."""
    dfs = [
        pd.read_parquet(spec_dir / "alberts_multimodal_1.parquet"),
        pd.read_parquet(spec_dir / "alberts_multimodal_2.parquet"),
    ]
    df = pd.concat(dfs, ignore_index=True).drop_duplicates(subset=["smiles"]).reset_index(drop=True)
    smiles = df["smiles"].tolist()

    # Pool 1800-bin IR -> 192 bins; 10000-bin 13C-NMR -> 192 bins; bin positive 20eV MS/MS -> 128 bins (Total K = 512)
    ir_list, cnmr_list, ms_list = [], [], []
    ir_edges = np.linspace(0, 1800, 193, dtype=int)
    c_edges = np.linspace(0, 10000, 193, dtype=int)
    for _, row in df.iterrows():
        ir_arr = np.asarray(row["ir_spectra"], dtype=np.float32)
        ir_p = np.array([ir_arr[ir_edges[j] : ir_edges[j + 1]].mean() for j in range(192)], dtype=np.float32)
        ir_list.append(np.clip(ir_p, 0.0, None))

        c_arr = np.asarray(row["c_nmr_spectra"], dtype=np.float32)
        c_p = np.array([c_arr[c_edges[j] : c_edges[j + 1]].max() for j in range(192)], dtype=np.float32)
        cnmr_list.append(np.clip(c_p, 0.0, None))

        ms_peaks = row["msms_cfmid_positive_20ev"]
        ms_vec = np.zeros((128,), dtype=np.float32)
        for pk in ms_peaks:
            if hasattr(pk, "__len__") and len(pk) >= 2:
                mz, inten = float(pk[0]), float(pk[1])
                b_idx = min(127, max(0, int((mz - 40.0) / 560.0 * 128)))
                ms_vec[b_idx] += max(0.0, inten)
        if ms_vec.max() > 0:
            ms_vec /= ms_vec.max()
        ms_list.append(ms_vec)

    y_all = torch.from_numpy(np.concatenate([np.stack(ir_list), np.stack(cnmr_list), np.stack(ms_list)], axis=1))
    x_all, _ = extract_chemberta_and_rdkit_features(
        smiles, EMBEDDINGS_DIR / "spectroscopy" / "alberts_200_chemberta.pt", device
    )

    tr_idx, va_idx, te_idx = make_scaffold_split(smiles, seed=2026, frac_train=0.70, frac_val=0.10)
    tf = TrainOnlyLog1pTransform().fit(y_all[tr_idx])
    z_tr, _ = tf.transform_with_jacobian(y_all[tr_idx])
    z_va, _ = tf.transform_with_jacobian(y_all[va_idx])
    z_te, _ = tf.transform_with_jacobian(y_all[te_idx])

    enc, head = train_spectral_model(
        "banded_lowrank",
        x_all[tr_idx],
        z_tr,
        y_all[tr_idx],
        x_all[va_idx],
        z_va,
        tf,
        device=device,
        epochs=10 if smoke else 36,
        hidden_dim=128,
        seed=2026,
    )
    assert isinstance(head, BandedLowRankSpectralHead)
    cond_te = torch.tensor([[1.0, 0.0, 1.0, 1.0]], device=device).expand(len(te_idx), -1)
    with torch.no_grad():
        h_te = enc(x_all[te_idx].to(device), cond_te)
        mu0, sig0 = head.full_covariance(h_te)
        var0 = torch.diagonal(sig0, dim1=-2, dim2=-1)

        obs_ir = torch.zeros_like(z_te, dtype=torch.bool, device=device)
        obs_ir[:, :192] = True  # Observe IR only -> condition 13C-NMR + MS/MS!
        post_mu, post_var = head.conditional_posterior(h_te, z_te.to(device), obs_ir)

        zt = z_te.to(device)[:, 192:]
        m0_nmr_ms = mu0[:, 192:]
        v0_nmr_ms = var0[:, 192:]
        mp_nmr_ms = post_mu[:, 192:]
        vp_nmr_ms = post_var[:, 192:]

        nll_0 = float((0.5 * ((zt - m0_nmr_ms).pow(2) / v0_nmr_ms + v0_nmr_ms.log() + math.log(2 * math.pi))).mean().item())
        nll_schur = float((0.5 * ((zt - mp_nmr_ms).pow(2) / vp_nmr_ms + vp_nmr_ms.log() + math.log(2 * math.pi))).mean().item())
        mae_0 = float((zt - m0_nmr_ms).abs().mean().item())
        mae_schur = float((zt - mp_nmr_ms).abs().mean().item())

    return {
        "n_molecules": len(smiles),
        "n_test": int(len(te_idx)),
        "ir_observed_channels": 192,
        "target_nmr_ms_channels": 320,
        "marginal_0_obs": {"nll": nll_0, "mae": mae_0},
        "schur_given_ir": {"nll": nll_schur, "mae": mae_schur},
    }


def run_ramanbench_real_mixtures(spec_dir: Path, device: torch.device, smoke: bool = False) -> dict[str, Any]:
    """Evaluate inverse experimental Raman mixture quantification & POMA-Laplace few-shot calibration
    on `RamanBench` (`sugar_mixtures_low_snr` [4 components] and `bioprocess_substrates` [5 components])."""
    datasets = [
        ("sugar_mixtures_low_snr", spec_dir / "ramanbench_sugar_mixtures_low_snr.parquet", ["Sucrose", "Fructose", "Maltose", "Glucose"]),
        ("bioprocess_substrates", spec_dir / "ramanbench_bioprocess_substrates.parquet", ["EnPump", "Nitrate", "Yeast_Extract", "total_phosphate", "total_sulfate"]),
    ]
    out_summary: dict[str, Any] = {}

    for ds_name, pq_path, target_cols in datasets:
        df = pd.read_parquet(pq_path).dropna(subset=target_cols).reset_index(drop=True)
        spec_cols = [
            c for c in df.columns
            if c not in target_cols and not str(c).startswith("_") and c != "target" and not df[c].isna().any()
        ]
        x_raw = df[spec_cols].to_numpy(dtype=np.float32)
        y_raw = df[target_cols].to_numpy(dtype=np.float32)

        # Pool ~1800-2000 noisy experimental Raman wavenumbers to 256 multi-scale spectral channels + SNV
        n_rows, n_wn = x_raw.shape
        edges = np.linspace(0, n_wn, 257, dtype=int)
        x_pooled = np.stack([x_raw[:, edges[j] : edges[j + 1]].mean(axis=1) for j in range(256)], axis=1)
        # Standard Normal Variate (SNV) per spectrum removes laser power / baseline drift without cross-sample leakage
        row_m = x_pooled.mean(axis=1, keepdims=True)
        row_s = np.clip(x_pooled.std(axis=1, keepdims=True), 1e-4, None)
        x_snv = (x_pooled - row_m) / row_s

        max_n = 900 if smoke else min(4500, n_rows)
        rng0 = np.random.default_rng(2026)
        sub_idx = rng0.choice(n_rows, size=max_n, replace=False)
        x_snv = x_snv[sub_idx]
        y_raw = y_raw[sub_idx]

        seeds = [42] if smoke else [42, 43, 44]
        seed_metrics: dict[str, list[dict[str, float]]] = {
            "pls_chemometrics": [],
            "mlp_mse": [],
            "indep_poma": [],
            "coupled_poma_mvn": [],
            "coupled_poma_laplace": [],
            "fewshot_k32_laplace": [],
            "fewshot_k32_ft_mle": [],
        }

        for sd in seeds:
            rng = np.random.default_rng(sd)
            perm = rng.permutation(len(x_snv))
            n_tr = int(0.70 * len(perm))
            n_va = int(0.15 * len(perm))
            tr, va, te = perm[:n_tr], perm[n_tr : n_tr + n_va], perm[n_tr + n_va :]

            # Train-only target standardization
            ym = y_raw[tr].mean(axis=0, keepdims=True)
            ys = np.clip(y_raw[tr].std(axis=0, keepdims=True), 1e-4, None)
            z_tr = torch.from_numpy((y_raw[tr] - ym) / ys)
            z_va = torch.from_numpy((y_raw[va] - ym) / ys)
            z_te = torch.from_numpy((y_raw[te] - ym) / ys)
            xt_tr = torch.from_numpy(x_snv[tr])
            xt_va = torch.from_numpy(x_snv[va])
            xt_te = torch.from_numpy(x_snv[te])
            k_c = len(target_cols)

            # 1. Classical Chemometrics Baseline: PLSRegression
            pls = PLSRegression(n_components=min(12, xt_tr.shape[1]))
            pls.fit(x_snv[tr], z_tr.numpy())
            pls_pred = pls.predict(x_snv[te])
            pls_res_var = np.clip(np.var(z_va.numpy() - pls.predict(x_snv[va]), axis=0, keepdims=True), 1e-2, None)
            pls_nll = float((0.5 * ((z_te.numpy() - pls_pred) ** 2 / pls_res_var + np.log(pls_res_var) + math.log(2 * math.pi))).mean())
            pls_mae = float(np.abs((pls_pred * ys) - (y_raw[te] - ym)).mean())
            pls_rho = float(np.nanmean([spearmanr(pls_pred[:, j], z_te.numpy()[:, j]).statistic for j in range(k_c)]))
            seed_metrics["pls_chemometrics"].append({"mae": pls_mae, "spearman": pls_rho, "joint_nll": pls_nll})

            # Helper trunk mapping 256-bin Raman spectrum -> (B, K_comp, H)
            def _fit_raman_model(kind: str) -> tuple[nn.Module, nn.Module]:
                torch.manual_seed(sd)
                h_d = 96
                trunk = SpectralContextualEncoder(
                    bio_dim=256, num_channels=k_c, cond_dim=4, hidden_dim=h_d, num_latents=6
                ).to(device)
                trunk.bio_std.fit_tensor(xt_tr.to(device), freeze=True)
                if kind == "mse":
                    hd: nn.Module = LowRankMVNDensityHead(hidden_dim=h_d, rank=min(3, k_c), min_var=1.0, max_var=1.0).to(device)
                elif kind == "indep":
                    hd = GaussianDensityHead(hidden_dim=h_d, min_var=2e-2, max_var=16.0).to(device)
                else:
                    hd = LowRankMVNDensityHead(hidden_dim=h_d, rank=min(3, k_c), min_var=2e-2, max_var=16.0).to(device)

                opt = torch.optim.AdamW(list(trunk.parameters()) + list(hd.parameters()), lr=1.8e-3, weight_decay=2e-4)
                n_ep = 10 if smoke else 32
                for _ in range(n_ep):
                    trunk.train()
                    hd.train()
                    p_idx = torch.randperm(len(xt_tr))
                    for bi in range(0, len(xt_tr), 96):
                        b = p_idx[bi : bi + 96]
                        hb = trunk(xt_tr[b].to(device))
                        zb = z_tr[b].to(device)
                        if kind == "mse":
                            mu_b, _, _ = hd(hb)
                            loss = F.mse_loss(mu_b, zb)
                        elif kind == "indep":
                            loss = -hd.log_prob(hb, zb).mean()
                        else:
                            loss = -hd.log_prob_masked(hb, zb, normalize_by_count=True).mean()
                        opt.zero_grad()
                        loss.backward()
                        opt.step()
                trunk.eval()
                hd.eval()
                return trunk, hd

            for m_key, k_tag in [("mlp_mse", "mse"), ("indep_poma", "indep"), ("coupled_poma_mvn", "mvn")]:
                trk, hd = _fit_raman_model(k_tag)
                with torch.no_grad():
                    hte = trk(xt_te.to(device))
                    zt = z_te.to(device)
                    if k_tag == "indep":
                        mu_p, var_p = hd(hte)
                        jnll = float((-hd.log_prob(hte, zt).mean()).item())
                    else:
                        mu_p, var_p, _ = hd(hte)
                        jnll = float((-hd.log_prob_masked(hte, zt, normalize_by_count=True).mean()).item())
                    pred_np = mu_p.cpu().numpy()
                    mae_v = float(np.abs((pred_np - z_te.numpy()) * ys).mean())
                    rho_v = float(np.nanmean([spearmanr(pred_np[:, j], z_te.numpy()[:, j]).statistic for j in range(k_c)]))
                seed_metrics[m_key].append({"mae": mae_v, "spearman": rho_v, "joint_nll": jnll})

                if k_tag == "mvn":
                    # Equip with PretrainAnchoredLaplaceHead calibrated on validation fold
                    lap = PretrainAnchoredLaplaceHead(hd, prior_precision=2.5).to(device)
                    with torch.no_grad():
                        hva = trk(xt_va.to(device))
                    lap.fit_laplace(
                        hva, z_va.to(device), torch.ones_like(z_va, dtype=torch.bool, device=device),
                        update_mean=False, calibrate_scale=True,
                    )
                    with torch.no_grad():
                        lp_lap = lap.log_prob_masked(
                            hte, zt, torch.ones_like(zt, dtype=torch.bool, device=device), normalize_by_count=True
                        )
                        mu_l = lap.decompose_uncertainty(hte)["mu"]
                        pred_l = mu_l.cpu().numpy()
                        mae_l = float(np.abs((pred_l - z_te.numpy()) * ys).mean())
                        rho_l = float(np.nanmean([spearmanr(pred_l[:, j], z_te.numpy()[:, j]).statistic for j in range(k_c)]))
                    seed_metrics["coupled_poma_laplace"].append(
                        {"mae": mae_l, "spearman": rho_l, "joint_nll": float((-lp_lap.mean()).item())}
                    )

                    # Simulate instrument baseline/gain drift on test set -> k=32 closed-form POMA-Laplace vs MLE FT
                    drift_z = z_va[:32].to(device) * 1.25 + 0.35
                    drift_te = z_te.to(device) * 1.25 + 0.35
                    lap_k32 = PretrainAnchoredLaplaceHead(hd, prior_precision=2.0).to(device)
                    with torch.no_grad():
                        h_cal = trk(xt_va[:32].to(device))
                    lap_k32.fit_laplace(
                        h_cal, drift_z, torch.ones_like(drift_z, dtype=torch.bool, device=device),
                        update_mean=True, calibrate_scale=True,
                    )
                    with torch.no_grad():
                        nll_k32_lap = float(
                            (-lap_k32.log_prob_masked(hte, drift_te, torch.ones_like(drift_te, dtype=torch.bool), normalize_by_count=True).mean()).item()
                        )
                        mu_k32_lap = lap_k32.decompose_uncertainty(hte)["mu"].cpu().numpy()
                        mae_k32_lap = float(np.abs((mu_k32_lap - drift_te.cpu().numpy()) * ys).mean())
                    # Unregularized k=32 gradient fine-tuning comparator
                    import copy
                    hd_ft = copy.deepcopy(hd)
                    opt_ft = torch.optim.Adam(hd_ft.parameters(), lr=5e-3)
                    hd_ft.train()
                    for _ in range(35):
                        loss_ft = -hd_ft.log_prob_masked(h_cal.detach(), drift_z, normalize_by_count=True).mean()
                        opt_ft.zero_grad()
                        loss_ft.backward()
                        opt_ft.step()
                    hd_ft.eval()
                    with torch.no_grad():
                        nll_k32_mle = float((-hd_ft.log_prob_masked(hte, drift_te, normalize_by_count=True).mean()).item())
                        mu_k32_mle = hd_ft(hte)[0].cpu().numpy()
                        mae_k32_mle = float(np.abs((mu_k32_mle - drift_te.cpu().numpy()) * ys).mean())
                    seed_metrics["fewshot_k32_laplace"].append({"mae": mae_k32_lap, "spearman": rho_l, "joint_nll": nll_k32_lap})
                    seed_metrics["fewshot_k32_ft_mle"].append({"mae": mae_k32_mle, "spearman": rho_l, "joint_nll": nll_k32_mle})

        agg: dict[str, Any] = {"n_spectra_evaluated": int(len(x_snv)), "n_components": len(target_cols), "methods": {}}
        for mk, mlist in seed_metrics.items():
            agg["methods"][mk] = {
                metric: float(np.mean([r[metric] for r in mlist])) for metric in mlist[0]
            }
            for metric in mlist[0]:
                agg["methods"][mk][f"{metric}_se"] = float(np.std([r[metric] for r in mlist], ddof=0) / math.sqrt(len(mlist)))
        out_summary[ds_name] = agg

    return out_summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Track A: Vibrational IR/Raman & Mixture Spectroscopy Benchmark")
    parser.add_argument("--smoke-test", action="store_true", help="Fast verification pass (<25s)")
    parser.add_argument("--device", type=str, default="cuda" if torch.cuda.is_available() else "cpu")
    args = parser.parse_args()

    t0 = time.time()
    device = torch.device(args.device)
    spec_dir = download_spectroscopy(RAW_DATA_DIR)

    df_qm9s = pd.read_parquet(spec_dir / "qm9s_ir_raman_subset.parquet")
    if args.smoke_test:
        df_qm9s = df_qm9s.iloc[:420].reset_index(drop=True)
    else:
        df_qm9s = df_qm9s.iloc[:3600].reset_index(drop=True)

    smiles_list = df_qm9s["smiles"].tolist()
    ir_mat = np.stack(df_qm9s["ir_512"].to_list(), axis=0).astype(np.float32)
    ram_mat = np.stack(df_qm9s["raman_512"].to_list(), axis=0).astype(np.float32)
    y_joint_phys = torch.from_numpy(np.concatenate([ir_mat, ram_mat], axis=1))  # (N, 1024)
    wavenumbers_512 = np.linspace(500.0, 4000.0, 512, dtype=np.float32)

    print(f"[Track A] Loaded {len(smiles_list)} aligned QM9S IR+Raman molecules (K = {y_joint_phys.shape[1]} bins) on {device}.")
    x_mol, mol_fps = extract_chemberta_and_rdkit_features(
        smiles_list, EMBEDDINGS_DIR / "spectroscopy" / f"qm9s_{len(smiles_list)}_chemberta.pt", device
    )

    seeds = [42] if args.smoke_test else [42, 43, 44]
    epochs = 8 if args.smoke_test else 28

    forward_records: dict[str, list[dict[str, float]]] = {
        m: [] for m in ["mse", "cosine", "indep_gauss", "lowrank_mvn", "banded_lowrank"]
    }
    schur_records: dict[str, list[dict[str, float]]] = {
        "solvent_0_obs": [],
        "solvent_lowrank_mvn_schur": [],
        "solvent_banded_lowrank_schur": [],
        "raman_to_ir_0_obs": [],
        "raman_to_ir_lowrank_mvn_schur": [],
        "raman_to_ir_banded_lowrank_schur": [],
    }
    retrieval_records: dict[str, list[dict[str, float]]] = {
        "cosine_forward_dual": [],
        "clip_contrastive_dual": [],
        "indep_gauss_dual": [],
        "poma_banded_pmi_ir_only": [],
        "poma_banded_pmi_raman_only": [],
        "poma_banded_pmi_dual": [],
    }

    saved_for_downstream: dict[str, Any] = {}

    for sd in seeds:
        tr_idx, va_idx, te_idx = make_scaffold_split(smiles_list, seed=sd)
        tf = TrainOnlyLog1pTransform().fit(y_joint_phys[tr_idx])
        z_tr, _ = tf.transform_with_jacobian(y_joint_phys[tr_idx])
        z_va, _ = tf.transform_with_jacobian(y_joint_phys[va_idx])
        z_te, jac_te = tf.transform_with_jacobian(y_joint_phys[te_idx])
        y_te_phys = y_joint_phys[te_idx].to(device)
        z_te_d = z_te.to(device)
        jac_te_d = jac_te.to(device)

        # Shift-jittered test spectra (±1 bin ≈ ±6.8 cm^-1 and ±2 bins ≈ ±13.7 cm^-1)
        y_shift1 = shift_spectrum_bins(y_joint_phys[te_idx], shift_bins=1)
        z_sh1, jac_sh1 = tf.transform_with_jacobian(y_shift1)
        y_shift2 = shift_spectrum_bins(y_joint_phys[te_idx], shift_bins=2)
        z_sh2, jac_sh2 = tf.transform_with_jacobian(y_shift2)

        cond_te = torch.tensor([[1.0, 1.0, 0.0, 0.0]], device=device).expand(len(te_idx), -1)
        trained_models: dict[str, tuple[SpectralContextualEncoder, nn.Module]] = {}

        for m_name in ["mse", "cosine", "indep_gauss", "lowrank_mvn", "banded_lowrank"]:
            enc, hd = train_spectral_model(
                m_name,
                x_mol[tr_idx],
                z_tr,
                y_joint_phys[tr_idx],
                x_mol[va_idx],
                z_va,
                tf,
                device=device,
                epochs=epochs,
                seed=sd,
            )
            trained_models[m_name] = (enc, hd)

            with torch.no_grad():
                h_te = enc(x_mol[te_idx].to(device), cond_te)
                if m_name in ("mse", "cosine"):
                    mu_z = hd(h_te).squeeze(-1)
                    std_z = torch.ones_like(mu_z)
                    lp_z = -0.5 * ((z_te_d - mu_z).pow(2) + math.log(2.0 * math.pi))
                    nll_trans = float((-lp_z.mean()).item())
                    nll_phys = float((-(lp_z + jac_te_d).mean()).item())
                    nll_sh1 = float((0.5 * ((z_sh1.to(device) - mu_z).pow(2) + math.log(2 * math.pi)) - jac_sh1.to(device)).mean().item())
                    nll_sh2 = float((0.5 * ((z_sh2.to(device) - mu_z).pow(2) + math.log(2 * math.pi)) - jac_sh2.to(device)).mean().item())
                elif m_name == "indep_gauss":
                    mu_z, var_z = hd(h_te)
                    std_z = torch.sqrt(var_z)
                    nll_trans = float((-hd.log_prob(h_te, z_te_d).mean()).item())
                    nll_phys = float((-hd.log_prob(h_te, z_te_d, log_jacobian=jac_te_d).mean()).item())
                    nll_sh1 = float((-hd.log_prob(h_te, z_sh1.to(device), log_jacobian=jac_sh1.to(device)).mean()).item())
                    nll_sh2 = float((-hd.log_prob(h_te, z_sh2.to(device), log_jacobian=jac_sh2.to(device)).mean()).item())
                elif m_name == "lowrank_mvn":
                    mu_z, var_z, u_z = hd(h_te)
                    std_z = torch.sqrt(var_z + u_z.pow(2).sum(dim=-1))
                    lp_t = hd.log_prob_masked(h_te, z_te_d, normalize_by_count=True)
                    nll_trans = float((-lp_t.mean()).item())
                    nll_phys = float((-(lp_t + jac_te_d.mean(dim=-1)).mean()).item())
                    nll_sh1 = float((-(hd.log_prob_masked(h_te, z_sh1.to(device), normalize_by_count=True) + jac_sh1.to(device).mean(dim=-1)).mean()).item())
                    nll_sh2 = float((-(hd.log_prob_masked(h_te, z_sh2.to(device), normalize_by_count=True) + jac_sh2.to(device).mean(dim=-1)).mean()).item())
                else:
                    mu_z, std_z = hd.marginal_std(h_te)
                    nll_trans = float((-hd.log_prob(h_te, z_te_d, normalize_by_count=True).mean()).item())
                    nll_phys = float((-hd.log_prob(h_te, z_te_d, log_jacobian=jac_te_d, normalize_by_count=True).mean()).item())
                    nll_sh1 = float((-hd.log_prob(h_te, z_sh1.to(device), log_jacobian=jac_sh1.to(device), normalize_by_count=True).mean()).item())
                    nll_sh2 = float((-hd.log_prob(h_te, z_sh2.to(device), log_jacobian=jac_sh2.to(device), normalize_by_count=True).mean()).item())

                pred_phys = tf.inverse(mu_z)
                cos_v, sid_v = spectral_cosine_and_sid(pred_phys, y_te_phys)
                crps_v = gaussian_crps(mu_z, std_z, z_te_d)
                forward_records[m_name].append(
                    {
                        "cosine": cos_v,
                        "sid": sid_v,
                        "transformed_nll": nll_trans,
                        "physical_nll": nll_phys,
                        "crps": crps_v,
                        "shift_7cm1_phys_nll": nll_sh1,
                        "shift_14cm1_phys_nll": nll_sh2,
                    }
                )

        # Exp A2: Zero-retraining Schur conditioning on held-out scaffold molecules (cap 160 test molecules for dense Schur)
        n_sch = min(len(te_idx), 160)
        z_sub = z_te_d[:n_sch]
        # Mask 1: Aqueous H2O IR windows (1550-1720 cm^-1 and 3150-3650 cm^-1 in first 512 IR channels, Raman unobserved!)
        water_ir = ((wavenumbers_512 >= 1550.0) & (wavenumbers_512 <= 1720.0)) | (
            (wavenumbers_512 >= 3150.0) & (wavenumbers_512 <= 3650.0)
        )
        obs_solv = torch.zeros((n_sch, 1024), dtype=torch.bool, device=device)
        obs_solv[:, :512] = torch.from_numpy(~water_ir).to(device)
        eval_solv = torch.zeros((1024,), dtype=torch.bool, device=device)
        eval_solv[:512] = torch.from_numpy(water_ir).to(device)

        # Mask 2: Observe full Raman (512..1024) -> Condition full IR (0..512)!
        obs_ram = torch.zeros((n_sch, 1024), dtype=torch.bool, device=device)
        obs_ram[:, 512:] = True

        with torch.no_grad():
            enc_b, hd_b = trained_models["banded_lowrank"]
            enc_m, hd_m = trained_models["lowrank_mvn"]
            assert isinstance(hd_b, BandedLowRankSpectralHead) and isinstance(hd_m, LowRankMVNDensityHead)
            hb = enc_b(x_mol[te_idx[:n_sch]].to(device), cond_te[:n_sch])
            hm = enc_m(x_mol[te_idx[:n_sch]].to(device), cond_te[:n_sch])

            mu_b0, sig_b0 = hd_b.full_covariance(hb)
            var_b0 = torch.diagonal(sig_b0, dim1=-2, dim2=-1)

            def _eval_slice(m_pred: torch.Tensor, v_pred: torch.Tensor, sl_mask: torch.Tensor) -> dict[str, float]:
                zm = z_sub[:, sl_mask]
                mp = m_pred[:, sl_mask]
                vp = torch.clamp(v_pred[:, sl_mask], min=1e-5)
                nll = float((0.5 * ((zm - mp).pow(2) / vp + vp.log() + math.log(2 * math.pi))).mean().item())
                mae = float((zm - mp).abs().mean().item())
                return {"nll": nll, "mae": mae}

            schur_records["solvent_0_obs"].append(_eval_slice(mu_b0, var_b0, eval_solv))
            pm_m_solv, pv_m_solv = hd_m.conditional_posterior(hm, z_sub, obs_solv)
            schur_records["solvent_lowrank_mvn_schur"].append(_eval_slice(pm_m_solv, pv_m_solv, eval_solv))
            pm_b_solv, pv_b_solv = hd_b.conditional_posterior(hb, z_sub, obs_solv)
            schur_records["solvent_banded_lowrank_schur"].append(_eval_slice(pm_b_solv, pv_b_solv, eval_solv))

            ir_mask = torch.zeros((1024,), dtype=torch.bool, device=device)
            ir_mask[:512] = True
            schur_records["raman_to_ir_0_obs"].append(_eval_slice(mu_b0, var_b0, ir_mask))
            pm_m_ram, pv_m_ram = hd_m.conditional_posterior(hm, z_sub, obs_ram)
            schur_records["raman_to_ir_lowrank_mvn_schur"].append(_eval_slice(pm_m_ram, pv_m_ram, ir_mask))
            pm_b_ram, pv_b_ram = hd_b.conditional_posterior(hb, z_sub, obs_ram)
            schur_records["raman_to_ir_banded_lowrank_schur"].append(_eval_slice(pm_b_ram, pv_b_ram, ir_mask))

        # Exp A3: Held-out scaffold candidate retrieval (pool size M = min(len(te_idx), 200))
        m_pool = min(len(te_idx), 200)
        pool_te_idx = te_idx[:m_pool]
        z_pool = z_te_d[:m_pool]
        y_pool = y_te_phys[:m_pool]
        fps_pool = [mol_fps[idx] for idx in pool_te_idx]

        # Train CLIP-Spectra Contrastive baseline on exact same split
        torch.manual_seed(sd)
        clip_m = ClipSpectraContrastive(x_mol.shape[1], 1024).to(device)
        x_mean = x_mol[tr_idx].mean(dim=0, keepdim=True).to(device)
        x_std = torch.clamp(x_mol[tr_idx].std(dim=0, keepdim=True), min=1e-4).to(device)
        opt_c = torch.optim.AdamW(clip_m.parameters(), lr=1.5e-3, weight_decay=1e-4)
        for _ in range(epochs):
            clip_m.train()
            pm = torch.randperm(len(tr_idx))
            for bi in range(0, len(tr_idx), 96):
                b = pm[bi : bi + 96]
                loss_c = clip_m.loss((x_mol[tr_idx[b]].to(device) - x_mean) / x_std, z_tr[b].to(device))
                opt_c.zero_grad()
                loss_c.backward()
                opt_c.step()
        clip_m.eval()

        with torch.no_grad():
            enc_cos, hd_cos = trained_models["cosine"]
            enc_ig, hd_ig = trained_models["indep_gauss"]
            enc_bl, hd_bl = trained_models["banded_lowrank"]
            assert isinstance(hd_ig, GaussianDensityHead) and isinstance(hd_bl, BandedLowRankSpectralHead)

            h_cos_p = enc_cos(x_mol[pool_te_idx].to(device), cond_te[:m_pool])
            pred_cos_phys = tf.inverse(hd_cos(h_cos_p).squeeze(-1))  # (M, 1024)
            h_ig_p = enc_ig(x_mol[pool_te_idx].to(device), cond_te[:m_pool])
            h_bl_p = enc_bl(x_mol[pool_te_idx].to(device), cond_te[:m_pool])

            zm_pool = clip_m.encode_mol((x_mol[pool_te_idx].to(device) - x_mean) / x_std)
            zs_pool = clip_m.encode_spec(z_pool)
            sim_clip = zs_pool @ zm_pool.T  # (M_query, M_cand)

            p_norm = F.normalize(pred_cos_phys, dim=-1)
            q_norm = F.normalize(y_pool, dim=-1)
            sim_cos = q_norm @ p_norm.T

            sim_ig = torch.zeros((m_pool, m_pool), device=device)
            sim_bl_dual = torch.zeros((m_pool, m_pool), device=device)
            sim_bl_ir = torch.zeros((m_pool, m_pool), device=device)
            sim_bl_ram = torch.zeros((m_pool, m_pool), device=device)

            # Sub-heads via slice evaluation for IR-only (0..512) & Raman-only (512..1024)
            mu_bl_all, r_diag_all, r_sub_all, u_all = hd_bl(h_bl_p)
            mu_hub = mu_bl_all.mean(dim=0)

            def _banded_slice_pmi(lo: int, hi: int, y_q: torch.Tensor) -> torch.Tensor:
                k_s = hi - lo
                mu_s = mu_bl_all[:, lo:hi]
                rd_s = r_diag_all[:, lo:hi]
                rs_s = r_sub_all[:, lo:hi, :].clone()
                for m_b in range(1, rs_s.shape[-1] + 1):
                    rs_s[:, :m_b, m_b - 1] = 0.0
                u_s = u_all[:, lo:hi, :]

                def _lp(target_vec: torch.Tensor) -> torch.Tensor:
                    diff = target_vec.unsqueeze(0) - mu_s
                    w = BandedLowRankSpectralHead.apply_r_band(diff, rd_s, rs_s).float()
                    v = BandedLowRankSpectralHead.apply_r_band(u_s, rd_s, rs_s).float()
                    cap = torch.eye(u_s.shape[-1], device=device).unsqueeze(0) + torch.bmm(v.transpose(1, 2), v)
                    chol = torch.linalg.cholesky(cap)
                    ldet = -2.0 * rd_s.float().log().sum(dim=-1) + 2.0 * torch.diagonal(chol, dim1=-2, dim2=-1).log().sum(dim=-1)
                    vtw = torch.bmm(v.transpose(1, 2), w.unsqueeze(-1))
                    mahal = torch.clamp(w.pow(2).sum(dim=-1) - (vtw * torch.cholesky_solve(vtw, chol)).sum(dim=(1, 2)), min=0.0)
                    return -0.5 * (mahal + ldet + k_s * math.log(2 * math.pi)) / float(k_s)

                return _lp(y_q[lo:hi]) - 0.35 * _lp(mu_hub[lo:hi])

            for qi in range(m_pool):
                yq = z_pool[qi]
                sim_ig[qi] = hd_ig.log_prob(h_ig_p, yq.unsqueeze(0).expand(m_pool, -1)).mean(dim=-1)
                sim_bl_dual[qi] = hd_bl.score_candidates_pmi(h_bl_p, yq, alpha_marg=0.35)
                sim_bl_ir[qi] = _banded_slice_pmi(0, 512, yq)
                sim_bl_ram[qi] = _banded_slice_pmi(512, 1024, yq)

            def _ret_stats(score_mat: torch.Tensor) -> dict[str, float]:
                ranks = torch.argsort(score_mat, dim=-1, descending=True)
                gt = torch.arange(m_pool, device=device).unsqueeze(-1)
                h1 = float((ranks[:, :1] == gt).any(dim=-1).float().mean().item())
                h5 = float((ranks[:, :5] == gt).any(dim=-1).float().mean().item())
                h10 = float((ranks[:, :10] == gt).any(dim=-1).float().mean().item())
                top1_idx = ranks[:, 0].cpu().tolist()
                tan1 = float(np.mean([DataStructs.TanimotoSimilarity(fps_pool[q], fps_pool[top1_idx[q]]) for q in range(m_pool)]))
                return {"hit_at_1": h1, "hit_at_5": h5, "hit_at_10": h10, "tanimoto_at_1": tan1}

            retrieval_records["cosine_forward_dual"].append(_ret_stats(sim_cos))
            retrieval_records["clip_contrastive_dual"].append(_ret_stats(sim_clip))
            retrieval_records["indep_gauss_dual"].append(_ret_stats(sim_ig))
            retrieval_records["poma_banded_pmi_ir_only"].append(_ret_stats(sim_bl_ir))
            retrieval_records["poma_banded_pmi_raman_only"].append(_ret_stats(sim_bl_ram))
            retrieval_records["poma_banded_pmi_dual"].append(_ret_stats(sim_bl_dual))

        if sd == seeds[0]:
            saved_for_downstream = {
                "tr_idx": tr_idx,
                "te_idx": te_idx,
                "tf": tf,
                "enc_bl": trained_models["banded_lowrank"][0],
                "hd_bl": trained_models["banded_lowrank"][1],
                "enc_mse": trained_models["mse"][0],
                "hd_mse": trained_models["mse"][1],
            }

    # Exp A3b: De Novo / Perturbed-Isomer Exact-Target SELFIES MH Elucidation on Seed 0
    te0 = saved_for_downstream["te_idx"]
    tf0: TrainOnlyLog1pTransform = saved_for_downstream["tf"]
    enc_bl0: SpectralContextualEncoder = saved_for_downstream["enc_bl"]
    hd_bl0: BandedLowRankSpectralHead = saved_for_downstream["hd_bl"]

    alphabet = sorted(sf.get_semantic_robust_alphabet() & {"[C]", "[=C]", "[#C]", "[N]", "[=N]", "[#N]", "[O]", "[=O]", "[F]", "[Ring1]", "[Branch1]"})
    if len(alphabet) < 6:
        alphabet = ["[C]", "[=C]", "[N]", "[O]", "[=O]", "[Ring1]", "[Branch1]"]

    n_mh_queries = 6 if args.smoke_test else 20
    n_mh_steps = 25 if args.smoke_test else 90
    mh_stats: dict[str, list[dict[str, float]]] = {"exact_mh": [], "uncorrected_gibbs": [], "cosine_greedy": []}

    for qi in range(min(n_mh_queries, len(te0))):
        true_i = int(te0[qi])
        true_smi = smiles_list[true_i]
        true_fp = mol_fps[true_i]
        true_z, _ = tf0.transform_with_jacobian(y_joint_phys[true_i : true_i + 1])
        true_z_d = true_z[0].to(device)
        true_y_d = y_joint_phys[true_i].to(device)
        true_heavy = Chem.MolFromSmiles(true_smi).GetNumHeavyAtoms()

        # Initialize from a different molecule of similar heavy-atom count in test pool (3-4 edits away)
        cand_seeds = [int(j) for j in te0 if int(j) != true_i and DataStructs.TanimotoSimilarity(true_fp, mol_fps[int(j)]) < 0.45]
        seed_smi = smiles_list[cand_seeds[qi % len(cand_seeds)]] if cand_seeds else "CCC(=O)O"
        seed_toks = tuple(sf.split_selfies(sf.encoder(seed_smi)))

        feat_cache: dict[str, torch.Tensor] = {}

        def _toks_to_smi(toks: tuple[str, ...]) -> str:
            try:
                s = sf.decoder("".join(toks))
                m = Chem.MolFromSmiles(s) if s else None
                return Chem.MolToSmiles(m) if m is not None and m.GetNumHeavyAtoms() >= 2 else "CC"
            except Exception:
                return "CC"

        def _score_log_target(states: list[object]) -> torch.Tensor:
            smis = [_toks_to_smi(st) for st in states]  # type: ignore[arg-type]
            missing = [s for s in set(smis) if s not in feat_cache]
            if missing:
                f_new, _ = extract_chemberta_and_rdkit_features(missing, None, device)
                for s_m, fv in zip(missing, f_new):
                    feat_cache[s_m] = fv
            xb = torch.stack([feat_cache[s] for s in smis], dim=0).to(device)
            cb = torch.tensor([[1.0, 1.0, 0.0, 0.0]], device=device).expand(len(smis), -1)
            with torch.no_grad():
                hb = enc_bl0(xb, cb)
                lp_spec = hd_bl0.log_prob(hb, true_z_d.unsqueeze(0).expand(len(smis), -1), normalize_by_count=True)
            # Soft chemical heavy-atom mass prior around precursor size
            priors = []
            for s in smis:
                m = Chem.MolFromSmiles(s)
                ha = m.GetNumHeavyAtoms() if m is not None else 2
                priors.append(-0.35 * abs(ha - true_heavy))
            return torch.tensor(priors, device=device, dtype=torch.float32) + 4.0 * lp_spec

        def _propose_selfies(curr: object, gen: torch.Generator) -> tuple[object, float]:
            toks = list(curr)  # type: ignore[arg-type]
            pos = int(torch.randint(0, len(toks), (1,), generator=gen).item())
            new_tok = alphabet[int(torch.randint(0, len(alphabet), (1,), generator=gen).item())]
            toks[pos] = new_tok
            return tuple(toks), 0.0  # Symmetric uniform substitution -> log_hastings_q == 0

        res_mh = spectral_exact_mh_chain(seed_toks, _propose_selfies, _score_log_target, n_steps=n_mh_steps, mh_correct=True, rng_seed=100 + qi)
        res_ug = spectral_exact_mh_chain(seed_toks, _propose_selfies, _score_log_target, n_steps=n_mh_steps, mh_correct=False, rng_seed=100 + qi)

        for key_m, r_obj in [("exact_mh", res_mh), ("uncorrected_gibbs", res_ug)]:
            best_smi = _toks_to_smi(r_obj["best_state"])  # type: ignore[arg-type]
            bm = Chem.MolFromSmiles(best_smi)
            bfp = AllChem.GetMorganFingerprintAsBitVect(bm, 2, nBits=512)
            mh_stats[key_m].append(
                {
                    "best_log_target": float(r_obj["best_log_target"]),
                    "mean_log_target": float(r_obj["mean_log_target"]),
                    "best_tanimoto": float(DataStructs.TanimotoSimilarity(true_fp, bfp)),
                    "validity": 1.0 if bm is not None else 0.0,
                }
            )

        # Cosine-greedy comparator under identical call budget
        gen_g = torch.Generator().manual_seed(100 + qi)
        curr_g = seed_toks
        best_g = curr_g
        best_cos = -1.0
        g_lps = []
        for _ in range(n_mh_steps):
            prop_g, _ = _propose_selfies(curr_g, gen_g)
            smi_g = _toks_to_smi(prop_g)  # type: ignore[arg-type]
            lp_g = float(_score_log_target([prop_g])[0].item())
            with torch.no_grad():
                hg = enc_bl0(feat_cache[smi_g].unsqueeze(0).to(device), torch.tensor([[1.0, 1.0, 0.0, 0.0]], device=device))
                mu_g, _, _, _ = hd_bl0(hg)
                cos_g = float(F.cosine_similarity(tf0.inverse(mu_g)[0], true_y_d, dim=-1).item())
            if cos_g >= best_cos:
                curr_g = prop_g
                best_g = prop_g
                best_cos = cos_g
            g_lps.append(lp_g)
        bm_g = Chem.MolFromSmiles(_toks_to_smi(best_g))
        bfp_g = AllChem.GetMorganFingerprintAsBitVect(bm_g, 2, nBits=512)
        mh_stats["cosine_greedy"].append(
            {
                "best_log_target": float(max(g_lps)),
                "mean_log_target": float(np.mean(g_lps)),
                "best_tanimoto": float(DataStructs.TanimotoSimilarity(true_fp, bfp_g)),
                "validity": 1.0,
            }
        )

    # Exp A4a: Controlled QM9S 2/3-Component Beer-Lambert Mixture Deconvolution (M = 16 candidate library)
    n_mix_trials = 15 if args.smoke_test else 60
    rng_mix = np.random.default_rng(2026)
    mix_methods: dict[str, list[dict[str, float]]] = {"nnls_unweighted": [], "poma_heteroscedastic_gls": []}
    with torch.no_grad():
        n_lib = min(len(te0), 96)
        h_lib = enc_bl0(x_mol[te0[:n_lib]].to(device), torch.tensor([[1.0, 1.0, 0.0, 0.0]], device=device).expand(n_lib, -1))
        mu_lib_z, sig_lib_z = hd_bl0.full_covariance(h_lib)
        var_lib_z = torch.diagonal(sig_lib_z, dim1=-2, dim2=-1)
        pred_pure_phys = tf0.inverse(mu_lib_z).cpu()
        # Delta-method physical-space variance: Var(T^{-1}(Z)) ≈ (d T^{-1}/dZ)^2 Var(Z) = ((y + tau) * std)^2 Var(Z)
        d_inv_dz = (pred_pure_phys + tf0.tau.unsqueeze(0)) * tf0.std.unsqueeze(0)
        pred_pure_var_phys = (d_inv_dz.pow(2) * var_lib_z.cpu()).clamp(min=1e-6)
        true_pure_phys = y_joint_phys[te0[:n_lib]]

    for _ in range(n_mix_trials):
        cand_sub = rng_mix.choice(n_lib, size=16, replace=False)
        n_active = int(rng_mix.choice([2, 3]))
        active_loc = rng_mix.choice(16, size=n_active, replace=False)
        raw_w = rng_mix.dirichlet(np.ones(n_active) * 2.0).astype(np.float32)
        w_true = np.zeros((16,), dtype=np.float32)
        w_true[active_loc] = raw_w

        # Ground-truth experimental mixture from true DFT spectra + heteroscedastic + baseline fluorescence noise
        clean_mix = (torch.from_numpy(w_true).unsqueeze(-1) * true_pure_phys[cand_sub]).sum(dim=0)
        het_std = 0.06 * clean_mix + 0.015 * float(clean_mix.max().item())
        # Localized artifact spike simulating cosmic ray / solvent interference on 20 bins
        artifact = torch.zeros_like(clean_mix)
        spk = int(rng_mix.integers(40, 980))
        artifact[spk : spk + 16] = 0.35 * float(clean_mix.max().item())
        y_mix_obs = torch.clamp(clean_mix + het_std * torch.randn_like(clean_mix) + artifact, min=0.0)

        w_nnls = deconvolve_beer_lambert_mixture(
            y_mix_obs, pred_pure_phys[cand_sub], pure_vars=None, l1_penalty=5e-3, sum_to_one=True
        ).numpy()
        w_poma = deconvolve_beer_lambert_mixture(
            y_mix_obs, pred_pure_phys[cand_sub], pure_vars=pred_pure_var_phys[cand_sub], l1_penalty=5e-3, sum_to_one=True
        ).numpy()

        gt_active = w_true > 0.05
        for tag_m, w_hat in [("nnls_unweighted", w_nnls), ("poma_heteroscedastic_gls", w_poma)]:
            pred_act = w_hat > 0.08
            tp = float(np.sum(gt_active & pred_act))
            fp = float(np.sum((~gt_active) & pred_act))
            fn = float(np.sum(gt_active & (~pred_act)))
            f1 = (2.0 * tp) / max(2.0 * tp + fp + fn, 1.0)
            mix_methods[tag_m].append({"weight_mae": float(np.abs(w_hat - w_true).mean()), "component_f1": f1})

    # Exp A5: Functional-group -> Wavenumber Counterfactual KL Attribution `D_{i->nu}` on IR (500-4000 cm^-1)
    from sklearn.metrics import roc_auc_score

    enc_mse0: SpectralContextualEncoder = saved_for_downstream["enc_mse"]
    hd_mse0: nn.Module = saved_for_downstream["hd_mse"]
    fg_start = x_mol.shape[1] - 7  # 4 SMARTS group counts sit at indices [-7:-3]
    attrib_results: dict[str, Any] = {}

    with torch.no_grad():
        x_te0 = x_mol[te0[:160]].clone().to(device)
        c_te0 = torch.tensor([[1.0, 1.0, 0.0, 0.0]], device=device).expand(x_te0.shape[0], -1)
        h_orig = enc_bl0(x_te0, c_te0)
        mu0_b, sig0_b = hd_bl0.full_covariance(h_orig)
        var0_b = torch.diagonal(sig0_b, dim1=-2, dim2=-1)[:, :512]
        mu0_ir = mu0_b[:, :512]
        mu0_mse = hd_mse0(enc_mse0(x_te0, c_te0)).squeeze(-1)[:, :512]

        for g_idx, (g_name, (_, (wn_lo, wn_hi))) in enumerate(SMARTS_GROUPS.items()):
            col_i = fg_start + g_idx
            present = x_te0[:, col_i] > 0.5
            if int(present.sum().item()) < 5:
                continue
            x_cf = x_te0.clone()
            x_cf[:, col_i] = 0.0  # Counterfactually ablate functional group i!
            h_cf = enc_bl0(x_cf, c_te0)
            muc_b, sigc_b = hd_bl0.full_covariance(h_cf)
            varc_b = torch.diagonal(sigc_b, dim1=-2, dim2=-1)[:, :512]
            muc_ir = muc_b[:, :512]
            muc_mse = hd_mse0(enc_mse0(x_cf, c_te0)).squeeze(-1)[:, :512]

            # Exact univariate Gaussian KL D_{i -> nu} vs MSE squared shift
            kl_profile = (
                0.5 * torch.log(varc_b / var0_b)
                + (var0_b + (mu0_ir - muc_ir).pow(2)) / (2.0 * varc_b)
                - 0.5
            )[present].mean(dim=0).cpu().numpy()
            mse_profile = (0.5 * (mu0_mse - muc_mse).pow(2))[present].mean(dim=0).cpu().numpy()

            gt_band = ((wavenumbers_512 >= wn_lo) & (wavenumbers_512 <= wn_hi)).astype(int)
            attrib_results[g_name] = {
                "band_cm1": [wn_lo, wn_hi],
                "n_positive_molecules": int(present.sum().item()),
                "poma_kl_auroc": float(roc_auc_score(gt_band, kl_profile)),
                "mse_shift_auroc": float(roc_auc_score(gt_band, mse_profile)),
            }

    print("[Track A] Running Alberts NeurIPS 2024 Multimodal Schur & RamanBench real mixtures...")
    alberts_res = run_alberts_multimodal_schur(spec_dir, device=device, smoke=args.smoke_test)
    ramanbench_res = run_ramanbench_real_mixtures(spec_dir, device=device, smoke=args.smoke_test)

    def _agg(records: dict[str, list[dict[str, float]]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, lst in records.items():
            if not lst:
                continue
            out[k] = {m: float(np.mean([r[m] for r in lst])) for m in lst[0]}
            for m in lst[0]:
                out[k][f"{m}_se"] = float(np.std([r[m] for r in lst], ddof=0) / math.sqrt(len(lst)))
        return out

    final_out = {
        "config": {
            "smoke_test": args.smoke_test,
            "device": str(device),
            "n_qm9s_molecules": len(smiles_list),
            "k_joint_wavenumbers": 1024,
            "n_seeds": len(seeds),
            "elapsed_sec": time.time() - t0,
        },
        "exp_a1_qm9s_forward_and_shift_robustness": _agg(forward_records),
        "exp_a2_zero_retraining_schur": {
            "qm9s_solvent_and_raman_to_ir": _agg(schur_records),
            "alberts_neurips2024_ir_to_nmr_ms": alberts_res,
        },
        "exp_a3_inverse_retrieval_and_mh": {
            "scaffold_candidate_retrieval": _agg(retrieval_records),
            "selfies_mh_structure_elucidation": _agg(mh_stats),
        },
        "exp_a4_mixture_deconvolution": {
            "qm9s_beer_lambert_unmixing": _agg(mix_methods),
            "ramanbench_real_experimental_mixtures": ramanbench_res,
        },
        "exp_a5_functional_group_wavenumber_attribution": attrib_results,
    }

    out_file = RESULTS_DIR / (
        "spectroscopy_track_a_smoke.json" if args.smoke_test else "spectroscopy_track_a_vibrational.json"
    )
    out_file.parent.mkdir(parents=True, exist_ok=True)
    out_file.write_text(json.dumps(final_out, indent=2), encoding="utf-8")
    print(f"[Track A] Saved results to {out_file} in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
