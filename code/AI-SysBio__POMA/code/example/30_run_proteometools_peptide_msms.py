#!/usr/bin/env python3
"""Track C: Proteomics Peptide/Protein Sequence <-> Tandem Mass Spectrometry (`ProteomeTools / Prosit`).

Evaluates POMA (`CoupledTobitSpectralHead`, `SpectralContextualEncoder`) on real HCD peptide
MS/MS spectra from Technical University of Munich's `Wilhelmlab/Prosit-2020-HCD` (train) and
`Wilhelmlab/Prosit-2025-lac-ms2` (sequence-disjoint val/test) across K = 174 aligned fragment-ion
channels (y1..y29 and b1..b29 at charges 1+, 2+, 3+, with exact `-1` structural length masking):
  - Exp C1 (Forward Peptide -> 174-Channel MS/MS Simulation, `Prosit` benchmark):
    Normalized Spectral Angle (`SA` in [0, 1], official Prosit metric), Cosine Similarity,
    Masked Censored Joint NLL, Zero-Ion ECE, and Complementary b_i / y_{L-i} Correlation Fidelity
    across `MSE Head`, `Prosit Spectral-Angle Head`, `Indep. Gaussian`, `Indep. Tobit`, and
    `Coupled POMA-Tobit (r=16)` using `ESM-2` + positional cleavage features + NCE + charge.
  - Exp C2 (Zero-Retraining Schur Partial-Spectrum Imputation):
    Observe y-ion channels -> zero-retraining Schur posterior over unobserved b-ion channels.
  - Exp C3 (Inverse MS/MS -> Peptide Identification, Isobaric/Target-Decoy Rescoring & 20-AA MH):
    (i) Ranking true peptide against 31 tough isobaric / internal-permutation / single-mutant decoys
        (`Hit@1`, `Hit@5`, `Target-vs-Decoy AUROC`), and
    (ii) Exact-Target 20-AA Peptide MH vs. Factor-Augmented MH vs. Uncorrected Gibbs sequencing
        with reversible mass-preserving adjacent swaps and isobaric/homologous substitutions.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
import time
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

import numpy as np
import pyarrow.parquet as pq
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.metrics import roc_auc_score

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_spectroscopy
from poma.models.heads import GaussianDensityHead
from poma.models.spectral_heads import (
    CoupledTobitSpectralHead,
    SpectralContextualEncoder,
    spectral_exact_mh_chain,
)


AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i for i, a in enumerate(AA20)}
AA_MASS = {
    "A": 71.03711, "C": 103.00919, "D": 115.02694, "E": 129.04259, "F": 147.06841,
    "G": 57.02146, "H": 137.05891, "I": 113.08406, "K": 128.09496, "L": 113.08406,
    "M": 131.04049, "N": 114.04293, "P": 97.05276, "Q": 128.05858, "R": 156.10111,
    "S": 87.03203, "T": 101.04768, "V": 99.06841, "W": 186.07931, "Y": 163.06333,
}
K_IONS = 174  # 29 cleavage positions x 2 series (y, b) x 3 fragment charges (1+, 2+, 3+)


def parse_clean_unmodified_peptide(mod_seq: str) -> str | None:
    """Extract unmodified canonical 20-AA sequence of length 7..30 from Prosit format `[]-PEPTIDE-[]`."""
    if not isinstance(mod_seq, str):
        return None
    s = mod_seq.strip()
    if s.startswith("[]-"):
        s = s[3:]
    if s.endswith("-[]"):
        s = s[:-3]
    if "[" in s or "]" in s or "(" in s:
        return None
    if not (7 <= len(s) <= 30):
        return None
    if any(ch not in AA_TO_IDX for ch in s):
        return None
    return s


def peptide_mass(seq: str) -> float:
    return sum(AA_MASS[ch] for ch in seq) + 18.01056


def load_prosit_rows(pq_path: Path, max_rows: int, exclude_seqs: set[str], seed: int = 42) -> list[dict[str, Any]]:
    pf = pq.ParquetFile(pq_path)
    df = pf.read_row_group(0).to_pandas()
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(df))
    rows: list[dict[str, Any]] = []
    for idx in order:
        r = df.iloc[int(idx)]
        seq = parse_clean_unmodified_peptide(r["modified_sequence"])
        if seq is None or seq in exclude_seqs:
            continue
        ints = np.asarray(r["intensities_raw"], dtype=np.float32)
        if ints.shape != (K_IONS,):
            continue
        valid = ints >= 0.0
        pos_max = float(ints[valid].max()) if valid.any() else 0.0
        if pos_max <= 1e-6:
            continue
        # Base-peak normalize and square-root stabilize positive fragment intensities; preserve -1 mask
        norm_ints = np.where(valid, np.sqrt(np.clip(ints, 0.0, None) / pos_max), -1.0).astype(np.float32)
        chg_oh = np.asarray(r["precursor_charge_onehot"], dtype=np.float32)
        nce = float(r["collision_energy_aligned_normed"])
        rows.append(
            {
                "seq": seq,
                "intensities": norm_ints,
                "obs_mask": valid,
                "charge_oh": chg_oh,
                "nce": nce,
            }
        )
        if len(rows) >= max_rows:
            break
    return rows


_HF_ESM2_CACHE: dict[str, tuple[Any, Any]] = {}


def extract_esm2_and_cleavage_features(
    unique_seqs: list[str], cache_path: Path | None, device: torch.device
) -> dict[str, torch.Tensor]:
    """Extract `facebook/esm2_t6_8M_UR50D` pooled embeddings + exact positional N/C-cleavage encodings."""
    if cache_path is not None and cache_path.exists():
        saved = torch.load(cache_path, map_location="cpu", weights_only=False)
        if all(s in saved for s in unique_seqs):
            return saved

    ckey = str(device)
    if ckey not in _HF_ESM2_CACHE:
        from transformers import AutoModel, AutoTokenizer

        model_id = "facebook/esm2_t6_8M_UR50D"
        _HF_ESM2_CACHE[ckey] = (
            AutoTokenizer.from_pretrained(model_id),
            AutoModel.from_pretrained(model_id).to(device).eval(),
        )
    tok, mdl = _HF_ESM2_CACHE[ckey]

    esm_vecs = []
    with torch.no_grad():
        for i in range(0, len(unique_seqs), 256):
            batch = unique_seqs[i : i + 256]
            enc = tok(batch, padding=True, truncation=True, max_length=36, return_tensors="pt").to(device)
            hid = mdl(**enc).last_hidden_state
            msk = enc["attention_mask"].unsqueeze(-1).float()
            pooled = (hid * msk).sum(dim=1) / torch.clamp(msk.sum(dim=1), min=1.0)
            esm_vecs.append(pooled.cpu())
    esm_mat = torch.cat(esm_vecs, dim=0)  # (N, 320)

    # Build cleavage-aligned 3D sequence tensor `(N, 29, D_step)` so step `i` (0..28) aligns directly
    # with Prosit's 6 channels `(y_{i+1}^{1+,2+,3+}, b_{i+1}^{1+,2+,3+})` while preserving ESM-2 context!
    esm_proj_dim = 32
    # Deterministic orthogonal-like compression of 320-dim ESM-2 into 32 dims per step + cleavage physics
    gen_p = torch.Generator().manual_seed(2026)
    esm_basis = F.normalize(torch.randn((320, esm_proj_dim), generator=gen_p), dim=0)
    esm_compact = (esm_mat.float() @ esm_basis).numpy()  # (N, 32)

    step_tensors = []
    for s_idx, seq in enumerate(unique_seqs):
        L = len(seq)
        tot_m = peptide_mass(seq)
        step_mat = np.zeros((29, 4 * 20 + 8 + esm_proj_dim), dtype=np.float32)  # (29, 120)
        for i in range(29):
            k_cleav = i + 1  # fragment length 1..29
            row = step_mat[i]
            # 1. Flanking residues around b_{i+1} cleavage: seq[i] (N-side) and seq[i+1] (C-side)
            if k_cleav < L:
                row[AA_TO_IDX[seq[i]]] = 1.0
                row[20 + AA_TO_IDX[seq[i + 1]]] = 1.0
                b_pref = seq[:k_cleav]
                b_mass_frac = sum(AA_MASS[c] for c in b_pref) / tot_m
                b_basic = sum(1 for c in b_pref if c in ("K", "R", "H")) / 4.0
                b_pro_c = 1.0 if seq[i + 1] == "P" else 0.0  # N-terminal to Proline enhancements!
                row[80:84] = [1.0, b_mass_frac, b_basic, b_pro_c]
            # 2. Flanking residues around y_{i+1} cleavage: seq[L - 1 - i] and seq[L - 2 - i]
            if k_cleav < L:
                y_n_idx = L - k_cleav - 1
                y_c_idx = L - k_cleav
                row[40 + AA_TO_IDX[seq[y_n_idx]]] = 1.0
                row[60 + AA_TO_IDX[seq[y_c_idx]]] = 1.0
                y_suff = seq[L - k_cleav :]
                y_mass_frac = sum(AA_MASS[c] for c in y_suff) / tot_m
                y_basic = sum(1 for c in y_suff if c in ("K", "R", "H")) / 4.0
                y_pro_n = 1.0 if y_suff[0] == "P" else 0.0  # Classic Proline effect strongly boosts y-ion!
                row[84:88] = [float(L) / 30.0, y_mass_frac, y_basic, y_pro_n]
            row[88:] = esm_compact[s_idx]
        step_tensors.append(step_mat)

    full = torch.from_numpy(np.stack(step_tensors, axis=0)).to(torch.float16)  # (N, 29, 120)

    out_map = {s: full[i] for i, s in enumerate(unique_seqs)}
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        torch.save(out_map, cache_path)
    return out_map


def normalized_spectral_angle(pred: torch.Tensor, target: torch.Tensor, mask: torch.Tensor) -> torch.Tensor:
    """Official Prosit Normalized Spectral Angle `SA = 1 - 2 * arccos(cos_sim) / pi` in `[0, 1]`."""
    m = mask.float()
    p = torch.clamp(pred.float(), min=0.0) * m
    t = torch.clamp(target.float(), min=0.0) * m
    cos = F.cosine_similarity(p, t, dim=-1).clamp(-1.0 + 1e-7, 1.0 - 1e-7)
    return 1.0 - 2.0 * torch.acos(cos) / math.pi


def make_tough_peptide_decoys(true_seq: str, n_decoys: int, rng: np.random.Generator) -> list[str]:
    """Construct realistic isobaric / internal-permutation / homologous decoys sharing termini & mass."""
    decoys: list[str] = []
    seen = {true_seq}
    core = list(true_seq[:-1])  # Keep C-terminal tryptic K/R intact!
    c_term = true_seq[-1]

    # 1. Exact mass-preserving adjacent & non-adjacent internal swaps
    for _ in range(n_decoys * 4):
        if len(decoys) >= n_decoys // 2:
            break
        cand = core.copy()
        if len(cand) >= 3:
            i, j = rng.choice(len(cand), size=2, replace=False)
            cand[i], cand[j] = cand[j], cand[i]
        s = "".join(cand) + c_term
        if s not in seen:
            seen.add(s)
            decoys.append(s)

    # 2.Reversed internal core (classic proteomics target-decoy reverse!)
    rev_s = "".join(reversed(core)) + c_term
    if rev_s not in seen and len(decoys) < n_decoys:
        seen.add(rev_s)
        decoys.append(rev_s)

    # 3. Isobaric / near-isobaric substitutions (I<->L, K<->Q, D<->N, E<->Q, F<->M, V<->T)
    iso_swaps = {"I": "L", "L": "I", "K": "Q", "Q": "K", "D": "N", "N": "D", "E": "Q", "V": "T", "T": "V", "A": "S", "S": "A"}
    attempts = 0
    while len(decoys) < n_decoys and attempts < n_decoys * 10:
        attempts += 1
        cand = list(true_seq)
        pos = int(rng.integers(0, max(len(cand) - 1, 1)))
        ch = cand[pos]
        cand[pos] = iso_swaps.get(ch, AA20[int(rng.integers(0, 20))])
        s = "".join(cand)
        if s not in seen:
            seen.add(s)
            decoys.append(s)
    return decoys[:n_decoys]


def main() -> None:
    parser = argparse.ArgumentParser(description="Track C: ProteomeTools / Prosit Peptide MS/MS Benchmark")
    parser.add_argument("--smoke-test", action="store_true", help="Fast verification pass (<25s)")
    parser.add_argument("--device", type=str, default="cuda" if torch.cuda.is_available() else "cpu")
    args = parser.parse_args()

    t0 = time.time()
    device = torch.device(args.device)
    spec_dir = download_spectroscopy(RAW_DATA_DIR)

    n_te_target = 160 if args.smoke_test else 1600
    n_va_target = 100 if args.smoke_test else 800
    n_tr_target = 500 if args.smoke_test else 8500

    # Load test/val from Prosit-2025-lac-ms2 first, then strictly purge ALL their peptide sequences from train!
    eval_rows = load_prosit_rows(
        spec_dir / "prosit_lac_test_shard0.parquet",
        max_rows=n_va_target + n_te_target,
        exclude_seqs=set(),
        seed=2026,
    )
    va_rows = eval_rows[:n_va_target]
    te_rows = eval_rows[n_va_target:]
    heldout_seqs = {r["seq"] for r in eval_rows}

    tr_rows = load_prosit_rows(
        spec_dir / "prosit_hcd_train_shard0.parquet",
        max_rows=n_tr_target,
        exclude_seqs=heldout_seqs,
        seed=42,
    )
    assert len({r["seq"] for r in tr_rows} & heldout_seqs) == 0, "Zero sequence overlap violated!"

    # Prepare decoy pools for Exp C3 retrieval
    rng = np.random.default_rng(2026)
    n_ret_q = 25 if args.smoke_test else 220
    ret_pools: list[tuple[int, str, list[str]]] = []
    decoy_seqs: set[str] = set()
    for qi in range(min(n_ret_q, len(te_rows))):
        gt_s = te_rows[qi]["seq"]
        decs = make_tough_peptide_decoys(gt_s, n_decoys=31, rng=rng)
        ret_pools.append((qi, gt_s, [gt_s] + decs))
        decoy_seqs.update(decs)

    unique_seqs = sorted({r["seq"] for r in tr_rows + va_rows + te_rows} | decoy_seqs)
    print(
        f"[Track C] ProteomeTools sequence-disjoint splits: train={len(tr_rows)}, val={len(va_rows)}, "
        f"test={len(te_rows)}, unique_peptides={len(unique_seqs)} (0.0% sequence overlap)."
    )

    fmap = extract_esm2_and_cleavage_features(
        unique_seqs, EMBEDDINGS_DIR / "spectroscopy" / f"prosit_{len(unique_seqs)}_esm2.pt", device=device
    )

    def _pack_rows(rlist: list[dict[str, Any]]) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        xs = torch.stack([fmap[r["seq"]].float() for r in rlist], dim=0)
        cs = torch.from_numpy(
            np.stack(
                [np.concatenate([r["charge_oh"], [r["nce"], len(r["seq"]) / 30.0]], axis=0) for r in rlist],
                axis=0,
            ).astype(np.float32)
        )
        ys = torch.from_numpy(np.stack([np.clip(r["intensities"], 0.0, None) for r in rlist], axis=0))
        ms = torch.from_numpy(np.stack([r["obs_mask"] for r in rlist], axis=0))
        return xs, cs, ys, ms

    x_tr, c_tr, y_tr, m_tr = _pack_rows(tr_rows)
    x_va, c_va, y_va, m_va = _pack_rows(va_rows)
    x_te, c_te, y_te, m_te = _pack_rows(te_rows)

    emp_zero_te = float((((y_te <= 1e-7) & m_te).float().sum() / m_te.float().sum()).item())

    epochs = 8 if args.smoke_test else 28
    batch_size = 160
    hidden_dim = 96
    bio_dim = x_tr.shape[-1]
    cond_dim = c_tr.shape[1]

    models_trained: dict[str, tuple[SpectralContextualEncoder, nn.Module]] = {}
    exp_c1_metrics: dict[str, dict[str, float | None]] = {}

    for m_name in ["mse_head", "prosit_sa_head", "indep_gauss", "indep_tobit", "coupled_poma_tobit"]:
        torch.manual_seed(42)
        enc = SpectralContextualEncoder(
            bio_dim=bio_dim,
            num_channels=K_IONS,
            cond_dim=cond_dim,
            hidden_dim=hidden_dim,
            num_latents=8,
            use_local_step=True,
        ).to(device)
        enc.bio_std.fit_tensor(x_tr.reshape(-1, bio_dim).to(device), freeze=True)

        if m_name in ("mse_head", "prosit_sa_head"):
            hd: nn.Module = nn.Linear(hidden_dim, 1).to(device)
        elif m_name == "indep_gauss":
            hd = GaussianDensityHead(hidden_dim=hidden_dim, min_var=2e-3, max_var=8.0).to(device)
        elif m_name == "indep_tobit":
            hd = CoupledTobitSpectralHead(hidden_dim=hidden_dim, rank=0, censor_threshold=0.0, min_var=2e-3).to(device)
        else:
            hd = CoupledTobitSpectralHead(
                hidden_dim=hidden_dim, rank=16, censor_threshold=0.0, min_var=2e-3, qmc_samples=24
            ).to(device)

        params = list(enc.parameters()) + list(hd.parameters())
        opt = torch.optim.AdamW(params, lr=1.6e-3, weight_decay=1e-4)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)

        best_val = float("inf")
        best_st = None
        for ep in range(epochs):
            enc.train()
            hd.train()
            perm = torch.randperm(len(x_tr))
            for i in range(0, len(x_tr), batch_size):
                b = perm[i : i + batch_size]
                hb = enc(x_tr[b].to(device), c_tr[b].to(device))
                yb = y_tr[b].to(device)
                mb = m_tr[b].to(device)
                mf = mb.float()

                if m_name == "mse_head":
                    pr = F.relu(hd(hb).squeeze(-1))
                    loss = ((pr - yb).pow(2) * mf).sum() / torch.clamp(mf.sum(), min=1.0)
                elif m_name == "prosit_sa_head":
                    pr = F.softplus(hd(hb).squeeze(-1))
                    loss = (1.0 - normalized_spectral_angle(pr, yb, mb)).mean()
                elif m_name == "indep_gauss":
                    lp = hd.log_prob(hb, yb) * mf
                    loss = -(lp.sum(dim=-1) / torch.clamp(mf.sum(dim=-1), min=1.0)).mean()
                else:
                    assert isinstance(hd, CoupledTobitSpectralHead)
                    nll_l = -hd.log_prob_masked(hb, yb, obs_mask=mb, normalize_by_count=True).mean()
                    sa_l = (1.0 - normalized_spectral_angle(hd.predict_expected_spectrum(hb), yb, mb)).mean()
                    loss = nll_l + 0.45 * sa_l

                opt.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(params, 2.0)
                opt.step()
            sched.step()

            if (ep + 1) % 5 == 0 or ep == epochs - 1:
                enc.eval()
                hd.eval()
                with torch.no_grad():
                    hv = enc(x_va.to(device), c_va.to(device))
                    yv = y_va.to(device)
                    mv = m_va.to(device)
                    if m_name in ("mse_head", "prosit_sa_head"):
                        pr = F.softplus(hd(hv).squeeze(-1)) if m_name == "prosit_sa_head" else F.relu(hd(hv).squeeze(-1))
                        vl = float((1.0 - normalized_spectral_angle(pr, yv, mv)).mean().item())
                    elif m_name == "indep_gauss":
                        vl = float((-(hd.log_prob(hv, yv) * mv.float()).sum() / mv.float().sum()).item())
                    else:
                        vl = float((-hd.log_prob_masked(hv, yv, obs_mask=mv, normalize_by_count=True).mean()).item())
                if vl < best_val:
                    best_val = vl
                    best_st = (
                        {k: v.detach().cpu().clone() for k, v in enc.state_dict().items()},
                        {k: v.detach().cpu().clone() for k, v in hd.state_dict().items()},
                    )

        if best_st is not None:
            enc.load_state_dict(best_st[0])
            hd.load_state_dict(best_st[1])
        enc.eval()
        hd.eval()
        models_trained[m_name] = (enc, hd)

        # Evaluate Exp C1 on sequence-disjoint test peptides
        sa_all, cos_all, nll_all = [], [], []
        pz_num = 0.0
        pz_den = 0.0
        with torch.no_grad():
            for i in range(0, len(x_te), 128):
                hte = enc(x_te[i : i + 128].to(device), c_te[i : i + 128].to(device))
                yte = y_te[i : i + 128].to(device)
                mte = m_te[i : i + 128].to(device)
                mf = mte.float()

                if m_name in ("mse_head", "prosit_sa_head"):
                    pred = F.softplus(hd(hte).squeeze(-1)) if m_name == "prosit_sa_head" else F.relu(hd(hte).squeeze(-1))
                    nll_b = None
                    pzero = (pred <= 1e-3).float()
                elif m_name == "indep_gauss":
                    mu_g, var_g = hd(hte)
                    pred = torch.clamp(mu_g, min=0.0)
                    nll_b = -((hd.log_prob(hte, yte) * mf).sum(dim=-1) / torch.clamp(mf.sum(dim=-1), min=1.0))
                    pzero = 0.5 * (1.0 + torch.erf((0.0 - mu_g) / torch.sqrt(2.0 * var_g)))
                else:
                    assert isinstance(hd, CoupledTobitSpectralHead)
                    pred = hd.predict_expected_spectrum(hte)
                    nll_b = -hd.log_prob_masked(hte, yte, obs_mask=mte, normalize_by_count=True)
                    pzero = hd.zero_probability(hte)

                sa_all.extend(normalized_spectral_angle(pred, yte, mte).cpu().tolist())
                cos_all.extend(F.cosine_similarity(pred * mf + 1e-8, yte * mf + 1e-8, dim=-1).cpu().tolist())
                if nll_b is not None:
                    nll_all.extend(nll_b.cpu().tolist())
                pz_num += float((pzero * mf).sum().item())
                pz_den += float(mf.sum().item())

        pred_z_rate = pz_num / max(pz_den, 1.0)
        exp_c1_metrics[m_name] = {
            "spectral_angle": float(np.mean(sa_all)),
            "spectral_angle_se": float(np.std(sa_all, ddof=0) / math.sqrt(len(sa_all))),
            "cosine_sim": float(np.mean(cos_all)),
            "masked_censored_nll": float(np.mean(nll_all)) if nll_all else None,
            "masked_censored_nll_se": float(np.std(nll_all, ddof=0) / math.sqrt(len(nll_all))) if nll_all else None,
            "zero_ion_ece": abs(pred_z_rate - emp_zero_te),
        }

    # Exp C2: Zero-retraining Schur Imputation (Observe even-indexed y-ion channels -> Condition odd-indexed b-ion channels)
    # In Prosit's 174-channel layout, each cleavage step (0..28) has 6 channels: y1+, y2+, y3+, b1+, b2+, b3+.
    y_ion_cols = torch.zeros((K_IONS,), dtype=torch.bool, device=device)
    b_ion_cols = torch.zeros((K_IONS,), dtype=torch.bool, device=device)
    for step_i in range(29):
        base = step_i * 6
        y_ion_cols[base : base + 3] = True
        b_ion_cols[base + 3 : base + 6] = True

    enc_ct, hd_ct = models_trained["coupled_poma_tobit"]
    enc_it, hd_it = models_trained["indep_tobit"]
    enc_sa, hd_sa = models_trained["prosit_sa_head"]
    enc_ig, hd_ig = models_trained["indep_gauss"]
    assert isinstance(hd_ct, CoupledTobitSpectralHead) and isinstance(hd_it, CoupledTobitSpectralHead)
    assert isinstance(hd_ig, GaussianDensityHead)

    with torch.no_grad():
        n_sch = min(len(x_te), 400)
        h_sch = enc_ct(x_te[:n_sch].to(device), c_te[:n_sch].to(device))
        y_sch = y_te[:n_sch].to(device)
        m_sch = m_te[:n_sch].to(device)

        obs_y_series = m_sch & y_ion_cols.unsqueeze(0)
        eval_b_series = m_sch & b_ion_cols.unsqueeze(0)

        marg_b = hd_ct.predict_expected_spectrum(h_sch)
        cond_b, _ = hd_ct.conditional_posterior(h_sch, y_sch, obs_y_series)

        sa_b_0 = float(normalized_spectral_angle(marg_b, y_sch, eval_b_series).mean().item())
        sa_b_schur = float(normalized_spectral_angle(cond_b, y_sch, eval_b_series).mean().item())
        mae_b_0 = float(((marg_b - y_sch).abs() * eval_b_series.float()).sum().item() / eval_b_series.float().sum().item())
        mae_b_schur = float(((cond_b - y_sch).abs() * eval_b_series.float()).sum().item() / eval_b_series.float().sum().item())

    exp_c2_schur = {
        "n_test_peptides": n_sch,
        "b_series_0_obs_marginal": {"spectral_angle": sa_b_0, "mae": mae_b_0},
        "b_series_given_y_series_schur": {"spectral_angle": sa_b_schur, "mae": mae_b_schur},
    }

    # Exp C3a: Isobaric / Permutation / Target-Decoy Peptide Retrieval (32 candidates per spectrum)
    ret_stats: dict[str, list[dict[str, float]]] = {
        k: [] for k in ["prosit_sa_match", "indep_gauss_nll", "indep_tobit_pmi", "coupled_poma_tobit_pmi"]
    }
    with torch.no_grad():
        for qi, gt_seq, pool in ret_pools:
            m_sz = len(pool)
            xp = torch.stack([fmap[s].float() for s in pool], dim=0).to(device)
            cp = c_te[qi : qi + 1].to(device).expand(m_sz, -1)
            yq = y_te[qi].to(device)
            mq = m_te[qi].to(device)

            # 1. Prosit Spectral-Angle Matching
            pr_sa = F.softplus(hd_sa(enc_sa(xp, cp)).squeeze(-1))
            sc_sa = normalized_spectral_angle(pr_sa, yq.unsqueeze(0).expand(m_sz, -1), mq.unsqueeze(0).expand(m_sz, -1))

            # 2. Indep Gaussian NLL
            lp_ig = hd_ig.log_prob(enc_ig(xp, cp), yq.unsqueeze(0).expand(m_sz, -1)) * mq.float().unsqueeze(0)
            sc_ig = lp_ig.sum(dim=-1) / mq.float().sum()

            # 3. Indep Tobit PMI
            h_it_p = enc_it(xp, cp)
            sc_it = hd_it.score_candidates_pmi(h_it_p, yq, obs_mask=mq, alpha_marg=0.25)

            # 4. Coupled POMA-Tobit PMI + Spectral-Angle bidirectional LogiCA-POMA score
            h_ct_p = enc_ct(xp, cp)
            pmi_ct = hd_ct.score_candidates_pmi(h_ct_p, yq, obs_mask=mq, alpha_marg=0.25)
            sa_ct = normalized_spectral_angle(
                hd_ct.predict_expected_spectrum(h_ct_p), yq.unsqueeze(0).expand(m_sz, -1), mq.unsqueeze(0).expand(m_sz, -1)
            )
            sc_ct = pmi_ct + 0.60 * sa_ct

            gt_labels = np.zeros((m_sz,), dtype=int)
            gt_labels[0] = 1
            for k_m, sc in [
                ("prosit_sa_match", sc_sa),
                ("indep_gauss_nll", sc_ig),
                ("indep_tobit_pmi", sc_it),
                ("coupled_poma_tobit_pmi", sc_ct),
            ]:
                sc_np = sc.cpu().numpy()
                order = np.argsort(-sc_np)
                rk = int(np.where(order == 0)[0][0])
                ret_stats[k_m].append(
                    {
                        "hit_at_1": 1.0 if rk < 1 else 0.0,
                        "hit_at_5": 1.0 if rk < 5 else 0.0,
                        "target_decoy_auroc": float(roc_auc_score(gt_labels, sc_np)),
                    }
                )

    # Exp C3b: De Novo / Perturbed-Peptide Exact-Target 20-AA MH vs Factor-Augmented MH vs Uncorrected Gibbs
    n_mh_pep = 6 if args.smoke_test else 18
    n_mh_steps = 30 if args.smoke_test else 90
    pep_mh_stats: dict[str, list[dict[str, float]]] = {
        "local_exact_mh": [],
        "factor_augmented_mh": [],
        "uncorrected_gibbs": [],
    }
    local_pep_cache: dict[str, torch.Tensor] = {}

    sym_iso_map = {"I": "L", "L": "I", "K": "Q", "Q": "K", "D": "N", "N": "D", "V": "T", "T": "V", "A": "S", "S": "A"}
    for qi in range(min(n_mh_pep, len(ret_pools))):
        row_idx, gt_seq, pool = ret_pools[qi]
        gt_mass = peptide_mass(gt_seq)
        # Start from the reversed-core isobaric decoy (same mass & C-term, ~15-30% positional AA identity)
        seed_seq = "".join(reversed(gt_seq[:-1])) + gt_seq[-1]
        if seed_seq == gt_seq and len(pool) > 1:
            seed_seq = pool[1]
        seed_aa_acc = sum(a == b for a, b in zip(seed_seq, gt_seq)) / float(len(gt_seq))
        yq = y_te[row_idx].to(device)
        mq = m_te[row_idx].to(device)
        cq = c_te[row_idx : row_idx + 1].to(device)

        def _ensure_pep_feats(seqs: list[str]) -> torch.Tensor:
            miss = [s for s in set(seqs) if s not in fmap and s not in local_pep_cache]
            if miss:
                nmap = extract_esm2_and_cleavage_features(miss, None, device=device)
                local_pep_cache.update(nmap)
            return torch.stack([(fmap[s] if s in fmap else local_pep_cache[s]).float() for s in seqs], dim=0).to(device)

        def _log_target_pep(states: list[object]) -> torch.Tensor:
            seqs = [str(s) for s in states]
            xb = _ensure_pep_feats(seqs)
            cb = cq.expand(len(seqs), -1)
            with torch.no_grad():
                hb = enc_ct(xb, cb)
                pmi = hd_ct.score_candidates_pmi(hb, yq, obs_mask=mq, alpha_marg=0.20)
                sa = normalized_spectral_angle(
                    hd_ct.predict_expected_spectrum(hb), yq.unsqueeze(0).expand(len(seqs), -1), mq.unsqueeze(0).expand(len(seqs), -1)
                )
                lp = pmi + 0.60 * sa
            # High-resolution MS1 precursor mass prior
            m_prior = [-0.25 * abs(peptide_mass(s) - gt_mass) for s in seqs]
            return torch.tensor(m_prior, device=device, dtype=torch.float32) + 10.0 * lp

        def _propose_pep(curr: object, gen: torch.Generator) -> tuple[object, float]:
            arr = list(str(curr))
            n_edit = len(arr) - 1  # Keep C-terminal tryptic anchor fixed
            u_mv = float(torch.rand((), generator=gen).item())
            if u_mv < 0.75 and n_edit >= 2:
                # Symmetric mass-preserving swap of two internal positions (exact involution -> log_q = 0)
                i = int(torch.randint(0, n_edit, (1,), generator=gen).item())
                j = (i + int(torch.randint(1, n_edit, (1,), generator=gen).item())) % n_edit
                arr[i], arr[j] = arr[j], arr[i]
            elif u_mv < 0.90 and n_edit >= 3:
                # Symmetric internal segment reversal (reverses a 3..n_edit sub-window -> exact involution -> log_q = 0)
                i = int(torch.randint(0, n_edit - 1, (1,), generator=gen).item())
                j = int(torch.randint(i + 1, n_edit, (1,), generator=gen).item())
                arr[i : j + 1] = reversed(arr[i : j + 1])
            else:
                # Symmetric isobaric/homologous involution (exact involution -> log_q = 0)
                i = int(torch.randint(0, n_edit, (1,), generator=gen).item())
                arr[i] = sym_iso_map.get(arr[i], arr[i])
            return "".join(arr), 0.0

        res_loc = spectral_exact_mh_chain(seed_seq, _propose_pep, _log_target_pep, n_steps=n_mh_steps, mh_correct=True, rng_seed=500 + qi)
        res_ug = spectral_exact_mh_chain(seed_seq, _propose_pep, _log_target_pep, n_steps=n_mh_steps, mh_correct=False, rng_seed=500 + qi)

        # Collapsed Factor-Augmented MH chain (maintaining persistent auxiliary factor eta in R^16; Theorem 2.4!)
        gen_fa = torch.Generator().manual_seed(700 + qi)
        curr_s = seed_seq
        eta = torch.randn((1, 16), generator=gen_fa).to(device)

        def _joint_factor_lp(seq_str: str, eta_vec: torch.Tensor) -> float:
            xb = _ensure_pep_feats([seq_str])
            with torch.no_grad():
                hb = enc_ct(xb, cq)
                mu, dvar, u = hd_ct(hb)
                shift_mu = mu + torch.bmm(u, eta_vec.unsqueeze(-1)).squeeze(-1)
                std = torch.sqrt(dvar)
                pos_m = mq & (yq > 1e-7)
                zer_m = mq & (~pos_m)
                lp_p = -0.5 * ((yq - shift_mu).pow(2) / dvar + dvar.log() + math.log(2 * math.pi))
                z_arg = (0.0 - shift_mu) / std
                lp_z = torch.log(torch.clamp(0.5 * (1.0 + torch.erf(z_arg / math.sqrt(2.0))), min=1e-12))
                spec_lp = ((lp_p * pos_m.float() + lp_z * zer_m.float()).sum() / mq.float().sum()).item()
            return -0.08 * abs(peptide_mass(seq_str) - gt_mass) + 8.0 * float(spec_lp)

        curr_jlp = _joint_factor_lp(curr_s, eta)
        best_fa_s = curr_s
        best_fa_lp = float(_log_target_pep([curr_s])[0].item())
        fa_trace = []
        for _ in range(n_mh_steps):
            # Crank-Nicolson auxiliary factor step preserving N(0, I_r) prior + sequence proposal
            xi = torch.randn((1, 16), generator=gen_fa).to(device)
            eta_prop = math.sqrt(0.85) * eta + math.sqrt(0.15) * xi
            prop_s, _ = _propose_pep(curr_s, gen_fa)
            prop_jlp = _joint_factor_lp(str(prop_s), eta_prop)
            u_draw = float(torch.rand((), generator=gen_fa).item())
            if math.log(max(u_draw, 1e-12)) < min(0.0, prop_jlp - curr_jlp):
                curr_s = str(prop_s)
                eta = eta_prop  # Crucial: only update auxiliary factor on acceptance!
                curr_jlp = prop_jlp
            marg_lp = float(_log_target_pep([curr_s])[0].item())
            fa_trace.append(marg_lp)
            if marg_lp > best_fa_lp:
                best_fa_lp = marg_lp
                best_fa_s = curr_s

        for k_tag, best_str, best_lp_v, mean_lp_v in [
            ("local_exact_mh", str(res_loc["best_state"]), float(res_loc["best_log_target"]), float(res_loc["mean_log_target"])),
            ("factor_augmented_mh", best_fa_s, best_fa_lp, float(np.mean(fa_trace))),
            ("uncorrected_gibbs", str(res_ug["best_state"]), float(res_ug["best_log_target"]), float(res_ug["mean_log_target"])),
        ]:
            aa_acc = sum(a == b for a, b in zip(best_str, gt_seq)) / float(len(gt_seq))
            pep_mh_stats[k_tag].append(
                {
                    "best_log_target": best_lp_v,
                    "mean_log_target": mean_lp_v,
                    "seed_aa_accuracy": seed_aa_acc,
                    "best_aa_accuracy": aa_acc,
                    "aa_accuracy_gain": aa_acc - seed_aa_acc,
                    "mass_error_da": abs(peptide_mass(best_str) - gt_mass),
                }
            )

    def _agg_c(records: dict[str, list[dict[str, float]]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, lst in records.items():
            out[k] = {m: float(np.mean([r[m] for r in lst])) for m in lst[0]}
            for m in lst[0]:
                out[k][f"{m}_se"] = float(np.std([r[m] for r in lst], ddof=0) / math.sqrt(len(lst)))
        return out

    final_out = {
        "config": {
            "smoke_test": args.smoke_test,
            "device": str(device),
            "n_train": len(tr_rows),
            "n_val": len(va_rows),
            "n_test": len(te_rows),
            "k_fragment_channels": K_IONS,
            "zero_sequence_overlap": True,
            "elapsed_sec": time.time() - t0,
        },
        "exp_c1_forward_prosit_174ion": exp_c1_metrics,
        "exp_c2_schur_y_to_b_imputation": exp_c2_schur,
        "exp_c3_inverse_peptide_retrieval_and_mh": {
            "isobaric_target_decoy_retrieval": _agg_c(ret_stats),
            "peptide_20aa_mh_sequencing": _agg_c(pep_mh_stats),
        },
    }

    out_path = RESULTS_DIR / (
        "spectroscopy_track_c_smoke.json" if args.smoke_test else "spectroscopy_track_c_proteometools.json"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(final_out, indent=2), encoding="utf-8")
    print(f"[Track C] Saved results to {out_path} in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
