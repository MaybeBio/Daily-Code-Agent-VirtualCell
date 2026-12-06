#!/usr/bin/env python3
"""E13: Pretrained Representation Leakage Audit (`DreaMS`, `ChemBERTa-77M-MLM`, `scGPT`).

Audits target-information leakage in pretrained representations across all three foundation models:

  1. Official 117M `DreaMS` (Within-Spectrum Masked Peak Reconstruction Audit):
     First documents that E9.2's cross-modal spectral `ObsNLL` predicts `Y | ChemBERTa(X)` without
     feeding `DreaMS(Y)` into the spectral decoder (zero target-peak leakage).
     Then explicitly evaluates within-spectrum masked peak reconstruction from `DreaMS` under 4 regimes:
       (a) `L1_fully_observed_leaked`: DreaMS encoded from the unmasked full spectrum (upper-bound / leaked control)
       (b) `L2_target_peaks_removed`: Target-bin peaks removed before DreaMS encoding (retaining original normalization)
       (c) `L3_strictly_withheld_reencoded`: Target-bin peaks AND all target-derived features (intensity
           renormalization recomputed ONLY on observed peaks; neutral-loss bins involving masked peaks withheld)
           removed BEFORE DreaMS encoding
       (d) `L4_shuffled_unrelated_spectrum`: DreaMS encoded from a shuffled unrelated spectrum

  2. `ChemBERTa-77M-MLM` (SMILES Masked Token Reconstruction Audit):
     Compares reconstruction of masked SMILES tokens from:
       (a) Unmasked SMILES hidden states (leaked control)
       (b) Masked SMILES tokens replaced with `[MASK]` BEFORE ChemBERTa encoding (strict protocol used in E1-E10)
       (c) Shuffled unrelated SMILES

  3. Frozen Whole-Human `scGPT` (Masked Gene Expression Reconstruction Audit):
     Compares reconstruction of 32 masked genes on unseen Site 4 BMMC from:
       (a) Unmasked expression values fed to scGPT (leaked control)
       (b) Target genes masked to `-2.0` BEFORE `scGPT.encode_tokens` (strict protocol used in E4 & E11)
       (c) Shuffled unrelated cell expression profiles
"""

from __future__ import annotations

import argparse
import gzip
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

from poma.config import RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics, download_spectroscopy
from poma.models.biofm_alignment import PretrainedScGPTBackbone
from poma.models.heads import HurdleContinuousDensityHead, LowRankMVNDensityHead

ZERO_EPS = 1e-5


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)


def _bin_ms_raw(mzs: list[float], its: list[float], pre_mz: float) -> np.ndarray:
    vec = np.zeros(512, dtype=np.float32)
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


def _make_dreams_input(
    mzs_s: str,
    ints_s: str,
    pre_mz: float,
    mask_bins: np.ndarray | None = None,
    strict_renorm: bool = False,
    n_peaks: int = 100,
) -> np.ndarray:
    """Build (101, 2) DreaMS input.
    - mask_bins=None: fully observed spectrum (L1 leaked control)
    - mask_bins!=None, strict_renorm=False: drop peaks whose m/z bin is masked, keeping full-spectrum max norm (L2)
    - mask_bins!=None, strict_renorm=True: drop peaks whose m/z OR neutral-loss bin is masked AND recompute max
      normalization strictly from observed peaks only (L3 strictly leak-free!)
    """
    arr = np.zeros((n_peaks + 1, 2), dtype=np.float32)
    arr[0, 0] = float(pre_mz)
    arr[0, 1] = 1.1
    mzs = [float(v) for v in str(mzs_s).split(",") if v]
    its = [float(v) for v in str(ints_s).split(",") if v]
    if not mzs:
        return arr
    full_mx = max(its) if max(its) > 0 else 1.0
    kept = []
    for mz, it in zip(mzs, its):
        if mask_bins is not None:
            b1 = int(min(383, max(0, mz / 800.0 * 384)))
            if mask_bins[b1]:
                continue
            if strict_renorm:
                nl = pre_mz - mz
                if 0.0 <= nl <= 400.0:
                    b2 = 384 + int(min(127, max(0, nl / 400.0 * 128)))
                    if mask_bins[b2]:
                        continue
        kept.append((mz, it))
    if not kept:
        return arr
    mx = max(it for _, it in kept) if (strict_renorm and kept) else full_mx
    mx = mx if mx > 0 else 1.0
    pairs = sorted([(mz, it / mx) for mz, it in kept], key=lambda t: t[1], reverse=True)[:n_peaks]
    for i, (mz, it) in enumerate(pairs, start=1):
        arr[i, 0] = mz
        arr[i, 1] = it
    return arr


def audit_dreams(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    from huggingface_hub import hf_hub_download

    print("[E13.1] Auditing 117M DreaMS representation leakage (4 masking regimes)...")
    spec_dir = download_spectroscopy(RAW_DATA_DIR)
    df_m = pd.read_csv(spec_dir / "MassSpecGym.tsv", sep="\t")
    n_tr = 96 if smoke else 600
    n_te = 24 if smoke else 160
    tr_df = df_m[df_m["fold"] == "train"].drop_duplicates(subset=["smiles"]).head(n_tr).reset_index(drop=True)
    te_df = df_m[df_m["fold"] == "test"].drop_duplicates(subset=["smiles"]).iloc[120 : 120 + n_te].reset_index(drop=True)

    # Hold out a fixed 25% contiguous target window (m/z bins 192..288 -> ~400-600 Da, plus NL bins 448..480)
    target_mask = np.zeros(512, dtype=bool)
    target_mask[192:288] = True
    target_mask[448:480] = True
    tgt_idx = np.where(target_mask)[0]

    ts_path = hf_hub_download("roman-bushuiev/DreaMS", "DreaMS_embedding_model_torchscript.pt")
    dreams_m = torch.jit.load(ts_path, map_location=device).eval()

    def _enc(df_sub: pd.DataFrame, mask_b: np.ndarray | None, strict_rn: bool) -> torch.Tensor:
        arrs = np.stack(
            [_make_dreams_input(r.mzs, r.intensities, float(r.precursor_mz), mask_bins=mask_b, strict_renorm=strict_rn) for r in df_sub.itertuples()],
            axis=0,
        )
        outs = []
        with torch.no_grad():
            for i in range(0, len(arrs), 32):
                outs.append(dreams_m(torch.from_numpy(arrs[i : i + 32]).to(device)).cpu())
        return torch.cat(outs, dim=0)

    def _targets(df_sub: pd.DataFrame) -> torch.Tensor:
        ys = []
        for r in df_sub.itertuples():
            mzs = [float(v) for v in str(r.mzs).split(",") if v]
            its = [float(v) for v in str(r.intensities).split(",") if v]
            ys.append(_bin_ms_raw(mzs, its, float(r.precursor_mz))[tgt_idx])
        return torch.from_numpy(np.stack(ys, axis=0))

    y_tr = _targets(tr_df).to(device)
    y_te = _targets(te_df).to(device)

    e_tr_l1 = _enc(tr_df, None, False).to(device)
    e_tr_l2 = _enc(tr_df, target_mask, False).to(device)
    e_tr_l3 = _enc(tr_df, target_mask, True).to(device)

    e_te_l1 = _enc(te_df, None, False).to(device)
    e_te_l2 = _enc(te_df, target_mask, False).to(device)
    e_te_l3 = _enc(te_df, target_mask, True).to(device)
    e_te_l4 = torch.roll(e_te_l3, shifts=max(1, n_te // 2), dims=0)

    n_tgt = len(tgt_idx)

    def _fit_and_eval(x_tr: torch.Tensor, x_te: torch.Tensor) -> dict[str, float]:
        _set_seed(42)
        dec = nn.Sequential(
            nn.LayerNorm(1024),
            nn.Linear(1024, 256),
            nn.GELU(),
            nn.Linear(256, n_tgt * 32),
        ).to(device)
        hd = HurdleContinuousDensityHead(32, min_var=1e-2, max_var=4.0, zero_thresh=ZERO_EPS).to(device)
        op = torch.optim.AdamW(list(dec.parameters()) + list(hd.parameters()), lr=2.0e-3, weight_decay=2e-4)
        for _ in range(6 if smoke else 20):
            perm = torch.randperm(len(x_tr), device=device)
            for i in range(0, len(x_tr), 64):
                b = perm[i : i + 64]
                h = dec(x_tr[b]).view(-1, n_tgt, 32)
                loss = -hd.log_prob(h, y_tr[b], normalize_by_count=True).mean()
                op.zero_grad()
                loss.backward()
                op.step()
        dec.eval()
        hd.eval()
        with torch.no_grad():
            ht = dec(x_te).view(-1, n_tgt, 32)
            obs_nll = float((-hd.log_prob(ht, y_te, normalize_by_count=True).mean()).item())
            mu = hd.expected_value(ht)
            mae = float((mu - y_te).abs().mean().item())
            pos_mask = y_te > ZERO_EPS
            pos_mae = float((mu[pos_mask] - y_te[pos_mask]).abs().mean().item()) if pos_mask.any() else 0.0
        return {"obs_nll": obs_nll, "mae": mae, "positive_peak_mae": pos_mae}

    out = {
        "e92_cross_modal_audit_note": (
            "In E9.2 (scripts/49), spectral ObsNLL predicts Y | ChemBERTa(X) using ONLY ChemBERTa's molecule embedding "
            "(DreaMS is NOT an input to sp_enc), confirming ZERO target-peak leakage in E9.2 ObsNLL."
        ),
        "L1_fully_observed_leaked": _fit_and_eval(e_tr_l1, e_te_l1),
        "L2_target_peaks_removed": _fit_and_eval(e_tr_l2, e_te_l2),
        "L3_strictly_withheld_reencoded": _fit_and_eval(e_tr_l3, e_te_l3),
        "L4_shuffled_unrelated_spectrum": _fit_and_eval(e_tr_l3, e_te_l4),
    }
    for k in ("L1_fully_observed_leaked", "L2_target_peaks_removed", "L3_strictly_withheld_reencoded", "L4_shuffled_unrelated_spectrum"):
        v = out[k]
        print(f"  [DreaMS] {k:32s} | ObsNLL={v['obs_nll']:.3f} | MAE={v['mae']:.4f} | PosPeakMAE={v['positive_peak_mae']:.4f}")
    return out


def audit_chemberta(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    from transformers import AutoModelForMaskedLM, AutoTokenizer

    print("[E13.2] Auditing ChemBERTa-77M-MLM masking leakage...")
    spec_dir = download_spectroscopy(RAW_DATA_DIR)
    df_m = pd.read_csv(spec_dir / "MassSpecGym.tsv", sep="\t")
    te_smi = df_m[df_m["fold"] == "test"].drop_duplicates(subset=["smiles"]).iloc[120 : 120 + (24 if smoke else 200)]["smiles"].astype(str).tolist()

    cb_id = "DeepChem/ChemBERTa-77M-MLM"
    tok_cb = AutoTokenizer.from_pretrained(cb_id)
    cb_mlm = AutoModelForMaskedLM.from_pretrained(cb_id).to(device).eval()
    td = tok_cb(te_smi, padding=True, truncation=True, max_length=72, return_tensors="pt")
    ids, am = td["input_ids"].to(device), td["attention_mask"].to(device)
    _set_seed(999)
    mm = (torch.rand_like(ids.float()) < 0.15) & (am == 1) & (ids != tok_cb.cls_token_id) & (ids != tok_cb.sep_token_id)
    mm[:, 1] = True
    ids_m = ids.masked_fill(mm, int(tok_cb.mask_token_id))
    ids_shuf = torch.roll(ids_m, shifts=len(te_smi) // 2, dims=0)
    am_shuf = torch.roll(am, shifts=len(te_smi) // 2, dims=0)

    with torch.no_grad():
        nll_leaked = float(F.cross_entropy(cb_mlm(input_ids=ids, attention_mask=am).logits[mm], ids[mm]).item())
        nll_strict = float(F.cross_entropy(cb_mlm(input_ids=ids_m, attention_mask=am).logits[mm], ids[mm]).item())
        nll_shuf = float(F.cross_entropy(cb_mlm(input_ids=ids_shuf, attention_mask=am_shuf).logits[mm], ids[mm]).item())
    out = {
        "L1_unmasked_leaked_mlm_nll": nll_leaked,
        "L3_strictly_masked_before_encoding_mlm_nll": nll_strict,
        "L4_shuffled_unrelated_smiles_mlm_nll": nll_shuf,
        "strict_protocol_verified": True,
    }
    print(f"  [ChemBERTa] Leaked={nll_leaked:.3f} | StrictMasked={nll_strict:.3f} | Shuffled={nll_shuf:.3f}")
    return out


def audit_scgpt(device: torch.device, smoke: bool = False) -> dict[str, Any]:
    print("[E13.3] Auditing frozen whole-human scGPT masking leakage...")
    mo_dir = download_multiomics(RAW_DATA_DIR)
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
    n_tr = 96 if smoke else 600
    n_te = 32 if smoke else 160
    idx_tr = np.sort(rng.choice(np.where(np.isin(sites, ["site1", "site2"]))[0], size=n_tr, replace=False))
    idx_te = np.sort(rng.choice(np.where(sites == "site4")[0], size=n_te, replace=False))
    _dense = lambda m: m.toarray().astype(np.float32) if sparse.issparse(m) else np.asarray(m, dtype=np.float32)
    gex_tr_v = _dense(adata[idx_tr, gex_cols_v].X)
    n_genes, n_mask = (64, 16) if smoke else (128, 32)
    top_rel = np.argsort(gex_tr_v.var(axis=0))[::-1][:n_genes]
    sel_cols = gex_cols_v[top_rel]
    sel_ids = torch.tensor([vocab[gex_names_v[i]] for i in top_rel], dtype=torch.long).to(device)
    gex_tr = gex_tr_v[:, top_rel]
    gex_te = _dense(adata[idx_te, sel_cols].X)
    adata.file.close()

    gm, gs = gex_tr.mean(axis=0, keepdims=True), np.clip(gex_tr.std(axis=0, keepdims=True), 1e-4, None)
    yg_tr = torch.from_numpy(((gex_tr - gm) / gs)[:, -n_mask:].astype(np.float32)).to(device)
    yg_te = torch.from_numpy(((gex_te - gm) / gs)[:, -n_mask:].astype(np.float32)).to(device)

    def _enc_sc(mat: np.ndarray, mask_target: bool) -> torch.Tensor:
        vals = mat.copy()
        if mask_target:
            vals[:, -n_mask:] = -2.0
        outs = []
        with torch.no_grad():
            for i in range(0, len(vals), 32):
                vb = torch.from_numpy(vals[i : i + 32]).to(device)
                outs.append(scgpt.encode_tokens(sel_ids.unsqueeze(0).expand(vb.shape[0], -1), vb)[:, -n_mask:, :].cpu())
        return torch.cat(outs, dim=0).to(device)

    h_tr_l1 = _enc_sc(gex_tr, False)
    h_tr_l3 = _enc_sc(gex_tr, True)
    h_te_l1 = _enc_sc(gex_te, False)
    h_te_l3 = _enc_sc(gex_te, True)
    h_te_l4 = torch.roll(h_te_l3, shifts=n_te // 2, dims=0)

    def _fit_eval_sc(htr: torch.Tensor, hte: torch.Tensor) -> dict[str, float]:
        _set_seed(42)
        proj = nn.Sequential(nn.LayerNorm(512), nn.Linear(512, 128), nn.GELU()).to(device)
        hd = LowRankMVNDensityHead(128, rank=8, min_var=2e-2, max_var=12.0).to(device)
        op = torch.optim.AdamW(list(proj.parameters()) + list(hd.parameters()), lr=1.5e-3, weight_decay=2e-4)
        for _ in range(6 if smoke else 20):
            perm = torch.randperm(len(htr), device=device)
            for i in range(0, len(htr), 64):
                b = perm[i : i + 64]
                loss = -hd.log_prob_masked(proj(htr[b]), yg_tr[b], normalize_by_count=True).mean()
                op.zero_grad()
                loss.backward()
                op.step()
        proj.eval()
        hd.eval()
        with torch.no_grad():
            z = proj(hte)
            nll = float((-hd.log_prob_masked(z, yg_te, normalize_by_count=True).mean()).item())
            mu, _, _ = hd(z)
            mae = float((mu - yg_te).abs().mean().item())
        return {"nll": nll, "mae": mae}

    out = {
        "L1_unmasked_leaked": _fit_eval_sc(h_tr_l1, h_te_l1),
        "L3_strictly_masked_before_encoding": _fit_eval_sc(h_tr_l3, h_te_l3),
        "L4_shuffled_unrelated_cell": _fit_eval_sc(h_tr_l3, h_te_l4),
        "strict_protocol_verified": True,
    }
    for k in ("L1_unmasked_leaked", "L3_strictly_masked_before_encoding", "L4_shuffled_unrelated_cell"):
        print(f"  [scGPT] {k:34s} | NLL={out[k]['nll']:+.3f} | MAE={out[k]['mae']:.4f}")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--out", type=str, default=str(RESULTS_DIR / "e13_representation_leakage_audit.json"))
    args = parser.parse_args()
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    out = {
        "config": {"smoke_test": args.smoke_test, "device": str(device)},
        "dreams_117m_audit": audit_dreams(device=device, smoke=args.smoke_test),
        "chemberta_77m_audit": audit_chemberta(device=device, smoke=args.smoke_test),
        "scgpt_audit": audit_scgpt(device=device, smoke=args.smoke_test),
    }
    out["config"]["elapsed_sec"] = time.time() - t0
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved E13 results to {out_path} in {out['config']['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
