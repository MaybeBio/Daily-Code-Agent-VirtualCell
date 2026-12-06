#!/usr/bin/env python3
"""Multi-Omics Track 2: Bulk Proteogenomics (`CPTAC` BRCA & LUAD Paired RNA-seq + MS Proteomics + `ESM-2` Protein Sequence).

Evaluates POMA (`LowRankMVNDensityHead`, `PretrainAnchoredLaplaceHead`, `SpectralContextualEncoder`) on
real harmonized CPTAC tumor cohorts (Zenodo 8394329, BCM pipeline) paired with canonical human UniProt
Swiss-Prot protein sequences:
  - Exp O2a (Gene-Disjoint Protein Sequence + mRNA -> Protein Abundance & Post-Transcriptional Ratio):
    Across thousands of human genes measured in CPTAC BRCA & LUAD, tests whether conditioning on
    `ESM-2` protein-sequence embeddings + biophysical sequence features (length, disorder/charge/hydrophobicity,
    PEST/degron composition) + cognate mRNA improves held-out gene protein-abundance prediction & NLL over
    mRNA-only baselines.
  - Exp O2b (Patient-Level Coupled Multi-Protein Panel under Real MS Missingness, K = 256 proteins):
    Predicts coupled protein panels from tumor bulk RNA-seq under genuine ~17% mass-spec missingness
    (exact Woodbury masked Joint NLL, Pearson/Spearman r, CRPS) comparing `Ridge`, `MLP MSE`,
    `Indep. Gaussian`, `Coupled POMA-MVN (r=12)`, and `Coupled POMA-Laplace`.
  - Exp O2c (Zero-Retraining Schur Imputation of Unmeasured MS Proteins):
    Observe bulk RNA-seq + 25% or 50% of the protein panel (targeted SRM/PRM proteomics) -> zero-retraining
    Schur posterior reconstructs the remaining unmeasured proteins.
  - Exp O2d (Cross-Cancer Transfer `BRCA -> LUAD` via k=16 `POMA-Laplace` Adaptation):
    Train on CPTAC Breast Cancer (BRCA) tumors, transfer to unseen CPTAC Lung Adenocarcinoma (LUAD)
    tumors with only k = 16 calibration tumors (`POMA-Laplace` vs. zero-shot vs. gradient fine-tuning).
"""

from __future__ import annotations

import argparse
import copy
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
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.stats import pearsonr, spearmanr
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import Ridge

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import EMBEDDINGS_DIR, RAW_DATA_DIR, RESULTS_DIR
from poma.data.download import download_multiomics
from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead, PretrainAnchoredLaplaceHead
from poma.models.spectral_heads import SpectralContextualEncoder


AA20 = "ACDEFGHIKLMNPQRSTVWY"
KD_HYDRO = {
    "A": 1.8, "C": 2.5, "D": -3.5, "E": -3.5, "F": 2.8, "G": -0.4, "H": -3.2, "I": 4.5, "K": -3.9, "L": 3.8,
    "M": 1.9, "N": -3.5, "P": -1.6, "Q": -3.5, "R": -4.5, "S": -0.8, "T": -0.7, "V": 4.2, "W": -0.9, "Y": -1.3,
}


class MultiChannelTumorEncoder(nn.Module):
    """Cell/tumor-state encoder mapping `(B, D_in)` -> `(B, K, hidden_dim)` with shared & protein-specific loadings."""

    def __init__(self, in_dim: int, num_channels: int, hidden_dim: int = 96, rank_in: int = 32) -> None:
        super().__init__()
        self.in_norm = nn.LayerNorm(in_dim)
        self.trunk = nn.Sequential(
            nn.Linear(in_dim, 128),
            nn.LayerNorm(128),
            nn.GELU(),
            nn.Dropout(0.15),
            nn.Linear(128, rank_in),
            nn.GELU(),
        )
        self.ch_load = nn.Parameter(torch.randn(num_channels, rank_in, 12) * (1.0 / math.sqrt(rank_in)))
        self.to_h = nn.Linear(12 + rank_in, hidden_dim)
        self.ch_bias = nn.Parameter(torch.zeros(1, num_channels, hidden_dim))
        self.out_norm = nn.LayerNorm(hidden_dim)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        z = self.trunk(self.in_norm(x))
        ch_spec = torch.einsum("br,krd->bkd", z, self.ch_load)
        z_rep = z.unsqueeze(1).expand(-1, ch_spec.shape[1], -1)
        return self.out_norm(self.to_h(torch.cat([ch_spec, z_rep], dim=-1)) + self.ch_bias)


def load_cptac_cohort(mo_dir: Path, cohort: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return sample-aligned & Ensembl-gene-aligned `(rna_df, prot_df)` of shape `(N_patients, N_genes)`."""
    rna = pd.read_csv(mo_dir / f"cptac_{cohort}_rna.txt.gz", sep="\t", index_col=0)
    prot = pd.read_csv(mo_dir / f"cptac_{cohort}_prot.txt.gz", sep="\t", index_col=0)

    # Strip Ensembl version suffix & deduplicate
    rna.index = [str(g).split(".")[0] for g in rna.index]
    prot.index = [str(g).split(".")[0] for g in prot.index]
    rna = rna[~rna.index.duplicated(keep="first")]
    prot = prot[~prot.index.duplicated(keep="first")]

    # Match tumor sample IDs (LUAD RNA uses `_T` suffix for tumors, `_A` for adjacent normal)
    rna_map: dict[str, str] = {}
    for c in rna.columns:
        cs = str(c)
        if cs.endswith("_A") or cs.endswith("_N"):
            continue
        clean = cs[:-2] if cs.endswith("_T") else cs
        rna_map[clean] = cs

    shared_samples = sorted(set(rna_map.keys()) & set(str(c) for c in prot.columns))
    shared_genes = sorted(set(rna.index) & set(prot.index))

    rna_aligned = rna.loc[shared_genes, [rna_map[s] for s in shared_samples]].T
    rna_aligned.index = shared_samples
    prot_aligned = prot.loc[shared_genes, shared_samples].T
    return rna_aligned.astype(np.float32), prot_aligned.astype(np.float32)


def load_uniprot_ensembl_map(mo_dir: Path) -> dict[str, str]:
    """Map Ensembl gene ID `ENSG...` -> canonical human Swiss-Prot protein sequence."""
    import anndata as ad
    import gzip
    import shutil

    uni_path = mo_dir / "human_uniprot_swissprot.tsv.gz"
    df = pd.read_csv(uni_path, sep="\t")
    ens_col = next((c for c in df.columns if "ensembl" in c.lower()), None)
    gene_col = next((c for c in df.columns if "gene" in c.lower()), "Gene Names (primary)")
    seq_col = next((c for c in df.columns if "sequence" in c.lower()), "Sequence")
    ens_to_seq: dict[str, str] = {}
    sym_to_seq: dict[str, str] = {}

    pat = re.compile(r"ENSG\d+")
    for _, row in df.iterrows():
        seq = str(row[seq_col])
        if not seq or seq == "nan" or len(seq) < 20:
            continue
        if ens_col is not None:
            for eg in pat.findall(str(row[ens_col])):
                if eg not in ens_to_seq:
                    ens_to_seq[eg] = seq
        sym = str(row[gene_col]).strip().split()[0] if pd.notna(row[gene_col]) else ""
        if sym and sym not in sym_to_seq:
            sym_to_seq[sym] = seq

    # Join Ensembl ID -> official HGNC symbol from BMMC GEX var table (already downloaded in multiomics/)
    cite_h5 = mo_dir / "bmmc_cite_processed.h5ad"
    if not cite_h5.exists() and (mo_dir / "bmmc_cite_processed.h5ad.gz").exists():
        with gzip.open(mo_dir / "bmmc_cite_processed.h5ad.gz", "rb") as fin, open(cite_h5, "wb") as fout:
            shutil.copyfileobj(fin, fout)
    if cite_h5.exists():
        a = ad.read_h5ad(cite_h5, backed="r")
        if "gene_id" in a.var.columns:
            for sym, gid in zip(a.var_names, a.var["gene_id"].astype(str)):
                eg = gid.split(".")[0]
                if eg.startswith("ENSG") and eg not in ens_to_seq and str(sym) in sym_to_seq:
                    ens_to_seq[eg] = sym_to_seq[str(sym)]
        a.file.close()
    return ens_to_seq


def compute_protein_seq_features(
    gene_ids: list[str], ens_to_seq: dict[str, str], cache_path: Path, device: torch.device
) -> torch.Tensor:
    """Compute biophysical descriptors + `facebook/esm2_t6_8M_UR50D` embeddings for human proteins."""
    if cache_path.exists():
        saved = torch.load(cache_path, map_location="cpu", weights_only=False)
        if saved.get("genes") == gene_ids:
            return saved["feats"].float()

    # Biophysical sequence features: 20-AA freq, log-length, GRAVY, net charge, PEST/disorder fraction, aromaticity, Cys
    bio_rows = []
    seqs_trunc = []
    for g in gene_ids:
        s = ens_to_seq[g]
        L = max(len(s), 1)
        aa_freq = np.array([s.count(a) / L for a in AA20], dtype=np.float32)
        gravy = float(np.mean([KD_HYDRO.get(c, 0.0) for c in s]))
        pos_c = (s.count("K") + s.count("R") + 0.1 * s.count("H")) / L
        neg_c = (s.count("D") + s.count("E")) / L
        pest = (s.count("P") + s.count("E") + s.count("S") + s.count("T")) / L  # PEST degron / turnover signal!
        arom = (s.count("F") + s.count("W") + s.count("Y")) / L
        bio_rows.append(np.concatenate([aa_freq, [math.log(L) / 7.0, gravy, pos_c - neg_c, pest, arom]], axis=0))
        seqs_trunc.append(s[:384])

    bio_mat = torch.from_numpy(np.stack(bio_rows, axis=0))  # (G, 25)

    from transformers import AutoModel, AutoTokenizer

    model_id = "facebook/esm2_t6_8M_UR50D"
    tok = AutoTokenizer.from_pretrained(model_id)
    mdl = AutoModel.from_pretrained(model_id).to(device).eval()
    esm_chunks = []
    with torch.no_grad():
        for i in range(0, len(seqs_trunc), 128):
            enc = tok(seqs_trunc[i : i + 128], padding=True, truncation=True, max_length=386, return_tensors="pt").to(device)
            hid = mdl(**enc).last_hidden_state
            msk = enc["attention_mask"].unsqueeze(-1).float()
            esm_chunks.append(((hid * msk).sum(dim=1) / torch.clamp(msk.sum(dim=1), min=1.0)).cpu())
    esm_mat = torch.cat(esm_chunks, dim=0)  # (G, 320)

    full = torch.cat([esm_mat, bio_mat], dim=-1).to(torch.float16)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    torch.save({"genes": gene_ids, "feats": full}, cache_path)
    return full.float()


def run_gene_level_sequence_vs_mrna(
    rna_brca: pd.DataFrame,
    prot_brca: pd.DataFrame,
    rna_luad: pd.DataFrame,
    prot_luad: pd.DataFrame,
    ens_to_seq: dict[str, str],
    device: torch.device,
    smoke: bool = False,
) -> dict[str, Any]:
    """Exp O2a: Gene-disjoint prediction of cross-tumor protein abundance & protein-to-mRNA ratio
    comparing mRNA-only vs. `ESM-2 Protein Sequence + mRNA` (Gaussian POMA vs. Ridge/MLP)."""
    shared_genes = sorted(set(rna_brca.columns) & set(rna_luad.columns) & set(ens_to_seq.keys()))
    # Keep genes observed in >= 50% of tumors in both cohorts
    valid_g = [
        g for g in shared_genes
        if prot_brca[g].notna().mean() >= 0.50 and prot_luad[g].notna().mean() >= 0.50
    ]
    rng = np.random.default_rng(2026)
    max_g = 600 if smoke else min(3000, len(valid_g))
    sel_g = sorted(rng.choice(valid_g, size=max_g, replace=False).tolist())

    seq_feats = compute_protein_seq_features(
        sel_g, ens_to_seq, EMBEDDINGS_DIR / "multiomics" / f"cptac_{len(sel_g)}_esm2.pt", device=device
    )

    # Targets per gene: (mean BRCA protein, mean LUAD protein) & mRNA summaries (mean, std, IQR in BRCA & LUAD)
    y_brca = prot_brca[sel_g].mean(axis=0).to_numpy(dtype=np.float32)
    y_luad = prot_luad[sel_g].mean(axis=0).to_numpy(dtype=np.float32)
    r_brca_m = rna_brca[sel_g].mean(axis=0).to_numpy(dtype=np.float32)
    r_brca_s = rna_brca[sel_g].std(axis=0).to_numpy(dtype=np.float32)
    r_luad_m = rna_luad[sel_g].mean(axis=0).to_numpy(dtype=np.float32)
    r_luad_s = rna_luad[sel_g].std(axis=0).to_numpy(dtype=np.float32)

    x_mrna = torch.from_numpy(np.stack([r_brca_m, r_brca_s, r_luad_m, r_luad_s], axis=1))
    x_both = torch.cat([x_mrna, seq_feats], dim=-1)
    y_joint = torch.from_numpy(np.stack([y_brca, y_luad], axis=1))  # (G, 2)

    perm = rng.permutation(len(sel_g))
    n_tr = int(0.70 * len(perm))
    n_va = int(0.10 * len(perm))
    tr, va, te = perm[:n_tr], perm[n_tr : n_tr + n_va], perm[n_tr + n_va :]

    ym = y_joint[tr].mean(dim=0, keepdim=True)
    ys = torch.clamp(y_joint[tr].std(dim=0, keepdim=True), min=1e-4)
    z_tr = (y_joint[tr] - ym) / ys
    z_va = (y_joint[va] - ym) / ys
    z_te = (y_joint[te] - ym) / ys

    out_o2a: dict[str, Any] = {"n_genes_total": len(sel_g), "n_test_genes": int(len(te))}

    for feat_tag, x_all in [("mrna_only", x_mrna), ("protein_seq_only", seq_feats), ("mrna_plus_esm2_seq", x_both)]:
        xm = x_all[tr].mean(dim=0, keepdim=True)
        xs = torch.clamp(x_all[tr].std(dim=0, keepdim=True), min=1e-4)
        xtr = (x_all[tr] - xm) / xs
        xva = (x_all[va] - xm) / xs
        xte = (x_all[te] - xm) / xs

        # Ridge comparator
        rd = Ridge(alpha=100.0 if xtr.shape[1] > 20 else 5.0)
        rd.fit(xtr.numpy(), z_tr.numpy())
        pr_rd = rd.predict(xte.numpy())
        r_rd = float(np.mean([pearsonr(pr_rd[:, j], z_te.numpy()[:, j]).statistic for j in range(2)]))

        # Coupled POMA-MVN (K=2: BRCA + LUAD protein abundance)
        torch.manual_seed(42)
        h_dim = 96
        trunk = nn.Sequential(
            nn.Linear(xtr.shape[1], h_dim),
            nn.LayerNorm(h_dim),
            nn.GELU(),
            nn.Dropout(0.20),
            nn.Linear(h_dim, h_dim),
            nn.GELU(),
        ).to(device)
        ch_e = nn.Embedding(2, h_dim).to(device)
        hd = LowRankMVNDensityHead(hidden_dim=h_dim, rank=2, min_var=2e-2, max_var=12.0).to(device)
        opt = torch.optim.AdamW(list(trunk.parameters()) + list(ch_e.parameters()) + list(hd.parameters()), lr=1.2e-3, weight_decay=2e-3)

        best_v, best_st = float("inf"), None
        n_ep = 15 if smoke else 45
        for ep in range(n_ep):
            trunk.train()
            hd.train()
            p_i = torch.randperm(len(xtr))
            for i in range(0, len(xtr), 128):
                b = p_i[i : i + 128]
                z0 = trunk(xtr[b].to(device)).unsqueeze(1) + ch_e(torch.arange(2, device=device)).unsqueeze(0)
                loss = -hd.log_prob_masked(z0, z_tr[b].to(device), normalize_by_count=True).mean()
                opt.zero_grad()
                loss.backward()
                opt.step()
            trunk.eval()
            hd.eval()
            with torch.no_grad():
                zv0 = trunk(xva.to(device)).unsqueeze(1) + ch_e(torch.arange(2, device=device)).unsqueeze(0)
                vl = float((-hd.log_prob_masked(zv0, z_va.to(device), normalize_by_count=True).mean()).item())
            if vl < best_v:
                best_v = vl
                best_st = (
                    copy.deepcopy(trunk.state_dict()),
                    copy.deepcopy(ch_e.state_dict()),
                    copy.deepcopy(hd.state_dict()),
                )

        assert best_st is not None
        trunk.load_state_dict(best_st[0])
        ch_e.load_state_dict(best_st[1])
        hd.load_state_dict(best_st[2])
        trunk.eval()
        hd.eval()

        with torch.no_grad():
            zt0 = trunk(xte.to(device)).unsqueeze(1) + ch_e(torch.arange(2, device=device)).unsqueeze(0)
            mu_t, dv_t, u_t = hd(zt0)
            jnll = float((-hd.log_prob_masked(zt0, z_te.to(device), normalize_by_count=True).mean()).item())
            # Marginal independent NLL for comparison
            tot_v = dv_t + u_t.pow(2).sum(dim=-1)
            mnll = float((0.5 * ((z_te.to(device) - mu_t).pow(2) / tot_v + tot_v.log() + math.log(2 * math.pi))).mean().item())
            mp_np = mu_t.cpu().numpy()
            zt_np = z_te.numpy()
            pear = float(np.mean([pearsonr(mp_np[:, j], zt_np[:, j]).statistic for j in range(2)]))
            spear = float(np.mean([spearmanr(mp_np[:, j], zt_np[:, j]).statistic for j in range(2)]))
            mae = float(np.abs(mp_np - zt_np).mean())

        out_o2a[feat_tag] = {
            "ridge_pearson": r_rd,
            "poma_pearson": pear,
            "poma_spearman": spear,
            "poma_mae": mae,
            "poma_marginal_nll": mnll,
            "poma_coupled_joint_nll": jnll,
        }

    return out_o2a


def main() -> None:
    parser = argparse.ArgumentParser(description="Multi-Omics Track 2: CPTAC Bulk Proteogenomics + ESM-2")
    parser.add_argument("--smoke-test", action="store_true", help="Fast verification pass")
    parser.add_argument("--device", type=str, default="cuda" if torch.cuda.is_available() else "cpu")
    args = parser.parse_args()

    t0 = time.time()
    device = torch.device(args.device)
    mo_dir = download_multiomics(RAW_DATA_DIR)

    rna_brca, prot_brca = load_cptac_cohort(mo_dir, "brca")
    rna_luad, prot_luad = load_cptac_cohort(mo_dir, "luad")
    ens_to_seq = load_uniprot_ensembl_map(mo_dir)
    print(
        f"[Multi-Omics Track 2: CPTAC] BRCA={prot_brca.shape}, LUAD={prot_luad.shape}, "
        f"UniProt Ensembl-mapped sequences={len(ens_to_seq)}."
    )

    # Exp O2a: Gene-level Protein Sequence (ESM-2) + mRNA -> Protein Abundance across BRCA & LUAD
    exp_o2a = run_gene_level_sequence_vs_mrna(
        rna_brca, prot_brca, rna_luad, prot_luad, ens_to_seq, device=device, smoke=args.smoke_test
    )

    # Exp O2b-O2d: Patient-Level Coupled K=256 Protein Panel under Genuine MS Missingness
    shared_genes = sorted(set(rna_brca.columns) & set(rna_luad.columns))
    # Select K=256 high-variance proteins with 5%..45% genuine MS missingness across BRCA+LUAD
    pb_all = prot_brca[shared_genes]
    pl_all = prot_luad[shared_genes]
    miss_b = pb_all.isna().mean(axis=0)
    miss_l = pl_all.isna().mean(axis=0)
    cand_g = [g for g in shared_genes if miss_b[g] <= 0.45 and miss_l[g] <= 0.45]
    var_b = pb_all[cand_g].var(axis=0).fillna(0.0)
    k_prot = 256
    panel_genes = var_b.sort_values(ascending=False).index[:k_prot].tolist()

    # Patient RNA input features: top 2,000 most variable transcripts -> train-only 64-dim SVD
    rna_var = rna_brca[shared_genes].var(axis=0).sort_values(ascending=False)
    rna_feats = rna_var.index[:2000].tolist()

    rb_np = rna_brca[rna_feats].fillna(0.0).to_numpy(dtype=np.float32)
    rl_np = rna_luad[rna_feats].fillna(0.0).to_numpy(dtype=np.float32)
    pb_np = prot_brca[panel_genes].to_numpy(dtype=np.float32)
    pl_np = prot_luad[panel_genes].to_numpy(dtype=np.float32)
    mb_np = np.isfinite(pb_np)
    ml_np = np.isfinite(pl_np)
    emp_miss_brca = float(1.0 - mb_np.mean())
    emp_miss_luad = float(1.0 - ml_np.mean())

    seeds = [42] if args.smoke_test else [42, 43, 44]
    o2b_records: dict[str, list[dict[str, float]]] = {
        k: [] for k in ["ridge_imputed", "mlp_mse", "indep_gauss", "coupled_poma_mvn", "coupled_poma_laplace", "skip_linear_poma_laplace"]
    }
    o2c_records: dict[str, list[dict[str, float]]] = {
        "marginal_0_obs": [], "schur_25pct_obs": [], "schur_50pct_obs": []
    }
    o2d_records: dict[str, list[dict[str, float]]] = {
        "zero_shot_brca_to_luad": [], "k16_gradient_ft_luad": [], "k16_poma_laplace_luad": []
    }

    epochs = 12 if args.smoke_test else 45
    hidden_dim = 96

    for sd in seeds:
        rng = np.random.default_rng(sd)
        perm = rng.permutation(len(rb_np))
        n_tr = int(0.65 * len(perm))
        n_va = int(0.15 * len(perm))
        tr, va, te = perm[:n_tr], perm[n_tr : n_tr + n_va], perm[n_tr + n_va :]

        svd = TruncatedSVD(n_components=48, random_state=sd)
        x_tr = torch.from_numpy(svd.fit_transform(rb_np[tr]).astype(np.float32))
        x_va = torch.from_numpy(svd.transform(rb_np[va]).astype(np.float32))
        x_te = torch.from_numpy(svd.transform(rb_np[te]).astype(np.float32))
        x_luad = torch.from_numpy(svd.transform(rl_np).astype(np.float32))

        # Train-only protein standardization ignoring NaNs
        pm_tr = np.nanmean(pb_np[tr], axis=0, keepdims=True)
        ps_tr = np.clip(np.nanstd(pb_np[tr], axis=0, keepdims=True), 1e-4, None)
        z_tr = torch.from_numpy(np.where(mb_np[tr], (pb_np[tr] - pm_tr) / ps_tr, 0.0).astype(np.float32))
        z_va = torch.from_numpy(np.where(mb_np[va], (pb_np[va] - pm_tr) / ps_tr, 0.0).astype(np.float32))
        z_te = torch.from_numpy(np.where(mb_np[te], (pb_np[te] - pm_tr) / ps_tr, 0.0).astype(np.float32))
        z_luad = torch.from_numpy(np.where(ml_np, (pl_np - pm_tr) / ps_tr, 0.0).astype(np.float32))

        m_tr = torch.from_numpy(mb_np[tr])
        m_va = torch.from_numpy(mb_np[va])
        m_te = torch.from_numpy(mb_np[te])
        m_luad = torch.from_numpy(ml_np)

        # 1. Ridge baseline (mean-imputed training targets)
        rd = Ridge(alpha=25.0)
        rd.fit(x_tr.numpy(), z_tr.numpy())
        pr_r = rd.predict(x_te.numpy())
        va_res = np.where(mb_np[va], z_va.numpy() - rd.predict(x_va.numpy()), np.nan)
        rv_r = np.clip(np.nanvar(va_res, axis=0, keepdims=True), 5e-2, None)
        r_nll = float(np.nanmean(np.where(mb_np[te], 0.5 * ((z_te.numpy() - pr_r) ** 2 / rv_r + np.log(rv_r) + math.log(2 * math.pi)), np.nan)))
        r_pear = float(np.nanmean([pearsonr(pr_r[mb_np[te][:, j], j], z_te.numpy()[mb_np[te][:, j], j]).statistic for j in range(k_prot) if mb_np[te][:, j].sum() >= 5]))
        r_mae = float(np.nanmean(np.where(mb_np[te], np.abs(pr_r - z_te.numpy()), np.nan)))
        o2b_records["ridge_imputed"].append({"masked_joint_nll": r_nll, "pearson": r_pear, "mae": r_mae})

        # 2. Skip-Linear Coupled POMA-Laplace: exact Jacobian = 1 shift around train-only Ridge mean,
        #    modeling coupled residual covariance D(x) + U(x)U(x)^T on unbiased 5-fold OOF Ridge residuals
        from sklearn.model_selection import cross_val_predict

        pr_tr_r = torch.from_numpy(cross_val_predict(Ridge(alpha=25.0), x_tr.numpy(), z_tr.numpy(), cv=5).astype(np.float32))
        pr_va_r = torch.from_numpy(rd.predict(x_va.numpy()).astype(np.float32))
        pr_te_r = torch.from_numpy(rd.predict(x_te.numpy()).astype(np.float32))
        z_tr_res = torch.where(m_tr, z_tr - pr_tr_r, torch.zeros_like(z_tr))
        z_va_res = torch.where(m_va, z_va - pr_va_r, torch.zeros_like(z_va))
        z_te_res = torch.where(m_te, z_te - pr_te_r, torch.zeros_like(z_te))

        torch.manual_seed(sd + 77)
        enc_skip = MultiChannelTumorEncoder(in_dim=48, num_channels=k_prot, hidden_dim=hidden_dim, rank_in=16).to(device)
        hd_skip = LowRankMVNDensityHead(hidden_dim=hidden_dim, rank=12, min_var=5e-2, max_var=12.0).to(device)
        sk_params = list(enc_skip.parameters()) + list(hd_skip.parameters())
        opt_sk = torch.optim.AdamW(sk_params, lr=1.5e-3, weight_decay=1e-2)
        best_v_sk, best_st_sk = float("inf"), None
        for ep in range(epochs):
            enc_skip.train()
            hd_skip.train()
            h_sk = enc_skip(x_tr.to(device))
            mu_sk_tr = hd_skip(h_sk)[0]
            # Softly anchor nonlinear residual mean near zero on small-n (n=78) so Ridge supplies linear mean & POMA learns coupled covariance
            loss_sk = (
                -hd_skip.log_prob_masked(h_sk, z_tr_res.to(device), obs_mask=m_tr.to(device), normalize_by_count=True).mean()
                + 10.0 * (mu_sk_tr.pow(2) * m_tr.to(device).float()).mean()
            )
            opt_sk.zero_grad()
            loss_sk.backward()
            torch.nn.utils.clip_grad_norm_(sk_params, 2.0)
            opt_sk.step()
            if (ep + 1) % 5 == 0 or ep == epochs - 1:
                enc_skip.eval()
                hd_skip.eval()
                with torch.no_grad():
                    vl_sk = float((-hd_skip.log_prob_masked(enc_skip(x_va.to(device)), z_va_res.to(device), obs_mask=m_va.to(device), normalize_by_count=True).mean()).item())
                if vl_sk < best_v_sk:
                    best_v_sk = vl_sk
                    best_st_sk = (copy.deepcopy(enc_skip.state_dict()), copy.deepcopy(hd_skip.state_dict()))
        assert best_st_sk is not None
        enc_skip.load_state_dict(best_st_sk[0])
        hd_skip.load_state_dict(best_st_sk[1])
        enc_skip.eval()
        hd_skip.eval()
        lap_skip = PretrainAnchoredLaplaceHead(hd_skip, prior_precision=5.0).to(device)
        with torch.no_grad():
            h_va_sk = enc_skip(x_va.to(device))
            h_te_sk = enc_skip(x_te.to(device))
        lap_skip.fit_laplace(h_va_sk, z_va_res.to(device), m_va.to(device), update_mean=False, calibrate_scale=True)
        with torch.no_grad():
            jnll_sk = float((-lap_skip.log_prob_masked(h_te_sk, z_te_res.to(device), obs_mask=m_te.to(device), normalize_by_count=True).mean()).item())
            mu_sk = (pr_te_r.to(device) + lap_skip.decompose_uncertainty(h_te_sk)["mu"]).cpu().numpy()
            zt_np_sk = z_te.numpy()
            pear_sk = float(np.nanmean([pearsonr(mu_sk[mb_np[te][:, j], j], zt_np_sk[mb_np[te][:, j], j]).statistic for j in range(k_prot) if mb_np[te][:, j].sum() >= 5]))
            mae_sk = float(np.nanmean(np.where(mb_np[te], np.abs(mu_sk - zt_np_sk), np.nan)))
        o2b_records["skip_linear_poma_laplace"].append({"masked_joint_nll": jnll_sk, "pearson": pear_sk, "mae": mae_sk})

        # Neural POMA variants
        trained_m: dict[str, tuple[nn.Module, nn.Module]] = {}
        for m_name in ["mlp_mse", "indep_gauss", "coupled_poma_mvn"]:
            torch.manual_seed(sd)
            enc = MultiChannelTumorEncoder(in_dim=48, num_channels=k_prot, hidden_dim=hidden_dim, rank_in=32).to(device)
            if m_name == "mlp_mse":
                hd: nn.Module = nn.Linear(hidden_dim, 1).to(device)
            elif m_name == "indep_gauss":
                hd = GaussianDensityHead(hidden_dim=hidden_dim, min_var=5e-2, max_var=12.0).to(device)
            else:
                hd = LowRankMVNDensityHead(hidden_dim=hidden_dim, rank=12, min_var=5e-2, max_var=12.0).to(device)

            params = list(enc.parameters()) + list(hd.parameters())
            opt = torch.optim.AdamW(params, lr=1.8e-3, weight_decay=5e-4)
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
            best_v, best_st = float("inf"), None

            for ep in range(epochs):
                enc.train()
                hd.train()
                hb = enc(x_tr.to(device))
                zb = z_tr.to(device)
                mb = m_tr.to(device)
                if m_name == "mlp_mse":
                    loss = ((hd(hb).squeeze(-1) - zb).pow(2) * mb.float()).sum() / torch.clamp(mb.float().sum(), min=1.0)
                elif m_name == "indep_gauss":
                    loss = -(hd.log_prob(hb, zb) * mb.float()).sum() / torch.clamp(mb.float().sum(), min=1.0)
                else:
                    loss = -hd.log_prob_masked(hb, zb, obs_mask=mb, normalize_by_count=True).mean()
                opt.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(params, 2.0)
                opt.step()
                sched.step()

                if (ep + 1) % 5 == 0 or ep == epochs - 1:
                    enc.eval()
                    hd.eval()
                    with torch.no_grad():
                        hv = enc(x_va.to(device))
                        zv = z_va.to(device)
                        mv = m_va.to(device)
                        if m_name == "mlp_mse":
                            vl = float((((hd(hv).squeeze(-1) - zv).pow(2) * mv.float()).sum() / mv.float().sum()).item())
                        elif m_name == "indep_gauss":
                            vl = float((-(hd.log_prob(hv, zv) * mv.float()).sum() / mv.float().sum()).item())
                        else:
                            vl = float((-hd.log_prob_masked(hv, zv, obs_mask=mv, normalize_by_count=True).mean()).item())
                    if vl < best_v:
                        best_v = vl
                        best_st = (copy.deepcopy(enc.state_dict()), copy.deepcopy(hd.state_dict()))

            assert best_st is not None
            enc.load_state_dict(best_st[0])
            hd.load_state_dict(best_st[1])
            enc.eval()
            hd.eval()
            trained_m[m_name] = (enc, hd)

        enc_mvn, hd_mvn = trained_m["coupled_poma_mvn"]
        assert isinstance(hd_mvn, LowRankMVNDensityHead)
        lap = PretrainAnchoredLaplaceHead(hd_mvn, prior_precision=2.5).to(device)
        with torch.no_grad():
            h_va_m = enc_mvn(x_va.to(device))
        lap.fit_laplace(h_va_m, z_va.to(device), m_va.to(device), update_mean=False, calibrate_scale=True)

        for mk in ["mlp_mse", "indep_gauss", "coupled_poma_mvn", "coupled_poma_laplace"]:
            enc = enc_mvn if mk == "coupled_poma_laplace" else trained_m[mk][0]
            hd = lap if mk == "coupled_poma_laplace" else trained_m[mk][1]
            with torch.no_grad():
                ht = enc(x_te.to(device))
                zt = z_te.to(device)
                mt = m_te.to(device)
                if mk == "mlp_mse":
                    mu_p = hd(ht).squeeze(-1)
                    jnll = float(((0.5 * ((zt - mu_p).pow(2) + math.log(2 * math.pi))) * mt.float()).sum().item() / mt.float().sum().item())
                elif mk == "indep_gauss":
                    mu_p, _ = hd(ht)
                    jnll = float((-(hd.log_prob(ht, zt) * mt.float()).sum() / mt.float().sum()).item())
                elif mk == "coupled_poma_mvn":
                    mu_p, _, _ = hd(ht)
                    jnll = float((-hd.log_prob_masked(ht, zt, obs_mask=mt, normalize_by_count=True).mean()).item())
                else:
                    mu_p = lap.decompose_uncertainty(ht)["mu"]
                    jnll = float((-lap.log_prob_masked(ht, zt, obs_mask=mt, normalize_by_count=True).mean()).item())
                mp_np = mu_p.cpu().numpy()
                zt_np = z_te.numpy()
                pear = float(np.nanmean([pearsonr(mp_np[mb_np[te][:, j], j], zt_np[mb_np[te][:, j], j]).statistic for j in range(k_prot) if mb_np[te][:, j].sum() >= 5]))
                mae = float(np.nanmean(np.where(mb_np[te], np.abs(mp_np - zt_np), np.nan)))
            o2b_records[mk].append({"masked_joint_nll": jnll, "pearson": pear, "mae": mae})

        # Exp O2c: Zero-Retraining Schur Imputation of Unmeasured MS Proteins (observe 25% / 50% of observed proteins)
        with torch.no_grad():
            ht = enc_mvn(x_te.to(device))
            zt = z_te.to(device)
            mt = m_te.to(device)
            mu0, dv0, u0 = hd_mvn(ht)
            var0 = dv0 + u0.pow(2).sum(dim=-1)

            # Evaluate consistently on the second half (channels 128..256) that are genuinely observed
            eval_half = torch.zeros_like(mt)
            eval_half[:, 128:] = mt[:, 128:]

            def _eval_sub(mp: torch.Tensor, vp: torch.Tensor) -> dict[str, float]:
                ef = eval_half.float()
                vp_c = torch.clamp(vp, min=1e-5)
                mae_s = float(((zt - mp).abs() * ef).sum().item() / ef.sum().item())
                nll_s = float(((0.5 * ((zt - mp).pow(2) / vp_c + vp_c.log() + math.log(2 * math.pi))) * ef).sum().item() / ef.sum().item())
                return {"mae": mae_s, "nll": nll_s}

            o2c_records["marginal_0_obs"].append(_eval_sub(mu0, var0))

            obs25 = torch.zeros_like(mt)
            obs25[:, :64] = mt[:, :64]
            pm25, pv25 = hd_mvn.conditional_posterior(ht, zt, obs25)
            o2c_records["schur_25pct_obs"].append(_eval_sub(pm25, pv25))

            obs50 = torch.zeros_like(mt)
            obs50[:, :128] = mt[:, :128]
            pm50, pv50 = hd_mvn.conditional_posterior(ht, zt, obs50)
            o2c_records["schur_50pct_obs"].append(_eval_sub(pm50, pv50))

        # Exp O2d: Cross-Cancer Transfer BRCA -> LUAD (k=16 calibration tumors)
        p_luad = rng.permutation(len(x_luad))
        cal_l, ev_l = p_luad[:16], p_luad[16:]
        with torch.no_grad():
            h_l_cal = enc_mvn(x_luad[cal_l].to(device))
            h_l_ev = enc_mvn(x_luad[ev_l].to(device))
            z_l_cal, m_l_cal = z_luad[cal_l].to(device), m_luad[cal_l].to(device)
            z_l_ev, m_l_ev = z_luad[ev_l].to(device), m_luad[ev_l].to(device)

            nll_zs = float((-hd_mvn.log_prob_masked(h_l_ev, z_l_ev, obs_mask=m_l_ev, normalize_by_count=True).mean()).item())
            mae_zs = float((((hd_mvn(h_l_ev)[0] - z_l_ev).abs()) * m_l_ev.float()).sum().item() / m_l_ev.float().sum().item())

        lap_l = PretrainAnchoredLaplaceHead(hd_mvn, prior_precision=2.0).to(device)
        lap_l.fit_laplace(h_l_cal, z_l_cal, m_l_cal, update_mean=True, calibrate_scale=True)
        with torch.no_grad():
            nll_lap_l = float((-lap_l.log_prob_masked(h_l_ev, z_l_ev, obs_mask=m_l_ev, normalize_by_count=True).mean()).item())
            mae_lap_l = float((((lap_l.decompose_uncertainty(h_l_ev)["mu"] - z_l_ev).abs()) * m_l_ev.float()).sum().item() / m_l_ev.float().sum().item())

        hd_ft_l = copy.deepcopy(hd_mvn)
        opt_ftl = torch.optim.Adam(hd_ft_l.parameters(), lr=4e-3)
        hd_ft_l.train()
        for _ in range(35):
            lft = -hd_ft_l.log_prob_masked(h_l_cal.detach(), z_l_cal, obs_mask=m_l_cal, normalize_by_count=True).mean()
            opt_ftl.zero_grad()
            lft.backward()
            opt_ftl.step()
        hd_ft_l.eval()
        with torch.no_grad():
            nll_ft_l = float((-hd_ft_l.log_prob_masked(h_l_ev, z_l_ev, obs_mask=m_l_ev, normalize_by_count=True).mean()).item())
            mae_ft_l = float((((hd_ft_l(h_l_ev)[0] - z_l_ev).abs()) * m_l_ev.float()).sum().item() / m_l_ev.float().sum().item())

        o2d_records["zero_shot_brca_to_luad"].append({"masked_joint_nll": nll_zs, "mae": mae_zs})
        o2d_records["k16_gradient_ft_luad"].append({"masked_joint_nll": nll_ft_l, "mae": mae_ft_l})
        o2d_records["k16_poma_laplace_luad"].append({"masked_joint_nll": nll_lap_l, "mae": mae_lap_l})

    def _agg(d: dict[str, list[dict[str, float]]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, lst in d.items():
            out[k] = {m: float(np.mean([r[m] for r in lst])) for m in lst[0]}
            for m in lst[0]:
                out[k][f"{m}_se"] = float(np.std([r[m] for r in lst], ddof=0) / math.sqrt(len(lst)))
        return out

    final_out = {
        "config": {
            "smoke_test": args.smoke_test,
            "device": str(device),
            "n_brca_tumors": int(len(prot_brca)),
            "n_luad_tumors": int(len(prot_luad)),
            "k_protein_panel": k_prot,
            "brca_ms_missing_rate": emp_miss_brca,
            "luad_ms_missing_rate": emp_miss_luad,
            "n_seeds": len(seeds),
            "elapsed_sec": time.time() - t0,
        },
        "exp_o2a_gene_level_esm2_sequence_plus_mrna": exp_o2a,
        "exp_o2b_patient_coupled_panel_brca": _agg(o2b_records),
        "exp_o2c_zero_retraining_schur_proteomics": _agg(o2c_records),
        "exp_o2d_cross_cancer_brca_to_luad_k16": _agg(o2d_records),
    }
    out_p = RESULTS_DIR / (
        "multiomics_track2_smoke.json" if args.smoke_test else "multiomics_track2_cptac_proteogenomics.json"
    )
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(final_out, indent=2), encoding="utf-8")
    print(f"[Multi-Omics Track 2] Saved results to {out_p} in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
