#!/usr/bin/env python3
"""Shared 3-suite metric library & Wilcoxon DEG cache builder for CellGemma vs EPPT on D-SPIN.

Strictly isolated helper module for the D-SPIN 33-fold CellGemma investigation.
Provides bit-for-bit identical evaluation across all three metric suites:

  Suite 1 — SOTA 2,000-HVG Metrics (non-floor fold-train HVGs, scBalFlow/chemCPA protocol):
      - ``huber``, ``pearson``, ``spearman``, ``mse``, ``changed_huber``

  Suite 2 — EPPT Full-Gene Changed-Tail Metrics (21,145 genes, |true LFC| > 1.0):
    Matches ``scripts/changed_metrics/changed_metrics_by_tail.py``:
      - ``eppt_changed_huber``, ``eppt_changed_pearson``, ``eppt_changed_spearman``
      - Companion protein-coding (14,501 genes) ``|true LFC| > 1.0`` sensitivity:
        ``eppt_pc_changed_huber``, ``eppt_pc_changed_pearson``, ``eppt_pc_changed_spearman``
      - Companion full-panel (all 21,145 genes) metrics:
        ``eppt_full_huber``, ``eppt_full_pearson``, ``eppt_full_spearman``

  Suite 3 — CellGemma / cell-eval Metrics (14,501 protein-coding genes, raw log1p shifts):
    Ground-truth DEGs computed per (drug, cell_type) via two-sided single-cell Wilcoxon
    rank-sum test with Benjamini-Hochberg FDR (``p_adj < 0.05``):
      - ``pearson_delta_all`` (Pearson Δ across all 14,501 protein-coding genes)
      - ``deg20_wilcox_expr_r2``, ``deg20_wilcox_delta_pearson``
      - ``deg100_wilcox_expr_r2``, ``deg100_wilcox_delta_pearson``
      - ``deg20_expr_r2``, ``deg20_delta_pearson`` (|true_delta|-ranked continuity)
      - ``deg100_expr_r2``, ``deg100_delta_pearson`` (|true_delta|-ranked continuity)
      - ``de_spearman_lfc`` (Spearman ρ over Wilcoxon sig DEGs p_adj < 0.05)
      - ``de_roc_auc``, ``de_pr_auc`` (genome-wide classification of sig DEGs by |Δ_pred|)
      - ``overlap_at_100``, ``overlap_at_50``, ``overlap_at_20``, ``overlap_at_100_absdelta``

Can be invoked directly as a CLI to pre-build the shared Wilcoxon DEG cache across
all 33 D-SPIN folds::

    .venv/bin/python scripts/model_result_comparison/helpers/cellgemma_dspin_3suite_lib.py
"""

from __future__ import annotations

import argparse
import json
import os
import re
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score, roc_auc_score

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[2]

DSPIN_H5AD = Path("path/to/d-spin_processed.h5ad")
DSPIN_SPLIT_JSON = Path("path/to/d-spin_drug_split.json")
DSPIN_SIGNIF_CSV = Path("path/to/validated_group_metrics.csv")
DSPIN_RUN_DIR = Path("path/to/d-spin")
DSPIN_LODO_DIR = Path("path/to/lodo")
DSPIN_LFC_PARAMS_JSON = Path("path/to/d-spin_lfc_compression_params.json")
DEFAULT_OUT_DIR = Path("path/to/cellgemma_dspin")
DEFAULT_DEG_CACHE = DEFAULT_OUT_DIR / "wilcoxon_deg_cache.npz"
DEFAULT_CG_VOCAB_JSON = Path("path/to/cellgemma/decoders/tahoe/mean_delta_global.json")

CONDITION_COL = "condition_merged"
CONTROL_VALUE = "CONTROL"
CELLTYPE_COL = "cell_type_coarse"

REPORT_TO_DATASET_DRUG = {
    "(+:-)-Sulfinpyrazone": "(+/-)-Sulfinpyrazone",
    "BMS202 (PD-1_PD-L1 inhibitor 2)": "BMS202 (PD-1/PD-L1 inhibitor 2)",
    "PD-1_PD-L1 inhibitor 1": "PD-1/PD-L1 inhibitor 1",
    "Dexrazoxane HCl": "Dexrazoxane HCI",
}


def safe_key(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip()).strip("_")


def load_cellgemma_protein_vocab(vocab_json: Path = DEFAULT_CG_VOCAB_JSON) -> set[str]:
    if not vocab_json.is_file():
        hf_home = Path(os.environ.get("HF_HOME", Path.home() / ".cache/huggingface"))
        hub_dir = hf_home / "hub/models--google--cellgemma-e4b/snapshots"
        matches = sorted(hub_dir.glob("*/decoders/tahoe/mean_delta_global.json"))
        if matches:
            vocab_json = matches[-1]
        else:
            raise FileNotFoundError(
                f"CellGemma protein-coding vocabulary JSON not found at {vocab_json}"
            )
    with open(vocab_json, encoding="utf-8") as f:
        mean_deltas = json.load(f)
    return {g.upper() for g in mean_deltas.keys()}


def get_protein_mask(adata: ad.AnnData, cg_protein_genes: set[str]) -> np.ndarray:
    if "gene_name" in adata.var.columns:
        symbols = [str(g).strip().upper() for g in adata.var["gene_name"]]
    else:
        symbols = [str(g).strip().upper() for g in adata.var_names]
    return np.array([g in cg_protein_genes for g in symbols], dtype=bool)


# ── Low-level correlation / R2 / Huber helpers ─────────────────────────────


def _corr_1d_nan(a: np.ndarray, b: np.ndarray, method: str = "pearson") -> float:
    """1D Pearson or Spearman returning NaN when < 3 elements or zero variance."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if a.size < 3 or b.size < 3:
        return float("nan")
    if method == "spearman":
        a = rankdata(a).astype(np.float64)
        b = rankdata(b).astype(np.float64)
    if np.std(a) <= 1e-12 or np.std(b) <= 1e-12:
        return float("nan")
    ac = a - a.mean()
    bc = b - b.mean()
    den = float(np.sqrt(np.sum(ac * ac) * np.sum(bc * bc)))
    return float(np.sum(ac * bc) / den) if den > 1e-12 else float("nan")


def _corr_rows_nan(a: np.ndarray, b: np.ndarray, method: str = "pearson") -> np.ndarray:
    """Row-wise correlation between [n, k] `a` and [k] `b`; NaN when k < 3 or constant."""
    n, k = a.shape
    if k < 3:
        return np.full(n, np.nan, dtype=np.float64)
    a64 = np.asarray(a, dtype=np.float64)
    b64 = np.asarray(b, dtype=np.float64)
    if method == "spearman":
        a64 = rankdata(a64, axis=1).astype(np.float64)
        b64 = rankdata(b64).astype(np.float64)
    ac = a64 - a64.mean(axis=1, keepdims=True)
    bc = b64 - b64.mean()
    b_ss = float(bc @ bc)
    if b_ss <= 1e-24:
        return np.full(n, np.nan, dtype=np.float64)
    a_ss = (ac * ac).sum(axis=1)
    den = np.sqrt(a_ss * b_ss)
    out = np.full(n, np.nan, dtype=np.float64)
    ok = (a_ss > 1e-24) & (den > 1e-12)
    out[ok] = (ac[ok] @ bc) / den[ok]
    return out


def _r2_score_1d(y_pred: np.ndarray, y_true: np.ndarray) -> float:
    yp = np.asarray(y_pred, dtype=np.float64)
    yt = np.asarray(y_true, dtype=np.float64)
    ss_res = float(np.sum((yp - yt) ** 2))
    ss_tot = float(np.sum((yt - np.mean(yt)) ** 2))
    if ss_tot <= 1e-12:
        return float("nan")
    return 1.0 - ss_res / ss_tot


def _weighted_nanmean(values: list[float], weights: list[float]) -> float:
    v = np.asarray(values, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    ok = np.isfinite(v) & (w > 0)
    if not np.any(ok):
        return float("nan")
    return float(np.sum(v[ok] * w[ok]) / np.sum(w[ok]))


def _nanmean_list(values: list[float]) -> float:
    v = np.asarray(values, dtype=np.float64)
    ok = np.isfinite(v)
    return float(np.mean(v[ok])) if np.any(ok) else float("nan")


# ── Suite 2: EPPT Full-Gene |LFC| > 1.0 Metrics ───────────────────────────


def evaluate_suite2_eppt_full_lfc(
    preds_full: np.ndarray,
    true_full: np.ndarray,
    heldout_cts: np.ndarray,
    protein_mask: np.ndarray | None = None,
    thresh: float = 1.0,
) -> dict[str, float]:
    """Compute Suite 2 EPPT metrics on full 21,145-gene LFC space (|true LFC| > 1.0).

    Follows ``scripts/changed_metrics/changed_metrics_by_tail.py`` exactly:
      - Within each cell type, computes per-cell Huber (delta=1.0), Pearson r,
        and Spearman rho over genes where ``|true LFC| > thresh`` (requires
        >= 3 changed genes and non-constant predictions; NaN otherwise).
      - Averages per-cell scores within each cell type, then equally across
        cell types for the held-out drug (matching ``changed_metrics_by_tail.py``).
      - Also reports all 21,145 gene Huber/Pearson/Spearman and (when
        ``protein_mask`` is supplied) the 14,501 protein-coding ``|LFC| > 1.0``
        sensitivity check.
    """
    present_cts = sorted(set(heldout_cts))
    chg_huber_cts, chg_pear_cts, chg_spear_cts, n_chg_cts = [], [], [], []
    full_huber_cts, full_pear_cts, full_spear_cts = [], [], []
    pc_chg_huber_cts, pc_chg_pear_cts, pc_chg_spear_cts, n_pc_chg_cts = [], [], [], []

    for ct in present_cts:
        ct_mask = heldout_cts == ct
        P = np.asarray(preds_full[ct_mask], dtype=np.float32)
        t = np.asarray(true_full[ct_mask][0], dtype=np.float32)

        d = P - t
        absd = np.abs(d)
        hub = np.where(absd <= 1.0, 0.5 * d * d, absd - 0.5)

        full_huber_cts.append(float(hub.mean()))
        fp = _corr_rows_nan(P, t, method="pearson")
        fs = _corr_rows_nan(P, t, method="spearman")
        full_pear_cts.append(
            float(np.nanmean(fp)) if np.isfinite(fp).any() else float("nan")
        )
        full_spear_cts.append(
            float(np.nanmean(fs)) if np.isfinite(fs).any() else float("nan")
        )

        chg = np.abs(t) > thresh
        n_chg = int(chg.sum())
        n_chg_cts.append(float(n_chg))
        if n_chg > 0:
            chg_huber_cts.append(float(hub[:, chg].mean()))
        else:
            chg_huber_cts.append(float("nan"))

        if n_chg >= 3:
            cp = _corr_rows_nan(P[:, chg], t[chg], method="pearson")
            cs = _corr_rows_nan(P[:, chg], t[chg], method="spearman")
            chg_pear_cts.append(
                float(np.nanmean(cp)) if np.isfinite(cp).any() else float("nan")
            )
            chg_spear_cts.append(
                float(np.nanmean(cs)) if np.isfinite(cs).any() else float("nan")
            )
        else:
            chg_pear_cts.append(float("nan"))
            chg_spear_cts.append(float("nan"))

        if protein_mask is not None:
            pc_chg = chg & protein_mask
            n_pc_chg = int(pc_chg.sum())
            n_pc_chg_cts.append(float(n_pc_chg))
            if n_pc_chg > 0:
                pc_chg_huber_cts.append(float(hub[:, pc_chg].mean()))
            else:
                pc_chg_huber_cts.append(float("nan"))
            if n_pc_chg >= 3:
                pcp = _corr_rows_nan(P[:, pc_chg], t[pc_chg], method="pearson")
                pcs = _corr_rows_nan(P[:, pc_chg], t[pc_chg], method="spearman")
                pc_chg_pear_cts.append(
                    float(np.nanmean(pcp)) if np.isfinite(pcp).any() else float("nan")
                )
                pc_chg_spear_cts.append(
                    float(np.nanmean(pcs)) if np.isfinite(pcs).any() else float("nan")
                )
            else:
                pc_chg_pear_cts.append(float("nan"))
                pc_chg_spear_cts.append(float("nan"))

    out = {
        "eppt_n_changed_genes_mean": float(np.mean(n_chg_cts)),
        "eppt_changed_huber": _nanmean_list(chg_huber_cts),
        "eppt_changed_pearson": _nanmean_list(chg_pear_cts),
        "eppt_changed_spearman": _nanmean_list(chg_spear_cts),
        "eppt_full_huber": _nanmean_list(full_huber_cts),
        "eppt_full_pearson": _nanmean_list(full_pear_cts),
        "eppt_full_spearman": _nanmean_list(full_spear_cts),
    }
    if protein_mask is not None:
        out.update(
            {
                "eppt_pc_n_changed_genes_mean": float(np.mean(n_pc_chg_cts)),
                "eppt_pc_changed_huber": _nanmean_list(pc_chg_huber_cts),
                "eppt_pc_changed_pearson": _nanmean_list(pc_chg_pear_cts),
                "eppt_pc_changed_spearman": _nanmean_list(pc_chg_spear_cts),
            }
        )
    return out


# ── Suite 1: SOTA 2,000-HVG Metrics ───────────────────────────────────────


def evaluate_suite1_sota_hvg(
    preds_hvg: np.ndarray,
    true_hvg: np.ndarray,
    is_no_change: bool = False,
) -> dict[str, float]:
    """Compute Suite 1 SOTA 2,000-HVG metrics (cell-weighted, exact match to SOTA pipeline)."""
    P = np.asarray(preds_hvg, dtype=np.float32)
    Y = np.asarray(true_hvg, dtype=np.float32)
    d = P - Y
    absd = np.abs(d)
    per_gene_huber = np.where(absd <= 1.0, 0.5 * d * d, absd - 0.5)
    per_gene_mse = d * d

    changed = np.abs(Y) > 1.0
    n_changed = changed.sum(axis=1)
    safe_n = np.maximum(n_changed, 1)
    changed_huber = np.where(
        n_changed > 0, (per_gene_huber * changed).sum(axis=1) / safe_n, np.nan
    )

    if is_no_change:
        pearson_mean = float("nan")
        spearman_mean = float("nan")
    else:
        # Match run_cellgemma_dspin_lodo.per_sample_correlation exactly
        a = P.astype(np.float64)
        b = Y.astype(np.float64)
        ac = a - a.mean(axis=1, keepdims=True)
        bc = b - b.mean(axis=1, keepdims=True)
        den = np.sqrt((ac * ac).sum(axis=1) * (bc * bc).sum(axis=1))
        pr = np.zeros(a.shape[0], dtype=np.float64)
        valid = (P.std(axis=1) > 1e-12) & (Y.std(axis=1) > 1e-12) & (den > 1e-12)
        pr[valid] = (ac[valid] * bc[valid]).sum(axis=1) / den[valid]
        pearson_mean = float(np.mean(pr))

        ar = rankdata(P, axis=1).astype(np.float64)
        br = rankdata(Y, axis=1).astype(np.float64)
        arc = ar - ar.mean(axis=1, keepdims=True)
        brc = br - br.mean(axis=1, keepdims=True)
        rden = np.sqrt((arc * arc).sum(axis=1) * (brc * brc).sum(axis=1))
        sp = np.zeros(a.shape[0], dtype=np.float64)
        rvalid = (P.std(axis=1) > 1e-12) & (Y.std(axis=1) > 1e-12) & (rden > 1e-12)
        sp[rvalid] = (arc[rvalid] * brc[rvalid]).sum(axis=1) / rden[rvalid]
        spearman_mean = float(np.mean(sp))

    return {
        "huber": float(per_gene_huber.mean()),
        "spearman": spearman_mean,
        "pearson": pearson_mean,
        "mse": float(per_gene_mse.mean()),
        "changed_huber": (
            float(np.nanmean(changed_huber))
            if np.isfinite(changed_huber).any()
            else float("nan")
        ),
    }


# ── Suite 3: CellGemma / cell-eval Metrics (14,501 protein-coding genes) ──


def _overlap_at_k(abs_dp: np.ndarray, true_order: np.ndarray, k: int) -> float:
    k_eff = min(k, len(abs_dp), len(true_order))
    if k_eff <= 0:
        return float("nan")
    if float(np.max(abs_dp)) <= 1e-12:
        # Constant zero prediction cannot rank genes
        return 0.0
    pred_top = set(np.argsort(abs_dp)[::-1][:k_eff].tolist())
    true_top = set(true_order[:k_eff].tolist())
    return float(len(pred_top & true_top) / k_eff)


def evaluate_suite3_cellgemma_celleval(
    heldout_drug: str,
    pred_by_ct: dict[str, np.ndarray],
    true_by_ct: dict[str, np.ndarray],
    ctrl_by_ct: dict[str, np.ndarray],
    cell_counts_by_ct: dict[str, int],
    protein_mask: np.ndarray,
    deg_cache: dict[tuple[str, str], dict[str, np.ndarray]],
) -> dict[str, float]:
    """Compute full Suite 3 CellGemma / cell-eval metrics over all 14,501 protein-coding genes."""
    weights: list[float] = []
    n_sig_list: list[float] = []
    p_all: list[float] = []

    w_r2_20, w_r2_100, w_pd_20, w_pd_100 = [], [], [], []
    d_r2_20, d_r2_100, d_pd_20, d_pd_100 = [], [], [], []
    de_sp_lfc: list[float] = []
    roc_list, pr_list = [], []
    ov20, ov50, ov100, ov100_absd = [], [], [], []

    for ct, n_c in cell_counts_by_ct.items():
        yp = np.asarray(pred_by_ct[ct][protein_mask], dtype=np.float64)
        yt = np.asarray(true_by_ct[ct][protein_mask], dtype=np.float64)
        xc = np.asarray(ctrl_by_ct[ct][protein_mask], dtype=np.float64)
        dp = yp - xc
        dt = yt - xc
        abs_dp = np.abs(dp)

        entry = deg_cache[(heldout_drug, ct)]
        sig_mask = entry["sig_mask"]
        wilcox_ord = entry["wilcox_order"]
        absd_ord = entry["absdelta_order"]

        weights.append(float(n_c))
        n_sig_list.append(float(sig_mask.sum()))
        p_all.append(_corr_1d_nan(dp, dt, "pearson"))

        # Wilcoxon-ranked DEG20 & DEG100 (verbatim cell-eval)
        w20, w100 = wilcox_ord[:20], wilcox_ord[:100]
        w_r2_20.append(_r2_score_1d(yp[w20], yt[w20]))
        w_r2_100.append(_r2_score_1d(yp[w100], yt[w100]))
        w_pd_20.append(_corr_1d_nan(dp[w20], dt[w20], "pearson"))
        w_pd_100.append(_corr_1d_nan(dp[w100], dt[w100], "pearson"))

        # |true_delta|-ranked DEG20 & DEG100 (continuity with initial run)
        d20, d100 = absd_ord[:20], absd_ord[:100]
        d_r2_20.append(_r2_score_1d(yp[d20], yt[d20]))
        d_r2_100.append(_r2_score_1d(yp[d100], yt[d100]))
        d_pd_20.append(_corr_1d_nan(dp[d20], dt[d20], "pearson"))
        d_pd_100.append(_corr_1d_nan(dp[d100], dt[d100], "pearson"))

        # DE Spearman LFC over Wilcoxon significant DEGs (p_adj < 0.05)
        n_sig = int(sig_mask.sum())
        if n_sig >= 3:
            de_sp_lfc.append(_corr_1d_nan(dp[sig_mask], dt[sig_mask], "spearman"))
        else:
            de_sp_lfc.append(float("nan"))

        # Genome-wide ROC-AUC & PR-AUC classifying sig DEGs (p_adj < 0.05) by |dp|
        if 0 < n_sig < len(sig_mask):
            y_bin = sig_mask.astype(np.int32)
            roc_list.append(float(roc_auc_score(y_bin, abs_dp)))
            pr_list.append(float(average_precision_score(y_bin, abs_dp)))
        else:
            roc_list.append(float("nan"))
            pr_list.append(float("nan"))

        # Top-K Overlap against Wilcoxon DEGs (+ |true_delta| @ 100)
        ov20.append(_overlap_at_k(abs_dp, wilcox_ord, 20))
        ov50.append(_overlap_at_k(abs_dp, wilcox_ord, 50))
        ov100.append(_overlap_at_k(abs_dp, wilcox_ord, 100))
        ov100_absd.append(_overlap_at_k(abs_dp, absd_ord, 100))

    return {
        "n_sig_degs_mean": _weighted_nanmean(n_sig_list, weights),
        "pearson_delta_all": _weighted_nanmean(p_all, weights),
        "deg20_wilcox_expr_r2": _weighted_nanmean(w_r2_20, weights),
        "deg100_wilcox_expr_r2": _weighted_nanmean(w_r2_100, weights),
        "deg20_wilcox_delta_pearson": _weighted_nanmean(w_pd_20, weights),
        "deg100_wilcox_delta_pearson": _weighted_nanmean(w_pd_100, weights),
        "deg20_expr_r2": _weighted_nanmean(d_r2_20, weights),
        "deg100_expr_r2": _weighted_nanmean(d_r2_100, weights),
        "deg20_delta_pearson": _weighted_nanmean(d_pd_20, weights),
        "deg100_delta_pearson": _weighted_nanmean(d_pd_100, weights),
        "de_spearman_lfc": _weighted_nanmean(de_sp_lfc, weights),
        "de_roc_auc": _weighted_nanmean(roc_list, weights),
        "de_pr_auc": _weighted_nanmean(pr_list, weights),
        "overlap_at_100": _weighted_nanmean(ov100, weights),
        "overlap_at_50": _weighted_nanmean(ov50, weights),
        "overlap_at_20": _weighted_nanmean(ov20, weights),
        "overlap_at_100_absdelta": _weighted_nanmean(ov100_absd, weights),
    }


# ── Ground-Truth Wilcoxon DEG Cache Builder & Loader ──────────────────────


def compute_single_cell_wilcoxon_degs(
    adata: ad.AnnData,
    ct_held_idx: np.ndarray,
    ct_ctrl_idx: np.ndarray,
    protein_idx: np.ndarray,
    alpha: float = 0.05,
) -> dict[str, np.ndarray]:
    """Run two-sided Wilcoxon rank-sum + BH FDR on 14,501 protein-coding genes."""
    n_pc = len(protein_idx)
    X_pert = adata.X[ct_held_idx][:, protein_idx]
    X_ctrl = adata.X[ct_ctrl_idx][:, protein_idx]

    if sparse.issparse(X_pert) or sparse.issparse(X_ctrl):
        X_comb = sparse.vstack(
            [sparse.csr_matrix(X_pert), sparse.csr_matrix(X_ctrl)], format="csr"
        )
    else:
        X_comb = np.vstack([np.asarray(X_pert), np.asarray(X_ctrl)])

    n_pert = len(ct_held_idx)
    n_ctrl = len(ct_ctrl_idx)
    true_delta = np.asarray(X_pert.mean(axis=0)).ravel().astype(
        np.float64
    ) - np.asarray(X_ctrl.mean(axis=0)).ravel().astype(np.float64)

    tmp = ad.AnnData(
        X=X_comb,
        obs=pd.DataFrame(
            {"grp": pd.Categorical(["pert"] * n_pert + ["ctrl"] * n_ctrl)}
        ),
        var=pd.DataFrame(index=[str(i) for i in range(n_pc)]),
    )
    sc.tl.rank_genes_groups(
        tmp,
        groupby="grp",
        groups=["pert"],
        reference="ctrl",
        method="wilcoxon",
        corr_method="benjamini-hochberg",
        tie_correct=True,
        pts=False,
        use_raw=False,
    )
    rgg = tmp.uns["rank_genes_groups"]
    names = np.asarray(rgg["names"]["pert"], dtype=int)
    pvals_raw = np.asarray(rgg["pvals"]["pert"], dtype=np.float64)
    padj_raw = np.asarray(rgg["pvals_adj"]["pert"], dtype=np.float64)
    z_raw = np.asarray(rgg["scores"]["pert"], dtype=np.float64)

    pvals = np.ones(n_pc, dtype=np.float64)
    padj = np.ones(n_pc, dtype=np.float64)
    z_scores = np.zeros(n_pc, dtype=np.float64)
    pvals[names] = pvals_raw
    padj[names] = padj_raw
    z_scores[names] = z_raw

    sig_mask = np.isfinite(padj) & (padj < alpha)

    # Sort by ascending p-value, tie-broken by descending |z|, then descending |true_delta|
    p_sort = np.where(np.isfinite(pvals), pvals, 1.0)
    z_sort = -np.abs(np.where(np.isfinite(z_scores), z_scores, 0.0))
    d_sort = -np.abs(true_delta)
    wilcox_order = np.lexsort((d_sort, z_sort, p_sort)).astype(np.int32)
    absdelta_order = np.argsort(d_sort).astype(np.int32)

    return {
        "sig_mask": sig_mask.astype(np.bool_),
        "wilcox_order": wilcox_order,
        "absdelta_order": absdelta_order,
        "pvals_adj": padj.astype(np.float32),
        "z_scores": z_scores.astype(np.float32),
    }


def _discover_dspin_assignments(
    lodo_dir: Path, all_drugs: list[str]
) -> dict[str, Path]:
    if not lodo_dir.is_dir():
        raise FileNotFoundError(f"D-SPIN LODO directory not found: {lodo_dir}")
    safe_map = {safe_key(d): d for d in all_drugs}
    found: dict[str, Path] = {}
    for fold_dir in sorted(lodo_dir.iterdir()):
        if not fold_dir.is_dir():
            continue
        assignments = fold_dir / "split_assignments.csv"
        if not assignments.is_file():
            continue
        heldout_drug = None
        res_p = fold_dir / "fold_result.json"
        if res_p.is_file():
            raw = json.load(open(res_p)).get("held_out_drug")
            if raw is not None:
                heldout_drug = REPORT_TO_DATASET_DRUG.get(
                    str(raw).strip(), str(raw).strip()
                )
        if heldout_drug is None:
            heldout_drug = safe_map.get(fold_dir.name)
        if heldout_drug is not None:
            found[heldout_drug] = assignments
    return found


def _read_dspin_fold_indices(
    assignments_path: Path,
    perturbations: np.ndarray,
    cell_types: np.ndarray,
    heldout_drug: str,
    all_drugs: list[str],
) -> tuple[np.ndarray, np.ndarray]:
    heldout_indices = np.flatnonzero(perturbations == heldout_drug)
    train_mask = (perturbations == CONTROL_VALUE) | np.isin(
        perturbations, [d for d in all_drugs if d != heldout_drug]
    )
    training_indices = np.flatnonzero(train_mask)
    assignments = pd.read_csv(assignments_path)
    if len(assignments) != len(training_indices):
        raise ValueError(
            f"{assignments_path}: {len(assignments)} rows != expected {len(training_indices)}"
        )
    splits = assignments["split"].astype(str).to_numpy()
    fold_train_indices = training_indices[splits == "train"]
    return fold_train_indices, heldout_indices


def build_wilcoxon_deg_cache(
    cache_path: Path = DEFAULT_DEG_CACHE,
    lodo_dir: Path = DSPIN_LODO_DIR,
    vocab_json: Path = DEFAULT_CG_VOCAB_JSON,
    drugs: list[str] | None = None,
    alpha: float = 0.05,
) -> Path:
    """Build and save the shared 33-fold single-cell Wilcoxon DEG cache."""
    t0 = time.time()
    cache_path.parent.mkdir(parents=True, exist_ok=True)

    split_data = json.load(open(DSPIN_SPLIT_JSON))
    all_drugs = [d.strip() for d in split_data["drugs"]]
    sig_df = pd.read_csv(DSPIN_SIGNIF_CSV)
    col = "heldout_drug" if "heldout_drug" in sig_df.columns else "fold"
    pool_33 = sorted(
        {
            REPORT_TO_DATASET_DRUG.get(str(d).strip(), str(d).strip())
            for d in sig_df[col].dropna().unique()
        }
    )
    available = _discover_dspin_assignments(lodo_dir, all_drugs)
    if drugs:
        target_drugs = [REPORT_TO_DATASET_DRUG.get(d.strip(), d.strip()) for d in drugs]
    else:
        target_drugs = sorted(d for d in pool_33 if d in available)

    cg_vocab = load_cellgemma_protein_vocab(vocab_json)
    print(f"Building shared Wilcoxon DEG cache for {len(target_drugs)} D-SPIN folds...")
    print(f"Loading {DSPIN_H5AD}...")
    adata = sc.read_h5ad(DSPIN_H5AD)
    adata.obs[CONDITION_COL] = adata.obs[CONDITION_COL].astype(str).str.strip()
    adata.obs[CELLTYPE_COL] = adata.obs[CELLTYPE_COL].astype(str).str.strip()
    perturbations = np.asarray(adata.obs[CONDITION_COL], dtype=str)
    cell_types = np.asarray(adata.obs[CELLTYPE_COL], dtype=str)

    protein_mask = get_protein_mask(adata, cg_vocab)
    protein_idx = np.flatnonzero(protein_mask).astype(np.int32)
    print(
        f"  Protein-coding genes matched: {len(protein_idx):,} / {adata.n_vars:,} "
        f"(FDR alpha={alpha})"
    )

    arrays: dict[str, np.ndarray] = {
        "protein_idx": protein_idx,
        "alpha": np.array([alpha], dtype=np.float64),
    }
    manifest: list[dict] = []

    for f_idx, drug in enumerate(target_drugs, start=1):
        f_t0 = time.time()
        fold_train_indices, heldout_indices = _read_dspin_fold_indices(
            available[drug], perturbations, cell_types, drug, all_drugs
        )
        train_ctrl_indices = fold_train_indices[
            perturbations[fold_train_indices] == CONTROL_VALUE
        ]
        heldout_cts = cell_types[heldout_indices]
        present_cts = sorted(set(heldout_cts))
        sig_counts = {}

        for ct in present_cts:
            ct_held_idx = heldout_indices[heldout_cts == ct]
            ct_ctrl_idx = train_ctrl_indices[cell_types[train_ctrl_indices] == ct]
            res = compute_single_cell_wilcoxon_degs(
                adata=adata,
                ct_held_idx=ct_held_idx,
                ct_ctrl_idx=ct_ctrl_idx,
                protein_idx=protein_idx,
                alpha=alpha,
            )
            prefix = f"k__{safe_key(drug)}__{safe_key(ct)}"
            arrays[f"{prefix}__sig_mask"] = res["sig_mask"]
            arrays[f"{prefix}__wilcox_order"] = res["wilcox_order"]
            arrays[f"{prefix}__absdelta_order"] = res["absdelta_order"]
            arrays[f"{prefix}__pvals_adj"] = res["pvals_adj"]
            arrays[f"{prefix}__z_scores"] = res["z_scores"]
            sig_counts[ct] = int(res["sig_mask"].sum())
            manifest.append(
                {
                    "heldout_drug": drug,
                    "cell_type": ct,
                    "prefix": prefix,
                    "n_pert_cells": int(len(ct_held_idx)),
                    "n_ctrl_cells": int(len(ct_ctrl_idx)),
                    "n_sig_degs": sig_counts[ct],
                }
            )
        print(
            f"  [wilcoxon {f_idx:2d}/{len(target_drugs)}] {drug:32s}  "
            f"sig_DEGs(p_adj<{alpha})={sig_counts}  ({time.time() - f_t0:.1f}s)"
        )

    arrays["manifest_json"] = np.array(json.dumps(manifest))
    np.savez_compressed(cache_path, **arrays)
    print(
        f"\nSaved shared Wilcoxon DEG cache ({len(manifest)} drug×cell_type groups) "
        f"to {cache_path} in {time.time() - t0:.1f}s"
    )
    return cache_path


def load_wilcoxon_deg_cache(
    cache_path: Path = DEFAULT_DEG_CACHE,
    expected_protein_mask: np.ndarray | None = None,
) -> dict[tuple[str, str], dict[str, np.ndarray]]:
    """Load cached Wilcoxon DEGs keyed by ``(heldout_drug, cell_type)``."""
    if not cache_path.is_file():
        raise FileNotFoundError(
            f"Wilcoxon DEG cache not found: {cache_path}\n"
            f"Build it first with:\n"
            f"  .venv/bin/python scripts/model_result_comparison/helpers/cellgemma_dspin_3suite_lib.py"
        )
    data = np.load(cache_path, allow_pickle=False)
    if expected_protein_mask is not None:
        exp_idx = np.flatnonzero(expected_protein_mask).astype(np.int32)
        if not np.array_equal(data["protein_idx"], exp_idx):
            raise ValueError(
                f"Protein-coding gene index mismatch between {cache_path} and current adata"
            )
    manifest = json.loads(str(data["manifest_json"]))
    cache: dict[tuple[str, str], dict[str, np.ndarray]] = {}
    for row in manifest:
        prefix = row["prefix"]
        cache[(row["heldout_drug"], row["cell_type"])] = {
            "sig_mask": np.asarray(data[f"{prefix}__sig_mask"], dtype=bool),
            "wilcox_order": np.asarray(data[f"{prefix}__wilcox_order"], dtype=np.int32),
            "absdelta_order": np.asarray(
                data[f"{prefix}__absdelta_order"], dtype=np.int32
            ),
            "pvals_adj": np.asarray(data[f"{prefix}__pvals_adj"], dtype=np.float32),
            "z_scores": np.asarray(data[f"{prefix}__z_scores"], dtype=np.float32),
        }
    return cache


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_DEG_CACHE)
    parser.add_argument("--dspin-lodo-dir", type=Path, default=DSPIN_LODO_DIR)
    parser.add_argument("--cg-vocab-json", type=Path, default=DEFAULT_CG_VOCAB_JSON)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--drugs", nargs="*", default=None)
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    build_wilcoxon_deg_cache(
        cache_path=args.output,
        lodo_dir=args.dspin_lodo_dir,
        vocab_json=args.cg_vocab_json,
        drugs=args.drugs,
        alpha=args.alpha,
    )
