"""Run Fair, Prompt-Aligned, Budget-Matched (K=22) Representative Baselines
on the Full-Census Benchmark Suite (N = 3,045, zero test leakage).

All baselines strictly match Ripple-9B's output budget (11 up + 11 down = 22 genes)
and use ONLY structured entity/context features present in the LLM prompt
(NO external goa_human.gaf.gz GO annotations, NO external canonical_smiles / moa-broad):

  1. random_prior_k22      : Uniform random 11 up / 11 down from the full HGNC protein-coding gene universe
  2. global_freq_k22       : Most frequent directional training DEGs (perturbation-invariant prior)
  3. prompt_ridge_k22      : Multi-output L2 Ridge on prompt features ([target, cell_line] for gene;
                             [drug, targets, moa_fine, cell_line, driver_mutations] for drug)
  4. prompt_idf_ridge_k22  : Frequency-debiased IDF-weighted prompt-feature Ridge
  5. scvi_latent_k22       : Leak-free scVI (NB-VAE) + Latent Shift (scGen-style):
                             fits scvi.model.SCVI strictly on training pseudobulk expression
                             profiles + training cell-line controls, regresses latent shift
                             Delta_z from prompt features, decodes z_ctrl(test_cl) + Delta_z_hat
                             through the scVI decoder, and ranks top-11 up / top-11 down DEGs.

Outputs standardized predictions.jsonl files under:
  evaluation/results/full_census_v5/fair_baselines/<baseline_name>/<suite_name>/predictions.jsonl
"""

from __future__ import annotations

import argparse
import ast
import gzip
import json
import math
import os
import random
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

import numpy as np
import pandas as pd
import pyarrow.dataset as ds
from scipy import sparse
from sklearn.feature_extraction.text import TfidfVectorizer

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "evaluation"))

CENSUS_DIR = ROOT / "data/benchmark"
META_DIR = ROOT / "data/metadata"
TRAIN_DIR = ROOT / "data/train_denoised"
OUT_ROOT = ROOT / "outputs/fair_baselines"

GENE_SUITES = ["val_hct116_120", "test_hct116_160", "ood_rpe1_full_903", "ood_jurkat_full_878"]
DRUG_SUITES = ["drug_unseen_full_400", "drug_ood_cl_full_584"]
K_UP = 11
K_DN = 11  # Total 22 genes — matches Ripple-9B's median output length (22 genes)

GENE_CL_PARQUET = {
    "HCT116": ROOT / "data/xatlas_pie_v3/de/hct116.parquet",
    "HEK293T": ROOT / "data/xatlas_pie_v3/de/hek293t.parquet",
    "K562": ROOT / "data/replogle_pie_v3/de/K562.parquet",
    "HepG2": ROOT / "data/replogle_pie_v3/de/hepg2.parquet",
    "RPE1": ROOT / "data/replogle_pie_v3/de/RPE1.parquet",
    "Jurkat": ROOT / "data/replogle_pie_v3/de/jurkat.parquet",
}


def load_jsonl(p: Path) -> list[dict[str, Any]]:
    if not p.exists() and p.with_suffix(p.suffix + ".gz").exists():
        p = p.with_suffix(p.suffix + ".gz")
    if p.suffix == ".gz":
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return [json.loads(l) for l in f if l.strip()]
    return [json.loads(l) for l in p.read_text(encoding="utf-8").splitlines() if l.strip()]


def load_freq_map(p: Path) -> dict[str, float]:
    d = json.loads(p.read_text(encoding="utf-8"))
    return d.get("gene_freq", d)


def parse_gt(r: dict[str, Any]) -> tuple[list[str], list[str]]:
    gt = json.loads(r["ground_truth_json"])
    return gt["upregulated"], gt["downregulated"]


def load_hgnc_alias_map() -> tuple[set[str], dict[str, str]]:
    """Return (official_upper_set, alias_upper -> official_upper)."""
    df = pd.read_csv(META_DIR / "gene_with_protein_product.txt", sep="\t", low_memory=False)
    official: set[str] = set()
    alias_map: dict[str, str] = {}
    for _, row in df.iterrows():
        sym = str(row["symbol"]).strip().upper()
        if not sym or sym == "NAN":
            continue
        official.add(sym)
        alias_map[sym] = sym
        for col in ("prev_symbol", "alias_symbol"):
            val = row.get(col)
            if pd.notna(val):
                for tok in str(val).replace('"', "").split("|"):
                    t = tok.strip().upper()
                    if t and t not in official and t not in alias_map:
                        alias_map[t] = sym
    return official, alias_map


def save_preds(out_path: Path, rows: list[dict[str, Any]], preds: list[tuple[list[str], list[str]]]) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as f:
        for r, (up, dn) in zip(rows, preds):
            up_clean, dn_clean, seen = [], [], set()
            for g in up:
                gu = str(g).strip().upper()
                if gu and gu not in seen:
                    seen.add(gu)
                    up_clean.append(gu)
            for g in dn:
                gu = str(g).strip().upper()
                if gu and gu not in seen:
                    seen.add(gu)
                    dn_clean.append(gu)
            obj = {"upregulated": up_clean, "downregulated": dn_clean}
            rec = {
                "cell_line": r["cell_line"],
                "gene_target": r.get("gene_target", r.get("drug_name", "")),
                "gene_split": r.get("gene_split", "all"),
                "generalization_quadrant": r.get("generalization_quadrant", "all"),
                "size_bucket": r.get("size_bucket", "all"),
                "in_kd": r.get("in_kd", False),
                "raw_content": f"```json\n{json.dumps(obj, ensure_ascii=False)}\n```",
            }
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")


def dual_ridge_solve(X_tr: sparse.csr_matrix, Y_tr: np.ndarray, X_ev: sparse.csr_matrix, alpha: float = 10.0) -> np.ndarray:
    n = X_tr.shape[0]
    K_tr = (X_tr @ X_tr.T).toarray().astype(np.float64)
    K_tr[np.diag_indices(n)] += float(alpha)
    coef = np.linalg.solve(K_tr, Y_tr.astype(np.float64))
    K_ev = (X_ev @ X_tr.T).toarray().astype(np.float64)
    return (K_ev @ coef).astype(np.float32)


def centered_dual_ridge_solve(
    X_tr: sparse.csr_matrix, Y_tr: np.ndarray, X_ev: sparse.csr_matrix, alpha: float = 10.0
) -> np.ndarray:
    """Exact L2 Ridge regression with intercept (mathematically identical to sklearn Ridge(alpha, fit_intercept=True))."""
    n = X_tr.shape[0]
    y_mean = Y_tr.mean(axis=0, keepdims=True).astype(np.float64)
    Yc = Y_tr.astype(np.float64) - y_mean
    # Exact centered kernel K_c = (X - x_bar)(X - x_bar)^T via gram matrix centering
    K_tr = (X_tr @ X_tr.T).toarray().astype(np.float64)
    k_tr_row = K_tr.mean(axis=1, keepdims=True)
    k_tr_col = K_tr.mean(axis=0, keepdims=True)
    k_tr_all = float(K_tr.mean())
    Kc_tr = K_tr - k_tr_row - k_tr_col + k_tr_all
    Kc_tr[np.diag_indices(n)] += float(alpha)
    coef = np.linalg.solve(Kc_tr, Yc)

    K_ev = (X_ev @ X_tr.T).toarray().astype(np.float64)
    k_ev_row = K_ev.mean(axis=1, keepdims=True)
    Kc_ev = K_ev - k_ev_row - k_tr_col + k_tr_all
    return (Kc_ev @ coef + y_mean).astype(np.float32)


def gene_prompt_doc(r: dict[str, Any]) -> str:
    return f"TGT_{r['gene_target'].strip().upper()} CL_{r['cell_line'].strip()}"


def drug_prompt_doc(r: dict[str, Any]) -> str:
    cl = str(r["cell_line"]).strip()
    dn = str(r.get("drug_name", "")).strip().replace(" ", "_")
    mf = str(r.get("moa_fine", "")).strip().replace(" ", "_")
    tgts = " ".join(
        f"TGT_{t.strip().upper()}"
        for t in str(r.get("drug_targets", "")).replace(";", ",").split(",")
        if t.strip()
    )
    drvs = " ".join(f"DRV_{str(g).strip().upper()}" for g in (r.get("driver_mutations") or []))
    return f"DRUG_{dn} MOAF_{mf} {tgts} CL_{cl} {drvs}"


def extract_control_profile(
    parquet_path: Path, vocab_index: dict[str, int], alias_map: dict[str, str]
) -> np.ndarray:
    """Read ONLY unperturbed control ref_mean from the first target in a parquet file (ZERO test perturbation leakage)."""
    import pyarrow.parquet as pq

    pf = pq.ParquetFile(parquet_path)
    first_rg = pf.read_row_group(0, columns=["target", "feature", "ref_mean"])
    t0 = first_rg.column("target")[0].as_py()
    dset = ds.dataset(parquet_path, format="parquet")
    tbl = dset.to_table(columns=["feature", "ref_mean"], filter=ds.field("target") == t0)
    feats = tbl.column("feature").to_pylist()
    refs = tbl.column("ref_mean").to_numpy()
    vec = np.zeros(len(vocab_index), dtype=np.float32)
    for f, v in zip(feats, refs):
        fu = alias_map.get(str(f).strip().upper(), str(f).strip().upper())
        idx = vocab_index.get(fu)
        if idx is not None and np.isfinite(v) and v > 0:
            vec[idx] = float(v)
    return vec


def extract_gene_train_profiles(
    train_rows: list[dict[str, Any]],
    vocab: list[str],
    alias_map: dict[str, str],
) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Build (N_train, G) training target_mean matrix + dict of unperturbed control ref_mean for all 6 gene cell lines."""
    v2i = {g: i for i, g in enumerate(vocab)}
    n_tr, G = len(train_rows), len(vocab)
    X_pert = np.zeros((n_tr, G), dtype=np.float32)

    # 1. Extract unperturbed control ref_mean for all 6 cell lines (ZERO perturbed test data touched)
    ctrl_profiles: dict[str, np.ndarray] = {}
    for cl, p in GENE_CL_PARQUET.items():
        ctrl_profiles[cl] = extract_control_profile(p, v2i, alias_map)
        print(f"  [scVI-gene] ctrl {cl:8s}: nonzero={(ctrl_profiles[cl] > 0).sum()}/{G}, sum={ctrl_profiles[cl].sum():.1f}")

    # 2. Extract ONLY training perturbed target_mean per training cell line
    rows_by_cl: dict[str, list[tuple[int, str]]] = {}
    for i, r in enumerate(train_rows):
        rows_by_cl.setdefault(r["cell_line"], []).append((i, r["gene_target"].strip().upper()))

    # Build reverse alias lookup from vocab -> raw feature names that could appear in parquet
    vocab_upper_set = set(vocab)
    for cl, items in rows_by_cl.items():
        p = GENE_CL_PARQUET[cl]
        dset = ds.dataset(p, format="parquet")
        raw_tgts = dset.to_table(columns=["target"]).column("target").unique().to_pylist()
        upper_to_raw = {str(t).strip().upper(): t for t in raw_tgts}
        # also map aliases
        for t in raw_tgts:
            can = alias_map.get(str(t).strip().upper(), str(t).strip().upper())
            upper_to_raw.setdefault(can, t)

        wanted_raw = []
        raw_to_row_idxs: dict[str, list[int]] = {}
        matched = 0
        for row_idx, tgt_u in items:
            raw_t = upper_to_raw.get(tgt_u) or upper_to_raw.get(alias_map.get(tgt_u, tgt_u))
            if raw_t is not None:
                matched += 1
                raw_to_row_idxs.setdefault(raw_t, []).append(row_idx)
                wanted_raw.append(raw_t)
            else:
                X_pert[row_idx] = ctrl_profiles[cl]
        wanted_raw = sorted(set(wanted_raw))
        print(f"  [scVI-gene] train {cl:8s}: matched {matched}/{len(items)} targets")

        tbl = dset.to_table(
            columns=["target", "feature", "target_mean"],
            filter=ds.field("target").isin(wanted_raw),
        )
        t_arr = tbl.column("target").to_pylist()
        f_arr = tbl.column("feature").to_pylist()
        m_arr = tbl.column("target_mean").to_numpy()

        # Precompute feature -> vocab col mapping on unique features
        uniq_f = set(f_arr)
        f_to_col = {}
        for f in uniq_f:
            fu = alias_map.get(str(f).strip().upper(), str(f).strip().upper())
            if fu in v2i:
                f_to_col[f] = v2i[fu]

        for t, f, val in zip(t_arr, f_arr, m_arr):
            col = f_to_col.get(f)
            if col is not None and np.isfinite(val) and val > 0:
                for ridx in raw_to_row_idxs[t]:
                    X_pert[ridx, col] = float(val)

    return X_pert, ctrl_profiles


def _parse_tahoe_target(s: str) -> tuple[str, float] | None:
    try:
        parsed = ast.literal_eval(s)
        if isinstance(parsed, list) and parsed and isinstance(parsed[0], tuple) and len(parsed[0]) >= 2:
            return str(parsed[0][0]).strip(), float(parsed[0][1])
    except Exception:
        pass
    return None


def extract_drug_train_profiles(
    train_rows: list[dict[str, Any]],
    all_eval_rows: list[dict[str, Any]],
    vocab: list[str],
    alias_map: dict[str, str],
) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Build (N_train, G) training target_mean matrix + dict of unperturbed DMSO control ref_mean for all 10 drug cell lines."""
    v2i = {g: i for i, g in enumerate(vocab)}
    n_tr, G = len(train_rows), len(vocab)
    X_pert = np.zeros((n_tr, G), dtype=np.float32)

    # Map cell_line -> cvcl_id across train & eval
    cl_to_cvcl: dict[str, str] = {}
    for r in train_rows + all_eval_rows:
        cl_to_cvcl[r["cell_line"]] = r["cvcl_id"]

    # 1. Extract unperturbed DMSO control ref_mean for all 10 drug cell lines
    ctrl_profiles: dict[str, np.ndarray] = {}
    for cl, cvcl in sorted(cl_to_cvcl.items()):
        p = ROOT / f"data/tahoe_pie_v3/de/{cvcl}.parquet"
        ctrl_profiles[cl] = extract_control_profile(p, v2i, alias_map)
        print(f"  [scVI-drug] ctrl {cl:10s} ({cvcl}): nonzero={(ctrl_profiles[cl] > 0).sum()}/{G}, sum={ctrl_profiles[cl].sum():.1f}")

    # 2. Extract ONLY training drug perturbed profiles per training cell line
    rows_by_cl: dict[str, list[tuple[int, str, float]]] = {}
    for i, r in enumerate(train_rows):
        rows_by_cl.setdefault(r["cell_line"], []).append((i, str(r["drug_name"]).strip(), float(r["dose"])))

    for cl, items in sorted(rows_by_cl.items()):
        cvcl = cl_to_cvcl[cl]
        p = ROOT / f"data/tahoe_pie_v3/de/{cvcl}.parquet"
        dset = ds.dataset(p, format="parquet")
        raw_tgts = dset.to_table(columns=["target"]).column("target").unique().to_pylist()
        key_to_raw: dict[tuple[str, float], str] = {}
        name_to_raw: dict[str, list[tuple[float, str]]] = {}
        for rt in raw_tgts:
            parsed = _parse_tahoe_target(rt)
            if parsed is not None:
                dname, dose = parsed
                key_to_raw[(dname, round(dose, 6))] = rt
                name_to_raw.setdefault(dname, []).append((dose, rt))

        raw_to_row_idxs: dict[str, list[int]] = {}
        wanted_raw = []
        matched = 0
        for ridx, dname, dose in items:
            rt = key_to_raw.get((dname, round(dose, 6)))
            if rt is None and dname in name_to_raw:
                # closest dose match if rounding differs slightly
                rt = min(name_to_raw[dname], key=lambda x: abs(x[0] - dose))[1]
            if rt is not None:
                matched += 1
                raw_to_row_idxs.setdefault(rt, []).append(ridx)
                wanted_raw.append(rt)
            else:
                X_pert[ridx] = ctrl_profiles[cl]
        wanted_raw = sorted(set(wanted_raw))
        print(f"  [scVI-drug] train {cl:10s}: matched {matched}/{len(items)} drug-dose rows")

        tbl = dset.to_table(
            columns=["target", "feature", "target_mean"],
            filter=ds.field("target").isin(wanted_raw),
        )
        t_arr = tbl.column("target").to_pylist()
        f_arr = tbl.column("feature").to_pylist()
        m_arr = tbl.column("target_mean").to_numpy()

        f_to_col = {}
        for f in set(f_arr):
            fu = alias_map.get(str(f).strip().upper(), str(f).strip().upper())
            if fu in v2i:
                f_to_col[f] = v2i[fu]

        for t, f, val in zip(t_arr, f_arr, m_arr):
            col = f_to_col.get(f)
            if col is not None and np.isfinite(val) and val > 0:
                for ridx in raw_to_row_idxs[t]:
                    X_pert[ridx, col] = float(val)

    return X_pert, ctrl_profiles


def fit_predict_scvi_latent(
    X_train_pert: np.ndarray,
    train_cls: list[str],
    ctrl_profiles: dict[str, np.ndarray],
    X_feat_tr: sparse.csr_matrix,
    eval_suites: dict[str, tuple[list[dict[str, Any]], sparse.csr_matrix]],
    vocab: list[str],
    *,
    is_gene: bool,
    epochs: int = 150,
    n_latent: int = 32,
    use_gpu: bool = True,
    seed: int = 42,
) -> dict[str, list[tuple[list[str], list[str]]]]:
    """Train scVI strictly on training perturbed + training control profiles; predict latent shifts on test tracks."""
    import anndata as ad
    import scvi
    import torch

    scvi.settings.seed = seed
    np.random.seed(seed)
    torch.manual_seed(seed)

    # Convert CP10k pseudobulk means to non-negative integer count scale (library ~100k)
    COUNT_SCALE = 10.0
    train_unique_cls = sorted(set(train_cls))
    ctrl_train_mat = np.stack([ctrl_profiles[c] for c in train_unique_cls], axis=0)
    X_fit_raw = np.vstack([X_train_pert, ctrl_train_mat])
    X_fit_counts = np.rint(np.clip(X_fit_raw * COUNT_SCALE, 0.0, None)).astype(np.float32)

    adata_train = ad.AnnData(X=sparse.csr_matrix(X_fit_counts))
    adata_train.var_names = vocab
    scvi.model.SCVI.setup_anndata(adata_train)

    model = scvi.model.SCVI(
        adata_train,
        n_latent=n_latent,
        n_layers=2,
        n_hidden=128,
        gene_likelihood="nb",
    )
    accel = "gpu" if (use_gpu and torch.cuda.is_available()) else "cpu"
    print(f"  [scVI] Training NB-VAE on {adata_train.shape} for {epochs} epochs on {accel}...")
    t0 = time.time()
    model.train(
        max_epochs=epochs,
        accelerator=accel,
        devices=1,
        batch_size=128,
        early_stopping=False,
        enable_progress_bar=False,
    )
    print(f"  [scVI] Training done in {time.time() - t0:.1f}s")

    # Encode training perturbed profiles
    Z_fit = model.get_latent_representation(adata_train, give_mean=True)
    Z_tr_pert = Z_fit[: len(X_train_pert)]

    # Encode ALL cell lines' unperturbed controls (train + test OOD cell lines — ONLY unperturbed ref_mean!)
    all_cls = sorted(ctrl_profiles.keys())
    X_ctrl_all = np.rint(np.clip(np.stack([ctrl_profiles[c] for c in all_cls], axis=0) * COUNT_SCALE, 0.0, None)).astype(np.float32)
    adata_ctrl = ad.AnnData(X=sparse.csr_matrix(X_ctrl_all))
    adata_ctrl.var_names = vocab
    Z_ctrl_arr = model.get_latent_representation(adata_ctrl, give_mean=True)
    Z_ctrl_map = {c: Z_ctrl_arr[i] for i, c in enumerate(all_cls)}

    # Library size (log total counts) for each cell line's control profile
    lib_map = {c: float(np.log(max(X_ctrl_all[i].sum(), 1.0))) for i, c in enumerate(all_cls)}

    # Training latent shifts Delta_z = z_pert - z_ctrl(cl)
    Z_tr_ctrl = np.stack([Z_ctrl_map[c] for c in train_cls], axis=0)
    dZ_tr = Z_tr_pert - Z_tr_ctrl

    # Helper to decode latent vector(s) back to normalized expression scale (sums to 1 -> * 1e4 for CP10k)
    model.module.eval()
    device = next(model.module.parameters()).device

    @torch.no_grad()
    def decode_z(z_np: np.ndarray, lib_np: np.ndarray) -> np.ndarray:
        z_t = torch.tensor(z_np, dtype=torch.float32, device=device)
        lib_t = torch.tensor(lib_np[:, None], dtype=torch.float32, device=device)
        batch_t = torch.zeros((len(z_np), 1), dtype=torch.long, device=device)
        gen = model.module.generative(z=z_t, library=lib_t, batch_index=batch_t)
        if "px" in gen and hasattr(gen["px"], "scale") and gen["px"].scale is not None:
            scale = gen["px"].scale.detach().cpu().numpy()
        elif "px_scale" in gen:
            scale = gen["px_scale"].detach().cpu().numpy()
        else:
            rate = gen["px"].mu.detach().cpu().numpy()
            scale = rate / np.maximum(rate.sum(axis=1, keepdims=True), 1e-8)
        return scale * 1e4  # CP10k scale

    # Decode each cell line's control once
    ctrl_decoded: dict[str, np.ndarray] = {}
    z_c_mat = np.stack([Z_ctrl_map[c] for c in all_cls], axis=0)
    lib_c_vec = np.array([lib_map[c] for c in all_cls], dtype=np.float32)
    dec_c = decode_z(z_c_mat, lib_c_vec)
    for i, c in enumerate(all_cls):
        ctrl_decoded[c] = dec_c[i]

    # Predict latent shifts and decode for every eval suite
    out_preds: dict[str, list[tuple[list[str], list[str]]]] = {}
    for sname, (rows, X_feat_ev) in eval_suites.items():
        dZ_hat = centered_dual_ridge_solve(X_feat_tr, dZ_tr, X_feat_ev, alpha=10.0)
        z_pred = np.stack([Z_ctrl_map[r["cell_line"]] for r in rows], axis=0) + dZ_hat
        lib_ev = np.array([lib_map[r["cell_line"]] for r in rows], dtype=np.float32)
        mu_pred = decode_z(z_pred, lib_ev)
        mu_ctrl = np.stack([ctrl_decoded[r["cell_line"]] for r in rows], axis=0)
        lfc = np.log2((mu_pred + 0.1) / (mu_ctrl + 0.1))

        preds = []
        for i, r in enumerate(rows):
            tgt = r["gene_target"].strip().upper() if is_gene else ""
            row_lfc = lfc[i]
            up_idx = np.argsort(-row_lfc)
            dn_idx = np.argsort(row_lfc)
            u = [vocab[j] for j in up_idx if vocab[j] != tgt and row_lfc[j] > 0][:K_UP]
            d = [vocab[j] for j in dn_idx if vocab[j] != tgt and row_lfc[j] < 0][:K_DN]
            preds.append((u, d))
        out_preds[sname] = preds
        print(f"  [scVI] Decoded {sname} (N={len(rows)})")

    return out_preds


def run_gene_track(run_scvi: bool, scvi_epochs: int, use_gpu: bool, official_hgnc: set[str], alias_map: dict[str, str]) -> None:
    print("\n=== Running Fair Gene Track Baselines (K=22, N=2,061) ===")
    train_rows = load_jsonl(TRAIN_DIR / "v3_gene_train_denoised.jsonl.gz")
    gene_freq = load_freq_map(META_DIR / "v3_gene_freq_clean.json")
    prior_map = json.loads((META_DIR / "v3_gene_control_top200.json").read_text(encoding="utf-8"))
    all_suites = {s: load_jsonl(CENSUS_DIR / f"{s}.jsonl") for s in GENE_SUITES}

    # Global freq
    g_up, g_dn, deg_cnt = Counter(), Counter(), Counter()
    for r in train_rows:
        u, d = parse_gt(r)
        g_up.update(u)
        g_dn.update(d)
        deg_cnt.update(u)
        deg_cnt.update(d)
    global_top_up = [g for g, _ in g_up.most_common(K_UP * 3)]
    global_top_dn = [g for g, _ in g_dn.most_common(K_DN * 3)]

    vocab_ridge = [g for g, _ in deg_cnt.most_common()]
    g2i = {g: i for i, g in enumerate(vocab_ridge)}
    idf_vec = np.array([1.0 / math.log2(2.0 + gene_freq.get(g, 0.0) * 50.0) for g in vocab_ridge], dtype=np.float32)

    vec = TfidfVectorizer(lowercase=False, token_pattern=r"[^\s]+", min_df=1)
    X_tr = vec.fit_transform([gene_prompt_doc(r) for r in train_rows])

    Y_tr = np.zeros((len(train_rows), len(vocab_ridge)), dtype=np.float32)
    Y_tr_idf = np.zeros((len(train_rows), len(vocab_ridge)), dtype=np.float32)
    for i, r in enumerate(train_rows):
        u, d = parse_gt(r)
        for rk, g in enumerate(u):
            if g in g2i:
                w = 1.0 / (1.0 + 0.02 * rk)
                Y_tr[i, g2i[g]] = w
                Y_tr_idf[i, g2i[g]] = w * idf_vec[g2i[g]]
        for rk, g in enumerate(d):
            if g in g2i:
                w = 1.0 / (1.0 + 0.02 * rk)
                Y_tr[i, g2i[g]] = -w
                Y_tr_idf[i, g2i[g]] = -w * idf_vec[g2i[g]]

    rng = random.Random(42)
    hgnc_pool = sorted(official_hgnc)
    eval_feat_map: dict[str, tuple[list[dict[str, Any]], sparse.csr_matrix]] = {}
    for sname, rows in all_suites.items():
        X_ev = vec.transform([gene_prompt_doc(r) for r in rows])
        eval_feat_map[sname] = (rows, X_ev)
        pred_std = centered_dual_ridge_solve(X_tr, Y_tr, X_ev, alpha=10.0)
        pred_idf = centered_dual_ridge_solve(X_tr, Y_tr_idf, X_ev, alpha=10.0)

        p_rand, p_gf, p_ridge, p_idfridge = [], [], [], []
        for i, r in enumerate(rows):
            cl, tgt = r["cell_line"], r["gene_target"]
            samp = rng.sample(hgnc_pool, K_UP + K_DN + 1)
            samp = [g for g in samp if g != tgt][: K_UP + K_DN]
            p_rand.append((samp[:K_UP], samp[K_UP : K_UP + K_DN]))
            p_gf.append(([g for g in global_top_up if g != tgt][:K_UP], [g for g in global_top_dn if g != tgt][:K_DN]))

            rs = pred_std[i]
            u = [vocab_ridge[j] for j in np.argsort(-rs) if vocab_ridge[j] != tgt and rs[j] > 0][:K_UP]
            d = [vocab_ridge[j] for j in np.argsort(rs) if vocab_ridge[j] != tgt and rs[j] < 0][:K_DN]
            p_ridge.append((u, d))

            ri = pred_idf[i]
            u2 = [vocab_ridge[j] for j in np.argsort(-ri) if vocab_ridge[j] != tgt and ri[j] > 0][:K_UP]
            d2 = [vocab_ridge[j] for j in np.argsort(ri) if vocab_ridge[j] != tgt and ri[j] < 0][:K_DN]
            p_idfridge.append((u2, d2))

        for bname, plist in [
            ("random_prior_k22", p_rand),
            ("global_freq_k22", p_gf),
            ("prompt_ridge_k22", p_ridge),
            ("prompt_idf_ridge_k22", p_idfridge),
        ]:
            save_preds(OUT_ROOT / bname / sname / "predictions.jsonl", rows, plist)
        print(f"  Saved 4 fair tabular gene baselines for {sname} (N={len(rows)})")

    if run_scvi:
        # Build 3,000-gene HGNC vocabulary: top-2,500 training DEGs + top control-expressed genes
        vocab_scvi = [g for g in vocab_ridge[:2500] if g in official_hgnc]
        seen_v = set(vocab_scvi)
        for cl in ("HCT116", "HEK293T", "K562", "HepG2"):
            for g in prior_map.get(cl, []):
                gu = alias_map.get(g.upper(), g.upper())
                if gu in official_hgnc and gu not in seen_v:
                    vocab_scvi.append(gu)
                    seen_v.add(gu)
        # Pad up to 3,000 from remaining DEG counts
        for g, _ in deg_cnt.most_common(5000):
            if len(vocab_scvi) >= 3000:
                break
            gu = alias_map.get(g.upper(), g.upper())
            if gu in official_hgnc and gu not in seen_v:
                vocab_scvi.append(gu)
                seen_v.add(gu)
        vocab_scvi = vocab_scvi[:3000]
        print(f"  [scVI-gene] vocab size = {len(vocab_scvi)}")

        X_tr_pert, ctrl_profs = extract_gene_train_profiles(train_rows, vocab_scvi, alias_map)
        scvi_preds = fit_predict_scvi_latent(
            X_tr_pert,
            [r["cell_line"] for r in train_rows],
            ctrl_profs,
            X_tr,
            eval_feat_map,
            vocab_scvi,
            is_gene=True,
            epochs=scvi_epochs,
            use_gpu=use_gpu,
        )
        for sname, plist in scvi_preds.items():
            save_preds(OUT_ROOT / "scvi_latent_k22" / sname / "predictions.jsonl", all_suites[sname], plist)


def run_drug_track(run_scvi: bool, scvi_epochs: int, use_gpu: bool, official_hgnc: set[str], alias_map: dict[str, str]) -> None:
    print("\n=== Running Fair Drug Track Baselines (K=22, N=984) ===")
    train_rows = load_jsonl(TRAIN_DIR / "v3_drug_train_denoised.jsonl.gz")
    drug_freq = load_freq_map(META_DIR / "v3_drug_gene_freq_clean.json")
    prior_map = json.loads((META_DIR / "v3_tahoe_control_top200.json").read_text(encoding="utf-8"))
    all_suites = {s: load_jsonl(CENSUS_DIR / f"{s}.jsonl") for s in DRUG_SUITES}

    g_up, g_dn, deg_cnt = Counter(), Counter(), Counter()
    for r in train_rows:
        u, d = parse_gt(r)
        g_up.update(u)
        g_dn.update(d)
        deg_cnt.update(u)
        deg_cnt.update(d)
    global_top_up = [g for g, _ in g_up.most_common(K_UP * 3)]
    global_top_dn = [g for g, _ in g_dn.most_common(K_DN * 3)]

    vocab_ridge = [g for g, _ in deg_cnt.most_common()]
    g2i = {g: i for i, g in enumerate(vocab_ridge)}
    idf_vec = np.array([1.0 / math.log2(2.0 + drug_freq.get(g, 0.0) * 50.0) for g in vocab_ridge], dtype=np.float32)

    vec = TfidfVectorizer(lowercase=False, token_pattern=r"[^\s]+", min_df=1)
    X_tr = vec.fit_transform([drug_prompt_doc(r) for r in train_rows])

    Y_tr = np.zeros((len(train_rows), len(vocab_ridge)), dtype=np.float32)
    Y_tr_idf = np.zeros((len(train_rows), len(vocab_ridge)), dtype=np.float32)
    for i, r in enumerate(train_rows):
        u, d = parse_gt(r)
        for rk, g in enumerate(u):
            if g in g2i:
                w = 1.0 / (1.0 + 0.02 * rk)
                Y_tr[i, g2i[g]] = w
                Y_tr_idf[i, g2i[g]] = w * idf_vec[g2i[g]]
        for rk, g in enumerate(d):
            if g in g2i:
                w = 1.0 / (1.0 + 0.02 * rk)
                Y_tr[i, g2i[g]] = -w
                Y_tr_idf[i, g2i[g]] = -w * idf_vec[g2i[g]]

    rng = random.Random(42)
    hgnc_pool = sorted(official_hgnc)
    eval_feat_map: dict[str, tuple[list[dict[str, Any]], sparse.csr_matrix]] = {}
    all_eval_flat: list[dict[str, Any]] = []
    for sname, rows in all_suites.items():
        all_eval_flat.extend(rows)
        X_ev = vec.transform([drug_prompt_doc(r) for r in rows])
        eval_feat_map[sname] = (rows, X_ev)
        pred_std = centered_dual_ridge_solve(X_tr, Y_tr, X_ev, alpha=10.0)
        pred_idf = centered_dual_ridge_solve(X_tr, Y_tr_idf, X_ev, alpha=10.0)

        p_rand, p_gf, p_ridge, p_idfridge = [], [], [], []
        for i, r in enumerate(rows):
            samp = rng.sample(hgnc_pool, K_UP + K_DN)
            p_rand.append((samp[:K_UP], samp[K_UP : K_UP + K_DN]))
            p_gf.append((global_top_up[:K_UP], global_top_dn[:K_DN]))

            rs = pred_std[i]
            u = [vocab_ridge[j] for j in np.argsort(-rs) if rs[j] > 0][:K_UP]
            d = [vocab_ridge[j] for j in np.argsort(rs) if rs[j] < 0][:K_DN]
            p_ridge.append((u, d))

            ri = pred_idf[i]
            u2 = [vocab_ridge[j] for j in np.argsort(-ri) if ri[j] > 0][:K_UP]
            d2 = [vocab_ridge[j] for j in np.argsort(ri) if ri[j] < 0][:K_DN]
            p_idfridge.append((u2, d2))

        for bname, plist in [
            ("random_prior_k22", p_rand),
            ("global_freq_k22", p_gf),
            ("prompt_ridge_k22", p_ridge),
            ("prompt_idf_ridge_k22", p_idfridge),
        ]:
            save_preds(OUT_ROOT / bname / sname / "predictions.jsonl", rows, plist)
        print(f"  Saved 4 fair tabular drug baselines for {sname} (N={len(rows)})")

    if run_scvi:
        vocab_scvi = [g for g in vocab_ridge[:2500] if g in official_hgnc]
        seen_v = set(vocab_scvi)
        for cl in sorted({r["cell_line"] for r in train_rows}):
            for g in prior_map.get(cl, []):
                gu = alias_map.get(g.upper(), g.upper())
                if gu in official_hgnc and gu not in seen_v:
                    vocab_scvi.append(gu)
                    seen_v.add(gu)
        for g, _ in deg_cnt.most_common(5000):
            if len(vocab_scvi) >= 3000:
                break
            gu = alias_map.get(g.upper(), g.upper())
            if gu in official_hgnc and gu not in seen_v:
                vocab_scvi.append(gu)
                seen_v.add(gu)
        vocab_scvi = vocab_scvi[:3000]
        print(f"  [scVI-drug] vocab size = {len(vocab_scvi)}")

        X_tr_pert, ctrl_profs = extract_drug_train_profiles(train_rows, all_eval_flat, vocab_scvi, alias_map)
        scvi_preds = fit_predict_scvi_latent(
            X_tr_pert,
            [r["cell_line"] for r in train_rows],
            ctrl_profs,
            X_tr,
            eval_feat_map,
            vocab_scvi,
            is_gene=False,
            epochs=scvi_epochs,
            use_gpu=use_gpu,
        )
        for sname, plist in scvi_preds.items():
            save_preds(OUT_ROOT / "scvi_latent_k22" / sname / "predictions.jsonl", all_suites[sname], plist)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--no_scvi", action="store_true")
    ap.add_argument("--scvi_epochs", type=int, default=150)
    ap.add_argument("--cpu", action="store_true")
    args = ap.parse_args()

    official_hgnc, alias_map = load_hgnc_alias_map()
    run_gene_track(not args.no_scvi, args.scvi_epochs, not args.cpu, official_hgnc, alias_map)
    run_drug_track(not args.no_scvi, args.scvi_epochs, not args.cpu, official_hgnc, alias_map)
    print("\nALL FAIR BASELINES COMPLETE.")


if __name__ == "__main__":
    main()
