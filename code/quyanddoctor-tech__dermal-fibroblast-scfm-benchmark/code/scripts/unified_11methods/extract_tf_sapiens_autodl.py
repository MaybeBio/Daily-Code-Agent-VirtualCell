#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
AutoDL-ready TranscriptFormer-Sapiens (2048-d) frozen embedding extractor.

100% interface-aligned with:
  - new_plan/exp_cross_tissue_slices.py (same raw-count validation, donor/label/exclude/cap keep_idx)
  - new_plan/exp_2d_scarcity.py & new_plan/exp_fusion_ablation.py (full obs_names order when no cap/exclude)

Environment note (AutoDL PyTorch 2.5.1 + CUDA 12.4):
  DO NOT run plain `pip install transcriptformer` (v0.6.1 pins torch==2.13.0 and overwrites PyTorch 2.5.1!).
  Install safely without touching PyTorch:
    git clone https://github.com/czi-ai/transcriptformer.git
    pip install --no-deps -e ./transcriptformer
    pip install hydra-core==1.3.2 pytorch-lightning==2.5.1 anndata scanpy boto3 h5py

Download weights (1.82 GB, includes config.json, model_weights.pt, vocabs/):
    curl -L -C - -o tf_sapiens.tar.gz https://czi-transcriptformer.s3.amazonaws.com/weights/tf_sapiens.tar.gz
    mkdir -p checkpoints/tf_sapiens && tar -xzf tf_sapiens.tar.gz -C checkpoints/tf_sapiens
"""

import argparse
import json
import os
import pickle
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


def validate_counts_matrix(X, sample_n=2000000):
    if sp.issparse(X):
        data = X.data
        shape = X.shape
    else:
        arr = np.asarray(X)
        data = arr.ravel()
        shape = arr.shape
    n = int(data.size)
    if n == 0:
        return {"ok": False, "reason": "empty", "shape": list(shape), "nnz": 0}
    if n <= sample_n:
        sample = data
    else:
        rng = np.random.default_rng(42)
        sample = data[rng.choice(n, size=sample_n, replace=False)]
    finite = bool(np.isfinite(sample).all())
    minv = float(np.min(sample))
    maxv = float(np.max(sample))
    int_frac = float(np.mean(np.abs(sample - np.round(sample)) < 1e-4))
    ok = bool(finite and minv >= 0 and int_frac > 0.999)
    reason = "ok"
    if not finite:
        reason = "non-finite values"
    elif minv < 0:
        reason = "negative values"
    elif int_frac <= 0.999:
        reason = "not integer counts"
    return {
        "ok": ok, "reason": reason, "shape": list(shape), "nnz": n,
        "min": minv, "max": maxv, "integer_fraction": round(int_frac, 6), "sampled": n > sample_n,
    }


def compute_keep_idx(obs: pd.DataFrame, args) -> np.ndarray:
    """Bit-identical cell filtering & donor capping logic matching exp_cross_tissue_slices.py."""
    use_filter = bool(args.apply_filter or args.cap_cells_per_donor > 0 or args.exclude_col)
    if not use_filter:
        return np.arange(len(obs), dtype=np.int64)

    filter_label_col = args.filter_label_col or args.label_col
    for req_c in [args.donor_col, filter_label_col, args.label_col]:
        if req_c not in obs.columns:
            raise SystemExit(f"Required obs column not found: {req_c}")

    d_ser = obs[args.donor_col].astype(str).str.strip()
    l_ser = obs[filter_label_col].astype(str).str.strip()
    bad_d = d_ser.str.lower().isin({"unknown", "na", "nan", "", "none", "pooled", "pooled_sample"})
    bad_l = l_ser.str.lower().isin({"unknown", "na", "nan", "", "none", "unassigned"})
    keep_mask = (~bad_d) & (~bad_l)

    if args.exclude_col:
        if args.exclude_col not in obs.columns:
            raise SystemExit(f"--exclude-col not found: {args.exclude_col}")
        ex_vals = set(x.strip() for x in args.exclude_values.split(",") if x.strip())
        ex_ser = obs[args.exclude_col].astype(str).str.strip()
        keep_mask = keep_mask & (~ex_ser.isin(ex_vals))

    vc_d = d_ser[keep_mask].value_counts()
    good_d = set(vc_d[vc_d >= args.min_cells_per_donor].index)
    keep_mask = keep_mask & d_ser.isin(good_d)

    vc_l = l_ser[keep_mask].value_counts()
    good_l = set(vc_l[vc_l >= args.min_cells_per_class].index)
    keep_mask = keep_mask & l_ser.isin(good_l)

    tgt_ser = obs[args.label_col].astype(str).str.strip()
    keep_mask = keep_mask & (~tgt_ser.str.lower().isin({"unknown", "na", "nan", "", "none", "unassigned"}))

    keep_idx = np.where(keep_mask.to_numpy())[0]
    if args.cap_cells_per_donor and args.cap_cells_per_donor > 0:
        rng_cap = np.random.default_rng(2026)
        sub_df = pd.DataFrame({"idx": keep_idx, "donor": d_ser.iloc[keep_idx].values})
        chosen_idx = []
        for _, g in sub_df.groupby("donor", sort=True):
            arr = g["idx"].to_numpy()
            if len(arr) > args.cap_cells_per_donor:
                arr = np.sort(rng_cap.choice(arr, size=args.cap_cells_per_donor, replace=False))
            chosen_idx.append(arr)
        keep_idx = np.sort(np.concatenate(chosen_idx)) if chosen_idx else np.array([], dtype=np.int64)
    return keep_idx.astype(np.int64)


def prepare_input_h5ad(args, dst_h5ad: str):
    """Validate raw counts, apply identical keep_idx filtering, map clean Ensembl IDs."""
    a = ad.read_h5ad(args.h5ad)
    x_info = validate_counts_matrix(a.X)
    raw_info = validate_counts_matrix(a.raw.X) if (a.raw is not None and a.raw.X is not None) else None
    clog = {"dataset": args.h5ad, "X": x_info, "raw.X": raw_info}
    print("[counts] X:", x_info, flush=True)
    if raw_info is not None:
        print("[counts] raw.X:", raw_info, flush=True)

    if raw_info and raw_info.get("ok"):
        X = a.raw.X
        var = a.raw.var.copy()
        var_names = a.raw.var_names.astype(str).to_numpy()
        clog["chosen"] = "raw.X"
    elif x_info.get("ok"):
        X = a.X
        var = a.var.copy()
        var_names = a.var_names.astype(str).to_numpy()
        clog["chosen"] = "X"
    else:
        clog["chosen"] = None
        clog["error"] = "no valid non-negative integer count matrix (raw.X and X invalid)"
        if not args.dry_run:
            os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
            with open(args.out + ".count_validation.json", "w", encoding="utf-8") as fh:
                json.dump(clog, fh, ensure_ascii=False, indent=2)
        raise SystemExit("raw counts validation failed: " + clog["error"])

    X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
    keep_idx = compute_keep_idx(a.obs, args)
    if len(keep_idx) == 0:
        raise SystemExit("Zero cells remaining after filtering!")
    X = X[keep_idx].tocsr()
    obs_sub = a.obs.iloc[keep_idx].copy()
    orig_obs_names = list(a.obs_names.astype(str).to_numpy()[keep_idx])
    print(f"[filter] kept {len(keep_idx)}/{a.n_obs} cells (chosen_counts={clog['chosen']})", flush=True)

    # Resolve Ensembl Gene IDs
    if "ensembl_id" in var.columns and (var["ensembl_id"].astype(str).str.startswith("ENSG").sum() > 5000):
        ens = var["ensembl_id"].astype(str).str.split(".").str[0].to_numpy()
    elif sum(str(g).startswith("ENSG") for g in var_names) > 5000:
        ens = np.array([g.split(".")[0] for g in var_names], dtype=object)
    else:
        if not args.sym2ens_pkl or not os.path.exists(args.sym2ens_pkl):
            raise SystemExit(
                "Input h5ad lacks Ensembl IDs; pass --sym2ens-pkl bioinfo/models/geneformer/geneformer/gene_name_id_dict_gc104M.pkl"
            )
        with open(args.sym2ens_pkl, "rb") as f:
            s2e = pickle.load(f)
        syms = var["gene_symbol"].astype(str).to_numpy() if "gene_symbol" in var.columns else var_names
        ens = np.array([s2e.get(s, s2e.get(s.upper(), "")) for s in syms], dtype=object)

    valid_mask = np.array([str(e).startswith("ENSG") for e in ens], dtype=bool)
    valid_idx = np.where(valid_mask)[0]
    gene_sums = np.asarray(X[:, valid_idx].sum(axis=0)).ravel()

    best_col = {}
    for pos, col_i in enumerate(valid_idx):
        eid = str(ens[col_i])
        u = float(gene_sums[pos])
        if eid not in best_col or u > best_col[eid][1]:
            best_col[eid] = (int(col_i), u)

    keep_cols = sorted(v[0] for v in best_col.values())
    keep_ens = [str(ens[c]) for c in keep_cols]
    print(f"[genes] mapped unique ENSG={len(keep_ens)}/{X.shape[1]}", flush=True)

    if args.dry_run:
        return orig_obs_names, clog, len(keep_ens)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out + ".count_validation.json", "w", encoding="utf-8") as fh:
        json.dump(clog, fh, ensure_ascii=False, indent=2)

    X_clean = X[:, keep_cols].tocsr()
    obs_clean = obs_sub.copy()
    obs_clean["__orig_obs_name"] = np.array(orig_obs_names, dtype=object)
    obs_clean["__orig_row_idx"] = np.arange(len(orig_obs_names), dtype=np.int64)

    var_clean = var.iloc[keep_cols].copy()
    var_clean["ensembl_id"] = keep_ens
    var_clean.index = pd.Index(keep_ens, name="ensembl_id")

    out_ad = ad.AnnData(X=X_clean, obs=obs_clean, var=var_clean)
    out_ad.obs_names = pd.Index(orig_obs_names)
    out_ad.write_h5ad(dst_h5ad)
    print(f"[prep] wrote {dst_h5ad}: shape={out_ad.shape}", flush=True)
    return orig_obs_names, clog, len(keep_ens)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--checkpoint-dir", default="checkpoints/tf_sapiens",
                    help="Directory containing config.json, model_weights.pt, vocabs/")
    ap.add_argument("--out", required=True, help="Output .npy path (float32, N x 2048)")
    ap.add_argument("--sym2ens-pkl", default="bioinfo/models/geneformer/geneformer/gene_name_id_dict_gc104M.pkl")
    ap.add_argument("--batch-size", type=int, default=16)
    ap.add_argument("--precision", default="16-mixed")
    ap.add_argument("--num-gpus", type=int, default=1)
    ap.add_argument("--work-dir", default="")
    # DSH exp_cross_tissue_slices.py aligned filtering flags
    ap.add_argument("--donor-col", default="donor_id")
    ap.add_argument("--label-col", default="cell_type")
    ap.add_argument("--filter-label-col", default="", help="Label col used for cell filtering/cap")
    ap.add_argument("--exclude-col", default="", help="Optional obs col for exclusion (e.g. Author)")
    ap.add_argument("--exclude-values", default="", help="Comma-separated values to exclude")
    ap.add_argument("--cap-cells-per-donor", type=int, default=0)
    ap.add_argument("--min-cells-per-donor", type=int, default=20)
    ap.add_argument("--min-cells-per-class", type=int, default=20)
    ap.add_argument("--apply-filter", action="store_true",
                    help="Force applying donor/class filter even when cap=0 and no exclude-col")
    ap.add_argument("--dry-run", action="store_true", help="CPU-only validation of counts, filter rows, and gene IDs")
    args = ap.parse_args()

    t0 = time.time()
    tmp_dir = Path(args.work_dir) if args.work_dir else (None if args.dry_run else Path(tempfile.mkdtemp(prefix="tf_sapiens_")))
    prep_h5ad = (tmp_dir / "input_prepared.h5ad") if tmp_dir else Path("DRY_RUN.h5ad")

    orig_obs_names, clog, n_genes = prepare_input_h5ad(args, str(prep_h5ad))

    if args.dry_run:
        print(
            f"[dry-run OK] extract_tf_sapiens_autodl | cells={len(orig_obs_names)} | unique_ENSG={n_genes} | "
            f"counts={clog['chosen']} | out={args.out} | checkpoint={args.checkpoint_dir}",
            flush=True,
        )
        return

    if not os.path.isdir(args.checkpoint_dir):
        raise SystemExit(f"Checkpoint directory not found: {args.checkpoint_dir}")

    res_dir = tmp_dir / "infer_out"
    res_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        sys.executable, "-m", "transcriptformer.cli.inference",
        f"model.checkpoint_path={os.path.abspath(args.checkpoint_dir)}",
        f"model.inference_config.data_files.0={os.path.abspath(prep_h5ad)}",
        f"model.inference_config.output_path={os.path.abspath(res_dir)}",
        "model.inference_config.output_filename=embeddings.h5ad",
        f"model.inference_config.batch_size={args.batch_size}",
        f"model.inference_config.precision={args.precision}",
        "model.inference_config.emb_type=cell",
        f"model.inference_config.num_gpus={args.num_gpus}",
        "model.inference_config.device=cuda",
        "model.data_config.gene_col_name=ensembl_id",
        "model.data_config.filter_to_vocabs=true",
    ]
    print("[run]", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)

    emb_h5ad = res_dir / "embeddings.h5ad"
    if not emb_h5ad.exists():
        raise SystemExit(f"Expected output not found: {emb_h5ad}")
    ea = ad.read_h5ad(emb_h5ad)
    E = np.asarray(ea.obsm["embeddings"] if "embeddings" in ea.obsm else ea.X, dtype=np.float32)

    if "__orig_row_idx" in ea.obs.columns:
        order = ea.obs["__orig_row_idx"].astype(int).to_numpy()
        if len(order) != len(orig_obs_names):
            raise SystemExit(f"Cell count mismatch after TranscriptFormer inference: {len(order)} != {len(orig_obs_names)}")
        aligned = np.zeros((len(orig_obs_names), E.shape[1]), dtype=np.float32)
        aligned[order] = E
    else:
        out_names = list(ea.obs_names.astype(str))
        if out_names == orig_obs_names:
            aligned = E
        else:
            pos = {n: i for i, n in enumerate(out_names)}
            aligned = E[[pos[n] for n in orig_obs_names]]

    assert np.isfinite(aligned).all(), "Non-finite values in extracted TranscriptFormer embeddings!"
    np.save(args.out, aligned.astype(np.float32))
    print(f"[done] saved {args.out} shape={aligned.shape} in {time.time() - t0:.1f}s", flush=True)

    if not args.work_dir and tmp_dir:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
