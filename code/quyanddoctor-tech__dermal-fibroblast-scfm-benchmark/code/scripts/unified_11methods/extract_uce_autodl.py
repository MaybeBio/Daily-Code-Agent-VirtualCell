#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
AutoDL-ready UCE (33-layer, 1280-d) frozen embedding extractor.

100% interface-aligned with:
  - new_plan/exp_cross_tissue_slices.py (same raw-count validation, donor/label/exclude/cap keep_idx)
  - new_plan/exp_2d_scarcity.py & new_plan/exp_fusion_ablation.py (full obs order when no cap/exclude)
  - Auto-reverses ENSG -> Gene Symbol for Ensembl-only h5ad files (e.g. GSE163973 fib.h5ad)

Official repo & Figshare model files (article 24320806):
  git clone https://github.com/snap-stanford/UCE.git
  # Download into UCE/model_files/:
  #   33l_8ep_1024t_1280.torch   (5.69 GB): https://ndownloader.figshare.com/files/43423236
  #   all_tokens.torch           (2.98 GB): https://ndownloader.figshare.com/files/42706585
  #   protein_embeddings.tar.gz  (2.74 GB): https://ndownloader.figshare.com/files/42715213 -> extract
  #   species_chrom.csv          (4.10 MB): https://ndownloader.figshare.com/files/42706558
  #   species_offsets.pkl        (2 KB)   : https://ndownloader.figshare.com/files/42706555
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


def prepare_uce_h5ad(args, dst_h5ad: str, species_chrom_csv: str):
    """Validate raw counts, apply keep_idx, ensure var_names holds unique human Gene Symbols."""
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

    uce_human = set()
    if species_chrom_csv and os.path.exists(species_chrom_csv):
        sc_df = pd.read_csv(species_chrom_csv)
        uce_human = set(sc_df.loc[sc_df["species"] == "human", "gene_symbol"].astype(str))

    # Resolve Gene Symbols (CELLxGENE uses var['feature_name']; GSE195452 uses var['gene_symbol']; GSE163973 only has ENSG)
    if "gene_symbol" in var.columns:
        syms = var["gene_symbol"].astype(str).to_numpy()
    elif "feature_name" in var.columns:
        syms = var["feature_name"].astype(str).to_numpy()
    elif sum(str(g).startswith("ENSG") for g in var_names) > 5000:
        if not args.sym2ens_pkl or not os.path.exists(args.sym2ens_pkl):
            raise SystemExit(
                "Input h5ad var_names are Ensembl IDs without symbol column; pass --sym2ens-pkl bioinfo/models/geneformer/geneformer/gene_name_id_dict_gc104M.pkl"
            )
        with open(args.sym2ens_pkl, "rb") as f:
            s2e = pickle.load(f)
        e2s = {}
        for sym, eid in s2e.items():
            e = str(eid).split(".")[0]
            if e not in e2s or (uce_human and sym in uce_human and e2s[e] not in uce_human):
                e2s[e] = str(sym)
        syms = np.array([e2s.get(g.split(".")[0], "") for g in var_names], dtype=object)
        print(f"[ens->sym] reversed {sum(bool(s) for s in syms)}/{len(var_names)} Ensembl IDs to Gene Symbols", flush=True)
    else:
        syms = var_names

    gene_sums = np.asarray(X.sum(axis=0)).ravel()
    best_col = {}
    for ci, sym in enumerate(syms):
        s = str(sym).strip()
        if not s or s.lower() in ("nan", "none"):
            continue
        u = float(gene_sums[ci])
        if s not in best_col or u > best_col[s][1]:
            best_col[s] = (ci, u)

    keep_cols = sorted(v[0] for v in best_col.values())
    keep_syms = [str(syms[c]).strip() for c in keep_cols]

    n_hit = sum(1 for s in keep_syms if s in uce_human) if uce_human else -1
    if uce_human:
        print(f"[uce-vocab] {n_hit}/{len(uce_human)} official human UCE symbols matched", flush=True)

    if args.dry_run:
        return orig_obs_names, clog, len(keep_syms), n_hit

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out + ".count_validation.json", "w", encoding="utf-8") as fh:
        json.dump(clog, fh, ensure_ascii=False, indent=2)

    X_clean = X[:, keep_cols].tocsr()
    obs_clean = obs_sub.copy()
    obs_clean["__orig_row_idx"] = np.arange(len(orig_obs_names), dtype=np.int64)
    var_clean = pd.DataFrame(index=pd.Index(keep_syms, name="gene_symbol"))

    out_ad = ad.AnnData(X=X_clean, obs=obs_clean, var=var_clean)
    out_ad.obs_names = pd.Index(orig_obs_names)
    out_ad.write_h5ad(dst_h5ad)
    print(f"[prep] wrote {dst_h5ad}: shape={out_ad.shape}", flush=True)
    return orig_obs_names, clog, len(keep_syms), n_hit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--uce-repo", default="UCE", help="Cloned snap-stanford/UCE repository directory")
    ap.add_argument("--model-loc", default="", help="Path to 33l_8ep_1024t_1280.torch")
    ap.add_argument("--species-chrom-csv", default="", help="Optional species_chrom.csv path for vocab check")
    ap.add_argument("--nlayers", type=int, default=33)
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--sym2ens-pkl", default="bioinfo/models/geneformer/geneformer/gene_name_id_dict_gc104M.pkl")
    ap.add_argument("--out", required=True, help="Output .npy path (float32, N x 1280)")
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
    ap.add_argument("--apply-filter", action="store_true")
    ap.add_argument("--dry-run", action="store_true", help="CPU-only validation of counts, filter rows, and UCE vocab")
    args = ap.parse_args()

    t0 = time.time()
    uce_repo = Path(args.uce_repo).resolve()
    model_loc = Path(args.model_loc).resolve() if args.model_loc else (uce_repo / "model_files" / "33l_8ep_1024t_1280.torch")
    species_chrom = args.species_chrom_csv
    if not species_chrom:
        c1 = uce_repo / "model_files" / "species_chrom.csv"
        c2 = Path("new_plan/vocab_cache/uce_species_chrom.csv")
        species_chrom = str(c1 if c1.exists() else (c2 if c2.exists() else ""))

    tmp_dir = Path(args.work_dir).resolve() if args.work_dir else (None if args.dry_run else Path(tempfile.mkdtemp(prefix="uce_run_")))
    prep_h5ad = (tmp_dir / "uce_input.h5ad") if tmp_dir else Path("DRY_RUN.h5ad")

    orig_obs_names, clog, n_syms, n_hit = prepare_uce_h5ad(args, str(prep_h5ad), species_chrom)

    if args.dry_run:
        print(
            f"[dry-run OK] extract_uce_autodl | cells={len(orig_obs_names)} | unique_syms={n_syms} | "
            f"uce_hits={n_hit} | counts={clog['chosen']} | out={args.out} | model={model_loc}",
            flush=True,
        )
        return

    if not model_loc.exists():
        raise SystemExit(f"UCE model weights not found: {model_loc}")

    eval_out = tmp_dir / "uce_out"
    eval_out.mkdir(parents=True, exist_ok=True)

    cmd = [
        sys.executable, str(uce_repo / "eval_single_anndata.py"),
        "--adata_path", str(prep_h5ad),
        "--dir", str(eval_out) + os.sep,
        "--species", "human",
        "--model_loc", str(model_loc),
        "--nlayers", str(args.nlayers),
        "--batch_size", str(args.batch_size),
        "--filter", "False",
    ]
    print("[run]", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=str(uce_repo), check=True)

    cand_outs = sorted(eval_out.glob("*_uce_adata.h5ad"))
    if not cand_outs:
        raise SystemExit(f"UCE output *_uce_adata.h5ad not found in {eval_out}")
    ua = ad.read_h5ad(cand_outs[0])
    E = np.asarray(ua.obsm["X_uce"], dtype=np.float32)

    if "__orig_row_idx" in ua.obs.columns:
        order = ua.obs["__orig_row_idx"].astype(int).to_numpy()
        if len(order) != len(orig_obs_names):
            raise SystemExit(f"Row mismatch after UCE: {len(order)} != {len(orig_obs_names)} (ensure --filter False)")
        aligned = np.zeros((len(orig_obs_names), E.shape[1]), dtype=np.float32)
        aligned[order] = E
    else:
        out_names = list(ua.obs_names.astype(str))
        pos = {n: i for i, n in enumerate(out_names)}
        aligned = E[[pos[n] for n in orig_obs_names]]

    assert np.isfinite(aligned).all(), "Non-finite values in extracted UCE embeddings!"
    np.save(args.out, aligned.astype(np.float32))
    print(f"[done] saved {args.out} shape={aligned.shape} in {time.time() - t0:.1f}s", flush=True)

    if not args.work_dir and tmp_dir:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
