#!/usr/bin/env python3
"""Lean per-dataset information-coverage metrics (5,000-cell contiguous subsample, backed reads).

For each tag with a UCE output and a prep file, prints one line:
  tag cells cov_hvg2000 cov_counts cov_detected   (+ d(UCE-PCA), d(UCE-RP) from the json)

cov_hvg2000 : share of the 2,000 highest-variance genes (in the subsample) the model can see
cov_counts  : share of total UMI counts from genes the model can see
cov_detected: share of detected genes the model can see (gene-space dependent, reference only)
"""
import json, glob, os, sys
import numpy as np
import anndata as ad

ROOT = "/root/autodl-tmp/gb"
NS = 5000
TAGS = sys.argv[1:] or sorted({os.path.basename(p)[3:-5] for p in glob.glob(f"{ROOT}/work/e1_*.json")})

for tag in TAGS:
    jf = f"{ROOT}/work/e1_{tag}.json"
    uf = f"{ROOT}/work/uce_{tag}/{tag}_uce_adata.h5ad"
    pf = f"{ROOT}/data/prep/{tag}.h5ad"
    if not (os.path.exists(jf) and os.path.exists(uf) and os.path.exists(pf)):
        print(f"{tag}\tmissing", flush=True); continue
    u = ad.read_h5ad(uf, backed="r"); ugenes = set(u.var_names); ncell = u.n_obs; del u

    p = ad.read_h5ad(pf, backed="r")
    start = max((p.n_obs - NS) // 2, 0)
    sub = p[start:start + NS]
    X = sub.X
    if not hasattr(X, "tocoo"):
        X = np.asarray(X)
    import scipy.sparse as sp
    X = sp.csr_matrix(X, dtype=np.float32)
    tot = np.asarray(X.sum(0)).ravel().astype(np.float64)
    nz = np.asarray((X > 0).sum(0)).ravel()
    mean = tot / X.shape[0]
    m2 = np.asarray(X.multiply(X).sum(0)).ravel().astype(np.float64) / X.shape[0]
    var = np.maximum(m2 - mean ** 2, 0)
    del X
    names = np.asarray(p.var_names)
    mask = np.isin(names, list(ugenes))
    hv = np.argsort(var)[::-1][:2000]
    cov_hvg = float(mask[hv].mean())
    cov_counts = float(tot[mask].sum() / max(tot.sum(), 1e-9))
    det = nz > 0
    cov_det = float(mask[det].mean()) if det.any() else float("nan")

    d = json.load(open(jf))
    def knn(blk, key):
        for r in d.get("blocks", {}).get(f"labels_{blk}", []):
            if r.get("method", "").startswith(key):
                return r["knn"]
        return float("nan")
    pca, rp, uc = knn("hvg", "pca50_hvg"), knn("hvg", "random50_hvg"), knn("hvg", "uce")
    print(f"{tag}\tcells={ncell}\tgenes_uce={int(mask.sum())}/{p.n_vars}\t"
          f"cov_hvg={cov_hvg:.3f}\tcov_counts={cov_counts:.3f}\tcov_det={cov_det:.3f}\t"
          f"pca={pca:.4f}\trp={rp:.4f}\tuce={uc:.4f}\tdP={uc-pca:+.4f}\tdR={uc-rp:+.4f}", flush=True)
