#!/usr/bin/env python3
"""E1 report v2: replace the naive "gene space" coverage with two annotation-free, comparable
information-coverage measures, and correlate them with d(UCE-PCA).

cov_hvg2000 : of the 2,000 most variable genes in the sampled cells, how many the model can see
cov_counts  : share of total UMI counts coming from genes the model can see
(for reference only) cov_all / cov_det : old, gene-space dependent numbers -- NOT comparable
Writes work/e1_table2.csv and prints markdown.
"""
import json, glob, os, csv
import numpy as np
import anndata as ad
from scipy import sparse

ROOT = "/root/autodl-tmp/gb"
TAGS = sorted({os.path.basename(p)[3:-5] for p in glob.glob(f"{ROOT}/work/e1_*.json")})
NHVG = 2000

rows = []
for tag in TAGS:
    jf, uf, pf = (f"{ROOT}/work/e1_{tag}.json", f"{ROOT}/work/uce_{tag}/{tag}_uce_adata.h5ad",
                  f"{ROOT}/data/prep/{tag}.h5ad")
    d = json.load(open(jf)); blocks = d.get("blocks", {})
    if not (os.path.exists(uf) and os.path.exists(pf)):
        continue
    p = ad.read_h5ad(pf)
    u = ad.read_h5ad(uf, backed="r")
    X = p.X.tocsr() if sparse.issparse(p.X) else sparse.csr_matrix(p.X)
    n = X.shape[0]
    mean = np.asarray(X.sum(0)).ravel() / n
    m2 = np.asarray(X.power(2).sum(0)).ravel() / n
    var = np.maximum(m2 - mean ** 2, 0)
    tot = np.asarray(X.sum(0)).ravel()
    det = np.asarray((X > 0).sum(0)).ravel() > 0
    hv = np.argsort(var)[::-1][:NHVG]
    in_uce = np.array([g in set(u.var_names) for g in p.var_names])
    cov_hvg = float(in_uce[hv].sum() / NHVG)
    cov_counts = float(tot[in_uce].sum() / max(tot.sum(), 1))
    cov_det = float(in_uce[det].sum() / max(det.sum(), 1))

    def get(blk, key):
        for r in blocks.get(f"labels_{blk}", []):
            if r.get("method", "").startswith(key):
                return r
        return {}
    for blk, ks in (("hvg", ("pca50_hvg", "random50_hvg", "uce")), ("subset", ("pca50_subset", "random50_subset", "uce"))):
        pc, rp, uc = (get(blk, k) for k in ks)
        if not uc:
            continue
        rows.append(dict(tag=tag, block=blk, cells=int(u.n_obs), genes_uce=int(u.n_vars),
                         cov_hvg2000=round(cov_hvg, 4), cov_counts=round(cov_counts, 4),
                         cov_detected=round(cov_det, 4),
                         pca50=round(pc.get("knn"), 4) if pc else None,
                         rp50=round(rp.get("knn"), 4) if rp else None,
                         uce=round(uc["knn"], 4),
                         d_uce_pca=round(uc["knn"] - pc["knn"], 4) if pc else None,
                         d_uce_rp=round(uc["knn"] - rp["knn"], 4) if rp else None))

out = f"{ROOT}/work/e1_table2.csv"
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

hdr = ["tag", "block", "cells", "cov_hvg2000", "cov_counts", "cov_detected", "pca50", "rp50", "uce", "d(UCE-PCA)", "d(UCE-RP)"]
print("| " + " | ".join(hdr) + " |"); print("|" + "|".join(["---"] * len(hdr)) + "|")
for r in sorted(rows, key=lambda x: (x["block"], -x["cov_hvg2000"])):
    print(f"| {r['tag']} | {r['block']} | {r['cells']} | {r['cov_hvg2000']:.3f} | {r['cov_counts']:.3f} | "
          f"{r['cov_detected']:.3f} | {r['pca50']:.4f} | {r['rp50']:.4f} | {r['uce']:.4f} | "
          f"{r['d_uce_pca']:+.4f} | {r['d_uce_rp']:+.4f} |")

# association check, hvg block only
h = [r for r in rows if r["block"] == "hvg"]
if len(h) >= 3:
    x = np.array([r["cov_hvg2000"] for r in h]); y = np.array([r["d_uce_pca"] for r in h])
    rho = np.corrcoef(x, y)[0, 1]
    print(f"\nhvg block, n={len(h)}: Pearson r(cov_hvg2000, d(UCE-PCA)) = {rho:+.3f}")
print(f"wrote {out} ({len(rows)} rows)")
