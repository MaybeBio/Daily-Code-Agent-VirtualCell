#!/usr/bin/env python3
"""Consolidate E1 results: cells, UCE vocabulary coverage, and PCA/RP/UCE kNN for both label blocks.

Writes work/e1_table.csv and prints a markdown table. Read-only apart from the csv.
usage: gb_e1_report.py [--csv path]
"""
import json, glob, os, sys, csv
import anndata as ad

ROOT = "/root/autodl-tmp/gb"
TAGS = sorted({os.path.basename(p)[3:-5] for p in glob.glob(f"{ROOT}/work/e1_*.json")})

rows = []
for tag in TAGS:
    jf = f"{ROOT}/work/e1_{tag}.json"
    uf = f"{ROOT}/work/uce_{tag}/{tag}_uce_adata.h5ad"
    pf = f"{ROOT}/data/prep/{tag}.h5ad"
    if not os.path.exists(jf):
        continue
    d = json.load(open(jf))
    blocks = d.get("blocks", {})
    cov = None
    if os.path.exists(uf) and os.path.exists(pf):
        a = ad.read_h5ad(uf, backed="r"); p = ad.read_h5ad(pf, backed="r")
        cov = a.n_vars / p.n_vars
        cells_uce, genes_uce, genes_prep = a.n_obs, a.n_vars, p.n_vars
    else:
        cells_uce = genes_uce = genes_prep = None
    def get(block, key):
        for r in blocks.get(block, []):
            if r.get("method", "").startswith(key):
                return r
        return {}
    for blk, keys in (("hvg", ("pca50_hvg", "random50_hvg", "uce")),
                      ("subset", ("pca50_subset", "random50_subset", "uce"))):
        p, r, u = (get(f"labels_{blk}", k) for k in keys)
        if not u:
            continue
        rows.append({
            "tag": tag, "block": blk, "cells": d.get("cells"),
            "genes_uce": genes_uce, "genes_prep": genes_prep,
            "coverage": round(cov, 4) if cov else None,
            "pca50_knn": round(p.get("knn"), 4) if p else None,
            "rp50_knn": round(r.get("knn"), 4) if r else None,
            "uce_knn": round(u.get("knn"), 4),
            "d_uce_pca": round(u["knn"] - p["knn"], 4) if p else None,
            "d_uce_rp": round(u["knn"] - r["knn"], 4) if r else None,
            "uce_sil": round(u.get("silhouette"), 4),
            "pca_sil": round(p.get("silhouette"), 4) if p else None,
        })

out = f"{ROOT}/work/e1_table.csv"
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

hdr = ["tag", "block", "cells", "coverage", "pca50", "rp50", "uce", "d(UCE-PCA)", "d(UCE-RP)"]
print("| " + " | ".join(hdr) + " |")
print("|" + "|".join(["---"] * len(hdr)) + "|")
for r in sorted(rows, key=lambda x: (x["block"], -(x["coverage"] or 0))):
    print(f"| {r['tag']} | {r['block']} | {r['cells']} | {r['coverage']} | {r['pca50_knn']} | "
          f"{r['rp50_knn']} | {r['uce_knn']} | {r['d_uce_pca']:+} | {r['d_uce_rp']:+} |")
print(f"\nwrote {out} ({len(rows)} rows)")
