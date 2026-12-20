#!/usr/bin/env python3
"""Assemble the cross-dataset ledger from every result JSON into one CSV.

Sources
  results_gb/e1_*.json      UCE runs on CELLxGENE (human / mouse) and livestock (pig) data
  results_gb/ab_*.json      vocabulary-ablation points
  results/summary.csv       Geneformer V1-10M / V2-104M / V2-316M on nine livestock datasets
  results/uce_dual_*.json   pig UCE runs (same cells as the corresponding PCA/random rows)

Output results_gb/ledger.csv  (one row per dataset, hvg block unless noted)
"""
import csv
import glob
import json
import os

ROOT = "/Users/liubolin/Desktop/scfm_bench"
OUT = os.path.join(ROOT, "results_gb", "ledger.csv")

SPECIES = {
    "ts_": "human", "tms_": "mouse",
    "hyp": "pig", "pit": "pig", "epi": "pig", "tes": "pig", "pro": "pig", "ves": "pig",
    "bug": "cattle", "cow": "cattle", "chick": "chicken",
}
PIG_FULL = {"pig_hypothalamus": "hypothalamus", "pig_pituitary": "pituitary",
            "pig_epididymis": "epididymis", "pig_testis": "testis", "pig_prostate": "prostate",
            "pig_bulbourethral": "bulbourethral", "pig_seminal_vesicle": "seminal vesicle"}
TISSUE = {
    "ts_spleen": "spleen", "ts_fat": "fat", "ts_lung": "lung", "ts_muscle": "muscle",
    "ts_thymus": "thymus", "ts_ovary": "ovary", "ts_bladder": "bladder",
    "tms_spleen": "spleen", "tms_lung": "lung", "tms_all": "whole organism",
    "tms_marrow": "bone marrow", "tms_muscle": "limb muscle", "tms_muscle2": "limb muscle", "tms_kidney": "kidney",
    "tms_brain": "brain", "tms_heart": "heart", "tms_liver": "liver", "tms_lung2": "lung",
    "hyp": "hypothalamus", "pit": "pituitary", "epi": "epididymis", "tes": "testis",
    "pro": "prostate", "ves": "seminal vesicle", "bug": "bulbourethral",
    "cow_caruncle_20k": "caruncle", "chicken_ovary_uterus_20k": "ovary/uterus",
}


def block_metrics(js, blk="labels_hvg"):
    d = json.load(open(js))
    m = {r["method"]: r["knn"] for r in d.get("blocks", {}).get(blk, [])}
    return d.get("cells"), m.get("pca50_hvg") or m.get("pca50_subset"), \
        m.get("random50_hvg") or m.get("random50_subset"), m.get("uce")


rows = []
EXCLUDE = {"tms_muscle"}          # duplicate subsample of the same tissue as tms_muscle2
E1 = [f for f in sorted(glob.glob(os.path.join(ROOT, "results_gb", "e1_*.json")))
      if "_pred" not in os.path.basename(f) and os.path.basename(f)[3:-5] not in EXCLUDE]
for js in E1:
    tag = os.path.basename(js)[3:-5]
    cells, pca, rnd, uce = block_metrics(js)
    sp = next((v for k, v in SPECIES.items() if tag.startswith(k)), "?")
    rows.append(dict(dataset=tag, species=sp, tissue=TISSUE.get(tag, tag),
                     n_cells=cells, pca=pca, random=rnd, uce=uce,
                     gf_10m=None, gf_104m=None, gf_316m=None, source="UCE (this study)",
                     ci_lo=None, ci_hi=None, clusters=None))
    cij = os.path.join(ROOT, "results_gb", f"e1_{tag}_pred.ci.json")
    if os.path.exists(cij):
        c = json.load(open(cij))
        blk = c.get("blocks", {}).get("labels_hvg", {})
        d = blk.get("delta", {}).get("uce-pca50_hvg")
        if d:
            rows[-1]["ci_lo"], rows[-1]["ci_hi"] = round(d["lo"], 4), round(d["hi"], 4)
        rows[-1]["clusters"] = blk.get("n_clusters")
        rows[-1]["cluster_kind"] = c.get("cluster")

# livestock Geneformer results
summ = os.path.join(ROOT, "results", "summary.csv")
if os.path.exists(summ):
    for r in csv.DictReader(open(summ)):
        sp = "pig" if r["dataset"].startswith("pig") else ("cattle" if "cow" in r["dataset"] else "chicken")
        tis = PIG_FULL.get(r["dataset"]) or TISSUE.get(r["dataset"].replace("pig_", ""), r["dataset"])
        rows.append(dict(dataset=r["dataset"], species=sp, tissue=tis,
                         n_cells=int(r["cells"]), pca=float(r["pca_knn"]), random=float(r["rand_knn"]),
                         uce=None, gf_10m=float(r["v1_knn"]),
                         gf_104m=float(r["v2_104m_knn"]) if r["v2_104m_knn"] not in ("", "nan") else None,
                         gf_316m=float(r["v2_316m_knn"]) if r["v2_316m_knn"] not in ("", "nan") else None,
                         source="Geneformer (this study)"))

# pig UCE runs (same cells as the pig rows above but a separate subsample)
for js in sorted(glob.glob(os.path.join(ROOT, "results", "uce_dual_*.json"))):
    tag = os.path.basename(js)[9:-5]
    cells, pca, rnd, uce = block_metrics(js)
    rows.append(dict(dataset=f"pig_{tag}", species="pig", tissue=TISSUE.get(tag, tag),
                     n_cells=cells, pca=pca, random=rnd, uce=uce,
                     gf_10m=None, gf_104m=None, gf_316m=None, source="UCE (existing)"))

# fold the Geneformer rows for pig into the UCE rows of the same tissue (separate subsamples, same dataset)
merged, keep = {}, []
for r in rows:
    key = (r["species"], r["tissue"]) if r["species"] == "pig" else (r["dataset"],)
    if key in merged:
        base = merged[key]
        if r.get("uce") is not None:            # UCE row supplies the same-cell PCA / random baseline
            for c in ("uce", "pca", "random", "n_cells", "d_uce_pca", "d_uce_rand"):
                base[c] = r.get(c)
            base["source"] = "UCE + Geneformer"
        for c in ("gf_10m", "gf_104m", "gf_316m"):
            if r.get(c) is not None:
                base[c] = r[c]
        continue
    merged[key] = r
    keep.append(r)
rows = keep

for r in rows:
    for a, b in (("d_uce_pca", ("uce", "pca")), ("d_uce_rand", ("uce", "random")),
                 ("d_gf316_pca", ("gf_316m", "pca")), ("d_gf10_pca", ("gf_10m", "pca"))):
        x, y = r[b[0]], r[b[1]]
        r[a] = round(x - y, 4) if (x is not None and y is not None) else None

fields = ["dataset", "species", "tissue", "n_cells", "pca", "random", "uce", "gf_10m",
          "gf_104m", "gf_316m", "d_uce_pca", "ci_lo", "ci_hi", "clusters", "cluster_kind",
          "d_uce_rand", "d_gf316_pca", "d_gf10_pca", "source"]
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)

print(f"wrote {OUT} ({len(rows)} rows)")
hdr = f"{'dataset':26s} {'species':8s} {'cells':>6} {'PCA':>6} {'RND':>6} {'UCE':>6} {'GF10M':>6} {'GF316M':>6} {'dUCE-PCA':>9}"
print(hdr)
for r in rows:
    def f(x): return f"{x:.3f}" if isinstance(x, float) else ("  -  " if x is None else x)
    print(f"{r['dataset']:26s} {r['species']:8s} {str(r['n_cells']):>6} {f(r['pca']):>6} {f(r['random']):>6} "
          f"{f(r['uce']):>6} {f(r['gf_10m']):>6} {f(r['gf_316m']):>6} "
          f"{('%.4f' % r['d_uce_pca']) if r['d_uce_pca'] is not None else '   -':>9}")
