#!/usr/bin/env python3
"""Build the manuscript tables directly from result files (no hand transcription).

Outputs (into results_gb/):
  table1_datasets.md  dataset matrix: species, tissue, cells, source, models run
  table2_metrics.md   per-dataset accuracy under both label sets + deltas
  table3_ablation.md  vocabulary-ablation points
"""
import csv
import glob
import json
import os

ROOT = "/Users/liubolin/Desktop/scfm_bench"
OUT = os.path.join(ROOT, "results_gb")
num = lambda v: float(v) if v not in ("", None) else None


def fmt(v, nd=3):
    return f"{v:.{nd}f}" if isinstance(v, float) else "–"


rows = list(csv.DictReader(open(os.path.join(OUT, "ledger.csv"))))

# ---------------------------------------------------------------- Table 1
lines = ["| Species | Tissue | Cells analysed | Models evaluated | Labels |",
         "|---|---|---|---|---|"]
order = {"human": 0, "mouse": 1, "pig": 2, "cattle": 3, "chicken": 4}
for r in sorted(rows, key=lambda r: (order.get(r["species"], 9), r["tissue"])):
    models = []
    if r["uce"] not in ("", None):
        models.append("UCE 650M")
    if r["gf_10m"] not in ("", None):
        models.append("GF 10M")
    if r["gf_316m"] not in ("", None):
        models.append("GF 316M")
    labels = "PCA-derived + curated" if r["species"] in ("human", "mouse") else "PCA-derived + marker panel"
    lines.append(f"| {r['species'].capitalize()} | {r['tissue']} | {int(r['n_cells']):,} | "
                 f"{', '.join(models) if models else '–'} | {labels} |")
open(os.path.join(OUT, "table1_datasets.md"), "w").write("\n".join(lines) + "\n")

# ---------------------------------------------------------------- Table 2
ext = {}
for f in glob.glob(os.path.join(OUT, "ext_*.json")):
    ext[os.path.basename(f)[4:-5]] = json.load(open(f))

lines = ["| Dataset | Cells | PCA (PCA-labels) | UCE (PCA-labels) | Δ | PCA (curated) | RP (curated) | UCE (curated) | Δ (curated) |",
         "|---|---|---|---|---|---|---|---|---|"]
for r in sorted(rows, key=lambda r: (order.get(r["species"], 9), r["tissue"])):
    tag = r["dataset"]
    key = tag if tag in ext else None
    if key is None:
        cand = [k for k in ext if k.replace("tms_", "tms_") == tag]
        key = cand[0] if cand else None
    e = ext.get(key) if key else None
    cells = int(r["n_cells"])
    pca_l = num(r["pca"]); uce_l = num(r["uce"])
    d_l = (uce_l - pca_l) if (pca_l is not None and uce_l is not None) else None
    if e:
        eb = e["blocks"]
        pca_c = eb["pca50_hvg"]["knn"]; rp_c = eb["random50_hvg"]["knn"]; uce_c = eb["uce"]["knn"]
        d_c = uce_c - pca_c
        lines.append(f"| {r['tissue']} ({r['species']}) | {cells:,} | {fmt(pca_l)} | {fmt(uce_l)} | "
                     f"{('%+.3f' % d_l) if d_l is not None else '–'} | {fmt(pca_c)} | {fmt(rp_c)} | {fmt(uce_c)} | {d_c:+.3f} |")
    else:
        lines.append(f"| {r['tissue']} ({r['species']}) | {cells:,} | {fmt(pca_l)} | {fmt(uce_l)} | "
                     f"{('%+.3f' % d_l) if d_l is not None else '–'} | – | – | – | – |")
open(os.path.join(OUT, "table2_metrics.md"), "w").write("\n".join(lines) + "\n")

# ---------------------------------------------------------------- Table 3
lines = ["| Dataset | Vocabulary retained | PCA | Random projection | UCE | UCE − PCA | UCE − random |",
         "|---|---|---|---|---|---|---|"]
ORDER = {"10": 0, "075": 1, "05": 2, "025": 3, "01": 4}
for prefix in ("ab_ts_spleen", "ab_ts_fat"):
    files = sorted(glob.glob(os.path.join(OUT, f"{prefix}_f*.json")),
                   key=lambda f: ORDER.get(os.path.basename(f).split("_f")[-1][:-5], 9))
    for f in files:
        d = json.load(open(f))
        code = os.path.basename(f).split("_f")[-1][:-5]
        FRAC = {"01": 0.10, "025": 0.25, "05": 0.50, "075": 0.75, "10": 1.00}
        frac = FRAC.get(code, float("nan"))
        b = {x["method"]: x["knn"] for x in d["blocks"]["labels_hvg"]}
        name = "Human spleen" if "spleen" in prefix else "Human fat"
        lines.append(f"| {name} | {frac*100:.0f}% | {b['pca50_hvg']:.3f} | {b['random50_hvg']:.3f} | "
                     f"{b['uce']:.3f} | {b['uce']-b['pca50_hvg']:+.3f} | {b['uce']-b['random50_hvg']:+.3f} |")
open(os.path.join(OUT, "table3_ablation.md"), "w").write("\n".join(lines) + "\n")

print("tables written:", [f for f in sorted(os.listdir(OUT)) if f.startswith("table")])
print(open(os.path.join(OUT, "table2_metrics.md")).read()[:1200])
