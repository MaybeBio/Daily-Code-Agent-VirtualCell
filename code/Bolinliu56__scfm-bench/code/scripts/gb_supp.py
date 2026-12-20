#!/usr/bin/env python3
"""Generate the additional files (S1-S3) as markdown tables from the result files."""
import csv
import glob
import json
import os

ROOT = "/Users/liubolin/Desktop/scfm_bench"
RES = os.path.join(ROOT, "results_gb")
num = lambda v: float(v) if v not in ("", None) else None
fmt = lambda v, nd=3: f"{v:.{nd}f}" if isinstance(v, float) else "–"

rows = list(csv.DictReader(open(os.path.join(RES, "ledger.csv"))))
order = {"human": 0, "mouse": 1, "pig": 2, "cattle": 3, "chicken": 4}
rows.sort(key=lambda r: (order.get(r["species"], 9), r["tissue"]))

# ---- S1: every representation, every dataset
lines = ["| Dataset | Species | Cells | PCA50 | RP50 | UCE 650M | GF 10M | GF 104M | GF 316M | PCA-derived Δ (UCE−PCA) | 95% CI |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
for r in rows:
    ci = f"[{num(r['ci_lo']):+.3f}, {num(r['ci_hi']):+.3f}]" if num(r["ci_lo"]) is not None else "–"
    d = num(r["d_uce_pca"])
    lines.append(f"| {r['tissue']} | {r['species']} | {int(r['n_cells']):,} | {fmt(num(r['pca']))} | "
                 f"{fmt(num(r['random']))} | {fmt(num(r['uce']))} | {fmt(num(r['gf_10m']))} | "
                 f"{fmt(num(r['gf_104m']))} | {fmt(num(r['gf_316m']))} | "
                 f"{('%+.3f' % d) if d is not None else '–'} | {ci} |")
open(os.path.join(RES, "S1_all_representations.md"), "w").write("\n".join(lines) + "\n")

# ---- S2: curated-label table with balanced accuracy and silhouette
ext = {}
for f in glob.glob(os.path.join(RES, "ext_*.json")):
    ext[os.path.basename(f)[4:-5]] = json.load(open(f))
lines = ["| Dataset | Donors | Annotated classes | PCA acc | UCE acc | Δ | PCA balanced | UCE balanced | PCA sil | UCE sil | RP acc |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
for tag, d in sorted(ext.items()):
    b = d["blocks"]
    p, r, u = b["pca50_hvg"], b["random50_hvg"], b["uce"]
    lines.append(f"| {tag} | {d.get('n_donors','–')} | {d.get('n_classes','–')} | {p['knn']:.3f} | {u['knn']:.3f} | "
                 f"{u['knn']-p['knn']:+.3f} | {p['balanced_acc']:.3f} | {u['balanced_acc']:.3f} | "
                 f"{p['silhouette']:+.3f} | {u['silhouette']:+.3f} | {r['knn']:.3f} |")
open(os.path.join(RES, "S2_curated_labels.md"), "w").write("\n".join(lines) + "\n")

# ---- S3: ablation, every point
FR = {"01": 0.10, "025": 0.25, "05": 0.50, "075": 0.75, "10": 1.00}
ORD = {"10": 0, "075": 1, "05": 2, "025": 3, "01": 4}
lines = ["| Tissue | Cells | Vocabulary retained | Genes visible | PCA50 | RP50 | UCE | UCE−PCA | UCE−RP |",
         "|---|---|---|---|---|---|---|---|---|"]
for prefix, name in (("ab_ts_spleen", "Human spleen"), ("ab_ts_fat", "Human fat")):
    for f in sorted(glob.glob(os.path.join(RES, f"{prefix}_f*.json")), key=lambda x: ORD.get(x.split("_f")[-1][:-5], 9)):
        d = json.load(open(f))
        code = f.split("_f")[-1][:-5]
        b = {x["method"]: x["knn"] for x in d["blocks"]["labels_hvg"]}
        lines.append(f"| {name} | {d['cells']:,} | {FR.get(code,float('nan'))*100:.0f}% | {FR.get(code,0)*17639:.0f} | "
                     f"{b['pca50_hvg']:.3f} | {b['random50_hvg']:.3f} | {b['uce']:.3f} | "
                     f"{b['uce']-b['pca50_hvg']:+.3f} | {b['uce']-b['random50_hvg']:+.3f} |")
open(os.path.join(RES, "S3_ablation.md"), "w").write("\n".join(lines) + "\n")

print("supplementary tables written")
for f in ("S1_all_representations.md", "S2_curated_labels.md", "S3_ablation.md"):
    print(" ", f, len(open(os.path.join(RES, f)).read().splitlines()), "lines")
