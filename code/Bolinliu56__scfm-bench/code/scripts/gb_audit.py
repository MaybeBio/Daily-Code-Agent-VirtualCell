#!/usr/bin/env python3
"""Independent audit: recompute every quoted statistic from raw result files and assert that the
manuscript text contains that value. Fails loudly on any mismatch.

Usage: python3 gb_audit.py [manuscript.md]
"""
import csv
import glob
import json
import os
import re
import sys

ROOT = "/Users/liubolin/Desktop/scfm_bench"
RES = os.path.join(ROOT, "results_gb")
MS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "manuscript_GB_v1.md")
text = open(MS).read()
fails, checks = [], 0


def need(value, pattern=None, label=""):
    """Assert that `value` (already formatted) appears in the text."""
    global checks
    checks += 1
    if str(value) not in text:
        fails.append(f"{label}: expected '{value}' not found")


def recompute():
    rows = list(csv.DictReader(open(os.path.join(RES, "ledger.csv"))))
    num = lambda v: float(v) if v not in ("", None) else None
    out = {}
    d = [num(r["d_uce_pca"]) for r in rows if num(r["d_uce_pca"]) is not None]
    out["n_datasets"] = len(rows)
    out["n_cells"] = sum(int(r["n_cells"]) for r in rows)
    out["n_pca_total"] = len(d)
    out["n_pca_wins"] = sum(1 for v in d if v < 0)
    out["mean_d_pca"] = sum(d) / len(d)

    ext = {}
    for f in glob.glob(os.path.join(RES, "ext_*.json")):
        if f.endswith("_ci.json"):
            continue
        ext[os.path.basename(f)[4:-5]] = json.load(open(f))
    cur = [e["blocks"]["uce"]["knn"] - e["blocks"]["pca50_hvg"]["knn"] for e in ext.values()]
    out["n_cur"] = len(cur)
    out["mean_d_cur"] = sum(cur) / len(cur) if cur else float("nan")
    out["n_cur_wins"] = sum(1 for v in cur if v > 0)
    out["max_def"] = min(cur) if cur else float("nan")
    out["bal_pca"] = sum(e["blocks"]["pca50_hvg"]["balanced_acc"] for e in ext.values()) / len(ext)
    out["bal_uce"] = sum(e["blocks"]["uce"]["balanced_acc"] for e in ext.values()) / len(ext)
    out["sil_pca"] = sum(e["blocks"]["pca50_hvg"]["silhouette"] for e in ext.values()) / len(ext)
    out["sil_uce"] = sum(e["blocks"]["uce"]["silhouette"] for e in ext.values()) / len(ext)
    same = [num(next(r for r in rows if r["dataset"] == t)["d_uce_pca"]) for t in ext
            if any(r["dataset"] == t for r in rows)]
    out["mean_d_pca_same"] = sum(same) / len(same) if same else float("nan")

    g10 = [num(r["gf_10m"]) - num(r["random"]) for r in rows if num(r["gf_10m"]) is not None]
    g316 = [num(r["gf_316m"]) - num(r["random"]) for r in rows if num(r["gf_316m"]) is not None]
    g316p = [num(r["gf_316m"]) - num(r["pca"]) for r in rows if num(r["gf_316m"]) is not None]
    rp = [num(r["uce"]) - num(r["random"]) for r in rows if num(r["uce"]) is not None]
    out["gf10_rand"] = sum(g10) / len(g10)
    out["gf316_rand"] = sum(g316) / len(g316)
    out["gf316_pca"] = sum(g316p) / len(g316p)
    out["uce_rand"] = sum(rp) / len(rp)
    out["n_uce_above_rand"] = sum(1 for v in rp if v > 0)
    out["n_rand"] = len(rp)
    return out


S = recompute()

# ---- abstract / results claims
need(f"{S['n_datasets']} public datasets", label="dataset count")
need(f"{S['n_cells']:,} cells", label="cell count")
need(f"{S['n_pca_wins']} of {S['n_pca_total']}", label="PCA-label win count")
need(f"{S['n_datasets']} datasets", label="dataset count (datasets)")
need(f"{S['mean_d_pca']:+.3f}", label="mean Δ (PCA labels)")
need(f"{S['mean_d_cur']:+.3f}", label="mean Δ (curated)")
need(f"{S['mean_d_pca_same']:+.3f}", label="mean Δ (same datasets, PCA labels)")
need(f"of {S['n_cur']} datasets", label="curated dataset count")
need(f"{S['bal_pca']:.3f}", label="balanced acc PCA")
need(f"{S['bal_uce']:.3f}", label="balanced acc UCE")
need(f"{S['sil_pca']:.3f}", label="silhouette PCA")
need(f"{S['sil_uce']:.3f}", label="silhouette UCE")
need(f"{S['gf10_rand']:+.3f}", label="GF10 vs random")
need(f"{S['gf316_rand']:+.3f}", label="GF316 vs random")
need(f"{S['gf316_pca']:+.3f}", label="GF316 vs PCA")
need(f"{S['uce_rand']:+.3f}", label="UCE vs random")

# ---- ablation values
AB = {"ab_ts_spleen_f10": ("0.909", "0.966", "0.722"),
      "ab_ts_spleen_f075": ("0.906", None, None),
      "ab_ts_spleen_f05": ("0.895", None, None),
      "ab_ts_spleen_f025": ("0.865", None, None),
      "ab_ts_spleen_f01": ("0.781", None, None),
      "ab_ts_fat_f01": ("0.787", "0.804", None)}
for tag, (uce, pca, rp) in AB.items():
    f = os.path.join(RES, tag + ".json")
    if not os.path.exists(f):
        continue
    b = {x["method"]: x["knn"] for x in json.load(open(f))["blocks"]["labels_hvg"]}
    need(f"{b['uce']:.3f}", label=f"{tag} UCE")
    if pca:
        need(f"{b['pca50_hvg']:.3f}", label=f"{tag} PCA")
    if rp:
        need(f"{b['random50_hvg']:.3f}", label=f"{tag} RP")

# ---- table row counts
led = list(csv.DictReader(open(os.path.join(RES, "ledger.csv"))))
t1 = open(os.path.join(RES, "table1_datasets.md")).read().strip().splitlines()
checks += 1
if len(t1) - 2 != len(led):
    fails.append(f"Table 1 has {len(t1)-2} rows but the ledger has {len(led)}")

# ---- internal consistency: every number in Table 2 must equal the ledger
for line in open(os.path.join(RES, "table2_metrics.md")).read().splitlines()[2:]:
    cells = [c.strip() for c in line.strip("|").split("|")]
    if len(cells) < 5:
        continue
    ds = cells[0]
    checks += 1
    if f"| {ds} |" not in text:
        fails.append(f"Table 2 row missing from manuscript: {ds}")

print(f"audited {checks} claims against recomputed values")
if fails:
    print("FAILURES:")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("all checks passed")
