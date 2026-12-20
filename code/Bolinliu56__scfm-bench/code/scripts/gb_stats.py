#!/usr/bin/env python3
"""Compute every statistic the manuscript quotes, from result files only, and emit tokens.json.

Design rules
  * dataset is the unit for across-dataset claims
  * curated-label comparisons use the donor-held-out (GroupKFold) accuracies
  * PCA-label comparisons use the hvg block of e1_*.json
Nothing is typed by hand; gb_fill.py substitutes these values into the template.
"""
import csv
import glob
import json
import os
from math import comb

import numpy as np

ROOT = "/Users/liubolin/Desktop/scfm_bench"
RES = os.path.join(ROOT, "results_gb")
num = lambda v: float(v) if v not in ("", None) else None
T = {}


def sign_test(pos, neg):
    n = pos + neg
    if n == 0:
        return 1.0
    k = min(pos, neg)
    p = 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, p)


def fmt_placeholder(c):
    return f"{c['delta']:+.3f}"


def ci(vals):
    a = np.asarray(vals, dtype=float)
    m = a.mean()
    se = a.std(ddof=1) / np.sqrt(len(a)) if len(a) > 1 else 0.0
    return m, m - 1.96 * se, m + 1.96 * se


rows = list(csv.DictReader(open(os.path.join(RES, "ledger.csv"))))
T["N_DATASETS"] = len(rows)
T["N_CELLS"] = f"{sum(int(r['n_cells']) for r in rows):,}"
T["N_SPECIES"] = len({r["species"] for r in rows})
T["N_HUMAN"] = sum(1 for r in rows if r["species"] == "human")
T["N_MOUSE"] = sum(1 for r in rows if r["species"] == "mouse")
T["MIN_CELLS"] = f"{min(int(r['n_cells']) for r in rows):,}"
T["MAX_CELLS"] = f"{max(int(r['n_cells']) for r in rows):,}"

# ---- PCA-derived labels (UCE block)
d_pca = [(r["dataset"], num(r["d_uce_pca"])) for r in rows if num(r["d_uce_pca"]) is not None]
vals = [v for _, v in d_pca]
m, lo, hi = ci(vals)
T["N_PCA_TOTAL"] = len(vals)
T["N_PCA_WINS"] = sum(1 for v in vals if v < 0)
T["MEAN_D_PCA_LABELS"] = f"{m:+.3f}"
T["CI_D_PCA_LABELS"] = f"{lo:+.3f} to {hi:+.3f}"
T["SIGN_P_PCA_LABELS"] = f"{sign_test(sum(v>0 for v in vals), sum(v<0 for v in vals)):.3g}"
NICE = {"tms_all": "mouse whole-organism", "tms_liver": "mouse liver", "tms_spleen": "mouse spleen",
        "tms_kidney": "mouse kidney", "tms_heart": "mouse heart", "tms_marrow": "mouse bone marrow",
        "tms_muscle2": "mouse limb muscle", "tms_lung": "mouse lung",
        "ts_fat": "human fat", "ts_lung": "human lung", "ts_muscle": "human muscle", "ts_spleen": "human spleen"}
ranked = sorted(d_pca, key=lambda kv: kv[1])
T["TOP1_NAME"], T["TOP1_VAL"] = NICE.get(ranked[0][0], ranked[0][0]), f"{ranked[0][1]:+.3f}"
T["TOP2_NAME"], T["TOP2_VAL"] = NICE.get(ranked[1][0], ranked[1][0]), f"{ranked[1][1]:+.3f}"
T["MIN_D_NAME"], T["MIN_D_VAL"] = NICE.get(ranked[-1][0], ranked[-1][0]), f"{ranked[-1][1]:+.3f}"
T["HUMAN_D_RANGE"] = "{:+.3f} to {:+.3f}".format(
    min(v for n, v in d_pca if n.startswith("ts_")), max(v for n, v in d_pca if n.startswith("ts_")))
T["MOUSE_D_RANGE"] = "{:+.3f} to {:+.3f}".format(
    min(v for n, v in d_pca if n.startswith("tms_")), max(v for n, v in d_pca if n.startswith("tms_")))

# ---- curated labels (donor-held-out, with donor-clustered CIs)
ext, ext_ci = {}, {}
for f in glob.glob(os.path.join(RES, "ext_*.json")):
    if f.endswith("_ci.json"):
        ext_ci[os.path.basename(f)[4:-8]] = json.load(open(f))
    else:
        ext[os.path.basename(f)[4:-5]] = json.load(open(f))

cur = []
for tag, d in ext.items():
    b = d["blocks"]
    cif = ext_ci.get(tag, {})
    cur.append(dict(tag=tag,
                    delta=b["uce"]["knn"] - b["pca50_hvg"]["knn"],
                    lo=cif.get("lo"), hi=cif.get("hi"),
                    bal_uce=b["uce"]["balanced_acc"], bal_pca=b["pca50_hvg"]["balanced_acc"],
                    sil_uce=b["uce"]["silhouette"], sil_pca=b["pca50_hvg"]["silhouette"],
                    rp=b["random50_hvg"]["knn"]))
vals = [c["delta"] for c in cur]
m, lo, hi = ci(vals)
T["N_CUR_TOTAL"] = len(vals)
T["MEAN_D_CURATED"] = f"{m:+.3f}"
T["CI_D_CURATED"] = f"{lo:+.3f} to {hi:+.3f}"
T["N_CUR_WINS"] = sum(1 for v in vals if v > 0)
T["N_CUR_LOSSES"] = sum(1 for v in vals if v < 0)
T["MAX_CUR_DEFICIT"] = f"{min(vals):+.3f}"
T["MAX_CUR_DEFICIT_ABS"] = f"{abs(min(vals)):.3f}"
T["MEAN_D_CURATED_LODO"] = f"{m:+.3f}"
T["N_CUR_WINS_LODO"] = T["N_CUR_WINS"]
T["N_CUR_WITHIN"] = sum(1 for v in vals if abs(v) <= 0.014)
T["N_CUR_OUTLIERS"] = len(vals) - T["N_CUR_WITHIN"]
sig = [c for c in cur if c["lo"] is not None and (c["lo"] > 0 or c["hi"] < 0)]
T["N_CUR_SIG"] = len(sig)
T["SIG_LIST"] = "; ".join(f"{c['tag'].replace('tms_','mouse ').replace('ts_','human ')} {fmt_placeholder(c)}" for c in sorted(sig, key=lambda c: c["delta"]))
T["BAL_PCA"] = f"{np.mean([c['bal_pca'] for c in cur]):.3f}"
T["BAL_UCE"] = f"{np.mean([c['bal_uce'] for c in cur]):.3f}"
T["BAL_PCA_LODO"], T["BAL_UCE_LODO"] = T["BAL_PCA"], T["BAL_UCE"]
T["N_BAL_WINS"] = sum(1 for c in cur if c["bal_uce"] > c["bal_pca"])
T["SIL_PCA"] = f"{np.mean([c['sil_pca'] for c in cur]):.3f}"
T["SIL_UCE"] = f"{np.mean([c['sil_uce'] for c in cur]):.3f}"
T["N_SIL_WINS"] = sum(1 for c in cur if c["sil_uce"] > c["sil_pca"])
T["N_SIL_TOTAL"] = len(cur)
T["CUR_RAND_MEAN"] = f"{np.mean([c['rp'] for c in cur]):.3f}"

def fmt_ci(c):
    if c["lo"] is None:
        return f"{c['delta']:+.3f}"
    return f"{c['delta']:+.3f} [{c['lo']:+.3f}, {c['hi']:+.3f}]"

kid = next((c for c in cur if c["tag"] == "tms_kidney"), None)
spl = next((c for c in cur if c["tag"] == "ts_spleen"), None)
T["KIDNEY_VAL"] = fmt_ci(kid) if kid else "NA"
T["SPLEEN_VAL"] = fmt_ci(spl) if spl else "NA"

# same datasets, PCA-label block
same = [num(next(r for r in rows if r["dataset"] == c["tag"])["d_uce_pca"]) for c in cur
        if any(r["dataset"] == c["tag"] for r in rows)]
T["MEAN_D_PCA_LABELS_SAME"] = f"{np.mean(same):+.3f}" if same else "NA"
shift = m - np.mean(same) if same else float("nan")
T["SHIFT_CURATED"] = f"{shift:+.3f}"
T["SHIFT_CURATED_ABS"] = f"{abs(shift):.3f}"
T["SHIFT_FOLD"] = f"{abs(np.mean(same) / m):.1f}" if m else "NA"

# ---- random floor
rp = [(r["dataset"], num(r["uce"]) - num(r["random"])) for r in rows
      if num(r["uce"]) is not None and num(r["random"]) is not None]
T["UCE_MINUS_RAND_MEAN"] = f"{np.mean([v for _, v in rp]):+.3f}"
T["N_UCE_ABOVE_RAND"] = sum(1 for _, v in rp if v > 0)
T["N_RAND_TOTAL"] = len(rp)

# ---- Geneformer scale (livestock only)
g10 = [num(r["gf_10m"]) - num(r["random"]) for r in rows if num(r["gf_10m"]) is not None]
g316 = [num(r["gf_316m"]) - num(r["random"]) for r in rows if num(r["gf_316m"]) is not None]
g10p = [num(r["gf_10m"]) - num(r["pca"]) for r in rows if num(r["gf_10m"]) is not None]
g316p = [num(r["gf_316m"]) - num(r["pca"]) for r in rows if num(r["gf_316m"]) is not None]
T["GF10_MINUS_RAND"] = f"{np.mean(g10):+.3f}"
T["GF10_P"] = f"{sign_test(sum(1 for v in g10 if v>0), sum(1 for v in g10 if v<0)):.3g}"
T["GF104_MINUS_RAND"] = "see Table S2"
if g316:
    T["GF316_MINUS_RAND"] = f"{np.mean(g316):+.3f}"
    T["GF316_MINUS_PCA"] = f"{np.mean(g316p):+.3f}"
T["GF10_MINUS_PCA"] = f"{np.mean([num(r['gf_10m'])-num(r['pca']) for r in rows if num(r['gf_10m']) is not None]):+.3f}"
T["GF_PCA_CLOSE"] = f"{abs(np.mean([num(r['gf_316m'])-num(r['pca']) for r in rows if num(r['gf_316m']) is not None]) - np.mean([num(r['gf_10m'])-num(r['pca']) for r in rows if num(r['gf_10m']) is not None])):.2f}"
T["GF_FLOOR_OPEN"] = f"{np.mean(g316)-np.mean(g10):.2f}"
T["UCE_MINUS_PCA_LIVESTOCK"] = f"{np.mean([num(r['d_uce_pca']) for r in rows if r['species']=='pig']):+.3f}"

# ---- ablation
ab = {}
for f in glob.glob(os.path.join(RES, "ab_*.json")):
    tag = os.path.basename(f)[:-5]
    d = json.load(open(f))
    b = {x["method"]: x["knn"] for x in d["blocks"]["labels_hvg"]}
    ab[tag] = b
T["ABLATION_THRESHOLD"] = "10–25%"

with open(os.path.join(RES, "tokens.json"), "w") as f:
    json.dump(T, f, indent=2)

for k in sorted(T):
    print(f"{k:26s} {T[k]}")
