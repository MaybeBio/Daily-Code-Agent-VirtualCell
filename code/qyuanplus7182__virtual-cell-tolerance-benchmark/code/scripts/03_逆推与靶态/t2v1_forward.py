# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
import os
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
LOCAL_WORKPLACE = os.environ.get("VCTB_LOCAL_WORKPLACE", "./local_workplace")

"""T2-v1 forward检验(修正对齐): 各条件模型预测delta vs 真实耐受方向Tol−SoC。"""
import gzip
import json

import numpy as np
from scipy import io, stats

DL = os.path.join(LOCAL_WORKPLACE, "downloads/GSE217762")
OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
GSM = {"HC": "GSM6725862", "SoC": "GSM6725863", "Tol": "GSM6725864"}

def pb(tag):
    feats = [l.rstrip("\n").split("\t")[1]
             for l in gzip.open(rf"{DL}\{GSM[tag]}_{tag}_features.tsv.gz",
                                "rt")]
    m = io.mmread(rf"{DL}\GSM6725864_{tag}_matrix.mtx.gz".replace(
        "GSM6725864", GSM[tag])).tocsr().astype(np.float64)
    s = np.asarray(m.sum(axis=1)).ravel()
    return feats, np.log1p(s / s.sum() * 1e4)

feats, soc = pb("SoC")
tol_f, tol = pb("Tol")
assert tol_f == feats
gidx = {g: i for i, g in enumerate(feats)}
d_tol_soc = tol - soc

panel_syms = [e["symbol"] for e in json.load(
    open(rf"{OCX}\IFNG_full.json", encoding="utf-8"))["top_upregulated"]]

print("== forward检验: corr(模型单药delta, 真实耐受方向 Tol−SoC) ==")
print(f"{'条件':14s} {'spearman':>9s} {'pearson':>9s} {'n':>5s}")
for cond in ["IFNG", "IL10", "TGFB1", "TGFB1_IL10", "TGFB1_IFNG"]:
    d = json.load(open(rf"{OCX}\{cond}_full.json", encoding="utf-8"))
    p = {e["symbol"]: float(e["delta_mean"]) for e in d["top_upregulated"]}
    shared = [s for s in panel_syms if s in p and s in gidx]
    pred = np.array([p[s] for s in shared])
    truth = np.array([d_tol_soc[gidx[s]] for s in shared])
    ok = np.isfinite(pred) & np.isfinite(truth)
    r1 = stats.spearmanr(pred[ok], truth[ok])
    r2 = stats.pearsonr(pred[ok], truth[ok])
    print(f"{cond:14s} {r1.statistic:+9.3f} {r2.statistic:+9.3f} "
          f"{int(ok.sum()):5d}")

# 参考轴: 逐基因看几个焦点
print("\n== 焦点基因: 真值Tol−SoC vs 各模型条件 ==")
FOCUS = ["CXCL9", "CXCL10", "GBP1", "CD163", "F13A1", "HMOX1", "MZB1",
         "CD79A", "MS4A1", "IL2RA", "FOXP3", "GZMA", "IL32", "HLA-DRB1",
         "NKG7", "CTSS"]
V = {}
for cond in ["IFNG", "IL10", "TGFB1", "TGFB1_IL10", "TGFB1_IFNG"]:
    d = json.load(open(rf"{OCX}\{cond}_full.json", encoding="utf-8"))
    V[cond] = {e["symbol"]: float(e["delta_mean"])
               for e in d["top_upregulated"]}
hdr = f"{'gene':9s} {'真值':>7s} | " + " ".join(f"{c:>11s}" for c in V)
print(hdr)
for g in FOCUS:
    t = d_tol_soc[gidx[g]] if g in gidx else None
    row = f"{g:9s} " + (f"{t:+7.2f}" if t is not None else "      —") + " | "
    row += " ".join(
        f"{V[c][g]:+11.3f}" if g in V[c] else "        —  " for c in V)
    print(row)
print("\n注: 真值=GSE217764 Tol−SoC全基因log1p伪bulk差; 模型=predict的delta_mean")
