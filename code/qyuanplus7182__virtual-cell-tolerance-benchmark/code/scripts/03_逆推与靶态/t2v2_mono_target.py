# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
import os
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
LOCAL_WORKPLACE = os.environ.get("VCTB_LOCAL_WORKPLACE", "./local_workplace")

"""T2-v2: 细胞类型分辨靶态。
1. GSE217762 三样本各自圈单核细胞(CD14&LYZ&S100A8高, CD3D/MS4A1/CD79A/NKG7低)
2. 伪bulk → Tol_mono − SoC_mono = 单核细胞内的真实耐受方向
3. 交集OC面板 → 靶向量v4(数据驱动, 细胞分辨)
4. 另组"清扫内型复合靶"(Tamura签名臂+Parse真值IL10髓系臂, 面板过滤)作对照靶
"""
import gzip
import json

import numpy as np
from scipy import io

DL = os.path.join(LOCAL_WORKPLACE, "downloads/GSE217762")
OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
GSM = {"HC": "GSM6725862", "SoC": "GSM6725863", "Tol": "GSM6725864"}


def pb_mono(tag):
    feats = [l.rstrip("\n").split("\t")[1]
             for l in gzip.open(rf"{DL}\{GSM[tag]}_{tag}_features.tsv.gz",
                                "rt")]
    m = io.mmread(rf"{DL}\{GSM[tag]}_{tag}_matrix.mtx.gz").tocsr()
    m = m.astype(np.float64)
    gidx = {g: i for i, g in enumerate(feats)}
    pos = m[gidx["CD14"], :] + m[gidx["LYZ"], :] + \
        m[gidx["S100A8"], :] + m[gidx["S100A9"], :]
    neg = m[gidx["CD3D"], :] + m[gidx["MS4A1"], :] + \
        m[gidx["CD79A"], :] + m[gidx["NKG7"], :] + \
        m[gidx["GNLY"], :] + m[gidx["IL7R"], :]
    tot = np.asarray(m.sum(axis=0)).ravel()
    posv = np.asarray(pos.todense()).ravel()
    negv = np.asarray(neg.todense()).ravel()
    # 单核判据: 髓系信号>1%库且淋巴信号<0.4%库
    keep = np.where((posv / np.maximum(tot, 1) > 0.01)
                    & (negv / np.maximum(tot, 1) < 0.004))[0]
    sub = m[:, keep]
    s = np.asarray(sub.sum(axis=1)).ravel()
    pbv = np.log1p(s / s.sum() * 1e4)
    print(f"  {tag}: 单核 {keep.size} / {m.shape[1]} cells")
    return feats, pbv


print("== 圈单核细胞 ==")
feats, soc_m = pb_mono("SoC")
tol_f, tol_m = pb_mono("Tol")
hc_f, hc_m = pb_mono("HC")
assert tol_f == feats == hc_f
gidx = {g: i for i, g in enumerate(feats)}
d = tol_m - soc_m

print("\n== TolMono−SoCMono top(单核内真实耐受方向) ==")
order = np.argsort(-d)
print("  UP15: " + ", ".join(f"{feats[i]}({d[i]:+.2f})" for i in order[:15]))
print("  DN15: " + ", ".join(f"{feats[i]}({d[i]:+.2f})" for i in order[-15:]))

panel_syms = [e["symbol"] for e in json.load(
    open(rf"{OCX}\IFNG_full.json", encoding="utf-8"))["top_upregulated"]]
pidx = [gidx[g] for g in panel_syms if g in gidx]
psym = [g for g in panel_syms if g in gidx]
vals = d[pidx]
tgt = {s: round(float(v), 3) for s, v in zip(psym, vals) if abs(v) >= 0.15}
print(f"\n== 靶v4(单核分辨×面板∩|Δ|≥0.15): {len(tgt)} 基因 ==")
print("  " + json.dumps(dict(sorted(tgt.items(),
                                     key=lambda kv: -abs(kv[1]))[:25]),
                         ensure_ascii=False))
json.dump(tgt, open(rf"{OCX}\t2v4_target.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)

# 参考靶: 清扫内型复合
REF = {"F13A1": 2.0, "CD163": 1.5, "MERTK": 1.5, "MARCO": 1.5, "HMOX1": 1.5,
       "IL1R2": 1.0, "MS4A1": 1.0, "IL2RA": 1.5, "FOXP3": 1.5,
       "CXCL9": -1.5, "CXCL10": -1.5, "CXCL11": -1.5, "GBP1": -1.5,
       "CD83": -1.0}
print(f"\n参考靶v2基因数: {len(REF)} (对照用)")

# 焦点基因: 单核真值方向
print("\n== 焦点基因 @ 单核真值 ==")
for g in ["CD163", "MERTK", "MARCO", "HMOX1", "F13A1", "EDNRB", "IL1R2",
          "CLEC12A", "CXCL9", "CXCL10", "GBP1", "IFIT3", "ISG15", "HLA-DRA",
          "HLA-DRB1", "HLA-DRB5", "CD14", "LYZ", "S100A8", "S100A9",
          "MS4A1", "IL2RA"]:
    i = gidx.get(g)
    print(f"  {g:9s} {d[i]:+.3f}" if i is not None else f"  {g:9s}    —")
print("\n靶v4已存盘 t2v4_target.json")
