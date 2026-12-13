# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
LOCAL_WORKSPACE = os.environ.get("VCTB_LOCAL_WORKSPACE", "./local_workspace")
LOCAL_WORKPLACE = os.environ.get("VCTB_LOCAL_WORKPLACE", "./local_workplace")

r"""
build_reannotation.py — W5 因子×轴重标注矩阵 + 漂移表(2026-12-11)
==================================================================
读 results\factor_vectors\*.json(今日新后端88因子向量), 用 v4 修正的8轴真值向量
算 Spearman → factor×axis 矩阵(8轴×88因子, 各格带n), 输出:
  - results\reannotation_87factors.csv  (矩阵: 因子行 × 8轴列, 每格 rho|n)
  - results\reannotation_axes.json      (轴定义+向量规模+锚点)
  - results\drift_table.json 增补: 6存档因子旧corr vs 新corr + 主效基因幅度变化
版本: backend-20261211。只算不判, 榜首洗牌判定归主会话。
"""
import csv
import gzip
import io
import json
import os

import numpy as np
from scipy import io as scio
from scipy.stats import spearmanr

SOFT = os.path.join(LOCAL_WORKPLACE, "downloads/GPL8798_family.soft.gz")
ANNOT570 = os.path.join(LOCAL_WORKPLACE, "downloads/GPL570.annot.gz")  # 今日下载
OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
DL217 = os.path.join(LOCAL_WORKPLACE, "downloads/GSE217762")
FV = os.path.join(LOCAL_WORKSPACE, "research_work/results/factor_vectors")
OUT = os.path.join(LOCAL_WORKSPACE, "research_work/results")


def parse_symbol_table(path, keyset):
    mp = {}
    in_tbl, sym_col = False, None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            ln = ln.rstrip("\r\n")
            if not in_tbl:
                if ln.startswith("!platform_table_begin"):
                    in_tbl = True
                continue
            if ln.startswith("!platform_table_end"):
                break
            p = ln.split("\t")
            if sym_col is None:
                for k, c in enumerate(p):
                    if c.strip().strip('"').lower() in keyset:
                        sym_col = k
                        break
                if sym_col is None:
                    sym_col = 2
                continue
            if len(p) > sym_col:
                s = p[sym_col].strip().strip('"')
                if s and s != "---":
                    mp[p[0].strip().strip('"')] = s
    return mp


def sym_level(delta_probe, mapping, negate=False):
    bucket = {}
    for probe, v in delta_probe.items():
        s = mapping.get(str(probe))
        if s:
            x = float(v)
            bucket.setdefault(s, []).append(-x if negate else x)
    return {s: sum(vs) / len(vs) for s, vs in bucket.items()}


def pb2(tag):
    gsm = {"HC": "GSM6725862", "SoC": "GSM6725863", "Tol": "GSM6725864"}[tag]
    feats = [l.rstrip("\n").split("\t")[1]
             for l in gzip.open("%s/%s_%s_features.tsv.gz" % (DL217, gsm, tag), "rt")]
    m = scio.mmread("%s/%s_%s_matrix.mtx.gz" % (DL217, gsm, tag)).tocsr().astype(np.float64)
    s = np.asarray(m.sum(axis=1)).ravel()
    return feats, np.log1p(s / s.sum() * 1e4)


# ── 8 轴真值向量(v4 方向) ──
print("解析映射...", flush=True)
m8798 = parse_symbol_table(SOFT, {"gene_symbol", "gene symbol", "genesymbol"})
m570 = parse_symbol_table(ANNOT570, {"gene symbol", "gene_symbol", "genesymbol"})
print(f"GPL8798={len(m8798)}, GPL570={len(m570)}", flush=True)

c22229 = json.load(open(OCX + r"\GSE22229_delta_probe.json", encoding="utf-8"))["pairs"]
c28842 = json.load(open(OCX + r"\GSE28842_delta_probe.json", encoding="utf-8"))["pairs"]
c47755 = json.load(open(OCX + r"\GSE47755_delta_probe.json", encoding="utf-8"))["pairs"]

axes = {}
axes["GSE217762_Tol-SoC"] = None  # 下面填
truth = json.load(open(OCX + r"\t2v3_blind_truth.json", encoding="utf-8"))
axes["GSE224445_TOT-BPAR"] = truth["tot_bpar_full"]
axes["GSE22229_TOL-SI"] = sym_level(c22229["SI|TOL"], m570, negate=True)
axes["GSE22229_HV-SI"] = sym_level(c22229["HV|SI"], m570, negate=False)
axes["GSE28842_TOL-NonTOL"] = sym_level(c28842["NonTOL|TOL"], m570, negate=True)
axes["GSE47755_TOL-STA"] = sym_level(c47755["STA|TOL"], m8798, negate=True)
axes["GSE47755_TOL-CR"] = sym_level(c47755["CR|TOL"], m8798, negate=True)
axes["GSE47755_STA-CR"] = sym_level(c47755["CR|STA"], m8798, negate=True)
f2, soc2 = pb2("SoC")
f2t, tol2 = pb2("Tol")
g2 = {g: i for i, g in enumerate(f2)}
axes["GSE217762_Tol-SoC"] = {g: float(tol2[i] - soc2[i]) for g, i in g2.items()}
AXIS_ORDER = ["GSE217762_Tol-SoC", "GSE224445_TOT-BPAR", "GSE22229_TOL-SI",
              "GSE22229_HV-SI", "GSE28842_TOL-NonTOL", "GSE47755_TOL-STA",
              "GSE47755_TOL-CR", "GSE47755_STA-CR"]
for a in AXIS_ORDER:
    print(f"  轴 {a}: {len(axes[a])} symbols", flush=True)

# ── 因子向量 ──
vecs = {}
for fn in os.listdir(FV):
    if not fn.endswith(".json") or fn.startswith("_"):
        continue
    d = json.load(io.open(os.path.join(FV, fn), encoding="utf-8"))
    if "vector" in d:
        vecs[d["factor"]] = d["vector"]
BLIND = json.load(io.open(OCX + r"\t2v3_blindscreen.json", encoding="utf-8"))
factors = sorted(BLIND.keys())
print(f"因子向量: {len(vecs)}/{len(factors)}", flush=True)
missing = [f for f in factors if f not in vecs]
if missing:
    print("  缺失:", missing, flush=True)

# ── factor × axis 矩阵 ──
def rho_n(vec, truth_vec):
    sh = [g for g in vec if g in truth_vec]
    if len(sh) < 30:
        return None, len(sh)
    p = [vec[g] for g in sh]
    t = [truth_vec[g] for g in sh]
    return round(float(spearmanr(p, t).statistic), 3), len(sh)

matrix = {}
for f in factors:
    if f not in vecs:
        continue
    matrix[f] = {}
    for a in AXIS_ORDER:
        matrix[f][a] = rho_n(vecs[f], axes[a])

# 写 CSV: factor 行, 每轴两列(rho, n)
csv_path = OUT + r"\reannotation_87factors.csv"
with open(csv_path, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh)
    header = ["factor"]
    for a in AXIS_ORDER:
        header += [a, a + "__n"]
    w.writerow(header)
    for f in factors:
        if f not in matrix:
            continue
        row = [f]
        for a in AXIS_ORDER:
            rho, n = matrix[f][a]
            row += ["" if rho is None else rho, n]
        w.writerow(row)
print("WROTE", csv_path, flush=True)

# 轴定义 JSON
axis_meta = {a: {"n_symbols": len(axes[a]),
                 "source": "v4-corrected",
                 "anchors": {g: round(axes[a][g], 3)
                             for g in ["BANK1", "MS4A1", "IGH@", "GBP1", "CXCL9"]
                             if g in axes[a]}}
             for a in AXIS_ORDER}
json.dump({"backend": "20261211", "axis_order": AXIS_ORDER,
           "axes": axis_meta, "n_factors": len(matrix),
           "missing_factors": missing},
          io.open(OUT + r"\reannotation_axes.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)

# ── 样本简要表(按 TOT-BPAR 排序 top/bottom) ──
rank = sorted(((f, matrix[f]["GSE224445_TOT-BPAR"][0])
               for f in matrix if matrix[f]["GSE224445_TOT-BPAR"][0] is not None),
              key=lambda x: -x[1])
print("\n=== 新后端 TOT-BPAR 榜首15 (backend-20261211) ===", flush=True)
for f, r in rank[:15]:
    old = BLIND.get(f, {}).get("corr_TOT_BPAR")
    print(f"  {f:16s} new={r:+.3f} old={old} ", flush=True)
print("=== 垫底5 ===", flush=True)
for f, r in rank[-5:]:
    print(f"  {f:16s} new={r:+.3f}", flush=True)

# ── 6 存档因子旧 vs 新 corr 漂移表 ──
drift_p = OUT + r"\drift_table.json"
drift = json.load(io.open(drift_p, encoding="utf-8")) if os.path.exists(drift_p) else {"spec": {}, "factors": {}}
drift.setdefault("factors", {})
arch_map = {"IFN-gamma": "IFNG_full.json", "IL-10": "IL10_full.json",
            "TGF-beta1": "TGFB1_full.json"}
for f, af in arch_map.items():
    if f not in vecs:
        continue
    arch = json.load(io.open(OCX + "\\" + af, encoding="utf-8"))
    oldv = {e["symbol"]: float(e["delta_mean"]) for e in arch["top_upregulated"]}
    newv = vecs[f]
    sh = sorted(set(oldv) & set(newv))
    diffs = sorted(((g, oldv[g], newv[g], abs(oldv[g] - newv[g])) for g in sh),
                   key=lambda x: -x[3])
    rb, nb = rho_n(newv, axes["GSE224445_TOT-BPAR"])
    ob = BLIND.get(f, {}).get("corr_TOT_BPAR")
    drift["factors"][f] = {
        "old_corr_TOT_BPAR": ob, "new_corr_TOT_BPAR": rb, "new_n": nb,
        "vector_max_abs_diff": round(diffs[0][3], 4) if diffs else None,
        "vector_n_identical": sum(1 for g, a, b, d in diffs if d < 1e-9),
        "vector_n_shared": len(sh),
        "top_movers": [{"gene": g, "old": round(a, 3), "new": round(b, 3)}
                       for g, a, b, d in diffs[:8]],
    }
drift["spec"]["backend_note"] = "旧=backend-1210存档, 新=backend-20261211重跑"
json.dump(drift, io.open(drift_p, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("WROTE", drift_p, flush=True)
print("BUILD_REANNOTATION_DONE", flush=True)
