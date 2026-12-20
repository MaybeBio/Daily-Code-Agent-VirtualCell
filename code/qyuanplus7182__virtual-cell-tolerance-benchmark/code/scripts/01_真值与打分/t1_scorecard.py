# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
import os
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
LOCAL_WORKPLACE = os.environ.get("VCTB_LOCAL_WORKPLACE", "./local_workplace")

"""T1 计分卡: Parse 90细胞因子字典真值 vs CellGemma vs OrbitCell。
参照物:
  A. 字典单药真值(IFN-gamma / IL-10, 24h, 24细胞类型 log_fc) — 整体+关键细胞类型
  B. 分歧锚点基因表(两边模型撕过的基因逐个对真值)
  C. combo无单药真值 → 用 模型内部一致性(combo像IFNG还是像IL10) + Tamura Nectin-2签名
"""
import csv
import json
import collections
import numpy as np
from scipy import stats

DICT = os.path.join(LOCAL_RUNTIME, "parse_truth/human_cytokine_dict_mini.csv")
CG_DIR = os.path.join(LOCAL_WORKPLACE, "cellgemma/results")
OC_DIR = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
OUT = os.path.join(LOCAL_RUNTIME, "parse_truth/scorecard.json")

CG_FILES = {"IFNG": "20261208_180447_parse.npz",
            "IL10": "20261208_181904_parse.npz",
            "COMBO": "20261208_183347_parse.npz"}
OC_FILES = {"IFNG": "IFNG_full.json", "IL10": "IL10_full.json",
            "COMBO": "IFNG_IL10_full.json"}

# ---------- 1. 字典 → 真值 ----------
data = collections.defaultdict(dict)   # [cytokine][gene] = {celltype: logfc}
with open(DICT, encoding="utf-8", errors="replace") as f:
    for row in csv.DictReader(f):
        cy = row["cytokine"]
        if cy in ("IFN-gamma", "IL-10"):
            try:
                lf = float(row["log_fc"])
            except ValueError:
                continue
            data[cy].setdefault(row["gene"], {})[row["celltype"]] = lf

KEY_TYPES = ["CD14_Mono", "CD16_Mono", "B_cell", "Naive_B_cell",
             "Intermediate_B_cell", "NK", "NK_CD56hi", "NK_CD56low",
             "CD4_Memory_T_cell", "CD8_Memory_T_cell", "cDC", "pDC",
             "Treg", "HSPC", "Plasmablast", "Mono"]

def ref_map(cy, mode):
    """mode='all' → 跨细胞类型平均; 否则取指定细胞类型的logfc。"""
    out = {}
    for g, per in data[cy].items():
        if mode == "all":
            out[g] = float(np.mean(list(per.values())))
        elif mode in per:
            out[g] = per[mode]
    return out

# ---------- 2. 模型向量 ----------
def cg_vec(cond):
    z = np.load(CG_DIR + "\\" + CG_FILES[cond], allow_pickle=True)
    return {g: float(v) for g, v in zip(z["genes"], z["predicted_lfc"])}

def oc_vec(cond):
    d = json.load(open(OC_DIR + "\\" + OC_FILES[cond], encoding="utf-8"))
    return {e["symbol"]: float(e["delta_mean"])
            for e in d["top_upregulated"]}

CG = {c: cg_vec(c) for c in CG_FILES}
OC = {c: oc_vec(c) for c in OC_FILES}
print("CG gene spaces:", {c: len(v) for c, v in CG.items()})
print("OC gene spaces:", {c: len(v) for c, v in OC.items()})
cg_genes = set(CG["IFNG"])
oc_genes = set(OC["IFNG"])

# ---------- 3. 打分函数 ----------
def score(pred, truth):
    shared = sorted(set(pred) & set(truth))
    if len(shared) < 20:
        return None
    p = np.array([pred[g] for g in shared])
    t = np.array([truth[g] for g in shared])
    sp = stats.spearmanr(p, t)
    pe = stats.pearsonr(p, t)
    agree = float(np.mean(np.sign(p) == np.sign(t)))
    return {"n": len(shared), "spearman": round(float(sp.statistic), 3),
            "pearson": round(float(pe.statistic), 3),
            "sign_agree": round(agree, 3)}

# ---------- 4. 单药计分卡 ----------
print("\n" + "=" * 76)
print("== A. 单药定量计分 (预测 vs Parse字典真值 log_fc) ==")
card = {}
for cy, label in [("IFN-gamma", "IFNG"), ("IL-10", "IL10")]:
    for mode in ["all", "CD14_Mono", "B_cell", "NK", "CD4_Memory_T_cell"]:
        truth = ref_map(cy, mode)
        r_cg = score(CG[label], truth)
        r_oc = score(OC[label], truth)
        name = f"{label}@{mode}"
        card[name] = {"CellGemma": r_cg, "OrbitCell": r_oc}
        print(f"\n[{name}]  (n={r_cg['n']} shared genes)")
        print(f"   CellGemma: spearman={r_cg['spearman']:+.3f}  "
              f"pearson={r_cg['pearson']:+.3f}  sign_agree={r_cg['sign_agree']:.3f}")
        print(f"   OrbitCell: spearman={r_oc['spearman']:+.3f}  "
              f"pearson={r_oc['pearson']:+.3f}  sign_agree={r_oc['sign_agree']:.3f}")

# ---------- 5. 分歧锚点基因表 ----------
print("\n" + "=" * 76)
print("== B. 分歧锚点基因 × 真值 (wholePBMC均值 log_fc) ==")
truth_ifng = ref_map("IFN-gamma", "all")
truth_il10 = ref_map("IL-10", "all")
ANCHORS = ["GBP1", "IFIT3", "RSAD2", "ISG15", "MX1", "OAS1", "STAT1",
           "CD74", "HLA-DRA", "HLA-DRB1", "CIITA", "MZB1", "CD79A",
           "VPREB3", "NKG7", "LYZ", "NECTIN2", "HMOX1", "CD163",
           "MERTK", "MARCO", "IL1R2", "CLEC12A"]
anchor_rows = {}
hdr = (f"{'gene':9s} | {'真IFNG':>7s} {'真IL10':>7s} | "
       f"{'CG_IFNG':>8s} {'CG_IL10':>8s} | {'OC_IFNG':>8s} {'OC_IL10':>8s}")
print(hdr)
print("-" * len(hdr))
for g in ANCHORS:
    t1 = truth_ifng.get(g)
    t2 = truth_il10.get(g)
    c1 = CG["IFNG"].get(g)
    c2 = CG["IL10"].get(g)
    o1 = OC["IFNG"].get(g)
    o2 = OC["IL10"].get(g)
    anchor_rows[g] = {"truth_IFNG": t1, "truth_IL10": t2,
                      "CG_IFNG": c1, "CG_IL10": c2,
                      "OC_IFNG": o1, "OC_IL10": o2}
    fmt = lambda v: (f"{v:+7.2f}" if v is not None else "   —")
    fmtc = lambda v: (f"{v:+8.2f}" if v is not None else "       —")
    print(f"{g:9s} | {fmt(t1)} {fmt(t2)} | {fmtc(c1)} {fmtc(c2)} | "
          f"{fmtc(o1)} {fmtc(o2)}")

# ---------- 6. combo 内部一致性 ----------
print("\n" + "=" * 76)
print("== C. combo 像谁? (模型内部: corr(combo, 单药)) ==")
for tag, V in [("CellGemma", CG), ("OrbitCell", OC)]:
    shared = sorted(set(V["COMBO"]))
    a = np.array([V["COMBO"][g] for g in shared])
    f_ = np.array([V["IFNG"].get(g, np.nan) for g in shared])
    l_ = np.array([V["IL10"].get(g, np.nan) for g in shared])
    ok = ~(np.isnan(f_) | np.isnan(l_))
    r_f = stats.spearmanr(a[ok], f_[ok]).statistic
    r_l = stats.spearmanr(a[ok], l_[ok]).statistic
    print(f"  {tag:10s}: corr(combo,IFNG)={r_f:+.3f}  "
          f"corr(combo,IL10)={r_l:+.3f}  (n={int(ok.sum())})")

# ---------- 7. 真值自查 ----------
print("\n" + "=" * 76)
print("== D. 真值自查: 字典whole-PBMC top10 ==")
for cy in ["IFN-gamma", "IL-10"]:
    t = ref_map(cy, "all")
    top = sorted(t.items(), key=lambda kv: -kv[1])[:10]
    bot = sorted(t.items(), key=lambda kv: kv[1])[:5]
    print(f"[{cy}] topUP: " + ", ".join(f"{g}(+{v:.1f})" for g, v in top))
    print(f"{'':12s}topDN: " + ", ".join(f"{g}({v:.1f})" for g, v in bot))

json.dump({"scorecard": card, "anchors": anchor_rows},
          open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("\nsaved:", OUT)
