# -*- coding: utf-8 -*-
"""B4-v4: 方向口径修正(主会话裁决包 2026-12-10 深夜) + 矩阵 v4.

方向约定(cohort_expand.py 坐实): 键 "A|B" 的值 = mean(A) − mean(B)。
故轴标签必须与键方向一致; v3 沿用的 axis_map 全部反号, 本版修正:

  GSE47755: TOL-STA = -(STA|TOL); TOL-CR = -(CR|TOL); STA-CR = -(CR|STA)
  GSE22229: TOL-SI  = -(SI|TOL);  HV-SI  =  (HV|SI) 原值即对(裁决指出 v3 误抄 SI|TOL, 本版用 HV|SI)
  GSE28842: TOL-NonTOL = -(NonTOL|TOL)
  GSE217762 / GSE224445: 两轴原本显式正确, 不动

delta JSON 存**修正后的标签方向值**, source_pair 字段注明原始键与是否取负。
v3 产物保留不删。验收锚点: 修正后 TOL_STA 的 BANK1/MS4A1/IGH@ 应正;
源键 CR|TOL 的 HBB/CAMP/MNDA 应正(慢性排斥中性粒/红细胞信号)。
只读输入, 产物写 results\。不调 API, 不读 key。
"""
import gzip
import json
import os

import numpy as np
from scipy import io as scio
from scipy import stats

SOFT = "D:/zai workplace 1/downloads/GPL8798_family.soft.gz"
OCX = "orbitcell_crossval"
DL570 = "D:/zai workspace 1/downloads/GPL570_annot.gz"
DL217 = "D:/zai workplace 1/downloads/GSE217762"
OUT = "D:/zai workspace 1/research_work/results"
os.makedirs(OUT, exist_ok=True)


def parse_soft_symbol(path):
    mp = {}
    in_tbl = False
    sym_col = None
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
                    if c.strip().lower() in ("gene_symbol", "gene symbol", "genesymbol"):
                        sym_col = k
                        break
                if sym_col is None:
                    raise RuntimeError("SOFT 表头无 GENE_SYMBOL")
                continue
            pid = p[0].strip().strip('"')
            sym = p[sym_col].strip().strip('"') if len(p) > sym_col else ""
            if sym and sym != "---":
                mp[pid] = sym
    return mp


def parse_annot570(path):
    mp = {}
    in_tbl = False
    sym_col = None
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
                    if c.strip().lower() in ("gene symbol", "gene_symbol", "genesymbol"):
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
    """多探针同符号取均值; negate=True 时对每个探针值取负(方向修正)."""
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


# ══ 映射 ══
print("=== v4: 解析映射 ===")
m8798 = parse_soft_symbol(SOFT)
m570 = parse_annot570(DL570)
print("GPL8798=%d, GPL570=%d" % (len(m8798), len(m570)))

c22229 = json.load(open(OCX + "/GSE22229_delta_probe.json", encoding="utf-8"))["pairs"]
c28842 = json.load(open(OCX + "/GSE28842_delta_probe.json", encoding="utf-8"))["pairs"]
c47755 = json.load(open(OCX + "/GSE47755_delta_probe.json", encoding="utf-8"))["pairs"]

# ══ 方向修正表 ══
# (轴名, 原始键, 是否取负, 映射)
fix47755 = [
    ("TOL-STA", "STA|TOL", True, m8798),
    ("TOL-CR",  "CR|TOL",  True, m8798),
    ("STA-CR",  "CR|STA",  True, m8798),
]
fix570 = [
    ("GSE22229_TOL-SI", c22229, "SI|TOL",      True,  m570),
    ("GSE22229_HV-SI",  c22229, "HV|SI",       False, m570),
    ("GSE28842_TOL-NonTOL", c28842, "NonTOL|TOL", True, m570),
]

sym47755 = {}
print("\n=== v4: GSE47755 符号级 delta(方向修正) ===")
for name, key, neg, mp in fix47755:
    d = sym_level(c47755[key], mp, negate=neg)
    sym47755[name] = d
    probes = ["BANK1", "MS4A1", "IGH@", "IGH", "HBB", "CAMP", "MNDA"]
    print("%s <- %s (取负=%s): %d symbols; 锚点 %s" % (
        name, key, neg, len(d), {p: round(d[p], 3) for p in probes if p in d}))
    json.dump({"axis": name, "source_pair": key, "negated": neg,
               "delta_symbol": d},
              open(OUT + "/GSE47755_%s_symbol_delta_v4.json" % name.replace("-", "_"),
                   "w", encoding="utf-8"), ensure_ascii=False)

# 验收锚点: 源键 CR|TOL 的 HBB/CAMP/MNDA 应正(原始方向)
raw_cr_tol = sym_level(c47755["CR|TOL"], m8798, negate=False)
print("\n验收锚点 源键 CR|TOL(未取负):",
      {p: round(raw_cr_tol[p], 3) for p in ["HBB", "CAMP", "MNDA"] if p in raw_cr_tol})
print("验收锚点 修正后 TOL_STA:",
      {p: round(sym47755["TOL-STA"][p], 3)
       for p in ["BANK1", "MS4A1", "IGH@", "IGH"] if p in sym47755["TOL-STA"]})

# ══ 5 个旧轴(217762/224445 不动; 22229/28842 方向修正) ══
print("\n=== v4: 重建 5 旧轴 ===")
f2, soc2 = pb2("SoC")
f2t, tol2 = pb2("Tol")
g2 = {g: i for i, g in enumerate(f2)}
d217 = {g: float(tol2[i] - soc2[i]) for g, i in g2.items()}
truth = json.load(open(OCX + "/t2v3_blind_truth.json", encoding="utf-8"))
series = {
    "GSE217762_Tol-SoC": d217,
    "GSE224445_TOT-BPAR": truth["tot_bpar_full"],
}
for nm, raw, key, neg, mp in fix570:
    d = sym_level(raw[key], mp, negate=neg)
    series[nm] = d
    print("%s <- %s (取负=%s): %d symbols" % (nm, key, neg, len(d)))
for nm in ["TOL-STA", "TOL-CR", "STA-CR"]:
    series["GSE47755_" + nm] = sym47755[nm]

# ══ 矩阵 v4 ══
print("\n=== v4: 跨队列矩阵 v4 (8轴全 pairwise) ===")
names = list(series.keys())
mat = {}
for i in range(len(names)):
    for j in range(i + 1, len(names)):
        a, b = names[i], names[j]
        shared = sorted(set(series[a]) & set(series[b]))
        if len(shared) < 30:
            continue
        va = np.array([series[a][g] for g in shared])
        vb = np.array([series[b][g] for g in shared])
        r = stats.spearmanr(va, vb).statistic
        mat["%s × %s" % (a, b)] = {"rho": round(float(r), 3), "n": len(shared)}
        print("%s × %s: rho=%+.3f (n=%d)" % (a, b, r, len(shared)))

json.dump(mat, open(OUT + "/cross_cohort_matrix_v4.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("\nB4V4_DONE  pairs=%d  out=%s" % (len(mat), OUT))
