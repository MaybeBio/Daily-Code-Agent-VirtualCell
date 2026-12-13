# -*- coding: utf-8 -*-
"""B2/B4: GPL8798 内嵌 GENE_SYMBOL 映射 -> GSE47755 符号级 delta(3对) -> 跨队列矩阵 v3.

裁决来源: 主会话裁决书 2026-12-10 深夜, 裁决 B 1-4.
- 流式解析 GPL8798_family.soft.gz(95MB) 的 !platform_table, 只抽 ID->GENE_SYMBOL
- 多探针同符号取均值(与 GPL570 口径一致)
- 重生成 GSE47755 符号级 delta: TOL-STA / TOL-CR / STA-CR 三对
- 重算跨队列矩阵 v3: 原 v2 的 5 轴 + GSE47755 三轴 = 8 轴, 全 pairwise(六对比指 47755 内部三对 + 跨队列)
- 输入全只读(C 盘 orbitcell_crossval / workspace downloads / workplace downloads), 产物写本目录 results\
不覆盖 C 盘任何原件。不调用任何 API, 不读 key。
"""
import gzip
import json
import os

import numpy as np
from scipy import io as scio
from scipy import stats

# ── 路径(只读输入; 产物写本目录 results\) ──
SOFT = "D:/zai workplace 1/downloads/GPL8798_family.soft.gz"
OCX = "orbitcell_crossval"
DL570 = "D:/zai workspace 1/downloads/GPL570_annot.gz"
DL217 = "D:/zai workplace 1/downloads/GSE217762"
OUT = "D:/zai workspace 1/research_work/results"
os.makedirs(OUT, exist_ok=True)


def parse_soft_symbol(path):
    """流式解析 SOFT 平台表, 返回 {ID: GENE_SYMBOL} 与统计."""
    mp = {}
    in_tbl = False
    sym_col = None
    n_rows = 0
    n_no_symbol = 0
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
                    raise RuntimeError("SOFT 表头未找到 GENE_SYMBOL 列: " + str(p[:20]))
                print("SOFT 表头列数=%d, GENE_SYMBOL 列索引=%d (%s)" % (
                    len(p), sym_col, p[sym_col]))
                continue
            n_rows += 1
            pid = p[0].strip().strip('"')
            sym = p[sym_col].strip().strip('"') if len(p) > sym_col else ""
            if not sym or sym == "---":
                n_no_symbol += 1
                continue
            mp[pid] = sym
    return mp, {"table_rows": n_rows, "no_symbol": n_no_symbol}


def parse_annot570(path):
    """GPL570 annot.gz 流式解析 -> {probe: symbol}."""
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


def sym_level(delta_probe, mapping):
    """多探针同符号取均值."""
    bucket = {}
    n_mapped = 0
    n_unmapped = 0
    for probe, v in delta_probe.items():
        s = mapping.get(str(probe))
        if s:
            bucket.setdefault(s, []).append(float(v))
            n_mapped += 1
        else:
            n_unmapped += 1
    return ({s: sum(vs) / len(vs) for s, vs in bucket.items()},
            {"mapped_probes": n_mapped, "unmapped_probes": n_unmapped,
             "unique_symbols": len(bucket)})


def pb2(tag):
    """GSE217762 单样本: log1p(CP10k) 基因级向量."""
    gsm = {"HC": "GSM6725862", "SoC": "GSM6725863", "Tol": "GSM6725864"}[tag]
    feats = [l.rstrip("\n").split("\t")[1]
             for l in gzip.open("%s/%s_%s_features.tsv.gz" % (DL217, gsm, tag), "rt")]
    m = scio.mmread("%s/%s_%s_matrix.mtx.gz" % (DL217, gsm, tag)).tocsr().astype(np.float64)
    s = np.asarray(m.sum(axis=1)).ravel()
    return feats, np.log1p(s / s.sum() * 1e4)


# ══ 1. GPL8798 映射 ══
print("=== B2: 解析 GPL8798_family.soft.gz ===")
m8798, stat8798 = parse_soft_symbol(SOFT)
print("SOFT 表行数=%d, 无符号行=%d, 映射条目=%d" % (
    stat8798["table_rows"], stat8798["no_symbol"], len(m8798)))
print("ID->symbol 样例:", list(m8798.items())[:5])

json.dump(m8798, open(OUT + "/GPL8798_id2symbol.json", "w", encoding="utf-8"),
          ensure_ascii=False)
json.dump(stat8798, open(OUT + "/GPL8798_map_stat.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)

# ══ 2. GSE47755 三对符号级 delta ══
print("\n=== B4a: GSE47755 符号级 delta (3对) ===")
c47755 = json.load(open(OCX + "/GSE47755_delta_probe.json", encoding="utf-8"))
pairs47755 = c47755["pairs"]
print("原始探针对数:", {k: len(v) for k, v in pairs47755.items()})

# delta JSON key 方向: "A|B" 表示 A - B? 原 t2v3_matrix2.py 用 STA|TOL 做 TOL-STA
# 按主会话裁决 TOL−STA / TOL−CR / STA−CR, 沿用原脚本方向映射:
#   TOL-STA = STA|TOL 的数值取负? 原脚本直接用 c47755["STA|TOL"] 命名为 TOL-STA
# 为与原脚本口径一致, 保留原方向(STA|TOL 即原脚本 TOL-STA 轴), 并在报告注明方向字符串。
axis_map = {
    "TOL-STA": "STA|TOL",
    "TOL-CR": "CR|TOL",
    "STA-CR": "CR|STA",
}
sym47755 = {}
for name, key in axis_map.items():
    d, st = sym_level(pairs47755[key], m8798)
    sym47755[name] = d
    print("%s <- %s: 映射探针=%d 未映射=%d 唯一符号=%d" % (
        name, key, st["mapped_probes"], st["unmapped_probes"], st["unique_symbols"]))
    json.dump({"source_pair": key, "delta_symbol": d, "map_stat": st},
              open(OUT + "/GSE47755_%s_symbol_delta.json" % name.replace("-", "_"),
                   "w", encoding="utf-8"), ensure_ascii=False)

# ══ 3. 重建 5 个旧轴(口径同 t2v3_matrix2.py) ══
print("\n=== B4b: 重建 v2 的 5 个轴 ===")
f2, soc2 = pb2("SoC")
f2t, tol2 = pb2("Tol")
g2 = {g: i for i, g in enumerate(f2)}
d217 = {g: float(tol2[i] - soc2[i]) for g, i in g2.items()}
truth = json.load(open(OCX + "/t2v3_blind_truth.json", encoding="utf-8"))
m570 = parse_annot570(DL570)
print("GPL570 映射条目=%d" % len(m570))
c22229 = json.load(open(OCX + "/GSE22229_delta_probe.json", encoding="utf-8"))["pairs"]
c28842 = json.load(open(OCX + "/GSE28842_delta_probe.json", encoding="utf-8"))["pairs"]

series = {
    "GSE217762_Tol-SoC": d217,
    "GSE224445_TOT-BPAR": truth["tot_bpar_full"],
}
for nm, raw, key in [
    ("GSE22229_TOL-SI", c22229, "SI|TOL"),
    ("GSE22229_HV-SI", c22229, "HV|SI"),
    ("GSE28842_TOL-NonTOL", c28842, "NonTOL|TOL"),
]:
    d, st = sym_level(raw[key], m570)
    series[nm] = d
    print("%s: 唯一符号=%d" % (nm, st["unique_symbols"]))

for nm in ["TOL-STA", "TOL-CR", "STA-CR"]:
    series["GSE47755_" + nm] = sym47755[nm]

# ══ 4. 全 pairwise 矩阵 v3 ══
print("\n=== B4c: 跨队列矩阵 v3 (8轴全 pairwise) ===")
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

json.dump(mat, open(OUT + "/cross_cohort_matrix_v3.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("\nB2B4_DONE  产物目录=%s" % OUT)
