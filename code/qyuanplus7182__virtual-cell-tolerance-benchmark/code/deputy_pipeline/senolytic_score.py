# -*- coding: utf-8 -*-
"""任务12: senolytic 预测计分(只算不判).

对每发预测(按 baseline 匹配真值对)计算:
  1) 预测 top lists 的 symbol→delta_mean ∩ 真值 symbol→delta 的共享基因
     → Spearman(预测delta, 真值delta) + n
  2) 衰老标志方向符号: CDKN2A/CDKN1A + SASP(IL6/CXCL8/SERPINE1/MMP3/TIMP1)
     在预测 top list 里的 delta 符号(不在 top list 记 "not_in_top")
  3) navitoclax 机制锚符号: BCL2/BCL2L1/MCL1 在预测里的 delta 符号
真值 = Nav−veh (log1p-CP10k), navitoclax 特异; dq/fisetin 预测对同一真值对
仅作跨药对拍并标注 truth_is_nav_specific=true, 是否可比由主会话裁决。
新旧两版预测各算一遍, 输出 score_senolytic.json。不设阈值/显著性/生物学结论。
"""
import json
import os

from scipy import stats

OUT = "D:/zai workspace 1/research_work/results/senolytic"
OUT2 = OUT + "/v2"

RUNS = [("OIS_3p_veh", "nav", "OIS_3p"), ("OIS_3p_veh", "dq", "OIS_3p"),
        ("OIS_3p_veh", "fisetin", "OIS_3p"), ("OIS_5p_veh", "nav", "OIS_5p"),
        ("DDIS_veh", "nav", "DDIS")]
SENESCENCE = ["CDKN2A", "CDKN1A", "IL6", "CXCL8", "SERPINE1", "MMP3", "TIMP1"]
BCL_ANCHOR = ["BCL2", "BCL2L1", "MCL1"]

# 真值: pair -> symbol->delta (去重: 同 symbol 多 Ensembl 取首条, 与预测符号对齐)
truth = {}
for pair in ["OIS_3p", "OIS_5p", "DDIS"]:
    d = json.load(open("%s/truth_%s.json" % (OUT, pair), encoding="utf-8"))
    smap = {}
    for rec in d["genes"].values():
        s = rec.get("symbol")
        if s and s not in smap:
            smap[s] = rec["delta"]
    truth[pair] = smap
    print("truth %s: %d ensembl → %d unique symbols" %
          (pair, d["n_genes"], len(smap)), flush=True)


def pred_delta_map(path):
    d = json.load(open(path, encoding="utf-8"))
    out = {}
    for k in ("top_upregulated", "top_downregulated"):
        for rec in (d.get(k) or []):
            s = rec.get("symbol")
            if s:
                out[s] = float(rec.get("delta_mean", 0.0))
    return out, d.get("summary", {})


def sign_of(v):
    if v is None:
        return "not_in_top"
    if v > 0:
        return "up"
    if v < 0:
        return "down"
    return "zero"


result = {"spec": {
    "truth": "delta = Nav - veh, pseudobulk per-cell CP10k->log1p->group-mean",
    "pred_vector": "top lists symbol->delta_mean (top_upregulated+top_downregulated)",
    "spearman": "spearmanr(pred_delta, truth_delta) on shared symbols; n reported",
    "aux_senescence_symbols": SENESCENCE,
    "aux_bcl_anchor_symbols": BCL_ANCHOR,
    "note": "只算不判: 阈值/显著性/生物学结论由主会话下达; dq/fisetin 对 navitoclax 特异真值仅作跨药对拍",
}, "versions": {}}

for ver, root in [("old_symbol", OUT), ("v2_ensembl", OUT2)]:
    result["versions"][ver] = {}
    for base, cond, pair in RUNS:
        tag = "%s__%s" % (base, cond)
        path = "%s/pred_%s.json" % (root, tag)
        if not os.path.exists(path):
            print("MISS", ver, tag, flush=True)
            continue
        pmap, summ = pred_delta_map(path)
        tmap = truth[pair]
        common = sorted(set(pmap) & set(tmap))
        rho, n = None, len(common)
        if n >= 3:
            rho = float(stats.spearmanr([pmap[s] for s in common],
                                        [tmap[s] for s in common]).statistic)
        sen = {g: {"delta": pmap.get(g), "sign": sign_of(pmap.get(g))} for g in SENESCENCE}
        bcl = {g: {"delta": pmap.get(g), "sign": sign_of(pmap.get(g))} for g in BCL_ANCHOR}
        rec = {
            "baseline": base, "condition": cond, "truth_pair": pair,
            "truth_is_nav_specific": (cond == "nav"),
            "n_pred_genes": len(pmap), "n_shared": n,
            "spearman_pred_vs_truth": rho,
            "senescence_markers": sen, "bcl2_anchor": bcl,
            "pred_summary": summ,
        }
        result["versions"][ver][tag] = rec
        print("%-11s %-20s rho=%s n=%d  sen=[%s] bcl=[%s]" %
              (ver, tag, round(rho, 3) if rho is not None else None, n,
               ",".join("%s:%s" % (g, sen[g]["sign"][0]) for g in SENESCENCE),
               ",".join("%s:%s" % (g, bcl[g]["sign"][0]) for g in BCL_ANCHOR)),
              flush=True)

outpath = OUT + "/score_senolytic.json"
json.dump(result, open(outpath, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("\nSCORE_DONE ->", outpath, flush=True)
