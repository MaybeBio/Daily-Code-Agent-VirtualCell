# -*- coding: utf-8 -*-


r"""
score_il27_trajectory.py — IL-27 时序窗计分(2026-12-11) · 只算不判
================================================================
输入: results\il27_trajectory\{il27, il27_tgfb1, il27_rep}.json
      (oc_trajectory.py 产出, delta_vs_0h 已算好 = 该时点行 − 0h 行)
输出: results\il27_trajectory\score_il27.json

口径(照主会话工单, 阈值/窗口判定/生物学定性归主会话):
  1) 每时点 delta = delta_vs_0h[t] (原档已给, 本脚本不再重算)
  2) 臂均值(逐时点): 只取面板内基因, 报每臂实际入算基因数
       STAT1/ISG = {CXCL9,CXCL10,CXCL11,GBP1,GBP5,IRF1,IFIT3,MX1,STAT1,CD74,HLA-DRA}
       TOL/STAT3 = {IL10,SOCS3,CD274,IL21,LAG3,MAF,FCGR2B}
  3) 翻转点 = 第一个 "TOL 臂均值 > STAT1 臂均值" 的时点(三发各报; 无则"未翻转")
  4) 哨兵表: GBP1/CXCL10/IDO1/CD274/HMOX1 (+IL10/SOCS3 若在面板) 逐时点 delta
  5) 确定性: il27 vs il27_rep 逐时点全面板 Spearman(1324 基因); 0h 为常向量报 null
  6) 双药 vs 单药: il27_tgfb1 vs il27 逐时点全面板 Spearman; 附 pooled(全时点拼接)
  环境: Python3.14(scipy 1.18); 无 API, 纯本地读取。
"""
import io
import json
import os

from scipy.stats import spearmanr

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_WORKSPACE = os.environ.get("VCTB_LOCAL_WORKSPACE", "./local_workspace")
RES = os.path.join(LOCAL_WORKSPACE, "research_work/results/il27_trajectory")
OUT = os.path.join(RES, "score_il27.json")

STAT1_ARM = ["CXCL9", "CXCL10", "CXCL11", "GBP1", "GBP5", "IRF1",
             "IFIT3", "MX1", "STAT1", "CD74", "HLA-DRA"]
TOL_ARM = ["IL10", "SOCS3", "CD274", "IL21", "LAG3", "MAF", "FCGR2B"]
SENTINELS = ["GBP1", "CXCL10", "IDO1", "CD274", "HMOX1", "IL10", "SOCS3"]


def load(name):
    p = os.path.join(RES, name + ".json")
    return json.load(io.open(p, encoding="utf-8"))


def arm_mean(delta_tp, arm):
    """delta_tp: {symbol: delta}; 只取面板内基因。返回 (均值 or None, [入算基因])。"""
    vals = [(g, delta_tp[g]) for g in arm if g in delta_tp and delta_tp[g] is not None]
    if not vals:
        return None, []
    return sum(v for _, v in vals) / len(vals), [g for g, _ in vals]


def score_one(name):
    d = load(name)
    tps = d["obs_names"]
    dvs = d["delta_vs_0h"]
    genes = list(next(iter(dvs.values())).keys())

    stat1_used = [g for g in STAT1_ARM if g in genes]
    tol_used = [g for g in TOL_ARM if g in genes]

    arm_means = {}
    for tp in tps:
        s1, s1g = arm_mean(dvs[tp], STAT1_ARM)
        tl, tlg = arm_mean(dvs[tp], TOL_ARM)
        arm_means[tp] = {
            "STAT1_mean": s1, "TOL_mean": tl,
            "STAT1_n": len(s1g), "TOL_n": len(tlg),
            "STAT1_genes": s1g, "TOL_genes": tlg,
            "TOL_gt_STAT1": (tl is not None and s1 is not None and tl > s1),
        }

    # 翻转点: 第一个 TOL 均值 > STAT1 均值(跳过 0h 常向量无意义但仍按定义扫描)
    flip = None
    for tp in tps:
        if arm_means[tp]["TOL_gt_STAT1"]:
            flip = tp
            break

    sentinel = {}
    for g in SENTINELS:
        if g in genes:
            sentinel[g] = {tp: dvs[tp][g] for tp in tps}

    return {
        "n_tp": d["n_tp"], "n_genes": d["n_genes"], "tps": tps,
        "actions": d["actions"], "preset": d["preset"],
        "arm_coverage": {
            "STAT1_arm_size": len(STAT1_ARM), "STAT1_in_panel": len(stat1_used),
            "STAT1_genes_used": stat1_used,
            "STAT1_missing": [g for g in STAT1_ARM if g not in genes],
            "TOL_arm_size": len(TOL_ARM), "TOL_in_panel": len(tol_used),
            "TOL_genes_used": tol_used,
            "TOL_missing": [g for g in TOL_ARM if g not in genes],
        },
        "arm_mean_by_tp": arm_means,
        "flip_point": flip if flip is not None else "未翻转",
        "sentinel_delta_by_tp": sentinel,
    }


def full_panel_rho(a, b):
    """逐时点全面板 Spearman + pooled(所有时点按 (tp,symbol) 拼接)。
    0h/常向量 -> rho=None 并标注 reason。"""
    da, db = a["delta_vs_0h"], b["delta_vs_0h"]
    tps = a["obs_names"]
    genes = list(next(iter(da.values())).keys())
    by_tp = {}
    pooled_a, pooled_b = [], []
    for tp in tps:
        va = [da[tp][g] for g in genes]
        vb = [db[tp][g] for g in genes]
        pooled_a.extend(va)
        pooled_b.extend(vb)
        if len(set(va)) < 2 or len(set(vb)) < 2:
            by_tp[tp] = {"rho": None, "n": len(genes), "reason": "constant vector"}
        else:
            rho = spearmanr(va, vb).statistic
            by_tp[tp] = {"rho": round(float(rho), 6), "n": len(genes)}
    pooled_rho = spearmanr(pooled_a, pooled_b).statistic
    return {"by_tp": by_tp, "pooled_rho": round(float(pooled_rho), 6),
            "pooled_n": len(pooled_a)}


def main():
    runs = {n: score_one(n) for n in ("il27", "il27_tgfb1", "il27_rep")}
    a, b, c = load("il27"), load("il27_tgfb1"), load("il27_rep")

    # 确定性: il27 vs il27_rep 逐时点 delta 是否逐字相等
    identical = {}
    for tp in a["obs_names"]:
        ga, gc = a["delta_vs_0h"][tp], c["delta_vs_0h"][tp]
        diffs = [(g, ga[g], gc[g]) for g in ga
                 if abs(ga[g] - gc[g]) > 1e-12]
        identical[tp] = {"n_mismatch": len(diffs),
                         "max_abs_diff": max((abs(x - y) for _, x, y in diffs), default=0.0)}

    rec = {
        "spec": {
            "preset": "pbmc (训练分布内)",
            "hours": a["hours"],
            "delta": "delta_vs_0h from oc_trajectory.py (该时点−0h)",
            "STAT1_arm": STAT1_ARM, "TOL_arm": TOL_ARM,
            "arm_rule": "只对面板内基因取均值; 报每臂实际入算基因数",
            "flip_rule": "第一个 TOL_mean > STAT1_mean 的时点",
            "sentinel": SENTINELS,
            "note": "只算不判; 窗口判定/阈值/生物学定性归主会话",
        },
        "runs": runs,
        "determinism_il27_vs_rep": {
            "exact_delta_equality": identical,
            "spearman_full_panel": full_panel_rho(a, c),
        },
        "double_vs_single_il27tgfb1_vs_il27": {
            "spearman_full_panel": full_panel_rho(b, a),
        },
    }
    io.open(OUT, "w", encoding="utf-8").write(
        json.dumps(rec, ensure_ascii=False, indent=1))
    print("WROTE", OUT)

    # 控制台摘要
    print("\n=== 臂覆盖 ===")
    for n in runs:
        cv = runs[n]["arm_coverage"]
        print(f"{n}: STAT1 {cv['STAT1_in_panel']}/{cv['STAT1_arm_size']} "
              f"{cv['STAT1_genes_used']}; TOL {cv['TOL_in_panel']}/{cv['TOL_arm_size']} "
              f"{cv['TOL_genes_used']}")
    print("\n=== 臂均值逐时点 (STAT1 / TOL) + 翻转点 ===")
    for n in runs:
        r = runs[n]
        print(f"-- {n}: flip={r['flip_point']}")
        for tp in r["tps"]:
            am = r["arm_mean_by_tp"][tp]
            s1 = f"{am['STAT1_mean']:+.4f}" if am["STAT1_mean"] is not None else "None"
            tl = f"{am['TOL_mean']:+.4f}" if am["TOL_mean"] is not None else "None"
            print(f"   {tp:>6s}: STAT1={s1}  TOL={tl}  TOL>STAT1={am['TOL_gt_STAT1']}")
    print("\n=== 确定性 il27 vs rep ===")
    de = rec["determinism_il27_vs_rep"]
    print("max mismatches per tp:", {k: v["n_mismatch"] for k, v in de["exact_delta_equality"].items()})
    print("spearman by_tp:", {k: v["rho"] for k, v in de["spearman_full_panel"]["by_tp"].items()},
          "pooled:", de["spearman_full_panel"]["pooled_rho"])
    print("\n=== 双药 vs 单药 spearman ===")
    sp = rec["double_vs_single_il27tgfb1_vs_il27"]["spearman_full_panel"]
    print("by_tp:", {k: v["rho"] for k, v in sp["by_tp"].items()}, "pooled:", sp["pooled_rho"])


if __name__ == "__main__":
    main()
