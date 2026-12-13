# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_WORKSPACE = os.environ.get("VCTB_LOCAL_WORKSPACE", "./local_workspace")

"""IL-27时序臂计分v2: 耐受臂改用本项目三方收敛的髓系清扫程序(面板覆盖好)。
只读归档JSON, 轻计算。输出各时点臂均值+臂差+翻转结构。"""
import io, json, statistics

R = os.path.join(LOCAL_WORKSPACE, "research_work/results/il27_trajectory")
STAT1_ARM = ["CXCL9", "CXCL10", "CXCL11", "GBP1", "IFIT3", "CD74", "HLA-DRA"]
TOL_ARM_V2 = ["F13A1", "CD163", "MERTK", "MARCO", "EDNRB", "HMOX1",
              "IL1R2", "CR1", "AOAH", "CD5L", "MRC1"]
SENTINELS = ["GBP1", "IDO1", "CD274", "CXCL10", "HMOX1", "F13A1", "CD163"]

for name in ["il27", "il27_tgfb1", "il27_rep"]:
    j = json.load(io.open(rf"{R}\{name}.json", encoding="utf-8"))
    dv = j["delta_vs_0h"]
    tps = j["obs_names"]
    # 面板覆盖诊断
    sample = dv[tps[0]]
    s_in = [g for g in STAT1_ARM if g in sample]
    t_in = [g for g in TOL_ARM_V2 if g in sample]
    print(f"\n== {name} ==  STAT1臂 {len(s_in)}/{len(STAT1_ARM)}: {s_in}")
    print(f"   耐受臂v2 {len(t_in)}/{len(TOL_ARM_V2)}: {t_in}")
    print("   时点        STAT1臂均值  耐受臂v2均值   臂差(S-T)  IDO1    GBP1")
    seq = []
    for tp in tps:
        s_mean = statistics.mean(dv[tp][g] for g in s_in)
        t_mean = statistics.mean(dv[tp][g] for g in t_in)
        diff = s_mean - t_mean
        seq.append(diff < 0)
        idv = dv[tp].get("IDO1")
        gbp = dv[tp].get("GBP1")
        print(f"   {tp:>6}   {s_mean:+.3f}      {t_mean:+.3f}      "
              f"{diff:+.3f}   {idv if idv is None else round(idv,2)!s:>6}  "
              f"{gbp if gbp is None else round(gbp,2)!s:>6}")
    flips = [i for i, x in enumerate(seq) if x]
    print(f"   耐受占优时点: {[tps[i] for i in flips] or '无'}")
print("\nARM_V2_DONE")
