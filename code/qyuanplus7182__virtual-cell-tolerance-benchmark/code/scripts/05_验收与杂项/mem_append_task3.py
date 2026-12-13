# -*- coding: utf-8 -*-
"""向项目memory追加第三单验收段落。"""
import io
import os

P = os.path.join(os.environ.get("VCTB_LOCAL_USERHOME",
                 os.path.expanduser("~")),
                 ".zcode/cli/memories/projects/"
                 "zai-workplace-1-981afdbb629582ee/memory/"
                 "cellgemma-life-sci-project.md")
d = io.open(P, encoding="utf-8").read()
anchor = "IL-27双面性/TGFB1稳/DMF A级/乌苯美司双刃)。"
para = (
    "\n\n**📋副agent第三单已验收+划界对拍全过(12-10深夜, 20/20 PMID+14/14 GEO"
    "+17/17 NCT真; 划界7细节点拉原文逐一对拍吻合)**: "
    "**竞品=广州国家实验室+西湖(Luyi Tian组, RVQ-Alpha作者)**, "
    "框架=PACE(10方向性细胞类型分辨免疫衰老模块4降6升, Wang/AIDA/OneK1K三队"
    "n=1550发现+434老者OOD, Aging Index r≈0.40胜5个aging clock)"
    "+CellQ(RVQ 8-token压缩单细胞→对齐**Qwen3-4B-Thinking-2507**词表, "
    ">10⁸细胞105 shards预训练, Tahoe-100M两split SOTA)"
    "+Analyzer-Planner-Auditor自审计(110化合物湿实验→发现aged-down模块远比"
    "aged-up可逆→评分从等权均值改**min(D⁺,U⁺)平衡约束最小值**, "
    "13化合物T细胞独立验证泛化成功); 湿实验=STEMCELL冻存PBMC 3供者4天, "
    "**不是衰老诱导模型**。**我们的三大空白确认(重叠约1/4)**: "
    "①无衰老细胞基线(普通PBMC非OIS/RS/p16⁺模型) "
    "②无senolytic分诊(只点名metformin/rapamycin均senomorphic; "
    "110名单在Supp未公开) ③无独立衰老转录组真值对账(有OOD队列+湿实验"
    "但没用OIS/IR scRNA真值); 另外发现引擎单模型(多模型只是benchmark对照"
    "非交叉共识)+RVQ 8-token丢细粒度+只做免疫衰老一个表型。"
    "**衰老方向原料(T3弹药)**: 14个衰老数据集(人12+鼠2: GSE173879 "
    "OIS/RS/DDIS±navitoclax臂!/GSE63577五细胞系48样本/GSE292762原发+继发"
    "衰老肾上皮/GSE139563旁分泌/GSE246425软骨OA/鼠GSE297990 p16清除GCV)"
    "——**GSE173879自带navitoclax处理臂=现成的虚拟细胞senolytic响应真值靶场**; "
    "senolytic证据表=D+Q(SCAP网络Zhu2015+软骨RNA-seq2024+NHP)/"
    "Navitoclax(BCL-xL血小板毒→PROTAC PZ15227解法)/"
    "Fisetin(老年鼠骨骼肌bulk+主动脉scRNA EndoSen模块2025)/"
    "雷帕霉素(IL1A翻译抑制=senomorphic非senolytic)/NMN与二甲双胍="
    "**均非senolytic**(诚实标注); NCT齐; 猛料=**TAME试验找不到可访问注册记录**"
    "(第三方核查称从未入组)。文件在D盘委外夹共5份, 三单零编造; "
    "核验脚本verify_deputy4.py。**用户指示: 报告等用户叫了再做**。")
assert anchor in d, "anchor missing"
d = d.replace(anchor, anchor + para, 1)
io.open(P, "w", encoding="utf-8").write(d)
print("memory appended ok, new size:", len(d))
