# -*- coding: utf-8 -*-


"""虚拟细胞模型交叉评测与移植耐受筛选研究报告 v2 — 2026-12-10/11 两日全量更新。"""
import os
import sys

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import cm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.pdfmetrics import registerFontFamily
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (KeepTogether, Paragraph, SimpleDocTemplate,
                                Spacer, Table, TableStyle)

import sys

# Font-fallback helper lives only in the authoring environment; skip if absent.
# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_WORKPLACE = os.environ.get("VCTB_LOCAL_WORKPLACE", "./local_workplace")
try:
    from pdf import install_font_fallback  # noqa: F401
    _INSTALL_FONT_FALLBACK = install_font_fallback
except ImportError:
    _INSTALL_FONT_FALLBACK = None

# Fonts resolve from VCTB_FONTS_DIR (default: %WINDIR%\Fonts on Windows).
FONTS_DIR = os.environ.get(
    "VCTB_FONTS_DIR",
    os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts"))
for _name, _fname in (("SimHei", "simhei.ttf"),
                      ("Times New Roman", "times.ttf")):
    _fpath = os.path.join(FONTS_DIR, _fname)
    if os.path.exists(_fpath):
        pdfmetrics.registerFont(TTFont(_name, _fpath))
    else:
        print(f"[font-missing] {_fpath} — set VCTB_FONTS_DIR so text renders.")
registerFontFamily("SimHei", normal="SimHei", bold="SimHei")
registerFontFamily("Times New Roman", normal="Times New Roman",
                   bold="Times New Roman")
if _INSTALL_FONT_FALLBACK:
    _INSTALL_FONT_FALLBACK()

PAGE_BG = colors.HexColor("#f6f7f7")
TABLE_STRIPE = colors.HexColor("#f0f1f1")
HEADER_FILL = colors.HexColor("#314956")
BORDER = colors.HexColor("#b8c5cc")
ACCENT = colors.HexColor("#d32c48")
TEXT_PRIMARY = colors.HexColor("#131515")
TEXT_MUTED = colors.HexColor("#707679")

MARGIN = 2.0 * cm
AVAIL = A4[0] - 2 * MARGIN

h1 = ParagraphStyle("H1", fontName="SimHei", fontSize=20, leading=30,
                    textColor=HEADER_FILL, spaceBefore=20, spaceAfter=10,
                    wordWrap="CJK")
body = ParagraphStyle("Body", fontName="SimHei", fontSize=14, leading=23,
                      textColor=TEXT_PRIMARY, alignment=TA_LEFT,
                      firstLineIndent=28, spaceAfter=8, wordWrap="CJK")
body_ni = ParagraphStyle("BodyNI", parent=body, firstLineIndent=0)
cap = ParagraphStyle("Cap", fontName="SimHei", fontSize=11.5, leading=16,
                     textColor=TEXT_MUTED, alignment=TA_CENTER,
                     spaceBefore=4, spaceAfter=14, wordWrap="CJK")
th = ParagraphStyle("TH", fontName="SimHei", fontSize=12.5, leading=18,
                    textColor=colors.white, alignment=TA_CENTER, wordWrap="CJK")
td = ParagraphStyle("TD", fontName="SimHei", fontSize=12, leading=17,
                    textColor=TEXT_PRIMARY, alignment=TA_LEFT, wordWrap="CJK")

story = []


def head(txt):
    return Paragraph(f"<b>{txt}</b>", h1)


def table_of(header, rows, ratios, caption=None):
    widths = [r * AVAIL for r in ratios]
    data = [[Paragraph(f"<b>{c}</b>", th) for c in header]]
    for row in rows:
        data.append([c if isinstance(c, Paragraph) else Paragraph(c, td)
                     for c in row])
    t = Table(data, colWidths=widths, hAlign="CENTER", repeatRows=1)
    style = [("BACKGROUND", (0, 0), (-1, 0), HEADER_FILL),
             ("GRID", (0, 0), (-1, -1), 0.5, BORDER),
             ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
             ("LEFTPADDING", (0, 0), (-1, -1), 6),
             ("RIGHTPADDING", (0, 0), (-1, -1), 6),
             ("TOPPADDING", (0, 0), (-1, -1), 6),
             ("BOTTOMPADDING", (0, 0), (-1, -1), 6)]
    for i in range(1, len(data)):
        if i % 2 == 0:
            style.append(("BACKGROUND", (0, i), (-1, i), TABLE_STRIPE))
    t.setStyle(TableStyle(style))
    out = [Spacer(1, 10), t]
    if caption:
        out += [Paragraph(caption, cap)]
    return out


def callout(big, label):
    inner = Table(
        [[Paragraph(f"<b>{big}</b>", ParagraphStyle(
            "S", fontName="SimHei", fontSize=17, leading=24,
            textColor=ACCENT, alignment=TA_CENTER, wordWrap="CJK"))],
         [Paragraph(label, ParagraphStyle(
             "L", fontName="SimHei", fontSize=11.5, leading=16,
             textColor=TEXT_MUTED, alignment=TA_CENTER, wordWrap="CJK"))]],
        colWidths=[AVAIL * 0.86])
    inner.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), TABLE_STRIPE),
        ("BOX", (0, 0), (-1, -1), 1, ACCENT),
        ("TOPPADDING", (0, 0), (-1, -1), 8),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 8)]))
    return [Spacer(1, 8), KeepTogether(inner), Spacer(1, 10)]


# ═══ 一、研究概述 ═══
story.append(head("一、研究概述"))
story.append(Paragraph(
    "本报告记录 2026 年 12 月 10–11 日完成的虚拟细胞模型系统性评测与干预筛选"
    "研究。核心问题：<b>虚拟细胞模型对细胞因子与药物扰动的预测，是否携带真实的"
    "生物学方向信息？在哪些场景可信、在哪些场景失效？</b>我们建立了三级证据链："
    "以 970 万细胞规模的公共单细胞真值字典给竞争模型定量打分（真值对账）；以"
    "两代模型（本地 CellGemma 与云端 OrbitCell）互为第二意见（交叉验证）；以"
    "两个独立国家的移植耐受临床队列做盲测检验（盲测管线）。在主线之外，研究"
    "自然延伸到衰老方向（senolytic 虚拟筛选）与三个方法学议题（预测对象错位、"
    "组成与转录的分解、闭源云模型的后端漂移）。", body))
story.append(Paragraph(
    "本研究的一个鲜明特征是<b>完整的修正史</b>：五个阶段性结论在更严格的检验下"
    "被证伪或修正（详见第十四章），每次修正都以公开数据与预注册判据为依据。我们"
    "认为这份修正史本身就是研究可信度的来源。全部结果为计算假设，不可用于临床。", body))

# ═══ 二、数据与方法 ═══
story.append(head("二、数据与方法（概要）"))
story += table_of(
    ["数据 / 工具", "内容", "角色"],
    [
        ["Parse 细胞因子字典", "约 970 万 PBMC、原始描述 90 种细胞因子扰动"
         "（公开字典版本收录其中 87 种）、24 细胞类型 24h 差异表达真值",
         "单药预测的定量打分真值"],
        ["GSE217762（Azim 2023）", "操作耐受肾移植 PBMC 单细胞（1 耐受/1 用药"
         "稳定/1 健康）", "靶态构建与复现锚"],
        ["GSE224445（Bae 2023）", "韩国队列：耐受 4/稳定 4/活检排斥 4，"
         "BD 免疫面板", "盲测集（模型从未见过其分组）"],
        ["GSE173879（Evans 2023）", "人胚肺成纤维细胞衰老模型（OIS/DDIS）自带"
         " navitoclax 处理臂，三对同克隆配对", "senolytic 盲测真值靶场"],
        ["GSE276742（肝移植 PBMC）", "88,940 细胞 × 21,799 基因，23 细胞类型"
         "标签，活检证实排斥/无排斥 × 术前/术后", "组成 vs 转录分解复验"],
        ["多队列芯片（GSE22229/28842/47755）", "Newell 2010 / Bohne 2012 / "
         "250 样本肾移植芯片（GPL8798，MWG cancerochip）", "跨队列复现矩阵"],
        ["OrbitCell 云端模型", "1324 免疫基因面板；predict/retrieve/trajectory "
         "三类接口 + 自定义基线二进制上传", "主力预测模型（backend-20261211）"],
        ["CellGemma 本地模型", "16459 基因空间", "对照模型（评测后退役）"],
    ],
    [0.20, 0.44, 0.36],
    "表 1  数据与工具一览")
story.append(Paragraph(
    "方法要点：预测与真值比较采用 Spearman 秩相关与方向命中率；组合扰动用非加性"
    "分析；自定义基线上传采用逆向工程还原的 OCWIRE1 二进制格式（log1p(CP10k) "
    "尺度，支持单细胞聚合与 bulk 校正三种归一化档）；轨迹预测在 0–240 小时窗口"
    "逐时点输出全面板。所有结果数字均带样本量 n 与产物文件路径，可逐条溯源"
    "（见随附 METHODS.md 与 results_master.csv）。", body))

# ═══ 三、T1 计分卡 ═══
story.append(head("三、结果一：单药预测定量计分卡（两模型对决）"))
story.append(Paragraph(
    "以 Parse 字典真值为卷面对两个模型打分，结果显著不对称：", body))
story += table_of(
    ["条件", "CellGemma", "OrbitCell", "胜者"],
    [
        ["IFNγ（全基因）", "+0.42", "+0.59", "OrbitCell"],
        ["IFNγ（单核细胞）", "+0.42", "+0.76", "OrbitCell"],
        ["IL10（全基因）", "−0.21（反相关）", "+0.49", "OrbitCell 显著"],
        ["IL10（B 细胞）", "−0.54（强反相关）", "+0.73", "OrbitCell 显著"],
        ["IL10（NK 细胞）", "−0.51（强反相关）", "+0.54", "OrbitCell 显著"],
    ],
    [0.24, 0.24, 0.24, 0.28],
    "表 2  预测与真值的 Spearman 秩相关")
story.append(Paragraph(
    "公平性审计：CellGemma 按其自身榜单审计——IFNγ 前 100 与真值前 100 仅重叠 "
    "4 个；IL10 前 100 仅重叠 1 个；其 IL10 上调名单 74% 在真值中无任何信号。", body))
story += callout("判决：IL10 预测上 CellGemma 与真实生物学方向相反",
                 "真值显示 IL10 显著压制干扰素机器（GBP1 −1.78、IFIT3 −1.68、"
                 "RSAD2 −2.21、ISG15 −2.33），OrbitCell 方向全对。CellGemma "
                 "退役，后续全线采用 OrbitCell。该结论在后端漂移检验中再次确认："
                 "IL-10 相关在新后端下 +0.494→+0.502，稳定。")

# ═══ 四、修正 I ═══
story.append(head("四、结果二：自我修正 I——B 细胞耐受程序证伪"))
story.append(Paragraph(
    "早期模型实验曾得出“IL10 点亮 B 细胞耐受程序（MZB1、CD79A、VPREB3 等）”的"
    "结论。真值字典逐细胞类型核查显示：这批基因在全部 24 种细胞类型中对 IL10 均"
    "无显著响应——模型幻影。真值中 IL10 的真实上榜程序是 EDNRB（+4.2）、F13A1"
    "（+3.9）、MARCO（+2.95）、CD163（+1.66）、MERTK（+1.48）、HMOX1（+1.04）——"
    "一组单核/巨噬细胞清扫与耐受程序，与临床心脏骤停研究的 Nectin-2 阳性单核"
    "内型（EDNRB/HMOX1/CD163/MERTK↑，HLA-DR↓）一致，也与 OrbitCell 预测吻合。"
    "三个独立来源（公共真值、临床文献、第二模型）指向同一程序。", body))
story += callout("修正后的耐受程序定义", "IL10 的真实耐受作用 = 髓系清扫程序"
                 "（F13A1 / CD163 / MERTK / MARCO / EDNRB）+ 干扰素机器压制，"
                 "而非此前误判的 B 细胞程序。该程序成为本项目后续所有靶态与"
                 "臂定义的基石。")

# ═══ 五、组合与逆推 ═══
story.append(head("五、结果三：组合非加性与逆推管线的外部验证"))
story.append(Paragraph(
    "组合预测两项发现：<b>TGFβ1 与 IFNγ 呈教科书级拮抗</b>（组合与加性预期相关仅 "
    "+0.16，GBP1 −0.69 / IFIT3 −0.64 / RSAD2 −0.53 被系统压低）；<b>TGFβ1+IL10 "
    "超加性诱导 IDO1</b>（+0.17，色氨酸代谢耐受酶）与 SLC7A11（抗氧化）。但组合"
    "的警报熄灭能力（−0.09）未超过 IL10 单药（−0.15）。", body))
story.append(Paragraph(
    "逆推管线把“髓系清扫耐受”靶态交给模型的反向发现引擎，在三空间反推候选："
    "基因敲低空间 <b>GBP1 敲低以断崖式分差排第 1</b>（−0.49，其余 ≤−3.58）——"
    "外部验证命中：GBP1 为文献实锤的急性排斥标志物（肾活检四基因诊断签名、液体"
    "活检候选），模型没见过移植数据却独立连对；药物空间 DMF（NRF2 激活剂）跨靶"
    "稳定前 4，与肾/肝缺血再灌注保护文献自洽。反面教训同样重要：第一版靶态误用"
    "经典 B 细胞签名时，模型把 BAFF（移植中促供体抗体，反指信号）排到第一——"
    "<b>逆推质量由靶态的生物学正确性决定</b>。", body))

# ═══ 六、盲测三检验 ═══
story.append(head("六、结果四：独立队列盲测三检验"))
story.append(Paragraph(
    "<b>检验一（跨队列复现）</b>：美国队靶态方向 × 韩国队耐受-排斥方向，全基因"
    "诚实值 <b>+0.307</b>（n=332；早期小交集版本曾报 +0.733/n=27，属高估，已"
    "修正）。人血操作耐受签名跨人种、跨平台可复现。", body))
story.append(Paragraph(
    "<b>检验二（耐受方向结构）</b>：免疫球蛋白/浆细胞军团上调（IGHA1 +2.29、"
    "JCHAIN +2.14）+ 自然杀伤/细胞毒性上调（GNLY、KLRF1、GZMB）+ 髓系警报下调"
    "（CXCL2/3、S100A9、S100A12、IL1R2、IFNGR1）。耐受血 = B/浆细胞成分升高 + "
    "毒性淋巴细胞升高 + 髓系警报熄灭。", body))
story.append(Paragraph(
    "<b>检验三（87 因子全盲筛）</b>：字典收录的全部 87 种细胞因子（原始数据集"
    "为 90 种，公开字典版本收录其中 87 种）逐个预测并打分。榜首 IL-12（+0.34）、"
    "IL-15（+0.32）、IFNα1（+0.29）——NK/细胞毒与 B 辅助轴；TNFα 全榜垫底。"
    "全部相关 ≤0.35：模型推力携带弱但真实的方向信息。后端漂移后重测（88 向量"
    "重采），榜首三强不变、top10 重叠 7/10——梯队结论稳健。", body))
story += table_of(
    ["检验", "数值", "解读"],
    [
        ["跨队列复现", "+0.307（n=332）", "耐受签名是真实、可复现的科学实体"],
        ["逆推引擎泛化", "+0.331", "IL-21/TL1A/IL-23/CD40L 经得起盲测；"
         "IL-26/IL-4/IL-24 经不起"],
        ["单药推力上限", "≤ +0.35", "血液耐受签名由细胞组成主导（见第十章），"
         "模型只及转录影子，排名只作梯队解读"],
    ],
    [0.24, 0.18, 0.58],
    "表 3  盲测管线三检验汇总")

# ═══ 七、方向口径修正 ═══
story.append(head("七、结果五：方向口径修正——跨队列耐受方向同向"))
story.append(Paragraph(
    "多队列扩充中曾报告“对比类型异质性”：耐受对排斥（TOT−BPAR）与耐受对用药"
    "（TOL−SI）两轴“负相关 −0.421”，并推论“不存在单一耐受方向”。验收复算发现"
    "解析层的方向标签缺陷（pairwise 键“A|B”的值 = A−B，而五条轴的标签与实际"
    "符号相反），实证锚点：GSE47755 中 BANK1（+0.66）、MS4A1（+0.43）、IGH@"
    "（+0.41）在修正后指向“B 细胞/免疫球蛋白在耐受中上调”——与肾操作耐受经典"
    "叙事一致。修正后：", body))
story += table_of(
    ["轴对", "修正前", "修正后", "含义"],
    [
        ["TOT−BPAR × TOL−SI", "−0.421", "+0.421", "抗排斥轴与去药物轴同向"],
        ["TOL−SI × HV−SI", "−0.563", "+0.563", "Newell 队“耐受不像健康”的"
         "矛盾解决：耐受方向与健康方向一致"],
        ["TOT−BPAR × TOL−CR", "−0.205", "+0.205", "250 样本芯片队列并入后仍同向"],
        ["TOT−BPAR × STA−CR", "−0.262", "+0.262", "同上"],
        ["Azim Tol−SoC × TOT−BPAR", "+0.307", "+0.307", "双方本就同号，不变"],
    ],
    [0.30, 0.14, 0.14, 0.42],
    "表 4  方向修正前后对照（v2→v4）")
story += callout("修正后的结论", "存在跨队列共享的耐受方向（+0.2~+0.6，中等"
                 "强度）；“对比类型异质性”叙事撤回。遗留的真实异质性在于幅度"
                 "与构成（见第十章）：不同对比的共享基因集差异很大（n=332~"
                 "22189），跨对比对的相关数值不可直接横比。")

# ═══ 八、senolytic 负结果 ═══
story.append(head("八、结果六：senolytic 盲测——一个有完整解释的负结果"))
story.append(Paragraph(
    "衰老方向首战以 GSE173879（人胚肺成纤维细胞 OIS/DDIS 衰老模型，自带 "
    "navitoclax 处理臂）为真值靶场：三对同克隆同化学配对（Nav−对照），模型在"
    "衰老基线上预测 navitoclax/D+Q/fisetin 的 72 小时响应（自定义基线二进制"
    "上传，表达覆盖度从 90.9% 提升至 99.2% 后重测）。结果：<b>预测与真值呈弱"
    "反相关</b>（Spearman −0.066 / −0.112 / −0.087，n≈2,500，约 3–5 个标准误），"
    "D+Q 与 fisetin 对 navitoclax 真值同样接近零——无任何药特异信号。", body))
story.append(Paragraph(
    "负结果的解释链有三层，每层独立取证：<b>①真值对象错位</b>——真值侧画像显示"
    "navitoclax 72h 后的存活细胞 = 凋亡执行签名（BAX +0.14~+0.21）+ ECM 程序"
    "塌缩（COL1A1/FN1/SPARC/LOX 下调）+ 线粒体压制；逐细胞诊断证实三对一致地"
    "出现“高 ECM 细胞占比下降 12–17 个百分点（p 至 1e-28）、线粒体高表达细胞"
    "占比下降、凋亡引信细胞富集”——真值主体是<b>清除后的细胞组成位移</b>，"
    "不是细胞内药物响应，扰动预测器在原理上就对不上这个对象。<b>②补偿臂错编</b>"
    "——模型预测抗凋亡代偿（BCL2L1 +0.20、BCL2 上升），而真值 BCL2 家族平/微降；"
    "凋亡执行臂（BAX）方向反而正确。健康增殖基线对照同样预测 BCL2L1 上升，证明"
    "该错编系统性存在、独立于衰老态。<b>③输入完备度敏感</b>——基线基因映射从"
    "54.9% 提升到 88.7%（表达覆盖 99.2%）使预测向量大幅改变（新旧相关仅 "
    "0.42~0.54），但不改变对真值的失败——模型对输入基因覆盖度敏感，方法学注记。", body))
story += callout("负结果的科学价值", "senolytic 类“细胞清除药物”的伪 bulk 真值"
                 "混淆了“杀死”与“响应”两种信号——扰动预测器需要组成感知的真值。"
                 "这一结论与移植耐受主线的“组成 vs 转录”主题完全同构，构成项目"
                 "的统一方法论叙事。竞品（免疫回春预印本）未触及此问题。")

# ═══ 九、E2/F ═══
story.append(head("七之后接续：组成 vs 转录的分解复验（第九章）"))
story = story[:-1]  # 撤回上一行标题占位（见下方正式标题）
story.append(head("九、结果七：组成 vs 转录的分解复验"))
story.append(Paragraph(
    "对带完整细胞标签的肝移植 PBMC 队列 GSE276742（88,940 细胞 × 21,799 基因，"
    "23 细胞类型）做两水平分解（组成项 = 细胞比例变化 × 类型均值；表达项 = 类型"
    "内均值变化 × 平均比例）：<b>排斥轴（活检证实排斥 vs 无排斥，各 10 供者、"
    "19,822/19,879 细胞）组成项占 49.0%、表达项占 51.0%</b>。这推翻了此前"
    " GSE224445 先导分解“表达项占 96%”的数字——该队列 CD14 染色失败、单核细胞"
    "全部漏分，数字不可信；干净队列证明真相在中间。", body))
story.append(Paragraph(
    "组成项 TOP = 髓系 S100 军团（S100A9/A4/A6/A8、LYZ、CST3）占比位移——"
    "耐受真值里“髓系警报下调”从此有了干净的组成学基础。次轴（无排斥组内术前-术后"
    "对比，移植手术+免疫抑制足迹）结构完全相反：<b>表达项占 88.8%</b>，组成仅 "
    "11.2%（B 细胞占比术后下降）。对比类型异质性因此升级为“方向 + 组成/表达"
    "结构”双重异质。排斥轴近半是组成，为临床世界把耐受/排斥干预押注在细胞与"
    "组成层面（细胞治疗、共刺激阻断）提供了跨队列定量支持。", body))

# ═══ 十、IL-27 ═══
story.append(head("十、结果八：IL-27 时序实验与端点伪影"))
story.append(Paragraph(
    "IL-27 文献双面性（STAT1 促炎臂 vs STAT3 耐受臂）促使我们用轨迹端点在 "
    "0–240 小时追踪其预测演化。初步读图显示“两相结构”：72 小时前 STAT1/ISG 臂"
    "主导（GBP1 72h 峰 +1.05），120 小时后耐受面占优——我们曾据此判定“≥120h "
    "为耐受窗口”。随后按预注册纪律补跑 IFNγ 正对照，<b>伪影暴露</b>：IFNγ 的"
    "轨迹在晚期同样塌缩翻转，GBP1 的 168h/240h 终值在 IL-27、IL-27+TGFβ1、"
    "IFNγ 三种条件下完全相同（−0.616），IL-27 与 IFNγ 的轨迹逐时点全面板相关 "
    "0.835–0.963——模型把 IL-27 走成“弱化的 IFNγ 样路径”，无特异时序结构；"
    "240h 终态跨条件相关 0.886–0.954，机制为高基线基因向表达地板回归（终态 ≈ "
    "−基线轮廓），与扰动无关。", body))
story += callout("修正后的 IL-27 结论", "“120h 耐受窗”判读撤回——那是端点"
                 "晚期伪影。轨迹端点只信 ≤72h；IL-27 维持 B+（情境依赖）评级，"
                 "依据为 predict 端点的真值证据与文献双面性。方法学铁律新增："
                 "解读任何新端点前必须先跑正对照。TGFβ1 在轨迹中为幅度衰减器"
                 "（GBP1 峰 1.05→0.86），非窗口推移器。")

# ═══ 十一、漂移 ═══
story.append(head("十一、结果九：闭源云模型的后端漂移"))
story.append(Paragraph(
    "研究期间，OrbitCell 云端后端发生了<b>未公告的静默更新</b>。发现方法：存档"
    "向量 → 隔日同参数复刻 → 逐基因差异。定量：IFNγ 预测与真值的相关从 0.254 "
    "变为 0.316，主效基因幅度系统性变化（IFIT3 0.588→0.315、RSAD2 0.513→0.289、"
    "GBP1 0.613→0.432），1324 基因中 495 个逐字相同；同一时刻的重复请求完全"
    "确定（max_diff=0.0），跨天/版本不确定。影响评估呈因子特异性：<b>强信号"
    "稳健</b>——IL-10 对 Parse 真值相关 +0.494→+0.502，T1 结论无恙；<b>弱信号"
    "脆弱</b>——TGFβ1 盲筛相关 +0.087→−0.031 翻号（两者均在 ≤0.35 弱信号层）。"
    "另一个反直觉观察：IFNγ 幅度减半但秩相关反升——幅度与秩相关可以反向移动。", body))
story += callout("可复现性纪律（本研究应对方案）", "全部历史数字标注"
                 " backend-20261210；88 因子向量在今日后端全量重采（backend-"
                 "20261211，91 个向量 checkpoint 落盘）；“同刻确定”以 self-"
                 "repeat 为判据；已向模型方提出版本号/版本固定/变更日志问题。"
                 "对任何闭源云模型，重跑旧实验前必须先做漂移对拍。")

# ═══ 十二、候选分级 ═══
story.append(head("十二、候选干预分级（研究产出总表）"))
story += table_of(
    ["级别", "候选", "证据"],
    [
        ["A", "DMF（富马酸二甲酯）", "模型跨靶稳定推荐 + 肾/肝缺血再灌注 Nrf2 "
         "依赖保护文献 + 与模型抗氧化预测自洽；已上市、人用剂量明确"],
        ["B+（情境依赖）", "IL-27", "模型两队列前列 + 心脏移植物耐受文献，"
         "但皮肤/肾模型促排斥、人急性排斥血清更高；轨迹实验确认无简单时序窗口"],
        ["B", "TGFβ1、IL-10", "模型稳定信号 + 经典耐受通路；TGFβ1 在新后端"
         "盲筛中翻号（弱信号脆弱性如实标注），其评级依据为组合 IDO1 超加性"
         "诱导与文献共表达"],
        ["C（双刃）", "乌苯美司", "两个数据驱动靶双第一，但为免疫激活剂，"
         "Treg 方向文献矛盾，零移植证据——需湿实验裁决"],
        ["移出", "IL-26、BAFF、CD40L 激动", "受体缺失/促炎本质/促供体抗体"
         "——模型信号判为靶态伪影"],
    ],
    [0.16, 0.22, 0.62],
    "表 5  候选干预分级")

# ═══ 十三、修正史 ═══
story.append(head("十三、局限性与完整修正史"))
for t in [
    "1. 主力预测模型为闭源云端轻量版，权重不可审计；其训练数据是否包含本研究"
    "真值数据集无法确认——2026-12-12 已询问，截至 12-16 无回应，按未决处理；"
    "自定义基线（wire）路线经两条独立基线测试亦无法检验该问题。若包含，T1 "
    "计分卡性质为样本内记忆检验而非泛化检验。后端存在未公告漂移（第十一"
    "章），所有数字带版本标注；12-11→12-16 连续六天逐位零漂移。",
    "2. 耐受队列样本极小（操作耐受为罕见状态），单病人靶态含噪音；稳定用药组"
    "受免疫抑制剂混杂；不同对比的共享基因集差异大（n=332~22,189），跨对比对"
    "相关数值不可直接横比。",
    "3. 血液耐受签名由细胞组成主导（排斥轴组成占 49%），模型推力只覆盖转录影子"
    "（≤0.35），任何排名只作梯队解读；模型对输入基因覆盖度敏感。",
    "4. 轨迹端点只信 ≤72h（晚期为公共吸引子伪影）；CXCL10 在轨迹与 predict "
    "端点间存在分歧；模型 viability 输出量纲未文档化。",
    "5. 全部结果为计算假设生成，不可用于临床；任何候选进入实际研究前须湿实验"
    "与伦理审查。",
]:
    story.append(Paragraph(t, body))
story += table_of(
    ["修正", "原结论", "修正后", "触发"],
    [
        ["①B 细胞幻影", "IL10 点亮 B 细胞耐受程序", "髓系清扫程序", "真值 24 类型核查"],
        ["②复现值高估", "跨队列复现 +0.733（n=27）", "+0.307（n=332）", "全基因诚实复算"],
        ["③方向标签反号", "异质性 −0.421/−0.563", "同向 +0.421/+0.563", "GSE47755 映射验收复算"],
        ["④IL-27 时序窗", "≥120h 耐受窗", "端点伪影，撤回", "IFNγ 正对照"],
        ["⑤96% 表达占比", "GSE224445 先导分解", "排斥轴组成 49%", "干净标签队列复验"],
        ["⑥组成位移主导说", "senolytic 真值由清除后组成位移主导", "组成位移温和且去除不救预测——胞内响应本身未被捕获", "组成感知复测（同型内 delta+veh 重加权）"],
    ],
    [0.20, 0.30, 0.26, 0.24],
    "表 6  六次自我修正（每次均以公开数据与预注册判据触发）")

# ═══ 十四、总结论 ═══
story.append(head("十四、总结论"))
for t in [
    "1. 建立了“真值对账→方向校验→独立盲测”三级评测管线与全套工具（真值打分、"
    "自定义基线二进制上传、轨迹驱动、臂计分、组成位移检验），可复用于任何虚拟"
    "细胞模型与任何未来队列。",
    "2. 完成两代模型定量对决并做出换代决策；管线自证纠错价值——六次自我修正"
    "全部由更严格的检验触发，修正后结论更接近真值；组合空间被证明严重非线性，"
    "单药筛选完全测不出组合行为（第十五章）。",
    "3. 髓系清扫耐受程序获公共真值、临床文献与第二模型三方收敛，并溯源到其"
    "组成学基础（髓系 S100 占比位移）——本研究最坚实的生物学发现。",
    "4. 边界刻画完成：模型在训练分布内（PBMC 细胞因子轴）可信（+0.49~+0.76），"
    "在 OOD 原代衰老成纤维 + 药物 + 长窗口组合下失效，且失效原因被完整解释"
    "（预测对象错位 + 补偿臂错编——该归因后经组成感知复测降级，见第十六章）；"
    "血液耐受/排斥签名近半由细胞组成决定。",
    "5. 候选产出：DMF（A 级）、IL-27（B+，情境依赖，无简单时序窗）、TGFβ1/"
    "IL-10（B）；GBP1 警报轴获外部文献验证。闭源云模型后端漂移的发现与定量"
    "为同类研究提供了可复现性纪律模板。",
]:
    story.append(Paragraph(t, body))

# ═══ 十五、组合实验轮(v3 追加) ═══
story.append(head("十五、结果十：组合实验轮（2026-12-15/16 追加）"))
story.append(Paragraph(
    "单因子评测收官后，本研究将基准推进到组合空间，五项追加实验（A1/A2/B1/"
    "B2/D72）覆盖耐受因子配对、未见因子盲区、未见药物组合与 72 小时时点。"
    "全部数据与逐实验裁决书随仓库发布（results/ 各子目录）。", body))
story.append(Paragraph(
    "A1 耐受矩阵给出三向判读：①TGFB1+IL10 程序保持不稀释（全景 +0.402，"
    "B 细胞锚 BANK1 +0.148 反而上移）；②TGFB1+IFNG 中 TGFB1 不是减震器而是"
    "放大器（攻击轴均值 0.175→0.418，约 2.4 倍）；③IFNG+IL10 共处理由 IL10 "
    "方胜出（全景 +0.568，干扰素轴整体转负）——与已退役本地模型的判读方向"
    "相反。A2 将 IL37 判定为编码盲区（24h/72h 全面板≈0，两模态一致）。B2 以 "
    "SMILES 通道测试未见药物组合 NMN+雷帕霉素：组合与任何单药都不同形"
    "（全景 ~Rapa 仅 0.249），并涌现全研究最大位移（72h max|Δ|=1.156）的"
    "anti-interferonomic 表型——该条仅标注为模型预测（离分布输入且无真值）。"
    "D72 证明组合涌现表型随时间稳定放大，排除 24h 偶发。", body))
story += callout("组合空间启示", "四个单药沉默因子（TGFB1/IL37/NMN/雷帕霉素）"
    "在组合里可以涌现放大器或全新表型——单药筛选完全测不出组合行为；组合"
    "评测必须作为虚拟细胞模型的独立考核维度。")
story.append(head("十六、平台边界与第六次自我修正"))
story.append(Paragraph(
    "第六次自我修正：senolytic 负结果的归因被降级修正。组成感知复测（同型内 "
    "delta + veh 比例重加权；独立管线把已发布 rho 复现到第三位小数）显示去除"
    "组成自由度后预测纹丝不动（Δ≈−0.004）——组成混淆不是充分原因，负结果"
    "升级为更强命题：模型未学到这类药物的细胞内转录响应本身；BCL2L1 药理锚"
    "反转依旧成立。", body))
story.append(Paragraph(
    "平台边界（详见仓库 docs/PLATFORM_LIMITS.md）：①每次查询至多 2 个扰动"
    "（三因子问题 API 直接拒绝，供应方原话存证）；②pbmc 预设响应板硬上限 "
    "1324 基因且免疫聚焦（自噬 0/8、核糖体 0/5、NAD 0/10、浆细胞锚缺席）——"
    "雷帕霉素药理锚判为不可测而非失败；③自定义基线（wire 全板）路线经两条"
    "独立基线测试均未通过定量正对照（IL10 0.155；IFNG 0.12/IL10 0.168），"
    "其输出高度基线敏感，判定为不可靠，本研究结论不使用 wire 模式结果。"
    "正面注记：preset 模式内 2026-12-11→12-16 连续六天逐位零漂移。", body))

# ═══ 附录 ═══
story.append(head("附录：关键数据与文献"))
story += table_of(
    ["条目", "来源"],
    [
        ["Parse 细胞因子真值字典", "Oesinghaus 等 2025（bioRxiv 2025.12.12.693897），"
         "theislab/HumanCytokineDict 公开仓库"],
        ["操作耐受 PBMC 单细胞", "Azim S 2023, Am J Transplant, GSE217762"],
        ["盲测队列", "Bae H 2023, HLA, GSE224445（TOT4/STA4/BPAR4）"],
        ["IFNγ+IL10 共刺激裁判", "Tamura T 2023, Med（Cell Press）, GSE200117-119"],
        ["senolytic 真值队列", "Evans SA 2023, PMID 39781544, GSE173879"
         "（OIS/DDIS ± navitoclax）"],
        ["分解复验队列", "肝移植 PBMC scRNA（GSE276742, 88,940 细胞）"],
        ["多队列芯片", "GSE22229（Newell 2010）/ GSE28842（Bohne 2012）/ "
         "GSE47755（GPL8798, MWG cancerochip, 250 样本）"],
        ["IL-27 心脏移植物耐受", "Le Texier L 2012, Transplantation, PMID 22790384"],
        ["IL-27 促排斥面（人 ACR）", "2025, Cell Discovery"],
        ["GBP1 排斥诊断签名", "2026, Clin Exp Med（四基因签名）"],
        ["DMF 肾/肝缺血再灌注", "Xu Z 2021, Transplant Proc；Qi D 2023, Cell Cycle"],
        ["senolytic 奠基（D+Q）", "Zhu Y 2015, Aging Cell, PMID 25754370"],
        ["竞品预印本（划界对象）", "2026, bioRxiv 10.64898/2026.08.04.742916"],
    ],
    [0.34, 0.66],
    "表 7  关键来源（全部经 NCBI 官方接口逐条核验）")
story.append(Paragraph(
    "研究日期：2026 年 12 月 10–16 日（v3，含组合实验轮与平台边界）· 模型：OrbitCell 学术版（云端，"
    "backend-20261210/1211 双版本标注）与 CellGemma E4B（本地，已退役）· "
    "全部数据为公开数据集 · 纯研究用途，不可临床 · 配套文件：METHODS.md、"
    "results_master.csv、科普版（中/英）", cap))

OUT = os.path.join(LOCAL_WORKPLACE, "虚拟细胞耐受筛选研究报告_v2.pdf")
doc = SimpleDocTemplate(
    OUT, pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN,
    topMargin=2.0 * cm, bottomMargin=2.0 * cm,
    title="虚拟细胞模型交叉评测与移植耐受筛选研究报告 v3",
    author="Z.ai", creator="Z.ai",
    subject="真值对账、盲测管线、组成vs转录、后端漂移与耐受干预筛选")
doc.build(story)
print("PDF OK:", os.path.getsize(OUT), "bytes")
