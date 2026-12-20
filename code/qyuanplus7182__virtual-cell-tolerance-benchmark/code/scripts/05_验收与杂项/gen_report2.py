# -*- coding: utf-8 -*-


"""虚拟细胞模型交叉评测与移植耐受筛选研究报告 — ReportLab 生成脚本。"""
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
                    textColor=colors.white, alignment=TA_CENTER,
                    wordWrap="CJK")
td = ParagraphStyle("TD", fontName="SimHei", fontSize=12, leading=17,
                    textColor=TEXT_PRIMARY, alignment=TA_LEFT,
                    wordWrap="CJK")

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
    "本报告记录 2026 年 12 月 10 日完成的虚拟细胞模型系统性交叉评测与移植耐受"
    "干预筛选研究。研究回答一个核心问题：<b>虚拟细胞模型对细胞因子扰动的预测，"
    "是否携带真实的免疫耐受方向信息？</b>为回答该问题，我们建立了三级证据链："
    "以 970 万细胞规模的公共单细胞真值字典给两个竞争模型定量打分（真值对账）；"
    "以两代模型（本地 CellGemma 与云端 OrbitCell）互为第二意见（交叉验证）；"
    "以两个独立国家的移植耐受临床队列做盲测检验（盲测管线）。", body))
story.append(Paragraph(
    "研究对象为人外周血单个核细胞（PBMC）在细胞因子扰动下的转录响应，聚焦器官"
    "移植免疫耐受方向：操作耐受（停药后移植物长期稳定的罕见状态）样信号与急性"
    "排斥样信号的分子对决。全部结果为计算假设，不可用于临床。", body))

# ═══ 二、数据与方法 ═══
story.append(head("二、数据与方法（概要）"))
story += table_of(
    ["数据 / 工具", "内容", "在本研究中的角色"],
    [
        ["Parse 细胞因子字典", "约 970 万 PBMC、原始描述 90 种细胞因子扰动"
         "（本研究使用的公开字典版本收录其中 87 种）、24 种细胞类型的"
         "差异表达真值（24 小时扰动）", "单药预测的定量打分真值"],
        ["GSE217762（Azim 2023）", "操作耐受肾移植受者 PBMC 单细胞"
         "（耐受 9746 细胞 / 用药稳定 5118 / 健康 9242）", "靶态构建"],
        ["GSE224445（Bae 2023）", "韩国队列：操作耐受 4 人 / 稳定用药 4 人 / "
         "活检证实排斥 4 人，免疫靶面板", "盲测集（模型从未见过其分组）"],
        ["Tamura 2023（Cell 子刊 Med）", "健康人 PBMC 的 IFNγ+IL10 共刺激实验"
         "（NECTIN2 读出）", "组合预测的文献裁判"],
        ["OrbitCell 云端模型", "1324 免疫基因面板，预测/反推/时序三类接口",
         "主力预测模型（经真值计分卡验证后启用）"],
        ["CellGemma 本地模型", "16459 基因空间", "对照模型（评测后退役）"],
    ],
    [0.20, 0.44, 0.36],
    "表 1  数据与工具一览")
story.append(Paragraph(
    "方法要点：模型预测与真值的比较采用 Spearman 秩相关（不依赖数值尺度）、"
    "方向命中率（预测涨跌与真值涨跌的一致比例）、以及经典免疫程序基因集的"
    "富集计分；组合扰动采用非加性分析（组合预测减去两单药之和得交互项）。"
    "单核细胞分辨靶态按经典标志基因（CD14/LYZ/S100A8 阳性，T/B/NK 标志阴性）"
    "从单细胞数据中圈选。", body))

# ═══ 三、结果一：单药定量计分卡 ═══
story.append(head("三、结果一：单药预测定量计分卡（两模型对决）"))
story.append(Paragraph(
    "以 Parse 字典真值为卷面，对两个模型在 IFNγ 与 IL10 两种细胞因子上的全基因"
    "预测分别打分。结果出现显著不对称。", body))
story += table_of(
    ["条件", "CellGemma 相关系数", "OrbitCell 相关系数", "胜者"],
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
    "为公平起见，另对 CellGemma 做了按其自身输出榜单的审计（只统计它明确预测"
    "上调的基因）：IFNγ 榜单前 100 名与真值前 100 名仅重叠 4 个；IL10 榜单前 "
    "100 名仅重叠 1 个；其 IL10 上调名单中 74% 的基因在真值里没有任何显著响应"
    "信号。", body))
story += callout("判决：IL10 预测上，CellGemma 与真实生物学方向相反",
                 "真值显示 IL10 显著压制干扰素机器（GBP1 −1.78、IFIT3 −1.68、"
                 "RSAD2 −2.21、ISG15 −2.33），OrbitCell 方向全对；CellGemma "
                 "预测这些基因不变甚至上调，与真值相反。据此，CellGemma 退役，"
                 "后续研究全线采用 OrbitCell。")

# ═══ 四、结果二：B 细胞耐受程序证伪 ═══
story.append(head("四、结果二：一次重要的自我修正——B 细胞耐受程序证伪"))
story.append(Paragraph(
    "此前模型实验曾得出“IL10 点亮 B 细胞耐受程序（MZB1、CD79A、VPREB3 等）”"
    "的结论。本轮以真值字典逐细胞类型核查：这七个核心基因在全部 24 种细胞类型"
    "中对 IL10 均无显著响应，属于模型幻影。由此，先前“IL10 耐受程序”与“IFNG "
    "压制 IL10”两条推论一并冻结。", body))
story.append(Paragraph(
    "真值中 IL10 的真实上榜程序是：EDNRB（+4.2）、F13A1（+3.9）、MARCO（+2.95）、"
    "CD163（+1.66）、MERTK（+1.48）、HMOX1（+1.04）——一组单核/巨噬细胞清扫与"
    "耐受程序。它与临床心脏骤停研究中真实存在的 Nectin-2 阳性单核细胞内型"
    "（EDNRB、HMOX1、CD163、MERTK 上调，HLA-DR 下调）高度一致，也与 OrbitCell "
    "的预测（F13A1 第 3 名、CD163 第 7 名）吻合。三个独立来源（公共真值、临床"
    "文献、第二个模型）指向同一程序。", body))
story += callout("修正后的耐受程序定义", "IL10 的真实耐受作用 = 髓系清扫程序"
                 "（F13A1 / CD163 / MERTK / MARCO / EDNRB）+ 干扰素机器压制，"
                 "而非此前误判的 B 细胞程序")

# ═══ 五、结果三：组合非加性 ═══
story.append(head("五、结果三：组合扰动的非加性效应"))
story.append(Paragraph(
    "在 OrbitCell 上完成 TGFβ1、IL10、IFNγ 及其两两组合的全面板预测。两项发现：", body))
story.append(Paragraph(
    "其一，<b>TGFβ1 与 IFNγ 组合呈教科书级拮抗</b>：组合预测与加性预期的相关性"
    "仅 +0.16，GBP1（−0.69）、IFIT3（−0.64）、RSAD2（−0.53）等干扰素执行基因"
    "被系统性压到加性预期之下——TGFβ 信号压制干扰素机器，与经典免疫学一致。", body))
story.append(Paragraph(
    "其二，<b>TGFβ1+IL10 组合超加性诱导 IDO1</b>（+0.17，色氨酸代谢耐受酶，"
    "移植耐受领域的经典保护分子）与 SLC7A11（抗氧化程序）。但组合的警报熄灭"
    "能力（−0.09）并未超过 IL10 单药（−0.15）——IL10 单药仍是预测中最强的"
    "排斥警报熄灭器。", body))

# ═══ 六、结果四：逆推管线与 GBP1 ═══
story.append(head("六、结果四：移植耐受逆推管线与 GBP1 的外部验证"))
story.append(Paragraph(
    "将“髓系清扫耐受”靶态（F13A1/CD163/MERTK/MARCO/HMOX1 上调 + CXCL9/10/11/"
    "GBP1 下调 + 调节性 B/T 臂）交给模型的反向发现引擎，在细胞因子（91 种）、"
    "药物（392 种）与基因敲低（19021 个）三个空间中反推“谁能把 PBMC 推向该"
    "耐受态”。", body))
story += table_of(
    ["空间", "模型推荐", "现实对照"],
    [
        ["细胞因子", "IL-10 第 1；TGFβ1 第二梯队", "IL-10/TGFβ 为经典耐受信号，"
         "但临床给药型疗法均未成功"],
        ["基因敲低", "GBP1 敲低以断崖式分差排第 1（−0.49，其余≤−3.58）",
         "GBP1 为文献实锤的急性排斥标志物（肾活检诊断签名、液体活检候选）"],
        ["药物", "DMF（NRF2 激活剂）跨靶稳定前 4", "DMF 在肾/肝缺血再灌注模型"
         "有 Nrf2 依赖保护；恰与模型自预测的 SLC7A11/HMOX1 抗氧化程序自洽"],
    ],
    [0.16, 0.42, 0.42],
    "表 3  逆推推荐与现实的对照")
story.append(Paragraph(
    "靶态设计本身是最大变量：第一版采用经典 B 细胞操作耐受签名时，模型把 BAFF"
    "（移植中促进供体抗体、属反指信号）排到第一——靶态定义错误时模型忠实放大"
    "错误；改为真值背书的髓系清扫靶后推荐立即合理化。<b>逆推的质量由靶态的"
    "生物学正确性决定</b>，这是本研究最重要的方法论教训之一。", body))

# ═══ 七、结果五：盲测管线 ═══
story.append(head("七、结果五：独立队列盲测（模型从未见过其分组）"))
story.append(Paragraph(
    "盲测集为韩国队列（4 操作耐受 / 4 稳定用药 / 4 活检排斥，模型仅见过靶态"
    "来源的美国队数据）。三项检验：", body))
story.append(Paragraph(
    "<b>检验一（跨队列复现）</b>：美国队（GSE217762）构建的耐受方向与韩国队"
    "（GSE224445）耐受对排斥方向在共享基因上相关 <b>+0.733</b>——人血操作耐受"
    "签名跨人种、跨平台可复现，本研究的科学地基成立。", body))
story.append(Paragraph(
    "<b>检验二（耐受方向的结构）</b>：耐受对排斥的差异方向为——免疫球蛋白/浆"
    "细胞基因大军上调（IGHA1 +2.29、JCHAIN +2.14、MZB1 +0.92）、自然杀伤与"
    "细胞毒性基因上调（GNLY、KLRF1、GZMB）、髓系警报基因下调（CXCL2/3、"
    "S100A9、S100A12、IL1R2、IFNGR1）。耐受血 = B 细胞/浆细胞成分升高 + 毒性"
    "淋巴细胞成分升高 + 髓系警报熄灭。", body))
story.append(Paragraph(
    "<b>检验三（细胞因子全盲筛）</b>：对字典收录的全部 87 种细胞因子（原始"
    "数据集描述为 90 种，本研究字典版本收录其中 87 种，全部纳入筛查）逐个预测并"
    "计算推力与盲测方向的相关性。榜首为 IL12（+0.34）、IL15（+0.32）、IFNα1"
    "（+0.29）、IL21（+0.29）、IL34（+0.28）——自然杀伤/细胞毒与 B 辅助轴；"
    "TNFα 全榜垫底（−0.10），模型未把促炎因子推向耐受，方向纪律成立。", body))
story += table_of(
    ["检验", "数值", "解读"],
    [
        ["跨队列复现", "+0.733", "耐受签名是真实、可复现的科学实体"],
        ["逆推引擎泛化", "+0.331", "有真实但有限的跨队列泛化力；IL21/TL1A/"
         "IL23/CD40L 经得起盲测，IL26/IL4/IL24 经不起"],
        ["单药推力上限", "≤ +0.35", "模型推力携带弱但真实的方向信息；"
         "血液耐受签名由细胞组成主导，模型只及转录影子"],
    ],
    [0.24, 0.18, 0.58],
    "表 4  盲测管线三项检验汇总")

# ═══ 八、结果六：IL-27 双面性 ═══
story.append(head("八、结果六：IL-27——一个被文献证实为双面性的候选"))
story.append(Paragraph(
    "IL-27 在两个独立队列的逆推中均进入前列，文献深挖显示其方向由情境决定："
    "大鼠心脏移植物过表达 IL-27 联合短期免疫抑制可延长存活并产生耐受受者"
    "（2012，Transplantation）；但小鼠皮肤移植中 IL-27Rα 阳性细胞加速排斥"
    "（2020），老年肾移植模型中巨噬细胞来源 IL-27 促排斥、人急性排斥患者血清"
    " IL-27 更高且阻断可逆转（2025，Cell Discovery）。机制上 IL-27 经 STAT1 "
    "臂驱动促炎面（CXCL9/10）、经 STAT3 臂驱动耐受面（IL-10/Tr1/PD-L1）。"
    "全球唯一以 IL-27 为靶点的临床试验是抗 IL-27 抗体治疗癌症——方向相反。", body))
story += callout("IL-27 的正确问法", "不是“给 IL-27 能否促耐受”，而是"
                 "“何种细胞来源、何种时间窗能让 IL-27 打开 STAT3 耐受面而"
                 "非 STAT1 排斥面”——这是一个可以用模型时序工具求解的"
                 "机制问题")

# ═══ 九、结果七：竞品划界与衰老方向 ═══
story.append(head("九、结果七：竞品划界确认了我们的空白"))
story.append(Paragraph(
    "对相邻赛道最新预印本（2026 年 8 月，虚拟细胞验证的免疫回春药物发现）做了"
    "逐条划界：该团队构建了 PACE 免疫衰老表型验证器（10 个方向性模块、434 名"
    "老年供者独立验证）与 CellQ 虚拟细胞验证器（8 token 量化对齐语言模型），"
    "在 110 个化合物的原代 PBMC 湿实验闭环中让 AI 自我修订了评分规则——是"
    " serious 的工作。但其基线为普通 PBMC 而非衰老细胞模型、未做 senolytic/"
    "senomorphic 分诊、未用独立衰老转录组真值对账、发现引擎为单模型。"
    "我们提出的四要素组合（衰老细胞基线、senolytic 分诊、交叉模型、独立真值"
    "对账）与其重叠约四分之一，空白确认存在。", body))
story.append(Paragraph(
    "衰老方向原料已侦察完毕：14 个公开衰老细胞转录组数据集（含自带 navitoclax "
    "处理臂的 OIS 数据集，可直接作为 senolytic 响应真值靶场）；六种候选化合物的"
    "证据分级（D+Q、Navitoclax、Fisetin 为真 senolytic；雷帕霉素、二甲双胍、"
    "NMN 为 senomorphic 或非清除性，已如实区分）。证据表另记录一项诚实发现："
    "广泛宣传的 TAME（二甲双胍靶向衰老）试验未找到可访问的临床注册记录。", body))

# ═══ 十、候选干预分级 ═══
story.append(head("十、候选干预分级（研究产出总表）"))
story += table_of(
    ["级别", "候选", "证据"],
    [
        ["A", "DMF（富马酸二甲酯）", "模型跨靶稳定推荐 + 肾/肝缺血再灌注 Nrf2 "
         "依赖保护文献 + 与模型抗氧化预测自洽；已上市、人用剂量明确"],
        ["B+（情境依赖）", "IL-27", "模型两队列前列 + 心脏移植物耐受文献，"
         "但皮肤/肾模型促排斥、人急性排斥血清更高——方向由来源与时间窗决定"],
        ["B", "TGFβ1、IL-10", "模型稳定信号 + 经典耐受通路，但临床给药型"
         "耐受疗法均未成功"],
        ["C（双刃）", "乌苯美司", "两个数据驱动靶双第一，但为免疫激活剂，"
         "Treg 方向文献矛盾，零移植证据——需湿实验裁决"],
        ["移出", "IL-26、BAFF、CD40L 激动", "受体缺失/促炎本质/促供体抗体"
         "——模型信号判为靶态伪影"],
    ],
    [0.16, 0.22, 0.62],
    "表 5  候选干预分级")

# ═══ 十一、局限性 ═══
story.append(head("十一、局限性"))
for t in [
    "1. 主力预测模型为闭源云端轻量版，评估代码不可审计，自报基准无法独立复核；"
    "其训练数据是否包含本研究所用真值数据集尚待作者确认（已提出询问），若包含，"
    "计分卡性质为样本内记忆检验而非泛化检验。",
    "2. 耐受队列样本极小（操作耐受为罕见状态），单病人靶态含噪音；稳定用药组"
    "受免疫抑制剂混杂。",
    "3. 血液耐受签名由细胞组成主导，模型推力只覆盖转录影子层面（盲测相关最高 "
    "0.35），任何排名只应作梯队解读。",
    "4. 模型 viability 输出与逆推分数的量纲未文档化，本研究只使用相对排序。",
    "5. 全部结果为计算假设生成，不可用于临床；任何候选干预进入实际研究前须"
    "湿实验与伦理审查。",
]:
    story.append(Paragraph(t, body))

# ═══ 十二、总结论 ═══
story.append(head("十二、总结论"))
for t in [
    "1. 建立了完整的“真值对账→方向校验→独立盲测”三级评测管线，可复用于任何"
    "虚拟细胞模型与任何未来队列。",
    "2. 完成两代模型的定量对决并做出换代决策；真值计分卡同时完成了一次对自身"
    "早期结论的证伪与修正（B 细胞程序→髓系清扫程序），展示了本管线的自纠错价值。",
    "3. 髓系清扫耐受程序（F13A1/CD163/MERTK/MARCO/EDNRB）获得公共真值、临床"
    "文献与第二模型的三方独立收敛，是本研究目前最坚实的生物学发现。",
    "4. 移植耐受逆推管线产出经外部验证的候选（GBP1 警报轴、DMF-NRF2 轴），"
    "并确认了“耐受须在细胞组成与程序层面干预、而非单一细胞因子给药”的路线判断。",
    "5. 衰老方向的竞品空白与原料已侦察完毕，具备直接启动 senolytic 虚拟筛选"
    "的全部条件。",
]:
    story.append(Paragraph(t, body))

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
        ["IL-27 心脏移植物耐受", "Le Texier L 2012, Transplantation, PMID 22790384"],
        ["IL-27 促排斥面（人 ACR）", "2025, Cell Discovery, PMC12000408"],
        ["GBP1 排斥诊断签名", "2026, Clin Exp Med（四基因签名，以 GBP1 为中心）"],
        ["DMF 肾缺血再灌注 Nrf2 依赖", "Xu Z 2021, Transplant Proc, PMID 34426023"],
        ["DMF 肝 IRI 铁死亡轴", "Qi D 2023, Cell Cycle, PMID 36482709"],
        ["senolytic 奠基（D+Q）", "Zhu Y 2015, Aging Cell, PMID 25754370"],
        ["竞品预印本（划界对象）", "2026, bioRxiv 10.64898/2026.08.04.742916"],
    ],
    [0.34, 0.66],
    "表 6  关键来源（全部经 NCBI 官方接口逐条核验）")
story.append(Paragraph(
    "研究日期：2026 年 12 月 10 日 · 模型：OrbitCell 学术版（云端）与 CellGemma "
    "E4B（本地，已退役）· 全部数据为公开数据集 · 纯研究用途，不可临床", cap))

OUT = os.path.join(LOCAL_WORKPLACE, "虚拟细胞耐受筛选研究报告.pdf")
doc = SimpleDocTemplate(
    OUT, pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN,
    topMargin=2.0 * cm, bottomMargin=2.0 * cm,
    title="虚拟细胞模型交叉评测与移植耐受筛选研究报告",
    author="Z.ai", creator="Z.ai",
    subject="真值对账、盲测管线与耐受干预筛选")
doc.build(story)
print("PDF OK:", os.path.getsize(OUT), "bytes")
