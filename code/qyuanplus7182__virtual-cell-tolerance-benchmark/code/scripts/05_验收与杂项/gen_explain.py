# -*- coding: utf-8 -*-


"""科普解释版 PDF 生成(中文+英文): 高中+大学基础生物知识讲清楚本研究。"""
import os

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

STRIPE = colors.HexColor("#f0f4f1")
HEADER_FILL = colors.HexColor("#2c5f4f")
BORDER = colors.HexColor("#b8ccc4")
ACCENT = colors.HexColor("#c25b32")
TEXT = colors.HexColor("#171a19")
MUTED = colors.HexColor("#6e7773")
MARGIN = 2.0 * cm
AVAIL = A4[0] - 2 * MARGIN

# ── 中文样式 ──
h1c = ParagraphStyle("H1c", fontName="SimHei", fontSize=19, leading=28,
                     textColor=HEADER_FILL, spaceBefore=18, spaceAfter=10,
                     wordWrap="CJK")
bodyc = ParagraphStyle("Bodyc", fontName="SimHei", fontSize=14.5, leading=24,
                       textColor=TEXT, firstLineIndent=0, spaceAfter=9,
                       wordWrap="CJK")
capc = ParagraphStyle("Capc", fontName="SimHei", fontSize=11.5, leading=16,
                      textColor=MUTED, alignment=TA_CENTER, spaceBefore=4,
                      spaceAfter=12, wordWrap="CJK")
tdc = ParagraphStyle("TDc", fontName="SimHei", fontSize=12.5, leading=18,
                     textColor=TEXT, wordWrap="CJK")
thc = ParagraphStyle("THc", fontName="SimHei", fontSize=12.5, leading=18,
                     textColor=colors.white, alignment=TA_CENTER, wordWrap="CJK")

# ── 英文样式 ──
h1e = ParagraphStyle("H1e", fontName="Times New Roman", fontSize=18,
                     leading=26, textColor=HEADER_FILL, spaceBefore=18,
                     spaceAfter=10)
bodye = ParagraphStyle("Bodye", fontName="Times New Roman", fontSize=13.5,
                       leading=21, textColor=TEXT, spaceAfter=9)
cape = ParagraphStyle("Cape", fontName="Times New Roman", fontSize=11,
                      leading=15, textColor=MUTED, alignment=TA_CENTER,
                      spaceBefore=4, spaceAfter=12)
tde = ParagraphStyle("TDe", fontName="Times New Roman", fontSize=12,
                     leading=17, textColor=TEXT)
the = ParagraphStyle("THe", fontName="Times New Roman", fontSize=12,
                     leading=17, textColor=colors.white, alignment=TA_CENTER)


def mk_table(header, rows, ratios, th, td, caption=None, cap=None):
    widths = [r * AVAIL for r in ratios]
    data = [[Paragraph(f"<b>{c}</b>", th) for c in header]]
    for row in rows:
        data.append([Paragraph(c, td) for c in row])
    t = Table(data, colWidths=widths, hAlign="CENTER", repeatRows=1)
    st = [("BACKGROUND", (0, 0), (-1, 0), HEADER_FILL),
          ("GRID", (0, 0), (-1, -1), 0.5, BORDER),
          ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
          ("LEFTPADDING", (0, 0), (-1, -1), 6),
          ("RIGHTPADDING", (0, 0), (-1, -1), 6),
          ("TOPPADDING", (0, 0), (-1, -1), 6),
          ("BOTTOMPADDING", (0, 0), (-1, -1), 6)]
    for i in range(1, len(data)):
        if i % 2 == 0:
            st.append(("BACKGROUND", (0, i), (-1, i), STRIPE))
    t.setStyle(TableStyle(st))
    out = [Spacer(1, 8), t]
    if caption:
        out += [Paragraph(caption, cap)]
    return out


def mk_callout(big, label, body_style, big_size):
    inner = Table(
        [[Paragraph(f"<b>{big}</b>", ParagraphStyle(
            "S", fontName=body_style.fontName, fontSize=big_size,
            leading=big_size * 1.4, textColor=ACCENT, alignment=TA_CENTER,
            wordWrap="CJK" if body_style.fontName == "SimHei" else None))],
         [Paragraph(label, ParagraphStyle(
             "L", fontName=body_style.fontName, fontSize=11.5, leading=16,
             textColor=MUTED, alignment=TA_CENTER,
             wordWrap="CJK" if body_style.fontName == "SimHei" else None))]],
        colWidths=[AVAIL * 0.88])
    inner.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), STRIPE),
        ("BOX", (0, 0), (-1, -1), 1, ACCENT),
        ("TOPPADDING", (0, 0), (-1, -1), 8),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 8)]))
    return [Spacer(1, 8), KeepTogether(inner), Spacer(1, 10)]


def build_cn():
    s = []
    s.append(Paragraph("<b>虚拟细胞研究·科普解释版</b>",
                       ParagraphStyle("T", fontName="SimHei", fontSize=24,
                                      leading=34, textColor=HEADER_FILL,
                                      alignment=TA_CENTER, spaceAfter=6,
                                      wordWrap="CJK")))
    s.append(Paragraph("用高中与大学基础生物知识，讲清楚我们做了什么、发现了什么",
                       ParagraphStyle("ST", fontName="SimHei", fontSize=13,
                                      leading=19, textColor=MUTED,
                                      alignment=TA_CENTER, spaceAfter=16,
                                      wordWrap="CJK")))

    s.append(Paragraph("<b>一、这本小册子讲什么</b>", h1c))
    s.append(Paragraph(
        "2026 年 12 月，我们用两种“虚拟细胞”AI 模型做了一场为期两天的系统测试："
        "让 AI 预测细胞被药物或信号分子刺激后会发生什么，再拿真实实验数据对答案。"
        "这本小册子不需要任何专业背景——你只需要高中生物的底子（DNA、转录翻译、"
        "免疫细胞的基本认识），就能看懂我们做了什么、发现了什么、以及错了什么。", bodyc))

    s.append(Paragraph("<b>二、背景：基因、细胞，和“细胞天气预报”</b>", h1c))
    s.append(Paragraph(
        "高中生物讲过中心法则：DNA 里的基因被“转录”成 RNA，再“翻译”成蛋白质，"
        "蛋白质干活。一个细胞此刻在大量读取哪些基因，就叫它的<b>基因表达谱</b>"
        "（转录组）——可以理解为细胞这张“工厂”此刻的作业清单：清单变了，细胞的"
        "行为就变了。", bodyc))
    s.append(Paragraph(
        "<b>单细胞测序</b>技术能把几千个细胞逐个“点名”，抄下每个细胞各自的作业"
        "清单。科学家已经用这项技术做了海量实验，例如：给近千万个血液细胞分别加"
        "上 90 种信号分子（<b>细胞因子</b>），然后抄下每种情况下清单的变化——"
        "这就是我们的“标准答案库”。", bodyc))
    s.append(Paragraph(
        "所谓<b>虚拟细胞模型</b>，就是读过海量这类清单的 AI：你告诉它“给细胞加"
        "某某药物”，它预测细胞清单会怎么变。相当于细胞层面的天气预报——问题是，"
        "天气预报报得准不准？", bodyc))

    s.append(Paragraph("<b>三、怎么知道 AI 有没有胡说？对答案。</b>", h1c))
    s.append(Paragraph(
        "我们把两个模型（谷歌系的 CellGemma 和一家中国团队的 OrbitCell）对同"
        "一些细胞因子的预测，逐一和真实实验数据比对。比对用的分数叫<b>相关系数</b>："
        "+1 表示预测和真值排位完全一致，0 表示毫无关系，<b>负数表示它反着说</b>。", bodyc))
    s += mk_table(
        ["考题", "CellGemma 得分", "OrbitCell 得分", "判定"],
        [["干扰素 IFNγ（免疫攻击信号）", "+0.42", "+0.59", "两者都及格，OC 更好"],
         ["白介素 IL-10（抗炎信号）", "−0.21（答反了）", "+0.49", "OC 显著胜出"]],
        [0.34, 0.22, 0.22, 0.22], thc, tdc,
        "两模型对决（分数=预测与真值的排名一致性）", capc)
    s.append(Paragraph(
        "CellGemma 在 IL-10 这道题上不但没答对，还答反了——它说 IL-10 会点亮一组"
        "B 细胞基因，而真值里这些基因毫无动静。这是“幻觉”。我们据此换掉了不合格"
        "选手，全部后续实验改用 OrbitCell。", bodyc))

    s.append(Paragraph("<b>四、发现一：耐受的“细胞配方”</b>", h1c))
    s.append(Paragraph(
        "器官移植后，接受者的免疫细胞会认出新器官是“非己”并发起攻击（排斥）。"
        "极少数幸运者不吃药也能长期和平共处——这叫<b>操作耐受</b>。全世界都在"
        "找让人人耐受的办法。", bodyc))
    s.append(Paragraph(
        "我们把耐受者与排斥者的血液基因清单放在一起比对，看到了清晰的配方："
        "<b>耐受者血中，造抗体的 B 细胞和浆细胞更多、带毒性的 NK 细胞和杀伤性 "
        "T 细胞更多、而拉响炎症警报的单核细胞更少</b>。我们还发现一组“清道夫”"
        "基因（F13A1、CD163、MERTK、MARCO、EDNRB）在耐受信号下集体启动——"
        "它们负责清理碎片、平息火情。这个配方在美国、韩国两个国家的独立队列里"
        "都能复现，还和真实临床研究里的细胞类型对得上。", bodyc))

    s.append(Paragraph("<b>五、发现二：排斥有一半是“比例问题”</b>", h1c))
    s.append(Paragraph(
        "在一个 8.9 万个细胞的大队列里，我们做了一个拆分实验：排斥者和健康者血液"
        "的差异，到底多少来自“每种细胞里基因开度的变化”，多少来自“各种细胞的"
        "数量比例变化”？答案是<b>大约一半对一半</b>（组成 49% vs 表达 51%），"
        "而比例变化的主角正是拉警报的单核细胞。", bodyc))
    s.append(Paragraph(
        "打个比方：一支球队连败，未必是每个球员水平变差，而可能是阵容比例变了"
        "——后卫太少、前锋太多。排斥也类似：不只是细胞“内部状态”变了，还有"
        "“哪类细胞多、哪类少”变了。这也解释了为什么临床上的大方向（细胞疗法、"
        "调节免疫细胞比例的药物）是有道理的——只调“细胞内开关”、不调“阵容”，"
        "只能解决一半问题。", bodyc))

    s.append(Paragraph("<b>六、发现三：一场失败实验教给我们的事</b>", h1c))
    s.append(Paragraph(
        "衰老组织里堆积着“僵尸细胞”：它们不再分裂，却持续散布炎症物质（这就是"
        "衰老和很多老年慢性病有关的原因之一）。能专门清除僵尸细胞的药叫"
        "<b>senolytic</b>（如 navitoclax）。我们让 AI 预测 senolytic 药物会让"
        "衰老细胞发生什么变化，再和真实用药数据对答案——<b>结果对不上，甚至"
        "轻微反着</b>。", bodyc))
    s.append(Paragraph(
        "查下去发现了一个漂亮的解释：这种药的作用方式是<b>把一部分细胞直接杀死</b>。"
        "所以用药后测到的变化，主要是“哪类细胞被清掉了”造成的集体构成变化——"
        "就像全班考试平均分下降，可能不是每个人分数都低了，而是几个高分同学转学"
        "走了。AI 预测的是“单个细胞内部会怎么变”，而真实数据混合了“谁被杀死了”"
        "——两种信号混在一起，AI 当然对不上。这不是 AI 特别差，而是这道题的"
        "问法本身有问题。", bodyc))
    s.append(Paragraph(
        "同一个实验里还抓到了另一个坑：AI 模型会在我们不知情的情况下<b>悄悄更新"
        "版本</b>——同一天里重复提问答案完全一致，但隔一天再问，部分基因的预测"
        "幅度变了一半。所以做这类研究必须记录版本号、先跑对照。", bodyc))

    s.append(Paragraph("<b>七、全项目最重要的教训：对照组</b>", h1c))
    s.append(Paragraph(
        "生物课都学过：实验要有对照组。测 AI 也一样——在新功能上看到“惊喜”时，"
        "先拿已知答案试一试。我们曾在一个新分析工具上看到“耐受窗口”的诱人信号，"
        "补跑了一次干扰素对照后才发现：对照也出现同样的信号——那是工具的缺陷，"
        "不是生物学发现。六次自我修正里，每一次都是更严格的检验纠正了更乐观的"
        "初判。科学的价值不在于从不犯错，而在于<b>有一套能抓住自己错误的流程</b>。", bodyc))

    s.append(Paragraph("<b>八、名词小词典</b>", h1c))
    s += mk_table(
        ["名词", "一句话解释"],
        [
            ["基因表达 / 转录组", "细胞此刻正在大量读取哪些基因=它的作业清单"],
            ["单细胞测序", "把几千个细胞逐个点名、各抄一份清单的技术"],
            ["细胞因子", "免疫细胞之间的“信号分子”，如 IFNγ（进攻号）、IL-10（休战号）"],
            ["虚拟细胞模型", "读过海量细胞清单的 AI，预测扰动后清单怎么变"],
            ["真值", "真实湿实验测出的标准答案"],
            ["相关系数", "预测排名与真值排名的相似度：+1 全对 / 0 无关 / 负=反着说"],
            ["pseudobulk（伪批量）", "把一群细胞的清单加起来当“一个人”看，方便比较"],
            ["操作耐受", "移植受者不吃药也长期和平共处的罕见状态"],
            ["senolytic", "专门清除衰老“僵尸细胞”的药物"],
            ["对照组", "用来排除工具缺陷与自我安慰的“已知答案”测试"],
        ],
        [0.26, 0.74], thc, tdc, None, None)

    s.append(Paragraph("<b>九、声明与本版更新（v3）</b>", h1c))
    s.append(Paragraph(
        "<b>本版更新（2026-12-16）</b>：新增组合实验轮——四个“沉默”的单独"
        "因子（TGFB1/IL37/NMN/雷帕霉素）在两两组合里涌现出放大器、压制者"
        "或全新表型；senolytic 归因经组成感知复测修正（第六次自我修正）；"
        "并确立两条平台硬边界（每次查询至多 2 个扰动；响应板免疫聚焦），"
        "详见正式报告 v3 与 docs/ 平台边界文档。", bodyc))
    s.append(Paragraph(
        "本研究是<b>计算假设生成器</b>：所有结论都是给未来实验室提供的候选与"
        "教训，不构成任何医疗建议；涉及的药物与剂量只出现在模型预测的语境中。"
        "配套文件：正式研究报告（中）、方法学文档（METHODS.md）、结果总表"
        "（results_master.csv）。研究日期 2026-12-10/16。", bodyc))

    OUT = os.path.join(LOCAL_WORKPLACE, "虚拟细胞研究科普版_中文.pdf")
    doc = SimpleDocTemplate(OUT, pagesize=A4, leftMargin=MARGIN,
                            rightMargin=MARGIN, topMargin=2 * cm,
                            bottomMargin=2 * cm,
                            title="虚拟细胞研究·科普解释版（中文）",
                            author="Z.ai", creator="Z.ai")
    doc.build(s)
    print("CN OK:", os.path.getsize(OUT), "bytes")


def build_en():
    s = []
    s.append(Paragraph("<b>The Virtual Cell Project, Explained</b>",
                       ParagraphStyle("T", fontName="Times New Roman",
                                      fontSize=23, leading=32,
                                      textColor=HEADER_FILL,
                                      alignment=TA_CENTER, spaceAfter=6)))
    s.append(Paragraph(
        "What we did, what we found, and what we got wrong — in plain language "
        "(high-school biology is enough)",
        ParagraphStyle("ST", fontName="Times New Roman", fontSize=12.5,
                       leading=18, textColor=MUTED, alignment=TA_CENTER,
                       spaceAfter=16)))

    s.append(Paragraph("<b>1. What this booklet is about</b>", h1e))
    s.append(Paragraph(
        "In December 2026 we ran a two-day stress test of two \u201cvirtual "
        "cell\u201d AI models: we asked them to predict how cells respond to "
        "drugs and signaling molecules, then checked every prediction against "
        "real wet-lab data. This booklet assumes only high-school biology: DNA, "
        "transcription, immune cells.", bodye))

    s.append(Paragraph("<b>2. Background: genes, cells, and a weather forecast "
                       "for cells</b>", h1e))
    s.append(Paragraph(
        "Central dogma, from school: genes in DNA are transcribed into RNA and "
        "translated into proteins. The set of genes a cell is actively reading "
        "right now is its <b>gene expression profile</b> (transcriptome) — "
        "think of it as the cell\u2019s current to-do list. Change the list, "
        "change the cell\u2019s behavior.", bodye))
    s.append(Paragraph(
        "<b>Single-cell sequencing</b> lets scientists read that list for "
        "thousands of individual cells. Huge public experiments have already "
        "done this: nearly ten million blood cells, each stimulated with one "
        "of 90 signaling molecules (<b>cytokines</b>), with the resulting "
        "changes recorded — that dataset is our <b>answer key</b>.", bodye))
    s.append(Paragraph(
        "A <b>virtual cell model</b> is an AI trained on such data: you tell it "
        "\u201ctreat the cell with drug X\u201d and it predicts how the list "
        "will change. A weather forecast for cells. The question: is the "
        "forecast any good?", bodye))

    s.append(Paragraph("<b>3. How do you know the AI isn\u2019t making things "
                       "up? Check the answers.</b>", h1e))
    s.append(Paragraph(
        "We scored both models (Google-lineage CellGemma and OrbitCell from a "
        "Chinese team) against real experiments. The metric is a <b>rank "
        "correlation</b>: +1 means the prediction matches reality perfectly, 0 "
        "means no relationship, and a <b>negative number means the model says "
        "the opposite of what actually happens</b>.", bodye))
    s += mk_table(
        ["Question", "CellGemma", "OrbitCell", "Verdict"],
        [["IFN\u03b3 (an immune-attack signal)", "+0.42", "+0.59",
          "Both pass; OC better"],
         ["IL-10 (an anti-inflammatory signal)", "\u22120.21 (backwards)",
          "+0.49", "OC wins decisively"]],
        [0.34, 0.22, 0.22, 0.22], the, tde,
        "Head-to-head scoring against the answer key", cape)
    s.append(Paragraph(
        "CellGemma not only failed the IL-10 question — it inverted it, "
        "claiming IL-10 switches on a set of B-cell genes that show no real "
        "response. A hallucination. We retired it and ran everything else on "
        "OrbitCell.", bodye))

    s.append(Paragraph("<b>4. Finding 1: the cellular recipe for "
                       "transplant tolerance</b>", h1e))
    s.append(Paragraph(
        "After an organ transplant, the recipient\u2019s immune cells "
        "recognize the new organ as foreign and attack it (rejection). A rare "
        "few recipients live in peace without drugs — <b>operational "
        "tolerance</b>. Comparing tolerant and rejecting patients\u2019 blood "
        "gave a clear recipe: <b>more antibody-producing B cells and plasma "
        "cells, more cytotoxic NK/T cells, fewer alarm-raising monocytes</b>. "
        "A group of scavenger genes (F13A1, CD163, MERTK, MARCO, EDNRB) "
        "switches on under tolerance signals. The same recipe replicates in "
        "independent cohorts from two countries and matches real clinical "
        "cell-type studies.", bodye))

    s.append(Paragraph("<b>5. Finding 2: rejection is half a numbers "
                       "game</b>", h1e))
    s.append(Paragraph(
        "In an 88,940-cell cohort we split the difference between rejecting "
        "and non-rejecting patients into two parts: how much comes from "
        "changes <i>within</i> each cell type, and how much from changes in "
        "<i>the proportions</i> of cell types. Answer: roughly half and half "
        "(49% composition vs 51% expression), with alarm-raising monocytes as "
        "the main proportion shift. Team analogy: a losing streak may reflect "
        "a changed lineup, not worse individual players. This supports the "
        "clinical world\u2019s bet on cell-based and composition-level "
        "therapies.", bodye))

    s.append(Paragraph("<b>6. Finding 3: what a failed experiment taught "
                       "us</b>", h1e))
    s.append(Paragraph(
        "Aging tissues accumulate \u201czombie cells\u201d: they no longer "
        "divide but secrete inflammatory substances. Drugs that clear them "
        "are called <b>senolytics</b> (e.g., navitoclax). We asked the model "
        "to predict how senescent cells respond to these drugs and checked "
        "against real treated-vs-untreated data — <b>the predictions did not "
        "match; they were mildly anti-correlated</b>.", bodye))
    s.append(Paragraph(
        "The explanation turned out elegant: senolytics work by <b>killing a "
        "subset of cells</b>. What you measure afterwards is mostly a shift "
        "in <i>which cells remain</i> — like a class average dropping because "
        "the top scorers left, not because everyone scored lower. The model "
        "predicts within-cell responses, but the data mixes in \u201cwho got "
        "killed\u201d. Two different signals; the question itself was "
        "ill-posed for the tool. We also caught the cloud model silently "
        "updating its backend: identical answers within a day, but materially "
        "different across days — so version logging and controls are "
        "mandatory.", bodye))

    s.append(Paragraph("<b>7. The most important lesson: controls</b>", h1e))
    s.append(Paragraph(
        "School labs teach it: every experiment needs a control. Testing AI is "
        "no different — when a new tool shows something exciting, first run it "
        "on an answer you already know. A tempting \u201ctolerance window\u201d "
        "signal we saw in a new analysis mode vanished once the IFN\u03b3 "
        "control reproduced the same pattern: a tool artifact, not biology. "
        "All six of our self-corrections were triggered by stricter checks "
        "overturning more optimistic first reads. Science is not about never "
        "being wrong — it is about <b>having a process that catches your own "
        "errors</b>.", bodye))

    s.append(Paragraph("<b>8. Mini-glossary</b>", h1e))
    s += mk_table(
        ["Term", "One-line explanation"],
        [
            ["Gene expression / transcriptome",
             "Which genes the cell is reading right now = its to-do list"],
            ["Single-cell sequencing",
             "Reading the list for each of thousands of cells individually"],
            ["Cytokines",
             "Signaling molecules between immune cells (IFN\u03b3 = attack "
             "bugle; IL-10 = ceasefire horn)"],
            ["Virtual cell model",
             "AI trained on massive cell data; predicts how perturbation "
             "changes the list"],
            ["Ground truth", "Answers measured in real wet-lab experiments"],
            ["Rank correlation",
             "Agreement between predicted and true rankings: +1 perfect / 0 "
             "none / negative = inverted"],
            ["Pseudobulk",
             "Summing a group of cells\u2019 lists into one \u201caggregate "
             "cell\u201d for comparison"],
            ["Operational tolerance",
             "Rare state where transplant recipients stay peaceful drug-free"],
            ["Senolytics", "Drugs that selectively clear senescent zombie cells"],
            ["Control", "A known-answer test that catches tool flaws and wishful "
             "thinking"],
        ],
        [0.28, 0.72], the, tde, None, None)

    s.append(Paragraph("<b>9. Disclaimer and this version (v3)</b>", h1e))
    s.append(Paragraph(
        "<b>What is new (2026-12-16)</b>: a combination-experiments round — four"
        "“silent” single factors (TGFB1/IL37/NMN/rapamycin) turn into"
        "amplifiers, suppressors, or entirely new phenotypes in pairs; the senolytic"
        "attribution was revised by composition-aware re-scoring (the sixth"
        "self-correction); and two hard platform limits were established (at most"
        "2 perturbations per query; immune-focused response panel) — see the full"
        "report v3 and the platform-limits document.", bodye))
    s.append(Paragraph(
        "This work is a <b>computational hypothesis generator</b>. Everything "
        "here is a candidate or a lesson for future laboratory work — not "
        "medical advice; drugs and doses appear only in the context of model "
        "predictions. Companion files: full research report (Chinese), "
        "METHODS.md, results_master.csv. December 10-16, 2026.", bodye))

    OUT = os.path.join(LOCAL_WORKPLACE, "Virtual_Cell_Project_Explained_EN.pdf")
    doc = SimpleDocTemplate(OUT, pagesize=A4, leftMargin=MARGIN,
                            rightMargin=MARGIN, topMargin=2 * cm,
                            bottomMargin=2 * cm,
                            title="The Virtual Cell Project, Explained",
                            author="Z.ai", creator="Z.ai")
    doc.build(s)
    print("EN OK:", os.path.getsize(OUT), "bytes")


build_cn()
build_en()
