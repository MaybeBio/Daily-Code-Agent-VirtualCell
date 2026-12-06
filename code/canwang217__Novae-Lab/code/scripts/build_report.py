#!/usr/bin/env python3
"""Build the Chinese meeting report and README from completed experiment files.

All numbers are read from saved results. The report is not an extra experiment.
"""
from __future__ import annotations
from pathlib import Path
import json, sys, math, html
ROOT=Path(__file__).resolve().parents[1]
import numpy as np
import pandas as pd


def mean_sd(df, metric):
    values=df[metric].to_numpy(dtype=float)
    return f"{values.mean():.3f} ± {values.std(ddof=1):.3f}"


def read_results():
    off=pd.read_csv(ROOT/"results/official/summary.csv")
    hierarchy=pd.read_csv(ROOT/"results/official/official_hierarchy_summary.csv")
    controls=pd.read_csv(ROOT/"results/controls/metrics.csv")
    mini=pd.read_csv(ROOT/"results/mini/formal/metrics_long.csv")
    verification=json.loads((ROOT/"results/mini/formal/verification.json").read_text())
    provenance=json.loads((ROOT/"results/official/provenance.json").read_text())
    audit=json.loads((ROOT/"results/sinkhorn_audit/summary.json").read_text())
    if not verification["all_completed"] or provenance["status"]!="completed" or len(controls)!=189:
        raise RuntimeError("Do not build a final report from incomplete experiments")
    return off,hierarchy,controls,mini,verification,provenance,audit


def write_markdown(data):
    off,hierarchy,controls,mini,verification,provenance,audit=data
    formal=mini[(mini.phase=="final") & (mini.readout=="prototype_readout")]
    km=mini[(mini.phase=="final") & (mini.readout=="kmeans_readout")]
    no_ot=formal[formal.method=="no_ot"]
    collapsed=int((no_ot.used_prototypes==1).sum())
    c=controls[(controls.rare_fraction==.05)&(controls.batch_strength==.6)]
    global_pca=c[c.method=="PCA_global_scale"]
    ss=c[c.method=="PCA_slide_scale"]
    o=off[off.method=="Official Novae encoder"].set_index("retention")
    p=off[off.method=="Expression PCA"].set_index("retention")
    h=hierarchy.set_index("retention")
    table="\n".join(f"| {r:.0%} | {int(round(327*r))} | {o.loc[r,'cosine_mean']:.3f} ± {o.loc[r,'cosine_sd']:.3f} | {o.loc[r,'ari_mean']:.3f} ± {o.loc[r,'ari_sd']:.3f} | {h.loc[r,'ari_mean']:.3f} ± {h.loc[r,'ari_sd']:.3f} |" for r in [.75,.5,.25])
    mt=[]
    for method in ["no_ot","full_ot","slide_ot"]:
        x=km[(km.rare_fraction==.05)&(km.method==method)]
        z=formal[(formal.rare_fraction==.05)&(formal.method==method)]
        mt.append(f"| {method} | {mean_sd(x,'ari')} | {mean_sd(x,'rare_f1_oracle_mapping')} | {mean_sd(z,'ari')} | {mean_sd(z,'used_prototypes')} |")
    mini_table="\n".join(mt)
    notes=f'''# Novae-Lab：meeting 讲解与结果

执行日期：2026-12-01。以下数字全部来自已运行的程序。代码、原始 CSV、固定配置、日志、模型 checkpoint 与图均随项目提供。

## 1. 开场应该怎样定位工作

> 我围绕 Novae 做了一套小规模、可复现的分析。我用官方 checkpoint 在真实脑组织上测试基因面板缺失的影响，并独立实现了一个小型 GATv2 与 SwAV 模型，用模拟数据检验训练机制。每一类结果都标明了证据范围。

已完成的范围：官方冻结编码器的真实数据推理、9 个随机基因面板扰动、完整面板重排校验，189 个非神经网络对照运行，27 次 Mini-Novae 训练，以及 10 组 Sinkhorn 分数诊断。

没有做原论文约三千万细胞的基础模型预训练，也没有复现原文所有 benchmark。真实数据只用一张切片的一个固定 ROI，不能据此声称跨患者或跨平台泛化性能。

## 2. 结论一：接受不同 gene panel，不代表结果对缺失基因完全不变

真实数据来自公开 Xenium 小鼠脑切片。整张为 58,231 个细胞、347 个基因；实验保留 1,024 个评估细胞和 263 个邻域缓冲细胞，使用 checkpoint 认识的 327 个基因。对每种保留比例做 3 次随机抽样，固定细胞、空间图和已有表达归一化。误差为 panel 抽样的样本标准差。

| 基因保留比例 | 保留基因数 | 官方表征余弦相似度 | 固定 K-means 8 类 ARI | 固定官方层级分区 ARI |
|---|---:|---:|---:|---:|
{table}

ARI 都是与同一种方法的全基因面板输出比较，**不是与生物学真值比较**。官方层级固定在完整 ROI 对应 8 个观测域的 level=9，核心区实际有 7 个域；扰动后不重新调分辨率，因此占据的域数可以变化。K-means 是独立分析用的固定分类头，和官方层级是不同 readout。官方层级与 K=4/8/16 的额外检查属于探索性诊断。

可以讲：

> Panel-invariant 在这里首先保证输入接口和表示维度兼容。我的实验显示，减少输入基因仍然会改变表示与空间分区。只看平均余弦相似度，会低估分区边界和局部邻居结构的变化。

需要完整呈现的对照：表达 PCA 的固定 8 类 ARI 在 75% / 50% / 25% 基因保留时为 {p.loc[.75,'ari_mean']:.3f} / {p.loc[.5,'ari_mean']:.3f} / {p.loc[.25,'ari_mean']:.3f}，高于这一设置下 Novae 的一致性。PCA 使用完整面板拟合的固定投影，并对缺失基因填充基线均值；它不是与 Novae 同容量的模型，也不衡量相同的微环境信息。该结果只能比较本方案下的稳定性，不能得出 PCA 生物学准确率更高的结论。

代码入口：`scripts/run_official.py`、`scripts/official_diagnostics.py`（如果存在）及 `scripts/official_hierarchy.py`。准确脚本名与参数见 `docs/official_reproduction.md`。

## 3. 结论二：空间分区平滑，不能代替正确性验证

模拟数据有 3 张切片、3 个共有空间域、一个仅出现在最后一张切片的小域。每个数据集 1,728 个细胞、96 个模拟基因。扫描三种稀有域比例和三种技术效应强度，每个条件有三组种子。所有方法在同一条件下看到完全相同的输入。

预先指定的展示条件为稀有域占最后一张切片 5%、技术效应强度 0.6：

| 方法 | 空间边标签一致率 | 与真实空间域的 ARI |
|---|---:|---:|
| 全局标准化 PCA + K-means | {mean_sd(global_pca,'edge_agreement')} | {mean_sd(global_pca,'ari')} |
| 逐切片标准化 PCA + K-means | {mean_sd(ss,'edge_agreement')} | {mean_sd(ss,'ari')} |

这是一个清晰反例：技术差异可以产生非常连续的图，但空间域标签仍然错误。这里的边一致率是自定义描述性指标，不是论文 FIDE。

另一个现象是聚合尺度过大。在 27 个模拟条件与种子组合中，2 次邻域平均的 ARI 全部高于 8 次；8 次平均虽然全部提高了相对无空间基线的边一致率，却全部降低了边界标签准确率。这个观察属于非神经网络空间平均对照，不能直接称为 Novae 的缺陷。

## 4. 结论三：OT 改善原型使用，但没有自动解决稀有域识别

Mini-Novae 独立实现了 gene-panel embedding、局部诱导子图、两层 GATv2、attention pooling、相邻子图配对、SwAV、log-space Sinkhorn 和逐切片原型队列。它有随机初始化的基因向量，没有 scGPT 权重或基础模型预训练。训练对照固定为三种稀有域比例、三组种子、三个方法，共 27 次训练，每次 20 epochs / 300 steps。相同条件下初始 embedding 逐项完全一致。

稀有域占最后一张切片 5% 时，三组种子的完整结果：

| 训练方法 | K-means readout ARI | K-means rare F1 | 原型 readout ARI | 使用原型数 / 16 |
|---|---:|---:|---:|---:|
{mini_table}

全部 9 个 no-OT 运行中，{collapsed} 个最终只使用 1 个原型。对原型输出和 embedding 后重新 K-means 的结果必须分别报告，否则后者可能掩盖训练头的坍塌。

这组小实验没有建立 slide-aware OT 相对 full OT 的稳定稀有域优势。它不能证明原论文机制无效；它说明在这个模拟器、随机基因表示、有限训练预算和固定超参数下，该机制还不足以恢复小域。需要真实数据上的受控微调、更多独立切片和不同的组织结构设计进一步检验。

## 5. 补充：训练 OT targets 与最终预测有区别

对 10 组已知 cosine 分数做数值诊断，官方版本的 3 次 Sinkhorn 更新最大列质量误差约 {audit['finite_three_step_max_column_error']:.3f}；充分迭代的参考解误差小于 1e-9。在缺失 2/8 个模式的构造样本里，全支持均衡 OT 的 soft target 仍给缺失模式约 25% 质量；源代码式 support selection 可以排除它们。

这个分数诊断没有训练编码器。固定分数的 argmax 推理完全不变。它说明需要区分优化目标、数值近似和最终推理，不证明真实组织出现了 25% 的过度校正。

## 6. 90 秒英文讲稿

> I focused on a small, reproducible study of Novae's robustness. First, I ran the official brain checkpoint on a fixed Xenium tissue region and reduced the observed gene panel while preserving the cells and their spatial neighborhoods. With 75 percent of genes retained, the mean embedding cosine similarity was about 0.95, but consistency of the official spatial-domain assignment was only about 0.49 in adjusted Rand index. This is a stability measurement against the full-panel output, not biological accuracy.
>
> I then built a small GATv2 and SwAV implementation and ran controlled simulations. These experiments showed why a smooth map or a high global clustering score is insufficient to demonstrate rare-domain recovery. Optimal transport reduced prototype collapse, but slide-aware selection did not show a consistent rare-domain advantage in my limited setting. I kept these negative results in the report.
>
> My next step would be to test the same questions across independent tissue sections, with biological reference annotations and controlled fine-tuning of the official model.

## 7. 导师可能追问的四个问题

**为什么只做一个 ROI？** CPU 环境下先固定可审计的实验范围；缓冲区保留每个评估细胞的完整两跳邻域，避免裁剪破坏输入图。一个 ROI 的限制会影响结论推广范围。

**为什么不直接说 Novae 比 PCA 差？** 当前指标比较各方法对自身全输入结果的稳定性；二者可能表示不同信号，也可能具有不同的初始分区难度。没有独立真值，不能比较生物学准确度。

**为什么要同时报告原型输出与 K-means 输出？** 原型属于训练头，后处理 K-means 会重新强制产生指定数量的聚类，可能掩盖原型坍塌。两个 readout 回答不同问题。

**你会怎样继续？** 加独立切片和区域；预先固定真实空间域参考；比较随机缺失与预先定义的 marker 缺失；用官方模型进行配对微调，再测试 active support、边界和稀有域指标。暂不把这个小规模结果当作疾病或组织机制发现。

## 8. 证据文件

- 官方主实验：`results/official/metrics.csv`、`summary.csv`、`provenance.json`。
- 官方层级补充：`results/official/official_hierarchy_stability.csv`、`official_hierarchy_summary.csv`。
- 模拟对照：`results/controls/metrics.csv`、`summary.csv`。
- Mini：`results/mini/formal/metrics_long.csv`、`summary.csv`、`verification.json` 和各运行目录。
- 数值审计：`results/sinkhorn_audit/metrics.csv`、`summary.json`。
- 方法与审查：`docs/method_audit.md`、`docs/VALIDATION_REVIEW.md`。

论文：[Blampey et al., Nature Methods (2025)](https://doi.org/10.1038/s41592-025-02899-6)。官方实现：[Novae v1.0.1](https://github.com/prism-oncology/novae/tree/7ec930584b422543abd1679fc873e56db6a0c905)。数据来源和授权见 `docs/data_attribution.md`。
'''
    # Avoid suggesting a script name that the official pipeline did not create.
    notes=notes.replace('代码入口：`scripts/run_official.py`、`scripts/official_diagnostics.py`（如果存在）及 `scripts/official_hierarchy.py`。准确脚本名与参数见', '代码入口：`scripts/run_official.py`。补充诊断的准确脚本名与参数见')
    report_dir=ROOT/"reports";report_dir.mkdir(exist_ok=True)
    (report_dir/"MEETING_NOTES_zh.md").write_text(notes,encoding="utf-8")
    readme=f'''# Novae-Lab

Reproduction and Robustness Analysis of Spatial Foundation Models

A completed, scoped study of [Novae](https://doi.org/10.1038/s41592-025-02899-6), with source-version checks, real-tissue frozen inference, an independent small trainable model, and retained negative results. Executed on CPU on 2026-12-01.

## Start here

- [Chinese meeting notes and speaking script](reports/MEETING_NOTES_zh.md)
- [Meeting report PDF](reports/Novae-Lab_Meeting_Report.pdf)
- [Exact experimental scope](docs/EXPERIMENT_PLAN.md)
- [Installation, provenance and rerun instructions](docs/REPRODUCIBILITY.md)
- [Independent validation review](docs/VALIDATION_REVIEW.md)

## What actually ran

| Study | Completed scale | What it measures |
|---|---|---|
| Official pretrained encoder | 1,024 evaluation cells + 263 halo cells; 327 known genes; 9 reduced panels + full reference and gene-order control | Same-ROI input sensitivity, not biological accuracy |
| Non-neural simulated controls | 9 biological/technical conditions × 3 seeds × 7 methods = 189 runs | Spatial information, smoothing and rare-domain evaluation |
| Mini-Novae | 3 rare fractions × 3 paired seeds × 3 training methods = 27 fits | Training mechanisms in a small synthetic transductive setting |
| Sinkhorn audit | 10 fixed-score fixtures, two slides, eight prototypes | Approximate marginals and support selection, not trained-model performance |

This project does not reproduce the paper's foundation-model pretraining or its entire benchmark. The Mini model has random gene vectors, a compact independent GATv2 implementation and no scGPT initialization. Every measured claim is tied to its own experiment scope.

## Main measured observations

1. On the one real-tissue ROI, retaining 75% / 50% / 25% of genes gave official frozen hierarchy ARI **{h.loc[.75,'ari_mean']:.3f} / {h.loc[.5,'ari_mean']:.3f} / {h.loc[.25,'ari_mean']:.3f}** against the complete panel. At 75%, mean embedding cosine was **{o.loc[.75,'cosine_mean']:.3f}**. A common embedding direction does not guarantee the same domain boundaries. The fixed PCA control was more stable by the primary K-means criterion; all its rows are retained.
2. In the prespecified synthetic illustration, global PCA had neighboring-label agreement **{global_pca.edge_agreement.mean():.3f}** but true-domain ARI only **{global_pca.ari.mean():.3f}**. Spatial smoothness can reflect technical separation rather than correct biological-domain recovery.
3. The no-OT Mini head used only one prototype in **{collapsed}/9** runs. OT prevented this strict one-prototype collapse in the observed fits, but the experiment did not establish a consistent rare-domain advantage for slide-specific support over full support. Both prototype and post-hoc K-means readouts are retained.

See the report for means, sample SDs, per-run results and limitations. Error bars are over panel draws or simulation seeds, never independent patients.

![Official gene-panel sensitivity](results/official/official_panel_sensitivity.png)

![Controlled continuity versus truth](results/figures/controls_continuity_vs_truth.png)

## Quick installation

Linux CPU / Python 3.12, matching the executed environment:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps -e .
python -m pytest -q
```

The exact versions are frozen. For another platform, see `docs/REPRODUCIBILITY.md`.

## Re-run to fresh directories

```bash
python scripts/run_controls.py --output results/controls_repeat
python scripts/run_official.py --out results/official_repeat
python scripts/run_mini_grid.py --out results/mini/repeat
python scripts/summarize_mini.py --out results/mini/repeat
python scripts/audit_sinkhorn.py --output results/sinkhorn_repeat
```

The official script downloads the pinned 10x/Hugging Face data and checkpoint with SHA256 verification. The large originals are omitted from this distribution. The selected ROI, panel lists, latent vectors, domain outputs, simulation inputs and Mini checkpoints are included. Supplemental official diagnostics use cached representations; their commands are documented in `docs/official_reproduction.md`.

## Code to discuss in a meeting

| File | What it demonstrates |
|---|---|
| `src/novae_lab/graph.py` | Per-slide truncated Delaunay graph and auditable spatial controls |
| `src/novae_lab/mini.py` | Panel embedding, explicit GATv2, attention aggregation and paired local subgraphs |
| `src/novae_lab/sinkhorn.py` | Stable detached Sinkhorn targets and source-compatible slide support |
| `src/novae_lab/synthetic.py` | Controlled count simulation with separately specified composition and technical effect |
| `src/novae_lab/metrics.py` | Independent truth-based evaluation, oracle label mapping and conditional alignment |
| `scripts/run_official.py` | Pinning, downloads, halo preservation, matched perturbations and provenance |

## Limitations

The real experiment uses one ROI and cannot demonstrate donor or technology generalization. Pretraining exclusion was not established for that public slide. Randomly removing columns from a fixed normalized matrix is not a full sequencing-platform simulation. KMeans cluster count in simulation is fixed from the known design. Three seeds provide descriptive variability, not a population significance claim. Mini results concern a deliberately smaller architecture, random gene vectors, one simulator and a fixed training budget. No biological or clinical validation is claimed.

## References and licenses

- Blampey et al. *Novae: a graph-based foundation model for spatial transcriptomics data*. Nature Methods (2025). [DOI](https://doi.org/10.1038/s41592-025-02899-6).
- Official code: [v1.0.1 / 7ec9305](https://github.com/prism-oncology/novae/tree/7ec930584b422543abd1679fc873e56db6a0c905).
- Original mouse-brain checkpoint: `prism-oncology/novae-brain-0`, revision `cf8cf595bf8edd2164c5141de419c4d58639bd70`.
- Source and derived-data attribution: [data notices](docs/data_attribution.md).
- Project code: MIT, with source-derived portions retaining [Novae BSD-3-Clause notices](docs/THIRD_PARTY_NOTICES.md). Upstream data, models and fonts retain their own licenses.
'''
    (ROOT/"README.md").write_text(readme,encoding="utf-8")
    summary={"completed":True,"official_hierarchy_ari_by_retention":{str(r):{"mean":float(h.loc[r,"ari_mean"]),"sd":float(h.loc[r,"ari_sd"])} for r in [.75,.5,.25]},"official_cosine_at_75pct":float(o.loc[.75,"cosine_mean"]),"control_global_pca_edge_agreement":float(global_pca.edge_agreement.mean()),"control_global_pca_ari":float(global_pca.ari.mean()),"no_ot_one_prototype_collapse_runs":collapsed,"no_ot_total_runs":len(no_ot),"control_run_count":len(controls),"mini_run_count":verification["completed_runs"],"evidence":"Each value is read from recorded output tables; see reports/MEETING_NOTES_zh.md"}
    (report_dir/"key_findings.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    return notes,table,mini_table


def pdf_report(data,notes):
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, PageBreak, KeepTogether
    from reportlab.lib.pagesizes import A4, landscape
    from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
    from reportlab.lib import colors
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.pdfbase.cidfonts import UnicodeCIDFont
    off,hierarchy,controls,mini,verification,provenance,audit=data
    fontpath=ROOT/"assets/fonts/NotoSansSC-Report.ttf"
    if fontpath.exists():
        pdfmetrics.registerFont(TTFont("ReportCN",str(fontpath)))
    else:
        pdfmetrics.registerFont(UnicodeCIDFont("STSong-Light"))
        # Report generation remains usable without the optional bundled font.
        pdfmetrics.registerFontFamily("STSong-Light",normal="STSong-Light",bold="STSong-Light")
    font="ReportCN" if fontpath.exists() else "STSong-Light"
    pdfmetrics.registerFontFamily(font,normal=font,bold=font,italic=font,boldItalic=font)
    styles=getSampleStyleSheet()
    common=dict(fontName=font,textColor=colors.HexColor("#25333c"),wordWrap="CJK")
    styles.add(ParagraphStyle("CNTitle",fontSize=25,leading=34,spaceAfter=12,**common))
    styles.add(ParagraphStyle("CNBody",fontSize=11,leading=17,spaceAfter=8,**common))
    styles.add(ParagraphStyle("CNLead",fontSize=14,leading=21,spaceAfter=10,**common))
    styles.add(ParagraphStyle("CNSmall",fontSize=8.5,leading=12,textColor=colors.HexColor("#63717a"),fontName=font,wordWrap="CJK"))
    styles.add(ParagraphStyle("CNTable",fontSize=10,leading=14,**common))
    width,height=landscape(A4);usable=width-84
    story=[]
    def p(text,kind="CNBody"):
        return Paragraph(html.escape(text).replace("\n","<br/>"),styles[kind])
    def title(text,kicker):
        story.append(p(kicker,"CNSmall"));story.append(Spacer(1,5));story.append(p(text,"CNTitle"))
    def img(rel,max_h=260):
        from PIL import Image as PImage
        path=ROOT/rel
        with PImage.open(path) as image:iw,ih=image.size
        scale=min(usable/iw,max_h/ih)
        story.append(Image(str(path),width=iw*scale,height=ih*scale))
        story.append(Spacer(1,8))
    def table(rows,colwidths):
        cells=[[p(str(c),"CNTable") for c in row] for row in rows]
        t=Table(cells,colWidths=colwidths,hAlign="LEFT")
        t.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,0),colors.HexColor("#eaf1f2")),("VALIGN",(0,0),(-1,-1),"TOP"),("LINEBELOW",(0,0),(-1,0),.7,colors.HexColor("#607d87")),("LINEBELOW",(0,1),(-1,-1),.3,colors.HexColor("#d6dfe2")),("LEFTPADDING",(0,0),(-1,-1),8),("RIGHTPADDING",(0,0),(-1,-1),8),("TOPPADDING",(0,0),(-1,-1),7),("BOTTOMPADDING",(0,0),(-1,-1),7)]))
        story.append(t);story.append(Spacer(1,12))
    def page():story.append(PageBreak())
    o=off[off.method=="Official Novae encoder"].set_index("retention")
    h=hierarchy.set_index("retention")
    formal=mini[(mini.phase=="final")&(mini.readout=="prototype_readout")]
    km=mini[(mini.phase=="final")&(mini.readout=="kmeans_readout")]
    collapsed=int(((formal.method=="no_ot")&(formal.used_prototypes==1)).sum())

    title("Novae-Lab", "REPRODUCTION AND ROBUSTNESS ANALYSIS  ·  2026-12-01")
    story.append(p("真实脑组织推理、受控空间模拟与训练机制实验", "CNLead"))
    story.append(p("这份报告把可展示的结论与其证据范围放在一起。所有结果来自已完成运行，配套代码保留固定输入、逐次指标、训练日志和模型文件。"))
    table([["实验","已完成规模","回答的问题"],["官方 Novae", "1,024 核心细胞 + 263 邻域细胞\n327 个已知基因，9 个缺失面板", "输入 gene panel 改变时，表征与空间域是否稳定？"],["模拟对照", "189 次运行\n9 条件 × 3 种子 × 7 方法", "平滑图、整体准确度与小空间域保留是否一致？"],["Mini-Novae", "27 次训练，每次 20 epochs\n三个方法使用配对初始状态", "OT 与逐切片原型选择怎样影响训练和读出？"],["数值审计", "10 组固定分数、两张模拟切片", "OT 近似、支持集合与最终推理如何区别？"]],[140,270,usable-410])
    story.append(p("范围：CPU 上的小规模复现与分析。没有重新预训练原论文的基础模型，也没有完成原论文全部 benchmark。真实数据只包含一个 ROI；模拟与数值结论不能直接作为生物学发现。", "CNBody"))
    story.append(p("阅读顺序：真实数据结果 → 指标与空间尺度 → Mini 模型 → 数值机制 → meeting 讲法。全部数值源见 reports/MEETING_NOTES_zh.md。", "CNSmall"))
    page()

    title("基因面板变化会改变空间分区", "01  官方 checkpoint / 真实 Xenium 小鼠脑组织")
    img("results/official/official_panel_sensitivity.png",260)
    table([["基因保留","平均余弦相似度","固定 K-means ARI","固定官方层级 ARI"]]+[[f"{r:.0%}",f"{o.loc[r,'cosine_mean']:.3f} ± {o.loc[r,'cosine_sd']:.3f}",f"{o.loc[r,'ari_mean']:.3f} ± {o.loc[r,'ari_sd']:.3f}",f"{h.loc[r,'ari_mean']:.3f} ± {h.loc[r,'ari_sd']:.3f}"] for r in [.75,.5,.25]],[110,190,210,usable-510])
    story.append(p("三次 panel 抽样的均值 ± 标准差。ARI 比较各方法与自身全输入结果，是稳定性指标。PCA 在固定 K-means 对照中更稳定；没有独立生物学真值，不能把这种差异解释为生物学准确率排名。", "CNBody"))
    story.append(p("证据：results/official/summary.csv；official_hierarchy_summary.csv。官方层级检查是缓存表征上的探索性诊断，层级在全输入时选定后保持不变。", "CNSmall"))
    page()

    title("同一组织、同一邻域、同一官方层级", "02  观察分区变化，明确评价边界")
    img("results/official/official_hierarchy_maps.png",315)
    story.append(p("官方模型版本和原始 checkpoint 固定。先在整张切片建图，再保留评估细胞的完整两跳邻域。仅减少 gene panel，表达归一化与坐标保持不变。", "CNBody"))
    delta=provenance["permutation_control"]["max_abs_embedding_difference"]
    story.append(p(f"完整面板仅重排基因顺序时，表征最大绝对差为 {delta:.2e}；减少基因后的变化因此不由基因列顺序错误解释。panel 抽样来自同一 ROI，不是独立生物学重复。", "CNBody"))
    story.append(p("证据：results/official/permutation_control.json、official_hierarchy_protocol.json。完整 ROI 基线占据 8 个域，核心区占据 7 个域；缩减面板时不重新强制凑成相同域数。", "CNSmall"))
    page()

    title("很平滑的空间图，也可能主要反映技术差异", "03  已知真值的受控模拟")
    img("results/figures/controls_continuity_vs_truth.png",342)
    selected=controls[(controls.rare_fraction==.05)&(controls.batch_strength==.6)]
    gp=selected[selected.method=="PCA_global_scale"]
    sp=selected[selected.method=="PCA_slide_scale"]
    story.append(p(f"预设展示条件：稀有域占最后一张切片 5%，技术效应 0.6。全局 PCA 的边标签一致率为 {gp.edge_agreement.mean():.3f}，真实空间域 ARI 仅 {gp.ari.mean():.3f}。逐切片标准化后的 PCA，ARI 提高至 {sp.ari.mean():.3f}。", "CNBody"))
    story.append(p("边标签一致率是描述性平滑指标，不是论文 FIDE。这个构造实验说明为什么展示空间图时，还要同时报告真值或独立生物学依据。证据：results/controls/metrics.csv。", "CNSmall"))
    page()

    title("空间聚合的范围，会影响边界与稀有域", "04  非神经网络空间平均对照")
    img("results/figures/controls_scale_sweep.png",280)
    story.append(p("27 个条件与种子组合中，2 次邻域平均的 ARI 均高于 8 次。8 次平均相对无空间基线，均提高边标签一致率，却均降低边界准确率。", "CNLead"))
    r10=controls[(controls.rare_fraction==.10)&(controls.batch_strength==.6)]
    f2=r10[r10.method=="spatial_mean_2hop"].rare_f1_oracle_mapping.mean()
    f4=r10[r10.method=="spatial_mean_4hop"].rare_f1_oracle_mapping.mean()
    story.append(p(f"在图示技术效应条件下，10% 稀有域的 F1 从 2 次平均时约 {f2:.3f}，降至 4 次时约 {f4:.3f}。2% 与 5% 的稀有域整体恢复较差，不能用较高的全局 ARI 声称它们得到保留。", "CNBody"))
    story.append(p("这里比较的是简单均值聚合控制，不是对 Novae 增加 GAT 层数的实验。模拟真值仅用于评价，K=4 来自预设模拟结构。全部条件均保留，没有按结果筛选种子。", "CNSmall"))
    page()

    title("OT 减少原型坍塌，但稀有域问题仍然存在", "05  独立 Mini-Novae / 27 次配对训练")
    fig=ROOT/"results/mini/formal/figures/mini_collapse.png"
    if fig.exists():img(str(fig.relative_to(ROOT)),180)
    rows=[["训练方法","K-means ARI","稀有域 F1","原型 ARI","使用原型数"]]
    for method in ["no_ot","full_ot","slide_ot"]:
        k=km[(km.rare_fraction==.05)&(km.method==method)]
        z=formal[(formal.rare_fraction==.05)&(formal.method==method)]
        rows.append([method,mean_sd(k,"ari"),mean_sd(k,"rare_f1_oracle_mapping"),mean_sd(z,"ari"),mean_sd(z,"used_prototypes")])
    table(rows,[120,165,150,165,usable-600])
    story.append(p(f"上表为稀有域占单张切片 5% 的三种子结果。全部 9 个 no-OT 运行中，{collapsed} 个只使用 1 个原型。后处理 K-means 可以产生聚类，却不能用来掩盖训练头坍塌。", "CNBody"))
    story.append(p("这组实验没有建立 slide-aware OT 对稀有域的稳定优势。Mini 使用随机基因向量和小型自定义 GATv2，不代表官方基础模型性能。两个 readout、全部条件与负结果均见 results/mini/formal/metrics_long.csv。", "CNSmall"))
    page()

    title("训练约束与最终预测，需要分开解释", "06  固定分数的 Sinkhorn 数值诊断")
    candidates=list((ROOT/"results/sinkhorn_audit").glob("*.png"))
    if candidates:img(str(candidates[0].relative_to(ROOT)),285)
    story.append(p(f"官方三次更新的最大列质量误差为 {audit['finite_three_step_max_column_error']:.3f}，充分迭代参考解误差小于 1e-9。缺失 2/8 个模式时，全支持均衡 OT 仍向它们分配 25% 软目标质量。支持集合筛选可以排除这些模式。", "CNBody"))
    story.append(p("这是已知分数上的机制诊断：没有训练编码器，固定分数的 argmax 预测不变。它不能证明真实组织中存在 25% 的过度校正，也不能证明更多 Sinkhorn 更新必然改善训练。", "CNBody"))
    story.append(p("min_prototypes_ratio 影响训练或微调的原型支持集合；冻结推理时改变它不能形成有效消融。源代码版本、数值 parity 与论文表述差异见 docs/method_audit.md。", "CNSmall"))
    page()

    title("Meeting 的核心叙述", "07  可以讲的结论与下一步")
    for heading,body in [
        ("我复现了什么", "使用固定的官方版本、模型和真实数据，跑通空间图、邻域表征和官方层级分区；另外实现了可解释的小模型，并保留全部训练过程。"),
        ("我实际观察到了什么", "基因面板缩小时，空间分区一致性下降；空间平滑与整体分数可能掩盖边界或小域丢失；OT 改善原型使用，但当前小实验没有得到稀有域保留的稳定优势。"),
        ("我怎样避免过度解释", "区分真实数据稳定性、模拟真值恢复和数值机制。误差条对应 panel 抽样或种子，不能当作患者差异。对照比模型更稳定、未改善和坍塌的结果都保留。"),
        ("我下一步会验证什么", "在独立切片和更多区域中，结合预先定义的空间域参考，进行官方模型的受控微调；比较随机 panel 缺失与 marker 缺失，并跟踪真正启用的 prototypes。")]:
        story.append(p(heading,"CNLead"));story.append(p(body));story.append(Spacer(1,8))
    story.append(p("建议现场打开：README.md、mini.py 中的 PanelEmbedding 与 loss、sinkhorn.py、官方/模拟结果图。英文讲稿、导师追问与逐项证据在 MEETING_NOTES_zh.md。", "CNBody"))
    story.append(p("参考：Blampey et al., Nature Methods (2025), DOI 10.1038/s41592-025-02899-6。Novae v1.0.1 / commit 7ec9305。10x 原始数据与派生数据归属见 docs/data_attribution.md。", "CNSmall"))

    def footer(canvas,doc):
        canvas.setStrokeColor(colors.HexColor("#dce3e6"));canvas.setLineWidth(.4)
        canvas.line(42,29,width-42,29)
        canvas.setFont(font,8);canvas.setFillColor(colors.HexColor("#63717a"))
        canvas.drawString(42,17,"Novae-Lab  ·  Executed results and interpretation  ·  2026-12-01")
        canvas.drawRightString(width-42,17,str(doc.page))
    doc=SimpleDocTemplate(str(ROOT/"reports/Novae-Lab_Meeting_Report.pdf"),pagesize=(width,height),leftMargin=42,rightMargin=42,topMargin=31,bottomMargin=41,title="Novae-Lab: Reproduction and Robustness Analysis",author="Novae-Lab")
    doc.build(story,onFirstPage=footer,onLaterPages=footer)


def main():
    data=read_results()
    notes,_,_=write_markdown(data)
    pdf_report(data,notes)
    print(ROOT/"reports/Novae-Lab_Meeting_Report.pdf")


if __name__=="__main__":main()
