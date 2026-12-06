# Novae-Lab：meeting 讲解与结果

执行日期：2026-12-01。以下数字全部来自已运行的程序。代码、原始 CSV、固定配置、日志、模型 checkpoint 与图均随项目提供。

## 1. 开场应该怎样定位工作

> 我围绕 Novae 做了一套小规模、可复现的分析。我用官方 checkpoint 在真实脑组织上测试基因面板缺失的影响，并独立实现了一个小型 GATv2 与 SwAV 模型，用模拟数据检验训练机制。每一类结果都标明了证据范围。

已完成的范围：官方冻结编码器的真实数据推理、9 个随机基因面板扰动、完整面板重排校验，189 个非神经网络对照运行，27 次 Mini-Novae 训练，以及 10 组 Sinkhorn 分数诊断。

没有做原论文约三千万细胞的基础模型预训练，也没有复现原文所有 benchmark。真实数据只用一张切片的一个固定 ROI，不能据此声称跨患者或跨平台泛化性能。

## 2. 结论一：接受不同 gene panel，不代表结果对缺失基因完全不变

真实数据来自公开 Xenium 小鼠脑切片。整张为 58,231 个细胞、347 个基因；实验保留 1,024 个评估细胞和 263 个邻域缓冲细胞，使用 checkpoint 认识的 327 个基因。对每种保留比例做 3 次随机抽样，固定细胞、空间图和已有表达归一化。误差为 panel 抽样的样本标准差。

| 基因保留比例 | 保留基因数 | 官方表征余弦相似度 | 固定 K-means 8 类 ARI | 固定官方层级分区 ARI |
|---|---:|---:|---:|---:|
| 75% | 245 | 0.949 ± 0.004 | 0.470 ± 0.071 | 0.488 ± 0.043 |
| 50% | 164 | 0.864 ± 0.054 | 0.352 ± 0.045 | 0.354 ± 0.073 |
| 25% | 82 | 0.694 ± 0.135 | 0.197 ± 0.054 | 0.172 ± 0.039 |

ARI 都是与同一种方法的全基因面板输出比较，**不是与生物学真值比较**。官方层级固定在完整 ROI 对应 8 个观测域的 level=9，核心区实际有 7 个域；扰动后不重新调分辨率，因此占据的域数可以变化。K-means 是独立分析用的固定分类头，和官方层级是不同 readout。官方层级与 K=4/8/16 的额外检查属于探索性诊断。

可以讲：

> Panel-invariant 在这里首先保证输入接口和表示维度兼容。我的实验显示，减少输入基因仍然会改变表示与空间分区。只看平均余弦相似度，会低估分区边界和局部邻居结构的变化。

需要完整呈现的对照：表达 PCA 的固定 8 类 ARI 在 75% / 50% / 25% 基因保留时为 0.939 / 0.869 / 0.719，高于这一设置下 Novae 的一致性。PCA 使用完整面板拟合的固定投影，并对缺失基因填充基线均值；它不是与 Novae 同容量的模型，也不衡量相同的微环境信息。该结果只能比较本方案下的稳定性，不能得出 PCA 生物学准确率更高的结论。

代码入口：`scripts/run_official.py`。补充诊断的准确脚本名与参数见 `docs/official_reproduction.md`。

## 3. 结论二：空间分区平滑，不能代替正确性验证

模拟数据有 3 张切片、3 个共有空间域、一个仅出现在最后一张切片的小域。每个数据集 1,728 个细胞、96 个模拟基因。扫描三种稀有域比例和三种技术效应强度，每个条件有三组种子。所有方法在同一条件下看到完全相同的输入。

预先指定的展示条件为稀有域占最后一张切片 5%、技术效应强度 0.6：

| 方法 | 空间边标签一致率 | 与真实空间域的 ARI |
|---|---:|---:|
| 全局标准化 PCA + K-means | 0.977 ± 0.001 | 0.072 ± 0.002 |
| 逐切片标准化 PCA + K-means | 0.756 ± 0.018 | 0.813 ± 0.012 |

这是一个清晰反例：技术差异可以产生非常连续的图，但空间域标签仍然错误。这里的边一致率是自定义描述性指标，不是论文 FIDE。

另一个现象是聚合尺度过大。在 27 个模拟条件与种子组合中，2 次邻域平均的 ARI 全部高于 8 次；8 次平均虽然全部提高了相对无空间基线的边一致率，却全部降低了边界标签准确率。这个观察属于非神经网络空间平均对照，不能直接称为 Novae 的缺陷。

## 4. 结论三：OT 改善原型使用，但没有自动解决稀有域识别

Mini-Novae 独立实现了 gene-panel embedding、局部诱导子图、两层 GATv2、attention pooling、相邻子图配对、SwAV、log-space Sinkhorn 和逐切片原型队列。它有随机初始化的基因向量，没有 scGPT 权重或基础模型预训练。训练对照固定为三种稀有域比例、三组种子、三个方法，共 27 次训练，每次 20 epochs / 300 steps。相同条件下初始 embedding 逐项完全一致。

稀有域占最后一张切片 5% 时，三组种子的完整结果：

| 训练方法 | K-means readout ARI | K-means rare F1 | 原型 readout ARI | 使用原型数 / 16 |
|---|---:|---:|---:|---:|
| no_ot | 0.387 ± 0.320 | 0.033 ± 0.057 | 0.178 ± 0.309 | 1.333 ± 0.577 |
| full_ot | 0.849 ± 0.008 | 0.017 ± 0.007 | 0.444 ± 0.217 | 16.000 ± 0.000 |
| slide_ot | 0.857 ± 0.008 | 0.018 ± 0.009 | 0.341 ± 0.294 | 15.667 ± 0.577 |

全部 9 个 no-OT 运行中，6 个最终只使用 1 个原型。对原型输出和 embedding 后重新 K-means 的结果必须分别报告，否则后者可能掩盖训练头的坍塌。

这组小实验没有建立 slide-aware OT 相对 full OT 的稳定稀有域优势。它不能证明原论文机制无效；它说明在这个模拟器、随机基因表示、有限训练预算和固定超参数下，该机制还不足以恢复小域。需要真实数据上的受控微调、更多独立切片和不同的组织结构设计进一步检验。

## 5. 补充：训练 OT targets 与最终预测有区别

对 10 组已知 cosine 分数做数值诊断，官方版本的 3 次 Sinkhorn 更新最大列质量误差约 0.173；充分迭代的参考解误差小于 1e-9。在缺失 2/8 个模式的构造样本里，全支持均衡 OT 的 soft target 仍给缺失模式约 25% 质量；源代码式 support selection 可以排除它们。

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
