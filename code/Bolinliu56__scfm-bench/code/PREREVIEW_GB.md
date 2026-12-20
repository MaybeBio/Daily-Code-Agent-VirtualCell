# 预审：可能的审稿意见与我们的处理（Genome Biology 版）

> 目的：在投出去之前，把所有能被合理质疑的点自己提出来、给出数据或改写，避免一轮被拒。
> 每条后面标注：稿件中已如何处理（章节/表图），或仍需补的实验。

## A. 方法学质疑（最可能致命）

**A1.「用 PCA 派生的 Leiden 做标签，PCA 当然赢；这不就是你自己造出来的结论？」**
- 这正是论文的论点，不是缺陷。我们把它变成可测量的量：同一批细胞、同一模型，换标签集，Δ 从 −0.089 变为 +0.005（表 2、图 1A/B）。
- 我们同时报告**独立标签**（CELLxGENE curated cell_type，由原作者用 marker 判定，与任何被比方法无关），并用**留一供体**交叉验证（GroupKFold, 4–30 donors）。
- 稿件明确写：两种标签都合法，只报一种就无法区分"模型差"与"模型不同意由基线自己定义的划分"。

**A2.「curated cell_type 也是聚类/marker 来的，循环性只是换了个方向。」**
- 部分成立，已用三条对冲：① donor-held-out（细胞不能靠批次被认出）；② balanced accuracy（类别不均衡不主导）；③ silhouette（几何指标，与标签无关）。
- 结果：balanced accuracy 0.609→0.622，silhouette 0.115→0.155（3/5 数据集 UCE 更高），与 accuracy 结论同向。
- 局限节已写：curated 标注本身深浅不一，且携带供体结构。

**A3.「kNN 准确率太弱，换 metric 结论就变。」**
- 已同时报 silhouette、ARI、balanced accuracy；并且明确指出 **ARI 随模型变大而反向**（R7），建议不要用 ARI 选模型。
- 三个指标方向一致的地方：UCE 在 curated 标签下不劣于 PCA；不一致的地方（ARI）我们如实报告并解释。

**A4.「随机投影 floor 的构造敏感，你自己也承认，那它还能当 floor 吗？」**
- 我们承认并在方法里系统刻画（输入表示、宽度、种子），主表用对 control 最有利的配置（unscaled HVG）。
- 结论只依赖方向：UCE 在 15/15 数据集上高于 floor（均值 +0.078），Geneformer-10M 不能（−0.017，p=0.18）。这个方向对 floor 构造不敏感。

**A5.「30,000 细胞下采样会不会改变结论？」**
- cattle 全量 53,382 细胞复算：PCA 0.960、10M 0.727，与 20,000 子样几乎相同（方法节已写）。
- 下采样是 run-time parity，不是统计需要；每数据集内部所有方法用**同一批细胞**，Δ 是配对量。

**A6.「为什么没有 scGPT / GeneCompass / scFoundation？」**
- 已写：scGPT 依赖 torchtext（PyTorch ≤2.2），在本机 sm_120 上不可用，CPU 版仅用于 tokenisation 对照；GeneCompass 的先验知识张量仓库只提供 LFS 指针。
- 我们覆盖了两个**互相独立**的架构（vocabulary-based Geneformer、protein-based UCE），这是"模型家族"论证的最低要求。
- 局限节建议：后续工作应加入 scGPT。

**A7.「UCE 没跑 cattle/chicken，跨物种结论不完整。」**
- UCE token table 不含这两个物种，方法节已说明。
- cattle/chicken 由 Geneformer 三个尺度覆盖；跨架构重叠在 pig（7 组织）。

## B. 统计质疑

**B1.「没有多重比较校正。」**
- 主终点是预注册式的单一对比：每数据集一个配对 Δ（UCE−PCA），跨数据集用符号检验（P=6×10⁻⁵ 级别）而不是 19 次独立假设检验。
- 每个数据集的 CI 用 donor-clustered bootstrap，明确标注为描述性。

**B2.「把数据集当单位，n=21 太少。」**
- 已写：符号检验是约束条件；n=21 时 sign test 最小可达 P≈1×10⁻⁶。
- 同时给出均值与 95% CI（正态近似），并把两者并列而非只报一个。

**B3.「CI 是细胞级自举，会过窄。」**
- 已改为 **donor-clustered bootstrap**（每数据集 4–30 个 donor），并在方法里说明；细胞级数值只作为对照。

## C. 生物学/范围质疑

**C1.「这只是 benchmark，没有生物学发现，不适合 Genome Biology。」**
- 我们的落点是"跨基因组可迁移性"这一具体问题：哪些物种、哪些组织、在什么条件下预训练嵌入可用。
- 给出的是**阈值**（词表保留 10–25% 时跌到随机投影以下）与**覆盖度**的可操作判据，而不是排行榜。
- 若审稿人坚持，备选：把 ablation 扩到 4 个物种，做成"vocabulary coverage law"。

**C2.「为什么不做 fine-tuning？」**
- 明确写在局限：本文只评估 zero-shot，fine-tuning 会改变比较。
- zero-shot 是被推广的用法（"无需重训即可用于新物种"），也是我们质疑的对象。

**C3.「数据来源混杂（10x 3' vs Smart-seq2）。」**
- Tabula Muris Senis 本身混合两种平台；我们把平台信息保留在 obs，并在 mouse spleen（最小、混合平台）上单独说明其 Δ 最大（−0.203），提示平台异质性会放大差距。
- 这一点是限制，不是混淆：所有方法在同一批细胞上比较。

## D. 写作/呈现层面（投稿前已核对）

1. 摘要中的每个数字都有对应 token，由 `gb_stats.py` 从原始 JSON 重算；`gb_audit.py` 独立复核 42 项断言，全部通过。
2. 表格由 `gb_tables.py` 从 `ledger.csv` 直接生成，无手抄。
3. 图由 `gb_figs.py` 从同一 CSV 生成；图注数字与正文一致。
4. 所有 Δ 都以"UCE − 基线"定义，正=嵌入更好，负=基线更好；正文中每处都标明方向词，避免歧义。
5. 参考文献 18 条，全部为已核对条目；无预印本以外的未发表引用。

## E. 仍需补的（若时间允许）

- [ ] ablation 第三个数据集（mouse marrow）——把"阈值"从 2 个数据集扩到 3 个。
- [ ] curated 标签下的 donor-clustered CI 图（图 1B 加误差棒）。
- [ ] cattle 全量敏感性分析写入补充表（已有数字，未成表）。
- [ ] GitHub 仓库与 Zenodo DOI 更新到本稿（当前 DOI 属另一篇软件论文，需新建）。
