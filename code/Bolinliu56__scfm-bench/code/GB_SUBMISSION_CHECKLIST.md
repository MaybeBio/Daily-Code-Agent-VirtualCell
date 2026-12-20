# Genome Biology 投稿清单与状态（2026-12-14）

## 一、成品文件（`~/Desktop/scfm_bench/GB_submission/`）

| 文件 | 内容 | 状态 |
|---|---|---|
| `manuscript_GB.docx` / `.pdf` | 正文（约 6,970 词）：摘要（结构化）、Background、Results（7 节）、Discussion（5 节）、Conclusions、Methods、Declarations、图注、18 条参考文献、3 张表 | ✅ |
| `Additional_file_1.docx` | S1 全模型全数据集表、S2 独立标签表、S3 消融全表、S4 数字复核说明 | ✅ |
| `cover_letter_GB.docx` | 投稿信（含贡献、为何 GB、可用性、声明） | ✅ |
| `Fig1.pdf/.png` | 19 个数据集在 PCA 派生标签下的 Δ(UCE−PCA)，含供体自举区间 | ✅ |
| `Fig2.pdf/.png` | 10 个数据集在 curated 标签、留一供体下的 Δ，含区间 | ✅ |
| `Fig3.pdf/.png` | 词表消融（人脾、人脂肪） | ✅ |
| `Fig4.pdf/.png` | 规模曲线（畜牧 9 数据集） | ✅ |

源文件：`manuscript_GB_v1.md`、`Additional_file_1.md`、`cover_letter_GB.md`、`figures_gb/`。

## 二、数据与代码

| 项 | 值 |
|---|---|
| GitHub | https://github.com/Bolinliu56/scfm-bench （129 文件，含 `*_pred.npz` 每细胞预测） |
| Zenodo（本版本 v1.1.0） | **10.5281/zenodo.25165123**（v1.2.0，含三组织消融） |
| Zenodo concept DOI | 10.5281/zenodo.25164649 |
| 许可 | MIT（代码）；数据沿用原始许可 |
| 归档内容 | 脚本、每数据集结果 JSON、每细胞预测、生成的三张表 |

## 三、Genome Biology 硬性要求对照

| 要求 | 现状 |
|---|---|
| 结构化摘要（Background / Results / Conclusions） | ✅ |
| 关键词 | ✅ 8 个 |
| 作者、单位、通讯、ORCID | ✅（Bolin Liu 0009-0007-6616-6491） |
| Declarations（伦理、同意、利益、基金、贡献、致谢） | ✅ |
| Data availability | ✅ 全部公开 + 代码 DOI |
| 图：单独文件、≥300 dpi、可读字号 | ✅ PDF + 300 dpi PNG |
| 表：正文内可编辑表格 | ✅ 三张 docx 表格 |
| 参考文献（Vancouver 数字制） | ✅ 18 条，按出现顺序 |
| 字数 | 约 6,900（GB Research 无硬上限） |
| Cover letter | ✅ |
| Additional file | ✅ 单一 docx |

## 四、投稿入口（需要你一次操作）

Genome Biology 走 Springer Nature 的 **SNAPP**（`submission.nature.com`），不是 Editorial Manager。
首次投稿需要在 SNAPP 建账号（邮箱 `2021086000049@nynu.edu.cn`），流程：New submission → Article type: Research → 上传正文 → 上传图（Fig1–4）→ Additional file → 填作者/基金（2027QN051）→ 建议审稿人（可选）→ Approve。

我没有你的 SNAPP 账号，也不建议用自动化去注册（上次 EM 的注册就是被反机器人拦截的）。**你给我账号或让我用邮箱走"设置密码"链接，我可以把上传和填报全做完，只留最后的 Approve 给你。**

## 五、仍可加强（不影响投稿）

1. ✅ **第三个数据集的消融已完成**（小鼠骨髓 100/50/10%）：0.858 → 0.862 → 0.771，10% 时低于随机底线（0.787）。Fig3 与 Table 3 已改为三个组织、两个物种；正文结论相应更新为"三个组织中两个跌破底线，第三个仅剩 0.059 余量"。
2. **cattle 全量敏感性表**：数字已有（PCA 0.960、10M 0.727），可加进 S1 注释。
3. **审稿人建议名单**：需要 3–5 位真实、无利益冲突的专家；我可以按公开文献筛，但姓名与邮箱需要你确认是否合适。

详见 `PREREVIEW_GB.md`（预审十问与逐条应对）。
