# scBERT 复现：单细胞转录组预训练模型

> 论文复现项目 | 原文：Yang et al., *scBERT as a large-scale pretrained deep language model for cell type annotation of single-cell RNA-seq data*, **Nature Machine Intelligence 2022**

本项目复现了 scBERT——把单细胞基因表达当作"句子"、把基因当作"token"的 BERT 式预训练模型，并跑通了下游的细胞类型注释微调。

## 一、它解决什么问题

单细胞测序能测出每个细胞里上万个基因的表达量，但给这些细胞贴上"这是哪种细胞"的标签非常贵：传统做法每个组织都要重新标注训练。scBERT 的思路是把 NLP 的预训练范式搬过来——先用海量无标签细胞做自监督预训练，再用少量有标签数据微调，从而让一个模型能迁移到不同组织的细胞类型注释任务上。

## 二、方法要点（对应 JD 的"视觉基础模型与大模型在感知领域应用"）

这套范式和视觉基础模型完全同构，输入从像素换成基因：

| 环节 | scBERT 的做法 | 视觉里的对应物 |
|---|---|---|
| 输入切分 | 基因表达按高表达基因排序后切成固定长度序列，每个"词"由一个基因 embedding 表示 | 图像切 patch（ViT） |
| 预训练任务 | 随机 mask 掉一部分基因，预测被 mask 基因的表达等级（masked gene modeling） | MAE / BERT 掩码重建 |
| 骨干网络 | Transformer Encoder 堆叠 | ViT |
| 微调 | 下游加分类头做细胞类型分类 | 线性探测 / 全量微调 |

## 三、运行环境

按你实际复现时的配置填写：

- 操作系统：Windows 10
- Python：`【待填】`
- torch / torchvision：`【待填】`
- CUDA：`【待填】`
- GPU：RTX 3050 Ti Laptop（4GB 显存）

> 4GB 显存跑不动完整规模预训练，这里的做法是 `【待填：缩小模型维度/序列长度，或只跑小批量前向验证】`。

## 四、数据准备

原始数据来自 PanglaoDB 与 10x Genomics 等公开单细胞数据集（详见论文补充材料）。复现时下载的是 `【待填：具体数据集名称与来源】`。

## 五、复现步骤

```bash
# 1. 预训练
python pretrain.py ...

# 2. 微调（细胞类型注释）
python finetune.py ...

# 3. 评估
python eval.py ...
```

> 把上面替换成你实际运行的脚本名和参数。仓库里如果放了精简版脚本，在这里说明入口文件。

## 六、复现结果

- 预训练损失曲线：`【待填】`
- 下游细胞类型分类准确率 / macro F1：`【待填】`（论文报告值：`【待填】`）
- 附图放在 `figures/` 目录

## 七、我遇到的问题和记录

- 显存不足：`【待填：怎么绕过的，比如减小 batch、混合精度、梯度累积】`
- 数据预处理耗时长：`【待填：用了什么办法，比如缓存成 memmap、提前 tokenize】`
- 训练稳定性 / loss 不下降：`【待填】`
- 其他：`【待填】`

## 八、和原始仓库的关系

代码来自论文作者公开仓库 `【待填：仓库地址】`，并非本人原创。本仓库仅记录我的复现过程与结果。原仓库 License：`【待填】`。

## 九、参考

- 论文：Yang et al., Nature Machine Intelligence 2022
