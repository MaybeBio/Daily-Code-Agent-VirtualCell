# 代码快照清单

- 上游仓库: https://github.com/Ori-Replication/Ripple
- 快照日期: 2026-12-13
- 快照 commit: [`1951a01b23d4`](https://github.com/Ori-Replication/Ripple/commit/1951a01b23d4a0d37f8c1e9d0568c3920458ec28)
- 归档策略: `repo_copy=code` — **代码摘录,不是完整仓库**。保留源码、构建/配置文件、README、文档;数据、二进制、图片、权重不保留。

## 保留 (26 个文件, 376.1 KB)

| 类别 | 文件数 | 大小 |
|---|---:|---:|
| 源码 | 23 | 366.7 KB |
| README | 1 | 8.1 KB |
| 文档 | 1 | 1.0 KB |
| 构建/配置 | 1 | 282 B |

按后缀: `.py` 19 (356.7 KB)、`.sh` 4 (10.0 KB)、`.md` 1 (8.1 KB)、`无后缀` 1 (1.0 KB)、`.txt` 1 (282 B)

> README / 文档中的相对图片与链接已改写为 GitHub 绝对地址。

## 省略 (22 个文件, 98.3 MB)

| 原因 | 文件数 | 大小 |
|---|---:|---:|
| 后缀不在白名单 | 22 | 98.3 MB |

体积最大的省略文件:

| 路径 | 大小 |
|---|---:|
| [`data/benchmark/ood_rpe1_full_903.jsonl`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/benchmark/ood_rpe1_full_903.jsonl) | 19.0 MB |
| [`data/rl/train_unified_gene_drug.parquet`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/rl/train_unified_gene_drug.parquet) | 15.0 MB |
| [`data/benchmark/ood_jurkat_full_878.jsonl`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/benchmark/ood_jurkat_full_878.jsonl) | 12.1 MB |
| [`data/metadata/gene_with_protein_product.txt`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/metadata/gene_with_protein_product.txt) | 9.1 MB |
| [`data/sft/sft_stage1_world_knowledge.parquet`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/sft/sft_stage1_world_knowledge.parquet) | 8.9 MB |
| [`data/benchmark/drug_ood_cl_full_584.jsonl`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/benchmark/drug_ood_cl_full_584.jsonl) | 8.1 MB |
| [`data/sft/sft_stage2_dual_modality.parquet`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/sft/sft_stage2_dual_modality.parquet) | 6.8 MB |
| [`data/train_denoised/v3_drug_train_denoised.jsonl.gz`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/train_denoised/v3_drug_train_denoised.jsonl.gz) | 6.2 MB |
| [`data/benchmark/drug_unseen_full_400.jsonl`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/benchmark/drug_unseen_full_400.jsonl) | 5.0 MB |
| [`data/train_denoised/v3_gene_train_denoised.jsonl.gz`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/train_denoised/v3_gene_train_denoised.jsonl.gz) | 3.6 MB |
| [`data/benchmark/test_hct116_160.jsonl`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/benchmark/test_hct116_160.jsonl) | 1.4 MB |
| [`data/benchmark/val_hct116_120.jsonl`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/benchmark/val_hct116_120.jsonl) | 1.1 MB |
| [`assets/fig1_overview.png`](https://github.com/Ori-Replication/Ripple/raw/HEAD/assets/fig1_overview.png) | 717.7 KB |
| [`data/rl/val_unified_gene120_drug60.parquet`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/rl/val_unified_gene120_drug60.parquet) | 399.3 KB |
| [`paper/paper_numbers.json`](https://github.com/Ori-Replication/Ripple/raw/HEAD/paper/paper_numbers.json) | 316.3 KB |
| [`data/metadata/v3_drug_gene_freq_clean.json`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/metadata/v3_drug_gene_freq_clean.json) | 283.0 KB |
| [`data/metadata/v3_gene_freq_clean.json`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/metadata/v3_gene_freq_clean.json) | 213.8 KB |
| [`data/metadata/v3_tahoe_control_top200.json`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/metadata/v3_tahoe_control_top200.json) | 25.8 KB |
| [`data/metadata/v3_gene_control_top200.json`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/metadata/v3_gene_control_top200.json) | 15.4 KB |
| [`data/sft/dataset_audit.json`](https://github.com/Ori-Replication/Ripple/raw/HEAD/data/sft/dataset_audit.json) | 4.1 KB |

> 省略规则:普通源码 >2 MB、文档/构建配置 >1 MB(README 与 .ipynb 不设限),或后缀不在白名单(图片/权重/数据表/二进制/通用 .txt/.log/.csv/.json/.xml 等)、以及子模块。需要全文时按上表链接直接取回,或用 git 克隆上游仓库。

> 本清单由 `scripts/archive.py` 每次归档时自动生成并覆盖。
