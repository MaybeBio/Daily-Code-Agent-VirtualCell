# 代码快照清单

- 上游仓库: https://github.com/MJTGhasemi/scfm-bench
- 快照日期: 2026-12-13
- 快照 commit: [`d11dd8225a9d`](https://github.com/MJTGhasemi/scfm-bench/commit/d11dd8225a9ddd24a9e19fc25b9aeb304794db59)
- 归档策略: `repo_copy=code` — **代码摘录,不是完整仓库**。保留源码、构建/配置文件、README、文档;数据、二进制、图片、权重不保留。

## 保留 (212 个文件, 2.7 MB)

| 类别 | 文件数 | 大小 |
|---|---:|---:|
| 构建/配置 | 52 | 1.5 MB |
| 源码 | 140 | 757.0 KB |
| 文档 | 17 | 399.0 KB |
| README | 3 | 45.3 KB |

按后缀: `.lock` 3 (1.4 MB)、`.py` 139 (756.1 KB)、`.md` 19 (443.3 KB)、`.yaml` 43 (39.2 KB)、`manifest.json` 1 (34.6 KB)、`Makefile` 1 (9.7 KB)、`pyproject.toml` 3 (6.3 KB)、`无后缀` 1 (1.0 KB)、`.sh` 1 (925 B)、`.yml` 1 (442 B)

> README / 文档中的相对图片与链接已改写为 GitHub 绝对地址。

## 省略 (70 个文件, 8.5 MB)

| 原因 | 文件数 | 大小 |
|---|---:|---:|
| 后缀不在白名单 | 70 | 8.5 MB |

体积最大的省略文件:

| 路径 | 大小 |
|---|---:|
| [`data/splits/d3-ms/iid.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d3-ms/iid.csv) | 1.6 MB |
| [`data/splits/d3-ms/ood.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d3-ms/ood.csv) | 1.5 MB |
| [`data/splits/d2-immune/iid.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d2-immune/iid.csv) | 1.0 MB |
| [`data/splits/d2-immune/ood.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d2-immune/ood.csv) | 1.0 MB |
| [`data/splits/d3-ms/fewshot.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d3-ms/fewshot.csv) | 480.4 KB |
| [`results/summary.parquet`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/results/summary.parquet) | 478.5 KB |
| [`data/splits/d2-immune/fewshot.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d2-immune/fewshot.csv) | 395.0 KB |
| [`data/splits/d1-pancreas/iid.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d1-pancreas/iid.csv) | 384.1 KB |
| [`data/splits/d1-pancreas/ood.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d1-pancreas/ood.csv) | 380.0 KB |
| [`results/archive/b1_cap200.parquet`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/results/archive/b1_cap200.parquet) | 231.9 KB |
| [`docs/figures/label_efficiency.png`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/docs/figures/label_efficiency.png) | 206.1 KB |
| [`data/splits/d1-pancreas/fewshot.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d1-pancreas/fewshot.csv) | 191.0 KB |
| [`scripts/pretraining_overlap/datasets_2023-05-15.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/scripts/pretraining_overlap/datasets_2023-05-15.csv) | 158.3 KB |
| [`results/archive/d1_pre_amendment.parquet`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/results/archive/d1_pre_amendment.parquet) | 120.9 KB |
| [`docs/figures/cost_quality.png`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/docs/figures/cost_quality.png) | 87.2 KB |
| [`docs/figures/per_class.png`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/docs/figures/per_class.png) | 79.8 KB |
| [`docs/figures/robustness_gap.png`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/docs/figures/robustness_gap.png) | 60.4 KB |
| [`scripts/pretraining_overlap/q3.out`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/scripts/pretraining_overlap/q3.out) | 21.7 KB |
| [`scripts/pretraining_overlap/geneformer_v2.out`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/scripts/pretraining_overlap/geneformer_v2.out) | 14.7 KB |
| [`results/analysis/per_class.parquet`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/results/analysis/per_class.parquet) | 13.7 KB |

> 省略规则:普通源码 >2 MB、文档/构建配置 >1 MB(README 与 .ipynb 不设限),或后缀不在白名单(图片/权重/数据表/二进制/通用 .txt/.log/.csv/.json/.xml 等)、以及子模块。需要全文时按上表链接直接取回,或用 git 克隆上游仓库。

> 本清单由 `scripts/archive.py` 每次归档时自动生成并覆盖。
