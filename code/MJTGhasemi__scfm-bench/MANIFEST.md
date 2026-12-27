# 代码快照清单

- 上游仓库: https://github.com/MJTGhasemi/scfm-bench
- 快照日期: 2026-12-27
- 快照 commit: [`1c9500883632`](https://github.com/MJTGhasemi/scfm-bench/commit/1c95008836325d2ac743ee581145f99e4d0c3da4)
- 归档策略: `repo_copy=code` — **代码摘录,不是完整仓库**。保留源码、构建/配置文件、README、文档;数据、二进制、图片、权重不保留。

## 保留 (287 个文件, 3.6 MB)

| 类别 | 文件数 | 大小 |
|---|---:|---:|
| 构建/配置 | 84 | 1.9 MB |
| 源码 | 179 | 1.1 MB |
| 文档 | 21 | 642.1 KB |
| README | 3 | 59.0 KB |

按后缀: `.lock` 5 (1.7 MB)、`.py` 175 (1.1 MB)、`.md` 23 (700.1 KB)、`.yaml` 71 (72.1 KB)、`manifest.json` 1 (49.5 KB)、`Makefile` 1 (16.1 KB)、`.sh` 4 (10.2 KB)、`pyproject.toml` 5 (8.8 KB)、`无后缀` 1 (1.0 KB)、`.yml` 1 (442 B)

> README / 文档中的相对图片与链接已改写为 GitHub 绝对地址。

## 省略 (102 个文件, 15.7 MB)

| 原因 | 文件数 | 大小 |
|---|---:|---:|
| 后缀不在白名单 | 102 | 15.7 MB |

体积最大的省略文件:

| 路径 | 大小 |
|---|---:|
| [`results/summary.parquet`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/results/summary.parquet) | 2.4 MB |
| [`data/splits/d3-ms/iid.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d3-ms/iid.csv) | 1.6 MB |
| [`data/splits/d3-ms/ood.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d3-ms/ood.csv) | 1.5 MB |
| [`data/splits/d4-pbmc/ood.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d4-pbmc/ood.csv) | 1.1 MB |
| [`data/splits/d2-immune/iid.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d2-immune/iid.csv) | 1.0 MB |
| [`data/splits/d2-immune/ood.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d2-immune/ood.csv) | 1.0 MB |
| [`data/splits/d4-pbmc/test_groups.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d4-pbmc/test_groups.csv) | 872.2 KB |
| [`data/splits/d3-ms/fewshot.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d3-ms/fewshot.csv) | 480.4 KB |
| [`data/splits/d2-immune/fewshot.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d2-immune/fewshot.csv) | 395.0 KB |
| [`data/splits/d1-pancreas/iid.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d1-pancreas/iid.csv) | 384.1 KB |
| [`data/splits/d1-pancreas/ood.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d1-pancreas/ood.csv) | 380.0 KB |
| [`data/splits/d1-donor/f4/ood.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d1-donor/f4/ood.csv) | 378.7 KB |
| [`data/splits/d1-donor/f1/ood.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d1-donor/f1/ood.csv) | 378.5 KB |
| [`data/splits/d1-donor/f3/ood.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d1-donor/f3/ood.csv) | 377.7 KB |
| [`data/splits/d1-donor/f2/ood.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d1-donor/f2/ood.csv) | 375.0 KB |
| [`results/archive/b1_cap200.parquet`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/results/archive/b1_cap200.parquet) | 231.9 KB |
| [`data/splits/d1-donor/f3/test_groups.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d1-donor/f3/test_groups.csv) | 220.6 KB |
| [`docs/figures/label_efficiency.png`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/docs/figures/label_efficiency.png) | 206.1 KB |
| [`data/splits/d4-pbmc/fewshot.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d4-pbmc/fewshot.csv) | 197.1 KB |
| [`data/splits/d1-donor/f3/fewshot.csv`](https://github.com/MJTGhasemi/scfm-bench/raw/HEAD/data/splits/d1-donor/f3/fewshot.csv) | 193.7 KB |

> 省略规则:普通源码 >2 MB、文档/构建配置 >1 MB(README 与 .ipynb 不设限),或后缀不在白名单(图片/权重/数据表/二进制/通用 .txt/.log/.csv/.json/.xml 等)、以及子模块。需要全文时按上表链接直接取回,或用 git 克隆上游仓库。

> 本清单由 `scripts/archive.py` 每次归档时自动生成并覆盖。
