# 代码快照清单

- 上游仓库: https://github.com/MouYongli/MOSAIC
- 快照日期: 2026-11-29
- 快照 commit: [`a7cc14d199e0`](https://github.com/MouYongli/MOSAIC/commit/a7cc14d199e00cc446b0f3f8c6fe59c9cfec8d1b)
- 归档策略: `repo_copy=code` — **代码摘录,不是完整仓库**。保留源码、构建/配置文件、README、文档;数据、二进制、图片、权重不保留。

## 保留 (172 个文件, 1.6 MB)

| 类别 | 文件数 | 大小 |
|---|---:|---:|
| 构建/配置 | 34 | 801.6 KB |
| 源码 | 113 | 744.8 KB |
| README | 17 | 53.4 KB |
| 文档 | 8 | 49.6 KB |

按后缀: `.lock` 1 (770.5 KB)、`.py` 89 (731.3 KB)、`.md` 24 (101.9 KB)、`.yaml` 28 (26.1 KB)、`.sh` 23 (12.8 KB)、`pyproject.toml` 1 (1.9 KB)、`.yml` 1 (1.4 KB)、`无后缀` 1 (1.0 KB)、`.ipynb` 1 (767 B)、`setup.cfg` 1 (720 B)、`Makefile` 1 (620 B)、`.ini` 1 (420 B)

> README / 文档中的相对图片与链接已改写为 GitHub 绝对地址。

## 省略 (9 个文件, 4.7 MB)

| 原因 | 文件数 | 大小 |
|---|---:|---:|
| 后缀不在白名单 | 9 | 4.7 MB |

体积最大的省略文件:

| 路径 | 大小 |
|---|---:|
| [`resources/gene_maps/gene_map_tp10k.csv`](https://github.com/MouYongli/MOSAIC/raw/HEAD/resources/gene_maps/gene_map_tp10k.csv) | 2.5 MB |
| [`scripts/data/preprocessing/HGNC_database.txt`](https://github.com/MouYongli/MOSAIC/raw/HEAD/scripts/data/preprocessing/HGNC_database.txt) | 2.2 MB |
| [`.gitignore`](https://github.com/MouYongli/MOSAIC/raw/HEAD/.gitignore) | 3.7 KB |
| [`.env.example`](https://github.com/MouYongli/MOSAIC/raw/HEAD/.env.example) | 1.9 KB |
| [`scripts/data/download/cellxgene/query_list.txt`](https://github.com/MouYongli/MOSAIC/raw/HEAD/scripts/data/download/cellxgene/query_list.txt) | 67 B |
| [`data/cellxgene`](https://github.com/MouYongli/MOSAIC/raw/HEAD/data/cellxgene) | 23 B |
| [`results`](https://github.com/MouYongli/MOSAIC/raw/HEAD/results) | 22 B |
| [`data/3ca`](https://github.com/MouYongli/MOSAIC/raw/HEAD/data/3ca) | 17 B |
| [`models/deepsc/gene_vocab.json`](https://github.com/MouYongli/MOSAIC/raw/HEAD/models/deepsc/gene_vocab.json) | 0 B |

> 省略规则:普通源码 >2 MB、文档/构建配置 >1 MB(README 与 .ipynb 不设限),或后缀不在白名单(图片/权重/数据表/二进制/通用 .txt/.log/.csv/.json/.xml 等)、以及子模块。需要全文时按上表链接直接取回,或用 git 克隆上游仓库。

> 本清单由 `scripts/archive.py` 每次归档时自动生成并覆盖。
