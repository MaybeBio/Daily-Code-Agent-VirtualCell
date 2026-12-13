# 代码快照清单

- 上游仓库: https://github.com/nminusonee/cellgemma-diagnostics
- 快照日期: 2026-12-13
- 快照 commit: [`c22fe48347d7`](https://github.com/nminusonee/cellgemma-diagnostics/commit/c22fe48347d7084908db80c3f99bfe163cc3f94a)
- 归档策略: `repo_copy=code` — **代码摘录,不是完整仓库**。保留源码、构建/配置文件、README、文档;数据、二进制、图片、权重不保留。

## 保留 (23 个文件, 233.3 KB)

| 类别 | 文件数 | 大小 |
|---|---:|---:|
| 源码 | 15 | 152.8 KB |
| 文档 | 4 | 57.5 KB |
| 构建/配置 | 3 | 12.7 KB |
| README | 1 | 10.4 KB |

按后缀: `.py` 15 (152.8 KB)、`.md` 5 (67.9 KB)、`MANIFEST.json` 1 (11.3 KB)、`.yml` 1 (787 B)、`pyproject.toml` 1 (662 B)

> README / 文档中的相对图片与链接已改写为 GitHub 绝对地址。

## 省略 (65 个文件, 22.7 MB)

| 原因 | 文件数 | 大小 |
|---|---:|---:|
| 后缀不在白名单 | 65 | 22.7 MB |

体积最大的省略文件:

| 路径 | 大小 |
|---|---:|
| [`data/raw/controls/tahoe_a549_pb20.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/controls/tahoe_a549_pb20.json) | 2.7 MB |
| [`data/raw/controls/tahoe_snu423_pb20.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/controls/tahoe_snu423_pb20.json) | 1.5 MB |
| [`data/raw/controls/tahoe_hs578t_pb20.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/controls/tahoe_hs578t_pb20.json) | 1.5 MB |
| [`data/raw/controls/tahoe_katoiii_pb20.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/controls/tahoe_katoiii_pb20.json) | 1.5 MB |
| [`data/raw/controls/tahoe_lovo_pb20.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/controls/tahoe_lovo_pb20.json) | 1.5 MB |
| [`data/raw/controls/tahoe_ht29_pb20.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/controls/tahoe_ht29_pb20.json) | 1.5 MB |
| [`data/raw/controls/tahoe_loximvi_pb20.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/controls/tahoe_loximvi_pb20.json) | 1.5 MB |
| [`data/raw/controls/tahoe_hs766t_pb20.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/controls/tahoe_hs766t_pb20.json) | 1.4 MB |
| [`data/raw/controls/tahoe_colo205_pb20.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/controls/tahoe_colo205_pb20.json) | 1.4 MB |
| [`data/raw/controls/dong_pbmc3k_cd8_pb15.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/controls/dong_pbmc3k_cd8_pb15.json) | 1.0 MB |
| [`data/raw/runs/tahoe_r13_decoding_ablation.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/runs/tahoe_r13_decoding_ablation.json) | 597.6 KB |
| [`data/raw/runs/tahoe_r01_a549_screen.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/runs/tahoe_r01_a549_screen.json) | 424.5 KB |
| [`data/raw/runs/tahoe_r02_dose_lovo.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/runs/tahoe_r02_dose_lovo.json) | 393.0 KB |
| [`data/raw/runs/dong_direct_ood_perturbations.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/runs/dong_direct_ood_perturbations.json) | 332.8 KB |
| [`data/raw/runs/rollout_v4_pb20.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/runs/rollout_v4_pb20.json) | 321.4 KB |
| [`data/raw/runs/rollout_v3.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/runs/rollout_v3.json) | 320.6 KB |
| [`data/raw/runs/rollout_v2.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/runs/rollout_v2.json) | 320.3 KB |
| [`data/raw/runs/rollout_v1.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/runs/rollout_v1.json) | 312.9 KB |
| [`figures/fig1_calibration_and_ranking_collapse.png`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/figures/fig1_calibration_and_ranking_collapse.png) | 286.2 KB |
| [`data/raw/runs/tahoe_r11_pb20_expansion.json`](https://github.com/nminusonee/cellgemma-diagnostics/raw/HEAD/data/raw/runs/tahoe_r11_pb20_expansion.json) | 284.0 KB |

> 省略规则:普通源码 >2 MB、文档/构建配置 >1 MB(README 与 .ipynb 不设限),或后缀不在白名单(图片/权重/数据表/二进制/通用 .txt/.log/.csv/.json/.xml 等)、以及子模块。需要全文时按上表链接直接取回,或用 git 克隆上游仓库。

> 本清单由 `scripts/archive.py` 每次归档时自动生成并覆盖。
