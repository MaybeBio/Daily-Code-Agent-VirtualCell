# 30a 缓存策略

30a 的缓存位于 `_audit_copies/noise_fix_executor/tmp_91_cache_30a_*`。`tmp_91_cache_30a_fixed` 对应修复版，`tmp_91_cache_30a_legacy` 对应旧规则复现。保留轻量文件可加快后续核对，并能追溯每个噪声对照使用的细胞。

| 文件 | 处理 | 用途 |
| --- | --- | --- |
| `*_spec.json` | 保留 | 记录下游检测器使用的数据集、背景细胞和各案例的细胞索引。 |
| `*_cells.csv` | 保留 | 将矩阵列的零基索引 `idx0` 对应到细胞条码，同时记录原始聚类和背景池成员。 |
| `*_all_counts.mtx` | 检测结束并验收后删除 | 矩阵文件在本次运行中约占 756 MB，可用原始数据和预处理对象重生。运行下游检测器时需要矩阵。 |

在仓库根目录重生修复版缓存：

```powershell
$env:MODE_30A = 'fixed'
Rscript .\_audit_copies\noise_fix_executor\30a_eval_scds_and_export_91cases_fixed.R
```

`30a_eval_scds_and_export_91cases_fixed.R` 是 `scripts/30a_eval_scds_and_export_91cases.R` 的修复副本，目前位于审计目录。脚本会重新生成矩阵、索引和条码文件，也会刷新同一副本目录下的重算输出。需要复现旧规则时，可将 `MODE_30A` 设为 `legacy`。对照某次验收记录时，使用同一轮生成的矩阵、索引和条码。
