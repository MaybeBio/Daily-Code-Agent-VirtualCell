# 研究脚本归档 — 虚拟细胞模型交叉评测与移植耐受筛选

研究执行顺序: 04(模型接口与key管理) → 01(真值打分) → 03(逆推与靶态)
→ 02(盲测管线) → 05(验收与报告)。

## 🔑 key 管理现状（已发布）
- 本仓库**零 key 明文**（全仓扫描验证）。批跑脚本从本地 key 文件
  （`orbitcell_keys.txt` / `orbitcell_key.txt`）读取,或设环境变量
  `ORBITCELL_KEYS=k1,k2`。脚本头部注释标注各自的读取方式。
- 原始数据集不随仓库分发,使用各脚本头部注释中的 GEO / 仓库链接,
  或 `deputy_pipeline/download_data.py` 一键重取。

## 数据源速查
- Parse 字典真值: theislab/HumanCytokineDict (mini CSV, 87种/原始90种)
- GSE217762 (Azim 2023, 耐受靶态) / GSE224445 (Bae 2023, 盲测)
- 盲筛结果: `results/orbitcell_crossval/t2v3_blindscreen.json`（仓库内）
