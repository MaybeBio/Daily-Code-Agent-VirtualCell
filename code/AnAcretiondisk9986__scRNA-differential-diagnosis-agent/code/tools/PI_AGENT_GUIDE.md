# 隔离版 Pi Agent（`D:\探索\pi-bio`）生信主动鉴别诊断使用指南

本工作区已克隆一份独立的新版 Pi 源码至 `D:\探索\pi-bio`，并通过环境变量 `PI_CODING_AGENT_DIR=D:\探索\.pi-bio-agent` 彻底隔离配置，**完全不干扰你原有的 `E:\Pi-Agent` 与 `~/.pi`**。

---

## 1. 架构说明（科研级盲测隔离）

* **原生 Pi 扩展**：`D:\探索\tools\bio_extension.ts` 为 Pi 注册了 3 个只读本地工具：
  1. `search_db`：检索清洗后的 CellMarker 2.0 (Normal) + PanglaoDB，返回集合大小 `K`、PMID 支持数与 `GIANT_SET_BIAS_RISK` 警告；
  2. `query_expr`：向 `bio_sandbox.sqlite` 主动反查任意正向/负向鉴别基因在该簇中的真实表达（`avg_log_exp`, `pct_in`, `pct_out`, `diff_pct`）；
  3. `top_genes`：查看按特异性（`pct_in - pct_out`）排序的 Top 基因。
* **严格双臂对照（`11_run_pi_benchmark.py`）**：
  * `--mode passive`：传入 `--no-tools --no-extensions`，模拟常规 `GPTCelltype` 单轮静态注释；
  * `--mode agentic`：传入 `--no-builtin-tools --no-extensions -e D:\探索\tools\bio_extension.ts`，禁用 Pi 的读写与终端工具，仅保留上述 3 个生信工具，**物理级杜绝偷看标准答案**；
  * 每次评测均启用 `--no-session --no-context-files --no-skills --no-mcp`，确保 27 例之间零上下文泄漏。

---

## 2. 一键运行 OpenCode GO 双臂对照（PowerShell）

```powershell
cd D:\探索

# 1) 设置你的 OpenCode GO API Key（仅存在当前终端会话，不写入代码）
$env:OPENCODE_API_KEY = "你的-OpenCode-GO-API-Key"

# 2) 查看独立 Pi 识别到的 opencode-go 模型列表
python D:\探索\scripts\11_run_pi_benchmark.py --list-models opencode-go

# 3) 先用 4 个经典难题做冒烟测试（干净CD8+T / 招牌缺失 / B+单核双细胞 / 真实高线粒体濒死细胞）
python D:\探索\scripts\11_run_pi_benchmark.py --mode passive --model opencode-go/qwen4-max --cases clean_C4,dropout_C4,doublet_B_CD14Mono,noise_high_mt_artifact
python D:\探索\scripts\11_run_pi_benchmark.py --mode agentic --model opencode-go/qwen4-max --cases clean_C4,dropout_C4,doublet_B_CD14Mono,noise_high_mt_artifact

# 4) 跑满全部 27 例并一键用 R 统计评分与出图
python D:\探索\scripts\11_run_pi_benchmark.py --mode passive --model opencode-go/qwen4-max
python D:\探索\scripts\11_run_pi_benchmark.py --mode agentic --model opencode-go/qwen4-max
& 'C:\Program Files\R\R-4.5.3\bin\Rscript.exe' --vanilla D:\探索\scripts\12_score_benchmark.R
```

*(你也可以换用 `opencode-go/deepseek-v4.1-flash`、`opencode-go/glm-5.3-flash`、`opencode-go/hy4-flash-free` 等其他 Go 模型做跨模型横向对比！)*

---

## 3. 交互式启动你的独立生信 Pi（方便日后自己魔改源码）

```powershell
# 交互模式启动独立 Pi 并挂载 3 个生信工具：
.\pi-bio-run.ps1 -e D:\探索\tools\bio_extension.ts --model opencode-go/qwen4-max
```

由于 `pi-test.ps1` 通过 Node 24 直接运行 TypeScript 源码，你之后在 `D:\探索\pi-bio\packages\coding-agent\src\` 下修改任何代码或改进 `D:\探索\tools\bio_extension.ts`，都不需要重新打包，保存即生效。
