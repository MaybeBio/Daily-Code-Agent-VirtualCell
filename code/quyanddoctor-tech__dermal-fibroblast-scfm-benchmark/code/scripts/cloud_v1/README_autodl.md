# GSE163973 云端 24 GB GPU（AutoDL RTX 4090）微调 + scVI 实战手册

本目录 `cloud_finetune_bundle/` 为**单目录自包含、零依赖踩坑**的云端评测包，严格复用本地 GSE163973 **8 类成纤维细胞亚群（`c0, c1, c2, c3, c4, c5, c6, c8`，11,915 细胞）× 6 折 Leave-One-Donor-Out（`KF1–NF3`）** 冻结切分。

**防泄漏与避坑设计**：
- **零测试折泄漏**：微调早停仅使用训练集内部的 1 个验证供体（`KF1→KF2, KF2→KF3, KF3→KF1, NF1→NF2, NF2→NF3, NF3→NF1`），测试供体 100% 盲测；`scVI` 每折仅在 5 个训练供体上拟合 HVG 和 VAE，测试供体通过 `SCVI.load_query_data` 无监督投影。
- **彻底告别依赖地狱**：**无需安装 `flash-attn`、`torchtext`、`scgpt`、`geneformer`、`orbax`**；包内已自带纯 PyTorch 2.x 原生 SDPA（自动启用硬件 FlashAttention-2）版 `scGPT` backbone 与官方 `gc104M` Geneformer V2 排序编码器。
- **结果 100% 对齐本地零样本表**：逐细胞 `oof_*.csv` 保留 `fib.h5ad` 原始行号 `cell`，拉回本地即可直接与 `oof_8.csv` 做配对 Bootstrap 检验。

---

## 一、推荐 AutoDL 机器与基础镜像

- **GPU**：RTX 4090（24 GB 显存，支持原生 `bf16`；单卡约 **25–45 分钟**跑完全部 3 套模型 × 6 折）。
- **基础镜像**：`PyTorch 2.3` 或 `PyTorch 2.5` + `Python 3.10 / 3.12` + `CUDA 12.1 / 12.4`。

---

## 二、需上传的文件清单（总体积约 926 MB）

在 AutoDL 数据盘（如 `/root/autodl-tmp/`）下放置 `cloud_finetune_bundle/`，并将本地以下 **3 组文件**按目标结构拷入即可：

```text
/root/autodl-tmp/cloud_finetune_bundle/
├── run_all.sh                                  (本包自带)
├── requirements_autodl.txt                     (本包自带)
├── splits_gse163973_8class_6fold.json          (本包自带，已冻结)
├── common_gse163973.py                         (本包自带)
├── run_scvi_lr_6fold.py                        (本包自带)
├── run_scgpt_finetune.py                       (本包自带)
├── run_geneformer_v2_finetune.py               (本包自带)
├── summarize_cloud_results.py                  (本包自带)
├── data/
│   └── fib.h5ad                                ← 上传 ① (287 MB)
└── models/
    ├── Geneformer-V2-104M/
    │   ├── config.json                         ← 上传 ②-a (<1 KB)
    │   └── model.safetensors                   ← 上传 ②-b (398 MB)
    ├── geneformer_dicts/
    │   ├── token_dictionary_gc104M.pkl         ← 上传 ②-c (0.4 MB)
    │   └── gene_median_dictionary_gc104M.pkl   ← 上传 ②-d (1.5 MB)
    └── scGPT_human/
        ├── args.json                           ← 上传 ③-a (1.3 KB)
        ├── vocab.json                          ← 上传 ③-b (1.3 MB)
        ├── best_model.pt                       ← 上传 ③-c (196 MB)
        └── gene_info.csv                       ← 上传 ③-d (2.4 MB)
```

**本地源文件绝对路径对照（Windows）**：
1. `data/fib.h5ad` ← `<workspace>\bioinfo\geo\fib_h5ad\fib.h5ad`
2. `models/Geneformer-V2-104M/{config.json,model.safetensors}` ← `<workspace>\bioinfo\models\geneformer\Geneformer-V2-104M\`
3. `models/geneformer_dicts/{token_dictionary_gc104M.pkl,gene_median_dictionary_gc104M.pkl}` ← `<workspace>\bioinfo\models\geneformer\geneformer\`
4. `models/scGPT_human/{args.json,vocab.json,best_model.pt,gene_info.csv}` ← `<home>\Downloads\scGPT_human\`

---

## 三、环境安装（3 行，约 2 分钟）

```bash
cd /root/autodl-tmp/cloud_finetune_bundle
pip install -i https://pypi.tuna.tsinghua.edu.cn/simple -r requirements_autodl.txt
chmod +x run_all.sh
```

---

## 四、一键运行（推荐放 `tmux` 后台防断连）

```bash
tmux new -s bench
cd /root/autodl-tmp/cloud_finetune_bundle
./run_all.sh
```

### 常用可选开关
- **切换 LoRA 微调**（对比顶层微调 vs LoRA）：
  ```bash
  GF_FT_MODE=lora SCGPT_FT_MODE=lora ./run_all.sh
  ```
- **单独重跑某一模型**（以 Geneformer V2 全参 + 梯度检查点为例）：
  ```bash
  python3 run_geneformer_v2_finetune.py \
    --h5ad data/fib.h5ad --model_dir models/Geneformer-V2-104M --dict_dir models/geneformer_dicts \
    --ft_mode full --grad_checkpoint --batch_size 8 --grad_accum 4 --out_dir outputs/geneformer_v2_ft_full
  ```
- **强制重跑已完成的全部任务**：`FORCE_RERUN=1 ./run_all.sh`

---

## 五、24 GB RTX 4090 预期耗时与显存

| 任务 | 默认微调/投影配置 | 预计峰值显存 | 预计 6 折总耗时 |
| :--- | :--- | :---: | :---: |
| ① `scVI + LR` | 仅训练集 2000 HVG + `n_latent=30` + `load_query_data` | ~1.5–2.5 GB | ~4–6 分钟 |
| ② `scGPT whole-human` | `bf16` + 顶层 4 层 + 3 层分类头（`seq_len=1200`, `bs=32`） | ~6–9 GB | ~8–15 分钟 |
| ③ `Geneformer V2-104M` | `bf16` + 顶层 4 层 + 2 层分类头（`max_len=2048`, `bs=16×2`） | ~11–16 GB | ~15–25 分钟 |

> 若显存紧张（如改租 16 GB 卡），给 Geneformer 加上 `--grad_checkpoint --batch_size 8 --grad_accum 4` 即可压至 `<8 GB`。

---

## 六、跑完后下载回本地的文件

仅需打包下载 `outputs/` 目录（不足 5 MB）：
- `outputs/cloud_benchmark_summary.csv` / `.md`（3 模型总对比表）
- `outputs/scvi_lr/{results_scvi_lr_6fold.csv, oof_scvi_lr_6fold.csv, summary_scvi_lr_6fold.json}`
- `outputs/scgpt_whole_ft/{results_scgpt_whole_ft_*.csv, oof_scgpt_whole_ft_*.csv, summary_scgpt_whole_ft_*.json}`
- `outputs/geneformer_v2_ft/{results_geneformer_v2_ft_*.csv, oof_geneformer_v2_ft_*.csv, summary_geneformer_v2_ft_*.json}`
- `outputs/logs/*.log`（完整终端日志）
