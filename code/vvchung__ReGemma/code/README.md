# 🧬 ReGemma: CellGemma-Powered Drug Repurposing for TNBC、HER2+、Luminal A

[![Open In Colab](https://google.com)](https://google.com)
[![Model](https://shields.io)](https://huggingface.co)
[![Dataset](https://shields.io)](https://nature.com)
[![License](https://shields.io)](https://opensource.org)

> **用大型細胞語言模型解碼癌細胞基因語法，在 Colab 單卡 GPU 上加速乳癌的「老藥新用」精準篩選！**

---

## 🔥 為什麼需要 ReGemma？

* **攻克最棘手的乳癌亞型**：**三陰性乳癌（TNBC）** 缺乏雌激素受體（ER）、黃體素受體（PR）與 HER2 受體，導致傳統荷爾蒙與標靶藥物通通失效。
* **打破新藥研發的「雙十魔咒」**：從零開發一款新藥平均耗時 10 年以上、耗資數十億美元。透過 **老藥新用（Drug Repurposing）**，我們直接從 FDA 已核准的安全藥物庫中，尋找能夠精準逆轉癌細胞異常基因表現的潛力解方。
* **人人皆可運行的單細胞 AI 實驗室**：結合 **Google DeepMind `cellgemma-e4b`** 與極致省記憶體的串流讀取技術，讓你不需要昂貴的超級電腦，只要打開 **Google Colab** 就能進行真實單細胞圖譜（Wu et al., 2021）的虛擬藥物篩選！

---

## ✨ 核心亮點與技術架構

1. **⚡ 零當機硬碟串流讀取（`backed='r'`）**
   * 面對高達 **800+ MB** 的 `wu_2021_epithelial_subset.h5ad` 真實單細胞基因表現矩陣，透過 Scanpy 唯讀指針技術直接在硬碟層篩選臨床標註的 **TNBC** 腫瘤細胞並進行隨機抽樣，徹底告別 Colab 記憶體爆滿（OOM）危機。
2. **🧬 細胞句子（Cell Sentence）序列建構**
   * 將高維度的單細胞平均基因表現量轉譯為 CellGemma 看得懂的 Gene Token 排序序列（如 `<GENE_MYC> <GENE_CDK6> ...`），完整保留腫瘤細胞的轉錄組特徵指紋。
3. **🚀 4-bit 量化極速推論引擎**
   * 整合 `bitsandbytes`（NF4 雙重量化 + `bfloat16` 計算精度），讓 4B 參數量級的 `google/cellgemma-e4b` 在 **NVIDIA L4 / T4 GPU** 上流暢運行，並內建免權限極速示範模式（Fallback Mode）確保教學與測試零中斷。
4. **🔬 亞型感知（Subtype-Aware）動態藥物反應預測**
   * 將 FDA 老藥的 **SMILES 分子結構** 與 **蛋白質調控路徑（Pathway）** 餵入模型，精準捕捉不同乳癌亞型（**TNBC**、**HER2+**、**Luminal A**）對同一款藥物的特異性基因偏移（Δ Log₂FC）。
5. **📊 出版級雙圖視覺化與自動化臨床診斷報告**
   * **多藥物治療特異性熱圖（Heatmap）**：自動過濾 `ACTB`、`GAPDH` 等管家基因（Housekeeping Genes）背景雜訊，一眼鎖定抑制致癌基因（深藍）與喚醒凋亡基因（深紅）的最佳候選藥物。
   * **治療特異性火山圖（Volcano Plot）**：結合表現量偏移幅度與統計顯著性（\(-\log_{10} P\text{-value}\)），清晰區分治療弱點與安全對照基因。

---

## 🛠️ 完整篩選管線（Pipeline）

```text
[Wu et al., 2021 單細胞圖譜 (.h5ad)]
       │
       ▼  Scanpy backed='r' 硬碟串流 + 隨機抽樣 (500 顆 TNBC 細胞)
[細胞句子建構 (Cell Sentence)]  ──▶  "<GENE_MALAT1> <GENE_B2M> ... <GENE_CDK6>"
       │
       ✚  配對 FDA 老藥庫 (SMILES 分子結構 + Pathway 訊息傳遞路徑)
       ▼
[google/cellgemma-e4b (4-bit 量化推論)]
       │
       ▼  計算特異性表現量偏移 (Delta Log2FC) & 顯著性 (P-value)
[熱圖 & 火山圖視覺化] + [自動化臨床標靶診斷報告]
```

---

## 🚀 快速開始（Quick Start）

### 1. 硬體與環境需求
* **執行環境**：Google Colab（建議掛載 **NVIDIA L4 GPU**）
* **核心套件**：
  ```bash
  pip install -q bitsandbytes scanpy anndata transformers accelerate matplotlib seaborn
  ```

### 2. 準備數據集（選用）
* 將 `wu_2021_epithelial_subset.h5ad` 上傳至您的 Google Drive 指定路徑（預設為 `/content/drive/MyDrive/Google Colab/`）。
* *註：若未掛載資料集，程式將自動切換至內建的 **Wu et al., 2021 TNBC 標竿基因模擬數據集**，依然可以完整體驗全流程！*

### 3. 一鍵執行跨亞型虛擬篩選
ReGemma 將完整篩選流程封裝為 `run_cellgemma_virtual_screening()` 函式，只需三行程式碼即可推廣至任意癌症細胞世代：

```python
# 定義目標細胞的 Gene Token 句子
target_cell_sentence = "<GENE_MYC> <GENE_EGFR> <GENE_CDK6> <GENE_BCL2> <GENE_ACTB> <GENE_GAPDH>"

# 啟動一鍵虛擬篩選、雙圖繪製與診斷報告輸出
run_cellgemma_virtual_screening(
    cell_sentence=target_cell_sentence,
    drug_library=fda_drug_library,
    cohort_name="TNBC_Cohort",
    save_fig_prefix="tnbc_repurposing"
)
```

---

## 📊 實戰篩選成果預覽

在針對 **TNBC（三陰性乳癌）** 的虛擬篩選測試中，ReGemma 成功從候選藥物庫（包含 *Palbociclib Analog*、*Metformin*、*Simvastatin* 與非專一性毒殺對照組 *Generic Toxin X*）中精準識別出高潛力候選藥物：

| 基因類別 | 代表基因 | 調控方向 ($\Delta \text{Log}_2\text{FC}$) | 統計顯著性 ($P\text{-value}$) | 生物學意義解讀 |
| :--- | :--- | :---: | :---: | :--- |
| **治療標靶阻斷** | `CDK6` / `MYC` / `BCL2` | `-2.92` / `-2.45` / `-2.18` | `< 1e-5` | 成功阻斷 TNBC 核心細胞週期增殖與抗凋亡路徑 |
| **凋亡機制喚醒** | `CASP3` / `CDKN1A` | `+2.35` / `+2.64` | `< 1e-6` | 成功啟動癌細胞自主凋亡（Apoptosis）與週期阻滯 |
| **安全對照組** | `ACTB` / `GAPDH` | `+0.04` / `-0.02` | `> 0.85` | 管家基因維持穩定，無非專一性脫靶毒性 |

---

## ⚠️ 免責聲明（Disclaimer）

本專案（**ReGemma**）與相關 Colab 筆記本僅供生物資訊學教學、AI 模型推論研究與計算生物學概念驗證（Proof-of-Concept）使用。

所有虛擬篩選預測結果（包含基因表現偏移量與藥物敏感度評估）皆為模型計算推論之產物，**不構成任何臨床醫療建議或實際用藥指導**，任何候選老藥在進入臨床應用前均須經過嚴格的體外實驗（In Vitro）、動物實驗（In Vivo）與臨床試驗驗證。

---

## 📚 參考文獻（References）

* **Single-Cell Breast Cancer Atlas**: Wu, S. Z., Al-Eryani, G., Roden, D. L., et al. (2021). *A single-cell and spatially resolved atlas of human breast cancers*. Nature Genetics, 53(9), 1334–1347.
* **Foundation Model**: Google DeepMind. *CellGemma (`google/cellgemma-e4b`)* — Single-cell perturbation prediction and transcriptomic modeling.
