# 🧬 CellGemma Local Studio & Zero-PyTorch Vulkan SDK

[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-10b981.svg)](LICENSE)
[![Base Model](https://img.shields.io/badge/Base%20Model-google%2Fcellgemma--e4b-3b82f6.svg)](https://huggingface.co/google/cellgemma-e4b)
[![Acceleration](https://img.shields.io/badge/GPU-Vulkan%20%7C%20Intel%20Arc%20%7C%20AMD%20%7C%20NVIDIA-8b5cf6.svg)](https://github.com/ggml-org/llama.cpp)
[![Dependencies](https://img.shields.io/badge/Dependencies-numpy%20%2B%20httpx%20(0%20PyTorch)-f59e0b.svg)](requirements.txt)

> **외장 NVIDIA GPU나 2.5GB짜리 무거운 PyTorch 설치 없이, 일반 노트북/PC(내장 Intel Arc · AMD · NVIDIA Vulkan GPU)에서 Google DeepMind의 단일세포 유전자 섭동 파운데이션 모델 `CellGemma (E4B)`를 100% 오프라인·독립 폴더로 구동하는 경량 로컬 스튜디오 & Python SDK입니다.**
>
> Run **Google DeepMind's CellGemma (`google/cellgemma-e4b`)** locally on everyday laptops & workstations via **Vulkan GPU acceleration** + **Pure-NumPy Stage-2 `ExpressionDecoders`** — with **0 MB idle RAM**, **zero PyTorch/CUDA bloat**, and **zero `~/.cache/huggingface` pollution**.

---

## ✨ 핵심 특징 (Key Highlights)

1. **외장 NVIDIA GPU 불필요 — 내장 그래픽(Intel Arc / AMD / NVIDIA Vulkan) 완벽 가속**
   - 원본 PyTorch `bfloat16` (`15.6 GB`, 구동 시 약 `19 GB` RAM/VRAM 점유) 대신, 검증된 **`Q6_K` GGUF (`6.80 GB`)** 와 `llama.cpp` **Vulkan** 백엔드를 결합하여 32GB RAM 노트북(내장 `Intel Arc Graphics`)에서도 스왑 병목 없이 쾌적하게 추론합니다.
2. **3대 양자화·토크나이저 함정 완벽 해결 (Lossless Biological Fidelity)**
   - **`USER_DEFINED` 20,256개 인간 유전자 토큰 보존:** 일반 GGUF 변환 시 `MYC`, `GAPDH` 등 20,096개 유전자 심볼이 서브워드로 쪼개져 입력 토큰이 `4,484` ➔ `7,272`개로 왜곡되는 문제를 해결(Hugging Face 원본 토크나이저와 `253/253` 프롬프트 100% 일치).
   - **초기 15개 오버플로우 민감 레이어 `BF16` 유지 (`NaN` 방지):** 초기 FFN Down-Projection 활성값이 $3 \times 10^7$까지 치솟아 일반 `FP16`/`INT8` 변환 시 `NaN`이 출력되는 현상을 막기 위해 핵심 15개 텐서(`blk.{0-9,11,12,13}.ffn_down`, `blk.{16,23}.proj`)를 `BF16`으로 보존했습니다(원본 `BF16` 대비 잔차 Pearson `0.528` vs `0.543` — 통계적 오차 범위 내 동일).
   - **Stage 2 `BatchNorm1d` 길이 보정 (`max_new_tokens=2048`):** `ExpressionDecoder`가 학습 시 기대하는 전체 잔차 유전자 리스트 분포를 유지하여 Log-Fold Change(LFC) 부호 반전을 방지합니다.
3. **Zero-PyTorch 순수 NumPy Stage 2 디코더 (`< 2 ms`)**
   - Google DeepMind 공식 13종 데이터셋 전용 `ExpressionDecoder` (`.safetensors`)를 직접 파싱하여 순수 `float32` `NumPy` 행렬 연산으로 `18,000~19,720`개 전체 인간 유전자 발현량과 LFC를 2밀리초 이내에 복원합니다.
4. **평상시 RAM 점유율 `0 MB` & 100% 단일 폴더 격리**
   - 상주 백그라운드 데몬 없이 예측 실행 시에만 엔진을 로드하고, **완료 즉시 프로세스를 종료해 GPU/RAM을 100% 반환**합니다. 모든 가중치와 데이터는 이 폴더 내부(`models/`, `data/`, `engine/`)에만 저장됩니다.

---

## 🏗️ 2단계 추론 아키텍처 (Two-Stage Architecture)

```mermaid
flowchart LR
    A["🧪 섭동 조건 입력<br/>Drug (SMILES, 농도)<br/>CRISPRi/a · Cytokine"] --> B["🧬 Control Cell + Mean Shift<br/>상위 1,000개 발현 유전자<br/>Gemma 4 Turn 프롬프트 조립"]
    B --> C["⚡ Stage 1: CellGemma E4B (Q6_K)<br/>llama.cpp Vulkan GPU 가속<br/>20,256 Gene Vocabulary"]
    C --> D["📜 순위화 잔차 유전자 시퀀스<br/>+HSP90AA1 -MDM2 +H1-0 ..."]
    D --> E["🔢 Stage 2: NumpyExpressionDecoder<br/>13종 .safetensors 직접 로드<br/>BatchNorm1d + 3xMLP + ELU Clamp"]
    E --> F["📊 전장 유전자 전사체 복원<br/>18,238 ~ 19,720 Genes<br/>Predicted Expr & Total LFC (CSV/UI)"]
```

---

## 🚀 원클릭 설치 및 빠른 시작 (Quick Start)

### 1. 저장소 클론 및 최소 패키지 설치
Python 3.10+ 환경에서 단 2개의 경량 패키지(`numpy`, `httpx`)만 설치합니다:

```bash
git clone https://github.com/sunjongos/cellgemma.git
cd cellgemma
pip install -r requirements.txt
```

### 2. 모델 가중치 · Vulkan 엔진 · 13종 디코더 자동 다운로드
아래 명령어 한 줄로 `llama.cpp` Windows Vulkan 엔진, 공식 13종 Stage-2 `ExpressionDecoder` (`~110 MB`), 그리고 검증된 `CellGemma E4B Q6_K` (`6.80 GB`)를 현재 폴더 내부로 자동 다운로드합니다:

```bash
python download_assets.py
```
> **고성능 GPU 옵션:** 16GB+ VRAM 워크스테이션에서는 `python download_assets.py --quant Q8_0` (`8.58 GB`) 또는 `--quant BF16` (`15.48 GB`)을 선택할 수 있습니다.

### 3. 로컬 웹 스튜디오 실행 (Perturbation Studio Web UI)
Windows에서는 `run_studio.bat`를 더블클릭하거나 터미널에서 실행합니다:

```bash
python studio_server.py
```
- 브라우저에서 **`http://127.0.0.1:8765`** 가 자동으로 열립니다.
- 약물(이름, Canonical SMILES, 투여 농도), CRISPR 유전자 억제/활성화(`MYC`, `TP53`, `KRAS` 등), 사이토카인 자극(`IFNG` 등)을 선택해 실행하고, **`🧹 엔진 메모리 즉시 해제`** 버튼이나 자동 해제 옵션으로 언제든 노트북 RAM을 비울 수 있습니다.

---

## 💻 CLI 및 Python SDK 사용법

### 1) 터미널 CLI (`cellgemma_cli.py`)

```bash
# 1. 로컬 설치 무결성 점검
python cellgemma_cli.py status

# 2. 저분자 항암제 약물 섭동 예측 (Panobinostat 0.5 uM -> Tahoe 암세포주 19,720개 유전자 복원)
python cellgemma_cli.py drug \
  --name Panobinostat \
  --smiles "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1" \
  --conc "0.5 uM" \
  --dataset tahoe \
  --out outputs/panobinostat_tahoe.csv

# 3. CRISPRi 유전자 넉다운 예측 (MYC 억제 -> K562 백혈병 세포주 18,238개 유전자 복원)
python cellgemma_cli.py crispr \
  --gene MYC \
  --mode knockdown \
  --dataset k562 \
  --out outputs/myc_knockdown_k562.csv

# 4. 사이토카인 면역 자극 예측 (IFNG -> Parse PBMC 면역세포)
python cellgemma_cli.py crispr \
  --gene IFNG \
  --mode cytokine \
  --dataset parse

# 5. End-to-End 통합 검증 테스트 (실행 후 RAM 자동 반환)
python cellgemma_cli.py test
```

### 2) Python SDK (`cellgemma_engine.py`)

```python
from cellgemma_engine import CellGemmaRunner

runner = CellGemmaRunner()

# CRISPR 유전자 억제 프롬프트 자동 생성 (공식 Gene Knowledge Graph 문장 결합)
pert_prompt = runner.format_gene_perturbation("MYC", mode="knockdown")

result = runner.predict(
    dataset="k562",
    perturbation_text=pert_prompt,
    cell_idx=0,
    max_new_tokens=2048,
    auto_stop=True,  # 추론 직후 llama-server 즉시 종료 (RAM 100% 반환)
)

top = result.top_changes(k=5)
print("Top Upregulated:", [x["gene"] for x in top["upregulated"]])
print("Top Downregulated:", [x["gene"] for x in top["downregulated"]])
```

---

## 📚 지원되는 13종 공식 Stage-2 `ExpressionDecoder`

| 카테고리 | 디코더 이름 (`--dataset`) | 대상 세포 및 실험 플랫폼 |
| :--- | :--- | :--- |
| **저분자 화합물 / 약물**<br/>*(Small Molecules)* | `tahoe` | 단일세포 암세포주 대규모 약물 스크리닝 (Tahoe-100M) |
| | `sciplex` | 단일세포 다중 화합물 투여 스크린 (SciPlex) |
| | `emeraldbay` | 단일세포 저분자 약물 전사체 반응 |
| | `l1000` | LINCS L1000 벌크 약물 전사체 프로파일 |
| **유전자 편집 / CRISPR**<br/>*(Genetic Perturbations)* | `k562` | 만성 골수성 백혈병 세포주 CRISPRi (`Nadig/Replogle`) |
| | `hepg2` | 간세포암 세포주 CRISPRi (`Nadig/Replogle`) |
| | `jurkat` | T세포 급성 백혈병 세포주 CRISPRi (`Nadig/Replogle`) |
| | `rpe1` | 정상 망막색소상피 세포주 CRISPRi (`Nadig/Replogle`) |
| | `norman` | 단일 및 조합형(Combinatorial) CRISPRa 유전자 활성화 |
| | `vcc` | Virtual Cell Challenge CRISPR 섭동 데이터셋 |
| **면역 / 임상 단일세포**<br/>*(Cytokines & Clinical)* | `parse` | 인간 말초혈액 단핵구(PBMC) 사이토카인 자극 |
| | `dong` | 면역 세포 사이토카인 반응 |
| | `tisch` | 종양 미세환경(TME) 임상 단일세포 전사체 |

---

## 🧪 실측 검증 결과 (`Intel Core Ultra 7 155H` · `32GB RAM` · 내장 `Intel Arc Graphics`)

외장 NVIDIA GPU가 전혀 없는 Windows 11 노트북 환경에서 직접 측정한 실제 출력입니다:

- **Test 1 — `Panobinostat (0.5 uM)` on `tahoe` (`19,720` genes reconstructed):**
  - 상위 발현 증가(`+GENE`): `HSP90AA1` (`LFC +0.220`), `AREG` (`+0.140`), `CALM2` (`+0.140`), `ARL6IP1` (`+0.137`), `H3-3B` (`+0.113`), `H1-0` (`+0.111`)
  - 상위 발현 감소(`-GENE`): `FNDC3B` (`LFC -0.256`), `CA12` (`-0.204`), `MDM2` (`-0.196`), `PTK2` (`-0.185`), `GRB10` (`-0.170`), `PTPRJ` (`-0.168`)
- **Test 2 — `MYC` CRISPRi Knockdown on `k562` (`18,238` genes reconstructed):**
  - 상위 발현 증가(`+GENE`): `GYPB`, `BLVRB`, `ALAS2`, `SLC25A37`, `HBZ` *(적혈구 분화 경로 유전자 정확히 재현)*
  - 상위 발현 감소(`-GENE`): `PAICS`, `PSMG1`, `TOMM40`, `C1QBP`, `NOLC1`, `VIM` *(리보솜 생합성 및 증식 경로 유전자 억제 재현)*
- **메모리 반환 검증:** 테스트 종료 직후 상주 프로세스 `0개`, 시스템 가용 물리 RAM `12.19 GB` 즉시 회복 확인.

---

## ☁️ 대량 배치 스크리닝용 Google Colab 노트북

수백 개 약물 후보군을 원본 무압축 **`bfloat16` (`15.6 GB`)** 가중치로 클라우드 GPU(`L4` / `A100` / `T4`) 또는 Cloud TPU에서 초고속 배치 처리하고 결과를 Google Drive로 자동 회수하려면 동봉된 **`cellgemma_colab_cloud.ipynb`** 를 Google Colab에 업로드하여 실행하세요.

---

## 📂 저장소 구조 (Repository Layout)

```text
cellgemma/
├── cellgemma_engine.py          # Stage 1 (Vulkan LLM) + Stage 2 (Pure-NumPy Safetensors Decoder) 코어 SDK
├── cellgemma_cli.py             # 약물(drug) · 유전자(crispr) · 통합검증(test) CLI 도구
├── studio_server.py             # 로컬 웹 스튜디오 서버 (http://127.0.0.1:8765, 무의존성)
├── run_studio.bat               # Windows 원클릭 웹 스튜디오 런처
├── download_assets.py           # Vulkan 엔진 + 13종 디코더 + GGUF 가중치 원클릭 설치 스크립트
├── cellgemma_colab_cloud.ipynb  # Google Colab Cloud GPU/TPU 원본 BF16 대량 스크리닝 노트북
├── requirements.txt             # 최소 패키지 명세 (numpy, httpx)
├── LICENSE                      # Apache License 2.0
├── engine/                      # [자동 다운로드] llama.cpp Vulkan 바이너리
├── models/                      # [자동 다운로드] cellgemma-e4b-Q6_K.gguf (6.80 GB)
└── data/                        # [자동 다운로드] 13종 decoders/*, controls_sample.json, kg_sentences.json
```

---

## ⚠️ 연구용 면책 조항 및 출처 (Disclaimer & Credits)

- **연구 전용 (Research Use Only):** CellGemma의 예측 결과는 실험실 검증(Wet-lab validation)을 위한 생물학적 가설 생성 도구이며, 임상 진단·환자 진료·의학적 의사결정에 직접 사용할 수 없습니다.
- **Credits & License:**
  - Foundation Model & Stage-2 ExpressionDecoders: [**Google DeepMind (`google/cellgemma-e4b`)**](https://huggingface.co/google/cellgemma-e4b) — Licensed under **Apache 2.0**.
  - `USER_DEFINED` Gene-Token & BF16-Protected GGUF Weights: [**`galinilin/cellgemma-e4b-GGUF`**](https://huggingface.co/galinilin/cellgemma-e4b-GGUF) — Licensed under **Apache 2.0**.
  - Local Vulkan Studio & Zero-PyTorch NumPy Engine: Maintained by **[@sunjongos](https://github.com/sunjongos)** — Licensed under **Apache 2.0**.
