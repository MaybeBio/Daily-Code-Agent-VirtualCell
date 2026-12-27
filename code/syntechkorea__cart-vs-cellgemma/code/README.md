<div align="center">

# CAR-T Reverse-Translational Virtual Screening

**임상 비반응 CAR-T 단일세포 데이터에서 출발해, Google DeepMind CellGemma로 탈진 극복 유전자 편집·사이토카인 후보를 사전 선별**

[![Python](https://img.shields.io/badge/Python-3.12-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![Model](https://img.shields.io/badge/Model-CellGemma_E4B_(MLX)-0F766E?style=flat-square)](https://huggingface.co/google/cellgemma-e4b)
[![Dataset](https://img.shields.io/badge/Dataset-GSE151511_(Nature_Medicine_2020)-4F46E5?style=flat-square)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151511)
[![Hardware](https://img.shields.io/badge/Local-Apple_Silicon_(24GB)-1E293B?style=flat-square)](#환경-설정-및-재현)

[문제 정의](#문제-정의-제1원칙으로-본-car-t의-병목) · [핵심 결과](#핵심-결과-요약) · [파이프라인](#파이프라인-개요) · [임상 코호트](#임상-코호트-분석) · [벤치마크](#문헌-기반-벤치마크-검증) · [가상 스크리닝](#역중개-가상-섭동-스크리닝) · [반복 검증](#반복-재현성-검증-n5-및-유전자-근거) · [한계 및 검증](#한계점과-wet-lab-검증-계획) · [실행 방법](#환경-설정-및-재현)

</div>

---

## 문제 정의: 제1원칙으로 본 CAR-T의 병목

CAR-T 치료제가 왜 1회 5~6억 원대에 머물고 고형암에서 번번이 막히는지, 업계 관행 대신 제1원칙(First Principles)으로 분해해 보면 풀어야 할 핵심 병목이 분명해집니다.

| 단계 | 분해 내용 | 결론 |
| :--- | :--- | :--- |
| **1. 전제 의심** | CAR-T는 환자 맞춤형 세포라 원래 비싸고, 좋은 조합은 직접 만들어 쥐에 넣어봐야 안다는 통념을 내려놓음 | 5억 원대 가격표의 대부분은 재료값이 아니라 1:1 체외 배양(ex vivo GMP)과 물류·품질검사 비용 |
| **2. 요소 분해** | 필수 재료는 ① T세포(환자 몸속에 이미 존재, 원가 0원), ② CAR 핵산 설계도(수십만 원), ③ 전달체(벡터/LNP), ④ 탈진 억제·기억 프로그램 4가지 | 제조 공장을 환자 몸 안으로 옮기는 in vivo CAR-T가 비용과 접근성 장벽을 깨는 본질적 대안 |
| **3. 진짜 제약** | ① 혈류 속 T세포 표적 전달, ② 체외 선별 없이 이미 지친 환자 내인성 T세포를 바로 바꿔야 하는 체력 문제, ③ 수십만 개 조합의 탐색 속도 한계 | CAR만 넣어서는 부족하며, 지친 T세포를 기억 세포로 전환할 유전자·사이토카인 조합을 실험 전에 빠르게 좁혀야 함 |
| **4. 재조립** | 임상 비반응 T세포 데이터(역중개)와 가상 세포 모델(`CellGemma`)을 결합해 수백 개 후보를 실험할 만한 소수로 압축 | 본 저장소는 3번 병목(조합 탐색 엔진)을 로컬 Apple Silicon 환경에서 구현·검증한 프로토타입 |

> **연계 저장소**: DNA 영구 편집 없이 저분자 약물로 탈진 CAR-T의 기억 표현형을 되살리는 접근은 [`turritopsis-cart-rejuvenation`](https://github.com/syntechkorea/turritopsis-cart-rejuvenation)에서 다룹니다.

---

## 핵심 결과 요약

> **목적**: 실제 임상 비반응(PD) CAR-T 전사체를 입력으로 넣어, 가상 세포 모델(`CellGemma`)이 실험 전에 유망한 유전자 편집 및 사이토카인 후보를 얼마나 신뢰성 있게 추려내는지 검증했습니다.  
> **검증 원칙**: 신규 후보를 찾기 전에 기존 CAR-T 핵심 문헌에서 입증된 Positive Control 7종과 기억 소실 대조군(`FOXO1` KO)으로 모델 방향성을 먼저 점검하고, Stage 2 연속 수치(LFC)와 디코더 독립 지표(`Stage1Net`)를 교차 확인했습니다.

| 검증 단계 | 대상 및 규모 | 핵심 지표 | 주요 발견 |
| :--- | :---: | :---: | :--- |
| **임상 코호트 (`GSE151511`)** | 8명 (CR 4 · PD 4), 32,460세포 | Stem Δ `+0.138` / Exh Δ `−0.077` | 완전관해군(CR)에서 줄기성·기억 시그니처가 뚜렷하게 우세 |
| **문헌 벤치마크 (Step 4)** | Positive 7종 · Negative 1종 | Mean-Shift `−0.218` → 최대 `+0.031` | `TET2` KO 1위, `NR4A3` KO 2위 / `FOXO1` KO 최하위(`−0.083`) 재현 |
| **2중 KO 시너지 (Step 5)** | 조합 4쌍 (`jurkat` 디코더) | `PRDM1+NR4A3` Exh `−98.6%` | 단독 `PRDM1`·`EGR2` KO의 탈진 상승을 2중 KO로 완충 |
| **신규 후보 스크리닝 (Step 5)** | 단일 KO 8종 · 사이토카인 3종 | `PTPN2` KO `Stage1Net +46` | 디코더 독립 순위 전체 1위; `TGFB1` 임상 전환 1위(`+0.104`) |

<p align="center">
  <img src="https://github.com/syntechkorea/cart-vs-cellgemma/raw/HEAD/figures/fig3_virtual_screen_landscape.png" alt="23개 가상 섭동 스크리닝 전체 맵" width="94%" />
  <br />
  <sub><b>Fig 3. 역중개 가상 섭동 스크리닝 맵 (총 23개 처치)</b> — 임상 비반응(PD) CAR-T 전사체를 완전관해(CR) 방향으로 옮기는 정도(가로축)와 Stemness − Exhaustion 종합 점수(세로축)를 비교한 결과입니다.</sub>
</p>

---

## 파이프라인 개요

```mermaid
flowchart LR
    A["임상 CAR-T scRNA-seq<br/>GSE151511 (32,460 cells)"] --> B["전처리 & Pseudobulk<br/>src/prepare_cart_data.py"]
    B --> C["임상 전환 벡터 산출<br/>CR − PD (18,238 genes)"]
    C --> D["Stage 1: CellGemma LLM<br/>MLX 8-bit (+GENE/−GENE)"]
    D --> E["Stage 2: ExpressionDecoder<br/>jurkat · parse MLP (LFC)"]
    E --> F["벤치마크 & 신규 스크리닝<br/>Stage 1·2 교차 검증"]
```

### 모델 및 데이터셋 구성

- **임상 데이터셋**: [Deng et al., *Nature Medicine* (2020)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151511) — LBCL 환자 CD19 CAR-T(axi-cel) 주입 산물 단일세포 RNA-seq
  - 3개월 PET/CT 기준 완전관해(CR) 4명(`ac05`, `ac08`, `ac09`, `ac12`) vs 질병진행(PD) 4명(`ac03`, `ac04`, `ac11`, `ac22`), QC 통과 총 32,460개 세포
  - CellGemma 공식 전처리 규격(Pseudobulk → 18,238개 Jurkat 단백질 코딩 유전자 정렬 → Library-size 정규화 → `log1p`) 적용
- **Stage 1 추론 엔진**: `galinilin/cellgemma-e4b-MLX-8bit` (`mlx-lm`, 통합 메모리 ~8–9 GB, Apple M6 기준 섭동당 약 41초). 공식 `google/cellgemma-e4b` 프롬프트와 `kg_sentences.json` 지식그래프 문장 사용
- **Stage 2 수치 복원**: 공식 `google/cellgemma-e4b` 사전학습 3층 MLP 디코더(`decoders/jurkat/` 인간 T세포 CRISPR KO용, `decoders/parse/` 인간 면역세포 사이토카인용)

---

## 임상 코호트 분석

> 전처리 스크립트: [`src/prepare_cart_data.py`](https://github.com/syntechkorea/cart-vs-cellgemma/blob/HEAD/src/prepare_cart_data.py) · 요약 결과: [`results/clinical_cohort_summary.json`](https://github.com/syntechkorea/cart-vs-cellgemma/blob/HEAD/results/clinical_cohort_summary.json)

<p align="center">
  <img src="https://github.com/syntechkorea/cart-vs-cellgemma/raw/HEAD/figures/fig1_clinical_cohort.png" alt="임상 CAR-T 코호트 분석" width="94%" />
  <br />
  <sub><b>Fig 1. 임상 CAR-T 주입 산물(GSE151511) 코호트 비교</b> — 완전관해군(CR, 청록)은 비반응군(PD, 빨강)보다 줄기성·기억 시그니처가 높고(<code>0.577 vs 0.439</code>), 탈진·기능저하 시그니처는 낮게 나타납니다(<code>0.297 vs 0.374</code>).</sub>
</p>

| 시그니처 | 대표 마커 유전자 | CR 평균 (n=4) | PD 평균 (n=4) | CR − PD |
| :--- | :--- | :---: | :---: | :---: |
| **Stemness / Memory** | `TCF7`, `LEF1`, `CCR7`, `SELL`, `FOXO1`, `IL7R`, `BACH2` | `0.5774` | `0.4393` | `+0.1381` |
| **Exhaustion / Dysfunction** | `PDCD1`, `HAVCR2`, `LAG3`, `TIGIT`, `TOX`, `PRDM1`, `NR4A3`, `EGR2` | `0.2971` | `0.3739` | `−0.0767` |
| **Tissue-Resident Memory** | `ITGAE`, `CD69`, `ZNF683`, `CXCR6`, `ITGA1`, `RUNX3` | `0.4889` | `0.5309` | `−0.0420` |
| **Effector / Cytotoxicity** | `GZMB`, `PRF1`, `IFNG`, `TNF`, `NKG7`, `GNLY` | `1.4983` | `1.5301` | `−0.0319` |

---

## 문헌 기반 벤치마크 검증

> 벤치마크 스크립트: [`src/run_benchmark.py`](https://github.com/syntechkorea/cart-vs-cellgemma/blob/HEAD/src/run_benchmark.py) · 상세 결과: [`results/step4_benchmark_results.json`](https://github.com/syntechkorea/cart-vs-cellgemma/blob/HEAD/results/step4_benchmark_results.json)

<p align="center">
  <img src="https://github.com/syntechkorea/cart-vs-cellgemma/raw/HEAD/figures/fig2_positive_control_benchmark.png" alt="Positive/Negative Control 벤치마크 결과" width="94%" />
  <br />
  <sub><b>Fig 2. 문헌 검증 타겟 8종 벤치마크</b> — 모든 Positive Control이 Mean-Shift 베이스라인(<code>−0.218</code>)을 크게 앞섰고, <code>TET2</code>·<code>NR4A3</code> KO가 최상위, 기억 마스터 조절자 소실 대조군인 <code>FOXO1</code> KO가 최하위로 분리되었습니다.</sub>
</p>

1. **Mean-Shift 베이스라인 전원 돌파**: 베이스라인(`cos = −0.2178`) 대비 Positive Control 7종 전부가 임상 완전관해(CR) 방향으로 `+0.14 ~ +0.25` 개선되었습니다.
2. **핵심 타겟 1·2위 재현**: `TET2` KO(*Science Advances* 2024; `cos = +0.0309`, `ΔStem = +0.187`, `Stage1Net = +43`)와 `NR4A3` KO(*Sci. Transl. Med.* 2022; `cos = +0.0090`, `ΔStem = +0.212`, `TherScore = +0.198`)가 벤치마크 1·2위를 기록했습니다.
3. **역방향 대조군 검증**: 기억 프로그램 마스터 조절자인 `FOXO1` KO(*Nature* 2024)는 8종 중 가장 낮은 임상 전환도(`cos = −0.0825`)를 보였고, Stemness 증가도 나타나지 않았습니다.

---

## 역중개 가상 섭동 스크리닝

> 스크리닝 스크립트: [`src/run_virtual_screen.py`](https://github.com/syntechkorea/cart-vs-cellgemma/blob/HEAD/src/run_virtual_screen.py) · 상세 결과: [`results/step5_virtual_screen_results.json`](https://github.com/syntechkorea/cart-vs-cellgemma/blob/HEAD/results/step5_virtual_screen_results.json)

<p align="center">
  <img src="https://github.com/syntechkorea/cart-vs-cellgemma/raw/HEAD/figures/fig4_dual_ko_buffering_and_stage1.png" alt="2중 KO 탈진 완충 및 Stage 1 교차 검증" width="94%" />
  <br />
  <sub><b>Fig 4. 조합 KO 탈진 완충 효과 및 Stage 1 순위 교차 검증</b> — (A) 단독 KO에서 올라가던 탈진 시그니처가 <code>PRDM1+NR4A3</code>(−98.6%) 및 <code>TET2+EGR2</code>(−93.6%) 2중 KO에서 크게 줄었습니다. (B) 디코더를 배제한 Stage 1 순위 일치도 Top 10입니다.</sub>
</p>

| 순위 (Stage 1) | 처치 | 유형 | 임상 전환 Cosine | Δ Stemness | Δ Exhaustion | Stage 1 순전환 | 핵심 해석 |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **1** | **PTPN2 KO** | 신규 단일 KO | `+0.0019` | `+0.1002` | `+0.0274` | `+46` | 디코더 독립 순위 전체 1위 (IFN/IL-2 신호 브레이크 해제) |
| **2** | **TET2 KO** | 벤치마크 | `+0.0309` | `+0.1871` | `+0.0153` | `+43` | 후성유전 탈진 브레이크 해제 (*Sci. Adv.* 2024) |
| **3** | **TGFB1 자극** | 사이토카인 | `+0.1042` | `+0.0140` | `+0.0601` | `+36` | TGF-β 기반 줄기성 T_RM 리프로그래밍 (*Cell Rep. Med.* 2023) |
| **4** | **ZC3H12A KO** | 신규 단일 KO | `−0.0066` | `+0.0331` | `+0.0174` | `+34` | Regnase-1 RNA 분해 브레이크 제거 (*Nature* 2019) |
| **5** | **DGKZ KO** | 벤치마크 | `−0.0312` | `+0.0331` | `+0.1440` | `+32` | TCR 신호 증폭 (*Cancer Research* 2018) |
| **6** | **NR4A3 KO** | 벤치마크 | `+0.0090` | `+0.2122` | `+0.0147` | `+27` | Stemness 상승폭 전체 1위 (*Sci. Transl. Med.* 2022) |
| **7** | **PDCD1 KO** | 신규 단일 KO | `−0.0558` | `+0.1728` | `+0.0130` | `+18` | PD-1 체크포인트 제거 (*Science* 2020) |
| **8** | **NR4A3+CBLB dKO** | 2중 KO | `−0.0023` | `+0.0331` | `+0.0161` | `+18` | 전사인자 + TCR 브레이크 조합 후보 |
| **9** | **PRDM1+NR4A3 dKO** | 2중 KO | `−0.0563` | `+0.0268` | `+0.0018` | `+15` | 단독 `PRDM1` KO의 탈진(`+0.127`)을 98.6% 완충 |
| — | **TET2+EGR2 dKO** | 2중 KO | `−0.0243` | `+0.1063` | `+0.0153` | `−5` | 단독 `EGR2` KO의 탈진(`+0.238`)을 93.6% 완충 (신규 조합) |

---

## 반복 재현성 검증 (n=5) 및 유전자 근거

> 검증 스크립트: [`src/run_replicates.py`](https://github.com/syntechkorea/cart-vs-cellgemma/blob/HEAD/src/run_replicates.py) · 결과 JSON: [`results/replicate_validation_n5.json`](https://github.com/syntechkorea/cart-vs-cellgemma/blob/HEAD/results/replicate_validation_n5.json)

CellGemma 추론은 확률적 샘플링(`temperature=0.7`)을 사용하므로, 단일 실행(`n=1`)의 우연한 변동 가능성을 확인하기 위해 핵심 3개 조건(`TET2 KO`, `PTPN2 KO`, `FOXO1 KO`)을 **각 5회 독립 반복** (`n=5`)해 평균 ± 표준편차와 Welch t-test 유의성을 검증했습니다.

<p align="center">
  <img src="https://github.com/syntechkorea/cart-vs-cellgemma/raw/HEAD/figures/fig5_replicate_validation.png" alt="n=5 반복 재현성 검증" width="94%" />
  <br />
  <sub><b>Fig 5. 핵심 3조건 5회 반복 재현성 검증 (n=5, mean ± SD)</b> — <code>TET2 KO</code>는 5회 모두 양의 Stemness와 종합 점수를 유지하며 <code>FOXO1 KO</code> 대조군 대비 통계적으로 유의하게 높았습니다(Welch p = 0.019 / 0.017). 반면 <code>PTPN2 KO</code>는 단일 실행 대비 높은 샘플링 분산이 확인되었습니다.</sub>
</p>

| 조건 (n=5) | Δ Stemness (Mean ± SD) | 종합 점수 (Mean ± SD) | Stage 1 순전환 (Mean ± SD) | 반복 상위 상승 유전자 (Gene-Level Evidence) |
| :--- | :---: | :---: | :---: | :--- |
| **TET2 KO** (Positive) | `+0.1095 ± 0.0523` | `+0.0879 ± 0.0496` | `−15.4 ± 18.1` | 18,238개 중 **`TCF7`(#1) · `CCR7`(#2)** (초기 스크린) 및 **`IL7R`(#1, 3/5회) · `TCF7`** 반복 출현 |
| **PTPN2 KO** (신규 후보) | `+0.0412 ± 0.0226` | `−0.0571 ± 0.0725` | `+3.0 ± 31.6` | `n=1`에서는 1위(`+46`)였으나 `n=5`에서 큰 분산 확인 → 다중 반복 필터링 필요성 입증 |
| **FOXO1 KO** (LoF 대조) | `+0.0248 ± 0.0185` | `+0.0061 ± 0.0279` | `−6.6 ± 14.0` | `TET2` 대비 Stemness(`p = 0.0191`) · 종합 점수(`p = 0.0169`) 모두 유의하게 낮음 |

---

## 한계점과 Wet-lab 검증 계획

| 확인된 한계 | 원인 | Wet-lab 검증 계획 |
| :--- | :--- | :--- |
| **전사체(mRNA) 수준 예측 한계** | mRNA 변화량만으로는 표면 CAR 안정성, 단백질 인산화, 실제 종양 살상력을 직접 확인하기 어려움 | 인간 일차 CD19 CAR-T에 CRISPR RNP로 상위 후보(`PTPN2`, `TET2+EGR2`, `NR4A3+CBLB`) 편집 → 반복 항원 자극 assay → FACS(`TCF7`, `CCR7`, `PD-1`, `TIM-3`) 및 IncuCyte 살상력 검증 |
| **휴지기 Jurkat vs 만성 TME 분포 차이 (OOD)** | `DNMT3A`·`BATF` KO처럼 수 주간 후성유전 변화가 누적되는 타겟은 단기 Jurkat 기반 기본 모델에서 과소평가됨 (`CAR-CellGemma` 같은 CAR-T 특화 파인튜닝이 필요한 이유) | Type I IFN·TGF-β 만성 스트레스 in vitro 조건과 고형암 이종이식 모델에서 장기 지속성 확인 |
| **Stage 2 디코더의 플랫폼 의존성** | `jurkat`과 `parse` 디코더의 스케일 차이 및 비제어 `IL7`/`IL15` 자극 시 활성화 연관 탈진 마커 상승(`+0.47 ~ +0.68`) 관찰 | Stage 2 수치와 디코더 독립 순위(`Stage1Net`)를 함께 확인하고, 사이토카인은 직교(Orthogonal) 신호 제어 조건과 비교 |

---

## 저장소 구조

```text
├── src/
│   ├── cellgemma_engine.py       # Apple Silicon MLX Stage 1 + 공식 PyTorch ExpressionDecoder 엔진
│   ├── smoke_test.py             # 로컬 추론 속도 및 출력 형식 검증 스크립트
│   ├── prepare_cart_data.py      # GSE151511 임상 CAR-T scRNA-seq 다운로드 및 전처리
│   ├── run_benchmark.py          # 문헌 기반 Positive/Negative Control 벤치마크
│   ├── run_virtual_screen.py     # 단일 KO · 2중 KO · 사이토카인 가상 스크리닝
│   ├── run_replicates.py         # 핵심 3조건 n=5 반복 재현성 및 통계 검증
│   ├── generate_figures.py       # 포트폴리오 핵심 Figure 1~4 생성
│   └── generate_fig5.py          # n=5 반복 검증 에러바 Figure 5 생성
├── figures/
│   ├── fig1_clinical_cohort.png
│   ├── fig2_positive_control_benchmark.png
│   ├── fig3_virtual_screen_landscape.png
│   ├── fig4_dual_ko_buffering_and_stage1.png
│   └── fig5_replicate_validation.png
├── results/
│   ├── clinical_cohort_summary.json
│   ├── smoke_test_prdm1_k562.json
│   ├── step4_benchmark_results.json (.npz)
│   ├── step5_virtual_screen_results.json (.npz)
│   └── replicate_validation_n5.json
├── pyproject.toml
├── uv.lock
└── README.md
```

---

## 환경 설정 및 재현

> Apple Silicon Mac (통합 메모리 16–24 GB 이상, `uv` 설치 환경) 기준입니다.

```bash
git clone https://github.com/syntechkorea/cart-vs-cellgemma.git
cd cart-vs-cellgemma
uv sync

# 1) GSE151511 임상 CAR-T 코호트(8명, 32,460세포) 다운로드 및 전처리
uv run python src/prepare_cart_data.py

# 2) Step 4: 문헌 기반 Positive / Negative Control 벤치마크
uv run python src/run_benchmark.py

# 3) Step 5: 역중개 가상 섭동 스크리닝 (단일 KO · 2중 KO · 사이토카인)
uv run python src/run_virtual_screen.py

# 4) 핵심 Figure 4장 재생성
uv run python src/generate_figures.py
```

---

## 참고문헌 & 작성자

- **Clinical Dataset**: Deng, Q. et al. (2020). *Characteristics of anti-CD19 CAR T cell infusion products associated with efficacy and toxicity in patients with large B cell lymphomas.* **Nature Medicine**, 26, 1878–1887 (`GSE151511`).
- **Foundation Model & CAR-CellGemma**: Wang, Azizi, Baker, June, et al. (2026). *Single-cell perturbation and outcome prediction in CAR-T therapy with CAR-CellGemma* & [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (Google DeepMind & University of Pennsylvania).
- **Benchmark References**: Jung, I.-Y. et al. (*Cancer Research* 2018, *Sci. Transl. Med.* 2022, *Cancer Discovery* 2023, *Cell Reports Medicine* 2023, *Nature* 2024, *Science Advances* 2024).
- **Related Repo**: [`syntechkorea/turritopsis-cart-rejuvenation`](https://github.com/syntechkorea/turritopsis-cart-rejuvenation) (Non-Genetic Small-Molecule Functional Reprogramming Screen).
- **Author**: **구태우** ([@syntechkorea](https://github.com/syntechkorea)) — 임상 scRNA-seq 전처리, Apple Silicon 로컬 CellGemma 추론 엔진 구축, 문헌 벤치마크 검증 및 역중개 가상 스크리닝 설계
