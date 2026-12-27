# c2s-biliary-bench

담도암 단일세포 데이터로 [C2S-Scale](https://huggingface.co/vandijklab/C2S-Scale-Gemma-2-27B)(Cell2Sentence, Gemma 2 기반) 모델이 세포 종류를 얼마나 정확히 맞히는지 재는 공개 벤치마크입니다. 코드, 세포별 모델 답변, 채점 결과를 모두 공개합니다.

[English README](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/README.en.md) · [기여 안내](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/CONTRIBUTING.md) · [결과 파일 설명](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/docs/results/README.md)

> **연구용입니다.** 이 저장소의 코드와 결과는 진단이나 치료 결정에 쓸 수 없습니다.

## 공개 데이터와 기여 / Public data and contributions

담도암·담낭암 공개 단일세포 데이터를 찾고, 원본 라벨과 분석 사례를 확인하고, 빠진 정보나 재현 결과를 보탤 수 있습니다.

Find public biliary tract cancer datasets, review source annotations, and contribute corrections or reproducible results.

- [공개 데이터 목록 / Public dataset catalog](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/catalog/README.md)
- [연구 조사·학습 노트](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/docs/research-notes.ko.md)
- [분석 결과와 재실행 방법 / Results and rerun instructions](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/docs/results/README.md)
- [데이터·라벨 제보 / Suggest a dataset or correction](https://github.com/HanJaemin-kr/c2s-biliary-bench/issues/new?template=dataset.yml)
- [기여 방법 / Contributing](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/CONTRIBUTING.md)

## 결과 (2026-12-21)

간암 환자 19명의 종양 세포 9,752개([GSE125449](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125449))에 대해, 논문 저자가 붙인 세포 종류 라벨을 정답으로 삼아 채점했습니다.

| 모델 | 암 | 세포 수 | 정확도 | 엄격 정확도 | 종양세포를 제 조직 이름으로 답한 비율 |
|---|---|---:|---:|---:|---:|
| 2B | 간내 담도암 | 5,931 | **0.951** | 0.767 | 5% (cholangiocyte) |
| 2B | 간세포암 | 3,821 | **0.951** | 0.921 | 83% (hepatocyte) |
| 2B, 4비트 | 간내 담도암 | 5,931 | 0.955 | 0.795 | 4% |
| 2B, 4비트 | 간세포암 | 3,821 | 0.951 | 0.924 | 82% |
| 27B, 4비트 | 간내 담도암 | 5,931 | 0.859 | **0.854** | **28%** |
| 27B, 4비트 | 간세포암 | 3,821 | 0.799 | 0.798 | 67% |

- **정확도**: 모델의 답을 6개 큰 분류(T/NK, B/형질, 골수계, 섬유아·기질, 내피, 상피·종양)로 묶어 정답과 비교한 값입니다.
- **엄격 정확도**: "progenitor cell"처럼 어떤 계통인지 말하지 않는 답을 맞은 것으로 치지 않습니다.
- **마지막 열**: 저자가 `Malignant cell`로 표시한 세포 가운데, 모델이 그 암이 생긴 조직의 세포 이름(담도암은 cholangiocyte, 간세포암은 hepatocyte)을 답한 비율입니다.

### 알게 된 것

1. **2B 모델은 면역세포와 기질세포를 잘 맞힙니다.** 두 암 모두 종양이 아닌 세포의 94~95%를 맞혔습니다.
2. **2B 모델은 담도암 종양세포를 담도 세포로 알아보지 못합니다.** 간세포암 종양세포는 83%가 "hepatocyte"라는 답을 받았지만, 담도암 종양세포는 5%만 "cholangiocyte"라는 답을 받았습니다. 나머지는 "progenitor cell"(38%), "basal cell", "enterocyte" 같은 답이었습니다. 느슨한 점수만 보면 두 암이 똑같이 0.951이라 이 차이가 보이지 않습니다.
3. **27B 모델은 담도암 종양세포를 더 잘 알아봅니다.** "cholangiocyte" 28%, 여기에 "pancreatic ductal cell"(췌관 세포)을 더하면 44%입니다. "neoplastic cell"(종양세포)이라는 답도 합니다(간세포암 종양세포의 15%). 2B는 이 답을 한 번도 하지 않았습니다.
4. **그런데 27B(4비트)는 종양이 아닌 세포에서 2B보다 많이 틀립니다.** 내피세포의 37%를 "basal cell"로, T세포의 16%를 "progenitor cell"로 답했습니다. 그래서 전체 정확도는 2B보다 낮습니다.
5. **2B는 4비트로 압축해도 점수가 그대로입니다.** 큰 분류 기준으로 답의 97%가 원본과 같았습니다. 그렇다고 27B의 오답이 압축과 무관하다는 뜻은 아닙니다. 27B를 원본 정밀도로 돌려 봐야 알 수 있고, 그러려면 GPU 메모리가 54GB 넘게 필요해서 아직 못 했습니다.

6. **환자마다 다릅니다.** 종양세포를 "cholangiocyte"로 답한 비율을 담도암 환자 8명에서 따로 보면 2B는 중앙값 3%(0~39%), 27B는 중앙값 45%(0~93%)입니다. 한 환자는 두 모델 모두 0%였습니다. 환자별 표는 각 결과 폴더의 `*_by_sample.csv`에 있습니다.

### 담낭암이 들어간 두 번째 데이터 (GSE201425)

담도계암 환자 5명(담낭암 2명, 간내 담도암 2명, 원위부 담도암 1명)의 검체 16개입니다. **이 데이터에는 저자 라벨이 공개되어 있지 않아, 정답을 마커 유전자로 직접 만들었습니다.** 위 표와 같은 무게로 읽으면 안 됩니다.

| 모델 | 암 | 세포 수 | 정확도 | 엄격 정확도 |
|---|---|---:|---:|---:|
| 2B | 담낭암 | 36,634 | 0.964 | 0.954 |
| 2B | 원위부 담도암 | 12,753 | 0.975 | 0.971 |
| 2B | 간내 담도암 | 27,217 | 0.919 | 0.872 |
| 27B, 4비트 (표본) | 담낭암 | 3,073 | 0.814 | 0.811 |
| 27B, 4비트 (표본) | 원위부 담도암 | 1,253 | 0.820 | 0.819 |
| 27B, 4비트 (표본) | 간내 담도암 | 2,825 | 0.772 | 0.761 |

- 2B는 담낭암에서도 큰 분류를 잘 맞힙니다.
- 두 모델 모두 종양 쪽 상피세포를 담낭·담도 세포로 부른 경우가 1%도 안 됩니다. 담낭암은 장 상피("enterocyte"), 간내 담도암은 신장 상피 이름을 많이 답했습니다.
- 27B가 GSE125449에서 보인 "cholangiocyte" 답은 이 데이터에서 나오지 않았습니다.

자세한 분석과 주의할 점은 [docs/results/gse201425.md](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/docs/results/gse201425.md)에 있습니다.

### 이 결과를 믿기 전에

- 모델마다 한 번씩 돌린 결과이고, 프롬프트도 한 가지입니다. 데이터셋은 둘이고, 그중 하나는 정답을 우리가 만들었습니다.
- 채점 규칙은 2B 첫 실행의 답을 보고 고쳤습니다. 2B의 느슨한 점수는 다소 후할 수 있습니다.
- "basal cell"을 상피세포로 인정한 것처럼, 채점 규칙에는 판단이 들어 있습니다. 규칙은 [labels.py](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/src/c2s_biliary/labels.py)에 있고, 세포별 답 원문이 공개되어 있으니 다른 기준으로 다시 채점할 수 있습니다.
- 이 데이터가 모델 학습에 쓰였는지는 확인하지 못했습니다.

## 이 저장소로 할 수 있는 일

| 하고 싶은 일 | 방법 | GPU |
|---|---|---|
| 결과를 다른 기준으로 다시 채점 | `docs/results/`의 CSV에 세포별 답 원문이 있습니다. `python scripts/03_evaluate.py --predictions <파일>` | 필요 없음 |
| 같은 실험 다시 돌려 보기 | 아래 "실행 방법" | 2B는 배치 32에서 약 14GB |
| 다른 설정 시험 | `--n-genes`, `--quantization`, `--model` 인자 | 모델에 따라 |
| 다른 암, 다른 데이터셋에 적용 | [CONTRIBUTING.md](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/CONTRIBUTING.md)의 "데이터셋 추가하기" | 모델에 따라 |
| 쓸 수 있는 공개 데이터 찾기 | [공개 데이터 목록](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/catalog/README.md), [연구 노트](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/docs/research-notes.ko.md) | 필요 없음 |
| 세포 문장 변환만 가져다 쓰기 | `c2s_biliary.sentences.cell_sentences(X, 유전자이름, n_genes)` | 필요 없음 |

풀어 볼 만한 질문들:

- 27B를 원본 정밀도(또는 8비트)로 돌리면 "basal cell", "progenitor cell" 오답이 사라지는가
- 세포 문장을 200개보다 길게(500, 1000개) 주면 담도암 종양세포를 더 잘 알아보는가
- 담낭암, 간외 담도암에서도 같은 결과가 나오는가
- 담도암 데이터로 미세조정(LoRA)하면 얼마나 나아지는가

## 데이터

[GSE125449](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125449) (Ma 외, Cancer Cell 2019). 간암 환자 19명의 종양 단일세포 RNA 시퀀싱 데이터입니다. 논문 저자들이 세포마다 붙인 종류 라벨이 함께 공개되어 있어 정답으로 씁니다.

| 저자 라벨 | 간내 담도암 (iCCA) | 간세포암 (HCC) | 채점할 때 묶는 분류 |
|---|---:|---:|---|
| T cell | 2,234 | 601 | T/NK cell |
| Malignant cell | 1,178 | 814 | epithelial/malignant |
| HPC-like | 904 | 198 | epithelial/malignant |
| TAM | 452 | 300 | myeloid cell |
| CAF | 443 | 538 | fibroblast/stromal |
| B cell | 388 | 605 | B/plasma cell |
| TEC | 332 | 765 | endothelial cell |
| unclassified | 102 | 92 | 채점에서 제외 |
| 합계 | 6,033 | 3,913 | |

같은 연구에서 나온 간세포암 세포가 함께 있어서, 담도암 점수를 같은 조건의 간세포암 점수와 비교할 수 있습니다. 데이터 파일은 이 저장소에 넣지 않고 GEO에서 직접 받습니다(약 50MB).

## 방법

1. 세포마다 발현량이 높은 순서로 유전자 이름을 나열해 "세포 문장"을 만듭니다(기본 200개).
2. [모델 카드](https://huggingface.co/vandijklab/C2S-Scale-Gemma-2-2B)에 나온 세포 종류 예측 프롬프트에 그대로 넣고, 답을 한 번 생성합니다(무작위성 없음).
3. 모델의 답은 자유로운 글("Kupffer cell", "hepatic stellate cell" 등)이라, 키워드 규칙으로 6개 분류에 맞춥니다([labels.py](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/src/c2s_biliary/labels.py)).
4. 정확도, macro F1, 분류별 정밀도·재현율, 혼동 행렬을 계산합니다.

## 실행 방법

```bash
git clone https://github.com/HanJaemin-kr/c2s-biliary-bench.git
cd c2s-biliary-bench
python -m venv .venv
.venv\Scripts\activate          # Linux/macOS: source .venv/bin/activate
pip install -e ".[dev]"
pytest
python scripts/01_download.py   # GEO에서 데이터 받기
```

여기까지는 GPU가 필요 없습니다. 모델을 돌리려면 자신의 GPU에 맞는 CUDA 버전의 PyTorch를 [공식 안내](https://pytorch.org/get-started/locally/)대로 먼저 설치한 뒤 나머지를 설치합니다.

```bash
pip install -e ".[model]"

# 2B 모델, 담도암 세포를 종류마다 200개씩 (1분 안팎)
python scripts/02_predict.py
python scripts/03_evaluate.py

# 이 저장소의 27B 결과를 만든 명령
python scripts/02_predict.py --model vandijklab/C2S-Scale-Gemma-2-27B --quantization 4bit --cancer-type all --max-cells-per-type 0 --batch-size 8 --out results/27b_4bit_all.csv
python scripts/03_evaluate.py --predictions results/27b_4bit_all.csv
```

Linux에서는 `bash scripts/run_quick.sh` 한 줄로 받기·실행·채점을 이어서 합니다. 이 스크립트는 모델 파일을 공용 캐시가 아니라 프로젝트 안 `data/hf`에 받습니다.

중간에 멈추면 같은 명령으로 다시 실행하세요. 끝난 세포는 건너뜁니다.

### 실제로 든 자원 (RTX 5090 32GB, 세포 9,752개)

| 모델 | 배치 | GPU 메모리 | 걸린 시간 | 모델 파일 |
|---|---:|---:|---|---:|
| 2B, 원본(bfloat16) | 32 | 약 14GB | 5분 30초 | 5GB |
| 2B, 4비트 | 32 | 재지 않음 | 5분 40초 | 5GB |
| 27B, 4비트 | 8 | 약 25GB | 약 50분 (내려받기 7분 별도) | 55GB |

배치를 줄이면 GPU 메모리가 덜 듭니다. 27B 원본은 54GB가 넘는 GPU 메모리가 필요합니다.

[GSE201425](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201425)는 담낭암이 들어 있는 두 번째 데이터입니다(환자 5명, 검체 16개, 세포 84,190개, 약 300MB). 저자 라벨이 GEO에 없어서 `scripts/04_reference_labels.py`가 군집과 마커 유전자로 기준 라벨을 만듭니다.

## 알아둘 한계

- **채점 규칙이 거칩니다.** 모델 답을 6개 분류로 묶는 키워드 규칙은 완벽하지 않습니다. 새 모델이나 데이터에서는 `*_raw_answers.csv`를 읽고 확인해야 합니다.
- **종양세포와 정상 상피세포를 구분하지 않습니다.** 둘 다 `epithelial/malignant`로 묶습니다. 모델이 "hepatocyte"라고 답해도 맞은 것으로 칩니다.
- **정답도 완벽하지 않습니다.** 저자 라벨은 클러스터 단위로 붙인 것이고, NK 세포처럼 표에 없는 종류는 가까운 분류에 들어가 있습니다.
- **환자 수가 적습니다.** 저자 라벨이 있는 데이터는 간내 담도암 환자 10명뿐입니다. 담낭암은 2명, 원위부 담도암은 1명이고 정답을 우리가 만들었습니다.

## 앞으로 할 일

- [x] 2B 모델로 전체 세포 실행
- [x] 27B(4비트)와 비교
- [x] 2B를 4비트로 압축했을 때의 차이 확인
- [ ] 27B를 원본 정밀도 또는 8비트로 실행 (큰 GPU 필요)
- [ ] 세포 문장 길이(100 / 500 / 1000개)에 따른 변화
- [ ] 다른 담도암 데이터셋 추가 (예: GSE138709)
- [x] 담낭암 추가 (GSE201425, 마커 기반 기준 라벨)
- [ ] GSE201425 기준 라벨을 논문 저자 주석과 대조, 중피세포 마커 추가
- [ ] 저자 라벨이 있는 담낭암 데이터 찾기
- [ ] 담도암 데이터로 LoRA 미세조정 후 다시 측정

같이 하실 분은 [CONTRIBUTING.md](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/CONTRIBUTING.md)를 봐 주세요.

## 라이선스와 출처

- 이 저장소의 코드와 결과 파일: MIT
- 모델: van Dijk Lab(Yale), Google Research, Google DeepMind. 가중치는 모델 카드 기준 CC-BY-4.0입니다. 논문: Rizvi 외, [Scaling Large Language Models for Next-Generation Single-Cell Analysis](https://www.biorxiv.org/content/10.1101/2025.04.14.648850v1)
- 데이터: Ma 외, *Tumor Cell Biodiversity Drives Microenvironmental Reprogramming in Liver Cancer*, Cancer Cell 2019 (GSE125449)

이 저장소를 쓰셨다면 위의 모델 논문과 데이터 논문을 함께 인용해 주세요.
