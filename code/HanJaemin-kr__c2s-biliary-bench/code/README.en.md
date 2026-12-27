# c2s-biliary-bench

An open benchmark of how well [C2S-Scale](https://huggingface.co/vandijklab/C2S-Scale-Gemma-2-27B) (Cell2Sentence, built on Gemma 2) names cell types in biliary tract cancer single-cell RNA-seq data. The code, the model's answer for every cell, and the scores are all public.

[한국어 README](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/README.md) (full version) · [Public dataset catalog](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/catalog/README.md) · [Contributing](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/CONTRIBUTING.md) · [Result file format](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/docs/results/README.md)

> **Research use only.** Nothing here may be used for diagnosis or treatment decisions.

## Results (2026-12-21)

9,752 tumour-tissue cells from 19 liver cancer patients ([GSE125449](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125449), Ma et al., Cancer Cell 2019), scored against the cell type labels published by the authors.

| Model | Cancer | Cells | Accuracy | Strict accuracy | Tumour cells named after their tissue of origin |
|---|---|---:|---:|---:|---:|
| 2B | iCCA | 5,931 | **0.951** | 0.767 | 5% (cholangiocyte) |
| 2B | HCC | 3,821 | **0.951** | 0.921 | 83% (hepatocyte) |
| 2B, 4-bit | iCCA | 5,931 | 0.955 | 0.795 | 4% |
| 2B, 4-bit | HCC | 3,821 | 0.951 | 0.924 | 82% |
| 27B, 4-bit | iCCA | 5,931 | 0.859 | **0.854** | **28%** |
| 27B, 4-bit | HCC | 3,821 | 0.799 | 0.798 | 67% |

iCCA = intrahepatic cholangiocarcinoma, HCC = hepatocellular carcinoma.

- **Accuracy**: the model's free-text answer is mapped to one of six coarse classes (T/NK, B/plasma, myeloid, fibroblast/stromal, endothelial, epithelial/malignant) and compared with the label.
- **Strict accuracy**: answers that name no lineage, such as "progenitor cell", get no credit.
- **Last column**: among cells the authors labelled `Malignant cell`, the share the model answered with the cell type of the tissue the cancer arises from.

### What we found

1. **The 2B model is good at immune and stromal cells**: 94–95% of non-tumour cells are right in both cancers.
2. **The 2B model does not recognise iCCA tumour cells as bile duct cells.** 83% of HCC tumour cells are called "hepatocyte", but only 5% of iCCA tumour cells are called "cholangiocyte"; most get "progenitor cell" (38%), "basal cell" or "enterocyte". The lenient score hides this: it is 0.951 for both cancers.
3. **The 27B model recognises them better**: "cholangiocyte" 28%, or 44% together with "pancreatic ductal cell". It also answers "neoplastic cell" (15% of HCC tumour cells), which the 2B model never does.
4. **But 27B in 4-bit makes more mistakes on non-tumour cells**: 37% of endothelial cells are called "basal cell" and 16% of T cells "progenitor cell", so its overall accuracy is lower than 2B's.
5. **4-bit quantisation does not change the 2B scores** (97% of answers fall in the same coarse class). That does not clear quantisation for 27B: a full-precision 27B run needs more than 54 GB of GPU memory and has not been done.

6. **It varies by patient.** Across eight iCCA patients, the share of tumour cells called "cholangiocyte" has a median of 3% for 2B (range 0–39%) and 45% for 27B (range 0–93%). For one patient both models give 0%. Per-patient tables are in `*_by_sample.csv` in each result folder.

### A second dataset with gallbladder cancer (GSE201425)

Five patients with advanced biliary tract cancer (two gallbladder cancer, two iCCA, one distal cholangiocarcinoma), 16 specimens. **GEO has no author labels for this dataset, so the reference labels were made by this project from marker genes.** Do not read these scores with the same weight as the table above.

| Model | Cancer | Cells | Accuracy | Strict accuracy |
|---|---|---:|---:|---:|
| 2B | Gallbladder cancer | 36,634 | 0.964 | 0.954 |
| 2B | Distal cholangiocarcinoma | 12,753 | 0.975 | 0.971 |
| 2B | iCCA | 27,217 | 0.919 | 0.872 |
| 27B, 4-bit (subsample) | Gallbladder cancer | 3,073 | 0.814 | 0.811 |
| 27B, 4-bit (subsample) | Distal cholangiocarcinoma | 1,253 | 0.820 | 0.819 |
| 27B, 4-bit (subsample) | iCCA | 2,825 | 0.772 | 0.761 |

- The 2B model keeps its coarse-class accuracy on gallbladder cancer.
- Neither model names the epithelial cells after the gallbladder or bile duct (under 1% of answers). Gallbladder cancer cells are mostly called intestinal epithelium ("enterocyte"); iCCA cells are often given kidney epithelial names.
- The "cholangiocyte" answers that 27B gave on GSE125449 do not appear here.

The full analysis and caveats are in [docs/results/gse201425.md](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/docs/results/gse201425.md) (Korean).

### Before you rely on this

- One run per model and one prompt. Two datasets, and for one of them we made the reference labels ourselves.
- The label-mapping rules were revised after reading the first 2B run, so the lenient 2B score may be optimistic.
- The rules involve judgement calls (for example, "basal cell" counts as epithelial). They live in [labels.py](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/src/c2s_biliary/labels.py), and the raw answers are published so you can score them your own way.
- We have not checked whether this dataset was part of the model's training data.

## What you can do with this repository

| Goal | How | GPU |
|---|---|---|
| Re-score the results your own way | Raw answers per cell are in `docs/results/`. Run `python scripts/03_evaluate.py --predictions <file>` | none |
| Reproduce a run | See "Quick start" | 2B used about 14 GB at batch size 32 |
| Try other settings | `--n-genes`, `--quantization`, `--model` | depends |
| Apply it to another cancer or dataset | "데이터셋 추가하기" in [CONTRIBUTING.md](https://github.com/HanJaemin-kr/c2s-biliary-bench/blob/HEAD/CONTRIBUTING.md): a loader that returns an AnnData with `obs["cell_type"]`, `obs["cancer_type"]`, `obs["sample"]` and `var["symbol"]`, plus a label map | depends |
| Reuse the cell sentence conversion | `c2s_biliary.sentences.cell_sentences(X, gene_names, n_genes)` | none |

Open questions worth a pull request:

- Does 27B at full precision (or 8-bit) stop answering "basal cell" and "progenitor cell" for non-tumour cells?
- Do longer cell sentences (500 or 1000 genes instead of 200) help with iCCA tumour cells?
- Do gallbladder cancer and extrahepatic cholangiocarcinoma behave the same way?
- How much does LoRA fine-tuning on biliary cancer data help?

## Quick start

```bash
git clone https://github.com/HanJaemin-kr/c2s-biliary-bench.git
cd c2s-biliary-bench
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -e ".[dev]"
pytest
python scripts/01_download.py    # about 50 MB from GEO
```

No GPU is needed up to here. To run a model, install a CUDA build of PyTorch for your GPU first ([instructions](https://pytorch.org/get-started/locally/)), then:

```bash
pip install -e ".[model]"

# 2B, 200 iCCA cells per cell type (about a minute)
python scripts/02_predict.py
python scripts/03_evaluate.py

# the command behind the 27B results in this repository
python scripts/02_predict.py --model vandijklab/C2S-Scale-Gemma-2-27B --quantization 4bit --cancer-type all --max-cells-per-type 0 --batch-size 8 --out results/27b_4bit_all.csv
python scripts/03_evaluate.py --predictions results/27b_4bit_all.csv
```

A stopped run continues where it left off when you repeat the same command.

Measured on one RTX 5090 (32 GB) for all 9,752 cells:

| Model | Batch | GPU memory | Time | Model files |
|---|---:|---:|---|---:|
| 2B, bfloat16 | 32 | about 14 GB | 5 min 30 s | 5 GB |
| 2B, 4-bit | 32 | not measured | 5 min 40 s | 5 GB |
| 27B, 4-bit | 8 | about 25 GB | about 50 min, plus 7 min download | 55 GB |

## Method

1. For each cell, list gene names from the highest expression to the lowest (a "cell sentence", 200 genes by default).
2. Put it into the cell type prediction prompt from the [model card](https://huggingface.co/vandijklab/C2S-Scale-Gemma-2-2B), unchanged, and generate one answer with greedy decoding.
3. Map the free-text answer to six coarse classes with keyword rules.
4. Compute accuracy, macro F1, per-class precision and recall, and the confusion matrix.

## Limitations

- The keyword rules are rough and must be re-checked for any new model or dataset.
- Tumour cells and normal epithelial cells share one class, so "hepatocyte" counts as correct for an HCC tumour cell.
- The reference labels were assigned per cluster by the original authors and are not perfect.
- Few patients: author labels exist only for ten iCCA patients. Gallbladder cancer is two patients and distal cholangiocarcinoma one, with reference labels made by this project.

## Licence and credits

- Code and result files in this repository: MIT
- Models: van Dijk Lab (Yale), Google Research, Google DeepMind; weights are CC-BY-4.0 according to the model cards. Paper: Rizvi et al., [Scaling Large Language Models for Next-Generation Single-Cell Analysis](https://www.biorxiv.org/content/10.1101/2025.04.14.648850v1)
- Data: Ma et al., *Tumor Cell Biodiversity Drives Microenvironmental Reprogramming in Liver Cancer*, Cancer Cell 2019 (GSE125449). The data files are downloaded from GEO and are not stored here.

If you use this repository, please cite the model paper and the data paper.
