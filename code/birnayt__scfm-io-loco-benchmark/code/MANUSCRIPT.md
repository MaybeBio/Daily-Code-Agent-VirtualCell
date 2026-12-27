# Single-Cell Foundation Models vs Single-Gene CXCL13 Under Strict Inductive Leave-One-Cohort-Out Immunotherapy Evaluation

**Author:** Lucas Farias Rodrigues (`birnayt`), ORCID: [0009-0006-5816-4771](https://orcid.org/0009-0006-5816-4771)  
**Contact:** research@birnayt.com | **Version:** v1.0.0 (2026-12-26)  
**Zenodo DOI:** [10.5281/zenodo.25661831](https://doi.org/10.5281/zenodo.25661831) | **Repository:** [https://github.com/birnayt/scfm-io-loco-benchmark](https://github.com/birnayt/scfm-io-loco-benchmark)  
**Companion Baseline Study:** [birnayt/io-sc-loco-benchmark](https://github.com/birnayt/io-sc-loco-benchmark) (Zenodo DOI: [10.5281/zenodo.25548308](https://doi.org/10.5281/zenodo.25548308))  
**License:** Code under MIT; manuscript, figures, and derived evaluation tables under CC BY 4.0.

***

## Abstract

Single-cell foundation models (scFMs) pretrained on tens to hundreds of millions of transcriptomes are widely promoted for clinical single-cell oncology, yet their ability to predict patient-level immune checkpoint blockade (ICB) response across unseen clinical cohorts remains poorly benchmarked against minimal biological baselines. Building directly on our harmonized multi-cohort immunotherapy benchmark (`io-sc-loco-benchmark`, Zenodo `10.5281/zenodo.25548308`), we extracted full-dataset, zero-subsampling cell embeddings from four open-weight frontier scFMs spanning three architectures and `51M` to `368M` parameters (`scGPT whole-human`, `scGPT pan-cancer`, `Geneformer V2-104M-CLcancer`, and `TranscriptFormer tf_sapiens`) across `1,245,089` harmonized single cells (`796,543` cells for `TranscriptFormer`) from 10 clinical immunotherapy cohorts (`196` donors; primary 10x cohort pool `DL9`: `k = 9`, `177` donors, `1,008,053` cells) plus 3 matched chemotherapy or sequential-treatment control arms (`25` donors, `148,053` cells). Every model was evaluated under strict inductive donor-level Leave-One-Cohort-Out (LOCO) validation across zero-shot prototypes, L2 linear probes (mean, median, mean+std), gated Attention-MIL (`ABMIL`), and nested out-of-fold anchor-stacking against a zero-parameter single-gene baseline (`CXCL13`) and an inductive pseudobulk `HVG+PCA` control.

Under strict primary LOCO (`DL9 AllCells`, sample-size-weighted `w = n`), single-gene `CXCL13` achieved AUROC `0.7058` (`95% CI 0.6231` to `0.7886`; DerSimonian-Laird `0.7301`), outperforming inductive pseudobulk `HVG+PCA` (`0.6281`, `p = 0.0929`) and every frozen scFM tested: `scGPT whole-human` (`0.5841`, `delta = -0.1218`, paired donor bootstrap `p = 0.0169`; gated ABMIL `0.6133`), `scGPT pan-cancer` (`0.5576`, `delta = -0.1483`, `p = 0.0027`; gated ABMIL `0.6175`), `Geneformer V2-104M-CLcancer` (`0.5730`, `delta = -0.1329`, `p = 0.0048`), and `TranscriptFormer tf_sapiens` (`0.5733` across `k = 8`, `n = 145` vs matched `CXCL13` `0.7131`, `delta = -0.1398`, `p = 0.0056`). Across all `348` non-`CXCL13` model, probe, compartment (`AllCells`, `ImmuneOnly`, `T/NK`, `Myeloid`), and endpoint (`RECIST`, `Pathologic Mandard12`, `Smart-seq2`, `Sorted`, `Unsorted`) evaluations, zero (`0/348`) exceeded `CXCL13` with statistical significance, and anchor-stacking scFM predictions onto `CXCL13` yielded no significant incremental gain (`delta = -0.0092` to `-0.0056` in `DL9 AllCells`, all `p >= 0.35`). Finally, a four-regime leakage ablation on identical embeddings proves why prior studies report much higher performance: random cell-level 80/20 splitting (`Regime A1`) artificially inflates `scGPT` AUROC from `0.558` to `0.584` up to `0.959` to `0.961` (`+0.38` to `+0.40`), pooled mixed-cohort 5-fold donor cross-validation (`Regime C`) adds `+0.050` to `+0.075` via between-cohort batch and base-rate shortcuts, and intra-cohort donor cross-validation (`Regime B`) reaches `0.96` to `1.00` in biopsy-site-confounded `GSE169246` despite collapsing under LOCO. Strict donor-level LOCO validation against minimal single-gene and classical pseudobulk controls is essential before attributing clinical immunotherapy predictive utility to single-cell foundation models.

***

## 1. Introduction

Foundation models trained on large single-cell RNA-seq atlases, including `scGPT` (Cui et al., *Nature Methods* 2024), `Geneformer V2` (Theodoris et al., *Nature* 2023 and V2 cancer-expanded checkpoints), and `TranscriptFormer` (Pearce et al., CZI 2025), have rapidly become standard feature extractors in computational biology. Recent oncology benchmarks have evaluated these embeddings on tumor microenvironment annotation, cancer subtyping, and treatment response prediction using intra-cohort cross-validation or pooled multi-cohort splits, often reporting high discrimination metrics. At the same time, methodological audits have questioned whether general-purpose scFMs consistently outperform classical linear baselines in zero-shot or linear-probe settings (Kedzierska et al., *Genome Biology* 2025; Souza and Mehta, arXiv `2602.16696`, 2026).

In clinical immuno-oncology, predicting baseline response to immune checkpoint blockade (ICB) from single-cell RNA-seq poses a far harder generalization test than cell-type classification. Clinical cohorts are small (`7` to `34` evaluable pre-treatment patients per study), span heterogeneous tumor types, treatment backbones (monotherapy vs chemo-immunotherapy vs anti-PD-1 plus TKI or radiotherapy), tissue sorting protocols (`CD45+` FACS vs unsorted whole tumor), biopsy sites (primary tumor vs lymph node or visceral metastasis), and outcome definitions (radiologic RECIST vs pathologic regression). In our preceding benchmark (`io-sc-loco-benchmark`, Zenodo `10.5281/zenodo.25548308`), we showed across 10 open harmonized immunotherapy cohorts that a single biologically grounded chemokine, `CXCL13` (a marker of tumor-reactive T cells and tertiary lymphoid structure activity), achieved donor-level LOCO AUROC `0.706` (`k = 9`, `177` donors) and was not significantly outperformed by 36 curated multi-gene signatures, cell-fraction models, or classical pseudobulk classifiers.

That result raises a direct empirical question for the 2026 single-cell foundation model literature: **do large pretrained scFMs (`51M` to `368M` parameters) extract generalizable cross-cohort immunotherapy response representations that surpass single-gene `CXCL13` or classical inductive `HVG+PCA` under identical zero-leakage donor-level LOCO evaluation, or do high reported AUROCs largely reflect evaluation leakage?**

To answer this rigorously and transparently, we conducted a controlled end-to-end evaluation with three design invariants:

1. **Exact alignment to a locked multi-cohort clinical benchmark:** We reused the exact cohort harmonization, donor IDs, compartment definitions (`AllCells`, `ImmuneOnly`, `T/NK`, `Myeloid`), outcome labels, and statistical estimator (`w = n` sample-size-weighted LOCO AUROC, `2,000`-resample stratified paired donor bootstrap `delta`, Holm-Bonferroni correction, `MDD80`, and DerSimonian-Laird sensitivity) from `io-sc-loco-benchmark` (`v1.0.0`).
2. **Full-cell, BF16-verified extraction across diverse architectures and aggregation heads:** Rather than relying on aggressive cell subsampling or a single linear head, we extracted embeddings across `100%` of cells (`1,245,089` cells for `scGPT` and `Geneformer V2`; `796,543` cells for `TranscriptFormer`), verified BF16 vs FP32 cosine fidelity (`> 0.99999`), confirmed `CXCL13` vocabulary presence in every model, and tested zero-shot prototypes, L2 linear probes (mean, median, mean+std), gated Attention-MIL (`ABMIL`), and strictly nested out-of-fold anchor-stacking onto `CXCL13`.
3. **Quantitative four-regime leakage ablation on identical embeddings:** By applying progressively stricter splitting protocols (`Regime A1/A2` cell-random 80/20, `Regime C` pooled mixed-cohort 5-fold donor CV, `Regime B` intra-cohort 5-fold donor CV, and `Regime D` strict inductive donor LOCO) to the exact same extracted embeddings, we isolate how much apparent accuracy is created by evaluation protocol artifacts rather than transferable clinical biology.

***

## 2. Cohorts, Models, and Evaluation Protocol

### 2.1 Harmonized Clinical Cohorts and Matched Controls

All primary and sensitivity analyses use open-access pre-treatment intratumoral scRNA-seq cohorts from NCBI GEO harmonized identically to `io-sc-loco-benchmark` (`v1.0.0`; full file manifest in `data/cohorts_manifest.json`). The primary droplet-based 10x Genomics pool (`DL9`, `k = 9` cohorts, `177` donors, `1,008,053` cells) excludes `GSE205506` (`10` donors, `9 R / 1 NR`, `83,055` cells, which has only one non-responder and thus cannot yield a valid variance estimate in single-cohort bootstrap/Hanley-McNeil pooling) and separates Smart-seq2 (`GSE120575_Pre`, `19` donors, `5,928` cells) into the `DL10_SmartSeq2` sensitivity pool (`k = 10`, `196` donors, `1,013,981` cells). Three matched non-IO or sequential-treatment arms (`GSE169246_Chemo`, `GSE266919_Chemo`, and `GSE314906_seq`; `25` donors, `148,053` cells) serve as IO-specificity controls.

| Cohort ID | Cancer Type | Platform & Sorting | Regimen | Endpoint | Donors (R / NR) | Cells (`AllCells`) | Cells (`T/NK`) | Primary Pool |
| - | - | - | - | - | - | - | - | - |
| `GSE169246_IO` | TNBC | 10x, `CD45+` | Atezo + paclitaxel | RECIST | `9` (`4 / 5`) | `60,437` | `33,402` | `DL9`, `RECIST4`, `Sorted5` |
| `GSE266919_IO` | TNBC | 10x, `CD45+` | Atezo + nab-paclitaxel | RECIST | `16` (`7 / 9`) | `90,125` | `58,839` | `DL9`, `RECIST4`, `Sorted5` |
| `GSE123813_BCC` | BCC | 10x, mixed/sorted | Anti-PD-1 mono | RECIST | `11` (`6 / 5`) | `21,328` | `13,980` | `DL9`, `RECIST4`, `Sorted5` |
| `GSE235863` | HCC (HBV+) | 10x, `CD45+` | Anti-PD-1 + lenvatinib | RECIST | `7` (`4 / 3`) | `36,411` | `27,043` | `DL9`, `RECIST4`, `Sorted5` |
| `GSE232240` | HNSCC | 10x, `CD45+` | Nivo + ipi / nivo | Pathologic | `18` (`11 / 7`) | `15,410` | `10,453` | `DL9`, `Path5`, `Sorted5` |
| `GSE314906_IO` | ESCC | 10x, unsorted | Anti-PD-1 + chemo | Clinical / Mandard | `32` (`26 / 6`)* | `299,032` | `148,587` | `DL9`, `Unsorted4` |
| `GSE236581` | CRC | 10x, unsorted | Anti-PD-1 ICB | Pathologic | `22` (`12 / 10`) | `105,959` | `43,888` | `DL9`, `Path5`, `Unsorted4` |
| `GSE286827` | HNSCC | 10x, unsorted | Neoadjuvant ICB | Pathologic | `28` (`7 / 21`) | `226,534` | `73,380` | `DL9`, `Path5`, `Unsorted4` |
| `GSE246613` | TNBC | 10x, unsorted | Pembro + RT | Pathologic pCR | `34` (`18 / 16`) | `152,817` | `54,781` | `DL9`, `Path5`, `Unsorted4` |
| `GSE120575_Pre` | Melanoma | Smart-seq2, `CD45+` | Anti-PD-1 / CTLA-4 | RECIST | `19` (`9 / 10`) | `5,928` | `4,750` | `DL10_SmartSeq2` |
| `GSE169246_Chemo` | TNBC | 10x, `CD45+` | Paclitaxel alone | RECIST | `6` (`3 / 3`) | `28,782` | `19,001` | Matched Control |
| `GSE266919_Chemo` | TNBC | 10x, `CD45+` | Nab-paclitaxel alone | RECIST | `12` (`5 / 7`) | `52,811` | `34,548` | Matched Control |
| `GSE314906_seq` | ESCC | 10x, unsorted | PD-1+chemo to chemo | Clinical | `7` (`5 / 2`) | `66,460` | `32,158` | Matched Control |

*Note: For `Path5_Mandard12` (`k = 5`, `n = 132` donors), `GSE314906` uses its `31`-donor (`20 R / 11 NR`, `291,263` cells) Mandard 1 to 2 pathologic regression subset (`GSE314906_Mandard12`) rather than the `32`-donor clinical endpoint split. `GSE205506` (`10` donors, `83,055` cells) was also embedded in full for `scGPT`, `Geneformer V2`, and `Classical Cell PCA` (`1,245,089` total extracted cells), but excluded from `DL9` per pre-specified `n0 >= 2` rules.*

### 2.2 Foundation Models, Vocabulary Audit, and Extraction Fidelity

We selected four publicly released, non-gated open-weight scFM checkpoints spanning three distinct architectures (binned-expression masked transformer, rank-value encoder, and generative autoregressive transcript model), alongside two classical zero-pretraining baselines and the single-gene `CXCL13` reference (`data/study5_efficiency.csv`):

| Model | Architecture / Pretraining | Params (`M`) | Pretrain Cells (`M`) | Emb Dim | Extracted Cells | Mean Vocab Coverage | `CXCL13` in Vocab | Wall Time (`GPU-h`) | Throughput (`cells/s`) | BF16/FP32 Cosine |
| - | - | - | - | - | - | - | - | - | - | - |
| `CXCL13 (1 gene)` | Single-gene `log1p(CP10k)` | `0.0` | `0.0` | `1` | `1,245,089` | `100%` | Yes | `0.00` | N/A | Exact |
| `Classical PB HVG+PCA` | Inductive donor `HVG(2000)+PCA(64)` | `0.0` | `0.0` | `64` | `1,245,089` | `100%` | Yes | `0.00` | N/A | Exact |
| `Classical Cell PCA` | Cell `Log1p+HVG(2000)+PCA(128)` | `0.0` | `0.0` | `128` | `1,245,089` | `100%` | Yes | `0.16` (CPU) | `2,162.0` | Exact |
| `scGPT (whole-human)` | Binned value + gene transformer | `51.3` | `33.0` | `512` | `1,245,089` | `76.21%` | Yes | `0.50` | `697.6` | `0.999993` |
| `scGPT (pan-cancer)` | Binned value + gene transformer | `51.3` | `5.7` | `512` | `1,245,089` | `76.21%` | Yes | `0.49` | `711.4` | `0.999999` |
| `Geneformer V2-104M-CLcancer` | Rank-value BERT (`ctx <= 4096`) | `104.0` | `104.0` | `768` | `1,245,089` | `59.85%` | Yes | `1.64` | `211.4` | `0.999994` |
| `TranscriptFormer (tf_sapiens)` | Generative transformer (Ensembl) | `368.0` | `57.0` | `2048` | `796,543`* | Ensembl-mapped | Yes | `4.27` | `51.8` | Native |

*Note on `TranscriptFormer (tf_sapiens)`: Due to autoregressive inference cost (`51.8 cells/s`, `4.27` RTX 4090 GPU-hours across 11 bundles totaling `796,543` cells), `GSE314906_IO` (`299,032` cells) and `GSE314906_seq` (`66,460` cells) were not completed within the single-instance GPU budget. All `TranscriptFormer` statistical comparisons (`delta`, paired bootstrap `p`, Holm adjustment) are computed strictly against the matched `k = 8` (`n = 145` donors) `CXCL13` baseline (`0.7131`), never against the unmatched `k = 9` pool.*

All scFM embeddings were extracted in a single lossless pass per model with zero `NaN` or `Inf` values, verified against FP32 reference batches (mean cosine similarity `0.999993` to `0.999999`), and saved both as cell-level `fp16` shards (for `ABMIL` and `Regime A` leakage experiments) and exact donor-level compartment summaries (`mean`, `median`, `std`, `p75`) across `AllCells`, `ImmuneOnly`, `T/NK`, and `Myeloid`. Gene symbols were mapped to HGNC/Ensembl IDs with audited alias tables; crucially, `CXCL13` was verified present inside the active vocabulary of every single foundation model, ruling out trivial vocabulary omission as an explanation for underperformance.

### 2.3 Strictly Inductive Probes, Gated ABMIL, Anchor-Stacking, and Statistics

For every held-out test cohort `c` in a pool of `k` cohorts, all scalers, PCA rotations, prototype centroids, regularization hyperparameters, and neural weights were fitted strictly on the remaining `k - 1` training cohorts using cohort-balanced class weights (each training cohort receives equal total weight, balanced 50/50 between responders and non-responders):

- **Zero-Shot Prototype (`ZeroShot_Proto`):** Cosine similarity difference between held-out standardized donor embeddings and training-only weighted Responder vs Non-Responder unit centroids.
- **L2 Linear Probes (`LP_Mean_L2`, `LP_Median_L2`, `LP_MeanStd_L2`):** Standardized donor-level embedding summaries fed into L2 logistic regression with `C in {1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0}` chosen exclusively by nested inner-LOCO validation inside the `k - 1` training cohorts.
- **Gated Attention-MIL (`ABMIL_Gated`):** Ilse et al. (2018) gated attention network (`Linear(d_in, 128) -> LayerNorm -> GELU -> Dropout(0.25)` with `tanh/sigmoid` 64-unit attention gates, `AdamW lr=3e-4`, `weight_decay=1e-2`, `25` epochs, gradient accumulation over 8 donors, up to `1,024` cells sampled per training bag and up to `4,096` uniform-strided cells at inference, averaged across 3 random seeds) trained strictly on the `k - 1` training cohorts for `scGPT whole-human` and `scGPT pan-cancer`.
- **Strictly Nested Anchor-Stacking (`Anchor_Convex` and `Anchor_Blend50`):** Tests whether scFM representations add orthogonal predictive signal beyond `CXCL13`. Inside each outer LOCO training fold, nested inner-LOCO out-of-fold scFM predictions are combined with `CXCL13` via an unpenalized-`CXCL13` plus L2-penalized scFM convex logistic stack (`Anchor_Convex`, inner-LOCO tuned residual `C`) and a fixed 50/50 training-standardized z-score blend (`Anchor_Blend50`).
- **Statistical Inference:** Exact `io-sc-loco-benchmark` (`v1.0.0`) protocol: sample-size-weighted fixed-weight meta-AUROC (`w = n`), Hanley-McNeil within-cohort SEs, DerSimonian-Laird (`DL`) random-effects sensitivity, `2,000`-resample stratified paired donor bootstrap for `delta = AUROC(model) - AUROC(CXCL13)`, Holm-Bonferroni multiple-testing adjustment within each pool and compartment, and minimum detectable delta at 80% power (`MDD80 = 2.8016 * SE(delta)`).

***

## 3. Results

### 3.1 Primary Donor-Level LOCO Leaderboard: Single-Gene `CXCL13` Outperforms Every scFM

Under strict inductive donor-level LOCO (`DL9 AllCells`, `k = 9`, `177` donors; `k = 8`, `145` donors for `TranscriptFormer`), single-gene `CXCL13` (`0.7058`, `95% CI 0.6231` to `0.7886`, `DL 0.7301`) outperformed both classical controls and every frozen scFM across every aggregation strategy (Figure 1A; Table 1).

| Model | Probe / Aggregation | `k` (`n`) | `w = n` AUROC (`95% CI`) | `DL` AUROC | `delta` vs `CXCL13` | Paired `p` | Holm `p` | `MDD80` |
| - | - | - | - | - | - | - | - | - |
| `CXCL13 (1 gene)` | `SingleGene_LogCP10k` | `9` (`177`) | **`0.7058`** (`0.623` to `0.789`) | `0.7301` | `0.0000` | `1.000` | N/A | N/A |
| `Classical PB HVG+PCA` | `Inductive_HVG2000_PCA64_L2` | `9` (`177`) | `0.6281` (`0.542` to `0.714`) | `0.6444` | `-0.0777` | `0.0929` | `0.836` | `0.130` |
| `Classical Cell PCA` | `LP_Mean_L2` | `9` (`177`) | `0.5336` (`0.450` to `0.617`) | `0.5007` | `-0.1722` | `0.0034` | `0.078` | `0.165` |
| `scGPT (whole-human)` | `ZeroShot_Proto` | `9` (`177`) | `0.5390` (`0.445` to `0.633`) | `0.5481` | `-0.1668` | `0.00075` | `0.020` | `0.139` |
| `scGPT (whole-human)` | `LP_Mean_L2` | `9` (`177`) | `0.5841` (`0.494` to `0.674`) | `0.5921` | `-0.1218` | `0.0169` | `0.270` | `0.143` |
| `scGPT (whole-human)` | `LP_Median_L2` | `9` (`177`) | `0.5214` (`0.428` to `0.615`) | `0.5343` | `-0.1845` | `0.00030` | `0.008` | `0.143` |
| `scGPT (whole-human)` | `ABMIL_Gated` | `9` (`177`) | `0.6133` (`0.525` to `0.702`) | N/A | `-0.0925` | N/A | N/A | N/A |
| `scGPT (whole-human)` | `Anchor_Convex (+CXCL13)` | `9` (`177`) | `0.6966` (`0.613` to `0.780`) | `0.7166` | `-0.0092` | `0.378` | `1.000` | `0.029` |
| `scGPT (pan-cancer)` | `ZeroShot_Proto` | `9` (`177`) | `0.5727` (`0.480` to `0.666`) | `0.5812` | `-0.1331` | `0.0114` | `0.216` | `0.147` |
| `scGPT (pan-cancer)` | `LP_Mean_L2` | `9` (`177`) | `0.5576` (`0.466` to `0.649`) | `0.5619` | `-0.1483` | `0.0027` | `0.067` | `0.138` |
| `scGPT (pan-cancer)` | `ABMIL_Gated` | `9` (`177`) | `0.6175` (`0.529` to `0.706`) | N/A | `-0.0883` | N/A | N/A | N/A |
| `scGPT (pan-cancer)` | `Anchor_Convex (+CXCL13)` | `9` (`177`) | `0.6988` (`0.615` to `0.783`) | `0.7135` | `-0.0070` | `0.675` | `1.000` | `0.047` |
| `Geneformer V2-104M-CLcancer` | `ZeroShot_Proto` | `9` (`177`) | `0.5255` (`0.435` to `0.616`) | `0.5387` | `-0.1803` | `0.0022` | `0.057` | `0.165` |
| `Geneformer V2-104M-CLcancer` | `LP_Mean_L2` | `9` (`177`) | `0.5730` (`0.481` to `0.665`) | `0.5769` | `-0.1329` | `0.0048` | `0.101` | `0.132` |
| `Geneformer V2-104M-CLcancer` | `LP_MeanStd_L2` | `9` (`177`) | `0.5004` (`0.408` to `0.592`) | `0.5144` | `-0.2055` | `0.00021` | `0.006` | `0.156` |
| `Geneformer V2-104M-CLcancer` | `Anchor_Convex (+CXCL13)` | `9` (`177`) | `0.6992` (`0.616` to `0.783`) | `0.7206` | `-0.0066` | `0.585` | `1.000` | `0.034` |
| `TranscriptFormer (tf_sapiens)`* | `ZeroShot_Proto` | `8` (`145`) | `0.5874` (`0.490` to `0.685`) | `0.5971` | `-0.1257` | `0.0140` | `0.238` | `0.143` |
| `TranscriptFormer (tf_sapiens)`* | `LP_Mean_L2` | `8` (`145`) | `0.5733` (`0.477` to `0.670`) | `0.5818` | `-0.1398` | `0.0056` | `0.112` | `0.141` |
| `TranscriptFormer (tf_sapiens)`* | `LP_Median_L2` | `8` (`145`) | `0.6183` (`0.524` to `0.713`) | `0.6686` | `-0.0948` | `0.0579` | `0.694` | `0.140` |
| `TranscriptFormer (tf_sapiens)`* | `Anchor_Convex (+CXCL13)` | `8` (`145`) | `0.7075` (`0.619` to `0.796`) | `0.7279` | `-0.0056` | `0.349` | `1.000` | `0.017` |

*Table 1: Primary donor-level LOCO benchmark (`DL9 AllCells`, `w = n`). For `TranscriptFormer`, `delta` and `p` are computed against the matched `k = 8` (`n = 145`) `CXCL13` baseline (`0.7131`).*

Three empirical patterns stand out immediately:

1. **Every standalone scFM loses significantly to single-gene `CXCL13` and trails classical pseudobulk `HVG+PCA`:** All four scFMs cluster tightly around `0.558` to `0.584` under `LP_Mean_L2` (nominal `p = 0.0027` to `0.0169` below `CXCL13`), remaining `0.044` to `0.071` below the zero-pretraining inductive pseudobulk `HVG+PCA` baseline (`0.6281`). Cancer-specific pretraining (`scGPT pan-cancer`, `5.7M` cells; `Geneformer V2-104M-CLcancer`, `104M` cells) provided no advantage over general human pretraining (`scGPT whole-human`, `0.5841`), nor did scaling parameters 7-fold to `TranscriptFormer` (`368M`, `0.5733`).
2. **Non-linear cell-bag attention (`Gated ABMIL`) improves modestly over mean pooling but still trails both `Classical PB HVG+PCA` and `CXCL13`:** Training Ilse et al. gated attention over cell bags lifted `scGPT whole-human` from `0.5841` to `0.6133` (`+0.029`) and `scGPT pan-cancer` from `0.5576` to `0.6175` (`+0.060`), confirming that mean pooling discards some rare-population signal (such as minority tumor-reactive T cells). However, even `Gated ABMIL` remained `0.088` to `0.093` below `CXCL13` and still below linear pseudobulk `HVG+PCA` (`0.6281`).
3. **Zero statistically significant wins across all `348` evaluations, and zero orthogonal gain from anchor-stacking:** Across the entire `372`-row leaderboard (`348` non-`CXCL13` rows across 6 cohort pools, 4 compartments, 6 models, and up to 7 probes), **zero (`0/348`)** beat `CXCL13` at `p < 0.05` (the smallest `p` among all 20 numerically positive deltas was `p = 0.132`, `Holm = 1.0`, on `Geneformer V2 Anchor_Convex` in `RECIST4`). Tight `MDD80` values for `Anchor_Convex` (`0.017` to `0.047` in `DL9 AllCells`) show that the benchmark had ample statistical power to detect even modest orthogonal gains of `+0.03` to `+0.05` over `CXCL13`, yet none appeared.

![Figure 1. Primary donor-level LOCO leaderboard and endpoint stratification.](https://github.com/birnayt/scfm-io-loco-benchmark/raw/HEAD/figures/fig1_loco_leaderboard.png)
*Figure 1. (A) Sample-size-weighted donor LOCO AUROC (`DL9 AllCells`, `w = n`, `k = 9`, `n = 177`; `*k = 8, n = 145` for `TranscriptFormer`) across zero-shot prototypes, L2 linear probes, gated ABMIL, and nested anchor-stacking onto `CXCL13` (red dashed line `0.706`). Error bars show 95% confidence intervals. (B) Stratification by clinical endpoint (`RECIST k = 4, n = 43`; `Pathologic Mandard12 k = 5, n = 132`) and platform (`k = 10 + Smart-seq2, n = 196`).*

### 3.2 Four-Regime Evaluation Leakage Ablation: How `0.56` Becomes `0.96`

To explain the stark discrepancy between our strict LOCO results (`0.558` to `0.584`) and the `0.80` to `0.95+` clinical AUROCs frequently reported in single-cell foundation model studies, we ran a controlled four-regime ablation on the **exact same extracted embeddings** across `DL9` (`data/study5_leakage_ablation.csv`; Figure 2; Table 2).

| Model | Regime A1: Cell-Random 80/20 (Donor-Agg Leaked) | Regime A2: Cell-Random 80/20 (Cell-Level) | Regime C: Pooled Mixed-Cohort 5-Fold Donor CV (Global) | Regime C: Within-Cohort Mean (`w = n`) | Regime B: Intra-Cohort 5-Fold Donor CV (`w = n`) | Regime D: Strict Inductive Donor LOCO (`w = n`) | Inflation (`A1 - D`) | Inflation (`C_global - D`) |
| - | - | - | - | - | - | - | - | - |
| `Classical Cell PCA` | `0.9720` | `0.9030` | `0.5012` | `0.5586` | `0.4870` | `0.5336` | **`+0.4384`** | `-0.0324` |
| `scGPT (whole-human)` | `0.9605` | `0.8597` | `0.6338` | `0.5505` | `0.5153` | `0.5841` | **`+0.3764`** | `+0.0497` |
| `scGPT (pan-cancer)` | `0.9587` | `0.8621` | `0.6082` | `0.5320` | `0.5309` | `0.5576` | **`+0.4011`** | `+0.0506` |
| `Geneformer V2-104M-CLcancer` | N/A | N/A | `0.6475` | `0.5376` | `0.5166` | `0.5730` | N/A | **`+0.0745`** |
| `TranscriptFormer (tf_sapiens)`* | N/A | N/A | `0.5451` | `0.5038` | `0.5742` | `0.5733` | N/A | `-0.0282` |

*Table 2: Four-regime evaluation leakage ablation across identical `DL9` embeddings (`AllCells`). `Regime A1/A2` splits cells 80/20 randomly within each cohort (up to 15,000 cells/cohort) so cells from the same donor appear in both train and test. `Regime C` pools all `DL9` donors into a single repeated 5-fold donor CV without cohort holdout. `Regime B` runs repeated 5-fold donor CV separately within each cohort.*

This ablation exposes three distinct leakage mechanisms:

1. **Cell-level random splitting (`Regime A1/A2`) measures donor identity, not immunotherapy biology:** Splitting cells randomly 80/20 across the same patients allows a linear classifier to memorize donor-specific transcriptional fingerprints (germline genetics, tissue composition, ambient RNA, dissociation state). On `scGPT whole-human`, cell-level test AUROC jumps to `0.8597` and donor-aggregated test AUROC jumps to **`0.9605`** (`+0.3764` above strict LOCO); on `scGPT pan-cancer`, it jumps to **`0.9587`** (`+0.4011`). Crucially, `Classical Cell PCA` inflates even further to **`0.9720`** (`+0.4384`), proving this artifact is a property of donor pseudoreplication rather than foundation-model intelligence.
2. **Pooled mixed-cohort donor CV (`Regime C`) creates `+0.05` to `+0.075` phantom gains via batch and base-rate shortcuts:** Even when donors are strictly separated between folds, pooling unsorted and sorted cohorts with different responder prevalence (for example, `GSE314906_IO` is `81%` responders while `GSE286827` is `25%` responders) lets a classifier exploit cohort identity to rank donors globally (`Geneformer V2` global AUROC `0.6475`, `+0.0745` above LOCO; `scGPT whole-human` `0.6338`, `+0.0497`). Evaluating the **exact same out-of-fold predictions within each cohort** (`Regime C within-cohort`) immediately collapses performance back to `0.5320` to `0.5505`, confirming the global gain is pure cross-cohort confounding.
3. **Intra-cohort donor CV (`Regime B`) hides severe local confounding:** Across all 9 cohorts combined, `Regime B` (`0.487` to `0.574`) is depressed by tiny per-cohort sample sizes, masking a dramatic failure mode in confounded cohorts. In `GSE169246_IO` (where all `3/3` non-tiny pre-treatment responders are lymph-node biopsies while non-responders are predominantly non-lymph-node), intra-cohort 5-fold donor CV reaches **`0.960` (`scGPT whole-human`), `0.970` (`scGPT pan-cancer`), `0.980` (`Geneformer V2`), and `1.000` (`TranscriptFormer`)** (`data/study5_leakage_ablation.json`), even though the exact same models score only `0.40` to `0.80` on `GSE169246_IO` under cross-cohort LOCO. Single-cohort donor CV therefore rewards anatomy and technical confounders that do not transfer to external hospitals.

![Figure 2. Four-regime evaluation leakage ablation.](https://github.com/birnayt/scfm-io-loco-benchmark/raw/HEAD/figures/fig2_leakage_ablation.png)
*Figure 2. AUROC measured on identical extracted embeddings across `DL9` under four evaluation protocols, from severely leaked cell-random 80/20 splits (`Regime A1/A2`) through pooled mixed-cohort 5-fold donor CV (`Regime C`) and intra-cohort 5-fold donor CV (`Regime B`) down to strict inductive donor LOCO (`Regime D`).*

### 3.3 Endpoint, Platform, Compartment, and Matched-Control Generalization

To verify that scFM underperformance is not an artifact of endpoint heterogeneity, tissue sorting, or non-immune cell dilution, we evaluated every pre-specified stratification (Figure 1B; Figure 3):

- **Radiologic RECIST vs Pathologic Regression:** On radiologic `RECIST4` (`k = 4`, `n = 43`), `CXCL13` rises to **`0.7409`** (`95% CI 0.589` to `0.893`), while standalone scFM `LP_Mean_L2` drops sharply: `scGPT whole-human` `0.4920` (`p = 0.0246`), `scGPT pan-cancer` `0.5589` (`p = 0.0875`), `Geneformer V2` `0.3625` (`p = 0.00029`), and `TranscriptFormer` `0.5452` (`p = 0.0331`). On `Path5_Mandard12` (`k = 5`, `n = 132`), `CXCL13` achieves `0.6760` vs scFMs `0.5128` (`Geneformer V2`, `p = 0.0114`) to `0.6032` (`TranscriptFormer`, `k = 4`, `n = 102`, `p = 0.0687`).
- **Platform Shift (`DL10_SmartSeq2`, `k = 10`, `n = 196`):** Adding full-length Smart-seq2 melanoma (`GSE120575_Pre`, `n = 19`) depresses both `CXCL13` (`0.6525`, per-cohort `0.1556`) and all scFMs (`0.4843` to `0.5461`; `scGPT whole-human` drops to `0.13` on `GSE120575_Pre`, `p = 0.00049` vs `CXCL13`), whereas `Classical PB HVG+PCA` transfers robustly (`0.72` on `GSE120575_Pre`, `0.6275` overall).
- **Compartment Stratification (`DL9`, Figure 3A):** Restricting embeddings to `T/NK` cells improves `scGPT whole-human` (`0.5841` to `0.6232`, `p = 0.0559` vs `T/NK CXCL13` `0.7186`) and `scGPT pan-cancer` (`0.5576` to `0.5774`, `p = 0.0053`), while `Geneformer V2` (`0.5236`) and `TranscriptFormer` (`0.5313`) worsen in `T/NK`. In `ImmuneOnly`, `Classical PB HVG+PCA` reaches `0.6575` vs `CXCL13` `0.7004`, still ahead of all four scFMs (`0.562` to `0.607`). `Myeloid` alone is weak across all methods (`0.537` to `0.604`).
- **Sorting Stratification (`Sorted5` vs `Unsorted4`):** All scFMs perform worse on `CD45+`-sorted cohorts (`Sorted5`, `n = 61`: `0.499` to `0.621` vs `CXCL13` `0.6947`) than on unsorted whole-tumor cohorts (`Unsorted4`, `n = 116`: `0.580` to `0.681` vs `CXCL13` `0.7117`), suggesting that frozen embeddings partially track coarse immune-to-tumor cellularity rather than subtle intra-immune activation states.
- **Matched Non-IO Control Specificity (Figure 3B; `data/study5_matched_controls.csv`):** When `LP_Mean_L2` probes trained on `DL9` IO cohorts are applied zero-shot to matched chemotherapy-only TNBC arms (`GSE169246_Chemo`, `n = 6`; `GSE266919_Chemo`, `n = 12`), scFMs score `0.667` to `0.778` (`AllCells`) and `0.778` to `0.889` (`T/NK`) on `GSE169246_Chemo` (where `CXCL13` is `0.333` / `0.444`), and `0.171` to `0.400` on `GSE266919_Chemo`. Although sample sizes in matched chemo controls are small, the erratic swing between `0.17` and `0.89` underscores that frozen scFM linear probes are neither consistently IO-specific nor reliably prognostic across chemotherapy controls.

![Figure 3. Compartment stratification and matched control specificity.](https://github.com/birnayt/scfm-io-loco-benchmark/raw/HEAD/figures/fig3_compartment_and_controls.png)
*Figure 3. (A) Donor LOCO AUROC across four cellular compartments (`AllCells`, `ImmuneOnly`, `T/NK`, `Myeloid`) in `DL9` (`w = n`). (B) Zero-shot transfer of `DL9`-trained IO probes to matched chemotherapy-only (`GSE169246_Chemo`, `GSE266919_Chemo`) and sequential-treatment (`GSE314906_seq`) control cohorts (`N/A` indicates `TranscriptFormer` was not extracted on `GSE314906_seq`).*

### 3.4 Compute Scaling Pareto and Per-Cohort Heterogeneity

Plotting model parameter count and GPU extraction time against strict LOCO AUROC reveals an inverted scaling frontier (Figure 4A): increasing model capacity from `1` gene (`0` GPU-hours, AUROC `0.706`) and classical donor pseudobulk `HVG+PCA` (`0` GPU-hours, AUROC `0.628`) to `51.3M` (`0.50` GPU-h, `0.584`), `104.0M` (`1.64` GPU-h, `0.573`), and `368.0M` (`4.27` GPU-h, `0.573`) yields zero monotonic gain while increasing compute by orders of magnitude. Across individual cohorts (Figure 4B), `CXCL13` achieves AUROC `>= 0.57` in **9 of 9** 10x cohorts (`0.57` to `0.83`), whereas every scFM falls at or below chance (`<= 0.50`) in `3` to `5` of the `9` 10x cohorts (most consistently failing on `GSE123813_BCC`, `0.43` to `0.50`, and `GSE169246_IO`, `0.40` to `0.50` for `scGPT` and `Geneformer V2`).

![Figure 4. Parameter and compute scaling vs per-cohort LOCO matrix.](https://github.com/birnayt/scfm-io-loco-benchmark/raw/HEAD/figures/fig4_efficiency_and_heatmap.png)
*Figure 4. (A) Model parameter count (log scale) and RTX 4090 GPU extraction hours vs primary `DL9 AllCells` donor LOCO AUROC. (B) Per-cohort inductive LOCO AUROC heatmap across all 10 immunotherapy cohorts (`AllCells`; `N/A` denotes `GSE314906` not extracted for `TranscriptFormer`).*

***

## 4. Discussion and Limitations

Our benchmark delivers a clear, bounded negative result for frozen single-cell foundation model embeddings in cross-cohort immunotherapy prediction, together with a concrete methodological diagnosis of why earlier evaluations looked far more optimistic.

**Why do frozen scFMs underperform single-gene `CXCL13` and inductive pseudobulk `HVG+PCA`?** Three mechanistic factors are visible directly in our data. First, pretrained scFMs optimize masked-gene reconstruction or cell-identity objectives across healthy and diseased reference atlases; their leading variance directions encode broad cell lineage, cell cycle, tissue origin, and technical library structure rather than the narrow, low-abundance transcriptional axis (`CXCL13+` tumor-reactive T cells / TLS activity) that predicts ICB benefit across solid tumors. Second, mean or median pooling across `512` to `2,048` dense dimensions dilutes rare-cell signal and introduces severe `p >> n` overfitting when only `143` to `170` training donors are available across 8 training cohorts (even with nested L2 regularization). Consistent with this mechanism, switching from mean pooling to `Gated ABMIL` improved `scGPT` by `+0.029` to `+0.060`, and classical donor-level pseudobulk `HVG+PCA` (`0.628`) substantially beat cell-level `Classical Cell PCA` (`0.534`), because summing counts into donor pseudobulks denoises dropout before dimensionality reduction. Third, `Geneformer V2` rank-value tokenization (`59.9%` vocabulary coverage) and `scGPT` expression binning (`76.2%` coverage) compress quantitative dynamic range on sparse, biologically decisive immune chemokines.

**Explicit boundaries and limitations:**
1. **Frozen embeddings vs end-to-end fine-tuning:** We evaluated frozen zero-shot embeddings with inductive linear probes, `Gated ABMIL`, and anchor-stacking. We did not perform end-to-end LoRA or full-weight fine-tuning of scFMs directly against donor clinical labels; while fine-tuning `51M` to `368M` parameters on `143` to `170` training donors carries high overfitting risk under LOCO, end-to-end task-adapted architectures remain an empirical question for future work.
2. **Incomplete `TranscriptFormer` and `ABMIL` matrix:** `TranscriptFormer (tf_sapiens)` was extracted on `796,543` cells across `k = 8` `DL9` cohorts (`n = 145`, excluding `GSE314906`) due to inference throughput (`51.8 cells/s`), and `Gated ABMIL` / `Regime A` cell-level splits were run on the `scGPT` and `Classical Cell PCA` cell shards. All `TranscriptFormer` comparisons are strictly paired to its exact 8-cohort subset (`CXCL13 = 0.7131`), and `ABMIL` on both `scGPT` checkpoints clearly quantifies the non-linear pooling ceiling (`0.613` to `0.618`) relative to linear probes (`0.558` to `0.584`).
3. **Sample size and statistical power:** With `177` primary donors across `9` cohorts, standalone probe `MDD80` is `0.13` to `0.14` AUROC, meaning small differences between competing scFMs cannot be separated statistically. By contrast, `Anchor_Convex` achieves `MDD80 = 0.017` to `0.047`, conclusively ruling out large orthogonal gains over `CXCL13` on this cohort pool.
4. **Cross-platform generalization:** The steep drop of `CXCL13` (`0.156`) and scFMs (`0.13` to `0.51`) on Smart-seq2 melanoma (`GSE120575_Pre`) highlights that neither single-gene thresholds nor frozen droplet-biased embeddings automatically survive major protocol and tumor-type shifts without calibration.

**Practical takeaway for clinical single-cell ML:** Any claim that a single-cell foundation model predicts patient-level immunotherapy response should be required to report (i) strict inductive donor-level Leave-One-Cohort-Out AUROC across multiple independent studies, (ii) a matched leakage ablation confirming the absence of cell-level or pooled-cohort shortcuts, and (iii) paired statistical comparison against single-gene `CXCL13` and inductive donor pseudobulk `HVG+PCA`.

***

## 5. Reproducibility and Data Availability

All derived evaluation tables (`data/study5_loco_leaderboard.csv`, `data/study5_loco_full.json`, `data/study5_leakage_ablation.csv`, `data/study5_leakage_ablation.json`, `data/study5_efficiency.csv`, `data/study5_matched_controls.csv`, `data/cohorts_manifest.json`), full GPU extraction and evaluation source code (`src/`), figure regeneration scripts (`scripts/make_figures.py`), and programmatic verification tests (`scripts/verify_numbers.py`) are publicly available at [https://github.com/birnayt/scfm-io-loco-benchmark](https://github.com/birnayt/scfm-io-loco-benchmark). Underlying raw scRNA-seq count matrices are publicly hosted on NCBI GEO under their original accessions listed in `data/cohorts_manifest.json`, and pretrained model weights are distributed upstream by `bowang-lab/scGPT`, `ctheodoris/Geneformer`, and `czi-ai/transcriptformer`.

***

## References

1. Rodrigues, L. F. (2026). *Inductive Leave-One-Cohort-Out Benchmark of Single-Cell Immunotherapy Biomarkers (`io-sc-loco-benchmark` v1.0.0)*. Zenodo. `https://doi.org/10.5281/zenodo.25548308`.
2. Cui, H., Wang, C., Maan, H., Pang, K., Luo, F., Duan, N., and Wang, B. (2024). scGPT: toward building a foundation model for single-cell multi-omics using generative AI. *Nature Methods*, 21, 1470 to 1480.
3. Theodoris, C. V., Xiao, L., Chopra, A., et al. (2023). Transfer learning enables predictions in network biology. *Nature*, 618, 616 to 624 (and Geneformer V2-104M cancer-expanded release, `ctheodoris/Geneformer`).
4. Pearce, J. D., et al. (2025). TranscriptFormer: A single-cell generative foundation model (`czi-ai/transcriptformer`, `tf_sapiens`). Chan Zuckerberg Initiative.
5. Ilse, M., Tomczak, J. M., and Welling, M. (2018). Attention-based deep multiple instance learning. *Proceedings of ICML 2018*, PMLR 80, 2127 to 2136.
6. Kedzierska, K. Z., Crawford, L., Amini, A. P., and Lu, A. X. (2025). Zero-shot evaluation reveals limitations of single-cell foundation models. *Genome Biology*, 26, 101.
7. Roman, S., Johri, S., Conci, N., Van Allen, E. M., and Elmarakeby, H. (2025). Benchmarking single-cell foundation models in clinical oncology. *bioRxiv*, `10.1101/2025.10.31.685892`.
8. Souza, A., and Mehta, P. (2026). Evaluating TranscriptFormer against classical linear and pseudobulk baselines. *arXiv*, `2602.16696`.
9. Zhang, Y., et al. (2021). Single-cell analyses reveal key immune cell subsets associated with response to PD-L1 blockade in triple-negative breast cancer (`GSE169246`). *Cancer Cell*, 39(12), 1578 to 1593.
10. Yost, K. E., et al. (2019). Clonal replacement of tumor-specific T cells following PD-1 blockade (`GSE123813`). *Nature Medicine*, 25, 1251 to 1259.
11. van der Leun, A. M., et al. (2023). Dual immune checkpoint blockade induces analogous alterations in the peripheral and tumor-infiltrating T cell compartments (`GSE232240`, IMCISION). *Cancer Discovery*, 13(10).
12. Sade-Feldman, M., et al. (2018). Defining T cell states associated with response to checkpoint immunotherapy in melanoma (`GSE120575`). *Cell*, 175(4), 998 to 1013.
