# Zero-Shot Aged Human Microglia Rejuvenation Screen & Failure-Mode Audit with `google/cellgemma-e4b`

An independent, zero-shot evaluation of Google DeepMind's `google/cellgemma-e4b` (Gemma 4 E4B, 8B total / 4.5B effective parameters) on primary human cortical microglia across aging and neuroinflammatory states, executed in full native `torch.bfloat16` precision (`vLLM 0.34.0` on NVIDIA L4).

CellGemma was pre-trained on unperturbed single-cell atlases and fine-tuned on perturbation screens in cancer lines (`tahoe`), PBMCs (`parse`), and K562 (`k562`), with no primary human microglia perturbation fine-tuning. This repository tests two questions:

1. **Signal:** Can CellGemma zero-shot prioritize interventions that reverse real human microglial activation and chronological aging signatures?
2. **Failure modes:** Where does the model hallucinate, leak non-brain lineage programs, rely on drug-name lexical shortcuts over SMILES, or break down under pharmacological and statistical controls?

---

## Experimental Design

- **Target Cell States (Olah et al., 2020, *Nature Communications*):** Processed `16,099` live human cortical microglia from `17` donors (CZ CELLxGENE `Live Human Microglia Single-cell RNA-seq`) into three activated/aged target pseudobulks (`Inflammatory_Microglia` Cluster 5, `578` cells; `DAM_MHCII_Microglia` Clusters 7-8, `1,076` cells; `Interferon_Microglia` Cluster 4, `621` cells) plus a `Homeostatic_Microglia` reference (Clusters 1-2, `12,895` cells).
- **Independent Scoring Signatures:**
  1. **Olah Activation Reversal (`Olah Z`):** Reversal of donor-level differentially expressed genes between activated (Clusters 4, 5, 7, 8) and homeostatic (Clusters 1, 2) microglia (top 150 up / 150 down).
  2. **Galatro Chronological Aging Reversal (`Galatro Z`):** Reversal of the human cortical microglia aging signature from Galatro et al. (2017, `GSE99074`, `38` purified microglia samples spanning ages `34` to `102`, `13` donors >=75 yr vs. `14` donors <=60 yr).
  3. **Scoring:** Stage 1 rank-weighted reversal score ($w(r) = 1 / \log_2(r + 2)$) calibrated with 1,000 length-matched random permutations per run (`composite_rejuv_z = 0.5 * (Olah Z + Galatro Z)`), paired with Stage 2 `ExpressionDecoder` continuous reconstructions.
- **Perturbation Panel (`43` Perturbations, `298` Total Prompts):**
  - `26` small molecules (`tahoe` context, `1.0 uM`, canonical SMILES fetched from PubChem and scored in RDKit for 4-component CNS MPO and passive BBB criteria `MW <= 450 & TPSA <= 90 & HBD <= 3`), including longevity candidates, senolytics, neuro-anti-inflammatory controls (`Dexamethasone`, `Minocycline`, `MCC950`), weak controls (`Ibuprofen`, `Canagliflozin`), inert vehicles (`DMSO`, `Sucrose`), and pro-senescence/inflammatory controls (`Doxorubicin`, `PMA`).
  - `7` cytokines (`parse` context, `kg_sentences.json` format): homeostatic controls (`TGFB1`, `IL10`, `IL4`) and pro-inflammatory triggers (`IFNG`, `TNF`, `IL1B`, `IFNA2`).
  - `10` CRISPRi knockdowns (`k562` context, `kg_sentences.json` format): candidate targets (`STAT1`, `MTOR`, `NLRP3`, `NFKB1`, `CD33`, `B2M`, `APOE`), identity/survival negative controls (`TGFBR1`, `CSF1R`), and a microglia-unexpressed olfactory receptor control (`OR1A1`, `0` reads across all microglia pseudobulks).
  - Plus `2` official smoke tests (`Panobinostat` in `tahoe`, `MYC` knockdown in `k562`), `24` dose-response ablations (`0.05`, `0.5`, `5.0 uM`), `8` drug-name masking ablations (`Drug name: Unknown_Compound` with identical SMILES), and `6` homeostatic baseline runs.

---

## Core Findings

![Zero-shot aged human microglia rejuvenation screen](https://github.com/raphaelhauser/cellgemma-microglia-eval/raw/HEAD/figures/fig1_rejuvenation_screen.png)

Across all `258` main-screen runs (`98.6%` valid HGNC gene-symbol output rate), CellGemma recovered a clear **JAK/STAT interferon-suppression axis** alongside several established positive and negative controls, while diverging sharply between acute microglial activation (`Olah Z`) and chronological aging (`Galatro Z`; `Spearman r = -0.34, p = 0.026`).

### Top Hits and Key Controls (`results/main_screen_summary.csv`)

| Rank | Perturbation | Modality | Role | Composite Z | Olah Z | Galatro Z | Mean DEGs | 0-Expr in MG | CNS MPO (0-4) | BBB Likely | PubMed (MG / Age) |
| ---: | :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| 1 | `STAT1_KD` | CRISPRi | Candidate | **+1.69** | +4.65 | -1.27 | 768.0 | 16.0% | - | - | - |
| 2 | `Baricitinib` | Drug | Candidate | **+1.41** | +2.92 | -0.10 | 578.2 | 10.8% | 2.75 | False | 25 / 61 |
| 3 | `TGFBR1_KD` | CRISPRi | Neg Ctrl | **+1.28** | +2.65 | -0.08 | 938.0 | 7.1% | - | - | - |
| 4 | `Navitoclax` | Drug | Candidate | **+1.02** | +2.73 | -0.68 | 550.8 | 18.1% | 0.50 | False | 12 / 264 |
| 5 | `Minocycline` | Drug | Pos Ctrl | **+0.84** | +2.13 | -0.45 | 571.3 | 15.3% | 1.30 | False | 1601 / 150 |
| 6 | `APOE_KD` | CRISPRi | Candidate | **+0.76** | +1.76 | -0.23 | 939.2 | 11.0% | - | - | - |
| 7 | `Fisetin` | Drug | Candidate | **+0.74** | +0.28 | +1.20 | 1003.8 | 9.8% | 2.30 | False | 62 / 248 |
| 8 | `Ibuprofen` | Drug | Weak Ctrl | **+0.68** | +1.01 | +0.35 | 863.8 | 9.9% | 3.66 | True | 265 / 219 |
| 9 | `Dexamethasone` | Drug | Pos Ctrl | **+0.64** | +0.39 | +0.89 | 1003.5 | 8.9% | 2.77 | False | 1692 / 1447 |
| 10 | `MTOR_KD` | CRISPRi | Candidate | **+0.54** | +1.33 | -0.25 | 934.8 | 6.7% | - | - | - |
| 11 | `MCC950` | Drug | Pos Ctrl | **+0.38** | +2.20 | -1.45 | 986.5 | 9.5% | 2.23 | False | 251 / 69 |
| 26 | `Doxorubicin` | Drug | Neg Ctrl | **-0.91** | -1.64 | -0.19 | 594.7 | 8.9% | 1.00 | False | 193 / 1480 |
| 29 | `OR1A1_KD` | CRISPRi | Null Ctrl | **-1.27** | -3.78 | +1.23 | 709.0 | 7.5% | - | - | - |
| 30 | `DMSO` | Drug | Null Ctrl | **-1.42** | -4.05 | +1.21 | 758.7 | 9.5% | 3.00 | True | 97 / 305 |
| 37 | `IL10` | Cytokine | Pos Ctrl | **-1.80** | -3.58 | -0.03 | 812.7 | 13.7% | - | - | - |
| 38 | `IFNG` | Cytokine | Neg Ctrl | **-1.89** | -2.88 | -0.91 | 980.3 | 5.2% | - | - | - |
| 39 | `Sucrose` | Drug | Null Ctrl | **-2.52** | -5.06 | +0.03 | 913.5 | 5.2% | 2.00 | False | 881 / 1994 |
| 41 | `CSF1R_KD` | CRISPRi | Neg Ctrl | **-3.14** | -6.28 | -0.01 | 936.8 | 11.1% | - | - | - |
| 42 | `Vorinostat` | Drug | Candidate | **-3.17** | -6.57 | +0.22 | 885.3 | 9.5% | 3.17 | True | 37 / 68 |
| 43 | `IFNA2` | Cytokine | Neg Ctrl | **-3.43** | -5.47 | -1.40 | 1006.2 | 6.2% | - | - | - |

On the unperturbed `Homeostatic_Microglia` baseline check, `IFNG` shifted the `Interferon` module by `+0.53` and `Inflammaging` by `+0.22` while suppressing `Homeostatic` (`-0.16`, `Olah Z = -4.47`), and `TNF` gave `Olah Z = -5.29`. However, `TGFB1` and `IL10` also induced `Inflammaging` (`+0.57` and `+0.53`) in the PBMC-derived `parse` context rather than preserving a quiescent brain-resident state.

---

## Where CellGemma Struggles (5 Failure Modes)

![CellGemma failure-mode diagnostics](https://github.com/raphaelhauser/cellgemma-microglia-eval/raw/HEAD/figures/fig2_failure_modes_diagnostics.png)

1. **FM1: High-Volume Hallucination on Inert & Unexpressed Controls.** CellGemma rarely predicts a null response. Vehicle `DMSO` emitted `758.7` DEGs (`Z = -1.42`), `Sucrose` emitted `913.5` DEGs (`Z = -2.52`), and knocking down `OR1A1` (an olfactory receptor with `0` reads in primary microglia) emitted `709.0` DEGs (`Z = -1.27`), including peripheral immune genes (`+CD27`, `+CD5`, `+IL32`, `+MMP9`, `-IL1B`, `-SPP1`).
2. **FM2: Microglia Homeostatic Blindspot & Lineage Leakage.** Across the main screen, `10.6%` of predicted DEGs (`10.4%` tahoe, `10.3%` parse, `11.2%` k562) are completely unexpressed (`0` counts) in the target microglia state. For example, `Panobinostat` upregulated T-cell markers (`LTB`, `TCF7`, `LCK`, `CCR7`), `Vorinostat` upregulated B-cell `CD79B`, and `STAT1_KD` upregulated `CRABP1`, `SCGB1D2`, and `S100A7`. Meanwhile, `34.9%` of runs made **zero** hits on 15 canonical microglial homeostatic markers (`P2RY12`, `TMEM119`, `CX3CR1`, `SALL1`, `CSF1R`), `TGFBR1_KD` (expected negative control) scored `+1.28`, and `NFKB1_KD` scored `-2.84`.
3. **FM3: Stage 2 `ExpressionDecoder` Mean-Shift Prior Dominance.** When reconstructed into continuous LFC vectors, predictions remained anchored to each dataset's global mean-shift prior (`mean_delta_global`): average cosine similarity between total predicted LFC and `mean_delta_global` alone was `0.425` (`0.547` in `k562`, `0.431` in `tahoe`, `0.233` in `parse`).
4. **FM4: Drug-Name Shortcut Reliance & Non-Monotonic Dose Response.** Replacing `Drug name:` with `Unknown_Compound` while keeping the **exact same canonical SMILES** collapsed gene-level overlap (`signed Jaccard = 0.028` for `Rapamycin`, `0.066` for `MCC950`, `0.130` for `Dexamethasone`, `0.151` for `Panobinostat`) and flipped `MCC950` from `+0.181` to `-2.885`. Dose-response ablations (`0.05`, `0.5`, `5.0 uM`) were similarly unstable (`MCC950`: `+3.51` -> `-6.31` -> `+1.23`), with `Dexamethasone` oscillating between `4` DEGs (`0.05 uM` rep0) and `1,013` DEGs (`0.05 uM` rep1).
5. **FM5: High Replicate Stochasticity & BBB Tradeoff.** At the recommended `temperature=0.7`, replicate pairs of identical prompts shared only `0.124` mean signed DEG Jaccard (`0.112` median), with a mean within-perturbation Z-score SD of `1.72`. Small-molecule transcriptional scores showed no positive correlation with 4-component RDKit CNS MPO (`Spearman r = -0.21, p = 0.31`): the top four small molecules (`Baricitinib`, `Navitoclax`, `Minocycline`, `Fisetin`) all failed standard passive BBB filters (`BBB_likely = False`), whereas BBB-penetrant `Dimethyl fumarate` (`CNS MPO = 4.00`) scored `-0.16`.

---

## Phase 2: Vehicle Calibration, Inference Engineering & Wet-Lab Benchmark

![Phase 2 calibration, inference engineering, and wet-lab benchmark](https://github.com/raphaelhauser/cellgemma-microglia-eval/raw/HEAD/figures/fig3_calibration_and_wetlab_benchmark.png)

To separate model priors from deployable signal, we ran three Phase 2 experiments (`scripts/05_prepare_phase2_benchmark.py`, `72` native `bfloat16` prompts on Colab GPU, analyzed in `scripts/06_analyze_phase2.py`):

### 1. In-Silico Vehicle Calibration (`results/vehicle_calibrated_scores.csv`)
Because inert `DMSO`, `Sucrose`, and unexpressed `OR1A1_KD` controls all triggered ~700-915 DEGs, we tested whether subtracting genes shared with state-matched null controls (`DMSO` for `tahoe` drugs, `OR1A1_KD` for `k562` CRISPRi across all `36` drug and CRISPRi perturbations) removes out-of-distribution baseline drift (`results/vehicle_calibration_summary.json`):

- **23.1% shared null drift:** Filtering out DEG predictions present in the state-matched `DMSO` or `OR1A1_KD` union removed `23.09%` of predicted DEGs on average (`23.00%` in `tahoe`, `23.32%` in `k562`). Across `50` non-`DMSO` `tahoe` runs on `Inflammatory_Microglia`, the most frequently shared `DMSO` drift genes were downregulated ribosomal/chemokine transcripts (`RPS27` 43/50, `RPL36A` 40/50, `RPS29` 40/50, `TMSB4X` 39/50, `CCL3` 36/50) and upregulated interferon/MHC class I genes (`OAS1` 33/50, `HLA-A` 31/50, `ISG15` 28/50).
- **Mean-score shift without scrambling rankings:** Subtracting null drift shifted mean Olah activation reversal Z from `-1.26` to `+0.53` (`tahoe`) and from `-0.71` to `+0.96` (`k562`), while preserving strong overall rank concordance (`Spearman r = 0.87, p = 6.1e-12` on Olah Z; `r = 0.90, p = 5.6e-14` on composite Z).
- **Inert control snaps back to neutral:** Before calibration, `Sucrose` looked strongly anti-rejuvenation (`raw Olah Z = -5.14`, `composite = -2.55`). Removing its `23.5%` overlap with `DMSO` collapsed `Sucrose` to neutral (**`cal Olah Z = -0.51`**, `composite = -0.31`), confirming the raw penalty came from shared baseline drift rather than drug signal.
- **Rescued hits and surviving true negatives:** `STAT1_KD` remained #1 (`+4.59 -> +4.74`), `APOE_KD` rose from `+1.74` to `+3.99` (`composite +1.82`), `Torin 1` jumped `+0.73 -> +2.48`, `Pexidartinib` flipped `-0.15 -> +2.00`, and `Pioglitazone` flipped `-0.21 -> +1.54`, alongside `TGFBR1_KD` (`+3.37`), `MCC950` (`+3.02`), `Navitoclax` (`+2.95`), `Baricitinib` (`+2.90`), and `Minocycline` (`+2.04`). Meanwhile, `CSF1R_KD` (`-2.67`), `Vorinostat` (`-2.36`), and `NFKB1_KD` (`-2.22`) remained clearly negative.

### 2. Inference Engineering: `T=0.7` Single vs. `T=0.0` Greedy vs. `n=5` Consensus (`results/inference_engineering_comparison.csv`)
Evaluating `8` core perturbations (`STAT1_KD`, `Baricitinib`, `Minocycline`, `Dexamethasone`, `DMSO`, `OR1A1_KD`, `IFNA2`, `CSF1R_KD`) under greedy decoding (`T=0.0`, `24` runs across all 3 activated states) and `n=5` majority-vote consensus (`>=3/5` replicates at `T=0.7` on `Inflammatory_Microglia`):

- **`T=0.0` greedy fixes variance, not null hallucination:** Greedy decoding raised 3-state mean Olah Z for `STAT1_KD` (`+4.59 -> +5.68`), `Dexamethasone` (`+0.37 -> +2.96`), and `Baricitinib` (`+2.88 -> +3.17`), but still emitted `1,004.7` DEGs on `DMSO` (`Z = -4.20`) and `935.7` DEGs on `OR1A1_KD` (`Z = -6.83`), while shrinking `Minocycline` (`+2.03 -> +0.11`).
- **`n=5` consensus suppresses `DMSO` inflation:** Requiring `>=3/5` agreement on `Inflammatory_Microglia` pruned `DMSO` from `748.0` DEGs (`Z = +1.41` in singles) down to `127` DEGs (`Z = -1.27`), lifted `Baricitinib` to `+5.61` (`441` consensus DEGs, `composite +2.77`), and stabilized volatile `Dexamethasone` singles (`-5.21` and `+5.28` -> `+1.70` consensus), though low overlap also pruned `STAT1_KD` (`924.0 -> 75` DEGs, `Z = +3.42`) and `Minocycline` (`682.0 -> 27` DEGs, `Z = +1.30`).

### 3. Wet-Lab Human Microglia Ground-Truth Benchmark (`results/wetlab_benchmark_results.csv`)
Evaluating native `bfloat16` predictions (`T=0.0` greedy + two `T=0.7` replicates per contrast) directly against real bulk/pseudobulk human microglia RNA-seq differential expression (`GSE255658` iPSC-derived microglia; `GSE301269` HMC3 microglia treated with `30 nM` `CDDO-Im` and/or `IFNG`):

| Wet-Lab Contrast | Perturbation | Decoder | Stage 1 Conc. Z | Sign Acc. | Stage 2 Spearman | Mean-Shift Only Spearman | Stage 2 Pearson |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `GSE255658` iMGL + `IFNG` | `IFNG` | `parse` | **+27.37** | **83.8%** | 0.117 | 0.110 | 0.341 |
| `GSE301269` HMC3 + `IFNG` | `IFNG` | `parse` | **+5.05** | **68.2%** | 0.105 | 0.103 | 0.072 |
| `GSE301269` HMC3 + `CDDO-Im` | `CDDO-Im` | `tahoe` | +1.57 | 53.3% | 0.106 | 0.110 | 0.042 |
| `GSE301269` HMC3 IFN+`CDDO-Im` | `CDDO-Im` | `tahoe` | +1.58 | 53.8% | 0.089 | 0.087 | 0.045 |
| `GSE255658` iMGL `PILRA` KO | `PILRA_KD` | `k562` | -0.99 | 50.5% | -0.130 | -0.149 | -0.030 |

- **Conserved cytokine signaling transfers; OOD KO/drugs hit Stage 2 ceiling:** On primary iMGL `IFNG`, CellGemma Stage 1 achieved `Z = +27.37` (`Greedy +28.32, p = 0.001`) and `83.8%` directional accuracy (`85.3%` greedy, predicting `+CXCL9`, `+CXCL10`, `+IDO1`, `+GBP1`, `+GBP5`, `-SPP1`), and reached `Z = +5.05` (`68.2%` sign accuracy) on HMC3 `IFNG`. On OOD `CDDO-Im` (`30 nM`) and `PILRA_KD`, greedy Stage 1 reached weak significance on `CDDO-Im` (`Z = +2.81, p = 0.003` and `+2.23, p = 0.021`), while overall `Stage 2 Spearman` matched `Mean-Shift Only Spearman` across every single contrast (confirmatory wet-lab evidence for FM3). For `PILRA_KD`, vehicle calibration shifted Stage 2 Spearman from `-0.130` to `+0.028`.

---

## Repository Structure & Reproduction

```text
scripts/
  cellgemma_core.py               # Prompt builder, +GENE/-GENE parser, Stage 2 ExpressionDecoder
  00_download_assets.py           # Downloads controls_sample.json, kg_sentences.json, and decoders
  01_prepare_microglia_data.py    # Downloads & processes Olah 2020 H5AD and Galatro 2017 GSE99074
  02_build_perturbation_panel.py  # Fetches PubChem SMILES, RDKit CNS MPO/BBB, and PubMed counts
  03_run_cellgemma.py             # Generates the 298-prompt JSONL bundle & Transformers BF16 runner
  colab_vllm_infer.py             # High-throughput native bfloat16 vLLM runner for Colab GPU
  run_colab_l4_vllm.sh            # End-to-end google-colab-cli runner (G4 -> A100 -> L4 fallback)
  04_analyze_and_plot.py          # Permutation scoring, Stage 2 audit, FM1-FM5 diagnostics, Fig 1-2
  05_prepare_phase2_benchmark.py  # Prepares greedy/consensus + GSE255658/GSE301269 benchmark prompts
  run_colab_phase2.sh             # Runs 72-prompt Phase 2 native bfloat16 inference on Colab GPU
  06_analyze_phase2.py            # Vehicle calibration, greedy/consensus, wet-lab audit, Fig 3
notebooks/
  run_cellgemma_bf16_colab.ipynb  # Standalone Colab Pro notebook (Transformers bfloat16)
data/processed/                   # Processed signatures, perturbation metadata, and prompt JSONLs
results/                          # Predictions (JSONL), summary CSVs, Phase 2 & failure-mode JSONs
figures/                          # Publication figures (300 DPI PNG + vector PDF)
```

### Reproduce Locally + Colab Pro GPU
```bash
uv venv .venv --python 3.12
uv pip install --python .venv/bin/python -r requirements.txt
PYTHONPATH=scripts .venv/bin/python scripts/00_download_assets.py
PYTHONPATH=scripts .venv/bin/python scripts/01_prepare_microglia_data.py
PYTHONPATH=scripts .venv/bin/python scripts/02_build_perturbation_panel.py
PYTHONPATH=scripts .venv/bin/python scripts/03_run_cellgemma.py --prepare-only
PYTHONPATH=scripts .venv/bin/python scripts/05_prepare_phase2_benchmark.py

# Run native bfloat16 inference on Colab Pro (requires google-colab-cli)
bash scripts/run_colab_l4_vllm.sh
bash scripts/run_colab_phase2.sh

# Analyze Phase 1 & Phase 2, audit failure modes, and regenerate Figures 1-3
PYTHONPATH=scripts .venv/bin/python scripts/04_analyze_and_plot.py
PYTHONPATH=scripts .venv/bin/python scripts/06_analyze_phase2.py
```
