# CisProtect: Operating Envelope Audit & Multi-Modal Onconephrology Drug Repurposing with CellGemma

[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-0f766e.svg)](LICENSE)
[![Python 3.12](https://img.shields.io/badge/Python-3.12-1e3a5f.svg)](pyproject.toml)
[![CellGemma](https://img.shields.io/badge/Model-google%2Fcellgemma--e4b_(bfloat16)-0284c7.svg)](https://huggingface.co/google/cellgemma-e4b)
[![Tests](https://img.shields.io/badge/Tests-9%2F9_bit--exact_passing-059669.svg)](tests/)

Official reproducible codebase, **307 bit-exact `bfloat16` model predictions**, statistical analysis scripts, custom **Apple Silicon bit-exact MLX inference engine**, and publication figures for:

> **Operating Envelope Audit and Multi-Modal Onconephrology Drug Repurposing Using the CellGemma Foundation Model Identifies Vorinostat as a Dual-Compartment Cisplatin Nephroprotectant**  
> **Shams Ur Rehman**, Consultant Nephrologist — *Southend University Hospital, Mid and South Essex NHS Trust* ([ORCID: 0000-0002-7948-5391](https://orcid.org/0000-0002-7948-5391))  
> Prepared for *Kidney International Reports* & *bioRxiv* (December 2026)

![CisProtect Graphical Abstract](https://github.com/shamsburki/cisprotect/raw/HEAD/manuscript/submission_package/Graphical_Abstract.png)

---

## Headline Scientific Findings

1. **Two-Fold Out-of-Distribution (OOD) Boundary of `google/cellgemma-e4b` in Human Kidney Tissue:**
   * **Tissue-Lineage OOD Collapse:** Bulk human cisplatin kidney organoids (`GSE145085`, median `47` genes) and non-epithelial KPMP renal endothelium (`5/6` runs collapsed to `10–49` `+only` genes) suffer severe early-stopping generation collapse, whereas **adult human KPMP v1.5 proximal tubular (`PT`) single-cell pseudobulks achieve 0% collapse (`190/190` full outputs)**.
   * **Chemical-Modality OOD Blindness:** Inorganic platinum SMILES (`cisplatin`) produce `0/30` canonical p53/AKI hits (`CDKN1A`, `HAVCR1`, `SPP1`, `MMP7`), whereas in-distribution inflammatory cytokines (`IFNG`, `TNF`, `TGFB1`) and organic FDA small molecules elicit mechanistically faithful adult human proximal-tubule programs—including state-dependent `TGFB1` switching in injured AKI PT.
2. **Reproducible 10-Donor Human AKI Recapitulation (`Exp A`):** Across **10 independent healthy adult KPMP kidneys** evaluated against `2,771` donor-level human AKI DEGs (FDR < 0.05), zero-shot `IFNG` achieves **`88.9%` directional accuracy** (`95% CI 85.6%–92.1%`, *P* = `6.68×10⁻¹⁰`, Spearman *r* = `+0.669`, *P* = `4.10×10⁻⁸`) and `TNF` achieves **`79.0%`** (*P* = `1.72×10⁻⁵`).
3. **Six-Pillar Orthogonal Convergence Crowning `VORINOSTAT`:**

| Independent Evidence Pillar | Key Quantitative Result for Vorinostat | Comparator / Background |
|---|---|---|
| **1. 10-Patient Adult KPMP AKI Reversal** | **#1 pan-patient winner** (`8/10` donors reversed; mean *r* = `−0.239`, *P* = `0.028`; paired vs. pantoprazole **FDR = `0.0163`**, Wilcoxon *P* = `0.0098`) | Negative-control `PANTOPRAZOLE` worsens AKI (`+0.238`); pooled FPs (`ILOPROST`, `GUANABENZ`) fail across donors |
| **2. Precision Biomarker Stratification** | Rescue scales tightly with baseline patient tubular **`HAVCR1` (KIM-1)** (**Spearman *r* = `−0.758`, *P* = `0.011`**) | Strongest rescue in molecularly severe AKI |
| **3. OpenFDA FAERS (`N = 79,026` cisplatin reports; `5,537` AKI cases)** | Non-nephrotoxic / protective trend (**`ROR = 0.841`**, `N = 151`, `6.0%` vs `7.01%` baseline) | Blind-detected nephrotoxins: `PANTOPRAZOLE` (`1.511`, FDR `1.0×10⁻⁴`), `LANSOPRAZOLE` (`1.357`), `ONDANSETRON` (`1.266`) |
| **4. Tahoe-100M In-Silico Tumor Safety** | Preserves cytotoxic program (`tumor_killing_retention = −0.0205`, Safe) | Strict dual-compartment safety constraint passed |
| **5. Causal Human Kidney Genetics (Open Targets 26.9 + GTEx v10)** | **Exclusive selective enrichment**: **`3.03×` High-Conf. eGFR GWAS** (`8/35`, ***P* = `0.0039`**) & **`2.25×` all eGFR GWAS** (`15/35`, ***P* = `0.0010`**); rescues `CDH6` (GWAS×eGene coloc), `PAX8`, `MUC1`, `SDC1`, `DCDC2`, `TPM1`, `ARHGAP29` | All other 5 tested drugs (`TELMISARTAN`, `FENOFIBRATE`, `BICALUTAMIDE`, `BARICITINIB`, `PANTOPRAZOLE`) show null enrichment (*P* = `0.25–0.98`) |
| **6. Empirical Pan-Cancer Cisplatin Synergy (NCI-ALMANAC / SYNERGxDB)** | **`#1/100` by mean (`+57.1`) & `#2/100` by median (`+57.0`)** across NCI-60 tumors (`86.7% > 0`, `56.7% ≥ +50`, *P* = `1.24×10⁻⁸`; vs. other 99 drugs *P* = `6.35×10⁻¹⁹`); **specific to Cisplatin** (`+57`) vs. Carboplatin (`−14`) & Oxaliplatin (`−13`) | Outperforms FDA cisplatin protectant **`AMIFOSTINE`** (`−24.0`, `#71/100`) in **`53/57` (`93.0%`) matched NCI-60 lines** (**Δ = `+87.0`, *P* = `1.76×10⁻¹³`**; Ovarian `+91` vs. `−79`; NSCLC Lung `+81.5` vs. `−37.5`) |

---

## Bit-Exact `bfloat16` Apple Silicon MLX Engine (`8.08 GB` Metal RAM)

To enable zero-cost, reproducible donor-level auditing of `google/cellgemma-e4b` (`15.46 GB` full `bfloat16` weights) on a standard **16 GB Apple M1 Pro** without lossy quantization, `src/cisprotect/engine/mlx_bf16_engine.py` implements:
* **NVMe Memory-Mapped Embeddings (`MADV_RANDOM`):** Keeps the `6.07 GB` per-layer embedding tensor (`model.embed_tokens_per_layer.weight`) and `1.44 GB` token embedding table memory-mapped on SSD with zero-sync CPU→GPU pre-gather.
* **Exact Gene-Vocabulary `lm_head` Pruning:** Restricts the output projection strictly to the `22,988 / 282,240` valid gene, sign (`+`/`-`), and stop tokens (`117.7 MB`), cutting active GPU memory from `15.46 GB` → **`8.08 GB`** (`~345 tok/s` prefill, **`15.5–16.0 tok/s` decode**).
* **Bit-Exact Verification:** Verified via `tests/test_mlx_bf16_engine.py` (`9/9` passing) to match upstream `mlx_lm.models.gemma4_text` with `0.0` numerical divergence (`mx.array_equal`).

---

## Repository Structure

```text
cisprotect/
├── src/cisprotect/
│   ├── engine/mlx_bf16_engine.py      # Bit-exact bfloat16 NVMe-mmap + pruned-lm_head Apple Silicon engine
│   ├── prompts/cellgemma_prompt.py    # Exact google/cellgemma-e4b cell-sentence & SMILES prompt builder
│   ├── data/                          # GEO organoid, ChEMBL FDA drug, KPMP Census, & Tahoe control loaders
│   ├── evaluation/                    # Deconfounded metrics, mandatory linear/mean-shift baselines, Pareto scoring
│   └── validation/                    # OpenFDA FAERS, SYNERGxDB/DrugComb, & Open Targets/GTEx genetics modules
├── scripts/
│   ├── 01_prepare_datasets.py .. 06_full_scientific_analysis.py    # Phases 1–2 (Organoid OOD + FAERS)
│   ├── 07_prepare_kpmp_ablation.py .. 08_analyze_kpmp_ablation.py  # Phase 3 (2×2 KPMP vs Organoid ablation)
│   ├── 09_prepare_donor_and_rescue_screen.py .. 11_final_10donor_and_rescue_synthesis.py  # Phase 4 (10-donor + 60-drug)
│   ├── 12_human_genetic_anchoring.py                               # Phase 5A (Open Targets 26.9 + GTEx v10)
│   ├── 13_synergxdb_platinum_synergy.py                            # Phase 5B (SYNERGxDB / NCI-ALMANAC)
│   ├── 14_plot_genetics_and_synergy_figure.py                      # Publication Figure 4 generator
│   ├── 15_generate_graphical_abstract.py                           # Elsevier 300-DPI Graphical Abstract
│   └── 16_build_submission_package.py                              # Editorial Manager .docx & bioRxiv .pdf builder
├── data/
│   ├── predictions/                   # All 307 exact bfloat16 CellGemma prediction JSONL files (archived!)
│   └── processed/                     # Curated drug panels, donor-level KPMP DEGs, GWAS/eQTL & NCI-ALMANAC tables
├── results/                           # All verified statistical summary CSVs + Figures 1–4 (300 DPI)
├── tests/                             # 9 automated unit & bit-exactness verification tests
├── manuscript/                        # Markdown manuscript, cover letter, STROBE+TRIPOD+AI checklist
├── CITATION.cff                       # Machine-readable Zenodo/GitHub citation metadata
└── LICENSE                            # Apache License 2.0
```

---

## Quick Start & Reproducibility

### 1. Install & Verify Bit-Exact Unit Tests (< 30 seconds)
```bash
git clone https://github.com/shamsburki/cisprotect.git
cd cisprotect
python3.12 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -e ".[dev]"

pytest -v
```

### 2. Reproduce All Statistical Tables & Publication Figures (Zero GPU Required!)
Because all `307` bit-exact `bfloat16` CellGemma predictions (`data/predictions/*.jsonl`) and processed donor/reference summaries (`data/processed/`) are archived directly in this repository, every statistical analysis and all four 300-DPI figures can be regenerated on any laptop without downloading the 15.5 GB model weights:
```bash
python scripts/06_full_scientific_analysis.py
python scripts/08_analyze_kpmp_ablation.py
python scripts/11_final_10donor_and_rescue_synthesis.py
python scripts/12_human_genetic_anchoring.py
python scripts/13_synergxdb_platinum_synergy.py
python scripts/14_plot_genetics_and_synergy_figure.py
python scripts/15_generate_graphical_abstract.py
```

### 3. Re-Run Full `bfloat16` `google/cellgemma-e4b` Inference Locally (Apple Silicon, ≥16 GB RAM)
```bash
pip install -e ".[mlx,singlecell]"
export HF_TOKEN="<your_huggingface_token>"   # accept Google Gemma license on Hugging Face
python scripts/download_cellgemma_bf16.py    # downloads official google/cellgemma-e4b shards into models/cellgemma-e4b/
python scripts/03d_run_cellgemma_mlx_bf16.py \
  --prompts data/prompts/expA_kpmp_10donor_forward.jsonl \
  --output data/predictions/expA_repro.jsonl \
  --temperature 0.0 --max-new-tokens 512 --batch-size 1
```

---

## Public Data Sources & Accessions

| Resource | Exact Accession / Endpoint | Citation |
|---|---|---|
| **CellGemma Foundation Model** | [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (Apache 2.0) | Google DeepMind (Dec 2026) |
| **Adult Human Kidney Atlas (KPMP v1.5)** | CZ CELLxGENE Census `dea717d4-7bc0-4e46-950f-fd7e1cc8df7d` (`2025-11-08`) | Lake et al., *Nature* 2023 (PMID: 37468648) |
| **Cisplatin Human Kidney Organoids** | NCBI GEO [`GSE145085`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145085) | Digby et al., *Am J Physiol Renal Physiol* 2020 (PMID: 32150447) |
| **Cancer Perturbation Atlas** | Tahoe-100M controls & global mean deltas | Zhang et al., *Cell* 2026 (`10.1016/j.cell.2026.08.035`) |
| **Clinical Pharmacovigilance** | OpenFDA FAERS API (`https://api.fda.gov/drug/event.json`) | US FDA (`N = 79,026` cisplatin reports) |
| **Causal Human Kidney Genetics** | Open Targets Platform v26.9 (`OBA_0003747`, `MONDO_0005300`) & GTEx v10 `Kidney_Cortex` | Buniello et al., *NAR* 2025; GTEx Consortium, *Science* 2020 |
| **Pan-Cancer Platinum Synergy** | SYNERGxDB REST API (`https://synergxdb.ca/api`) / NCI-ALMANAC | Holbeck et al., *Cancer Res* 2017; Seo et al., *NAR* 2020 |

---

## Citation

If you use this codebase, the Apple Silicon bit-exact `bfloat16` CellGemma MLX engine, or our archived KPMP/FAERS/NCI-ALMANAC benchmarks, please cite:

```bibtex
@article{rehman2026cisprotect,
  author  = {Rehman, Shams Ur},
  title   = {Operating Envelope Audit and Multi-Modal Onconephrology Drug Repurposing Using the CellGemma Foundation Model Identifies Vorinostat as a Dual-Compartment Cisplatin Nephroprotectant},
  year    = {2026},
  note    = {Submitted to Kidney International Reports / bioRxiv preprint. Code: https://github.com/shamsburki/cisprotect}
}
```

## License

This project is released under the **Apache License 2.0** — see [LICENSE](https://github.com/shamsburki/cisprotect/blob/HEAD/LICENSE) for details.
