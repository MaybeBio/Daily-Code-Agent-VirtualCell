# Virtual Organ–Brain Benchmark (`VOB-Bench`)

<p align="center">
  <img src="https://github.com/PoorOtterBob/Virtual-Organ-Brain-Benchmark/raw/HEAD/assets/vob_hero_leaderboard.png" alt="VOB-Bench Unified Zero-Shot Medal Leaderboard (53 Open-Weight Foundation Models)" width="100%">
</p>

**`VOB-Bench` (Virtual Organ–Brain Benchmark)** is the first strictly zero-shot, multi-scale benchmark suite designed to evaluate **Virtual Organ World Models** and **Single-Cell / Spatial Foundation Models** on the intact human brain—bridging isolated cellular representations (**Tasks 1–4**) directly to emergent organ-level anatomy, physical tissue microenvironments, and whole-transcriptome systems biology (**Tasks 5–8**).

All 8 benchmarks are evaluated strictly **zero-shot** (frozen encoder weights, zero test-cohort fine-tuning, zero linear probing, zero test-time batch IDs in the encoder, and zero external reference atlases) across **1,358,177 completely held-out human brain cells**:
- **BGI Human Cortex OOD**: 1,118,177 dissociated cortical nuclei across 77 technical batches and 57 coronal dissection slabs (whole transcriptome).
- **MERFISH+ Subcortical Forebrain**: 240,000 imaging-based spatial cells across 6 coronal sections (`AP26a`, etc.), 673 genes, and 8 UBERON nuclei (caudate, putamen, GPe, GPi, internal capsule, thalamus, NAc).

---

## The 8 Standardized `VOB-Bench` Tasks & Literature Backing

| # | Tier | Benchmark Task | Held-Out Cohort(s) | Evaluation Protocol & Primary Metrics | Canonical Literature Backing | Script |
|---|---|---|---|---|---|---|
| **1** | Cellular | **Batch-Free Multi-Cohort Integration** (53 FMs) | BGI (1.12M, 77 batches) & MERFISH+ (240k, 6 sections) | Frozen cell embeddings (no batch ID in encoder); `scIB` Bio, Batch, `Total = 0.6 Bio + 0.4 Batch` (Raw & `+Harmony`) | Luecken et al., *Nat. Methods* 2022 (`scIB`); Korsunsky et al., *Nat. Methods* 2019; Lopez et al., *Nat. Methods* 2018 | [`tasks/01_integration_scib.py`](https://github.com/PoorOtterBob/Virtual-Organ-Brain-Benchmark/blob/HEAD/tasks/01_integration_scib.py) |
| **2** | Cellular | **Open-Vocabulary Cell-Type & Region Annotation** (15 models) | BGI & MERFISH+ | Unfiltered 289-class Cell Ontology & 161-structure UBERON zero-shot readout; Exact Acc, Macro-Prec., Rec., M-F1, W-F1, Ontology distance | Diehl et al., *Genome Biol.* 2016 (`CL`); Mungall et al., *Genome Biol.* 2012 (`UBERON`); Ergen et al., *Nat. Genet.* 2024 (`popV`); Kedzierska et al., *Nat. Methods* 2025 | [`tasks/02_open_vocab_annotation.py`](https://github.com/PoorOtterBob/Virtual-Organ-Brain-Benchmark/blob/HEAD/tasks/02_open_vocab_annotation.py) |
| **3** | Cellular | **Gene Interpolation & Blind Extrapolation** (11 FMs) | BGI 7A/5A & MERFISH+ 7B/5B | (i) 30% masked gene interpolation; (ii) **641-gene panel → 12,770 unmeasured genes** blind single-pass extrapolation (`r_cell`, `r_Δ`, `r_gene`, `r_marker`, `AUROC>0`, `cos`, `MSE>0`) | Biancalani et al., *Nat. Methods* 2021 (`Tangram`); Lopez et al., *arXiv* 2019 (`gimVI`); Ahlmann-Eltze et al., *Nat. Methods* 2025 | [`tasks/07_gene_imputation_extrapolation.py`](https://github.com/PoorOtterBob/Virtual-Organ-Brain-Benchmark/blob/HEAD/tasks/07_gene_imputation_extrapolation.py) |
| **4** | Cellular | **Developmental & Lineage Trajectories** (21 FMs) | MERFISH+ Oligo + BGI Deep/IT/MSN | Zero stage labels; unsupervised `DPT` pseudotime & `PAGA` topology on frozen latent manifold (`ρ_DPT`, adjacent-stage `T@15`) | Haghverdi et al., *Nat. Methods* 2016 (`DPT`); Wolf et al., *Genome Biol.* 2019 (`PAGA`); Pollen et al., *Cell* 2015 | [`tasks/06_developmental_trajectories.py`](https://github.com/PoorOtterBob/Virtual-Organ-Brain-Benchmark/blob/HEAD/tasks/06_developmental_trajectories.py) |
| **5** | **Organ** | **Whole-Organ 3D Anatomy & Hemispheric A–P Axis** (27 FMs) | MERFISH+ (8 nuclei) & BGI (57 slabs) | (i) Label-free `k=50` spatial-niche parcellation (`ARI`, `NMI`, `Hung. Acc`, `Boundary F1`); (ii) Zero-shot 57-slab frontal-to-occipital A–P axis (`ρ`) | Amunts & Zilles, *Neuron* 2015; Hawrylycz et al., *Nature* 2012 (Allen Human Brain); Burt et al., *Nat. Neurosci.* 2018 | [`tasks/04_organ_anatomy.py`](https://github.com/PoorOtterBob/Virtual-Organ-Brain-Benchmark/blob/HEAD/tasks/04_organ_anatomy.py) |
| **6** | **Organ** | **Cytoarchitecture, Spatial Niche & Physical 4 mm Cavity In-Painting** (15 models) | MERFISH+ (1.42M contacts, `AP26a`) | (i) 33×33 physical contact log-OR & 47-pair in situ LIANA paracrine L–R (`r`, `AUC`, `Hub r`); (ii) 4.0 mm contiguous brain-cavity excision & blind in-painting (`Acc`, `AUROC`, `GPR88 r`) | Rao et al., *Nature* 2021; Moses & Pachter, *Nat. Methods* 2022; Bressan et al., *Science* 2023; Dimitrov et al., *Nat. Commun.* 2022 | [`tasks/05_spatial_niche_paracrine.py`](https://github.com/PoorOtterBob/Virtual-Organ-Brain-Benchmark/blob/HEAD/tasks/05_spatial_niche_paracrine.py), [`tasks/05b_cavity_inpainting.py`](https://github.com/PoorOtterBob/Virtual-Organ-Brain-Benchmark/blob/HEAD/tasks/05b_cavity_inpainting.py) |
| **7** | **Organ** | **Unsupervised *De Novo* Biomarker Discovery** (15 models) | Full 1.36M-cell BGI + MERFISH+ pool | Zero manual labels; streaming exact Welch `t` & `log2FC` grouped strictly by zero-shot model calls (`Exact/Onto Top-20 R@20`, `log2FC r`, `Top-50 AUROC`) | Siletti et al., *Science* 2023; Hodge et al., *Nature* 2019; Jorstad et al., *Science* 2023 | [`tasks/03_unsupervised_biomarkers.py`](https://github.com/PoorOtterBob/Virtual-Organ-Brain-Benchmark/blob/HEAD/tasks/03_unsupervised_biomarkers.py) |
| **8** | **Organ** | **Blind Whole-Transcriptome CCC & GRN Recovery** (11 FMs) | BGI 5A (641 → 12,770) & MERFISH+ 5B | From 641 measured genes only, recover **984 LIANA L–R pairs** (637 both-unmeasured) & **18.5k CollecTRI / 18.2k DoRothEA edges + 507 TF regulons** | Efremova et al., *Nat. Protoc.* 2020 (`CellPhoneDB`); Jin et al., *Nat. Commun.* 2021 (`CellChat`); Dimitrov et al., *Nat. Commun.* 2022 (`LIANA`); Aibar et al., *Nat. Methods* 2017 (`SCENIC`); Pratapa et al., *Nat. Methods* 2020 (`BEELINE`); Müller-Dott et al., *NAR* 2023 (`CollecTRI`); Garcia-Alonso et al., *Genome Res.* 2019 (`DoRothEA`) | [`tasks/08_blind_ccc_grn.py`](https://github.com/PoorOtterBob/Virtual-Organ-Brain-Benchmark/blob/HEAD/tasks/08_blind_ccc_grn.py) |

---

## Aggregate Zero-Shot Medal Leaderboard (53 Open-Weight Foundation Models)

To summarize multi-scale capability across all 9 benchmark tables without cherry-picking individual metrics, `VOB-Bench` defines a transparent **Aggregate Zero-Shot Medal Score** over open-weight Foundation Models (deduplicated to one primary entry per model per table; classical and specialist non-FM baselines excluded):
- **1st Place (Red)**: `+3 pts`
- **2nd Place (Blue)**: `+2 pts`
- **3rd Place (Green)**: `+1 pt`

| Rank | Foundation Model | Aggregate Score | 1st (`+3`) | 2nd (`+2`) | 3rd (`+1`) |
|---:|---|---:|---:|---:|---:|
| **1** | **NovaBrain (Ours)** | **220** | **63** | **12** | **7** |
| 2 | BMFM-RNA (BERT-110M) | 82 | 3 | 29 | 15 |
| 3 | Stack (Large) | 46 | 12 | 4 | 2 |
| 4 | scCello | 44 | 6 | 10 | 6 |
| 5 | BMFM-RNA (LLaMA-47M) | 29 | 5 | 2 | 10 |
| 6 | Tahoe-x1 (3B) | 29 | 0 | 12 | 5 |
| 7 | Tahoe-x1 (70M) | 25 | 4 | 3 | 7 |
| 8 | scGPT-spatial | 24 | 0 | 7 | 10 |
| 9 | Tahoe-x1 (1B) | 23 | 1 | 6 | 8 |
| 10 | SCimilarity | 21 | 0 | 6 | 9 |

*(Full 53-FM tally and reproducible plotting script are in [`leaderboard/`](https://github.com/PoorOtterBob/Virtual-Organ-Brain-Benchmark/blob/HEAD/leaderboard).)*

---

## Repository Structure

```text
Virtual-Organ-Brain-Benchmark/
├── README.md
├── requirements.txt
├── LICENSE
├── assets/
│   └── vob_hero_leaderboard.png          # 2.5D beveled-prism Hero Leaderboard
├── tasks/                                # Reproducible evaluation scripts for all 8 VOB-Bench tasks
│   ├── 01_integration_scib.py
│   ├── 02_open_vocab_annotation.py
│   ├── 03_unsupervised_biomarkers.py
│   ├── 04_organ_anatomy.py
│   ├── 05_spatial_niche_paracrine.py
│   ├── 05b_cavity_inpainting.py
│   ├── 06_developmental_trajectories.py
│   ├── 07_gene_imputation_extrapolation.py
│   ├── 07_metrics.py
│   ├── 07_prepare_splits.py
│   └── 08_blind_ccc_grn.py
├── adapters/                             # Zero-shot inference adapters for representative FMs
│   ├── zs_aido_cell.py
│   ├── zs_bmfm_rna.py
│   ├── zs_brainbeacon.py
│   ├── zs_cellgemma.py
│   ├── zs_scelltransformer.py
│   ├── zs_scgpt_spatial.py
│   ├── zs_stofm.py
│   ├── zs_tahoex1.py
│   └── zs_transcriptformer.py
└── leaderboard/
    ├── tally_vob_leaderboard.py          # Exact +3/+2/+1 medal aggregator from LaTeX tables
    └── plot_hero_leaderboard.py          # 2.5D beveled-prism leaderboard figure generator
```

---

## Quickstart

```bash
pip install -r requirements.txt

# Recompute the VOB-Bench aggregate medal leaderboard from benchmark tables
python leaderboard/tally_vob_leaderboard.py --tex-dir /path/to/NovaBrain_tex

# Regenerate the 2.5D Hero Leaderboard figure
python leaderboard/plot_hero_leaderboard.py
```

---

## Citation

If you use `VOB-Bench` or `NovaBrain` in your research, please cite:

```bibtex
@article{novabrain2026vob,
  title   = {A Virtual Organ World Model for Human Brain Cells},
  author  = {NovaBrain Team},
  year    = {2026},
  note    = {Virtual Organ--Brain Benchmark (VOB-Bench)}
}
```
