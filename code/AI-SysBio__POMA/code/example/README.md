# POMA Examples & Manuscript Reproduction Scripts

This folder contains both a lightweight library quickstart ([`quickstart.py`](https://github.com/AI-SysBio/POMA/blob/HEAD/example/quickstart.py)) and the complete set of scripts reproducing every main-text and supplementary experiment in [`manuscript/POMA_manuscript.pdf`](https://github.com/AI-SysBio/POMA/blob/HEAD/manuscript/POMA_manuscript.pdf).

> **All-in-One Dataset & Code Archive:** All benchmark datasets (molecules, proteins, antibodies, spectroscopy, single-cell multi-omics, and Bashour 2024 repertoires) alongside these scripts and verified results are archived together on Zenodo at **[`10.5281/zenodo.24673082`](https://doi.org/10.5281/zenodo.24673082)**.

## Quickstart

```bash
python example/quickstart.py
```

## Full Manuscript Reproduction Index

### 1. Data Download & Precomputation
| Script | Description |
| :--- | :--- |
| `01_download_datasets.py` | Idempotent downloader for all public datasets (TDC ADMET, MassSpecGym, QM9S, FLAb, AIntibody, BMMC CITE-seq, CPTAC, lentiMPRA, MTLMPO-2026) |
| `02_curate_and_audit_distributions.py` | Data curation, scaffold/site splitting, and empirical distribution audits |
| `03_extract_bio_and_prompt_embeddings.py` | Pretrained BioFM and assay-prompt embedding extraction |

### 2. Core Benchmarks (Main Text & Core Supplementary)
| Script | Manuscript Domain / Benchmark |
| :--- | :--- |
| `04_run_admet_benchmark.py`, `14a_scaleup_admet_pretraining.py` | Small-molecule TDC ADMET (22 scaffold-split endpoints, 5 seeds) |
| `05_run_pmo_optimization.py`, `14b_scaleup_pmo_optimization.py` | Molecular optimization across 23 PMO oracles |
| `06_pretrain_and_finetune_antibodies.py`, `07_run_antibody_guided_generation.py`, `14c_scaleup_antibodies_clinical_and_flab.py` | Clinical antibody transfer (`GDPa1`, `Jain 2017`) & `FLAb` guided design |
| `10_run_logica_poma_aintibody_abrank.py`, `14d_scaleup_abrank_and_aintibody.py` | `LogiCA-POMA` SARS-CoV-2 RBD discovery (`AIntibody`, `AbRank`) |
| `16_run_joint_gibbs_and_dependency_maps.py`, `18_run_bayesian_laplace_epistemic.py`, `19_run_rigorous_bayesian_decisions.py`, `20_run_decision_evsi_mh_and_multiprotein.py` | Dependency maps, `POMA-Laplace`, `EVSI/cost`, Exact/Factor-Aug. MH, and 27 `MTLMPO-2026` protein systems |
| `24_gpu_e2e_lora_laplace_and_llm_scaling.py`, `25_gpu_live_20aa_mh_and_structural_oracle.py`, `26_gpu_mtlmpo_full_38k_esm2_650m.py`, `27_gpu_3d_encoders_and_dpo_baselines.py` | GPU-scale LoRA, live 20-AA `AbLang2-Paired` MH sampling, 38k `ESM-2-650M`, and 3D/DPO baselines |
| `28_run_vibrational_ir_raman_and_mixtures.py`, `29_run_massspecgym_small_molecule_msms.py`, `30_run_proteometools_peptide_msms.py` | Vibrational IR/Raman (`QM9S`), small-molecule MS/MS (`MassSpecGym`), and peptide MS/MS (`ProteomeTools`) |
| `31_run_singlecell_cite_multiome.py`, `32_run_cptac_proteogenomics.py`, `33_run_lentimpra_regulatory_genomics.py` | Single-cell multi-omics (`BMMC CITE-seq`), `CPTAC` proteogenomics, and `lentiMPRA` enhancer design |
| `36_run_two_biofm_scgpt_esm2_and_chemberta_ms.py`, `37_run_contrastive_masking_and_mutation_ablations.py`, `38_run_scgpt_reverse_alignment_unfrozen_head.py` | Two-BioFM alignment (`scGPT <-> ESM-2`, `ChemBERTa <-> MS`), contrastive/masking ablations & reverse diagnostics |

### 3. Methodological Validation & Consolidation Suite (Supplementary E1–E15)
| Script | Experiment |
| :--- | :--- |
| `40_run_distribution_family_alignment_ablation.py` | **E2:** 7-family non-Gaussian alignment ablation on `MassSpecGym` |
| `41_run_coupled_gmm_multimodal_inference.py` | **E6:** Structured Coupled GMM multimodal conditional inference & feasibility |
| `42_run_e4_scgpt_calibration_matched.py` | **E4:** Calibration-matched `scGPT` reconstruction vs. post-hoc temperature/conformal/quantile baselines |
| `43_run_e1_e3_strict_alignment_and_lowdata.py` | **E1 & E3:** Strictly matched latent vs. output-space alignment and paired-data efficiency (`50–2000` pairs) |
| `44_run_e5_pilot_and_provenance_audit.py` | **E5:** Pretrained checkpoint provenance audit |
| `45_run_e7_adaptive_bidirectional_weighting.py` | **E7:** 41-point $\alpha$-sweep & adaptive bidirectional likelihood weighting (`MassSpecGym` & `CITE-seq`) |
| `46_run_e8_lambda_rank_pareto_and_temp.py` | **E8:** $\lambda_{\text{rank}}$ Pareto frontier, gradient-norm ratio, and $(\lambda, \tau)$ sensitivity |
| `47_run_e10_definitive_retrieval_and_e104.py` | **E10:** Definitive 500-untouched-unique-molecule retrieval (5 seeds, 10k bootstrap), tie-aware falsification & E10.4 |
| `48_run_e11_analytical_vs_neural_reconditioning.py` | **E11:** Analytical Schur conditioning vs. neural forward-pass reconditioning & coherence audit (`scGPT`, `QM9S`) |
| `49_run_e9_dreams_chemberta_alignment.py` | **E9.2:** Large-scale `ChemBERTa-77M` $\leftrightarrow$ official `117M DreaMS` (24M spectra) alignment |
| `50_run_e12_shortcut_resistant_alignment.py` | **E12:** 6-condition directional falsification, context-matched mixture references, and shortcut-resistant training (`T0–T4`, fresh 300-molecule test slice) |
| `51_run_e13_representation_leakage_audit.py` | **E13:** Pretrained representation leakage audit (`DreaMS-117M`, `ChemBERTa-77M`, `scGPT`) |
| `52_run_e14_mask_matched_neural_reconditioning.py` | **E14:** Masking-distribution-matched neural reconditioning & batch-size latency scaling (`B ∈ {1, 32, 128}`) |
| `53_run_e15_unified_checkpoint.py` | **E15:** Unified single-checkpoint evaluation across alignment, reconstruction, calibration, Schur conditioning, dropout robustness & efficiency |
