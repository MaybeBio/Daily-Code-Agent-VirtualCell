# Supplementary Appendix

**Manuscript:** Evaluation of a Virtual Cell Foundation Model for Human Organ Toxicity Prediction
**Author:** Shams Ur Rehman, MBBS (Consultant Nephrologist, Southend University Hospital, Mid and South Essex NHS Trust)

---

## Contents

1. **Supplementary Methods:** Prompt construction, hardware precision verification, Bemis-Murcko scaffold standardization, and probe architecture specifications.
2. **Supplementary Tables Guide** (contained in companion workbook `NEJM_AI_Supplementary_Tables.xlsx`):
   - **Table S1 (`S1_19Lineages_Envelope`):** Complete 19-lineage operating-envelope audit across six adult human organs (collapse rate, small-molecule collapse rate, unidirectional `+only` rate, median gene count, Tahoe-100M top-1,000 Jaccard overlap, top-100 ribosomal count, snRNA-seq status, top-1,000 expression share, and 19-fold leave-one-lineage-out collapse probabilities).
   - **Table S2 (`S2_Probe_Architectures`):** Sensitivity audit comparing five alternative CellGemma readout architectures (12-Pathway L2-LR, Raw Gene L2-LR, SVD-30 L2-LR, Random Forest, and XGBoost) across all seven FDA clinical toxicity endpoints under five-fold Bemis-Murcko scaffold cross-validation (all drugs and unseen non-Tahoe OOD holdouts).
   - **Table S3 (`S3_ATC_Class_Dissection`):** Therapeutic-class performance breakdown by WHO Anatomical Therapeutic Chemical (ATC) level-1 category (`n >= 20` drugs with at least 5 positive and 5 negative cases) comparing CellGemma, SOTA Chemistry QSAR, and Tri-Modal Fusion.
   - **Table S4 (`S4_Blinding_120Drugs`):** Per-drug paired output comparison across all 120 Liver and Heart drugs prompted with canonical names versus anonymous identifiers (`Compound_0001` through `Compound_0060`) at identical SMILES and concentration (`5 uM`).
   - **Table S5 (`S5_CrossOrgan_Matrix`):** Complete 5x5 Cross-Organ Specificity Matrix detailing shared drug counts (`n_shared_drugs`, `n_pos`, `n_neg`), CellGemma probe AUROC, and zero-shot AUROC for every organ-tissue pair.
   - **Table S6 (`S6_Withdrawn_Toxins`):** Drug-level audit of all post-marketing withdrawn FDA organ toxins across the five organs, including Tahoe-100M overlap status, DICTrank subtype, collapse indicator, and out-of-fold risk probabilities from CellGemma, Chemistry QSAR, and Tri-Modal Fusion.

---

## Supplementary Methods

### Hardware Bit-Exactness and Prompt Parameters
All 2,178 `google/cellgemma-e4b` inferences ran in native `bfloat16` precision (`temperature = 0.0`, deterministic greedy argmax, EOS tokens `<eos>` and `<turn|>`). The 1,169 Liver, Heart, and Drug-Name Blinding inferences ran on an NVIDIA L4 GPU (`23 GB` VRAM, PyTorch `2.14.1+cu130`, Transformers `5.24.0`, SDPA attention, chunked prefill `chunk = 256`, `logits_to_keep = 1`, `batch_size = 16`, `max_new_tokens = 256`). The 228 pilot operating-envelope runs (`max_new_tokens = 512`) and 781 Kidney, Bone Marrow, and Brain runs (`max_new_tokens = 256`) ran on Apple M1 Pro using an exact `bfloat16` MLX engine with memory-mapped Safetensors embeddings and output vocabulary restricted exclusively to valid CellGemma Stage 1 gene, sign, separator, and stop tokens.

### Chemical Standardization and Bemis-Murcko Scaffold Grouping
Parent SMILES were desalted by retaining the largest organic fragment via RDKit (`2026.09.3`), stripped of counterions, filtered to molecular weight 100 to 1,000 Da without heavy-metal atoms, and indexed by parent InChIKey-14 connectivity. Generic Bemis-Murcko ring-linker frameworks were computed deterministically by iterative pruning of non-ring degree-1 terminal atoms to avoid platform-specific C++ `any_cast` bugs in RDKit macOS ARM64 binaries, yielding 1,265 distinct scaffolds across 2,055 organic small molecules.

### Alternative Probe Architectures (Table S2 Summary)
To confirm that the performance gap between CellGemma and Chemistry QSAR did not reflect a suboptimal readout head, we evaluated five independent supervised probes on CellGemma's signed rank-weighted gene vectors (`1 / log2(rank + 1)`): (1) a 12-pathway biological signature panel (`p53_ddr`, `er_upr`, `nrf2_ox`, `hsp_proteo`, `nfkb_infl`, `mito_oxphos`, `cell_cycle`, `cholesterol`, `hep_ident`, `card_ident`, `fibro_emt`, `ribo_trans`) fed to L2-logistic regression; (2) full-gene L2-logistic regression (`C = 0.05`); (3) 30-component TruncatedSVD followed by L2-logistic regression; (4) Random Forest (`250` trees, balanced class weights); and (5) XGBoost (`150` trees, `max_depth = 3`, `colsample_bytree = 0.3`). Across all seven clinical endpoints and all five probe architectures, maximum virtual cell AUROC ranged from 0.499 (Brain) to 0.602 (Heart Structural), consistently trailing SOTA Chemistry QSAR (0.694 to 0.784) by 0.16 to 0.21 AUROC.

### Post-2005 Temporal Regulatory Split
To test prospective regulatory generalization beyond chemical scaffold splits, models were trained on drugs approved in or before 2005 (or without recorded pre-2006 approval year) and evaluated strictly on drugs approved after 2005 in cohorts with at least 8 positive and 8 negative post-2005 drugs. Chemistry QSAR vs. CellGemma Probe vs. Tri-Modal Fusion post-2005 AUROCs were: Liver DILI (`0.699` vs. `0.563` vs. `0.708`), Heart DICT (`0.682` vs. `0.529` vs. `0.681`), Heart Structural (`0.701` vs. `0.591` vs. `0.706`), Heart Arrhythmia (`0.680` vs. `0.483` vs. `0.685`), and Brain Neurotoxicity (`0.583` vs. `0.676` vs. `0.596`).
