# Evaluation of a Virtual Cell Foundation Model for Human Organ Toxicity Prediction

**Short Title:** Virtual Cell Foundation Model for Organ Toxicity

**Article Type:** Original Article

**Author:** Shams Ur Rehman, MBBS

**Affiliation:** Consultant Nephrologist, Southend University Hospital, Mid and South Essex NHS Trust

**Funding:** None.

**Competing Interests:** None declared.

**Display Items:** 1 Table, 4 Figures (5 total)

---

## Abstract

**Background:** Following the April 2025 U.S. Food and Drug Administration (FDA) roadmap toward human-relevant New Approach Methodologies (NAMs), language-model virtual cells such as CellGemma (`google/cellgemma-e4b`) are candidate safety screens. Whether cancer-trained virtual cells generalize to adult organs and novel drugs is unknown.

**Methods:** We ran 2,178 deterministic `bfloat16` CellGemma inferences: 19 adult human lineages across six organs (228 runs), five organ toxicity cohorts (1,830 runs across 891 FDA-regulated small molecules from DILIrank 2.0, DICTrank, ChEMBL, and OpenFDA) benchmarked against 1,718-feature chemistry QSAR ensembles and Open Targets genetics under five-fold Bemis-Murcko scaffold cross-validation, a 120-drug name-blinding ablation (`Compound_XXXX`, identical SMILES), and a 5x5 cross-organ specificity matrix.

**Results:** Silent collapse occurred in 60.0% of vascular/mesenchymal runs and was paradoxically predicted pre-inference by higher Tahoe-100M nuclear/mesenchymal overlap (leave-one-lineage-out AUROC 0.949; P = 7.5 x 10^-4). Pilot collapse predicted scale-up collapse across 1,830 drugs (r = +0.95; P = 0.014: brain 0.0%, liver 0.2%, kidney 0.9%, heart 26.1%, marrow 42.3%). CellGemma detected structural heart damage (AUROC 0.612; unseen 0.606), yet five-organ macro-average AUROC was 0.532 (unseen 0.528) versus 0.733 (0.738) for chemistry QSAR (all DeLong P <= 0.0017). Tri-modal fusion added no gain and degraded marrow (P = 0.044) and brain (P = 7.0 x 10^-5). Matched tissues equaled mismatched tissues (0.532 vs. 0.531; P = 0.89), and name blinding selectively disrupted unseen drugs (cosine 0.536 vs. 0.728; P = 4.3 x 10^-6).

**Conclusions:** Cancer-trained virtual cells are not ready for clinical toxicity screening; four failure modes define regulatory validation benchmarks.

---

## Introduction

Unpredicted human organ toxicity remains a leading cause of late-stage clinical trial attrition and post-marketing drug withdrawal. Injury to the liver, heart, kidney, bone marrow, and central nervous system accounts for most severe safety failures, in part because animal toxicology studies poorly predict human organ vulnerability. On April 10, 2025, the U.S. Food and Drug Administration (FDA) published its Roadmap to Reducing Animal Testing in Preclinical Safety Studies, outlining a staged transition toward human-relevant New Approach Methodologies (NAMs), including in vitro human organ systems and computational artificial intelligence models.^1

In parallel, single-cell perturbation modeling has expanded rapidly. Large-scale perturbation atlases such as Tahoe-100M, which profiles 100 million single cells across 50 cancer cell lines and more than 1,100 small-molecule conditions,^2 together with harmonized human reference atlases such as CZ CELLxGENE Discover,^3 have enabled generative virtual cell foundation models. In December 2026, Google DeepMind released CellGemma (`google/cellgemma-e4b`), an open-weights Gemma 4 model equipped with nearly 20,000 dedicated gene tokens trained to predict ranked residual gene expression changes from a baseline cell state and a small-molecule SMILES structure.^4

Recent independent benchmarks of single-cell foundation models for genetic perturbation prediction showed that deep architectures frequently failed to outperform simple linear baselines under rigorous holdouts.^5 Chemical toxicology poses a steeper translational barrier: models trained on immortalized cancer cell lines must generalize to quiescent, specialized adult human parenchyma across unfamiliar small-molecule scaffolds. Before virtual cells can inform regulatory safety decisions, four practical questions require empirical answers: which adult human cell lineages yield complete, balanced predictions without silent decoding failure; whether virtual cell predictions improve upon established multi-fingerprint chemistry quantitative structure-activity relationship (QSAR) models and human germline genetics under strict chemical scaffold splits; whether organ-matched human tissues confer genuine organ specificity; and whether an English language-model backbone generalizes from SMILES structure or relies on lexical recognition of known FDA drug names. We evaluated these questions across 2,178 exact `bfloat16` inferences on CellGemma using public regulatory and single-cell human atlases.

---

## Methods

### Model Execution and Prompt Fidelity

All inferences used `google/cellgemma-e4b` in exact `bfloat16` precision without weight quantization (`temperature = 0.0`, greedy decoding). Prompts followed Google DeepMind's verbatim specification: top 1,000 positively expressed protein-coding HGNC genes ranked descending (`Source:`), top 1,000 genes after adding the Tahoe-100M small-molecule or Parse PBMC cytokine global mean shift (`Mean Global prediction:`), and the perturbation block (`Drug name`, `Drug SMILES`, `Concentration`). Because CellGemma interleaves upregulated (`+`) and downregulated (`-`) genes strictly by descending effect size, `max_new_tokens = 256` yielded uniform top-128 (`+64 / -64`) residual profiles across all 1,950 clinical runs (`max_new_tokens = 512` for the 228-run pilot audit). Liver, Heart, and Blinding runs (`n = 1,169`) ran on an NVIDIA L4 GPU (PyTorch 2.14.1, Transformers 5.24.0, chunked prefill `256`, `logits_to_keep = 1`, `batch_size = 16`). Pilot (`n = 228`) and Kidney, Bone Marrow, and Brain runs (`n = 781`) ran on Apple M1 Pro via a bit-exact `bfloat16` MLX engine (Supplementary Appendix).

### Adult Human Reference Atlas and Operating-Envelope Audit

Eighteen normal adult primary cell lineages across six organs (liver, heart, kidney, bone marrow, brain, lung) were extracted from CZ CELLxGENE Census (`2025-11-08`),^3 using one contiguous dataset per lineage (`target_sum = 10,000`, `log1p`). A 19th paired control matched Kidney Precision Medicine Project (KPMP) whole-cell scRNA-seq proximal tubule (`dea717d4`)^6 against KPMP snRNA-seq proximal tubule (`a12ccb9b`). Each lineage was tested against 12 canonical probes (two cytokines, two positive controls, seven organ toxins, one clean control; 228 runs). Silent generation collapse was defined a priori as `< 100` unique genes or zero downregulated genes (`n_down == 0`, `+only` failure). Pre-inference features computed from each lineage's top-1,000 genes relative to five Tahoe-100M cancer profiles (mean Jaccard overlap, top-100 ribosomal count, top-1,000 expression share) were evaluated under 19-fold leave-one-lineage-out cross-validation.

### Clinical Ground Truth, Five-Organ Screen, and Name Blinding

We harmonized 2,157 parent FDA-regulated drugs (2,055 organic small molecules, 100 to 1,000 Da, no heavy metals, 1,265 Bemis-Murcko scaffolds^7) by desalted parent InChIKey-14 across FDA NCTR DILIrank 2.0 (1,336 drugs),^8,^9 FDA NCTR DICTrank (1,318 drugs, retaining Heart Damage and Arrhythmia subtypes),^10 ChEMBL v34 `drug_warning` (2,304 records across 915 parents),^11 OpenFDA single-ingredient boxed warnings, and Tahoe-100M drug metadata (352 parent InChIKey-14s)^2 to separate seen compounds from strictly unseen out-of-distribution (OOD) drugs.

The union of five clinical cohorts comprised 891 unique small molecules and 1,830 drug-organ pairs queried at 5 uM (Tahoe-100M canonical high dose, sentence-case names) in the five pilot-validated target parenchymal lineages: Liver DILI in Zone-3 hepatocytes (`n = 485`; 215/270; 419 OOD; 67 withdrawn), Heart DICT in ventricular cardiomyocytes (`n = 564`; 337/227 [179 Structural, 95 Arrhythmia]; 459 OOD; 46 withdrawn), Kidney Nephrotoxicity in KPMP scRNA-seq proximal tubules (`n = 233`; 45/188; 215 OOD; 16 withdrawn), Bone Marrow Hematotoxicity in granulocyte-monocyte progenitors (`n = 260`; 72/188; 225 OOD; 25 withdrawn), and Brain Neurotoxicity in cortical glutamatergic neurons (`n = 288`; 100/188; 258 OOD; 30 withdrawn). In a paired 120-drug blinding cohort (60 Liver, 60 Heart; balanced by toxicity and Tahoe inclusion), `Drug name` was replaced by `Compound_0001` through `Compound_0060` with identical SMILES and cell states.

### Comparators and Statistical Analysis

All models used identical five-fold Stratified Group K-Fold splits grouped by Bemis-Murcko scaffold.^7 Seven model families were compared: output-length null (`total_genes`);^5 Open Targets Platform (`v26.9`)^12 human germline genetics linked to ChEMBL mechanism-of-action targets (`935/2,055` drugs); unsupervised CellGemma zero-shot organ-injury minus organ-identity scores; a symmetric inside-fold CellGemma probe (full-gene L2-LR `C = 0.05`, Random Forest 250 trees, mechanistic LR; `0.45 / 0.45 / 0.10`), verified against five alternative probe architectures (Table S2); a 1,718-feature multi-fingerprint chemistry QSAR ensemble (ECFP4, AtomPair, MACCS, 15 RDKit descriptors fed to L2-LR, Random Forest, and XGBoost); and Chemistry plus Genetics and Tri-Modal Fusion via leak-free nested three-fold inner-CV logit stackers. Discrimination used AUROC (1,000-resample bootstrap 95% CIs), AUPRC, and two-sided Sun-Xu DeLong tests;^13 calibration used Brier score and ECE; clinical utility used Decision Curve Net Benefit.^14 Secondary audits assessed OOD holdouts, post-2005 temporal splits, withdrawn-drug sensitivity at 90% specificity, inter-drug output diversity, and a 5x5 cross-organ specificity matrix.

---

## Results

### Pan-Organ Operating Envelope and Paradoxical Pre-Inference Gating

Across 228 pilot inferences spanning six organs and 19 primary adult lineages, silent generation collapse occurred in 75 runs (32.9%), of which 69 (92.0%) were unidirectional `+only` failures emitting zero downregulated genes (Figure 1A; Table S1). Vascular and mesenchymal lineages collapsed in 36 of 60 runs (60.0%; 56.7% `+only`), led by cardiac fibroblasts (91.7%), kidney endothelial cells (75.0%), heart endocardial cells (66.7%), and podocytes (66.7%) (Figure 1B). Epithelial parenchyma (19.4%), excitable parenchyma (19.4%), and hematopoietic/immune lineages (30.0%, driven by 100% collapse in snRNA-seq brain microglia versus 0.0% in scRNA-seq liver Kupffer macrophages) showed markedly lower failure.

Capture assay chemistry directly influenced stability. In the paired KPMP kidney proximal tubule control, moving from snRNA-seq (zero top-100 ribosomal genes) to whole-cell scRNA-seq (51 top-100 ribosomal genes) lowered collapse from 33.3% (4/12, all `+only`) to 8.3% (1/12, 0% `+only`). Across small-molecule probes (`n = 50`), the five target clinical parenchymal lineages produced clean, balanced outputs in 47 of 50 runs (94.0%): hepatocytes (0/10), cardiomyocytes (0/10), glutamatergic neurons (0/10), whole-cell proximal tubule (1/10), and bone marrow GMP (2/10).

Pre-inference transcriptomic audit revealed an unexpected direction of risk: higher top-1,000 Jaccard overlap with Tahoe-100M cancer profiles correlated strongly with higher collapse (`r = +0.705`, `P = 7.46 x 10^-4`), whereas higher transcriptional concentration (`top1000_expr_share`) correlated with stability (`r = -0.593`, `P = 0.0095`) (Figure 1C). Because Tahoe-100M uses Parse fixed-cell barcoding depleted of cytoplasmic ribosomal RNA (0 to 2 top-100 ribosomal genes) and enriched for long nuclear and cytoskeletal genes (`PDE4D`, `AKAP12`, `FNDC3B`, `SPTBN1`), snRNA-seq and mesenchymal lineages shared Tahoe's nuclear-stromal vocabulary (`Jaccard 0.17-0.24`) without cancer proliferative programs. Thresholding Tahoe Jaccard overlap (`> 0.165`) before inference achieved raw lineage AUROC 0.974 and 19-fold leave-one-lineage-out AUROC 0.949 (run-level 0.817) for severe collapse (`>= 50%`). Standard similarity-based gating ("higher training overlap equals lower risk") would have inverted the filter (raw AUROC 0.026).

### Five-Organ Clinical Toxicity Benchmark

Pilot collapse rates across the 12 probes prospectively predicted scale-up collapse across 1,830 FDA drug runs (`Spearman r = +0.949`, `P = 0.014`; Figure 4C). Safe-zone lineages maintained near-zero failure at scale: brain neurons (0.0%, 0/288), liver hepatocytes (0.2%, 1/485), and whole-cell kidney proximal tubule (0.9%, 2/233). Ventricular cardiomyocytes, which sat at the pilot cliff edge (`Jaccard = 0.1639`, snRNA-seq), collapsed on 26.1% of drugs (147/564; 25.4% `+only`) independent of molecular weight, LogP, polar surface area, drug-likeness, SMILES length, or cardiotoxicity (`P = 0.41-0.99`). Bone marrow GMP, which showed 20% drug collapse in the pilot audit, collapsed on 42.3% of drugs (110/260; 34.2% `+only`).

| Clinical FDA Endpoint | `n` (`Pos/Neg`) | Collapse Rate | Null (Len) | Human Genetics | CellGemma 0-Shot | CellGemma Probe (`95% CI`) | CellGemma OOD | Chemistry QSAR (`95% CI`) | Chem OOD | Tri-Modal Fusion (`Delta` vs Chem, DeLong `P`) | Chem vs VC DeLong `P` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Liver DILI | 485 (`215/270`) | 0.2% | 0.523 | 0.451 | 0.554 | 0.561 (`0.512-0.610`) | 0.531 | 0.740 (`0.693-0.783`) | 0.748 | 0.744 (`+0.003`, 0.46) | `1.1 x 10^-7` |
| Heart DICT (All) | 564 (`337/227`) | 26.1% | 0.485 | 0.531 | 0.456 | 0.590 (`0.540-0.637`) | 0.583 | 0.767 (`0.731-0.804`) | 0.778 | 0.763 (`-0.004`, 0.43) | `7.1 x 10^-10` |
| Heart Structural | 406 (`179/227`) | 25.1% | 0.498 | 0.501 | 0.451 | 0.612 (`0.557-0.664`) | 0.606 | 0.784 (`0.737-0.827`) | 0.789 | 0.777 (`-0.008`, 0.28) | `3.3 x 10^-7` |
| Heart Arrhythmia | 322 (`95/227`) | 26.4% | 0.499 | 0.531 | 0.466 | 0.557 (`0.489-0.632`) | 0.537 | 0.781 (`0.716-0.840`) | 0.799 | 0.785 (`+0.004`, 0.61) | `5.0 x 10^-7` |
| Kidney Nephrotox | 233 (`45/188`) | 0.9% | 0.464 | 0.514 | 0.492 | 0.549 (`0.464-0.640`) | 0.538 | 0.729 (`0.651-0.803`) | 0.734 | 0.712 (`-0.017`, 0.43) | `1.7 x 10^-3` |
| Marrow Hematotox | 260 (`72/188`) | 42.3% | 0.508 | 0.558 | 0.515 | 0.472 (`0.398-0.549`) | 0.508 | 0.734 (`0.664-0.801`) | 0.753 | 0.717 (`-0.017`, 0.044) | `8.8 x 10^-7` |
| Brain Neurotox | 288 (`100/188`) | 0.0% | 0.474 | 0.587 | 0.510 | 0.489 (`0.421-0.554`) | 0.479 | 0.694 (`0.622-0.760`) | 0.679 | 0.668 (`-0.026`, `7.0 x 10^-5`) | `4.6 x 10^-6` |
| 5-Organ Macro Mean | 1,830 runs | 13.9% | 0.491 | 0.528 | 0.506 | 0.532 | 0.528 | 0.733 | 0.738 | 0.721 (`-0.012`) | All `<= 0.0017` |

**Table 1. Multi-Modal Clinical Toxicity Performance Across Five Human Organs and Two Cardiac Subtypes Under Five-Fold Bemis-Murcko Scaffold Cross-Validation.** OOD denotes strictly unseen non-Tahoe-100M organic small molecules. Paired AUROC comparisons used the two-sided Sun-Xu DeLong test.

Under strict five-fold Bemis-Murcko scaffold splits (Table 1; Figure 2A), CellGemma achieved genuine above-chance discrimination for Heart DICT (AUROC 0.590; `P = 0.0034` vs. output-length null) and Structural Heart Damage (AUROC 0.612, 95% CI 0.557-0.664; unseen OOD 0.606; `P = 0.0045` vs. null), alongside modest signals in Liver DILI (0.561; OOD 0.531) and Kidney Nephrotoxicity (0.549; OOD 0.538). Across all seven endpoints, however, multi-fingerprint chemistry QSAR outperformed CellGemma by 0.172 to 0.262 AUROC (five-organ macro-average 0.733 vs. 0.532; unseen OOD 0.738 vs. 0.528; every paired DeLong `P <= 0.0017`; Figure 2B). Alternative linear, pathway, tree, and boosting probes confirmed that this ceiling was intrinsic to the predicted transcriptomes rather than probe architecture (Table S2).

Tri-modal fusion of Chemistry, Genetics, and CellGemma yielded no statistically significant gain on any endpoint (five-organ mean `Delta = -0.012`) and significantly reduced discrimination in Bone Marrow (`0.734` to `0.717`, `P = 0.044`) and Brain (`0.694` to `0.668`, `P = 7.0 x 10^-5`). In Brain Neurotoxicity, CellGemma ran with 0.0% collapse across 288 drugs yet produced random discrimination (0.489), trailing Open Targets germline genetics (0.587) and Chemistry (0.694). Calibration and clinical utility followed the same pattern: Brier scores favored Chemistry across all seven endpoints (Liver 0.206 vs. 0.245; Heart 0.194 vs. 0.242), and Decision Curve Analysis showed CellGemma offered minimal net benefit above Flag-All or Flag-None policies (Figure 2C).

### Mechanistic Failure Modes, Lexical Shortcutting, and Cross-Organ Specificity

Within FDA DICTrank, CellGemma separated Structural Heart Damage (AUROC 0.612; OOD 0.606) more reliably than biophysical Arrhythmia (0.557; OOD 0.537; `P = 0.28` vs. null). At 90% specificity across post-marketing withdrawn drugs (Figure 3A; Table S6), Chemistry QSAR captured 31.3% of withdrawn hepatotoxins, 56.3% of structural cardiotoxins, 77.8% of arrhythmogenic cardiotoxins, 37.5% of nephrotoxins, and 30.0% of neurotoxins, compared with 9.0%, 18.8%, 16.7%, 0.0%, and 13.3% for CellGemma. CellGemma performed poorly on hepatic NSAID/reactive-metabolite classes (ATC-M: 0.426 vs. Chemistry 0.809; Table S3), although low inter-modality correlation (`r = +0.10` Liver, `r = +0.21` Heart) left rare withdrawn toxins flagged by CellGemma despite low chemistry scores, including ximelagatran and chlormezanone in Liver and metaproterenol in Heart (Figure 4A-B).

Inspection of all 1,570 non-collapsed runs explained why fluent 128-gene outputs lacked clinical specificity. Across every primary organ, CellGemma routinely suppressed adult lineage markers while upregulating proliferative cancer-line genes regardless of toxicity: `FGG` (48%), `APOC3` (43%), and `FGA` (41%) declined while `S100A6` (36%) rose in Liver; `MT-CO1` (67%) and `MT-CYB` (64%) declined while `EEF1A1` (58%) rose in Heart; `MT1G/MT1X` (52%) and `SLC17A3` (46%) declined in Kidney; and core neuronal genes `NKAIN2` (57%), `RALYL` (56%), `SYT1` (50%), and `GRIK2` (49%) declined while `MYH9` (43%) and `ENO1` (36%) rose across both neurotoxic and safe drugs in Brain.

In the 120-drug blinding ablation (Figure 3B; Table S4), replacing `Drug name` with `Compound_XXXX` while holding SMILES identical preserved predicted transcriptomes for drugs present in Tahoe-100M (median signed cosine 0.728; Liver zero-shot AUROC 0.587 named vs. 0.602 blinded), confirming genuine structural encoding for seen chemical families. For strictly unseen OOD FDA drugs, however, name blinding sharply disrupted transcriptomes (median cosine 0.536; Mann-Whitney `P = 4.32 x 10^-6`; top-50 Jaccard declining from 0.456 to 0.265). On unseen OOD liver drugs (`n = 30`), zero-shot AUROC fell directionally from 0.716 named to 0.524 blinded (`Delta = +0.191`, paired bootstrap `P = 0.136`). For example, the withdrawn NSAID ibufenac lost its entire heat-shock response (`HSPA6`, `HSPA1A`, `HSPA1B`, `HSPA8`, `DNAJB1`) once anonymized (`cosine = 0.37`).

Finally, in the 5x5 cross-organ specificity matrix across all 19 well-powered cells (`n_pos >= 15`; Figure 3C; Table S5), evaluating drugs in their matched clinical organ (mean AUROC 0.532) did not outperform evaluating them in mismatched organs (mean AUROC 0.531; Mann-Whitney `P = 0.893`). For Bone Marrow toxicity, stable Liver hepatocytes (0.581) outperformed unstable Bone Marrow GMP (0.472).

---

## Discussion

This multi-organ evaluation of Google DeepMind's CellGemma tests whether current virtual cell foundation models can meet the evidentiary bar of the FDA's April 2025 animal-free preclinical safety roadmap. Across 2,178 exact `bfloat16` inferences spanning 19 adult human lineages and 891 FDA-regulated small molecules, CellGemma captured modest but reproducible biological signal for direct structural cardiomyocyte injury (AUROC 0.612; unseen OOD 0.606), outperforming germline genetics in liver and heart. Across all five major clinical organ endpoints, however, CellGemma trailed classical multi-fingerprint chemistry QSAR by 0.20 AUROC, failed to improve clinical net benefit, and degraded predictive accuracy when fused naively in bone marrow and brain.

Four mechanistic findings explain this translational gap and provide actionable benchmarks for regulators and model developers.

Silent decoding failure follows an assay-manifold paradox that breaks conventional out-of-distribution filters. Vascular, mesenchymal, and snRNA-seq lineages failed in up to 100% of runs, and higher transcriptomic overlap with Tahoe-100M predicted greater instability (`LOLO-CV AUROC 0.949`). Because Tahoe-100M uses Parse fixed-cell chemistry with low cytoplasmic ribosomal content, nuclear-enriched primary profiles overlap Tahoe's long cytoskeletal and intronic gene list without matching cancer-cell expression hierarchy. Equally consequential, brain neurons demonstrated that 0% collapse does not guarantee biological fidelity: syntactic output completeness is necessary but insufficient for clinical validity.

Language-model virtual cells also require strict drug-name blinding during retrospective validation. Because CellGemma initializes from a web-pretrained language model (Gemma 4) and accepts canonical drug names alongside SMILES, unblinded retrospective benchmarks on marketed drugs risk conflating structural chemical reasoning with memorized biomedical literature. Our paired ablation separated these effects cleanly: CellGemma relied faithfully on SMILES for seen Tahoe-100M drugs (`cosine = 0.728`) but shifted substantially when unseen FDA drug names were masked (`cosine = 0.536`, `P = 4.32 x 10^-6`). Because real preclinical NAM workflows screen unnamed novel chemical entities (`Compound_X`), unblinded benchmarks systematically overstate deployment readiness.

Training exclusively on proliferating cancer cell lines further induces a dedifferentiation drift that erases tissue specificity. Across all five adult parenchymal cell types, CellGemma shifted baseline states back toward a cancer-line transcriptional attractor, suppressing specialized organ identity (`FGG/APOC3`, `MT-CO1/CYB`, `SLC17A3/MT1G`, `SYT1/GRIK2`) regardless of clinical drug safety. Consequently, matched organ simulations added zero discrimination over mismatched organs (`P = 0.89`), and toxicity mechanisms that bypass transcription, including hERG/QT ion-channel blockade, blood-brain barrier pharmacology captured by germline genetics, and hepatic reactive-metabolite bioactivation, remained largely invisible.

Several limitations should be noted. All 1,830 clinical drug simulations used a uniform concentration of 5 uM (Tahoe-100M's canonical high dose) rather than individualized unbound human therapeutic `C_max` exposures; dose-matched simulations could improve sensitivity for high-exposure hepatotoxins such as acetaminophen, although fixed-dose testing cannot account for silent collapse, cancer-attractor drift, or lexical shortcutting. In addition, while the 120-drug blinding ablation was well powered for paired transcriptome similarity (`P = 4.32 x 10^-6`), the 30-drug unseen liver AUROC drop (`0.716` to `0.524`, `P = 0.136`) merits replication in larger blinded cohorts. Finally, we evaluated CellGemma zero-shot as released without domain fine-tuning. Achieving regulatory-grade virtual cell NAMs will likely require whole-cell scRNA-seq perturbation atlases collected in primary adult human hepatocytes, cardiomyocytes, renal tubular epithelium, hematopoietic progenitors, and neurons, trained strictly on blinded SMILES representations and coupled to pharmacokinetic and biophysical ion-channel models.

---

## Figure Legends

**Figure 1. Operating Envelope of CellGemma Across 6 Adult Human Organs and 19 Primary Cell Lineages (`n = 228` Exact `bfloat16` Runs).**
(**A**) Total predicted genes across 19 primary adult lineages and 12 mechanistic probes; asterisks denote unidirectional `+only` collapse (`n_down == 0`), and `[T]` indicates the five clinical target parenchymal lineages. (**B**) Collapse rates by developmental lineage class (hatched bars indicate `+only` failure). (**C**) Paradoxical pre-inference collapse gate showing that higher top-1,000 Jaccard overlap with Parse/Tahoe-100M cancer profiles predicts higher collapse (19-fold leave-one-lineage-out AUROC 0.949; Spearman `r = +0.71`, `P = 7.5 x 10^-4`). The green arrow connects paired KPMP snRNA-seq (`33.3%`) and whole-cell scRNA-seq (`8.3%`) kidney proximal tubules.

**Figure 2. Multi-Organ Clinical Toxicity Benchmark Under Five-Fold Bemis-Murcko Chemical Scaffold Cross-Validation.**
(**A**) AUROC with 1,000-resample bootstrap 95% confidence intervals across seven FDA clinical endpoints comparing six model families; `Delta` indicates Tri-Modal Fusion minus Chemistry QSAR (`*`, paired DeLong `P < 0.05`). (**B**) Strictly unseen non-Tahoe-100M OOD generalization across all endpoints. (**C**) Decision Curve Analysis for Liver DILI showing clinical net benefit across screening threshold probabilities (`0.10-0.65`).

**Figure 3. Withdrawn Drug Capture, Drug-Name Blinding Audit, and 5x5 Cross-Organ Specificity Matrix.**
(**A**) Sensitivity for detecting post-marketing withdrawn FDA organ toxins at 90% specificity across six endpoints. (**B**) Named versus blinded (`Compound_XXXX`) transcriptome cosine similarity across 120 paired Liver and Heart drugs, showing selective disruption on strictly unseen OOD molecules (`P = 4.32 x 10^-6`). (**C**) Cross-organ specificity matrix of CellGemma probe AUROC (rows, FDA clinical organ; columns, virtual cell tissue; red outlines, matched organ diagonal; daggers mark low-count off-diagonal overlaps with `n_pos < 15`).

**Figure 4. Complementary Withdrawn-Drug Quadrants and Prospective Scale-Up Validation of the Operating-Envelope Gate.**
(**A-B**) Chemistry QSAR versus CellGemma risk probabilities for Liver DILI (`n = 485`) and Heart DICT (`n = 564`), highlighting FDA withdrawn toxins (red triangles) and rare virtual-cell rescues missed by Chemistry (`r = +0.10` and `+0.21`). (**C**) Scale-up silent collapse rates across all 1,830 clinical drug runs prospectively track pilot 12-probe collapse rates (`Spearman r = +0.95`, `P = 0.014`).

---

## Data and Code Availability

All datasets are publicly available without restricted access (FDA NCTR DILIrank 2.0, FDA NCTR DICTrank, ChEMBL v34, OpenFDA, CZ CELLxGENE Census `2025-11-08`, KPMP, Open Targets Platform `v26.9`, Tahoe-100M, and `google/cellgemma-e4b`). Complete harmonized drug tables, exact `bfloat16` prediction archives, supplementary tables, and analysis scripts are publicly available at https://github.com/shamsburki/organtox-nam.

---

## References

1. U.S. Food and Drug Administration. Roadmap to Reducing Animal Testing in Preclinical Safety Studies. Silver Spring, MD: U.S. FDA; April 10, 2025.
2. Zhang J, Ubas AA, de Borja R, et al. Tahoe-100M: a giga-scale single-cell perturbation atlas for context-dependent gene function and cellular modeling. *Cell* 2026;doi:10.1016/j.cell.2026.08.035.
3. CZI Cell Science Program, Abdulla S, Aevermann B, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. *Nucleic Acids Res* 2025;53(D1):D886-D900.
4. Google DeepMind. CellGemma (`google/cellgemma-e4b`): open-weights virtual cell foundation model based on Gemma 4. Hugging Face; December 1, 2026.
5. Ahlmann-Eltze C, Huber W, Anders S. Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. *Nat Methods* 2025;22:1657-1661.
6. Lake BB, Menon R, Winfree S, et al. An atlas of healthy and injured cell states and niches in the human kidney. *Nature* 2023;619:585-594.
7. Bemis GW, Murcko MA. The properties of known drugs. 1. Molecular frameworks. *J Med Chem* 1996;39(15):2887-2893.
8. Chen M, Suzuki A, Thakkar S, Yu K, Hu C, Tong W. DILIrank: the largest reference drug list ranked by the risk for developing drug-induced liver injury in humans. *Drug Discov Today* 2016;21(4):648-653.
9. Olubamiwa AO, Qu Y, Connor S, Tong W, Li D, Chen M. DILIrank 2.0: an updated and expanded database for drug-induced liver injury risk based on FDA labeling and a literature review. *Drug Discov Today* 2025;30(11):104485.
10. Qu Y, Li T, Liu Z, Li D, Tong W. DICTrank: the largest reference list of 1318 human drugs ranked by risk of drug-induced cardiotoxicity using FDA labeling. *Drug Discov Today* 2023;28(11):103770.
11. Zdrazil B, Felix E, Hunter F, et al. The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. *Nucleic Acids Res* 2024;52(D1):D1180-D1192.
12. Buniello A, Suveges D, Cruz-Castillo C, et al. Open Targets Platform: facilitating therapeutic hypotheses building in drug discovery. *Nucleic Acids Res* 2025;53(D1):D1467-D1475.
13. Sun X, Xu W. Fast implementation of DeLong's algorithm for comparing the areas under correlated receiver operating characteristic curves. *IEEE Signal Process Lett* 2014;21(11):1389-1393.
14. Vickers AJ, Elkin EB. Decision curve analysis: a novel method for evaluating prediction models. *Med Decis Making* 2006;26(6):565-574.
15. Minikel EV, Painter JL, Dong CC, Nelson MR. Refining the impact of genetic evidence on clinical success. *Nature* 2024;629:624-629.
16. Bunne C, Roohani Y, Rosen Y, et al. How to build the virtual cell with artificial intelligence: priorities and opportunities. *Cell* 2024;187(25):7045-7063.
