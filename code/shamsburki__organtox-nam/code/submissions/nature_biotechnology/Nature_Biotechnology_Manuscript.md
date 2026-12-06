# Failure modes of virtual cell models in human organ toxicity prediction

**Author:** Shams Ur Rehman

**Affiliation:** Consultant Nephrologist, Southend University Hospital, Mid and South Essex NHS Trust, UK

**Correspondence:** Shams Ur Rehman, MBBS, Southend University Hospital, Mid and South Essex NHS Trust

---

## Abstract

Replacing animal preclinical toxicology with human-relevant computational models is a central objective of the 2025 US Food and Drug Administration New Approach Methodologies roadmap. Generative virtual cell models trained on cancer perturbation atlases offer a route to simulate human organ responses from chemical structure, yet their reliability in adult primary tissues and unseen clinical drugs remains unverified. Here we evaluate CellGemma across 19 adult human cell lineages spanning six organs and five clinical toxicity cohorts covering 891 FDA-regulated small molecules. We identify four failure modes: silent decoding collapse predicted paradoxically by higher overlap with cancer training profiles, cancer-line dedifferentiation drift across fluent outputs, absence of cross-organ tissue specificity, and lexical reliance on English drug names for unseen molecules. Across all five organs, CellGemma trailed multi-fingerprint chemistry models and degraded accuracy when fused naively, establishing concrete regulatory validation benchmarks for next-generation virtual cells.

---

Late-stage drug attrition and post-marketing withdrawal remain tightly linked to unpredicted human toxicity affecting the liver, heart, kidney, bone marrow, and central nervous system. Recognizing the limited predictive value of animal toxicology for human adverse events, the US Food and Drug Administration (FDA) released its Roadmap to Reducing Animal Testing in Preclinical Safety Studies on April 10, 2025, prioritizing human-relevant New Approach Methodologies (NAMs), including in vitro human organ systems and computational artificial intelligence models.^1

In parallel, large single-cell perturbation corpora have enabled the development of generative virtual cell foundation models.^2,^3 Tahoe-100M profiled 100 million single cells across 50 cancer cell lines and more than 1,100 small-molecule perturbation conditions,^3 complementing adult human reference atlases curated in CZ CELLxGENE Discover.^4 Building on these resources, Google DeepMind released CellGemma (`google/cellgemma-e4b`) in December 2026: an open-weights Gemma 4 transformer augmented with nearly 20,000 dedicated gene tokens that predicts ranked residual gene expression changes from a baseline single-cell state and a drug SMILES representation.^5

Rigorous independent audits of earlier single-cell foundation models for genetic perturbation prediction showed that deep neural architectures rarely outperformed simple linear baselines under strict holdouts.^6 Preclinical chemical safety imposes an even stricter generalization requirement. A model trained primarily on proliferating cancer cell lines exposed to a finite drug library must extrapolate to quiescent, terminally differentiated adult human parenchyma challenged with novel chemical scaffolds. Because language-model virtual cells receive both canonical English drug names and SMILES strings, retrospective benchmarks on approved drugs also face an unrecognized risk of lexical contamination from text pretraining.

Here we present OrganTox-NAM, a systematic benchmark executing 2,178 deterministic `bfloat16` inferences on CellGemma across 19 primary adult human cell lineages and 891 FDA-regulated organic small molecules. By pairing a pan-organ operating-envelope audit with five-organ clinical toxicity evaluation against 1,718-feature chemistry quantitative structure-activity relationship (QSAR) ensembles and Open Targets human germline genetics,^7 plus a 120-drug name-blinding ablation and 5x5 cross-organ specificity matrix, we map exactly where current virtual cells capture real biology and where four structural failure modes preclude regulatory deployment.

---

## Results

### Pan-organ operating envelope

To define which primary human tissues sustain valid generation before clinical screening, we assembled 19 adult human cell lineages across six organs from CZ CELLxGENE Census (`2025-11-08`),^4 including a paired assay control from the Kidney Precision Medicine Project (KPMP)^8 matching whole-cell scRNA-seq proximal tubule (`dea717d4`) against single-nucleus snRNA-seq proximal tubule (`a12ccb9b`). Probing all 19 lineages with 12 canonical perturbations (228 exact `bfloat16` runs) revealed silent generation collapse (`< 100` total unique genes or zero downregulated genes) in 32.9% (75/228) of runs (Fig. 1a; Supplementary Table 1). Almost all failures (69/75; 92.0%) were unidirectional `+only` collapses that emitted only upregulated tokens before premature termination.

Collapse varied sharply across developmental lineages (Fig. 1b). Vascular and mesenchymal cell types failed in 60.0% (36/60) of runs (56.7% `+only`), led by cardiac fibroblasts (91.7%), kidney endothelial cells (75.0%), heart endocardial cells (66.7%), and kidney podocytes (66.7%). Epithelial parenchyma (19.4%), excitable parenchyma (19.4%), and hematopoietic/immune lineages (30.0%, driven by 100% collapse in snRNA-seq brain microglia versus 0.0% in scRNA-seq liver Kupffer macrophages) performed far more reliably. In the paired KPMP kidney control, switching the same adult proximal tubule cell type from snRNA-seq (zero top-100 ribosomal genes) to whole-cell scRNA-seq (51 top-100 ribosomal genes) reduced collapse four-fold from 33.3% (4/12, all `+only`) to 8.3% (1/12, 0% `+only`). Across small-molecule probes (`n = 50`), all five target clinical parenchymal lineages generated balanced outputs in 47 of 50 runs (94.0%).

Pre-inference transcriptomic features computed solely from each lineage's top-1,000 input genes exposed a counterintuitive failure mechanism (Fig. 1c). Higher top-1,000 Jaccard overlap with Tahoe-100M cancer profiles strongly predicted higher silent collapse (Spearman `r = +0.705`, `P = 7.46 x 10^-4`), whereas higher transcriptional concentration (`top1000_expr_share`) predicted stability (`r = -0.593`, `P = 0.0095`). Because Tahoe-100M employs Parse Biosciences fixed-cell combinatorial barcoding depleted of cytoplasmic ribosomal RNA (0 to 2 top-100 ribosomal genes) and enriched for long nuclear and cytoskeletal transcripts (`PDE4D`, `AKAP12`, `FNDC3B`, `SPTBN1`), snRNA-seq and stromal lineages shared Tahoe's nuclear-mesenchymal gene vocabulary (`Jaccard 0.17-0.24`, flat expression share `0.30-0.35`) without harboring cancer proliferation programs. A zero-training gate thresholding Tahoe Jaccard overlap (`> 0.165`) predicted severe lineage collapse (`>= 50%`) with raw AUROC 0.974 and 19-fold leave-one-lineage-out cross-validated AUROC 0.949 (run-level 0.817). Conventional out-of-distribution gating assuming that greater training similarity implies greater reliability would have inverted the safety filter (raw AUROC 0.026).

### Five-organ clinical toxicity benchmark

We harmonized 2,157 FDA-regulated parent drugs (2,055 organic small molecules spanning 1,265 Bemis-Murcko scaffolds^9) across FDA NCTR DILIrank 2.0,^10,^11 FDA NCTR DICTrank (retaining structural Heart Damage and biophysical Arrhythmia subtypes),^12 ChEMBL v34 drug warnings and withdrawals,^13 OpenFDA single-ingredient boxed warnings, and Tahoe-100M drug metadata.^3 The union of five organ cohorts yielded 891 unique small molecules and 1,830 drug-organ simulations at 5 uM in Zone-3 hepatocytes (`n = 485`), ventricular cardiomyocytes (`n = 564`), KPMP whole-cell proximal tubules (`n = 233`), bone marrow granulocyte-monocyte progenitors (`n = 260`), and cortical glutamatergic neurons (`n = 288`).

Pilot collapse rates prospectively predicted scale-up failure across all 1,830 FDA drug runs (Spearman `r = +0.949`, `P = 0.014`; Fig. 4c). Safe-zone lineages remained stable at scale: brain neurons (0.0%, 0/288), liver hepatocytes (0.2%, 1/485), and whole-cell proximal tubule (0.9%, 2/233). Ventricular cardiomyocytes, positioned directly at the pilot gate boundary (`Jaccard = 0.1639`, snRNA-seq), collapsed on 26.1% of drugs (147/564; 25.4% `+only`), showing no association with molecular weight, LogP, polar surface area, drug-likeness, SMILES length, or cardiotoxicity (`P = 0.41-0.99`). Bone marrow progenitors, which exhibited 20% drug collapse in the pilot screen, collapsed on 42.3% of drugs (110/260; 34.2% `+only`).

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

**Table 1. Multi-modal clinical toxicity benchmark across five human organs and two cardiac subtypes under five-fold Bemis-Murcko scaffold cross-validation.** OOD denotes strictly unseen non-Tahoe-100M small molecules. Paired differences were evaluated by two-sided Sun-Xu DeLong tests.

Under five-fold Bemis-Murcko scaffold cross-validation (Table 1; Fig. 2a), CellGemma captured statistically significant signal above the output-length null in Heart DICT (AUROC 0.590, `P = 0.0034`) and Structural Heart Damage (AUROC 0.612, 95% CI 0.557-0.664; unseen non-Tahoe OOD 0.606; `P = 0.0045`), along with weaker signals in Liver DILI (0.561; OOD 0.531) and Kidney Nephrotoxicity (0.549; OOD 0.538). Across every endpoint, however, 1,718-feature multi-fingerprint chemistry QSAR outperformed CellGemma by 0.172 to 0.262 AUROC (five-organ macro-average 0.733 vs. 0.532; unseen OOD 0.738 vs. 0.528; every paired DeLong^14 `P <= 0.0017`; Fig. 2b). Sensitivity audits across five alternative readout architectures (12-pathway LR, full-gene L2-LR, SVD-30 LR, Random Forest, and XGBoost; Supplementary Table 2) yielded identical conclusions, with best single-probe AUROCs spanning 0.499 (Brain) to 0.602 (Heart Structural).

Integrating CellGemma and Open Targets human germline genetics^7 with Chemistry QSAR via nested inside-fold logit stacking produced no statistically significant improvement on any endpoint (five-organ mean `Delta = -0.012`) and significantly reduced discrimination in Bone Marrow (`0.734` to `0.717`, `P = 0.044`) and Brain (`0.694` to `0.668`, `P = 7.0 x 10^-5`). In Brain Neurotoxicity, CellGemma achieved 0.0% generation collapse across 288 drugs yet returned random discrimination (0.489), falling behind both germline genetics (0.587) and Chemistry (0.694). Brier calibration scores favored Chemistry on all seven endpoints (Liver 0.206 vs. 0.245; Heart 0.194 vs. 0.242), and Decision Curve Analysis^15 showed that CellGemma delivered near-zero clinical net benefit over Flag-All or Flag-None policies (Fig. 2c).

### Mechanistic blindspots and drift

Mechanistic stratification within FDA DICTrank showed stronger virtual cell discrimination for direct Structural Heart Damage (AUROC 0.612; OOD 0.606) than for biophysical Arrhythmia and hERG/QT prolongation (0.557; OOD 0.537; `P = 0.28` vs. null). For post-marketing withdrawn drugs evaluated at 90% specificity (Fig. 3a; Supplementary Table 6), Chemistry QSAR detected 31.3% of withdrawn hepatotoxins, 56.3% of structural cardiotoxins, 77.8% of arrhythmogenic cardiotoxins, 37.5% of nephrotoxins, and 30.0% of neurotoxins, whereas CellGemma detected 9.0%, 18.8%, 16.7%, 0.0%, and 13.3%. Within therapeutic classes (Supplementary Table 3), CellGemma failed on hepatic NSAID and reactive-metabolite drugs (ATC-M: 0.426 vs. Chemistry 0.809), although weak correlation between chemistry and virtual cell scores (`r = +0.10` Liver, `r = +0.21` Heart) allowed CellGemma to flag occasional withdrawn drugs missed by Chemistry, such as ximelagatran and chlormezanone in Liver and metaproterenol in Heart (Fig. 4a-b).

Analyzing all 1,570 non-collapsed drug runs exposed a systematic cancer-attractor dedifferentiation drift behind fluent yet uninformative predictions. Across every adult organ, CellGemma repeatedly downregulated tissue-specific identity markers while upregulating ubiquitous proliferating cancer-line transcripts irrespective of drug safety: in Liver (`n = 484` clean runs), `FGG` (48%), `APOC3` (43%), `FGA` (41%), and `ORM1` (39%) fell while `S100A6` (36%) and `S100A11` (31%) rose; in Heart (`n = 417`), `MT-CO1` (67%), `MT-CYB` (64%), and `MT-CO3` (56%) fell while `EEF1A1` (58%) and `HSP90AB1` (47%) rose; in Kidney (`n = 231`), `MT1G/MT1X` (52%) and `SLC17A3` (46%) fell; and in Brain (`n = 288`), synaptic markers `NKAIN2` (57%), `RALYL` (56%), `SYT1` (50%), and `GRIK2` (49%) fell while mesenchymal/glycolytic `MYH9` (43%), `ENO1` (36%), and `NCL` (31%) rose across toxic and clean compounds alike.

### Name blinding and tissue specificity

In the paired 120-drug blinding ablation (Fig. 3b; Supplementary Table 4), replacing canonical drug names with `Compound_0001` through `Compound_0060` while keeping SMILES identical preserved predicted transcriptomes for drugs present in Tahoe-100M (median signed cosine 0.728; Liver zero-shot AUROC 0.587 named vs. 0.602 blinded). On strictly unseen OOD FDA drugs, masking the English name sharply disrupted outputs (median cosine 0.536; Mann-Whitney `P = 4.32 x 10^-6`; top-50 Jaccard falling from 0.456 to 0.265). Across the 30 unseen OOD liver drugs, zero-shot AUROC dropped directionally from 0.716 named to 0.524 blinded (`Delta = +0.191`, paired bootstrap `P = 0.136`). Illustratively, the unseen withdrawn hepatotoxin ibufenac induced canonical heat-shock transcripts (`HSPA6`, `HSPA1A`, `HSPA1B`, `HSPA8`, `DNAJB1`) when prompted by name, all of which disappeared under `Compound_XXXX` (`cosine = 0.37`).

Across all 19 well-powered cells (`n_pos >= 15`) of the 5x5 Cross-Organ Specificity Matrix (Fig. 3c; Supplementary Table 5), matching the virtual cell lineage to the clinical toxicity organ (mean AUROC 0.532) conferred no predictive advantage over evaluating the same drugs in mismatched organs (mean AUROC 0.531; Mann-Whitney `P = 0.893`). On Bone Marrow toxicity, stable Liver hepatocytes (0.581) outperformed collapse-prone Bone Marrow progenitors (0.472).

---

## Discussion

Evaluating `google/cellgemma-e4b` across 19 primary human cell types and 891 FDA-regulated small molecules reveals a clear boundary between current virtual cell capabilities and preclinical toxicology requirements under the 2025 FDA NAMs roadmap. CellGemma detects real, scaffold-generalizable signal for structural cardiomyocyte injury (AUROC 0.612; unseen OOD 0.606), outperforming germline genetic baselines in liver and heart. Across all five major organ toxicities, however, it trails classical chemistry QSAR by roughly 0.20 AUROC, provides minimal clinical net benefit, and degrades ensemble safety screening when fused naively in bone marrow and brain.

Four technical findings explain this gap and define testable benchmarks for future virtual cell foundation models.

Generative stability in primary human tissues cannot be assessed by naive similarity to cancer perturbation corpora. Higher overlap with Tahoe-100M nuclear/mesenchymal transcripts predicted higher silent collapse (`LOLO-CV AUROC 0.949`), reflecting an assay-manifold mismatch between Parse fixed-cell barcoding and 10x single-nucleus versus whole-cell human atlases. Because pilot 12-probe collapse rates prospectively predicted 1,830-drug collapse (`r = +0.95`), short empirical stress-testing should be mandatory before deploying any autoregressive virtual cell on a new tissue. Yet as cortical neurons proved (0.0% collapse, AUROC 0.489), fluent output generation does not guarantee biological fidelity.

Lexical drug-name blinding should also become standard practice when benchmarking LLM-backed virtual cells on marketed drugs. Initializing from a web-pretrained language model introduces an English lexical prior alongside SMILES tokens. While CellGemma reliably decoded chemical structure for seen Tahoe-100M compounds (`cosine = 0.728`), anonymizing unseen FDA drugs caused marked transcriptomic drift (`cosine = 0.536`, `P = 4.32 x 10^-6`). Because pharmaceutical preclinical screening evaluates unnamed novel chemical entities, unblinded retrospective benchmarks risk systematic inflation.

Cancer-line training imposes a dedifferentiation bias that erases organ specificity. Suppressing adult parenchymal markers (`FGG`, `APOC3`, `MT-CO1`, `SLC17A3`, `SYT1`, `GRIK2`) in favor of proliferative cancer transcripts across both safe and toxic compounds explains why matched human organs failed to beat mismatched tissues (`P = 0.89`). Coupling this limitation with non-transcriptional toxicity mechanisms, including hERG/QT ion-channel blockade, blood-brain barrier pharmacology,^16 and hepatic CYP-mediated reactive metabolite formation, accounts for the persistent 0.20 AUROC advantage of molecular fingerprints.

This study has practical boundaries. All clinical simulations used a fixed 5 uM concentration matching Tahoe-100M's canonical high dose rather than compound-specific unbound clinical `C_max`; individualized exposure modeling could improve detection of high-dose hepatotoxins such as acetaminophen, though dose scaling would not eliminate decoding collapse, cancer-attractor drift, or name reliance. In addition, the 30-drug unseen liver blinding subset showed a directional AUROC decline (`0.716` to `0.524`, `P = 0.136`) that warrants larger blinded replication, and we tested CellGemma zero-shot without primary-tissue fine-tuning. Building regulatory-grade virtual cell NAMs will require whole-cell scRNA-seq chemical perturbation atlases collected directly in primary adult human hepatocytes, cardiomyocytes, renal proximal tubules, hematopoietic progenitors, and neurons, trained strictly on blinded SMILES representations and integrated with exposure and ion-channel biophysics.

---

## Methods

### Model architecture and exact `bfloat16` inference
All 2,178 inferences used open-weights `google/cellgemma-e4b` in exact `bfloat16` precision without weight quantization (`temperature = 0.0`, greedy deterministic decoding, EOS tokens `<eos>` and `<turn|>`). Prompts followed the official CellGemma Stage 1 specification: verbatim instruction preamble, drug block (`Drug name`, `Drug SMILES`, `Concentration`), `Source:` top-1,000 positively expressed protein-coding HGNC genes ranked descending, and `Mean Global prediction:` top-1,000 genes after adding the Tahoe-100M small-molecule or Parse PBMC cytokine global mean delta. Because CellGemma alternates `+` and `-` genes strictly by descending effect size, `max_new_tokens = 256` yielded uniform top-128 (`+64 / -64`) residual gene profiles across all 1,950 clinical drug inferences (`max_new_tokens = 512` for the 228-run pilot operating-envelope audit). Liver, Heart, and Drug-Name Blinding runs (`n = 1,169`) ran on an NVIDIA L4 GPU (`23 GB` VRAM, PyTorch `2.14.1+cu130`, Transformers `5.24.0`, SDPA attention, chunked prefill `chunk = 256`, `logits_to_keep = 1`, `batch_size = 16`). Pilot (`n = 228`) and Kidney, Bone Marrow, and Brain runs (`n = 781`) ran locally on Apple M1 Pro hardware using a verified bit-exact `bfloat16` MLX engine with memory-mapped Safetensors embeddings.

### Adult human organ reference atlas
Eighteen normal adult primary cell lineages spanning six organs (liver, heart, kidney, bone marrow, brain, lung) were extracted from CZ CELLxGENE Census (`2025-11-08`),^4 selecting one contiguous adult reference dataset per lineage. Raw pseudobulk counts over protein-coding genes were library-size normalized (`target_sum = 10,000`) and `log1p`-transformed. A 19th paired control matched KPMP whole-cell scRNA-seq kidney proximal tubule (`dea717d4`)^8 against KPMP snRNA-seq proximal tubule (`a12ccb9b`). Twelve canonical perturbations were tested per lineage (228 runs): IFNG, TNF, panobinostat (0.5 uM), doxorubicin (1 uM), troglitazone (10 uM), acetaminophen (10 uM), cisapride (1 uM), clozapine (10 uM), cisplatin (10 uM), cyclosporine (1 uM), valproic acid (10 uM), and famotidine (1 uM). Silent generation collapse was defined a priori as `< 100` unique genes or zero downregulated genes (`n_down == 0`). Pre-inference OOD features (mean top-1,000 Jaccard overlap to five Tahoe-100M reference profiles, top-100 ribosomal gene count, top-1,000 expression share) were evaluated via 19-fold leave-one-lineage-out logistic regression.

### Harmonized five-organ FDA clinical toxicity cohort
Parent drug structures were standardized and desalted via RDKit (`2026.09.3`), filtered to organic small molecules (100 to 1,000 Da, zero heavy metals), indexed by parent InChIKey-14, and grouped by Bemis-Murcko scaffolds^9 computed via deterministic non-ring leaf pruning (`2,157` total drugs; `2,055` organic small molecules; `1,265` scaffolds). Clinical labels harmonized FDA NCTR DILIrank 2.0 (`1,336` drugs),^10,^11 FDA NCTR DICTrank (`1,318` drugs, retaining `Heart Damage` and `Arrhythmia` subtypes),^12 ChEMBL v34 `drug_warning` (`2,304` boxed warning and withdrawal records across `915` parents),^13 OpenFDA single-ingredient boxed warnings mapped conservatively by organ, and Tahoe-100M drug metadata (`352` unique InChIKey-14s)^3 for seen versus strictly unseen OOD partitioning. All 1,830 drug-organ pairs across the five cohorts (Liver 485, Heart 564, Kidney 233, Bone Marrow 260, Brain 288; 891 unique compounds) were prompted at 5 uM with Tahoe-style sentence-case drug names. For the 120-drug blinding ablation (60 Liver, 60 Heart, stratified equally by toxicity and Tahoe overlap, prioritizing withdrawn compounds), `Drug name` was replaced by `Compound_0001` through `Compound_0060` with identical SMILES and cell states.

### Comparator models and statistical evaluation
All supervised models used identical five-fold Stratified Group K-Fold cross-validation grouped by Bemis-Murcko scaffold. Seven model families were evaluated: (1) output-length null (`total_genes`);^6 (2) Open Targets Platform (`v26.9`)^7 organ-specific human germline genetics linked to ChEMBL mechanism-of-action targets (`935/2,055` drugs) via L2-logistic regression; (3) unsupervised CellGemma zero-shot organ-injury minus organ-identity rank-weighted signature scores; (4) a symmetric CellGemma ensemble probe fitted inside each training fold combining full-gene L2-logistic regression (`C = 0.05`, genes appearing in `>= 5` drugs), Random Forest (`250` trees, balanced weights), and a mechanistic logistic head (`0.45 / 0.45 / 0.10`), audited against five alternative readout architectures (12-pathway LR, full-gene L2-LR, SVD-30 LR, Random Forest, XGBoost); (5) a 1,718-feature multi-fingerprint chemistry QSAR ensemble (1,024-bit ECFP4 + 512-bit AtomPair + 167-bit MACCS keys + 15 RDKit physicochemical descriptors fed equally to L2-LR, Random Forest, and XGBoost); and (6-7) Chemistry plus Genetics and Tri-Modal Fusion via leak-free logit meta-stackers trained using nested three-fold inner scaffold cross-validation.

AUROC 95% confidence intervals used 1,000 stratified bootstrap resamples. Correlated AUROC differences were tested via two-sided fast Sun-Xu DeLong tests.^14 Calibration used Brier score and 10-bin Expected Calibration Error; clinical net benefit used Decision Curve Analysis.^15 Secondary audits quantified post-2005 temporal approval generalization, withdrawn-drug sensitivity at 90% specificity, inter-drug output diversity across 1,000 random pairs per organ, and a 5x5 cross-organ specificity matrix comparing matched diagonal versus mismatched off-diagonal tissue contexts (`n_pos >= 15`) via two-sided Mann-Whitney U tests.

### Data availability
All source datasets are publicly accessible without restricted access: FDA NCTR DILIrank 2.0, FDA NCTR DICTrank, ChEMBL v34, OpenFDA, CZ CELLxGENE Census (`2025-11-08`), KPMP, Open Targets Platform (`v26.9`), Tahoe-100M, and Hugging Face `google/cellgemma-e4b`. Source Data for Figs. 1-4 are provided in `Source_Data_Figures_1_to_4.xlsx`, and Supplementary Tables 1-6 are provided in `Supplementary_Tables_NBT.xlsx`.

### Code availability
All data harmonization, prompt generation, exact `bfloat16` inference, statistical evaluation, and figure generation scripts are publicly available under an MIT license at https://github.com/shamsburki/organtox-nam.

### Author contributions
S.U.R. conceived the study, designed the analytical framework, supervised data curation and computational evaluation, interpreted the clinical and mechanistic results, and wrote the manuscript.

### Competing interests
The author declares no competing financial or non-financial interests. This study received no external funding.

---

## Figure Legends

**Fig. 1 | Pan-organ operating envelope and pre-inference collapse gate of CellGemma across 19 primary adult human cell lineages.**
**a**, Total predicted genes across 19 adult lineages (six organs) and 12 mechanistic probes (`n = 228` exact `bfloat16` runs); asterisks denote unidirectional `+only` collapse (`n_down == 0`), and `[T]` marks the five clinical target parenchymal lineages.
**b**, Silent generation collapse rates grouped by developmental lineage class (hatched bars indicate `+only` collapse).
**c**, Paradoxical pre-inference collapse gate: higher top-1,000 Jaccard overlap with Parse/Tahoe-100M cancer profiles predicts higher collapse (19-fold leave-one-lineage-out AUROC 0.949; Spearman `r = +0.71`, `P = 7.5 x 10^-4`). Green arrow shows the paired KPMP kidney proximal tubule shift from snRNA-seq (`33.3%`) to whole-cell scRNA-seq (`8.3%`). Source Data are provided in `Source_Data_Figures_1_to_4.xlsx`.

**Fig. 2 | Five-organ clinical toxicity benchmark under strict Bemis-Murcko chemical scaffold cross-validation.**
**a**, Five-fold scaffold cross-validated AUROC (1,000-resample bootstrap 95% confidence intervals) across seven FDA clinical toxicity endpoints for six model families; `Delta` denotes Tri-Modal Fusion minus Chemistry QSAR (`*`, two-sided Sun-Xu DeLong `P < 0.05`).
**b**, Strictly unseen non-Tahoe-100M OOD AUROC across all seven endpoints.
**c**, Decision Curve Analysis for preclinical Liver DILI screening across decision threshold probabilities `0.10-0.65`.

**Fig. 3 | Post-marketing withdrawn toxin capture, drug-name blinding audit, and cross-organ specificity matrix.**
**a**, Sensitivity for detecting post-marketing withdrawn FDA organ toxins at 90% specificity across six endpoints.
**b**, Named versus blinded (`Compound_XXXX`) signed transcriptome cosine similarity across 120 paired Liver and Heart drugs, showing selective destabilization on strictly unseen OOD molecules (two-sided Mann-Whitney `P = 4.32 x 10^-6`; box plots show median, interquartile range, and whiskers to 1.5x IQR).
**c**, Cross-organ specificity matrix of CellGemma probe AUROC (rows, FDA clinical toxicity organ; columns, virtual cell tissue context; red borders, matched organ diagonal; daggers mark low-count off-diagonal cells with `n_pos < 15`).

**Fig. 4 | Complementary withdrawn-drug quadrants and prospective scale-up validation of the operating-envelope gate.**
**a, b**, Chemistry QSAR versus CellGemma out-of-fold risk probabilities for Liver DILI (`n = 485`) and Heart DICT (`n = 564`), highlighting post-marketing withdrawn toxins (red triangles) and rare virtual-cell rescues missed by Chemistry (`r = +0.10` and `+0.21`).
**c**, Scale-up silent collapse rates across all 1,830 clinical drug runs prospectively track pilot 12-probe collapse rates (Spearman `r = +0.95`, `P = 0.014`).

---

## References

1. U.S. Food and Drug Administration. *Roadmap to Reducing Animal Testing in Preclinical Safety Studies* (U.S. FDA, April 10, 2025).
2. Bunne, C. et al. How to build the virtual cell with artificial intelligence: priorities and opportunities. *Cell* **187**, 7045-7063 (2024).
3. Zhang, J. et al. Tahoe-100M: a giga-scale single-cell perturbation atlas for context-dependent gene function and cellular modeling. *Cell* https://doi.org/10.1016/j.cell.2026.08.035 (2026).
4. CZI Cell Science Program et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. *Nucleic Acids Res.* **53**, D886-D900 (2025).
5. Google DeepMind. CellGemma (`google/cellgemma-e4b`): open-weights virtual cell foundation model based on Gemma 4. *Hugging Face* (December 1, 2026).
6. Ahlmann-Eltze, C., Huber, W. & Anders, S. Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. *Nat. Methods* **22**, 1657-1661 (2025).
7. Buniello, A. et al. Open Targets Platform: facilitating therapeutic hypotheses building in drug discovery. *Nucleic Acids Res.* **53**, D1467-D1475 (2025).
8. Lake, B. B. et al. An atlas of healthy and injured cell states and niches in the human kidney. *Nature* **619**, 585-594 (2023).
9. Bemis, G. W. & Murcko, M. A. The properties of known drugs. 1. Molecular frameworks. *J. Med. Chem.* **39**, 2887-2893 (1996).
10. Chen, M. et al. DILIrank: the largest reference drug list ranked by the risk for developing drug-induced liver injury in humans. *Drug Discov. Today* **21**, 648-653 (2016).
11. Olubamiwa, A. O. et al. DILIrank 2.0: an updated and expanded database for drug-induced liver injury risk based on FDA labeling and a literature review. *Drug Discov. Today* **30**, 104485 (2025).
12. Qu, Y., Li, T., Liu, Z., Li, D. & Tong, W. DICTrank: the largest reference list of 1318 human drugs ranked by risk of drug-induced cardiotoxicity using FDA labeling. *Drug Discov. Today* **28**, 103770 (2023).
13. Zdrazil, B. et al. The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. *Nucleic Acids Res.* **52**, D1180-D1192 (2024).
14. Sun, X. & Xu, W. Fast implementation of DeLong's algorithm for comparing the areas under correlated receiver operating characteristic curves. *IEEE Signal Process. Lett.* **21**, 1389-1393 (2014).
15. Vickers, A. J. & Elkin, E. B. Decision curve analysis: a novel method for evaluating prediction models. *Med. Decis. Making* **26**, 565-574 (2006).
16. Minikel, E. V., Painter, J. L., Dong, C. C. & Nelson, M. R. Refining the impact of genetic evidence on clinical success. *Nature* **629**, 624-629 (2024).
