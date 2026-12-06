**Cover Letter — Original Article Submission to *Kidney International Reports***

**Date:** December 5, 2026  
**To:** Editor-in-Chief, *Kidney International Reports*  

Dear Editor,

I am pleased to submit the Original Article, "Operating Envelope Audit and Multi-Modal Onconephrology Drug Repurposing Using the CellGemma Foundation Model Identifies Vorinostat as a Dual-Compartment Cisplatin Nephroprotectant," for consideration in *Kidney International Reports*.

Cisplatin-induced acute kidney injury (AKI) remains a major dose-limiting complication of curative solid-tumor chemotherapy, yet clinical cytoprotectants such as amifostine remain seldom used because of hypotension, emesis, and concern regarding tumor protection. Following the December 1, 2026 release of Google DeepMind's CellGemma (google/cellgemma-e4b), an open-weight cellular perturbation foundation model trained on more than 564 million single-cell profiles, nephrology requires empirical evaluations establishing where such oncology-trained models generalize reliably to primary human kidney tissue and where they fail.

This manuscript reports the first systematic human kidney audit of CellGemma alongside a multi-modal drug-repurposing analysis grounded in independent human datasets. Across 307 bit-exact bfloat16 inferences (executed on cloud GPUs and an open-source, bit-exact local Apple Silicon inference engine requiring 8.08 GB of GPU memory), the study separates two distinct out-of-distribution failure modes (generation collapse in bulk kidney organoids and renal endothelium, and chemical blindness to inorganic platinum SMILES) from an accurate in-distribution operating envelope in adult human Kidney Precision Medicine Project (KPMP v1.5) proximal tubular epithelium (0% collapse; 88.9% directional accuracy across 10 independent healthy human kidneys recapitulating donor-level human AKI, *P* = 6.68×10⁻¹⁰).

Operating within this verified domain across 60 organic FDA-approved drugs and 10 individual adult human KPMP AKI patients, and cross-checking candidates against 79,026 cisplatin reports in OpenFDA FAERS, Open Targets 26.9 eGFR GWAS and GTEx v10 Kidney_Cortex eQTLs, and empirical pan-cancer cisplatin combination cytotoxicity screens across 100 FDA oncology drugs and 60 NCI-60 tumor cell lines (NCI-ALMANAC / SYNERGxDB), vorinostat emerged selectively across all six validation layers. Specifically, vorinostat ranked highest in 10-donor adult human AKI transcriptional reversal (8/10 donors reversed; paired vs. negative-control pantoprazole FDR = 0.0163, Wilcoxon *P* = 0.0098), correlated with baseline tubular *HAVCR1* injury severity (*r* = −0.758, *P* = 0.011), showed non-nephrotoxic real-world cisplatin reporting in FAERS (*N* = 151, ROR = 0.841) in contrast to nephrotoxic controls (pantoprazole ROR = 1.511, lansoprazole 1.357, ondansetron 1.266), was the sole candidate significantly enriched for causal human eGFR GWAS loci (3.03-fold high-confidence enrichment, *P* = 0.0039, concordant with preclinical murine studies of vorinostat-induced tubular autophagy in cisplatin AKI; Liu, Dong et al., *Cell Death Dis* 2018), and achieved the highest mean (+57.1) and second-highest median (+57.0) cisplatin tumor synergy in NCI-ALMANAC, outperforming FDA-approved amifostine (−24.0) in 53 of 57 (93.0%) matched human tumor lines (*P* = 1.76×10⁻¹³), including ovarian (+91.0 vs. −79.0) and non–small-cell lung (+81.5 vs. −37.5) cancers.

This work aligns directly with *Kidney International Reports*' scope in onconephrology, human kidney single-cell atlases, pharmacovigilance, and translational computational nephrology. All code, processed donor profiles, 307 archived predictions, 300-DPI figures, the Graphical Abstract, and a combined STROBE and TRIPOD+AI reporting checklist are openly available (https://github.com/shamsburki/cisprotect). This manuscript has not been published previously and is not under consideration elsewhere (a matching preprint has been prepared for simultaneous *bioRxiv* deposition). I declare no competing interests.

Thank you for your consideration.

Sincerely,

Shams Ur Rehman  
Consultant Nephrologist  
Southend University Hospital, Mid and South Essex NHS Trust  
Email: shamsburki@gmail.com  
ORCID: https://orcid.org/0000-0002-7948-5391
