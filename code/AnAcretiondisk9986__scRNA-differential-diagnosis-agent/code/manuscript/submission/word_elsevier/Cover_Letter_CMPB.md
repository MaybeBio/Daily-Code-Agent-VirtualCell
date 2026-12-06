November 30, 2026

Editor-in-Chief  
*Computer Methods and Programs in Biomedicine* (Elsevier)

**Manuscript Title:** A Deterministic Cluster-Level Abstention Layer for LLM-Based Single-Cell RNA-seq Annotation

Dear Editor-in-Chief,

I am pleased to submit my original research manuscript, *"A Deterministic Cluster-Level Abstention Layer for LLM-Based Single-Cell RNA-seq Annotation"*, for consideration as a Full-Length Original Research Article in *Computer Methods and Programs in Biomedicine*.

Large language models (LLMs) are increasingly deployed for reference-free cell-type annotation in single-cell RNA sequencing (scRNA-seq), yet even when prompts permit abstention or advisory agents receive explicit lineage-conflict alerts, both fast and flagship LLMs frequently override deterministic warnings to assign confident single-cell labels to heterotypic doublets and artifacts. Crucially, this work does **not** claim to replace or outperform droplet-level doublet detectors (`scDblFinder`, `Scrublet`, `scds`) or ambient-RNA decontamination tools. Rather, we design, audit, and release a deterministic, database-mined **cluster-level abstention layer** (`scddx-guardrail`, zero external Python dependencies) that enforces pre-LLM Stage-1 abstention prior to sandboxed Stage-2 LLM subtyping, and transparently quantifies its gains, failure boundaries, and real-world manual-review burden.

This submission offers five methodological and software contributions directly aligned with the scope of *Computer Methods and Programs in Biomedicine*:

1. **Fixed-Output Counterfactual Attribution of Hard Gating:** Across 91 globally blinded clusters (Blood, Pancreas, and held-out Liver frozen-rule transfer; 6 LLM backbones; 42 method configurations; 1,986 live LLM calls with 0/331 API/JSON errors per model + 198 deterministic Stage-1 short-circuits), freezing each model's Arm 3 outputs on the 58 passing clusters isolates pure hard-gate shifts of **+0.044 to +0.137** in three override-prone models (`DeepSeek V4.1 Flash`, `Claude Haiku 5.5`, `Claude Opus 5.5`) versus **-0.011** in three zero-override models (`GLM 5.3 Flash`, `GPT-6.2 Sol`, `GPT-6.2 Astra`), with 54-comparison BH-FDR-significant Arm 3-to-4 gains in 2/6 models, 78.3%–93.3% valid exact subtype match, 2/60 (3.3%) valid false abstentions, 32.7%–39.1% lower amortized latency, and 37.0%–43.9% fewer tokens.
2. **Controlled Fixed-Annotator Upstream Gate Swaps:** Holding downstream annotators strictly fixed eliminates annotator-strength confounding. On the 91-cluster benchmark, holding Stage-2 (Arm 3) fixed, Stage-1 gating (0.945 mean composite concordance) matches `scDblFinder(C, 0.50)` (0.950) and outperforms `scDblFinder(C, 0.30)` (0.913) and adaptive `3-MAD QC + scDblFinder(0.30)` (0.891) via fewer valid false abstentions; holding Passive (Arm 1) fixed, Stage 1 improves mean concordance to 0.915 versus 0.871 (`scDblFinder 0.50`) and 0.710 (ungated) by intercepting 9/9 noise/artifact controls.
3. **Real Wet-Lab PBMC Review-Cost Audit with Independent Cluster QC:** Across all 30 routine unsupervised Seurat `res = 0.80` clusters from 28,814 wet-lab PBMCs (`GSE96583` Demuxlet and `GSE108313` Cell Hashing; zero retuning), Stage 1 catches 3/3 (95% CI 29.2%–100%) >=50% doublet clusters (+0 over `scDblFinder 0.30`) and 0/4 moderate 25%–50% doublet clusters, expanding manual review from 5/30 (`scDblFinder 0.30`) and 6/30 (`3-MAD QC + 0.30`) to 13/30 (+2 HTO-negative, high-UMI non-PBMC HEK293T spike-in clusters with normal 2.3% MT and 20k–24k UMIs missed by 3-MAD QC and `scDblFinder`, +2 mixed clusters including low-complexity `GSE96583:C12` [71 median genes], +2 intermediate 15%–24% doublet clusters, and +2 singlet-dominated false alerts; 11/28 [39.3%] in PBMC-only sensitivity excluding non-PBMC spike-ins).
4. **Unintegrated Single-Donor Solid-Organ Specificity Audit:** Across all 10 individual donors without batch integration (141 clusters), frozen Stage 1 maintains 53/54 (98.1%) within-donor doublet recall and 10/10 noise recall, while transparently reporting solid-organ valid-cluster specificity of **50/69 (72.5%: Pancreas 22/33 [66.7%], Liver 28/36 [77.8%])** due to compositional skew and ambient RNA.
5. **Reproducible Zero-Dependency CLI (`scddx-guardrail` v2.4.1):** Pure Python 3 standard-library CLI (`tools/run_guardrail_standalone.py` v2.4.1 over frozen `tools/bio_tools.py` v2.2.1; 184.9 ms/cluster mean screening, 2.97 MB peak heap) introducing `--features` for strict three-way missing-gene attribution (`NOT_IN_DATASET_GENOME`, `UNEXPORTED_IN_CSV_TABLE`, `ABSENT`/`MEASURED_ZERO`), bundled minimal Seurat/Scanpy 4-cluster examples, and 5/5 automated verification tests confirming 91/91 bit-for-bit parity.

**CMPB Format Compliance & Editable Source Files:** The manuscript strictly adheres to CMPB editorial guidelines, containing a **Structured Abstract of 242 words** (<= 250-word guideline), a **Main Body of 3,387 words** (Sections 1–5, <= 3,500-word guideline), 3 Main Tables, 4 Main Figures plus a Graphical Abstract, 5 Highlights (all <= 85 characters), 12 Supplementary Tables (Tables S1A–S12), 6 Supplementary Figures (Figures S1–S6), and 30 references. Both fully editable Elsevier `elsarticle` LaTeX source files (`manuscript_elsarticle.tex`, `supplementary_elsarticle.tex`, `references.bib`) and synchronized Microsoft Word (`.docx`) submission files are prepared and verified for exact content parity.

**Originality, Preprint Disclosure, Ethics, and Data Availability:** I confirm that this manuscript is original, has not been published in any peer-reviewed journal, and is not under consideration elsewhere. *(Preprint disclosure note: a preprint of this work is publicly available on Zenodo at https://doi.org/10.5281/zenodo.24706994; it carries the same results, including the corrected 20/22 cluster-aware doublet detection reported in this manuscript.)* The manuscript is submitted under the subscription (non-APC) publication track. This study exclusively analyzes de-identified, publicly available human scRNA-seq cohorts (10x Genomics PBMC 3k, NCBI GEO `GSE84133`, EMBL-EBI `E-HCAD-9`, NCBI GEO `GSE96583`, NCBI GEO `GSE108313`), requiring no new institutional review board approval. The author declares no competing financial or personal interests. All source code, package metadata, standalone CLI v2.4.1, Seurat/Scanpy examples, automated tests, raw LLM audit traces, and SHA-256 provenance manifests are openly archived under the MIT License at https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent (archived release `https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent/tree/v2.4.5`).

**Suggested Reviewer Expertise Areas (no conflicts of interest):**
* Single-cell transcriptomics cell-type annotation software and automated benchmarking
* Statistical doublet detection and single-cell quality control methodology
* Deterministic safety guardrails and LLM abstention in biomedical informatics

Thank you for your time and consideration. I look forward to your editorial evaluation.

Sincerely,

**Yingkun Huang**  
Wenzhou Medical University, Wenzhou, China  
Email: HuangYingkun0822@wmu.edu.cn
