# PROVENANCE — clean-eval protocol

Every number, licence, gate and claim in `docs/clean-eval-protocol.md` traces to a row here.
Access date **2026-12-21** (UTC) for every row unless stated.
`HOW`: **MEASURED** = fetched in this session and read the bytes; **VERIFIED-BY-DOCUMENT** = the
publisher's own page/card states it; **UNVERIFIED** = not confirmed live; **DERIVED** = arithmetic I
did from rows above (assumption stated in the value cell).

| # | number / claim | value | source URL | how | date accessed |
|---|---|---|---|---|---|
| 1 | scContam paper | "Auditing pretraining contamination in single-cell foundation model benchmarks", Sarwan Ali, submitted 2026-07-21, q-bio.GN | https://arxiv.org/abs/2607.20572 | MEASURED (arXiv CLI) | 2026-12-21 |
| 2 | scContam headline overlap | 80.4% PBMC-3k, 77.0% CELLxGENE human pancreatic islet, 0% AIDA v2, 0% Tahoe-100M (fingerprint p<0.05 vs Genecorpus-30M) | https://arxiv.org/abs/2607.20572 | MEASURED | 2026-12-21 |
| 3 | scContam reference corpus | Genecorpus-30M (Geneformer's corpus) — not CellGemma's corpus | https://arxiv.org/pdf/2607.20572 | MEASURED | 2026-12-21 |
| 4 | MIA-scFM dose-response | AUROC 0.494 → 0.690 → 0.881 across regularized / mildly / aggressively overfit; TPR at FPR rises monotonically | https://arxiv.org/abs/2607.20572 | MEASURED | 2026-12-21 |
| 5 | MIA blind spot (paper's own) | "production scFMs resist instance-level memorization"; chance-level AUROC expected even when test cells were seen | https://arxiv.org/pdf/2607.20572 | MEASURED | 2026-12-21 |
| 6 | Signal A defaults | K=2048 top genes; m=128 MinHash perms; b=16 bands × r=8 rows; B=1000 null draws/cell; seed 42 | https://raw.githubusercontent.com/sarwanpasha/scContam/main/constants.py | MEASURED | 2026-12-21 |
| 7 | audit thresholds | clean `-log10(p)<1.0`; contaminated `>=2.0`; n_min=5 cells/stratum; 500 permutation trials; mask ratio 0.15; K=8 mask realisations | same `constants.py` | MEASURED | 2026-12-21 |
| 8 | scContam code repo | `sarwanpasha/scContam`, MIT, created 2026-07-08, 1 star; `signal_a.py`, `audit_signal_a.py`, `mia.py`, `donor_matched.py`, `reproduce_all.sh` | https://github.com/sarwanpasha/scContam | MEASURED (GitHub API) | 2026-12-21 |
| 9 | CellGemma pretraining sources | "non-perturbation single-cell RNA-seq data from scBaseCount, HCA, and CellxGene … tasks such as cell type annotation" | https://huggingface.co/google/cellgemma-e4b/raw/main/README.md | MEASURED | 2026-12-21 |
| 10 | CellGemma fine-tuning list includes Tahoe-100M | **yes** — Tahoe-100M is one of 10 named perturbation fine-tuning datasets (with SciPlex 3, EmeraldBay, LINCS L1000, Norman CRISPRa, Nadig & Replogle, VCC, Parse 10M PBMC, Dong PBMC, TISCH2) | same README | MEASURED | 2026-12-21 |
| 11 | CellGemma size / context | 8B total with embeddings, **4.5B effective**, context 16K, sliding window 512, 20K gene-symbol tokens | same README (Info table) | MEASURED | 2026-12-21 |
| 12 | CellGemma HF state | `google/cellgemma-e4b`, gated **false**, private false, license `apache-2.0`, lastModified **2026-12-01** | https://huggingface.co/api/models/google/cellgemma-e4b | MEASURED | 2026-12-21 |
| 13 | AIDA v2 identity | Asian Immune Diversity Atlas, "AIDA Phase 1 Data Freeze v2"; collection DOI 10.1016/j.cell.2025.02.017; contact Shyam Prabhakar (GIS, A*STAR); consortia CZI Cell Science | https://api.cellxgene.cziscience.com/curation/v1/collections/ced320a1-29f3-47c1-a735-513c7084d508 | MEASURED | 2026-12-21 |
| 14 | AIDA v2 size | **1,265,624 cells**, **35,477 features**, mean_genes_per_cell 2011.134, CXR schema 7.1.0 | same API | MEASURED | 2026-12-21 |
| 15 | AIDA v2 H5AD asset | **14,244,656,399 bytes** (13.27 GiB) | `https://datasets.cellxgene.cziscience.com/f89a12c2-7a3b-415b-ab87-bbc550fe17f4.h5ad` | MEASURED (HEAD) | 2026-12-21 |
| 16 | AIDA access gate (CELLxGENE) | **none** — HEAD → HTTP 200, no auth, AmazonS3/CloudFront, accept-ranges | same URL | MEASURED | 2026-12-21 |
| 17 | AIDA donors / groups | 619 healthy donors + 6 controls, 7 population groups, 5 Asian countries | https://celltype.info/project/336 ; CELLxGENE collection description | VERIFIED-BY-DOCUMENT | 2026-12-21 |
| 18 | AIDA label cardinality | `author_cell_type` = **35 labels**; largest CD14+_Monocyte 202,124 cells (16.0% — computed 202124/1265624) | https://celltype.info/project/336 | MEASURED | 2026-12-21 |
| 19 | AIDA licence | "licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0)" (HCA project record) | https://explore.data.humancellatlas.org/projects/35d5b057-3daf-4ccd-8112-196194598893 | VERIFIED-BY-DOCUMENT | 2026-12-21 |
| 20 | AIDA licence *on the CELLxGENE asset* | curation API exposes no `license` field for this collection | same API as #13 | UNVERIFIED — confirm via rendered collection page or the h5ad's embedded metadata | 2026-12-21 |
| 21 | AIDA CAP portal gate | page chrome shows "Sign In / Join"; "Download Data" button target not probed (no account) | https://celltype.info/project/336 | UNVERIFIED | 2026-12-21 |
| 22 | AIDA v1 freeze (for contrast) | 1,058,909 cells, 35,240 features, H5AD 10,547,314,784 bytes | CELLxGENE API | MEASURED | 2026-12-21 |
| 23 | AIDA code repo | `prabhakarlab/AIDA_Phase1`, 11 stars, no licence declared | https://api.github.com/repos/prabhakarlab/AIDA_Phase1 | MEASURED | 2026-12-21 |
| 24 | Tahoe-100M repo state | `tahoebio/Tahoe-100M`, gated **false**, private false, license `cc0-1.0`, lastModified 2026-10-14, `usedStorage` **467,479,071,084 bytes** (~467 GB), size_categories `100M<n<1B` | https://huggingface.co/api/datasets/tahoebio/Tahoe-100M | MEASURED | 2026-12-21 |
| 25 | Tahoe-100M row counts | `expression_data` **95.6M** rows, `obs_metadata` **101M**, `pseudobulk_differential_expression` **4.09B**, `gene_metadata` 62.7k, `sample_metadata` 1.34k, `drug_metadata` 379, `cell_line_metadata` 1k | https://huggingface.co/datasets/tahoebio/Tahoe-100M | MEASURED (viewer) | 2026-12-21 |
| 26 | Tahoe-100M main columns | `genes` (list<int64> token ids, **first entry marker to ignore**), `expressions` (list<float32>, first entry `-2` CLS), `drug`, `sample`, `BARCODE_SUB_LIB_ID`, `cell_line_id`, `moa-fine`, `canonical_smiles`, `pubchem_cid`, `plate` | same page | MEASURED | 2026-12-21 |
| 27 | Tahoe-100M description | ">100 million transcriptomic profiles from 50 cancer cell lines exposed to 1,100 small-molecule perturbations", Mosaic platform (Vevo/Tahoe) | same page (dataset card) | VERIFIED-BY-DOCUMENT | 2026-12-21 |
| 28 | Tahoe-100M preprint | bioRxiv 10.1101/2025.02.20.639398, posted 2025-02-24 | https://www.biorxiv.org/content/10.1101/2025.02.20.639398v1 | VERIFIED-BY-DOCUMENT (search listing) | 2026-12-21 |
| 29 | Tahoe-100M streaming | `load_dataset("tahoebio/Tahoe-100M", streaming=True, split="train")` documented | same page | VERIFIED-BY-DOCUMENT | 2026-12-21 |
| 30 | Genecorpus-30M reachable | `ctheodoris/Genecorpus-30M`, gated false, license `apache-2.0`, `usedStorage` **130,154,073,101 bytes** (~130 GB) | https://huggingface.co/api/datasets/ctheodoris/Genecorpus-30M | MEASURED | 2026-12-21 |
| 31 | Kaggle GPU quota | "free access to NVIDIA TESLA P100 GPUs … quota limit per week of GPU. The quota resets weekly and is **30 hours** or sometimes higher" | https://www.kaggle.com/docs/efficient-gpu-usage | VERIFIED-BY-DOCUMENT | 2026-12-21 |
| 32 | Kaggle P100 retirement claim (conflicting) | third-party blog claims P100 retired 2026-09-15 | https://fastero.com/blog/kaggle-gpu | UNVERIFIED — conflicts with #31; settle by opening a session and reading the accelerator list | 2026-12-21 |
| 33 | Kaggle 12 h/session, 30 GB RAM, ~20 GB saved output | operator-stated | — (not found on the Kaggle docs page I read) | UNVERIFIED | 2026-12-21 |
| 34 | CELLxGENE collection count | **415** collections total; **13** created on/after 2026-12-02 | https://api.cellxgene.cziscience.com/curation/v1/collections | MEASURED | 2026-12-21 |
| 35 | Post-release collection dates | of the 13: Parkinson's 2026-12-07; HCA kidney 2026-11-30; Sci Immunol 2026-10-16; others 2021-2024 | same API + per-collection `published_at` | MEASURED | 2026-12-21 |
| 36 | Parkinson's atlas paper | "A multi-regional single-cell transcriptomic atlas of Parkinson's disease", *Nature Genetics*, DOI 10.1038/s41588-026-02834-1, published 2026-12-07; 97 donors, 5 brain regions, >2 million nuclei, 64 cell subtypes | https://www.nature.com/articles/s41588-026-02834-1 | VERIFIED-BY-DOCUMENT (search listing) | 2026-12-21 |
| 37 | Parkinson's eval dataset | "Parkinson's disease v2": **2,092,520 cells**, **17,266 features**, `cell_type` **27 labels**, schema 7.1.0, H5AD **30,649,220,806 bytes** | CELLxGENE curation API | MEASURED | 2026-12-21 |
| 38 | Earlier preprint for #36 | none surfaced in one search | — | UNVERIFIED — settle with a bioRxiv/GEO check for DOI 10.1038/s41588-026-02834-1 | 2026-12-21 |
| 39 | scFMBench harness | `ShellyCoder/scFMBench`, MIT, created 2026-03-03, pushed 2026-03-12, 2 stars; zero-shot tasks: cell clustering, cell annotation, drug response, batch integration, gene function, gene regulation | https://github.com/ShellyCoder/scFMBench | MEASURED (GitHub API) | 2026-12-21 |
| 40 | Arc cell-eval | `ArcInstitute/cell-eval`, MIT, 173 stars, "evaluating perturbation prediction models" | https://api.github.com/repos/ArcInstitute/cell-eval | MEASURED | 2026-12-21 |
| 41 | PertEval | `aaronwtr/PertEval`, 42 stars, perturbation effect prediction eval suite; PertEval-scFM at NeurIPS 2024 | https://api.github.com/search/repositories?q=PertEval ; https://neurips.cc/virtual/2024/102821 | MEASURED | 2026-12-21 |
| 42 | CellSimBench | **not found** — GitHub search `cellsimbench OR cellsim` returned no matching repo (183 unrelated hits) | https://api.github.com/search/repositories?q=cellsimbench+OR+cellsim | UNVERIFIED — confirm via paper DOI or repo URL | 2026-12-21 |
| 43 | scBench | arXiv 2602.09063, "Evaluating AI Agents on Single-Cell RNA-seq Analysis" — agents, not scFM embeddings | https://arxiv.org/html/2602.09063v1 | VERIFIED-BY-DOCUMENT (search listing) | 2026-12-21 |
| 44 | PerturBench | arXiv 2408.10609 — perturbation model benchmark | https://arxiv.org/html/2408.10609v1 | VERIFIED-BY-DOCUMENT (search listing) | 2026-12-21 |
| 45 | Per-cell forward-pass cost | ~9 TFLOP/cell = 2 × 4.5e9 effective params × 1,000 tokens | DERIVED from #11 | DERIVED (assumes 1,000-token cell, fp16/bf16) | 2026-12-21 |
| 46 | 30,000-cell embedding pass | P100 ≈ 0.53 cells/s → **~16 h**; 2×T4 ≈ 3.5 cells/s → **~2.4 h**; +20% for tokenising → ~19 h / ~3 h | DERIVED from #45 (assumes 25% of footnote peak: P100 ~19 TFLOP/s fp16, 2×T4 ~130 TFLOP/s tensor fp16) | DERIVED — estimate, time 1,000 cells before committing | 2026-12-21 |
| 47 | Embedding write size | 30,000 × ~4096 dims × 2 bytes ≈ 250 MB; total saved output < 1 GB vs ~20 GB cap | DERIVED (hidden size not read from the config — d assumed 4096) | DERIVED | 2026-12-21 |
