# Nature Portfolio Life Sciences Reporting Summary (Pre-Filled Submission Notes)

**Manuscript Title:** Failure modes of virtual cell models in human organ toxicity prediction
**Corresponding Author:** Shams Ur Rehman, MBBS (Southend University Hospital, Mid and South Essex NHS Trust, UK)

---

## Statistical Design and Reproducibility
- **Sample sizes:** No statistical pre-estimation was required; exhaustive cohorts were extracted from public FDA regulatory repositories.
  - Operating-envelope atlas: `n = 19` primary adult human cell lineages across `6` organs x `12` mechanistic probes = `228` deterministic `bfloat16` inferences.
  - Clinical toxicity screen: `n = 891` unique FDA-regulated organic small molecules (100-1,000 Da, zero heavy metals, `1,265` Bemis-Murcko scaffolds across master catalog of `2,055` organic drugs) yielding `1,830` drug-organ evaluations: Liver DILI (`n = 485`: `215` positive, `270` negative), Heart DICT (`n = 564`: `337` positive [`179` Structural, `95` Arrhythmia], `227` negative), Kidney Nephrotoxicity (`n = 233`: `45` positive, `188` negative), Bone Marrow Hematotoxicity (`n = 260`: `72` positive, `188` negative), and Brain Neurotoxicity (`n = 288`: `100` positive, `188` negative).
  - Drug-name blinding ablation: `n = 120` paired Liver (`60`) and Heart (`60`) drugs, equally stratified across toxicity and Tahoe-100M inclusion.
- **Data exclusions:** Non-organic, heavy-metal-containing, or out-of-range molecular weight compounds (`< 100 Da` or `> 1,000 Da`; `102/2,157` drugs) were excluded a priori to ensure uniform small-molecule organic QSAR and SMILES benchmarking. Zero virtual cell outputs were excluded from primary endpoint evaluation (collapsed runs were retained and explicitly audited).
- **Replication and determinism:** All 2,178 inferences used greedy deterministic decoding (`temperature = 0.0`, exact `bfloat16`, fixed random seed `42` for cross-validation, trees, and bootstraps).
- **Randomization / Cross-validation:** Five-fold Stratified Group K-Fold cross-validation grouped strictly by Bemis-Murcko chemical scaffold; meta-stackers were fitted strictly via nested three-fold inner scaffold cross-validation inside each training fold.
- **Statistical tests:** All tests were two-sided (Sun-Xu fast DeLong test for correlated AUROC comparisons; Mann-Whitney U test for non-parametric group comparisons; Spearman rank correlation; 1,000-resample stratified bootstrap 95% confidence intervals).

## Software and Code
- **Foundation model:** `google/cellgemma-e4b` (exact `bfloat16`, Apache 2.0 open weights, released Dec 1, 2026).
- **Compute environments:** NVIDIA L4 GPU (`23 GB` VRAM, PyTorch `2.14.1+cu130`, Transformers `5.24.0`, SDPA) and Apple M1 Pro (`16 GB` unified memory, MLX exact `bfloat16` engine).
- **Analysis packages:** Python `3.12`, RDKit `2026.09.3`, scikit-learn, XGBoost `3.4.1`, SciPy, pandas, NumPy, Matplotlib, cellxgene-census, openpyxl.
- **Public repository:** https://github.com/shamsburki/organtox-nam (MIT license; contains all scripts, harmonized ground-truth tables, raw exact `bfloat16` predictions, Source Data, and Supplementary Tables).

## Data Sources (100% Public)
- CZ CELLxGENE Census (`2025-11-08` release) and KPMP scRNA-seq (`dea717d4`) / snRNA-seq (`a12ccb9b`).
- FDA NCTR DILIrank 2.0 (`1,336` drugs) and FDA NCTR DICTrank (`1,318` drugs).
- ChEMBL v34 (`drug_warning`, `2,304` records) and OpenFDA Drug Labeling API.
- Open Targets Platform (`v26.9`) germline genetic associations.
- Tahoe-100M (`drug_metadata.parquet`, `352` unique parent InChIKey-14s).

## Ethics, Competing Interests, and Funding
- **Human/Animal Ethics:** Secondary computational analysis of de-identified, publicly available human single-cell reference atlases and FDA drug labeling databases; no new human subjects or animal experiments were conducted.
- **Competing Interests:** None declared.
- **Funding:** None.
