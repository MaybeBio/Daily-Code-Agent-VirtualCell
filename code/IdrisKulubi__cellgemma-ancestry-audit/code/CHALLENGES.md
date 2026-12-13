# Engineering & Research Challenges Log

A running record of every technical, statistical, and data-engineering obstacle encountered during `cellgemma-ancestry-audit`, how each was diagnosed and solved, and the reusable lesson learned.

Newest entries are added at the bottom of each phase (or in new phases as we progress). Unlike `LOG.md` (which tracks chronological session progress), this file is organized as a troubleshooting & design playbook.

---

## Phase 0 — Model-Card Alignment & Gate 0 Reproduction

### C01 — Unverified architectural constants in early plans
- **Challenge:** Early design drafts assumed CellGemma's Stage 2 `ExpressionDecoder` had hidden dimensions `[256, 128]` or `[512, 256]`.
- **Root cause:** Those numbers came from prose speculation rather than the shipped model artifacts.
- **Fix:** Inspected `decoders/<name>/config.json` directly from Hugging Face (`google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`). Every shipped decoder actually uses `input_dim = 12` and `hidden_dims = [32, 32, 32]`. Updated `decoder.build_decoder()` to read architecture strictly from `config.json`.
- **Lesson learned:** Never trust architectural constants from prose—always verify against `config.json` and pin the exact Hub commit SHA. The `[32, 32, 32]` size also turned out to be great news: Arm C decoder retraining runs in seconds on CPU.

### C02 — Four silent prompt & decoder mismatches against the model card
- **Challenge:** CellGemma is non-conversational and will silently generate plausible-looking output even from malformed prompts (the exact cause of four retractions in an independent CellGemma re-measurement). Our initial scaffold had four subtle mismatches:
  1. `Mean Global prediction:` ranked the prior by `|shift|` instead of `top_genes(max(0, control + mean_delta))`.
  2. Prompts lacked blank lines between sections and the trailing `"Target: "` line.
  3. The decoder's second input (named `control_expression` in the card) is actually the **mean-shift baseline**, not raw control expression.
  4. Arm B's prior swap changes *both* the Stage 1 prompt (`Mean Global prediction:`) and the Stage 2 baseline, meaning Arm B cannot reuse Arm A's cached Stage 1 generations.
- **Fix:** Rewrote `prompts.py` and `decoder.py` verbatim against the model card, updated `PREREGISTRATION.md` with the Arm B prompt-coupling note, and built `scripts/00_verify_reproduction.py` to enforce byte-for-byte identity against a verbatim `CardReference` copy plus `prompts.validate_prompt()` on every prompt.
- **Lesson learned:** Build an automated byte-identity reproduction gate before running a single real experiment, and verify that empty Stage 1 outputs reconstruct the baseline exactly (making prior-only arms `A0`/`B0` mathematically exact).

### C03 — PyTorch CPU wheel index missing `safetensors`
- **Challenge:** `pip install torch safetensors --index-url <pytorch-cpu>` failed because the PyTorch CPU wheel index does not host `safetensors`.
- **Fix:** Installed `torch` from the PyTorch CPU index and `safetensors` from standard PyPI in separate commands.
- **Lesson learned:** Keep custom `--index-url` installs isolated to PyTorch packages, or use `--extra-index-url`.

### C04 — High Stage 1 sampling variance (`temperature = 0.7`)
- **Challenge:** In the Gate 0 GPU `generate` run on Kaggle `GPU T4 x2`, `myc_knockdown_k562` output length varied **3.3×** across 5 random seeds (`283` to `941` genes) with visible top-rank reordering. Meanwhile, `panobinostat_tahoe` hit the `8,192`-token cap at exactly `4,096` signed genes (`~2` tokens per `+GENE`/`-GENE`).
- **Fix:** Locked `N_SAMPLES_PER_PROMPT = 5` and `metrics.rank_stability()` (mean pairwise top-50 Jaccard across samples) into `config.py` and `02_generate_stage1.py`.
- **Lesson learned:** A single Stage 1 generation is one stochastic draw, not a deterministic prediction. Without multi-sample caching and rank-stability reporting, sampling noise is indistinguishable from a calibration effect.

---

## Phase 1 — Cohort Sourcing, Platform Matching & Downloads

### C05 — Sequencing-platform and donor-count confounds across public cohorts
- **Challenge:** Several initially proposed cohorts violated the preregistered confound and power rules (`PREREGISTRATION.md` Section 8: same sequencing platform, ≥ 20 donors per condition):
  - **Parse 10M** uses **Parse Evercode** (split-pool + Ultima), not 10x Chromium.
  - **South Africa FRESH** uses **Seq-Well** and has only 4 participants.
  - **Ethiopia HIV/Leishmania** (CZ CELLxGENE) has only **2 donors per group**.
- **Fix:** Selected a strictly platform-matched **10x Genomics Chromium 3'** primary triad: **Burkina Faso Malaria PBMCs** (`GSE273781` + `GSE273785`, 126 donors), **OneK1K European PBMCs** (CZ CELLxGENE `dde06e0f-ab3b-46be-96a2-a8082383c4a1`, 981 donors, for Work Package 1 baseline comparison), and **Dong PBMC Cytokine Screen** (Dryad `10.5061/dryad.4xgxd25g1`, CellGemma `dong` decoder, 10x Chromium, for Work Package 2). Moved all mismatched/underpowered cohorts to explicitly labelled `exploratory` status in `config.py` and `PREREGISTRATION.md`.
- **Lesson learned:** Audit sequencing chemistry and donor counts *before* downloading gigabytes of data. Comparing 10x Chromium against Parse Evercode would have confounded ancestry with assay normalization.

### C06 — Fragile multi-gigabyte downloads, API auth blocks, and HF Xet timeouts
- **Challenge:** Three download issues hit in sequence:
  1. `scripts/download_cohorts.py` originally imported `httpx` (missing from `.venv`) and lacked resume support, causing a transient socket timeout at **68% (3.02 / 4.43 GB)** on OneK1K.
  2. Dryad API v2 returned `HTTP 401: Unauthorized` for scripted file downloads of Dong's `Integrated_raw.h5ad`.
  3. Hugging Face's new `hf-xet` CAS client (`cas-server.xethub.hf.co`) timed out when fetching `decoders/dong/model.safetensors`.
- **Fix:**
  1. Rewrote `scripts/download_cohorts.py` using Python stdlib `urllib.request` (zero external HTTP dependencies) with HTTP `Range: bytes=<offset>-` resume, automatic exponential retries, and streaming 1 MB-chunk SHA-256 verification (resumed OneK1K seamlessly from 3.02 GB).
  2. Downloaded only `Integrated_raw.h5ad` (1.1 GB instead of the 5.28 GB archive) directly via the Dryad browser dropdown.
  3. Set `HF_HUB_DISABLE_XET=1` (locally and in `notebooks/wp2_kaggle_stage1.ipynb`) to force standard HTTPS downloads—`dong` decoder downloaded in 13 seconds.
- **Lesson learned:** Large scientific downloaders should always use stdlib HTTP with `Range` resume and streaming checksums; never call `.read_bytes()` on multi-GB files for hashing.

---

## Phase 2 — Data Engineering & Million-Cell Scaling (Work Package 1)

### C07 — Two-batch pool renumbering in Burkina Faso GEO tarballs
- **Challenge:** Both `GSE273781_RAW.tar` (Batch 1, 16 pools) and `GSE273785_RAW.tar` (Batch 2, 15 pools) named their pools `Pool001`–`Pool016`, whereas the Zenodo metadata tables (`Harmony_0.8_40Dims_common_cluster_assignments_Filtered_0.7.csv` and `results_Final_all_Pools_Assignment.txt`) numbered them `Pool001`–`Pool032`.
- **Fix:** Instead of assuming a hardcoded `+16` offset, `scripts/build_burkina_h5ad.py` matched every GEO tarball pool against all Zenodo pools by **exact barcode-set overlap** (requiring > 90% overlap and asserting uniqueness). Every single one of the **64,922 QC-filtered cells across all 31 pools and 126 donors matched 100.00%**.
- **Lesson learned:** Never hardcode batch/pool index offsets when demultiplexing scRNA-seq archives—verify pool identity mathematically by barcode overlap.

### C08 — Memory & speed bottlenecks on 1.25M-cell OneK1K `.h5ad`
- **Challenge:** Calling `.toarray()` on OneK1K (`1,248,980 cells × 35,528 genes`) would allocate ~360 GB of RAM and immediately OOM. Even after switching to 50,000-row backed sparse chunks, accumulating pseudobulk sums with `np.add.at` was ~30× too slow across 1.25M cells.
- **Fix:** Upgraded `scripts/01_baseline_audit.py` to open `.h5ad` files in `backed="r"` mode, stream 50,000-row sparse CSR chunks, and aggregate each chunk via a **sparse indicator matrix multiply (`ind @ sub`)** rather than `np.add.at`. This ran across all **1.31 million cells** on a laptop CPU with < 2 GB RAM.
- **Lesson learned:** For million-cell pseudobulking in Python, `scipy.sparse` indicator-matrix multiplication (`(n_groups, n_cells) @ (n_cells, n_genes)`) is orders of magnitude faster than `np.add.at` and keeps memory tiny.

### C09 — Cell Ontology regex precedence trap (`CD14-low, CD16-positive monocyte`)
- **Challenge:** OneK1K's Cell Ontology column labels non-classical monocytes as `"CD14-low, CD16-positive monocyte"`. Because our initial regex list checked `CD14_Mono` before `CD16_Mono`, those cells would have been misclassified as `CD14_Mono`.
- **Fix:** Reordered `_LINEAGE_PATTERNS` in `src/cellgemma_audit/baseline.py` to match `CD16_Mono` before `CD14_Mono`, added `gdT` as an explicit canonical lineage, and passed `--western-celltype-col predicted.celltype.l2` so both Burkina Faso and OneK1K used matching Azimuth Level 2 annotations.
- **Lesson learned:** Always inspect `.obs[cell_type].value_counts()` on every new cohort before applying regex harmonization, and check more specific/composite ontology strings first.

---

## Phase 3 — Work Package 2 Setup & Donor Metadata Extraction

### C10 — Extracting 126-donor `Infection`/`Ethnicity` from a 1 GB Seurat `.RDS` on Windows without R or MSVC
- **Challenge:** Donor-level `Infection` (`Inf` vs `NI`) and `Ethnicity` (`Fulani` vs `Mossi`) were absent from the GEO series matrices and Zenodo CSVs, residing inside the authors' 1.01 GB `MoFu_unfiltered.RDS` Seurat object. Pure-Python `rdata` stalled trying to parse the 4.54 GB decompressed `@assays` sparse count matrix first, and `rds2py` (C++ backend) failed to build because Windows lacked `nmake`/MSVC.
- **Fix:** Streamed the gzipped R XDR binary to find the exact byte offset of the `meta.data` slot (`4,541,870,794`—sitting in the final 96 MB of the 4.64 GB stream), sliced out only that 96 MB tail, and parsed the 20-column `VECSXP` `data.frame` directly in pure Python in **16 seconds**. Recovered all **126 unique donors** (`87 Inf`, `39 NI`; `58 Fulani`, `68 Mossi`) with zero conflicts.
- **Lesson learned:** When you only need `@meta.data` from a multi-GB Seurat `.RDS` file and don't have R/MSVC available, scanning past the `@assays` block in the gzipped XDR stream avoids decompressing/parsing billions of count entries.

### C11 — Cross-sectional vs. paired perturbation design & Kaggle GPU compute budget
- **Challenge:** Unlike ex vivo Perturb-seq or Dong cytokines (same donor before/after), Burkina Faso `NI` (39 children) and `Inf` (87 children) are distinct individuals. Additionally, running `N = 5` Stage 1 generations across all 302 `(NI donor, cell_type)` runs × 2 priors (`3,020` autoregressive generations) would exceed a single 12-hour free Kaggle `GPU T4 x2` session.
- **Fix:**
  - Evaluated **prior-only arms `A0` vs. `B0`** across all **302 runs** on CPU (`F002`), splitting `NI` and `Inf` donors separately into 5 strictly leak-free donor-grouped folds (`μ_African_train` from train donors only; held-out test `Inf` consensus target from test `Inf` donors only).
  - Sized `results/stage1_cache/prompts.parquet` cleanly to **98 validated prompts** (40 `CD14_Mono`, 40 `CD4_T`, and 18 Western `dong` cytokine prompts for `H4`) and added per-prompt checkpointing (`--resume`) to `scripts/02_generate_stage1.py` and `notebooks/wp2_kaggle_stage1.ipynb`.
- **Lesson learned:** Always separate fast CPU-only baselines (run on 100% of data) from GPU-bound autoregressive generation (stratified to highest-signal + control lineages with incremental checkpointing and `--resume`).

---

## Template for New Entries

```markdown
### C00 — Short title
- **Challenge:** What broke or blocked progress.
- **Root cause:** Why it happened.
- **Fix:** Exact code, config, or workflow change that resolved it.
- **Lesson learned:** The reusable takeaway for future projects or readers.
```
