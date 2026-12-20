# Evaluating interpretability methods through activation steering in single-cell foundation models

CS294 final project — implementation and results. Everything below was produced by the code in this
repository; numbers come from `results/report/` (regenerate with `scripts/08_report.py`).

## 1. Question and answer in brief

**Question.** Do features that *look* biologically interpretable (SAE / ICA / PCA features associated with
T-cell activation) also give effective and selective *control* over a single-cell foundation model, compared
with a simple difference-of-means direction?

**Answer (scGPT, CD4 T-cell activation, held-out donors).**

1. **Supervised directions win.** A difference-of-means direction scores highest at layers 1, 3 and 9
   (composite 0.57–0.68) and is within 0.04 of the best method at layers 5, 7 and 11, where the leader is a
   top-10 PCA or ICA combination — itself a supervised, label-weighted reconstruction of the same direction
   (cosine 0.91–0.98 at layers 5–11). No *single* unsupervised feature from a token-level dictionary beats difference-of-means
   at any layer; the closest is ICA top-1 at layer 11 (0.56 vs 0.57).
2. **Association is necessary but far from sufficient for control.** Dozens of PCA/ICA/SAE features separate
   resting from activated cells with AUROC > 0.99, yet their steering effectiveness ranges from 0 to 0.46
   (median ≈ 0.1). Gene-set enrichment ("looks interpretable") does not predict steering effect for SAE or
   ICA features.
3. **Single SAE features are the weakest and least reproducible steering handles** for this global state
   change (composite 0.11–0.30; top feature differs across seeds, mean pairwise cosine 0.24–0.55). Combining
   ten features or clamping them SAE-style recovers part of the gap (≤ 0.51) but not all of it. The same holds for
   BatchTopK, L1, JumpReLU and Gated SAEs (best SAE result of any architecture 0.52 vs 0.61–0.68).
4. **SAEs do better where the target is a specific program rather than a whole-cell state**: for the
   interferon response in PBMCs, SAE top-10 matches difference-of-means at layers 1–9, and when steering
   individual program-linked features SAE features produce the strongest on-target program responses.
5. **Granularity matters more than the decomposition method.** Dictionaries fit on per-cell mean activations
   give PCA/ICA top-1 features that match or beat difference-of-means (0.65–0.68 vs 0.61); the same methods
   on gene-token activations do not.
6. **Non-circular validation holds for the good directions**: steering reproduces co-programs that were never
   used for selection (glycolysis, mTORC1, MYC, E2F/G2M) and correlates with logFC from independent labs
   (Spearman ≈ 0.3). Fixed directions and strengths transfer zero-shot to 106 unseen donors at the matching
   5-day timepoint (E = 0.46–0.51); for 16-h stimulation the direction transfers but the dose overshoots.
   Against CRISPR Perturb-seq, the change induced by diff-of-means steering resembles over-expression of
   positive rather than negative regulators of cytokine production (ρ ≈ 0.2–0.3 on two datasets), while the
   logistic-probe direction does the opposite (ρ ≈ −0.6); the test supports this sign pattern, not
   significance levels, and SAE directions pass it on one dataset only.
7. **Multiome annotation names features but does not rank methods**: activation features track AP-1 motif
   accessibility, but random directions pass the same statistical tests.
8. **Other models (Geneformer, TranscriptFormer, UCE)**, each taken through every analysis family (§1b
   audit). Diff-of-means is the strongest additive direction on every model where additive steering works
   (TranscriptFormer, UCE), on both T-cell datasets and for the interferon response across PBMC cell types;
   its directions transfer zero-shot to unseen donors at the matching timepoint. SAE top-10 combinations
   and clamping come close to it on the four-donor data (and beat it at a few layers) but fall behind on
   the 106-donor data, for all five SAE architectures. Geneformer is the exception: additive steering
   barely works there (E ≤ 0.22), while clamping 10 SAE features steers T-cell activation at every layer
   (≈ 0.5), transfers and replicates on 106 donors — but not for the interferon response. With each model's
   own head as an expression readout, steering on TranscriptFormer and UCE is valid at the expression level
   and passes the CRISPR check. Two findings held on all four models at every layer tested: feature–state
   association predicts steering only moderately, with near-perfectly associated features spanning almost
   the full range of effect, and gene-set enrichment does not predict steering.
9. **Atlas-trained dictionaries (scBaseCount) do not help**, at any scale up to the full human release
   (14,771 experiments, 92 M cells streamed through scGPT): features learned on the atlas still associate
   perfectly with activation but steer worse than, or at best as well as, in-distribution ones, and stay
   below diff-of-means. Wider SAEs (up to 16,384 latents) reconstruct T-cell activations better yet steer
   worse.
10. **Replication with 106 donors.** Rerunning scGPT from scratch on Soskic 2022 (63 / 21 / 22 donors)
    reproduces the headline — diff-of-means and PCA top-10 lead (0.57–0.66), SAE top-10 0.34–0.46, single
    SAE features 0.07–0.21 — with donor-level bootstrap intervals of about ±0.01.

Caveats that limit these claims are in §7; the most important are that the deeper analyses rest on a
four-donor dataset (the headline is replicated on 106 donors), a 5-day
activation contrast that is nearly linearly separable, and metric choices that were revised twice during
development (disclosed in §3.5).

## 1b. Proposal coverage
Each element of the proposal and of the reviewer's feedback, and where it is implemented.

| Proposal element | Status | Where |
|---|---|---|
| Pretrained single-cell foundation models "potentially including scGPT, UCE, or TranscriptFormer" | scGPT, UCE and TranscriptFormer all run, plus Geneformer | §3.1, §5.1, §5.8, §5.10, §5.10b, §5.16 |
| Gene-expression data "from large atlases such as scBaseCount" | Full human scBaseCount release streamed through scGPT (14,771 experiments, 92 M cells), plus 244k and 1M subsamples | §5.9 |
| Intermediate activations from a frozen model; SAE, ICA and PCA features | Residual-stream activations at 4–6 layers per model; PCA-128, ICA-128, and five SAE architectures (TopK, BatchTopK, L1, JumpReLU, Gated) × 5 seeds on all four models; wider SAEs on scGPT | §3.2, §5.9, §5.19 |
| Features associated with biological programs "such as T-cell activation or NF-κB signaling" | 29 a-priori programs (incl. TNF-α / NF-κB); feature–program links and program-linked steering on all four models | §3.3, §5.5, §5.16 |
| Paired RNA / ATAC data "such as 10x Genomics Multiome" to annotate features | Katko T-cell activation multiome and the 10x Genomics PBMC multiome, both on all four models | §5.6, §5.18 |
| "Available ChIP-seq reference data" to annotate features and link them to regulatory programs | ChIP-Atlas target sets for 19 factors (all four models), CollecTRI regulons, JASPAR motif accessibility | §5.6, §5.18 |
| Steering naive T-cell representations toward activated states | Additive, clamped and projection-clamped steering; naive cells analysed separately | §3.4, §5.1, §5.15, §5.17 |
| Difference-of-means direction as baseline | In every analysis, plus probe and random-direction controls | §5.1 |
| Compare methods on steering effectiveness | E (energy-distance reduction), dose-response | §3.5, §5.1 |
| … on preservation of unrelated cellular properties | S (class-balanced cell-type preservation), off-target program scores, subtype fidelity | §3.5, §5.1, §5.17 |
| … on agreement with independent experimental measurements | Szabo, Katko (RNA and ATAC), Soskic signatures; Schmidt CRISPR screens and Perturb-seq; ChIP-seq targets | §5.4, §5.12, §5.13, §5.16, §5.18 |
| Features and strengths selected without held-out evaluation cells | Features on train donors; α on one held-out donor, metrics on the other, both ways | §3.5 |
| Central question: do interpretable-looking features give meaningful, selective control? | Answered: association is necessary but not sufficient; enrichment, multiome and ChIP annotation do not predict control | §1, §5.2, §5.15, §5.18 |
| Feedback 1: concrete metrics | Defined and used throughout | §3.5 |
| Feedback 2: define programs, link features, start from an interpretable T-cell dataset | A-priori gene sets; Cano-Gamez as primary dataset | §3.3 |
| Feedback 3: how multiome annotates features | Done on two multiome datasets and four models | §5.6, §5.18 |
| Feedback 4: other programs, metabolic / ubiquitous signalling, diverse cell types | 29 programs; interferon response across PBMC cell types | §5.5, §5.16 |
| Feedback 5: avoid circular evaluation | Co-programs with activation genes removed, independent signatures, cross-dataset transfer, CRISPR validation | §5.4, §5.12–5.14 |

**Coverage audit** (number of evaluated result files on disk per model; `scripts/19_audit_matrix.py`):

| Analysis family | scGPT | Geneformer | TranscriptFormer | UCE |
|---|---|---|---|---|
| Tier 1 headline steering (layers) | 6 | 4 | 4 | 5 |
| Tier 2 per-feature association vs control (layers) | 6 | 4 | 4 | 5 |
| Tier 3 SAE clamping (layers) | 6 | 4 | 4 | 5 |
| Tier 4 projection clamp (layers) | 6 | 4 | 4 | 5 |
| Native expression readout validated | yes | yes | yes | yes |
| Program-linked features | yes | yes | yes | yes |
| SAE architectures (of 5) | 5 | 5 | 5 | 5 |
| CRISPR validation | yes | yes | yes | yes |
| ChIP-seq annotation and steering check | yes | yes | yes | yes |
| Katko T-cell multiome / 10x PBMC multiome | yes / yes | yes / yes | yes / yes | yes / yes |
| Diverse cell types, PBMC interferon (layers) | 6 | 2 | 2 | 2 |
| Transfer to Szabo (subsets) / Soskic (timepoints) | 2 / 3 | 2 / 3 | 2 / 3 | 2 / 3 |
| 106-donor replication (layers), donor-level bootstrap | 3, yes | 2, yes | 2, yes | 2, yes |
| Atlas-trained dictionaries (scBaseCount) | 244k, 1M, full | 244k | 244k (subset) | 244k |
| Cell-level dictionaries / random-init control | yes / yes | yes / yes | yes / yes | yes / yes |

scGPT is the reference model and has more layers and atlas scales; every analysis family exists for all four.

Infrastructure: every GPU job ran through `scripts/slurm/gpu.sbatch` on partitions
`goodarzilab_gpu_priority,gpu_batch_high_mem,gpu_batch,gpu` (the convention found in the CrossModalCausal-VAE
and scCausalRL repositories), CPU jobs through `scripts/slurm/cpu.sbatch`; literature review in
`docs/literature.md`.

## 2. Data

| Role | Dataset | Cells used | Notes |
|---|---|---|---|
| Primary | Cano-Gamez 2020 CD4 T cells (BioStudies S-BSST2978) | 43,112 (36,239 extracted) | sorted naive/memory, resting vs anti-CD3/CD28 ± cytokines, 5 days; 4 donors split 2/1/1 by donor |
| Independent scRNA | Szabo 2019 (GSE126030) | 51,876 | blood + tissue T cells, resting vs anti-CD3/CD28 16 h; never used for fitting or selection |
| Independent scRNA | Soskic 2022 (Trynka-lab portal) | 713,403 (80,000 used) | CD4 naive/memory, resting vs anti-CD3/CD28 16 h / 40 h / 5 d, 106 donors; same lab as the primary data, different donors |
| Independent CRISPR | Schmidt 2022 (BioGRID ORCS; GSE190604) | 7 genome-wide screens; 71-target Perturb-seq | IL-2 / IFN-γ / TNF-α CRISPRa and CRISPRi screens, CRISPRa Perturb-seq |
| Diverse cell types | Kang 2018 PBMC (GSE96583) | 24,562 | control vs IFN-β, 8 cell types, donors split 4/2/2 |
| Multiome | Katko CD4 activation time course (GSE282266) | 105,072 nuclei (24,000 used) | RNA + ATAC, 0/2.5/5/15 h, 4 donors |
| Multiome | 10x Genomics PBMC 10k | 11,139 (11,095 used) | RNA + ATAC, marker-based cell types; feature annotation (§5.18) |
| ChIP-seq | ChIP-Atlas target genes (hg38, TSS ± 1 kb) | 19 factors, 4–676 experiments each | feature annotation and steering check (§5.18) |
| Atlas | scBaseCount (Arc Virtual Cell Atlas, release 2025-02-25) | 243,573; 1,054,736; full release 92.2 M | 163 / 708 / 14,771 experiments, no cell-type labels; used to fit atlas-trained dictionaries (§5.9) |
| Programs | MSigDB Hallmark, GO/KEGG/Reactome T-cell sets, curated marker sets (29 programs), CollecTRI regulons | | `data/genesets/` |

Provenance, per-donor counts and caveats: `data/README.md`.

## 3. Methods

### 3.1 Models
- **scGPT** whole-human checkpoint (12 layers, d = 512), vendored architecture, all 163 tensors loaded with no
  missing/unexpected keys. Frozen. Cells are tokenised the standard way (normalise, log1p, 51 bins, ≤ 1200
  expressed genes, `<cls>` first).
- **Readouts.** (i) the final-layer `<cls>` cell embedding; (ii) predicted expression from scGPT's own
  cell-embedding (MVC) decoder for a panel of all genes detected in ≥ 1 % of train cells. The token-level
  decoder was not used: it reconstructs poorly (Pearson 0.42) and the checkpoint never saw zero-valued inputs.
- **Geneformer** (18 layers, d = 1152), **TranscriptFormer** tf-sapiens (12 layers, d = 2048) and **UCE**
  (33 layers, d = 1280) as second to fourth models — see §5.8, §5.10 and §5.10b, where they are scored on E
  and S. Each model's own pretrained head was then validated as a native expression readout, giving V and
  the three-metric composite for all four models (§5.16).

### 3.2 Feature dictionaries (fit on train donors only)
Residual-stream activations after block ℓ ∈ {1, 3, 5, 7, 9, 11} at gene-token positions (≈ 1.9 M train tokens
per layer; 96 random tokens per cell):

| Method | Details |
|---|---|
| PCA | 128 components |
| ICA | FastICA, 128 components; steering direction = mixing column |
| SAE | TopK, 2048 latents (4×), k = 32, unit-norm decoder, AuxK; **5 seeds**; FVU ≈ 0.09, no dead latents |
| Diff-of-means | mean(activated) − mean(resting) |
| Logistic probe | L2 logistic regression weight vector |
| Controls | isotropic random directions; random directions drawn from the activation covariance |

Ablation: the same dictionaries on per-cell mean activations ("cell-level").

### 3.3 Linking features to programs (reviewer points 2 and 3)
- **Programs are defined a priori as gene sets** (table above), not learned.
- A feature's **cell-level activity** is the mean of its token encodings over the cell.
- **State association:** AUROC resting vs activated on train cells; sign chosen so steering points to the
  activated state.
- **Program link:** Spearman correlation between feature activity and the measured gene-set score of each
  program across train cells, also *within condition* (label regressed out).
- **Gene-level annotation:** correlation of feature activity with each gene's expression → top-100 genes →
  hypergeometric enrichment against Hallmark + curated sets (Bonferroni over sets × features).
- **Multiome annotation:** feature activity computed from the RNA of Katko nuclei is correlated with
  ATAC-only scores of the same nuclei — chromVAR-style TF-motif deviations (JASPAR 2024), CollecTRI regulon
  accessibility, program accessibility — within timepoint × donor strata with permutation / BH control.
  Details: `docs/multiome_annotation.md`.

### 3.4 Steering
`h_ℓ ← h_ℓ + α · g · u` at every non-pad token of block ℓ, where `u` is the unit feature direction and
`g = ‖mean_activated − mean_resting‖` at that layer. So α is in units of the natural gap and **all methods
are norm-matched**. α ∈ {0.5, 1, 2, 3, 4, 6, 8, 12, 16}. Source cells are held-out resting cells.

Direction sets:
- **Tier 1 (headline):** diff-of-means, probe, top-1 feature (by train AUROC) of PCA / ICA / each SAE seed, a
  top-10 combination per dictionary (weighted by activity difference), 6 random controls.
- **Tier 2 (feature level):** the 10 top and 10 random features of PCA, ICA and SAE seed 0, plus the
  best-linked feature for each of 29 programs.
- **Tier 3 (SAE-native):** best feature that *fires in activated cells*; clamping the top 1 / 10 / 50 features
  to their mean activated-state activation (per token, error term kept).

### 3.5 Metrics (reviewer point 1)
All references (probes, PCA, signatures) are fit on unsteered **train** cells.

| Axis | Metric | Definition |
|---|---|---|
| Effectiveness **E** | energy-distance reduction | 1 − ED(steered, real activated) / ED(resting, real activated), in the PCA-50 space of the final cell embedding (96.7 % of variance), clipped to [0, 1] |
| Specificity **S** | cell-type preservation | class-balanced fraction of cells whose naive/memory (T cells) or cell-type (PBMC) probe label is unchanged, rescaled so chance = 0 |
| Validity **V** | agreement with measured expression | Spearman between the steering-induced change in decoder-predicted expression and the measured activated-vs-resting logFC of held-out cells, clipped to [0, 1] |
| **Composite** | harmonic mean of E, S, V | AxBench-style; used to choose α |
| Secondary | probe flip rate, shift along / off the activation axis, subtype-consistent nearest neighbours, program z-scores vs matched random gene sets, independent-signature Spearman | |

- **Selection without test leakage.** Features are chosen on train donors. α is chosen per direction on one
  held-out donor and metrics are reported on the other; this is done in both directions and averaged
  ("two-fold"). SAE numbers are mean ± SD over 5 seeds.
- **Avoiding circularity (reviewer point 5).** (a) Features are selected in activation space, evaluated in
  decoder-predicted expression; (b) co-programs are scored after removing every gene that belongs to a
  T-cell-activation/TCR set; (c) signatures from other labs and from ATAC are used; (d) directions are
  applied unchanged to an independent dataset.
- **Metric revisions made during development (disclosed).**
  1. E was first computed in *whitened* PCA space; whitening inflated low-variance directions so every
     perturbation looked off-target. Changed to unwhitened after a PBMC validation-split smoke test, before
     any T-cell result existed.
  2. S first used the raw keep-rate; when over-steering collapsed all cells onto one label it returned the
     majority-class fraction. Changed to the class-balanced version **after** seeing T-cell results. Method
     ranking was the same before and after; raw values are kept in the output tables (`keep_*`).
  3. The layer used for detailed figures (layer 9) is the one with the highest held-out composite — a post hoc
     display choice; all layers are reported.

## 4. Pipeline

| Stage | Script | Runs on |
|---|---|---|
| 1 Extract activations | `scripts/01_extract.py` | GPU |
| 2 Fit dictionaries | `scripts/02_fit_dicts.py` | GPU |
| 3 Score / annotate / select features | `scripts/03_select_annotate.py` | CPU |
| 4 Steer | `scripts/04_steer.py` | GPU |
| 5 Evaluate | `scripts/05_evaluate.py` | CPU |
| 6–8 Aggregate, multiome, report | `06_aggregate.py`, `07_multiome_*.py`, `08_report.py` | CPU/GPU |

Slurm wrappers: `scripts/slurm/gpu.sbatch` (partitions
`goodarzilab_gpu_priority,gpu_batch_high_mem,gpu_batch,gpu`, 1 GPU) and `scripts/slurm/cpu.sbatch`;
`scripts/run_pipeline.sh RUN DATASET "LAYERS" LEVEL "TIERS"` chains stages 2–5 with job dependencies.

## 5. Results

### 5.1 Headline: T-cell activation, scGPT (two-fold held-out donors)

Composite by steered layer:

| Method | L1 | L3 | L5 | L7 | L9 | L11 |
|---|---|---|---|---|---|---|
| Diff-of-means | 0.57 | 0.61 | 0.61 | 0.61 | **0.68** | 0.57 |
| PCA top-10 combo | 0.39 | 0.52 | 0.65 | 0.64 | 0.65 | 0.57 |
| ICA top-10 combo | 0.42 | 0.48 | 0.55 | 0.64 | 0.63 | 0.59 |
| SAE top-10 combo (5 seeds) | 0.22 | 0.41 | 0.41 | 0.39 | 0.43 | 0.46 |
| ICA top-1 | 0.26 | 0.14 | 0.07 | 0.26 | 0.50 | 0.56 |
| PCA top-1 | 0.05 | 0.12 | 0.42 | 0.45 | 0.14 | 0.40 |
| SAE top-1 (5 seeds) | 0.22 | 0.29 | 0.18 | 0.11 | 0.26 | 0.30 |
| Logistic probe | 0.39 | 0.50 | 0.31 | 0.13 | 0.21 | 0.00 |
| Random directions | 0.01 | 0.03 | 0.02 | 0.02 | 0.03 | 0.03 |

Layer 9 in detail:

| Method | α | Composite | E | S | V | Probe flip | Indep. (Szabo) ρ | Co-program recall |
|---|---|---|---|---|---|---|---|---|
| Diff-of-means | 2.5 | 0.68 | 0.59 | 0.95 | 0.60 | 1.00 | 0.32 | 0.69 |
| PCA top-10 | 2.0 | 0.65 | 0.54 | 0.93 | 0.60 | 1.00 | 0.31 | 0.50 |
| ICA top-10 | 2.0 | 0.63 | 0.50 | 0.92 | 0.60 | 1.00 | 0.31 | 0.75 |
| ICA top-1 | 2.5 | 0.50 | 0.33 | 0.93 | 0.54 | 0.90 | 0.19 | 0.31 |
| SAE top-10 | 1.8 | 0.43 ± 0.06 | 0.30 | 0.76 | 0.44 | 0.86 | 0.24 | 0.78 |
| SAE top-1 | 1.9 | 0.26 ± 0.17 | 0.17 | 0.72 | 0.35 | 0.52 | 0.16 | 0.49 |
| Logistic probe | 2.0 | 0.21 | 0.13 | 0.53 | 0.22 | 1.00 | −0.01 | 0.62 |
| PCA top-1 | 1.0 | 0.14 | 0.07 | 0.92 | 0.15 | 0.00 | 0.25 | 0.44 |
| Random | 1.2 | 0.03 ± 0.05 | 0.02 | 0.81 | 0.04 | 0.00 | −0.05 | 0.29 |

- Effectiveness dose-response curves are smooth, peak at α ≈ 2–3 and agree between the two held-out donors;
  beyond α ≈ 4 every direction pushes cells off the data manifold (E < 0).
- The probe direction flips the classifier (100 %) but barely moves cells toward real activated cells
  (E = 0.13) — the best *reading* direction is a poor *writing* direction.
- At layer 9 the top-10 combinations of PCA/ICA are ≥ 0.93 cosine to diff-of-means, so they are effectively a
  low-rank reconstruction of the supervised direction; SAE top-10 is 0.78.

Figures: `tcell_scgpt_composite_by_layer`, `tcell_scgpt_ESV_main_layer`, `tcell_scgpt_dose_response`.

### 5.2 Association vs control (the central question)
Tier 2, layer 9, 20 features per method (10 top-AUROC + 10 random):

| Predictor of steering effectiveness E | PCA | ICA | SAE |
|---|---|---|---|
| AUROC for the state label | ρ = 0.60 | 0.56 | 0.54 |
| Gene-set enrichment strength (−log10 p) | 0.31 (n.s.) | −0.21 (n.s.) | −0.05 (n.s.) |
| Number of significantly enriched sets | 0.62 | 0.35 (n.s.) | 0.15 (n.s.) |

- Association predicts control only coarsely: random features (AUROC 0.5–0.8) do nothing, top features do
  something. Across layers the AUROC–E correlation is 0.16–0.87.
- **Within the near-perfectly associated features (AUROC > 0.99, all layers)** effectiveness is low and
  highly variable: PCA median 0.08 (range 0.01–0.35, n = 28), ICA 0.11 (0.00–0.46, n = 27), SAE 0.09
  (0.00–0.31, n = 50).
- How interpretable a feature looks by enrichment says little about whether it steers, least of all for SAEs.

Figure: `tcell_scgpt_association_vs_control`.

### 5.3 SAE-specific analysis
- **SAE-native clamping helps but does not close the gap** (composite, mean of 5 seeds):

| Variant | L1 | L3 | L5 | L7 | L9 | L11 |
|---|---|---|---|---|---|---|
| Additive top-1 | 0.22 | 0.29 | 0.18 | 0.11 | 0.26 | 0.30 |
| Top-1 restricted to features firing in activated cells | 0.00 | 0.04 | 0.05 | 0.02 | 0.12 | 0.17 |
| Clamp 1 | 0.22 | 0.38 | 0.25 | 0.10 | 0.24 | 0.12 |
| Clamp 10 | 0.28 | 0.51 | 0.41 | 0.47 | 0.27 | 0.39 |
| Clamp 50 | 0.23 | 0.23 | 0.50 | 0.43 | 0.39 | 0.38 |
| Diff-of-means (reference) | 0.57 | 0.61 | 0.61 | 0.61 | 0.68 | 0.57 |

- The best label-associated SAE features are mostly **"resting" features** (active in resting cells; steering
  subtracts them). Features that fire in activated cells are the worst steering handles.
- **Seed instability:** the top feature's direction has mean pairwise cosine 0.24–0.55 across the 5 seeds
  (minimum as low as −0.24), and composite SD across seeds is up to 0.17.

- **A state-dependent version of the linear directions does not change the picture** (tier 4, "projection
  clamp": per token, set the projection onto the direction to its activated-state mean, the linear
  counterpart of SAE clamping). Composite at layers 5 / 7 / 9: additive diff-of-means 0.61 / 0.61 / 0.68,
  projection-clamped diff-of-means 0.61 / 0.62 / 0.69, projection-clamped PCA top-10 0.55 / 0.13 / 0.08,
  projection-clamped random directions 0.00. So on scGPT the additive form is not what limits or helps
  diff-of-means.

Figure: `tcell_scgpt_sae_variants`; table `tcell_scgpt_sae_seed_stability.csv`.

### 5.4 Non-circular validation (reviewer point 5)
- **Co-programs.** In measured data, activation raises glycolysis, mTORC1, MYC targets, E2F, G2M, hypoxia and
  interferon response (gene-set z > 3 after removing all activation/TCR genes). Steering with diff-of-means or
  the top-10 combinations raises 50–78 % of these in decoder-predicted expression at the selected α (random
  directions: 29 %), and lowers ribosomal-protein genes as in the data.
- **Independent experiments** (Spearman between steering-induced change and experimental logFC, layer 9):

| Signature | Diff-means | PCA top-10 | ICA top-10 | SAE top-10 | PCA top-1 | ICA top-1 | SAE top-1 | Probe | Random |
|---|---|---|---|---|---|---|---|---|---|
| Szabo 2019 blood CD4, RNA 16 h | 0.32 | 0.31 | 0.31 | 0.24 | 0.25 | 0.19 | 0.16 | −0.01 | −0.05 |
| Katko 15 h vs 0 h, RNA | 0.28 | 0.28 | 0.26 | 0.22 | 0.23 | 0.17 | 0.14 | −0.06 | −0.09 |
| Katko 15 h vs 0 h, ATAC gene activity | 0.11 | 0.09 | 0.14 | 0.10 | −0.01 | 0.04 | 0.08 | 0.11 | 0.06 |

  RNA agreement is moderate and ordered like the headline. Agreement with ATAC gene activity is weak and does
  not separate methods from controls (the ATAC and RNA signatures of the same nuclei agree only at ρ = 0.15).
- **Transfer to Szabo 2019** (directions fixed on Cano-Gamez; layer 9):
  - With the Cano-calibrated strength, steered cells are classified as activated (≈ 100 %) and match Szabo's
    measured logFC (V = 0.31–0.40 for diff-of-means and PCA/ICA combos; SAE top-10 0.20; random 0.03), but
    **E = 0**: the 16-h Szabo activation shift is only 0.3× the 5-day Cano gap (cosine 0.69 with the Cano
    axis), so α ≈ 2–3 overshoots.
  - With the dose re-tuned on Szabo (an oracle, not zero-shot), E = 0.29 blood / 0.23 tissue for
    diff-of-means, 0.25–0.28 for PCA/ICA combos, 0.15 for SAE top-10, ≤ 0.04 for SAE top-1, negative for random.
  - So the **direction transfers across lab, tissue and time scale; the dose does not.**

Figures: `tcell_scgpt_program_heatmap`, `tcell_scgpt_independent_signatures`, `transfer_szabo`.

### 5.5 Other programs and diverse cell types (reviewer point 4)
- **Interferon response in PBMCs (8 cell types).** Composite by layer:

| Method | L1 | L3 | L5 | L7 | L9 | L11 |
|---|---|---|---|---|---|---|
| Diff-of-means | 0.44 | 0.45 | 0.35 | 0.42 | 0.46 | 0.51 |
| SAE top-10 | 0.37 | 0.40 | 0.33 | 0.43 | 0.41 | 0.42 |
| PCA top-10 | 0.29 | 0.21 | 0.29 | 0.41 | 0.33 | 0.50 |
| ICA top-10 | 0.25 | 0.24 | 0.35 | 0.29 | 0.39 | 0.49 |
| SAE top-1 | 0.25 | 0.21 | 0.24 | 0.40 | 0.25 | 0.25 |
| PCA top-1 | 0.21 | 0.00 | 0.10 | 0.30 | 0.25 | 0.36 |
| ICA top-1 | 0.22 | 0.32 | 0.00 | 0.39 | 0.00 | 0.12 |
| Random | 0.02 | 0.01 | 0.00 | 0.03 | 0.04 | 0.00 |

  Here SAEs are competitive: SAE top-10 is within 0.07 of diff-of-means at layers 1–9 and at layer 7 a single
  SAE feature (0.40 ± 0.03) nearly matches it (0.42). Composite is lower overall because V is low (≈ 0.25):
  the decoder reproduces the IFN signature less well.
- **One direction steers every cell type tested** (7 of 8; megakaryocytes had too few test cells). At layer 11 the single global diff-of-means direction gives
  per-cell-type E of 0.56–0.85 (B 0.72, CD14 mono 0.56, CD4 T 0.85, CD8 T 0.81, DC 0.56, FCGR3A mono 0.60,
  NK 0.79) with cell-type specificity S = 0.89; SAE top-10 gives 0.43–0.72; random −0.03 to −0.11.
- **Program-linked features in T cells** (steer the feature best correlated, within condition, with each of
  29 program scores; layer 9): the on-target program rises (z > 2) for 79 % of programs with PCA, 69 % SAE,
  62 % ICA; mean on-target z is highest for SAE (6.7 vs 5.2 PCA, 3.6 ICA), e.g. interferon-α z = 20.5,
  E2F 15.4, MYC 10.9, mTORC1 9.4, OXPHOS 6.0. The targeted program is typically the 4th-most-changed of 29
  (median rank 4 for PCA and SAE, 7 for ICA), so these features are effective but not exclusive.
  Caveat: the feature was chosen by correlation with the same gene set on train cells, so this is the more
  circular of our tests.

Figures: `pbmc_scgpt_*`, `tcell_scgpt_program_features`.

### 5.6 Multiome annotation (reviewer point 3)
Layer 7, 24,000 Katko nuclei (full write-up: `docs/multiome_annotation.md`).
- **What it shows.** The top activation features of 9 of 11 dictionaries have AP-1 motifs (BATF/FOS/JUN) as
  their strongest chromatin link (within-stratum ρ = +0.14 to +0.35); MYC +0.05 to +0.19; NF-κB +0.03 to
  +0.14; FOXO1 composites negative. These features also separate 0 h from 15 h nuclei in this unseen
  dataset (AUROC 0.89–0.98).
- **What it does not show.** Every feature of every dictionary — including random directions — has at least
  one significant chromatin link; random directions have equal or larger effect sizes (median max |ρ| for
  motifs: PCA 0.19, ICA 0.17, SAE 0.10, random 0.16–0.21) and equal transfer AUROC (0.98). Links are
  unspecific (each feature links to more than half of all motifs).
- **Conclusion.** In this setting multiome data can label a feature after the fact, but it is not evidence
  that a feature is meaningful, and it cannot rank interpretability methods.
- **Other models (same 24,000 nuclei; Geneformer layer 8, TranscriptFormer layer 7, UCE layer 16).** The
  conclusion holds on each, with weaker effects:

| | scGPT | Geneformer | TranscriptFormer | UCE |
|---|---|---|---|---|
| Top activation features (of 11) whose strongest positive motif is an AP-1 site | 10 | 9 | 9 | 8 |
| ρ with the BATF motif across those features | 0.14–0.35 | 0.05–0.30 | 0.09–0.26 | 0.08–0.26 |
| Random directions with ≥ 1 significant chromatin link | 100 % | 100 % | 100 % | 100 % |
| Median max \|ρ\| with motifs: PCA / SAE / random | 0.19 / 0.10 / 0.16 | 0.11 / 0.07 / 0.12 | 0.16 / 0.06 / 0.15 | 0.12 / 0.07 / 0.15 |
| Transfer AUROC 0 h vs 15 h, SAE top features | 0.94–0.98 | 0.74–0.98 | 0.80–0.99 | 0.96–1.00 |

  Dense directions (PCA, ICA) and random directions have similar effect sizes and SAE features smaller ones
  on every model, so multiome annotation does not separate methods anywhere. Caveats: one layer per model
  at different relative depths; the three extra models cover about 74 % of Katko's genes (scGPT 93 %);
  TranscriptFormer has roughly a quarter of its SAE latents dead on these nuclei. Table:
  `results/multiome/cross_model_summary.csv`; write-up `docs/multiome_annotation.md` §5.

### 5.7 Controls and second model
- **Cell-level dictionaries** (layers 5 / 7, composite): PCA top-1 0.66 / 0.68, ICA top-1 0.65 / 0.68,
  diff-of-means 0.61 / 0.61, SAE top-10 0.60 / 0.51, SAE top-1 0.30 / 0.15. At cell level the leading
  PCA/ICA component *is* the activation axis and steers slightly more specifically (S 0.93 vs 0.71–0.76) than
  diff-of-means.
- **Random-initialised scGPT** (same architecture, weights re-initialised; layer 7, token level):

| | Pretrained | Random init |
|---|---|---|
| SAE val FVU | 0.09 | 0.23 |
| Best feature AUROC for activation (PCA / ICA / SAE) | 1.00 / 1.00 / 1.00 | 0.60 / 0.60 / 0.61 |
| Features with AUROC > 0.9 (SAE seed 0, of 2048) | 70 | 0 |
| Features passing the gene-set-enrichment test (PCA / ICA / SAE) | 99 % / 98 % / 94 % | 72 % / 72 % / 68 % |

  Activation-tracking token features depend on pretraining, but about 70 % of features from an untrained
  network still pass the enrichment test (as do 100 % of random directions in the pretrained model). The
  enrichment criterion is therefore too permissive to count as evidence of learned biology — consistent with
  §5.2, where it fails to predict control. (The final `<cls>` embedding of the untrained network still
  separates resting from activated cells with AUROC 0.999, so the contrast is largely readable from the
  input itself.)

### 5.8 Geneformer replication
Same pipeline on Geneformer (18 layers, d = 1152), token-level dictionaries, layers 5 / 8 / 11 / 14.
Geneformer has no expression decoder, so the composite is the harmonic mean of **E and S only**; V is from a
ridge probe we fit ourselves and is reported separately.

| Method | Composite L5 | L8 | L11 | L14 | E L5 | L8 | L11 | L14 |
|---|---|---|---|---|---|---|---|---|
| Diff-of-means | 0.30 | 0.32 | 0.09 | 0.06 | 0.19 | 0.19 | 0.05 | 0.03 |
| PCA top-10 | 0.34 | 0.28 | 0.07 | 0.01 | 0.22 | 0.16 | 0.03 | 0.00 |
| ICA top-10 | 0.30 | 0.30 | 0.17 | 0.07 | 0.20 | 0.18 | 0.10 | 0.03 |
| SAE top-10 (5 seeds) | 0.29 | 0.32 | 0.06 | 0.02 | 0.17 | 0.20 | 0.03 | 0.01 |
| PCA top-1 | 0.32 | 0.23 | 0.00 | 0.01 | 0.21 | 0.13 | 0.00 | 0.00 |
| ICA top-1 | 0.19 | 0.23 | 0.01 | 0.00 | 0.14 | 0.14 | 0.00 | 0.00 |
| SAE top-1 (5 seeds) | 0.28 | 0.32 | 0.07 | 0.03 | 0.17 | 0.20 | 0.04 | 0.01 |
| Logistic probe | 0.22 | 0.23 | 0.16 | 0.10 | 0.13 | 0.15 | 0.09 | 0.06 |
| Random | 0.10 | 0.05 | 0.01 | 0.00 | 0.05 | 0.03 | 0.00 | 0.00 |

- **Additive steering largely fails on Geneformer.** Adding a constant vector to the residual stream moves
  held-out resting cells at most ~20 % of the way to real activated cells (layers 5 and 8, at strengths
  4–12× the layer's natural gap) and essentially not at all at layers 11 and 14. At layers 5 and 8 all
  learned methods land within 0.19–0.34 of each other, so additive methods are not meaningfully separated;
  unlike in scGPT, single SAE features are not worse than diff-of-means (0.28 / 0.32 vs 0.30 / 0.32).
  Random directions score 0.05–0.10.
- **Changing where the vector is added does not help** (E, two-fold, layers 5 / 8): all tokens 0.19 / 0.19
  for diff-of-means; gene tokens only 0.13 / 0.14; `<cls>` only 0.00 / 0.03 (at or below random).
- **Why:** the perturbation is damped and then rotated. For diff-of-means injected at layer 5, the change at
  `<cls>` falls to 0.13 of the injected norm by layer 14, and the final change is nearly orthogonal to the
  injected vector (cosine −0.04 to 0.06) and only weakly aligned with the final-layer activation axis
  (0.14–0.19).
- **SAE clamping does steer Geneformer.** Setting the top SAE features to their activated-state values per
  token (tier 3; 700 cells per donor; mean of 5 seeds):

| Intervention | Composite L5 | L8 | E L5 | L8 | S L5 | L8 |
|---|---|---|---|---|---|---|
| Clamp 10 SAE features | 0.58 ± 0.05 | 0.57 ± 0.05 | 0.48 | 0.45 | 0.77 | 0.81 |
| Clamp 50 SAE features | 0.57 ± 0.03 | 0.55 ± 0.03 | 0.45 | 0.40 | 0.77 | 0.90 |
| Clamp 1 SAE feature | 0.50 ± 0.16 | 0.28 ± 0.16 | 0.37 | 0.19 | 0.82 | 0.66 |
| SAE top-1 that fires in activated cells (additive) | 0.15 | 0.05 | 0.09 | 0.03 | 0.67 | 0.95 |
| Additive diff-of-means (reference, tier 1) | 0.30 | 0.32 | 0.19 | 0.19 | 0.73 | 0.94 |

  So on Geneformer the most effective intervention found is SAE-based: clamping 10–50 features roughly
  doubles the effectiveness of any additive direction. This is the opposite of scGPT, where clamping did
  not reach additive diff-of-means (§5.3).
- **The gain is not explained by the intervention being state-dependent.** The linear counterpart (tier 4,
  projection clamp, 700 cells per donor) does not rescue Geneformer: projection-clamped diff-of-means scores
  0.25 / 0.33 at layers 5 / 8 (E 0.16 / 0.20) against 0.30 / 0.32 additive; projection-clamped PCA top-10
  0.30 / 0.38 (E 0.26 / 0.24); projection-clamped random directions 0.03. SAE clamp-10 (0.58 / 0.57,
  E 0.48 / 0.45) stays well ahead, so the SAE feature basis itself — sparse, non-negative, many features —
  is what makes the difference here. Caveats: clamp strength is not norm-matched to the additive runs, and
  these tiers use fewer cells than tier 1.
- **Association vs control (tier 2, 20 features per method, 400 cells per donor).** Feature AUROC predicts
  steering effectiveness moderately (Spearman 0.45–0.72 across PCA / ICA / SAE at layers 5 and 8); gene-set
  enrichment does not (−0.21 to 0.15) — the same pattern as scGPT.
- The ridge-probe V is not a discriminating readout: random directions score 0.44 at layer 5, and on scGPT
  the same probe gives 0.82 where the model's own decoder gives 0.61. It is not used for any conclusion.
- Likely contributors to weak additive steering (not tested): rank-value input encoding (a state change is a
  re-ordering of tokens, not a shift of values) and the median cell hitting the 2048-token cap. Dictionaries
  also capture less of the activations (PCA-128 FVU 0.42, SAE FVU 0.19, vs ≈ 0.09 for scGPT).

Figures: `tcell_geneformer_*`; tables `tcell_geneformer_tier2_*`, `tcell_geneformer_tier3_by_layer.csv`,
`tcell_geneformer_positions_modes_by_layer.csv`, `tcell_geneformer_damping_L5.csv`.

### 5.9 Atlas-trained dictionaries (scBaseCount)
Dictionaries were also fit on scGPT activations of a broad, unlabeled atlas instead of the T-cell data, at
three scales of scBaseCount (human, release 2025-02-25; no cell-type labels), ending with the **full
release**:

| Scale | Experiments | Cells through scGPT | Tissues | Gene tokens per layer | Layers |
|---|---|---|---|---|---|
| Atlas-244k | 163 | 243,573 | 59 | 2.8 M | 5, 7, 9 |
| Atlas-1M | 708 | 1,054,736 | 59 | 12.7 M | 7, 9 |
| **Atlas-full** | **14,771** | **92,244,983** | 72 | 23.1 M | 7, 9 |

Atlas-full is every gene-expression experiment of the human release (14,771 of 16,077; excluded: VDJ and
feature-barcoding libraries, unclear cell preparation, and 421 experiments whose metadata mentions T-cell
stimulation, so the atlas stays blind to the contrast). It was streamed rather than stored: each experiment
was downloaded to node-local scratch, all 109.2 M cells read, the 92.2 M passing QC run through scGPT, a
uniform random sample of token activations kept, and the file deleted (580 GB downloaded, 16 GPU jobs,
1 h 27 min, no download or read failures). Features were then selected on Cano-Gamez train donors and steered
exactly as before. Full write-up: `docs/scbasecount_atlas.md`.

Composite, two-fold held-out donors (in-distribution / atlas-244k / atlas-1M / atlas-full):

| Method | L7 | L9 |
|---|---|---|
| PCA top-10 | 0.64 / 0.42 / 0.38 / 0.51 | 0.65 / 0.37 / 0.42 / 0.49 |
| ICA top-10 | 0.64 / 0.41 / 0.43 / 0.38 | 0.63 / 0.42 / 0.16 / 0.21 |
| SAE-2048 top-10 (5 seeds) | 0.39 / 0.38 / 0.34 / 0.34 | 0.43 / 0.37 / 0.38 / 0.34 |
| SAE-8192 top-10 | – / 0.36 / 0.43 / 0.36 | – / 0.28 / 0.29 / 0.39 |
| SAE-16384 top-10 (k = 64, 1 seed) | – / – / 0.20 / 0.17 | – / – / 0.13 / 0.24 |
| PCA top-1 | 0.45 / 0.25 / 0.02 / 0.21 | 0.14 / 0.08 / 0.21 / 0.25 |
| ICA top-1 | 0.26 / 0.25 / 0.26 / 0.00 | 0.50 / 0.00 / 0.21 / 0.00 |
| SAE-2048 top-1 (5 seeds) | 0.11 / 0.14 / 0.15 / 0.07 | 0.26 / 0.10 / 0.19 / 0.06 |
| SAE-8192 top-1 | – / 0.20 / 0.23 / 0.03 | – / 0.17 / 0.08 / 0.21 |
| SAE-16384 top-1 | – / – / 0.17 / 0.00 | – / – / 0.02 / 0.00 |
| Diff-of-means (shared reference) | 0.61 | 0.68 |

(Layer 5, atlas-244k only: PCA top-10 0.65 → 0.38, ICA top-10 0.55 → 0.39, SAE top-10 0.41 → 0.29.)

- **At every scale, including the full atlas, atlas-trained dictionaries steer worse than, or at best equal
  to, in-distribution ones, and every atlas variant stays below diff-of-means.** The only gain from the full
  atlas is PCA top-10 (0.51 / 0.49), still 0.13–0.16 below its in-distribution value; SAE-2048 top-10 is
  flat across scales (0.34–0.38); single SAE features get worse at full scale (0.06–0.07).
- **More data and wider SAEs improve reconstruction but not steering.** On *T-cell* tokens the unexplained
  variance of the 2,048-latent SAE falls from 0.17–0.19 (244k) to 0.15–0.16 (full), and the 16,384-latent
  SAE reaches 0.06–0.07 — better than the in-distribution SAE's 0.09–0.10 — yet the 16,384-latent SAE is
  among the worst steering dictionaries at every scale (top-10 composite 0.13–0.24).
- Atlas features still associate almost perfectly with activation (best train AUROC ≥ 0.997 for every
  dictionary at the 244k scale) — again association without control. Their top features point less toward
  the activation axis (cosine with diff-of-means 0.12–0.48 vs 0.43–0.75 in-distribution) and are less
  stable across seeds (mean pairwise cosine 0.04–0.20 vs 0.24–0.35).
- **Tier 2 (atlas-244k and atlas-1M, layers 7 / 9).** Feature AUROC predicts steering effectiveness
  moderately (Spearman 0.38–0.80 for SAE and PCA/ICA where significant); enrichment strength never does;
  among atlas features with AUROC > 0.99, effectiveness is at most 0.19.
- **Tier 3 (SAE clamping, layers 7 / 9).** Clamp-50 composite:

| SAE | atlas-244k | atlas-1M | atlas-full | in-distribution |
|---|---|---|---|---|
| 2,048 latents | 0.30 / 0.34 | 0.34 / 0.43 | 0.30 / 0.43 | 0.43 / 0.39 |
| 8,192 latents | 0.53 / 0.44 | 0.40 / 0.35 | 0.48 / 0.47 | – |
| 16,384 latents | – | 0.48 / 0.43 | 0.36 / 0.35 | – |

  The best atlas interventions (clamping 50 features of a wide SAE, 0.44–0.53) match or slightly exceed
  in-distribution clamping but remain below diff-of-means (0.61 / 0.68).
- Caveats: PCA, ICA and the wide SAEs are 1–2 fits, so single-direction swings between scales (e.g. PCA or
  ICA top-1) may be selection noise; the three scales are separate draws that differ in composition and in
  tokens kept per cell (12 at 244k and 1M, 0.25 at full scale), not only in size, so the PCA top-10 gain
  could reflect composition; the atlas's T-cell fraction is unknown (blood is 24.8 % of QC-passing cells at
  full scale); scBaseCount counts are exon + intron, unlike Cano-Gamez; tier 2 was not run at full scale.

Figure: `tcell_scgpt_atlas_vs_indist`; tables `tcell_scgpt_atlas_vs_indist.csv`, `tcell_scgpt_atlas_tier{2,3}_*.csv`.

### 5.10 TranscriptFormer (third model)
TranscriptFormer tf-sapiens (12 layers, d = 2048; CZI public weights; all 141 tensors loaded; the wrapper
reproduces upstream's reference embeddings at cosine ≥ 0.9999996). No expression decoder is usable from the
pooled embedding, so the composite is the harmonic mean of **E and S only**. Layers 3, 5, 7, 9 at full power
(1,500 / 1,206 source and 2,000 target cells per held-out donor; α ∈ {0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 8});
two-fold; SAE = mean of 5 seeds. Layer 11 (n = 500) is kept only as a trivial ceiling: with mean pooling a
vector added in the final block shifts the embedding by exactly that vector. Composite:

| Method | L3 | L5 | L7 | L9 | L11 (trivial) |
|---|---|---|---|---|---|
| Diff-of-means | 0.67 | 0.85 | 0.80 | 0.87 | 0.91 |
| ICA top-10 | 0.72 | 0.87 | 0.74 | 0.92 | 0.97 |
| PCA top-10 | 0.74 | 0.84 | 0.78 | 0.88 | 0.92 |
| SAE top-10 | 0.75 | 0.81 | 0.75 | 0.78 | 0.68 |
| ICA top-1 | 0.77 | 0.81 | 0.78 | 0.91 | 0.80 |
| PCA top-1 | 0.70 | 0.61 | 0.77 | 0.71 | 0.53 |
| SAE top-1 | 0.51 | 0.66 | 0.59 | 0.47 | 0.47 |
| Logistic probe | 0.25 | 0.45 | 0.57 | 0.37 | 0.45 |
| Random | 0.08 | 0.19 | 0.08 | 0.05 | 0.00 |

- **Steering works on TranscriptFormer** (unlike additive steering on Geneformer): diff-of-means moves
  resting cells 63 / 88 / 89 / 95 % of the way to real activated cells at layers 3 / 5 / 7 / 9, with an
  interior optimum at α = 1 on the finer grid.
- **What replicates from scGPT:** diff-of-means is among the top methods at every layer (best or within 0.10
  of the best); single SAE features are the weakest learned handle (0.47–0.66); the probe direction is
  poor; top-10 combinations are strong.
- **What does not replicate:** a single ICA feature matches or beats diff-of-means at three of four layers
  (0.77 vs 0.67 at layer 3; 0.91 vs 0.87 at layer 9; 0.78 vs 0.80 at layer 7; behind at layer 5), and SAE
  top-10 beats it at layer 3 (0.75 vs 0.67). The cell-level bootstrap resolves all of these differences
  (95 % intervals of ±0.01–0.02), but PCA / ICA / diff-of-means rows are single fits and ICA did not converge
  at layers 3 and 9, so fit-to-fit variation is not covered.
- **Random control is weaker at layer 5** (mean composite 0.19; the worst single direction and strength
  reaches E = 0.38), so layer-5 scores carry a higher noise floor than elsewhere.
- **Caveats specific to this model.**
  - Sequence length confounds the contrast: 94 % of activated cells hit the 2,046-gene cap (0.4 % of resting),
    token count alone separates the states (AUROC 0.997), and even random directions reach train AUROC 0.99,
    so feature–state association is saturated and cannot rank features here (length-matched control below).
  - The wrapper deviates from upstream in three documented ways: mean pooling over valid tokens (upstream's
    fixed-denominator sum makes the norm track token count), a seeded random gene subset for over-long cells,
    and the assay token left as "unknown".
  - 74 % of genes (97 % of counts) map to the model's Ensembl vocabulary.

**Follow-up analyses on TranscriptFormer.**

- **Length-matched control (layer 7).** Every cell was truncated to 768 genes (97 % of resting and all
  activated cells reach the cap; token count then separates the states at AUROC 0.50–0.53 instead of 0.997),
  and extraction, dictionaries, selection and steering were redone (800 source / 1,500 target cells per
  donor). Composite, uncapped → capped: diff-of-means 0.80 → 0.87 (E 0.89 → 0.90), PCA top-10 0.78 → 0.82,
  ICA top-10 0.74 → 0.84, SAE top-10 0.75 → 0.77, PCA top-1 0.77 → 0.81, SAE top-1 0.59 → 0.54, ICA top-1
  0.78 → 0.53, probe 0.57 → 0.43, random 0.08 → 0.02. **Steering is not a sequence-length artifact**, and
  the ranking mostly holds (Spearman 0.69). The exception is ICA top-1; the capped run has a separately
  fitted ICA, so that drop may reflect a different top component, and it means the "single ICA feature
  matches diff-of-means" result above is not robust at layer 7.
- **Association vs control (tier 2, layers 3 / 7; 20 features per method, 500 cells per donor).** Feature
  AUROC predicts steering effectiveness (Spearman: PCA 0.26 / 0.55, ICA 0.63 / 0.80, SAE 0.82 / 0.51);
  enrichment strength does not (−0.34 to 0.22). Among features with AUROC > 0.99, effectiveness still
  ranges several-fold (e.g. ten SAE features at layer 7: 0.11–0.59). Random projections are strongly
  associated with activation (median symmetric AUROC 0.75–0.99) yet barely steer.
- **SAE clamping (tier 3, layers 3 / 7; mean of 5 seeds).** Clamp-10 scores 0.75 / 0.73 and clamp-50
  0.72 / 0.66, against additive SAE top-10 0.75 / 0.75 and diff-of-means 0.67 / 0.80; clamp-1 0.53 / 0.55;
  the best SAE feature that fires in activated cells 0.25 / 0.24. So clamping adds nothing over the additive
  SAE combination here, and SAE interventions beat diff-of-means at layer 3 but not at layer 7.

Tables: `tcell_transcriptformer_{tier2_*,tier3_by_layer,len768_tier1_by_layer}.csv`.

Figures: `tcell_transcriptformer_*`.

### 5.10b UCE (fourth model)
UCE 33-layer (d = 1280; figshare weights, all 434 tensors loaded; the wrapper's forward pass matches
upstream's own code to 7.5e-7 on identical inputs). No expression decoder, so the composite is the harmonic
mean of **E and S**. Layers 4, 10, 16, 22, 28; 800 source and 1,500 target cells per held-out donor;
two-fold; SAE = mean of 5 seeds. Composite:

| Method | L4 | L10 | L16 | L22 | L28 |
|---|---|---|---|---|---|
| Diff-of-means | 0.65 | 0.57 | 0.71 | 0.77 | 0.73 |
| PCA top-10 | 0.14 | 0.65 | 0.66 | 0.75 | 0.73 |
| ICA top-10 | 0.48 | 0.60 | 0.75 | 0.78 | 0.01 |
| SAE top-10 | 0.67 | 0.64 | 0.67 | 0.73 | 0.56 |
| SAE top-1 | 0.59 | 0.60 | 0.55 | 0.54 | 0.36 |
| ICA top-1 | 0.27 | 0.58 | 0.68 | 0.72 | 0.00 |
| PCA top-1 | 0.33 | 0.27 | 0.33 | 0.50 | 0.52 |
| Logistic probe | 0.43 | 0.44 | 0.44 | 0.42 | 0.43 |
| Random | 0.00 | 0.04 | 0.03 | 0.04 | 0.00 |

- **Steering works on UCE.** Diff-of-means moves resting cells 51–76 % of the way to real activated cells
  (E; highest at layers 16–22); random directions reach at most 0.04.
- **What replicates:** diff-of-means is the best or within 0.08 of the best method at every layer; the probe
  direction is mediocre everywhere; top-10 combinations are strong at mid depth.
- **What differs from scGPT:** SAEs are competitive. SAE top-10 matches or beats diff-of-means at layers 4
  and 10 (0.67 vs 0.65; 0.64 vs 0.57) and is within 0.04 at layers 16 and 22; a single SAE feature reaches
  0.54–0.60 at layers 4–22 and beats single PCA features at four of five layers. As elsewhere, non-SAE rows
  are single directions, so differences of a few hundredths are not established.
- **Caveats specific to this model.**
  - UCE's cell embedding is unit-norm, so steering can only rotate it and E measures direction only.
  - UCE resamples genes for every cell: two runs of upstream's own code agree only at cosine 0.86 per cell,
    which adds noise to every metric.
  - Sequence length is constant, but the number of *distinct* genes in a cell's sentence separates the
    states (AUROC 0.999; 593 resting vs 836 activated), and the unsteered probe AUROC is ≈ 1.0 at every
    layer — the contrast is saturated, as for the other models.
  - ICA did not converge at layers 10 and 28; its layer-28 directions fail outright.
  - The wrapper masks padding properly, whereas upstream adds a constant to padded attention logits
    (embeddings agree at cosine ≥ 0.99999 between the two modes).

**Follow-up analyses on UCE (layers 16 / 22).**

- **Association vs control (tier 2; 20 features per method, 500 cells per donor).** Feature AUROC predicts
  steering effectiveness (Spearman: PCA 0.68 / 0.69, ICA 0.79 / 0.76, SAE 0.74 / 0.58); enrichment strength
  does not (−0.39 to 0.20). Among the ten SAE features with AUROC > 0.99 at each layer, effectiveness ranges
  from 0.00 to 0.47–0.48 (median ≈ 0.2).
- **SAE clamping (tier 3; 800 cells per donor, mean of 5 seeds).** Clamp-50 scores 0.74 / 0.72 and clamp-10
  0.70 / 0.73, against additive SAE top-10 0.67 / 0.73 and diff-of-means 0.71 / 0.77; clamp-1 0.59 / 0.54;
  the best SAE feature that fires in activated cells 0.04 / 0.06. SAE clamping is on par with
  diff-of-means at layer 16 and slightly behind at layer 22.
- **Projection clamp (tier 4).** A state-dependent diff-of-means scores 0.73 / 0.80, marginally above the
  additive form (0.71 / 0.77) and the best intervention found on UCE; projection-clamped PCA top-10
  0.71 / 0.61; projection-clamped random directions 0.01.

Figures: `tcell_uce_*`; tables `tcell_uce_tier{2,3}_*.csv`.

### 5.11 Uncertainty: which differences are established
Two sources of uncertainty were quantified for the tier-1 composites (`scripts/10_bootstrap.py`,
`results/report/*_tier1_bootstrap.csv`, per-fold columns in `*_tier1_by_layer.csv`):

- **Sampling of cells.** A paired bootstrap over source and target cells (300 draws, shared across
  directions; SAE seeds averaged within each draw) gives 95 % intervals of at most ±0.01 on the composite for
  scGPT (T cells and PBMC) and Geneformer. On scGPT T cells every method differs from diff-of-means with an
  interval excluding zero at every layer, except PCA top-10 at layer 11 (0.57 vs 0.57). That includes the
  three cases where a top-10 combination is *ahead*: PCA top-10 at layers 5 and 7 (+0.04, +0.03) and ICA
  top-10 at layers 7 and 11 (+0.03, +0.02).
- **Held-out donor.** The two folds (α chosen on one donor, scored on the other) agree closely: median
  absolute difference 0.005 and maximum 0.02 on T cells; median 0.008 and maximum 0.05 on PBMC.
- **Not quantified.** Donor-to-donor variation beyond these two held-out donors (four donors in total), and
  fit-to-fit variation for PCA, ICA and diff-of-means (single fits). SAE seed-to-seed SD (up to 0.17 for a
  single feature) is much larger than either quantified source, so for SAE top-1 the seed is the dominant
  uncertainty.
- **TranscriptFormer and UCE.** The same bootstrap gives intervals of ±0.01–0.02; nearly every method differs
  from diff-of-means with an interval excluding zero (exceptions on UCE: ICA top-1 at layer 10 and PCA top-10
  at layer 28). The two donor folds differ by a median of 0.014 (maximum 0.05) on UCE.
- **Reading the tables.** Differences of 0.03 or more between methods are resolved with respect to cells and
  the two held-out donors; whether they would hold for new donors, datasets or refits of PCA / ICA is not
  established by this design.

### 5.12 Causal external validation: Schmidt 2022 CRISPR screens and Perturb-seq
Schmidt et al. 2022 over-expressed (CRISPRa) or repressed (CRISPRi) genes in primary human T cells, scored
each gene's effect on IL-2, IFN-γ and TNF-α production genome-wide, and profiled 71 CRISPRa perturbations by
Perturb-seq under restimulation. None of it was used for fitting, selection or tuning
(`scripts/11_external_validation.py`; scGPT layer 9, α selected on the validation donor, change measured on
the test donor).

**Test.** If steering toward "activated" is causally meaningful, the expression change it induces should
resemble over-expressing *positive* regulators of T-cell cytokine production more than over-expressing
negative regulators. For each direction we computed the Spearman similarity between its steering-induced
change and each perturbation's Perturb-seq signature (11,385 genes, target gene removed), then correlated
that similarity with the perturbed gene's screen score across the 71 targets.

| Direction | ρ with IL-2 screen | ρ with IFN-γ screen | ρ with TNF-α screen |
|---|---|---|---|
| Measured activation signature (reference) | 0.36 (p = 0.002) | 0.48 (p < 0.001) | 0.40 (p = 0.001) |
| Diff-of-means | 0.30 (p = 0.012) | 0.33 (p = 0.006) | 0.29 (p = 0.013) |
| ICA top-10 | 0.30 (p = 0.011) | 0.35 (p = 0.003) | 0.30 (p = 0.012) |
| PCA top-10 | 0.25 (p = 0.035) | 0.24 (p = 0.040) | 0.20 (p = 0.09) |
| PCA top-1 | 0.47 (p < 0.001) | 0.60 (p < 0.001) | 0.51 (p < 0.001) |
| SAE top-10 (mean of 5 seeds) | 0.27 | 0.36 | 0.27 |
| SAE top-1 (mean of 5 seeds) | 0.21 | 0.32 | 0.23 |
| ICA top-1 | 0.16 (p = 0.19) | 0.13 (p = 0.28) | 0.11 (p = 0.38) |
| Random (mean of 6) | −0.13 | −0.11 | −0.09 |
| Logistic probe | −0.59 (p < 0.001) | −0.53 (p < 0.001) | −0.62 (p < 0.001) |

- **The good steering directions pass a causal test they were never tuned on**: diff-of-means and the
  PCA/ICA top-10 combinations make scGPT's predicted expression look more like over-expression of positive
  regulators than of negative regulators, at roughly 60–80 % of the strength of the measured activation
  signature itself. Random directions show no relation.
- **The probe direction fails it outright** (ρ ≈ −0.6): the best *classifier* direction pushes predicted
  expression toward the signatures of *negative* regulators. This is the sharpest evidence in the project
  that reading and writing directions differ.
- PCA top-1 scores highest here despite being a poor steering direction overall (composite 0.14 at layer 9);
  its mean similarity to any perturbation is near zero (0.01), so this is a ranking of small similarities
  and should not be over-read. For SAE rows, per-seed p-values are not combined; only mean ρ is shown.
- **Screen hits as a direct readout are weak, as expected** (regulators need not change at the mRNA level):
  the AUROC for steering up-regulating CRISPRa positive regulators is 0.54–0.56 for diff-of-means (measured
  signature 0.50–0.52; random 0.50); for CRISPRi positive regulators it is 0.63–0.67 (measured 0.60–0.62;
  random 0.48–0.51).
- Limits: 71 targets, chosen by the authors from screen hits; Perturb-seq signatures have no p-values and
  donor identity is not deposited; the readout is scGPT's decoder.
- **Calibration (added after §5.20).** Single random directions reach ρ between −0.5 and +0.6, so the
  p-values in the table are nominal; read the table for its sign pattern, not for significance.

Tables: `tcell_scgpt_L9_schmidt_perturbseq.csv`, `tcell_scgpt_L9_schmidt_screens.csv`.

### 5.13 Second independent transfer dataset: Soskic 2022
Soskic et al. 2022 (106 donors; resting vs anti-CD3/CD28 for 16 h, 40 h or 5 d; same lab as the primary
dataset but different donors and none used for fitting). Directions **and strengths** were fixed on
Cano-Gamez (layer 9) and applied to 3,000 resting Soskic cells; the target is the real Soskic cells of each
timepoint. E in the Cano-Gamez embedding space; "oracle" re-tunes α on Soskic and is not zero-shot.

| Method | E zero-shot 16 h | 40 h | 5 d | E oracle 16 h | 40 h | 5 d | V zero-shot 5 d |
|---|---|---|---|---|---|---|---|
| Diff-of-means | 0.00 | 0.38 | 0.46 | 0.26 | 0.38 | 0.60 | 0.56 |
| ICA top-10 | 0.22 | 0.34 | 0.51 | 0.22 | 0.34 | 0.51 | 0.56 |
| PCA top-10 | 0.14 | 0.34 | 0.47 | 0.19 | 0.34 | 0.47 | 0.54 |
| SAE top-10 (5 seeds) | 0.15 | 0.21 | 0.33 | 0.16 | 0.21 | 0.34 | 0.44 |
| SAE top-1 (5 seeds) | 0.02 | 0.10 | 0.14 | 0.08 | 0.11 | 0.17 | 0.32 |
| ICA top-1 | 0.00 | 0.09 | 0.00 | 0.07 | 0.15 | 0.20 | 0.46 |
| PCA top-1 | 0.02 | 0.03 | 0.08 | 0.02 | 0.03 | 0.08 | 0.23 |
| Logistic probe | 0.00 | 0.05 | 0.14 | 0.03 | 0.05 | 0.14 | 0.18 |
| Random | 0.00 | 0.01 | 0.00 | −0.02 | −0.01 | −0.01 | 0.01 |

- **Zero-shot transfer works when the time scale matches.** For the 5-day target — the same stimulation
  length as the data the directions came from — diff-of-means and the PCA/ICA top-10 combinations move
  unseen donors' resting cells 46–51 % of the way with no re-tuning, and the method ordering of §5.1 is
  reproduced (combinations and diff-of-means > SAE top-10 > single features > random).
- **Effectiveness falls with shorter stimulation** (40 h: 0.34–0.38; 16 h: ≤ 0.22), and at 16 h the
  Cano-calibrated diff-of-means strength overshoots (0.00 zero-shot, 0.26 with a smaller α) — the same
  dose mismatch seen with the 16-h Szabo data (§5.4). The steering directions encode the *5-day* state.
- Agreement with Soskic's measured logFC (V) at 5 d is 0.54–0.56 for the top methods, close to the
  in-distribution value (0.60).
- Caveats: one layer; Soskic's only resting reference is a 16-h unstimulated culture; same laboratory and
  protocol family as the primary dataset, so this is weaker independence than Szabo or Katko.

Tables: `results/eval/tcell_soskic_scgpt/`.

### 5.14 Replication with many donors: Soskic 2022 as a primary dataset
To remove the four-donor limitation, the whole scGPT pipeline was rerun from scratch on Soskic 2022 (resting
vs 5-day anti-CD3/CD28; 40,000 cells): dictionaries fit on **63 train donors**, α chosen on **21 validation
donors**, metrics on **22 test donors** and the reverse (two-fold), layers 5 / 7 / 9. Composite, with a 95 %
interval from a **donor-level bootstrap** (whole donors resampled, 200 draws):

| Method | L5 | L7 | L9 |
|---|---|---|---|
| Diff-of-means | 0.63 [0.62, 0.64] | 0.57 [0.56, 0.58] | 0.64 [0.64, 0.65] |
| PCA top-10 | 0.63 [0.62, 0.64] | 0.59 [0.58, 0.60] | 0.66 [0.65, 0.66] |
| PCA top-1 | 0.56 [0.55, 0.56] | 0.58 [0.57, 0.59] | 0.58 [0.57, 0.59] |
| SAE top-10 (5 seeds) | 0.36 [0.35, 0.37] | 0.34 [0.34, 0.35] | 0.46 [0.45, 0.47] |
| ICA top-10 | 0.35 [0.34, 0.36] | 0.36 [0.35, 0.36] | 0.37 [0.36, 0.38] |
| Logistic probe | 0.27 [0.26, 0.28] | 0.24 [0.23, 0.25] | 0.14 [0.13, 0.15] |
| SAE top-1 (5 seeds) | 0.07 [0.07, 0.08] | 0.09 [0.08, 0.09] | 0.21 [0.20, 0.21] |
| ICA top-1 | 0.02 [0.02, 0.02] | 0.12 [0.11, 0.13] | 0.17 [0.16, 0.17] |
| Random | 0.04 | 0.01 | 0.02 |

SAE clamping (tier 3): clamp-50 0.24 / 0.19 / 0.34, clamp-10 0.21 / 0.08 / 0.31 — below additive SAE top-10
and far below diff-of-means, as on Cano-Gamez.

- **The scGPT headline replicates on an independent dataset with donor-level uncertainty.** Diff-of-means and
  the PCA top-10 combination lead (0.57–0.66, within 0.02 of each other); SAE top-10 reaches 0.34–0.46;
  single SAE features are among the weakest handles (0.07–0.21); the probe direction is poor; random
  directions do nothing. Effectiveness, specificity and validity for diff-of-means (E 0.44–0.58, S 0.81–0.96,
  V 0.54–0.56) are close to the Cano-Gamez values.
- **Donor-to-donor variation is small.** Resampling whole donors moves the composite by about ±0.01, so the
  method differences above (0.06 or more, except diff-of-means vs PCA top-10) hold across donors.
- **Two things differ from Cano-Gamez.** A single PCA feature is almost as good as diff-of-means here
  (0.56–0.59, vs 0.14–0.45 on Cano-Gamez), and ICA is weaker (top-10 0.35–0.37 vs 0.55–0.64). So which
  *linear* decomposition works best is dataset-dependent; the weakness of single SAE features and the
  strength of the supervised direction are not.
- **Feature-level analyses replicate with many donors (tiers 2 and 4).** Feature AUROC predicts steering
  effectiveness for SAE features (Spearman 0.58 / 0.61 / 0.58 at layers 5 / 7 / 9) and less consistently for
  PCA (0.68 / 0.54 / 0.28) and ICA (0.02 / 0.24 / 0.32); gene-set enrichment does not (−0.46 to 0.47, no
  consistent sign). Among features with AUROC > 0.99, effectiveness spans 0.00–0.24 for SAE (n = 6) and
  0.18–0.48 for PCA (n = 4). Steering each program's best-linked feature raises that program in 41–66 % of
  cases (median rank 5–10 of 28). A projection-clamped diff-of-means equals the additive one
  (0.61 / 0.56 / 0.65 vs 0.64 / 0.57 / 0.65).
- Caveats: same laboratory and protocol family as Cano-Gamez; a 80,000-cell subsample of the 713k deposit;
  PCA / ICA are single fits.

Tables: `soskic5d_scgpt_tier1_by_layer.csv`, `soskic5d_scgpt_tier3_by_layer.csv`,
`soskic5d_scgpt_tier1_bootstrap_bydonor.csv`.

### 5.15 Feature-level and intervention-form analyses at every layer, all four models
Tiers 2–4 were run at every analysed layer of Geneformer, TranscriptFormer and UCE (and tier 4 at every
scGPT layer). Cell counts are smaller than tier 1 (400–800 source cells per donor); composites for the three
extra models are hmean(E, S). Tables: `<run>_tier2_*.csv`, `<run>_tier3_by_layer.csv`,
`tier4_projection_clamp_all_models.csv`.

**(a) SAE-native clamping vs additive diff-of-means (composite; SAE = mean of 5 seeds).**

| Model | Intervention | per layer |
|---|---|---|
| Geneformer (L5 / 8 / 11 / 14) | Additive diff-of-means | 0.30 / 0.32 / 0.09 / 0.06 |
| | SAE clamp-10 | 0.58 / 0.57 / 0.58 / 0.54 |
| | SAE clamp-50 | 0.57 / 0.55 / 0.58 / 0.46 |
| | SAE top-10 additive | 0.29 / 0.32 / 0.06 / 0.02 |
| TranscriptFormer (L3 / 5 / 7 / 9) | Additive diff-of-means | 0.67 / 0.85 / 0.80 / 0.87 |
| | SAE clamp-10 | 0.75 / 0.73 / 0.73 / 0.77 |
| | SAE clamp-50 | 0.72 / 0.78 / 0.66 / 0.83 |
| | SAE top-10 additive | 0.75 / 0.81 / 0.75 / 0.78 |
| UCE (L4 / 10 / 16 / 22 / 28) | Additive diff-of-means | 0.65 / 0.57 / 0.71 / 0.77 / 0.73 |
| | SAE clamp-10 | 0.64 / 0.78 / 0.70 / 0.73 / 0.61 |
| | SAE clamp-50 | 0.49 / 0.70 / 0.74 / 0.72 / 0.46 |
| | SAE top-10 additive | 0.67 / 0.64 / 0.67 / 0.73 / 0.56 |

- **Geneformer:** SAE clamping steers at *every* layer (0.54–0.58), including layers 11 and 14 where every
  additive direction fails (≤ 0.17). This is the clearest case in the project of an SAE-based intervention
  outperforming the supervised direction.
- **TranscriptFormer:** SAE clamping beats diff-of-means only at layer 3; at layers 5–9 diff-of-means is
  ahead of the best clamp by 0.04–0.07.
- **UCE:** SAE clamp-10 beats diff-of-means clearly at layer 10 (0.78 vs 0.57) and is within 0.01–0.12
  elsewhere.
- On every model the best SAE feature that *fires in activated cells* is a poor additive handle
  (Geneformer 0.05–0.15, TranscriptFormer 0.24–0.46, UCE 0.03–0.09).

**(b) Is the SAE advantage just the state-dependent form? Projection clamp of linear directions (tier 4).**

| Model | Additive diff-of-means | Projection-clamped diff-of-means | Projection-clamped PCA top-10 |
|---|---|---|---|
| scGPT (L1 / 3 / 5 / 7 / 9 / 11) | 0.57 / 0.61 / 0.61 / 0.61 / 0.68 / 0.58 | 0.55 / 0.55 / 0.61 / 0.62 / 0.69 / 0.58 | 0.36 / 0.57 / 0.55 / 0.13 / 0.08 / 0.23 |
| Geneformer (L5 / 8 / 11 / 14) | 0.30 / 0.32 / 0.09 / 0.06 | 0.25 / 0.33 / 0.03 / 0.00 | 0.30 / 0.38 / 0.29 / 0.10 |
| TranscriptFormer (L3 / 5 / 7 / 9) | 0.67 / 0.85 / 0.79 / 0.87 | 0.67 / 0.86 / 0.80 / 0.86 | 0.52 / 0.65 / 0.64 / 0.80 |
| UCE (L4 / 10 / 16 / 22 / 28) | 0.65 / 0.59 / 0.71 / 0.77 / 0.77 | 0.57 / 0.70 / 0.73 / 0.80 / 0.82 | 0.17 / 0.38 / 0.71 / 0.61 / 0.70 |

  Projection-clamped random directions score ≤ 0.03 everywhere. Making diff-of-means state-dependent changes
  little on scGPT, Geneformer and TranscriptFormer and helps modestly on UCE from layer 10 on (+0.02 to
  +0.11). It does not rescue Geneformer, so the SAE-clamp advantage there comes from the SAE feature basis,
  not from the form of the intervention.

**(c) Association vs control at every layer (tier 2; Spearman across 20 features per dictionary).**

| Model | AUROC → effectiveness (range over layers and PCA / ICA / SAE) | Enrichment → effectiveness | E among features with AUROC > 0.99 |
|---|---|---|---|
| scGPT (6 layers) | 0.16 to 0.87 | −0.65 to 0.51 | 0.00–0.46 (n = 105) |
| Geneformer (4 layers) | −0.31 to 0.79 | −0.21 to 0.15 | 0.00–0.26 (n = 37) |
| TranscriptFormer (4 layers) | 0.26 to 0.92 | −0.34 to 0.46 | 0.10–0.80 (n = 56) |
| UCE (5 layers) | 0.30 to 0.80 | −0.39 to 0.24 | 0.00–0.59 (n = 61) |

  Association with the state label is a moderate predictor of steering effect on every model (median ρ about
  0.6) and never a sufficient one: near-perfectly associated features span almost the whole range of
  effectiveness. Gene-set enrichment strength is unrelated to steering effect on every model (correlations
  scattered around zero).

### 5.16 Model-native expression readouts for Geneformer, TranscriptFormer and UCE
Sections 5.8, 5.10 and 5.10b score the three extra models on E and S only. To give them the same
decoder-based validity metric as scGPT, each model's own pretrained head was exposed as an expression
readout, validated on **unsteered** cells before any steering result was looked at, and tier 1 was re-run
(Geneformer also tier 3) so that V, the three-metric composite, program scores and the CRISPR check could be
computed. E/S-only tables are kept as `*_ES_only.csv`.

| Model | Native readout | Ceiling for V (real activated − resting vs measured logFC) | pbmc3k marker AUROC |
|---|---|---|---|
| scGPT | MVC cell-embedding decoder | 0.62 | 0.98 |
| Geneformer | masked-gene (MLM) head on the final `<cls>` state | 0.58 | 0.98 |
| TranscriptFormer | count head queried with each gene's embedding from the pooled state | 0.59 | 0.98 |
| UCE | binary expression decoder on (gene embedding, cell embedding) | 0.60 | 0.98 |

The ceilings are similar (0.58–0.62), so V is roughly comparable across models; the readouts differ in kind
(expression bins, logits, log-shares, detection probability), so small cross-model differences in V should
not be over-read.

**Three-metric composite hmean(E, S, V), two-fold (V in parentheses for diff-of-means).**

| Method | TranscriptFormer L3 / 5 / 7 / 9 | UCE L4 / 10 / 16 / 22 / 28 | Geneformer L5 / 8 / 11 / 14 |
|---|---|---|---|
| Diff-of-means | 0.57 / 0.71 / 0.67 / 0.74 (V 0.44–0.57) | 0.61 / 0.53 / 0.63 / 0.68 / 0.66 (V 0.46–0.55) | 0.13 / 0.09 / 0.00 / 0.07 (V 0.00–0.11) |
| PCA top-10 | 0.60 / 0.70 / 0.67 / 0.74 | 0.17 / 0.55 / 0.59 / 0.66 / 0.66 | 0.18 / 0.16 / 0.01 / 0.01 |
| ICA top-10 | 0.62 / 0.71 / 0.65 / 0.77 | 0.48 / 0.54 / 0.65 / 0.67 / 0.00 | 0.08 / 0.11 / 0.00 / 0.08 |
| SAE top-10 | 0.64 / 0.64 / 0.66 / 0.66 | 0.62 / 0.55 / 0.59 / 0.58 / 0.48 | 0.17 / 0.20 / 0.01 / 0.02 |
| ICA top-1 | 0.56 / 0.71 / 0.67 / 0.75 | 0.22 / 0.51 / 0.57 / 0.61 / 0.00 | 0.19 / 0.20 / 0.01 / 0.00 |
| PCA top-1 | 0.51 / 0.60 / 0.71 / 0.69 | 0.34 / 0.20 / 0.32 / 0.45 / 0.43 | 0.17 / 0.14 / 0.00 / 0.01 |
| SAE top-1 | 0.49 / 0.58 / 0.54 / 0.45 | 0.56 / 0.53 / 0.50 / 0.41 / 0.29 | 0.20 / 0.23 / 0.06 / 0.03 |
| Logistic probe | 0.29 / 0.42 / 0.54 / 0.35 | 0.43 / 0.42 / 0.39 / 0.35 / 0.36 | 0.10 / 0.01 / 0.11 / 0.10 |
| Random | 0.04 / 0.12 / 0.06 / 0.04 | 0.00 / 0.03 / 0.04 / 0.04 / 0.00 | 0.06 / 0.04 / 0.00 / 0.00 |
| **SAE clamp-10 (Geneformer tier 3)** | | | **0.52 / 0.50 / 0.51 / 0.48** (V 0.39–0.42) |
| SAE clamp-50 (Geneformer tier 3) | | | 0.49 / 0.46 / 0.50 / 0.38 |

- **TranscriptFormer and UCE: steering is valid at the expression level, not just in embedding space.**
  Diff-of-means reaches V of 0.44–0.57 (TranscriptFormer) and 0.46–0.55 (UCE), close to each readout's
  ceiling of about 0.6; random directions give 0.02–0.13. With validity included, the method picture of
  §5.10 / §5.10b is unchanged: diff-of-means and the top-10 combinations lead and are within about 0.05 of
  each other at most layers, single SAE features trail (0.29–0.58), the probe is poor.
- **Geneformer: SAE clamping is valid, additive steering is not.** Clamp-10 reaches V ≈ 0.40 against a
  ceiling of 0.58 and a composite of about 0.50 at every layer, with independent-signature agreement of
  0.25–0.34. Additive diff-of-means stays at V ≤ 0.11 and composite ≤ 0.13. The caveat: clamps also move
  programs that should stay flat more than diff-of-means does (off-target |z| 3.6–4.8 vs 1.2–2.4).
- **SAE clamping and projection clamping with the validity metric (tiers 3–4, three-metric composite).**

| Intervention | TranscriptFormer L3 / 5 / 7 / 9 | UCE L4 / 10 / 16 / 22 / 28 | Geneformer L5 / 8 / 11 / 14 |
|---|---|---|---|
| Additive diff-of-means | 0.57 / 0.71 / 0.67 / 0.74 | 0.61 / 0.53 / 0.63 / 0.68 / 0.67 | 0.13 / 0.09 / 0.00 / 0.07 |
| Projection-clamped diff-of-means | 0.57 / 0.70 / 0.68 / 0.73 | 0.58 / 0.63 / 0.66 / 0.71 / 0.71 | 0.13 / 0.10 / 0.00 / 0.00 |
| Projection-clamped PCA top-10 | 0.46 / 0.52 / 0.54 / 0.69 | 0.13 / 0.39 / 0.62 / 0.55 / 0.61 | 0.24 / 0.24 / 0.12 / 0.06 |
| SAE clamp-10 | 0.65 / 0.59 / 0.64 / 0.64 | 0.58 / 0.67 / 0.58 / 0.55 / 0.50 | 0.52 / 0.50 / 0.51 / 0.48 |
| SAE clamp-50 | 0.61 / 0.62 / 0.59 / 0.68 | 0.48 / 0.63 / 0.62 / 0.55 / 0.38 | 0.49 / 0.46 / 0.50 / 0.38 |
| SAE clamp-1 | 0.46 / 0.49 / 0.50 / 0.40 | 0.57 / 0.53 / 0.52 / 0.45 / 0.19 | 0.43 / 0.25 / 0.36 / 0.25 |
| SAE top-1 that fires in activated cells | 0.15 / 0.00 / 0.06 / 0.10 | 0.10 / 0.09 / 0.03 / 0.03 / 0.03 | 0.14 / 0.01 / 0.04 / 0.04 |
| Projection-clamped random directions | ≤ 0.02 | ≤ 0.02 | ≤ 0.04 |

  SAE clamping carries validity of 0.44–0.54 on TranscriptFormer, 0.37–0.53 on UCE and 0.39–0.42 on
  Geneformer. With validity included the conclusions of §5.15 stand: SAE clamping beats diff-of-means on
  Geneformer at every layer, on UCE at layer 10 (0.67 vs 0.53) and on TranscriptFormer at layer 3 (0.65 vs
  0.57); elsewhere diff-of-means (additive or projection-clamped) is ahead by 0.03–0.21.
- **CRISPR validation on the other models** (Schmidt Perturb-seq similarity vs screen score, IL-2 / IFN-γ /
  TNF-α; same test as §5.12):

| Direction | scGPT L9 | TranscriptFormer L7 | UCE L22 | Geneformer L5 |
|---|---|---|---|---|
| Measured activation signature | 0.36 / 0.48 / 0.40 | 0.37 / 0.49 / 0.40 | 0.36 / 0.49 / 0.39 | 0.36 / 0.48 / 0.39 |
| Diff-of-means | 0.30 / 0.33 / 0.29 | 0.41 / 0.46 / 0.41 | 0.38 / 0.57 / 0.49 | −0.40 / −0.36 / −0.38 |
| SAE top-10 | 0.27 / 0.36 / 0.27 | 0.31 / 0.35 / 0.29 | 0.29 / 0.54 / 0.42 | ≈ 0 |
| Logistic probe | −0.59 / −0.53 / −0.62 | 0.14 / 0.19 / 0.12 | 0.19 / 0.41 / 0.35 | not reported |
| Random | −0.13 / −0.11 / −0.09 | −0.06 / −0.00 / −0.04 | 0.08 / 0.04 / 0.08 | ≈ 0 |

  On TranscriptFormer and UCE, diff-of-means steering resembles over-expression of positive regulators at
  least as strongly as the measured activation signature does. On Geneformer additive diff-of-means is
  *anti*-aligned with the causal reference, consistent with additive steering not working there (the
  Geneformer clamp interventions are not covered by this check).
- **Program-linked features with native readouts** (steer the feature best linked to each of 29 programs):

| Model (layers) | Programs whose own z rises above 2: PCA / ICA / SAE | Median rank of the targeted program: PCA / ICA / SAE |
|---|---|---|
| scGPT (9) | 79 % / 62 % / 69 % | 4.5 / 7 / 4 |
| TranscriptFormer (3, 5, 7, 9) | 69–79 % / 66–79 % / 76–83 % | 5–7 / 4–6.5 / 2.5–4.5 |
| UCE (4, 10, 16, 22, 28) | 69–93 % / 24–83 % / 66–90 % | 3.5–6 / 4.25–13.75 / 3–5 |
| Geneformer (5, 8, 11, 14) | 10–45 % / 3–34 % / 14–31 % | 8.5–20 / 14–21.5 / 14–19.5 |

  On the three models where additive steering works, SAE features give the most specific program control
  (best median rank at 8 of the 9 TranscriptFormer and UCE layers, and at scGPT layer 9). UCE's
  low ICA values come from layer 28, where ICA did not converge. On Geneformer additive program steering
  mostly fails, as expected.
- **Caveats.** (i) UCE's decoder is wired gene-embedding-first, the opposite order to upstream's `predict`
  function, which is never called anywhere in the upstream repository and is at chance on real cells.
  UCE's own training script is unreleased, but the wiring is well supported: the training step of the same
  authors' successor model feeds the decoder gene-first after the gene MLP; a 200-permutation null (gene ↔
  embedding assignment shuffled) gives a maximum marker AUROC of 0.64–0.65 against the observed 0.98 and a
  maximum T-cell ceiling of 0.03 against the observed 0.58–0.60, on both the 33-layer and 4-layer
  checkpoints; and it is the only wiring that beats a gene-frequency prior per cell (in 99.6–99.8 % of
  cells). Details: `docs/uce_decoder_wiring.md`. The head predicts detection, not expression level.
  UCE's conclusions do not depend on this readout: ranking the nine methods by the E/S-only composite and
  by the three-metric composite gives Spearman 0.93–1.00 at every layer, with the same top methods.
  (ii) TranscriptFormer's count head is applied to a mean-pooled
  state it was never trained on; justified empirically only. (iii) Geneformer's `<cls>` readout tracks
  differences between cells and states but not expression within a cell (per-cell Spearman 0.06).
  (iv) The TranscriptFormer native runs use 800 cells per donor (E and S agree with the full-power run to
  within 0.02 and 0.07).

Tables: `*_tier{3,4}_3way_by_layer.csv`, `tcell_{geneformer,uce}_tier1_by_layer.csv`, `tcell_transcriptformer_native_tier1_by_layer.csv`,
`tcell_geneformer_tier3_by_layer.csv`, `*_schmidt_*.csv`, `*_program_features_summary.csv`; validation in
`tcell_geneformer_native_readout_validation.json`, `tf_readout_validation.json`, `uce_decoder_validation.json`.

### 5.17 Naive T cells specifically
The proposal's stated test is steering *naive* T cells toward the activated state. Tier-1 results were
therefore broken down by the source cell's sorted subtype (`scripts/14_subtype_breakdown.py`): effectiveness
of steering naive cells measured against real activated cells that derive from naive cells, and — as a
control for subtype fidelity — against activated cells that derive from memory cells (scGPT, two-fold;
282 / 710 naive resting cells in the two held-out donors).

| Method | Naive → activated-naive, E at L1 / 3 / 5 / 7 / 9 / 11 | Naive → activated-memory (control) |
|---|---|---|
| Diff-of-means | 0.44 / 0.45 / 0.55 / 0.49 / 0.60 / 0.38 | 0.40 / 0.46 / 0.46 / 0.40 / 0.56 / 0.37 |
| PCA top-10 | 0.28 / 0.39 / 0.55 / 0.50 / 0.49 / 0.38 | 0.25 / 0.37 / 0.47 / 0.48 / 0.49 / 0.37 |
| ICA top-10 | 0.32 / 0.38 / 0.45 / 0.53 / 0.51 / 0.51 | 0.29 / 0.42 / 0.38 / 0.43 / 0.44 / 0.55 |
| SAE top-10 | 0.11 / 0.24 / 0.29 / 0.28 / 0.30 / 0.36 | 0.10 / 0.23 / 0.24 / 0.22 / 0.28 / 0.32 |
| SAE top-1 | 0.12 / 0.17 / 0.10 / 0.07 / 0.17 / 0.25 | 0.12 / 0.15 / 0.08 / 0.07 / 0.17 / 0.21 |
| Logistic probe | 0.26 / 0.34 / 0.19 / 0.14 / 0.14 / 0.06 | 0.23 / 0.30 / 0.15 / 0.08 / 0.12 / 0.05 |
| Random | ≤ 0.02 | ≤ 0.02 |

- **Naive cells steer as well as memory cells**, with the same method ordering as the pooled analysis
  (memory → activated-memory for diff-of-means: 0.46 / 0.50 / 0.48 / 0.47 / 0.55 / 0.42). On the 106-donor
  Soskic replication, naive → activated-naive is 0.52 / 0.42 / 0.59 for diff-of-means at layers 5 / 7 / 9,
  0.21–0.33 for SAE top-10 and 0.04–0.13 for single SAE features.
- **Subtype fidelity is only modest.** Steered naive cells end up slightly closer to naive-derived than to
  memory-derived activated cells for diff-of-means at layers 5–9 (+0.04 to +0.09) and for SAE top-10
  (+0.02 to +0.06), but the margin is small and absent at layers 3 and 11: the directions encode
  "activated", with little information about which lineage the activated cell came from.

Table: `tcell_scgpt_subtype_breakdown.csv`, `soskic5d_scgpt_subtype_breakdown.csv`.

### 5.18 ChIP-seq reference data and the 10x Genomics PBMC multiome
**ChIP-seq.** Target-gene sets were built from real ChIP-seq experiments (ChIP-Atlas, hg38, TSS ± 1 kb; top
300 genes by mean binding score over blood-class experiments) for 19 factors: activation (RELA, NFKB1, JUN,
FOS, JUNB, BATF, NFATC1, NFATC2, MYC, STAT5A, STAT5B, IRF4; 4–103 experiments each), resting (FOXO1, TCF7,
LEF1) and controls (CTCF, REST, GATA1, HNF4A). They are nearly independent of the gene sets used elsewhere
(Jaccard 0.00–0.06 with the same factor's CollecTRI regulon; ≤ 0.09 with the matching Hallmark set). KLF2
has no ChIP-Atlas experiments; NFATC1 rests on 4. Write-up: `docs/chipseq_annotation.md`.

- **Annotating features (scGPT layers 5 / 7 / 9).** The top activation features of the dictionaries are
  enriched for MYC, RELA and STAT5B targets on the activated side and TCF7 targets on the resting side;
  control factors are never enriched. AP-1, NFAT and IRF4 targets are *not* enriched on the activated side.
  But the most label-associated random directions show the same pattern, and 69–94 % of random directions
  carry at least one significant ChIP link against 69–80 % of PCA / ICA / SAE features — so, like every
  other annotation tried, ChIP-seq labels features without separating methods.
- **Does ChIP annotation predict control?** No: Spearman between a feature's best ChIP enrichment and its
  steering effectiveness is −0.38 to +0.28, none significant (20 features per dictionary and layer).
- **Steering vs ChIP targets.** In the *measured* resting → activated change (5-day stimulation, held-out
  donor) no activation-factor target set rises above z = 1.4; only TCF7 targets fall (−2.4). So this
  reference is nearly flat and cannot confirm steering. Under diff-of-means and top-10 steering at layer 9,
  RELA / NFKB1 (z 1.1–2.6) and NFATC2 (2.2–3.7) targets rise and TCF7 targets fall (−1.8 to −3.1); AP-1,
  MYC, STAT5 and IRF4 targets do not; random directions raise none; control factors stay at |z| 0.6–1.6.
  Steered profiles follow the decoder's own real-cell contrast more than the measured one.
- **With the Katko multiome (layer 7).** Accessibility of BATF, NFATC2 and JUNB ChIP targets correlates with
  the top PCA and diff-of-means features (within-stratum ρ 0.11–0.14; resting and control sets ≈ 0); every
  random direction also has a significant link.

**10x Genomics PBMC multiome** (11,095 cells, RNA + ATAC, scGPT layer 7, T-cell and PBMC dictionaries;
`docs/multiome_annotation.md` §6).
- Features do track the chromatin state of the expected lineage across cells: the monocyte-associated
  feature correlates with SPI1 / CEBP accessibility (ρ 0.42–0.47) and the T-lineage feature with TCF7 / LEF1 /
  GATA3 accessibility (0.62–0.67). Within a cell type the correlations are small (0.03–0.15).
- Random directions do the same (pooled ρ 0.41–0.45), and 98–100 % of them have significant within-cell-type
  chromatin links with effect sizes at or above PCA / ICA and above SAE.
- So the Katko conclusion replicates on an independent multiome dataset: paired RNA / ATAC data can name what
  a feature tracks but is not evidence that a feature is meaningful, and it does not rank methods.

**Other models (Geneformer layers 5 / 8, TranscriptFormer 3 / 7, UCE 16 / 22; same analyses).**

| | scGPT | Geneformer | TranscriptFormer | UCE |
|---|---|---|---|---|
| Features with ≥ 1 ChIP link: PCA / ICA / SAE | 0.69–0.80 | 0.87–0.88 / 0.75–0.80 / 0.67–0.71 | 0.66–0.77 / 0.65–0.77 / 0.69–0.72 | 0.61–0.66 / 0.70–0.74 / 0.65–0.70 |
| … random directions | 0.76–0.90 | 0.78–0.90 | 0.76–0.90 | 0.68–0.75 |
| Spearman(ChIP enrichment, steering E) | −0.38 to 0.28, n.s. | −0.28 to 0.28, n.s. | −0.36 to 0.24, n.s. | −0.22 to 0.20, n.s. (one of six: 0.60, uncorrected) |
| 10x PBMC: T-lineage feature vs TCF7 / LEF1 / GATA3 accessibility (pooled ρ) | 0.64–0.67 | 0.56–0.65 | 0.56–0.63 | 0.46–0.57 |
| 10x PBMC: random directions with a significant lineage link | 100 % | 98–100 % | 99–100 % | 95–100 % |

  The same factors annotate the top activation features on every model (MYC, RELA, STAT5B on the activated
  side; TCF7 on the resting side; controls ≈ 0), random directions pass at the same rate everywhere, and ChIP
  enrichment does not predict steering on any model (17 of 18 tests non-significant). Tables:
  `results/chipseq/cross_model_summary.csv`, `results/multiome/pbmc10x_cross_model_summary.csv`; figures
  `chipseq_cross_model`, `multiome_pbmc10x_cross_model`.

Caveats: ChIP-seq sets come mostly from cell lines under other conditions, and promoter binding is not
regulation; one layer per model for the multiome parts; no PBMC-trained dictionaries exist for the three
extra models, so their 10x analysis uses T-cell dictionaries. Figures: `chipseq_steering_targets`,
`multiome_pbmc10x_summary`; tables under `results/chipseq/` and `results/multiome/pbmc10x_*/`.

### 5.19 Other SAE architectures
To check that the SAE results are not specific to TopK, four further architectures were implemented with the
same interface (`src/scsteer/sae_variants.py`), validated, and run through the same selection, tier-1
steering and tier-3 clamping (2,048 latents, 5 seeds each; `scripts/15_fit_sae_variants.py`,
`scripts/17_sae_architectures_table.py`):

| Architecture | Sparsity mechanism | Planted-feature recovery (3 seeds) |
|---|---|---|
| TopK | keep the k largest activations per token | 100 % |
| BatchTopK (used by Pedrocchi et al.) | keep k × batch activations per batch; learned threshold at inference | 99–100 % |
| L1 ReLU | L1 penalty, coefficient chosen by a full-length sweep to match 32 active latents | 100 % |
| JumpReLU | learned per-latent thresholds, L0 penalty with straight-through gradients | 97–98 % |
| Gated | separate gate and magnitude paths with an auxiliary loss | 97–98 % |

(Planted test: 128 directions in 64 dimensions; fraction recovered at cosine > 0.9. L1, JumpReLU and Gated
needed about five times the TopK training length.) Held-out unexplained variance on scGPT is 0.07–0.11 for
all five at 30–32 active latents, with no dead latents.

**scGPT** (three-metric composite, layers 5 / 7 / 9, mean of 5 seeds; SD is typically 0.02–0.15):

| Intervention | TopK | BatchTopK | L1 | JumpReLU | Gated |
|---|---|---|---|---|---|
| Single SAE feature | 0.18 / 0.11 / 0.26 | 0.24 / 0.20 / 0.26 | 0.17 / 0.10 / 0.23 | 0.08 / 0.14 / 0.37 | 0.25 / 0.10 / 0.18 |
| Top-10 features, additive | 0.41 / 0.39 / 0.43 | 0.41 / 0.40 / 0.45 | 0.41 / 0.28 / 0.35 | 0.42 / 0.35 / 0.48 | 0.44 / 0.45 / 0.49 |
| Clamp 10 features | 0.41 / 0.47 / 0.27 | 0.42 / 0.40 / 0.31 | 0.39 / 0.19 / 0.12 | 0.43 / 0.44 / 0.52 | 0.44 / 0.52 / 0.51 |
| Clamp 50 features | 0.50 / 0.43 / 0.39 | 0.42 / 0.37 / 0.42 | 0.41 / 0.28 / 0.17 | 0.37 / 0.48 / 0.52 | 0.44 / 0.27 / 0.40 |
| Diff-of-means (reference) | 0.61 / 0.61 / 0.68 | | | | |

- **On scGPT no SAE architecture changes the conclusion.** The best SAE intervention of any architecture
  reaches 0.52 (JumpReLU or Gated, clamping, layers 7–9) against 0.61–0.68 for diff-of-means, and a single
  SAE feature never exceeds 0.37. JumpReLU and Gated are the strongest at layer 9 (0.48–0.52 vs 0.27–0.45
  for TopK / BatchTopK); L1 is the weakest at layers 7 and 9.

**Other models** (all five architectures, 5 seeds each; three-metric composite with each model's native
readout):

| Model (layers) | Intervention | TopK | BatchTopK | L1 | JumpReLU | Gated | Diff-of-means |
|---|---|---|---|---|---|---|---|
| Geneformer (5 / 8) | Clamp 10 | 0.52 / 0.50 | 0.53 / 0.50 | 0.50 / 0.49 | 0.46 / 0.52 | 0.55 / 0.51 | 0.13 / 0.09 |
| | Clamp 50 | 0.49 / 0.46 | 0.48 / 0.46 | 0.51 / 0.51 | 0.51 / 0.51 | 0.53 / 0.49 | |
| | Top-10 additive | 0.17 / 0.20 | 0.13 / 0.16 | 0.12 / 0.16 | 0.12 / 0.21 | 0.09 / 0.20 | |
| TranscriptFormer (3 / 7) | Clamp 10 | 0.65 / 0.64 | 0.64 / 0.65 | 0.65 / 0.59 | 0.62 / 0.61 | 0.65 / 0.53 | 0.57 / 0.67 |
| | Top-10 additive | 0.64 / 0.66 | 0.63 / 0.68 | 0.64 / 0.65 | 0.59 / 0.65 | 0.63 / 0.60 | |
| | Single feature | 0.49 / 0.54 | 0.47 / 0.58 | 0.57 / 0.54 | 0.48 / 0.59 | 0.48 / 0.57 | |
| UCE (16 / 22) | Clamp 10 | 0.58 / 0.55 | 0.61 / 0.58 | 0.34 / 0.27 | 0.59 / 0.33 | 0.62 / 0.59 | 0.63 / 0.68 |
| | Clamp 50 | 0.62 / 0.55 | 0.61 / 0.57 | 0.49 / 0.45 | 0.53 / 0.22 | 0.60 / 0.55 | |
| | Top-10 additive | 0.59 / 0.58 | 0.59 / 0.62 | 0.51 / 0.55 | 0.55 / 0.24 | 0.60 / 0.63 | |

Held-out unexplained variance is similar across architectures within a model (Geneformer 0.18–0.23,
TranscriptFormer 0.12–0.15, UCE 0.25–0.27 except L1 at 0.35), at 31–36 active latents.

- **Geneformer:** the SAE-clamping advantage holds for all five architectures (0.46–0.55 vs 0.09–0.13 for
  diff-of-means); it is a property of clamping SAE features, not of one SAE design.
- **TranscriptFormer:** all five architectures are competitive with diff-of-means — ahead of it at layer 3
  (0.59–0.65 vs 0.57) and level with or slightly behind it at layer 7 (best 0.68 vs 0.67).
- **UCE:** TopK, BatchTopK and Gated stay within 0.01–0.13 of diff-of-means; L1 is clearly worse, and
  JumpReLU is comparable at layer 16 but collapses at layer 22 (0.22–0.33).
- Across all architectures and models, the best SAE feature that *fires in activated cells* is a poor
  additive handle (≤ 0.37, usually < 0.15).
- **Overall:** which SAE architecture is used changes little. Differences between architectures (mostly
  within 0.05) are much smaller than differences between models, with two exceptions on UCE (L1, and
  JumpReLU at one layer).
- Not covered: wider dictionaries for the non-TopK architectures.

Tables: `sae_architectures_all_models.csv`, `sae_architectures_fit_quality.csv`,
`sae_planted_validation.json`; figure `sae_architectures_all_models`; tests `tests/test_sae_variants.py`.

### 5.20 External validation with the 106-donor dictionaries
The CRISPR, ChIP-seq and multiome analyses were repeated with dictionaries and steering directions learned
on Soskic 2022 (63 train donors; α and metrics on 21 + 22 held-out donors) instead of the four-donor
Cano-Gamez data. Write-up: `docs/soskic_external_validation.md`; table
`soskic5d_external_validation_summary.csv`.

| Analysis | Four donors | 106 donors | Replicates? |
|---|---|---|---|
| CRISPR, diff-of-means (ρ with IL-2 / IFN-γ / TNF-α screen, layer 9) | 0.30 / 0.32 / 0.29 | 0.25 / 0.21 / 0.20 | yes, weaker |
| CRISPR, PCA top-10 | 0.25 / 0.24 / 0.20 | 0.30 / 0.35 / 0.31 | yes |
| CRISPR, logistic probe | −0.59 / −0.53 / −0.62 | −0.50 / −0.61 / −0.66 | yes |
| CRISPR, SAE top-10 | 0.27 / 0.36 / 0.27 | 0.15 / 0.02 / 0.02 | **no** |
| CRISPR, random directions (mean) | −0.13 / −0.11 / −0.09 | 0.00 / −0.06 / −0.02 | yes |
| ChIP targets under diff-of-means steering (RELA / NFKB1 / NFATC2 / TCF7 z, layer 9) | 2.6 / 2.4 / 3.7 / −3.1 | 2.1 / 3.6 / 2.0 / −2.9 | yes |
| ChIP targets under SAE top-10 steering (RELA / NFATC2 z) | 1.2 / 2.2 | 0.1 / −0.1 | **no** |
| ChIP enrichment predicts steering (Spearman) | −0.38 to 0.28, n.s. | −0.31 to 0.32, n.s. | yes (no relation) |
| Random directions pass ChIP annotation as often as learned features | 0.69–0.94 vs 0.69–0.80 | 0.31–0.69 vs 0.46–0.60 | yes |
| Katko: top features whose strongest motif is AP-1 | 10 of 11 | 11 of 11 | yes |
| Katko: random directions with a significant chromatin link | 100 % | 100 % | yes |
| 10x PBMC: T-lineage feature vs lineage-TF accessibility (ρ) | 0.61–0.70 | 0.62–0.66 | yes |

- **What replicates:** every multiome conclusion; the "annotation does not separate methods or predict
  control" conclusion for ChIP-seq; and the CRISPR and ChIP steering checks for diff-of-means, PCA top-10 and
  the (negative) probe direction.
- **What does not:** SAE directions fail the CRISPR and ChIP steering checks on the 106-donor data (ρ ≈ 0;
  target sets flat), and the single-feature PCA / ICA rows swap between datasets. The factor pattern in ChIP
  annotation also shifts (FOXO1 rather than TCF7 on the resting side; weaker RELA / MYC).
- **Correction to §5.12.** Individual random directions reach CRISPR correlations between −0.5 and +0.6 on
  either dataset, so the nominal p-values in §5.12 are not calibrated. What the CRISPR test supports is the
  *sign pattern*, replicated on two datasets and three models: diff-of-means and top-10 PCA steering resemble
  over-expression of positive regulators, the probe direction resembles negative regulators, and random
  directions average to zero. It does not support fine ranking of methods.
- Caveats: same laboratory as Cano-Gamez; the isotropic random directions are the same vectors in both
  runs; the ChIP annotation uses a smaller gene universe on Soskic.

### 5.21 Remaining analysis families on Geneformer, TranscriptFormer and UCE
The analyses that had been run for scGPT only — diverse cell types, transfer to independent datasets, the
106-donor replication, atlas-trained dictionaries, cell-level dictionaries and the random-initialisation
control — were run for the other three models (two layers each; three-metric composite with each model's
native readout; `scripts/18_extra_tables.py`, tables `all_models_extra_*.csv`; write-ups
`docs/{geneformer,transcriptformer,uce}_extra_analyses.md`). A coverage audit of result files per model and analysis is in
`results/report/coverage_audit.csv` (`scripts/19_audit_matrix.py`).

**(a) Diverse cell types: interferon response in PBMCs** (composite; scGPT layers 7 / 11 for reference).

| Method | scGPT | TranscriptFormer L3 / 7 | UCE L16 / 22 | Geneformer L5 / 8 |
|---|---|---|---|---|
| Diff-of-means | 0.42 / 0.51 | 0.60 / 0.59 | 0.60 / 0.64 | 0.02 / 0.09 |
| PCA top-10 | 0.41 / 0.50 | 0.45 / 0.60 | 0.60 / 0.63 | 0.00 / 0.08 |
| SAE top-10 | 0.43 / 0.42 | 0.60 / 0.52 | 0.53 / 0.53 | 0.00 / 0.01 |
| SAE top-1 | 0.40 / 0.25 | 0.43 / 0.38 | 0.36 / 0.32 | 0.00 / 0.00 |
| SAE clamp-10 (Geneformer) | | | | 0.02 / 0.03 |
| Random | 0.03 / 0.00 | 0.03 / 0.02 | 0.02 / 0.06 | 0.02 / 0.02 |

- On TranscriptFormer and UCE a single global interferon direction steers every scorable cell type
  (diff-of-means per-type effectiveness 0.58–0.92 on TranscriptFormer layer 7, 0.38–0.82 on UCE layer 22;
  random ≤ 0.05), and SAE top-10 is within 0.00–0.11 of diff-of-means — as on scGPT.
- On Geneformer nothing steers the interferon response (composite ≤ 0.15 for every additive and clamped
  intervention, per-type effectiveness 0.04–0.14). The SAE-clamping advantage seen for T-cell activation
  does not carry over to this program.

**(b) Transfer of Cano-Gamez directions to independent datasets** (one layer per model; effectiveness at the
Cano-Gamez strength / at the best strength on the target).

| Direction | Szabo blood | Soskic 16 h | Soskic 40 h | Soskic 5 d |
|---|---|---|---|---|
| scGPT diff-of-means | 0.00 / 0.29 | 0.00 / 0.26 | 0.38 / 0.38 | 0.46 / 0.60 |
| TranscriptFormer diff-of-means | 0.00 / 0.42 | 0.46 / 0.54 | 0.68 / 0.68 | 0.86 / 0.86 |
| TranscriptFormer SAE top-10 | 0.00 / 0.42 | 0.39 / 0.42 | 0.54 / 0.54 | 0.69 / 0.69 |
| UCE diff-of-means | 0.00 / 0.29 | 0.00 / 0.22 | 0.27 / 0.31 | 0.48 / 0.49 |
| UCE SAE top-10 | 0.00 / 0.26 | 0.00 / 0.17 | 0.17 / 0.24 | 0.42 / 0.43 |
| Geneformer diff-of-means | 0.00 / 0.00 | 0.00 / 0.02 | 0.00 / 0.08 | 0.05 / 0.13 |
| Geneformer SAE clamp-10 | 0.00 / 0.22 | 0.23 / 0.24 | 0.36 / 0.37 | 0.49 / 0.49 |
| Random (any model) | ≤ 0.02 | ≤ 0.02 | ≤ 0.05 | ≤ 0.08 |

- The scGPT pattern holds on every model: directions transfer zero-shot to the matching 5-day Soskic
  timepoint, effectiveness falls with shorter stimulation, and on the 16-hour Szabo data the Cano-Gamez
  strength overshoots while a re-tuned strength recovers the effect.
- On Geneformer the transferable intervention is SAE clamping (0.49 at 5 days), not diff-of-means (0.05).

**(c) Replication on 106 donors** (Soskic 2022; 63 / 21 / 22 donors; composite at the two layers).

| Method | scGPT L7 / 9 | TranscriptFormer L3 / 7 | UCE L16 / 22 | Geneformer L5 / 8 |
|---|---|---|---|---|
| Diff-of-means | 0.57 / 0.64 | 0.60 / 0.73 | 0.68 / 0.74 | 0.09 / 0.10 |
| PCA top-10 | 0.59 / 0.66 | 0.62 / 0.73 | 0.67 / 0.73 | 0.07 / 0.09 |
| SAE top-10 | 0.34 / 0.46 | 0.55 / 0.43 | 0.48 / 0.47 | 0.19 / 0.18 |
| SAE top-1 | 0.09 / 0.21 | 0.45 / 0.26 | 0.06 / 0.06 | 0.20 / 0.21 |
| SAE clamp-10 | 0.08 / 0.31 | 0.48 / 0.45 | 0.43 / 0.41 | 0.46 / 0.38 |
| SAE clamp-50 | 0.19 / 0.34 | 0.52 / 0.56 | 0.60 / 0.58 | 0.39 / 0.41 |
| Random | 0.01 / 0.02 | 0.08 / 0.17 | 0.00 / 0.00 | 0.06 / 0.02 |

- **Replicates on every model:** diff-of-means (and its PCA top-10 reconstruction) is the strongest additive
  direction wherever additive steering works; on Geneformer additive steering fails and SAE clamping works
  (0.38–0.46 vs 0.09–0.10). Donor-level bootstrap intervals are about ±0.02 (TranscriptFormer, UCE,
  Geneformer tier 1).
- **Does not replicate:** the "SAEs are competitive with diff-of-means" finding on TranscriptFormer and UCE
  weakens with 106 donors — SAE top-10 is 0.05–0.30 below diff-of-means there (vs within about 0.05–0.10 on
  Cano-Gamez), though clamping 50 SAE features stays closer (0.08–0.17 below). So across models and
  datasets the more robust statement is that SAE interventions do not beat diff-of-means where additive
  steering works. These runs used fewer tokens per cell than the Cano-Gamez ones, which may contribute.

**(d) Atlas-trained dictionaries** (scBaseCount 244k subsample; in-distribution → atlas composite, one layer).

| Method | scGPT L7 | TranscriptFormer L7 | UCE L22 | Geneformer L5 |
|---|---|---|---|---|
| PCA top-10 | 0.64 → 0.42 | 0.67 → 0.40 | 0.66 → 0.50 | 0.18 → 0.17 |
| ICA top-10 | 0.64 → 0.41 | 0.65 → 0.54 | 0.67 → 0.51 | 0.08 → 0.12 |
| SAE top-10 | 0.39 → 0.38 | 0.66 → 0.43 | 0.58 → 0.32 | 0.17 → 0.07 |
| SAE top-1 | 0.11 → 0.14 | 0.54 → 0.19 | 0.41 → 0.06 | 0.20 → 0.21 |
| SAE clamp-10 (Geneformer) | | | | 0.52 → 0.32 |
| Diff-of-means (reference) | 0.61 | 0.67 | 0.68 | 0.13 |

  Atlas-trained dictionaries steer worse than in-distribution ones on every model (where steering works at
  all), and never reach diff-of-means — the scGPT conclusion, more strongly. TranscriptFormer's atlas
  extraction used a subset of the atlas cells because of its speed.

**(e) Controls** (one layer per model).

| | scGPT | TranscriptFormer | UCE | Geneformer |
|---|---|---|---|---|
| Cell-level dictionaries: PCA top-1 / ICA top-1 / diff-of-means | 0.68 / 0.68 / 0.61 | 0.70 / 0.71 / 0.68 | 0.66 / 0.65 / 0.68 | 0.12 / 0.14 / 0.14 |
| Random init: best SAE-feature AUROC, pretrained → untrained | 1.00 → 0.61 | 1.00 → 0.71 | 1.00 → 0.65 | 1.00 → 0.63 |
| Random init: SAE features with AUROC > 0.9, pretrained → untrained | 70 → 0 | 74 → 0 | 29 → 0 | 19 → 0 |
| Random init: SAE features passing the enrichment test, untrained | 68 % | 47 % | 68 % | 58 % |

- Cell-level single PCA / ICA features match diff-of-means on TranscriptFormer and UCE as on scGPT (on
  Geneformer additive steering fails regardless).
- On every model, activation-tracking SAE features depend on pretraining, yet about half to two-thirds of
  the features of an untrained network still pass the gene-set-enrichment test. One difference: a single
  PCA or ICA feature of the untrained UCE and TranscriptFormer still separates the states (AUROC 0.91–0.96),
  consistent with the sequence-length / gene-count confound noted for those models.

Caveats: two layers (or one) per model; reduced token budgets on these runs (disk); megakaryocytes and, for
some models, dendritic cells have too few PBMC cells to score; on TranscriptFormer, PBMC cells do not hit the
sequence cap (median 504–527 genes) whereas 63 % of activated Soskic cells do.

## 6. Answers to the reviewer's five points
1. **Metrics:** §3.5 — E (energy distance to real activated cells), S (class-balanced cell-type
   preservation), V (Spearman with measured logFC), harmonic-mean composite, plus program-level and
   independent-signature scores.
2. **Programs and feature links:** programs are a priori gene sets; links are within-condition correlation
   with program scores plus gene-loading enrichment (§3.3). We started with the small, interpretable
   Cano-Gamez activation dataset as suggested.
3. **Multiome:** used to annotate features with motif/regulon accessibility; it names features (AP-1) but
   does not discriminate methods (§5.6).
4. **Other programs / cell types:** interferon response across 8 PBMC cell types and 29 program-linked
   features, including metabolic programs (§5.5).
5. **Circularity:** co-programs with activation genes removed, independent RNA and ATAC signatures, and
   cross-dataset transfer (§5.4).

## 7. Limitations
- **Donors.** The primary dataset has four donors (2 train / 1 / 1; the test donor has only 282 resting naive
  cells). The headline, SAE clamping, feature-level tiers and the external-validation analyses were all
  repeated with 63 / 21 / 22 donors from Soskic 2022 (§5.14, §5.20); SAE directions did not pass the CRISPR
  and ChIP steering checks there. PCA / ICA / diff-of-means rows are single fits without a seed
  distribution.
- **Easy contrast.** Resting vs 5-day-activated cells are almost perfectly separable (even some random
  directions reach AUROC 0.95), so AUROC saturates and ties among top features are broken by noise. All
  resting cells come from one 10x batch, so part of the contrast may be batch.
- **Metric revisions** were made during development (§3.5); the second was post hoc.
- **Readout is the model's own decoder.** V and program scores measure what scGPT predicts, not what cells
  would do. Decoder predictions for unexpressed genes are uncalibrated; only differences are used.
- **Steering is off-distribution by construction.** Additive steering applies the same vector at every
  token; state-dependent variants (SAE clamping, projection clamping) were tested on all four models and
  position-restricted variants (`<cls>` only, gene tokens only) on Geneformer (§5.8, §5.15).
- **SAE scope.** Five architectures on all four models (§5.19) and three widths for TopK (2,048
  in-distribution; up to 16,384 on the atlas; §5.9).
- **Program-feature test** selects features with the gene set it then evaluates (§5.5).
- **Multiome** used a from-scratch chromVAR-style implementation that was not validated against chromVAR,
  one layer and one subsample; Katko QC and naive/memory labels are ours and low-confidence.
- **Model dependence.** Every analysis family was run on all four models (§1b audit), but scGPT has more
  layers and atlas scales, and the unsupervised-method ordering differs by model and, for SAEs, by dataset
  (§5.21). The native readouts of the three extra models rest on empirical validation, and their
  resting-vs-activated contrast is confounded by sequence length or distinct-gene count (controlled for
  TranscriptFormer at one layer only).
- **Atlas arm.** The full human scBaseCount release was processed by streaming for scGPT (a 23 M-token
  sample per layer, layers 7 and 9); the other three models use the 244k subsample at one layer.
- **Not exhaustive:** non-TopK SAE architectures were run at one width (2,048 latents).

## 8. Reproducing
```bash
# data: see data/README.md (scripts/data/*)
sbatch --job-name=ex_tcell scripts/slurm/gpu.sbatch scripts/01_extract.py --dataset tcell --tok_per_cell 96 --n_val 8000 --n_test 8000
scripts/run_pipeline.sh tcell_scgpt tcell "1 3 5 7 9 11" token "1" "--indep szabo2019_blood_CD4_act_vs_rest.csv"
# tiers 2/3, transfer, PBMC, controls: same scripts with --tier / --dict_run / --ref_run / --subset (see REPORT §3.4)
PYTHONPATH=src python scripts/08_report.py     # tables + figures -> results/report/
```
Literature review: `docs/literature.md`.
