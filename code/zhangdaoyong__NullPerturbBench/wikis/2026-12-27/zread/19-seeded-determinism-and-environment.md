

This page explains how NullPerturbBench guarantees that every random decision in the six-stage pipeline — from patient-balanced cell sampling to 1,000-resample bootstrap confidence intervals — can be reproduced exactly, and how the software environment is specified so that other researchers can re-run the analysis. The core design is simple and deliberate: one fixed seed literal (`SEED = 20261119`) shared across the three stochastic stages, one explicitly-created NumPy generator per script, deterministic-by-construction algorithms everywhere else, and machine-readable "provenance" metadata written into every output artifact.

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L40-L46), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L43-L53), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L278-L282)

## The Reproducibility Model: Three Layers

Reproducibility in this repository rests on three cooperating layers. **Layer 1 — seeded randomness**: any operation that *must* sample (cell subsampling, null gene picking, bootstrap resampling, tensor-factor initialization) draws from a `np.random.default_rng(SEED)` generator, so the entire sequence of random draws is a fixed, replayable chain. **Layer 2 — determinism by construction**: everything that *can* avoid randomness does — the statistics in Stages 1 and 4 are closed-form (Mann–Whitney U, Spearman, OLS), the pcNet uses an exact Gram-downdate formulation, and Stage 6 renders figures headlessly with the `Agg` backend. **Layer 3 — the environment contract**: `requirements.txt` floors the scientific stack, model checkpoints live at a fixed cache path, and each script fails fast with an explicit message if a required public dataset is missing.

The concept map below shows how the single seed literal flows into each stage's generator, which sampling decisions it controls, and where the seed context is recorded in output artifacts:

```mermaid
flowchart TD
    SEED["SEED = 20261119<br/>shared literal"] --> RNG2["Stage 2:<br/>np.random.default_rng(SEED)"]
    SEED --> RNG3["Stage 3:<br/>np.random.default_rng(SEED)"]
    SEED --> RNG5["Stage 5:<br/>np.random.default_rng(SEED)"]
    RNG2 --> S2A["Patient-balanced pools:<br/>centroids, 450-cell core, OE subset"]
    RNG2 --> S2B["115 rank-matched nulls:<br/>40 single + 25 combo2 + 25 combo3 + 25 OE"]
    RNG3 --> S3A["10 pcNet subsamples (n=500)"]
    RNG3 --> S3B["CP-ALS factor init A, B, C"]
    RNG3 --> S3C["1,000 matched null KOs<br/>(100 per perturbation)"]
    RNG5 --> S5A["B=1000 bootstrap resamples<br/>mean diffs + Spearman CIs"]
    S2A --> O2["gf_perturbation_summary.json<br/>'_meta' spec block"]
    S3A --> O3["st_perturbation_summary.json<br/>'_meta' algorithm + p_min_floor"]
    S5A --> O5["uncertainty_meta_summary.json<br/>records seed & n_bootstrap"]
```

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L267-L271), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L167-L170), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L278-L283)

## One Seed Constant, Three Stages

The literal `SEED = 20261119` appears as a module-level constant in Stage 2 and Stage 3, and as a default function parameter in Stage 5. Rather than setting a legacy global state (e.g., `np.random.seed(...)`), each script instantiates a **modern NumPy `Generator`** with `np.random.default_rng(SEED)` inside `main()` and passes it explicitly as an `rng` argument to every sampling helper. This "explicit generator" style has two beginner-friendly consequences: there is no hidden global mutable state that another library could silently reseed, and reading any function signature tells you immediately whether it performs random work.

The table below inventories every generator instantiation point in the pipeline:

| Stage | File | Instantiation | Scope |
|---|---|---|---|
| 2 | `02_geneformer_epithelial_perturb.py` | `rng = np.random.default_rng(SEED)` in `main()` | Single generator drives all Stage 2 sampling in call order |
| 3 | `03_sctenifold_epithelial_benchmark.py` | `rng = np.random.default_rng(SEED)` in `main()` | Drives cell balancing, pcNet subsampling, and null KO picks |
| 3 | `03_sctenifold_epithelial_benchmark.py` | `rng_c = np.random.default_rng(seed)` in `cp_als_tensor_denoise()` | Dedicated generator for CP factor initialization |
| 5 | `05_diagnostics_and_consistency.py` | `rng = np.random.default_rng(seed)` with `seed=20261119` default | Drives all bootstrap resampling sequentially |
| 1, 4, 6 | — | none | No random number generator exists at all |

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L40-L40), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L269-L269), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L43-L43), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L90-L97), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L278-L282)

> [!TIP]
> Because each stage consumes **one generator instance sequentially**, the exact order of draws matters: inserting or removing a single `rng.choice(...)` call anywhere in a script shifts every subsequent random sample downstream. When modifying the code, expect that even a "harmless" extra draw will change which cells and null genes are selected — the pipeline remains reproducible, but it reproduces a *different* valid draw sequence.

## Where Randomness Enters: The Sampling Inventory

Randomness is confined to sampling decisions that genuinely require it — choosing *which* biological entities enter an analysis — never to the analysis math itself. Stage 2's helper `patient_balanced_subsample()` implements round-robin selection across patients after `rng.shuffle()`-ing each patient's cell list, guaranteeing both patient balance and seed determinism. This single helper is reused for the Normal/TNBC reference centroids (200 cells each), the 450-cell ER+ Core Pool (50 cells × 9 patients via `rng.choice`), the 180-cell rank-1 overexpression subset, and the two secondary JAK-target pools.

| Stage 2 sampling decision | Mechanism | Code location |
|---|---|---|
| Patient shuffle inside balancing | `rng.shuffle(by_pat[p])` | [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L137-L158) |
| Reference centroids (Normal / TNBC, 200 each) | `patient_balanced_subsample(..., rng)` | [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L309-L318) |
| 450-cell Core Pool (50/patient × 9) | `rng.choice(p_idx, size=k, replace=False)` | [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L325-L333) |
| 180-cell OE subset | `patient_balanced_subsample(..., rng)` | [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L369-L370) |
| Secondary JAK2 / JAK1+JAK2 pools | `patient_balanced_subsample(..., rng)` | [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L405-L416) |
| 40 single-deletion null genes | `rng.choice(bg_single, size=40, replace=False)` | [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L480-L497) |
| 25 combo2 null pairs (rejection sampling, ≤5,000 tries) | `rng.choice(bg_combo, size=2)` + eligibility filter | [02_geneformer_epithelial_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L499-L519) |
| 25 combo3 null triples (rejection sampling, ≤10,000 tries) | `rng.choice(bg_combo, size=3)` + eligibility filter | [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L523-L545) |
| 25 rank-1 OE null genes | `rng.choice(oe_pool, size=25, replace=False)` | [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L547-L563) |

Stage 3 follows the identical pattern with three stochastic operations: patient-balanced assembly of the 1,000-cell ER+ GRN sample (`rng.shuffle` round-robin), ten random 500-cell subsamples for the pcNet ensemble (`rng.choice(..., replace=False)`), and the null-calibration loop that draws 100 out-degree-matched random knockouts per perturbation — 1,000 manifold alignments in total — via `rng.choice(cands)`. A notable subtlety: the combo-null loops use **rejection sampling** (draw → check co-occurrence eligibility → retry), so the number of RNG calls per null varies, yet the whole draw sequence still replays exactly because it is seeded.

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L446-L471), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L568-L589), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L184-L205), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L227-L238), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L330-L368)

## Determinism by Construction: Stages 1, 4, and 6

Three of the six stages contain **no random number generator at all**, which the import blocks confirm: Stage 1 imports only deterministic numerical libraries, and Stage 4's imports (`json`, `os`, `h5py`, `numpy`, `pandas`, `scipy`) likewise contain no `random` module. Stage 1's inference rests on rank-based Mann–Whitney U tests with Benjamini–Hochberg FDR correction, and Stage 4 performs pure LINCS L1000 parsing plus Spearman/Mann–Whitney comparisons — both mathematically deterministic given identical inputs. Stage 6 renders publication figures through Matplotlib's non-interactive `Agg` backend with a fixed `rcParams` block (fonts, sizes, 300 dpi), so figure output depends only on the derived CSV/JSON tables from Stages 1–5.

Where numerical ambiguity *could* arise, the code removes it explicitly:

| Technique | Where | Guarantee provided |
|---|---|---|
| Stable token-rank sorting: `np.argsort(-norm_vals, kind="stable")` | Stage 2 tokenizer | Equal expression values always receive identical token ranks, so token sequences are tie-break-free |
| Inference-only forward passes: `@torch.no_grad()` + `.eval()` | Stage 2 encoder | No dropout or stochastic layers; fixed pretrained weights yield fixed embeddings |
| Exact Gram-downdate pcNet (documented as equivalent to per-gene SVD to `< 1e-8`) | Stage 3 GRN construction | Deterministic regression weights without randomized SVD |
| CP-ALS initialized from the dedicated seeded generator | Stage 3 tensor denoising | The stochastic *initialization* of alternating least squares is seeded |
| Laplacian eigensolve with `tol=1e-11, maxiter=1500` (no explicit start vector) | Stage 3 manifold alignment | Tight convergence tolerance makes the dRegulation output insensitive to the solver's default internal initialization |
| Headless `Agg` backend + fixed `rcParams` | Stage 6 figures | Bit-stable rendering pipeline driven only by input tables |

Sources: [01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L14-L23), [01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L82-L99), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L19-L24), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L9-L42), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L60-L75), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L78-L105), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L67-L87), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L148-L149)

## Bootstrap Statistics and Seed Provenance Records

Stage 5 is where seeded determinism matters most for *reported uncertainty*: all bootstrap confidence intervals are computed by a single `rng` created inside `compute_uncertainty_and_meta(seed=20261119, B=1000)` and consumed strictly in call order. The helpers `_boot_diff()` and `_boot_spearman()` resample indices with `rng.integers(...)`, so every percentile interval (mean-difference CIs for epithelial and LINCS comparisons; Spearman ρ CIs for cross-method and inductive-bias correlations) replays identically on re-run. Importantly, the seed itself is written into the output: `uncertainty_meta_summary.json` stores `"seed"` and `"n_bootstrap"` fields, making each published interval self-describing.

Stage 2 and Stage 3 follow the same provenance philosophy by embedding an `_meta` specification block in their summary JSONs. Stage 2 records the full model configuration, null counts per type, and the rank-matching band; Stage 3 records the algorithm string, cell/gene counts, `n_perm`, and the **empirical p-value floor** `1/(1+N_PERM)` — the deterministic consequence of having exactly 100 seeded nulls per perturbation. These floors (1/41 = 0.0244 for single-deletion nulls, 1/26 = 0.0385 for the 25-member classes) are directly readable from the null design, so any reader can verify that reported p-values respect the seeded null cardinality.

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L256-L275), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L305-L306), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L331-L336), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L358-L390), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L591-L621), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L371-L379)

## The Environment Contract

`requirements.txt` specifies the scientific stack with **compatibility floors (`>=`) rather than exact pins**, reflecting that the deterministic-by-construction design does not depend on a single frozen library build to stay *qualitatively* reproducible:

| Package | Floor | Role in the pipeline |
|---|---|---|
| numpy | ≥ 1.24.0 | Random `Generator` API (`default_rng`), array math, seeded sampling |
| pandas | ≥ 2.0.0 | Table I/O and grouping across all six stages |
| scipy | ≥ 1.11.0 | Sparse matrices, eigen-solvers, statistics (Mann–Whitney, Spearman, chi-square) |
| statsmodels | ≥ 0.14.0 | OLS residualization, FDR correction |
| scikit-learn | ≥ 1.3.0 | Supporting numerical utilities |
| matplotlib | ≥ 3.7.0 | Stage 6 figure rendering (Agg backend) |
| h5py | ≥ 3.9.0 | LINCS GCTx (HDF5) reading in Stage 4 |
| pyarrow | ≥ 13.0.0 | Parquet reads (e.g., Stage 5 TCGA tables) |
| openpyxl / anndata | ≥ 3.1.0 / ≥ 0.10.0 | Spreadsheet and AnnData interoperability |
| torch, transformers, geneformer | ≥ 2.1.0 / ≥ 4.44.0 (commented out) | **Optional** — required only to execute Stage 2's Geneformer-V2-104M forward passes |

Three environment variables of engagement deserve attention. First, Stage 2 selects its compute device at runtime — `dev = "mps" if torch.backends.mps.is_available() else "cpu"` — so the hardware path (and hence floating-point summation order inside the transformer) is environment-dependent; the code compensates by pinning everything *statistical* to seeds and keeping the network in deterministic eval mode. Second, Geneformer weights and token dictionaries must be pre-placed under `~/.cache/geneformer/`, as hardcoded at the top of Stage 2. Third, every data-dependent script begins with a `_require_path()` guard that raises a descriptive `SystemExit("[DATA REQUIRED] ...")` if an expected public dataset is absent — turning missing-environment errors into actionable messages rather than deep tracebacks.

Sources: [requirements.txt](/requirements.txt#L1-L15), [README.md](/README.md#L36-L47), [README.md](/README.md#L49-L55), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L35-L38), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L270-L271), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L628-L638), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L36-L39), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L395-L401)

> [!TIP]
> Because `requirements.txt` declares floors instead of exact versions, two machines can silently install different library builds. For a *bit-identical* environment, reproduce the authors' resolved versions by snapshotting your working installation with `pip freeze > requirements.lock` and installing from that lock file.

## Reproducing the Pipeline in Practice

The supported workflow is the sequential execution documented in the README: clone, install, place public datasets (and Geneformer checkpoints), then run `01` through `06` in order. The stage ordering is itself part of the reproducibility contract — Stage 3 reads Stage 2's `er_core_pool_cells.csv` to align its GRN sample with the Geneformer core pool, and Stages 4–6 read prior-stage artifacts from fixed `results/` subdirectories.

```mermaid
flowchart LR
    A["git clone + pip install -r requirements.txt"] --> B{"_require_path<br/>data guards pass?"}
    B -- "missing" --> C["Download public datasets<br/>(README accessions)"]
    C --> B
    B -- "present" --> D["Run 01 → 06 sequentially"]
    D --> E["Verify provenance:<br/>'seed' in Stage 5 JSON;<br/>'_meta' blocks in Stage 2/3 JSONs"]
```

For beginners debugging a reproduction, this troubleshooting table maps the most likely symptoms to their deterministic causes:

| Symptom | Likely cause | Resolution |
|---|---|---|
| `[DATA REQUIRED] Expected raw input not found` | Dataset not placed at the documented path | Follow README "Pipeline Reproduction" accession list |
| Stage 2 fails to import `torch`/`transformers` | Optional GPU dependencies left commented out | Uncomment and install the optional block in `requirements.txt` |
| Stage 3 null p-values differ from the manuscript | A Stage 2 or Stage 3 code edit changed the RNG draw order | Re-run from the modified stage with the unmodified seed chain |
| Bootstrap CIs differ between two runs | Non-identical inputs to Stage 5 (regenerated upstream tables) | Re-run the full 01→06 chain from the same data snapshot |
| Figures render with different fonts across machines | OS-level font availability for the `DejaVu Sans → Arial → Helvetica` fallback chain | Install DejaVu Sans, the first fallback in the rcParams chain |

Sources: [README.md](/README.md#L32-L47), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L175-L176), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L16-L27), [requirements.txt](/requirements.txt#L11-L15)

## Where to Go Next

Seeded determinism is the connective tissue of this benchmark, and its effects are easiest to see in context. To understand *what* the seeded samplers are selecting, continue with [Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization) and [pcNet Construction & Tensor Denoising](10-pcnet-construction-and-tensor-denoising); to see *why* nulls are rank-matched and how their p-value floors arise, read [Rank-Matched Null Design](12-rank-matched-null-design) and [Empirical P-Value Calibration](13-empirical-p-value-calibration). For the statistical consumers of the seeded bootstrap, see [Meta-Analysis & Bootstrap Intervals](18-meta-analysis-and-bootstrap-intervals), and to learn how the deterministic outputs become manuscripts assets, proceed to [Publication Figure Generation](20-publication-figure-generation) and [Output Artifact Reference](21-output-artifact-reference).
