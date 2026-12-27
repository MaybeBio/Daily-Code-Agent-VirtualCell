

This page explains the two numerical primitives that define the tensor-denoised gene regulatory network (GRN) engine of NullPerturbBench: **pcNet construction** (exact directed principal-component regression networks from subsampled single-cell expression) and **CP-ALS tensor denoising** (CANDECOMP/PARAFAC consensus across a stack of subsample networks). Both live in Stage 3, `code/03_sctenifold_epithelial_benchmark.py`, and together they produce the single denoised directed GRN `W_wt` that every downstream virtual knockout in the scTenifoldKnk arm consumes. Scope here ends at the `W_wt` handoff; the knockout and alignment machinery is covered in [Manifold Alignment & dRegulation](11-manifold-alignment-and-dregulation).

Sources: [README.md](README.md#L3-L3), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L1-L12)

## Architectural Position within the Virtual Perturbation Engine

Stage 3 implements the scTenifoldKnk workflow (Osorio et al. 2020, 2022) in six steps: `makeNetworks` → `tensorDecomposition` → directed virtual knockout → `manifoldAlignment` → `dRegulation` → matched-null calibration. This page owns the first two steps — the only steps that touch raw expression data — and the caching of their product. Steps 3–6 operate purely on the denoised matrix and are documented separately, which is why the engine can run 1,010 knockout simulations without ever rebuilding a network.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L7-L18), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L20-L24)

```mermaid
flowchart TD
    A["Wu et al. GSE176078<br/>sparse mtx + metadata"] --> B["Patient-balanced cohort<br/>1,000 ER+ Cancer Epithelial cells"]
    B --> C["Gene panel: detection >= 5%<br/>top-variance fill + FORCED_GENES union<br/>G = 2,000"]
    C --> D["E_full = log1p CPM10K<br/>cells x genes"]
    D --> E["10 seeded 500-cell subsamples"]
    E --> F["build_pcnet_exact<br/>nPC=3, LOO Gram PCR<br/>-> 10 directed GxG networks"]
    F --> G["cp_als_tensor_denoise<br/>rank=5, 25 ALS sweeps"]
    G --> H["W_wt consensus directed GRN<br/>st_grn_denoised.npy"]
    H --> I["Directed KO + manifold alignment<br/>(Manifold Alignment & dRegulation)"]
    H --> J["1,000 out-degree-matched null KOs<br/>(Rank-Matched Null Design)"]
```

The module is deliberately self-contained: it reads the Wu et al. count matrix plus the Stage 2 Geneformer core-pool barcode list, exposes a flat configuration block of constants, drives everything through a single seeded RNG, and writes five artifacts under `results/stage3_sctenifold/`. There is no inter-process state beyond the two `.npy` caches, so Stage 3 can be reproduced or debugged in isolation from Stages 1–2 outputs that already exist on disk.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L37-L53), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L236-L238), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L370-L380)

## Input Contract: From Cohort to Expression Matrix

The engine samples 1,000 patient-balanced ER+ Cancer Epithelial cells: all 450 cells of the Geneformer balanced core pool are included verbatim, and the remaining 550 are drawn round-robin across ER+ patients so that no single patient dominates (the maximum per-patient share is logged at build time). Cohort-level gating logic — why these cells qualify — belongs to [Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis); from Stage 3's perspective the cohort is simply a deterministic 1,000-row slice of the Wu et al. matrix.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L175-L205)

The network gene panel is built in three moves. First, genes detected in ≥ 5% of the 1,000 cells form the candidate pool. Second, after log1p CPM-10K normalization, candidates are ranked by variance to fill the panel up to `N_GENES = 2000`. Third, `FORCED_GENES` — the 13-gene antigen-presentation module (APP13), four housekeeping controls, and 13 ER/HDAC/JAK-STAT/IRF regulators — are unioned into the panel regardless of variance rank, guaranteeing that every perturbation target of interest is a node in the graph. The result is `E_full`, a dense 1,000 × 2,000 log1p CPM matrix where rows are cells and columns are genes.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L207-L225), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L55-L64)

## pcNet: Exact Directed Principal-Component Regression Networks

`build_pcnet_exact` encodes a directed GRN by regressing each gene's z-scored expression on all remaining genes via principal-component regression (PCR) with `nPC = 3` components. The fitted coefficient vector for gene *g* is written as **row *g*** of `W`, so row semantics are *outgoing* regulatory influence: `W[g, :]` holds the effect of regulator *g* on every target. This orientation is load-bearing downstream — the virtual knockout zeroes outgoing rows, and null-matching out-degrees are computed as row sums of |W|.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L67-L83), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L240-L241)

The implementation's key trick is the **leave-one-out (LOO) Gram downdate**. The naive per-gene route factorizes a (G−1) × (G−1) design Gram for every gene — 2,000 large factorizations per network. Instead, the cell-space Gram `G_all = Ec @ Ec.T` (a 500 × 500 matrix) is computed once, and removing gene *g*'s rank-one contribution yields exactly the Gram of the design matrix with gene *g* excluded: `Gg = G_all − outer(eg, eg)`. Restricting `eigh` to the top `nPC` eigenpairs of `Gg` (`subset_by_index=[n_cells − nPC, n_cells − 1]`) recovers the PCR basis, and the solution is assembled in cell space as `w_vec = U @ ((U.T @ eg) / evals)` before being mapped back to gene space with `beta = Ec.T @ w_vec`. The function's docstring asserts machine-precision equivalence (max abs diff < 1e-8) to the per-gene SVD formulation, so this is an exact algebraic re-arrangement, not an approximation.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L67-L87)

Three numerical safeguards complete the builder: retained eigenvalues are floored at 1e-12 to stabilize the inversion, the self-edge `beta[g]` is explicitly zeroed, and the entire matrix is rescaled by its global maximum absolute value to [−1, 1]. Notably, there is **no quantile-based edge truncation** at this stage.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L78-L87)

> [!TIP]
> The module defines `Q_EDGE = 0.95` (matching the canonical scTenifoldNet "retain top 5% edges" default in the workflow docstring), but `build_pcnet_exact` never applies it — no code path references the constant. The function docstring states this is deliberate: dropping the top-5% threshold keeps low-detection regulators such as HDAC3 and JAK2 connected in the graph. If you port this code, do not "restore" the truncation without accepting that those regulators vanish from the network.

| Parameter | Value | Definition site | Effect on pcNet |
|---|---|---|---|
| `N_CELLS` | 1,000 | L44 | Parent cohort size for `E_full` |
| `N_GENES` | 2,000 | L45 | Panel size (2,000 − #forced variance picks) |
| `N_NET` | 10 | L46 | Subsample networks stacked into the tensor |
| `N_SUB_CELLS` | 500 | L47 | Cells per pcNet subsample |
| `NPC` | 3 | L48 | PCR components per gene regression |
| `Q_EDGE` | 0.95 | L49 | Defined but **not applied** by the exact builder |
| Eigenvalue floor | 1e-12 | L79 | Ridge guard against ill-conditioned inversions |
| Self-edge | 0 | L82 | Diagonal of each network zeroed |
| Output scaling | [−1, 1] | L84-L87 | Global max-abs normalization |

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L43-L53)

## CP-ALS Tensor Denoising Across Subsample Networks

Ten pcNets are built from ten seeded 500-cell subsamples (drawn without replacement from the same RNG stream), then stacked along a third mode: `T = np.stack(net_list, axis=2)` yields a G × G × 10 tensor. Each slice is a noisy estimate of the same latent regulatory structure, so a low-rank CANDECOMP/PARAFAC decomposition (`CP_RANK = 5`) extracts the shared signal while averaging out subsample-specific noise — this is the "tensor denoising" of the page title.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L227-L235), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L90-L95)

The CP-ALS loop performs 25 alternating sweeps. Each mode update computes the MTTKRP (matricized tensor times Khatri–Rao product) with a single `einsum` — e.g. `np.einsum("ijk,jr,kr->ir", T, B, C)` for mode 1 — and then solves the ridge-regularized normal equations, adding `1e-8 * I` to the Hadamard product of factor Gram matrices (`(B.T @ B) * (C.T @ C) + eye_r`) to guard against singular systems. Factor columns of `A` and `B` are unit-renormalized after their updates; the mode-3 factor `C` is left unnormalized, so the global scale of the reconstruction drifts into `C` and is absorbed at the consensus step.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L100-L111)

The consensus network folds the subsample dimension into the reconstruction weights: `c_mean = C.mean(axis=0)` averages the ten condition-mode factor columns, and `W_hat = (A * c_mean[None, :]) @ B.T` is the rank-5 weighted sum of outer products `Σ_r c̄_r · a_r b_rᵀ` — equivalent to the per-slice-average of the factorized networks. Post-processing zeroes the diagonal and rescales by the global max to [−1, 1], matching the pcNet convention. Initialization uses seeded Gaussian factors (`default_rng(SEED)`), so the entire denoising step is bit-reproducible.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L113-L120), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L92-L97)

```mermaid
flowchart LR
    subgraph STACK["Tensor T: G x G x 10"]
        N1["pcNet 1"] --- N2["pcNet 2"] --- ND["..."] --- N10["pcNet 10"]
    end
    STACK --> M1["Mode-1 MTTKRP<br/>ijk,jr,kr->ir"]
    STACK --> M2["Mode-2 MTTKRP<br/>ijk,ir,kr->jr"]
    STACK --> M3["Mode-3 MTTKRP<br/>ijk,ir,jr->kr"]
    M1 --> A["A (G x r)"]
    M2 --> B["B (G x r)"]
    M3 --> C["C (10 x r)"]
    A --> W["W_hat = (A * mean(C, axis=0)) @ B.T<br/>diagonal zeroed, max-abs rescale"]
    B --> W
    C --> W
```

| CP-ALS parameter | Value | Effect |
|---|---|---|
| `CP_RANK` | 5 | Latent rank of the shared network structure |
| `CP_ITER` | 25 | Alternating least-squares sweep count |
| Ridge | 1e-8 · I | Stabilizes ALS normal equations |
| Initialization | Seeded Gaussian, unit-norm A/B | Deterministic convergence trajectory |
| Consensus fold | `mean(C, axis=0)` | Averages the 10 subsample slices into `W_hat` |

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L43-L53)

## Consensus GRN Handoff: Artifacts and the Null-Engine Contract

The denoised consensus `W_wt` is persisted once, immediately after tensor decomposition, as `st_grn_denoised.npy` (float32) alongside the panel ordering in `st_gene_names.npy`. Everything downstream — ten real knockouts and one thousand null knockouts — loads its edges from this matrix rather than from expression data, making the consensus GRN the single point of truth for the entire scTenifoldKnk arm of the benchmark.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L234-L238), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L20-L24)

> [!TIP]
> All 100 out-degree-matched null knockouts per perturbation (1,000 total) reuse the *same* `W_wt` built at lines 234–235 — nulls never rebuild pcNets. This is what makes the null calibration a fair test of the perturbation operator rather than of network-construction noise: real and null KOs perturb an identical manifold, and the resulting empirical p-values carry a hard floor of 1/(1 + N_PERM) = 1/101, recorded in the output metadata.

The null engine also inherits `W_wt`'s row semantics: candidate background genes (excluding `FORCED_GENES`) are matched to each target's out-degree — `np.abs(W_wt).sum(axis=1)` — within a ±25% relative tolerance, with a fallback to unrestricted draws when no candidate fits. Permutation counts feed `(1 + successes) / (1 + N_PERM)` empirical p-values. The full design rationale for matching is covered in [Rank-Matched Null Design](12-rank-matched-null-design) and [Empirical P-Value Calibration](13-empirical-p-value-calibration); here, note only that the quality of that matching is bounded by the out-degree definition the pcNet/tensor stage defines.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L330-L368), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L240-L241), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L378-L378)

| Artifact | Content | Producer lines |
|---|---|---|
| `st_grn_denoised.npy` | float32 G × G consensus directed GRN (`W_wt`) | L236 |
| `st_gene_names.npy` | Panel gene ordering (row/col index → symbol) | L237 |
| `st_<pert>_gene_shifts.csv` | Per-gene displacement / FC / q-values per KO (downstream) | L282 |
| `st_null_summary.csv` | Null-distribution rows per perturbation/perm | L370 |
| `st_perturbation_summary.json` | Metrics plus `_meta.algorithm` provenance string | L371-L380 |

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L236-L237), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L370-L380)

## Documented Divergences from the Canonical Workflow

The module is explicit about where it departs from the canonical scTenifoldKnk recipe described in its own header, and each departure is annotated at the function level. The table below restricts itself to claims verifiable inside the repository.

| Dimension | Workflow docstring (canonical description) | Actual implementation | In-file evidence |
|---|---|---|---|
| Edge retention | "top 5% edges retained, q=0.95" | No truncation; full [−1, 1]-scaled matrix | L9 vs L69-L70, L84-L87 |
| Regression driver | "exact directed pcNet (nPC=3)" | LOO cell-space Gram downdate, partial `eigh`, machine-precision-equal to per-gene SVD | L68-L70, L73-L83 |
| Denoising output | "consensus denoised directed GRN W_WT" | Rank-5 CP-ALS with slice-average folded into mode-3 weights | L10-L11, L113-L115 |

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L7-L12), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L67-L70)

The unifying rationale is regulatory coverage under benchmark conditions: the exact Gram route removes a numerical bottleneck without changing the model, and removing truncation protects the low-expression regulators (HDAC3, JAK2) whose knockouts are among the ten tested perturbations. If a regulator cannot enter the graph, its virtual deletion is vacuous — so Stage 3 trades sparsity for completeness and pushes all ranking pressure into the downstream alignment statistics.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L67-L70), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L244-L255)

## Where to Go Next

Upstream, the cohort slice and gene-gating context are detailed in [Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis), and the rival foundation-model engine producing the head-to-head comparison files is described in [Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization) and [In-Silico Deletion & Overexpression](9-in-silico-deletion-and-overexpression). Downstream, the natural continuation is [Manifold Alignment & dRegulation](11-manifold-alignment-and-dregulation), which consumes `W_wt` exactly where this page stops. For the statistical machinery that leans on the shared-manifold property, see [Rank-Matched Null Design](12-rank-matched-null-design) and [Empirical P-Value Calibration](13-empirical-p-value-calibration); for the complete artifact inventory and environment reproducibility guarantees, see [Output Artifact Reference](21-output-artifact-reference) and [Seeded Determinism & Environment](19-seeded-determinism-and-environment).
