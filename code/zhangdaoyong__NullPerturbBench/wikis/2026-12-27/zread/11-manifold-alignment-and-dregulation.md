

This page explains the final two algorithmic stages of the **scTenifoldKnk virtual perturbation engine**: how a tensor-denoised, directed gene regulatory network (GRN) is converted into per-gene perturbation statistics. Manifold alignment embeds the wild-type and knockout networks into a single shared latent space; dRegulation converts each gene's embedding displacement into fold-change and χ² significance. All logic lives in `code/03_sctenifold_epithelial_benchmark.py`, which consumes the consensus GRN produced upstream in [pcNet Construction & Tensor Denoising](10-pcnet-construction-and-tensor-denoising).

The full engine contract is summarized in the module docstring: 10 subsampled pcNets → CP-ALS tensor denoising → directed virtual knockout → joint directed graph Laplacian manifold alignment → dRegulation → 100 matched nulls per perturbation (1,000 alignment runs total).

Sources: [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L7-L24), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L371-L379)

## Engine Position and Configuration Constants

Manifold alignment is the fourth operation in the Stage 3 chain, and dRegulation the fifth. Everything below operates on `W_wt`, the `G×G` denoised directed GRN (`G = 2000` genes) persisted as `st_grn_denoised.npy`. The perturbation panel comprises ten in-silico deletions: `HDAC1/2/3` singles plus the `HDAC1+HDAC2` and `HDAC1+HDAC2+HDAC3` combinations, `JAK1/JAK2` singles plus their combination, `STAT1`, and `ESR1` — chosen to probe antigen-presentation-program (APP) regulation in ER+ malignant epithelial cells.

| Constant | Value | Role in alignment / dRegulation |
|---|---|---|
| `MA_DIM` | `2` | Default embedding dimension `d` (non-trivial eigenvectors retained) |
| `N_GENES` | `2000` | Network size `G`; joint Laplacian is `2G × 2G` (4000²) |
| `CP_RANK` / `CP_ITER` | `5` / `25` | Upstream tensor denoising producing `W_wt` (see [pcNet Construction & Tensor Denoising](10-pcnet-construction-and-tensor-denoising)) |
| `N_PERM` | `100` | Random KO nulls per perturbation → 1,000 total alignment runs |
| ARPACK `tol` / `maxiter` | `1e-11` / `1500` | Eigenpair convergence budget for the joint Laplacian |
| `SEED` | `20261119` | Governs subsampling and null gene draws (see [Seeded Determinism & Environment](19-seeded-determinism-and-environment)) |

Sources: [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L43-L53), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L244-L255)

> [!TIP]
> The module header docstring (lines 13–16) describes manifold alignment "over shifted positive affinities W1 = W_WT + 1, W2 = W_KO + 1". The **operative code does neither**: `manifold_alignment_ko` builds affinities from absolute edge magnitudes `|W|` with zeroed diagonals (lines 131–134), and `build_pcnet_exact` performs no global top-5% edge truncation despite the header mentioning `q=0.95` (the `Q_EDGE` constant is never used). The function-level docstring (line 124–125) and the serialized `_meta.algorithm` string (line 372) — both stating "joint directed graph Laplacian manifold alignment over |W|" — are the authoritative specification.

## The Directed Virtual Knockout: Zeroing Outgoing Rows Only

Before alignment, each perturbation is instantiated as a structural edit of the network. For knockout positions `ko_positions`, the function copies `W_wt` into `W_ko` and sets `W_ko[gp, :] = 0.0` for each targeted gene — **outgoing rows only**. This is the defining semantic of scTenifoldKnk's directed virtual knockout: the deleted gene loses its regulatory influence *on its targets*, while all incoming edges *regulating the deleted gene* are preserved. For combinatorial perturbations (e.g., `del_HDAC1_HDAC2_HDAC3`), all outgoing rows are zeroed simultaneously, so the downstream alignment measures the joint effect rather than a sum of isolated deletions.

This asymmetric edit is why the null-matching machinery later keys on **out-degree**: `out_deg = |W_wt|.sum(axis=1)` (row-wise absolute weight sums) is the degree statistic that matches the KO operation, and is precomputed once before the perturbation loop.

Sources: [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L123-L129), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L240-L241)

## Joint Graph Laplacian Manifold Alignment

The alignment constructs two graphs from the same gene set — wild-type `W1 = |W_wt|` and knockout `W2 = |W_ko|`, both with zeroed diagonals — and embeds their `2G` stacked nodes into a shared `d`-dimensional space by extracting the low-frequency eigenvectors of a single joint Laplacian:

```
L_joint = [ D1 + μI − W1   −μI      ]
          [ −μI             D2 + μI − W2 ]
```

where `D1, D2` are diagonal row-sum matrices, and the coupling strength is normalized by total edge mass: `μ = 0.9 · (ΣW1 + ΣW2) / (2G)`. The coupling penalty `−μI` ties each gene's wild-type embedding to its knockout embedding, so low-frequency eigenvectors capture consensus structure while the residual per-gene separation encodes the perturbation's effect. Note that `μ` is folded directly into the degree vectors (`d1 = W1.sum(axis=1) + μ`), so the diagonal blocks are `D1 + μI − W1` — the standard manifold-alignment formulation `L = L1 + L2 + μS` written in block form.

```mermaid
flowchart TD
    subgraph IN["Inputs (Stage 3 context)"]
        WT["W_WT — denoised directed GRN<br/>G×G, CP-ALS consensus"]
        T["KO targets t_pos<br/>(single or combinatorial)"]
    end
    subgraph KO1["Directed virtual knockout"]
        WK["W_KO = copy(W_WT)<br/>W_KO[t_pos, :] = 0"]
    end
    subgraph AFF["Non-negative affinities"]
        A1["W1 = |W_WT|, diag = 0"]
        A2["W2 = |W_KO|, diag = 0"]
    end
    subgraph AL["Joint Laplacian alignment"]
        MU["μ = 0.9·(ΣW1+ΣW2)/(2G)<br/>degrees d1 = rowsum(W1)+μ, d2 = rowsum(W2)+μ"]
        MV["LinearOperator matvec:<br/>[d1·v1 − W1·v1 − μ·v2 ;<br/> d2·v2 − W2·v2 − μ·v1]"]
        EIG["ARPACK eigs: k = d+2, which='SR',<br/>tol=1e-11, maxiter=1500"]
        SKIP["sort by Re(λ), drop trivial<br/>constant eigenvector (λ≈0)"]
        Y["Y ∈ ℝ^(2G×d)"]
    end
    D["d[g] = ‖Y_WT[g] − Y_KO[g]‖₂"]
    FC["dRegulation: FC = d²/mean(d²)"]
    P["p = χ².sf(FC, df=1) → BH FDR"]

    WT --> WK
    T --> WK
    WT --> A1
    WK --> A2
    A1 --> MU
    A2 --> MU
    MU --> MV
    A1 --> MV
    A2 --> MV
    MV --> EIG --> SKIP --> Y --> D --> FC --> P
```

Several implementation details matter for correctness at the advanced level. First, the `2G × 2G` Laplacian is **never materialized**: a `LinearOperator` wraps the block matvec, so each application costs `O(nnz(W1) + nnz(W2) + 4G)` — dense matrix-vector products plus a constant-term combination — keeping 1,000 null alignments tractable. Second, because the network is directed, `L_joint` is non-symmetric (though diagonally dominant with non-negative weights, so eigenvalues lie in the right half-plane); the solver is the nonsymmetric `eigs` with `which="SR"` (smallest real part), requesting `k = d + 2` eigenpairs as a buffer. Third, eigenvalues are sorted by real part and eigenvectors are reduced to their real component; the first (constant, eigenvalue ≈ 0) vector is discarded as the trivial solution, and the next `d_dim` columns form `Y`. Finally, the per-gene statistic is the Euclidean distance between a gene's two embeddings: `d[g] = ‖Y[:G][g] − Y[G:][g]‖₂`.

Sources: [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L123-L154), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L140-L154)

## dRegulation: From Displacement to Statistical Significance

Raw displacements are converted to scale-free statistics by `d_regulation_stats`. Two masks and transforms define the method:

1. **Target exclusion (`keep_mask`)**: the KO'd genes themselves are removed from the gene-level statistics before normalization — their embeddings shift maximally by construction (their outgoing regulation was deleted), which would otherwise inflate `mean(d²)` and compress everyone else's fold-changes.
2. **Fold-change normalization**: over retained genes, `FC = d² / mean(d²)`. Squaring before normalizing converts the Rayleigh-distributed displacement magnitude into an exponential-like quantity.

Under the null hypothesis that a gene's squared displacement is drawn from the same exponential-scale distribution as the genome-wide mean, `FC` follows a **χ² distribution with df = 1**, yielding `p = chi2.sf(FC, df=1)`. Family-wise control is applied with Benjamini–Hochberg FDR (`q_chi2`). Independently, each target's *self-rank* is recorded as `ko_ranks = Σ(d ≥ d[target])` — how many genes displace at least as far as the deleted gene itself, a sanity anchor that the intended target actually moved.

Sources: [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L157-L164), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L263-L267)

## The d=30 Embedding Sensitivity Check

Every perturbation is aligned twice: once at the operative `d = 2` and once at `d = 30`. The d=30 displacement column (`displacement_d30`) and its percentile (`percentile_d30`) are carried through the outputs and aggregated as `app4_mean_pct_d30` in the summary JSON. This dual embedding answers a specific methodological question: whether a gene's rank placement is an artifact of projecting a 4000-node graph into only two dimensions, or a stable property of the aligned geometry. Agreement between d=2 and d=30 percentiles for the antigen-presentation program supports robustness of the engine's calls; divergence would flag dimensionality sensitivity.

| Property | d = 2 (operative) | d = 30 (sensitivity) |
|---|---|---|
| Eigenpairs requested from ARPACK | `k = 4` | `k = 32` |
| Report artifact | `displacement`, `percentile` | `displacement_d30`, `percentile_d30` |
| Enters dRegulation FC/χ²? | Yes | No (rank-only readout) |
| Aggregated summary field | `app4_mean_pct` | `app4_mean_pct_d30` |

Sources: [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L260-L262), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L281-L287), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L312-L313)

## Per-Perturbation Outputs and Gene-Shift Schema

Each perturbation emits `results/stage3_sctenifold/st_<pert>_gene_shifts.csv`, sorted by descending displacement, plus one aggregate entry in `st_perturbation_summary.json`. The CSV schema:

| Column | Producer | Meaning |
|---|---|---|
| `gene` | `gene_names[keep_mask]` | Retained gene (KO targets excluded) |
| `displacement` | `manifold_alignment_ko` (d=2) | `‖Y_WT[g] − Y_KO[g]‖₂` |
| `displacement_d30` | d=30 re-embedding | Sensitivity check displacement |
| `FC` | `d_regulation_stats` | `d² / mean(d²)` |
| `p_chi2` / `q_chi2` | `d_regulation_stats` | χ²(df=1) p-value; BH-adjusted q |
| `is_APP4` / `is_APP13` | membership flags | Antigen-presentation program labels (4 vs 13 genes) |
| `rank` / `percentile` | descending sort / `rank(pct=True)` | Displacement rank (1 = largest) and percentile |
| `percentile_d30` | `rank(pct=True)` on d=30 | Embedding-dimension-robust percentile |

The JSON summary augments these with program-level readouts — `app4_mean_disp`, `app4_mean_pct` (+ d30 variant), `app13_mean_disp/pct`, housekeeping-gene control `hk_mean_disp`, per-gene APP4 percentiles — and two enrichment/consistency statistics: a hypergeometric test for APP13 members among the top-100 displaced genes (`app13_top100_hits`, `app13_hyper_p`) and the count of FDR-significant genes (`n_dreg_fdr05`). When Stage 2 artifacts exist, cross-engine fields are attached: Spearman ρ between scTenifold `displacement` and Geneformer `mean_shift`, plus a top-100 Jaccard overlap (analyzed in [Cross-Modal Benchmark Alignment](16-cross-modal-benchmark-alignment)).

Sources: [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L269-L296), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L297-L305)

## Null-Calibrated Alignment Runs

The displacement statistic is finally contextualized by **100 out-degree- and target-size-matched random knockouts per perturbation** — 1,000 additional full manifold alignment runs. Each null draws background genes (excluding the forced APP/housekeeping panel) whose out-degree is within 25% relative tolerance of the real target's, re-runs `manifold_alignment_ko` on the random picks, and records the mean APP4 displacement and mean APP4 percentile. Empirical p-values use the additive-smoothing estimator `(1 + #{null ≥ observed}) / (1 + n_perm)`, which imposes a floor of `p = 1/101 ≈ 0.0099` (serialized as `p_min_floor`). Null draws and observed statistics are persisted in `st_null_summary.csv`, and the per-perturbation comparison (`null_p_app4_disp`, `null_p_app4_pct`) lands in the summary JSON. The matching mechanics and their design rationale are treated fully in [Rank-Matched Null Design](12-rank-matched-null-design), and the estimator family in [Empirical P-Value Calibration](13-empirical-p-value-calibration).

> [!TIP]
> Each null iteration is a *complete* alignment — new `W_KO`, new affinities, new ARPACK eigen-decomposition — not a resampling of stored displacements. This is why the `LinearOperator` matvec design is load-bearing: a dense 4000×4000 `eigh` per null run would multiply the 1,000-run null budget by orders of magnitude, whereas the operator form keeps every alignment at sparse-matvec + `k = 4` ARPACK cost.

Sources: [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L330-L368), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L371-L379)

## Where the Signals Flow Next

The displacement percentiles computed here are the substrate for downstream interpretation rather than terminal outputs. Stage 5 regresses scTenifold displacements against GRN degree and baseline expression to expose the engine's inductive bias ([Inductive-Bias Diagnostics](17-inductive-bias-diagnostics)), and Stage 6 renders the program-level displacement panels into publication figures ([Publication Figure Generation](20-publication-figure-generation)); the complete artifact inventory is indexed in [Output Artifact Reference](21-output-artifact-reference). For the upstream half of this engine — how `W_wt` itself is built from 10 subsampled pcNets and denoised by CP-ALS — read [pcNet Construction & Tensor Denoising](10-pcnet-construction-and-tensor-denoising); for the Geneformer engine's analogous token-space shift, see [In-Silico Deletion & Overexpression](9-in-silico-deletion-and-overexpression).
