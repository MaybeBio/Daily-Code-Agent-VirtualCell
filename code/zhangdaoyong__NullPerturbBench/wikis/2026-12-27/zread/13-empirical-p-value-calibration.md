

This page documents the statistical machinery that converts raw virtual-perturbation effect sizes into calibrated significance statements in NullPerturbBench. Both perturbation engines — Geneformer-V2-104M (Stage 2) and scTenifoldKnk (Stage 3) — replace parametric significance testing with an identical **add-one empirical p-value estimator**: an observed antigen-presentation (APP) effect is judged against the empirical distribution of the same statistic computed on rank-matched or degree-matched null perturbations. The result is a family of null-controlled p-values (`null_p_app4_shift`, `null_p_app4_pct`, `null_p_delta_normal`, `null_p_app4_disp`) with hard, explicitly recorded resolution floors.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L2-L21), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L2-L25)

## The Add-One Estimator: Core Calibration Principle

The repository uses exactly one calibration formula in both engines. For an observed statistic `b_obs` and a null distribution `b_1, …, b_N`, the empirical p-value is `P = (1 + #{b_i ≥ b_obs}) / (N + 1)`. The `+1` in both numerator and denominator is the critical design choice: it guarantees the estimator never returns zero, so each null's own identity contributes a floor of `1/(N+1)` to the achievable resolution. The code stores this floor explicitly as `p_min_floor = 1.0 / (1 + n_null)` so downstream consumers can distinguish "genuinely moderate p-value" from "p-value limited by null count."

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L568-L589), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L360-L368)

This discreteness-aware construction is what makes the calibration honest under small null counts. With 40 single-deletion nulls, the smallest reportable Geneformer p-value is 1/41 ≈ 0.0244; with 25 combination or overexpression nulls it is 1/26 ≈ 0.0385; with scTenifoldKnk's 100 knockouts per perturbation it is 1/101 ≈ 0.0099. A p-value at exactly the floor is therefore not "highly significant" — it means *every* null scored below the observation, and the true tail probability is bounded below, not resolved.

> [!TIP]
> The `p_min_floor` field is written into both `gf_perturbation_summary.json` and `st_perturbation_summary.json` (`_meta` block). Any downstream significance claim should be checked against this floor before interpretation — a reported p-value equal to the floor is a censored estimate, not a precise one.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L582), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L377-L378)

## Concept Architecture: How Calibration Threads Through the Pipeline

The calibration layer sits at the junction between effect-size computation (pages [In-Silico Deletion & Overexpression](9-in-silico-deletion-and-overexpression) and [Manifold Alignment & dRegulation](11-manifold-alignment-and-dregulation)) and statistical inference. The two engines run structurally parallel calibration pathways, differing only in how nulls are constructed and which statistics are calibrated:

```mermaid
flowchart TD
    subgraph S2["Stage 2 — Geneformer-V2-104M"]
        A["Observed perturbation summary:<br/>app4_mean_shift, app4_mean_pct,<br/>delta_cos_normal"] --> D{"Cardinality dispatch<br/>(mode + #targets)"}
        B["Rank-matched null pools:<br/>rank band ±350, detection windows<br/>[0.22,0.72] single / [0.35,0.78] combo"] --> C["40 single_del + 25 combo2_del<br/>+ 25 combo3_del + 25 oe nulls"]
        C --> D
        D --> E["P = (1 + #{null ≥ obs}) / (N + 1)<br/>3 calibrated statistics per perturbation"]
    end
    subgraph S3["Stage 3 — scTenifoldKnk"]
        F["Observed KO summary:<br/>app4_mean_disp, app4_mean_pct"] --> G["100 out-degree-matched KO nulls<br/>(±25% degree band per target,<br/>full manifold alignment each)"]
        G --> H["P = (1 + #{null ≥ obs}) / 101<br/>2 calibrated statistics per KO"]
    end
    E --> J["gf_perturbation_summary.json<br/>+ gf_null_summary.csv"]
    H --> K["st_perturbation_summary.json<br/>+ st_null_summary.csv"]
    J --> L["Stage 5 diagnostics &<br/>cross-method consistency"]
    K --> L
```

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L446-L471), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L330-L332)

## Geneformer Calibration Pathway (Stage 2)

Stage 2's calibration entry point is explicitly labeled *"Exact cardinality- and rank-matched empirical null P-values."* Dispatch is mechanical and unambiguous: a perturbation's `mode` and target cardinality select which null family it is judged against — overexpression (`mode == "oe"`) maps to `oe`, three targets to `combo3_del`, two targets to `combo2_del`, otherwise `single_del`. This guarantees that, for example, the three-gene `del_HDAC1_HDAC2_HDAC3` result is never compared against single-gene nulls, eliminating combinatorial-cardinality as a hidden confounder in the calibrated p-value.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L568-L578)

Each observed perturbation is calibrated on **three statistics simultaneously**: the APP4 mean shift magnitude (`null_p_app4_shift`), the APP4 mean within-perturbation percentile (`null_p_app4_pct`), and the directional cell-state shift toward the normal-epithelial centroid (`null_p_delta_normal`). All three reuse the same add-one estimator over the matched null family's stored per-null values in `gf_null_summary.csv`. The summary also records the null family's median matched V2 rank and its mean APP4 shift/percentile, so a reader can see both the calibration baseline and the tail probability.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L583-L589), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L565-L566)

The four null families and their resolution floors are:

| Null family | Count | Cell cap per null | Co-expression eligibility | p-value floor |
|---|---|---|---|---|
| `single_del` | 40 | 60 patient-balanced | detection ∈ [0.22, 0.72] | 1/41 ≈ 0.0244 |
| `combo2_del` | 25 | 50 patient-balanced | ≥25 co-expressing cells | 1/26 ≈ 0.0385 |
| `combo3_del` | 25 | 45 patient-balanced | ≥20 co-expressing cells | 1/26 ≈ 0.0385 |
| `oe` | 25 | 60 patient-balanced (rank-1 OE subset) | excludes the 40 single nulls | 1/26 ≈ 0.0385 |

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L481-L497), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L499-L545), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L547-L563)

## scTenifoldKnk Calibration Pathway (Stage 3)

Stage 3 generates `N_PERM = 100` random knockout nulls *per perturbation* — 1,000 full manifold alignments in total. For each target in a multi-gene KO, a background gene (drawn from the 2,000-gene network, excluding `FORCED_GENES`) is matched to within **±25% relative out-degree** (`|out_deg[i] − td| / (td + 1e-9) < 0.25`), with a whole-pool fallback if the band is exhausted. Each null then runs the *complete* KO pipeline — outgoing-row zeroing, directed Laplacian manifold alignment, per-gene displacement — so the null statistic is computed under an identical computational regime as the observation, not approximated.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L330-L348), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L53-L54)

Two statistics are calibrated per KO: the mean APP4 displacement (`null_p_app4_disp`) and the mean APP4 within-network percentile (`null_p_app4_pct`), each via the add-one formula over the 100 null values. Per-permutation values are persisted row-wise in `st_null_summary.csv`, making the full null distribution reproducible and inspectable rather than collapsed to a single p-value. This is what enables the engine-level comparison table below.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L352-L358), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L360-L370)

A distinctive feature of Stage 3 is that it runs **two coexisting significance systems**: the parametric dRegulation layer (fold-change `FC = d²/mean(d²)` with χ²(df=1) p-values and Benjamini–Hochberg FDR, reported per-gene as `p_chi2`/`q_chi2`) and the empirical APP-level calibration described here. They answer different questions — per-gene displacement significance versus whether a KO's *aggregate APP4 response* exceeds matched random KOs — and both are exported without either superseding the other.

| Property | Parametric χ² (dRegulation) | Empirical add-one (this page) |
|---|---|---|
| Scope | Per-gene displacement | Per-KO aggregate APP4 statistic |
| Assumption | d² approximately χ²(df=1) under null | None beyond exchangeability of matched nulls |
| Multiple testing | BH-FDR (`q_chi2`) | Not applied — floors made explicit via `p_min_floor` |
| Resolution | Continuous | Capped at 1/(N+1) ≈ 0.0099 (N=100) |
| Confound control | None (raw gene-level) | Out-degree ±25% matching per target |

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L157-L164), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L269-L282)

> [!TIP]
> Because Stage 3 nulls draw *without replacement within a KO's target set* but independently across the 100 permutations and across perturbations, the null distributions are exchangeable per-perturbation but not pooled across perturbations. Never merge `st_null_summary.csv` rows across `pert` values to boost effective N — the matching bands are perturbation-specific.

## Calibration Validity and Confound Control

Calibration is only as good as the null family's comparability, and both engines embed explicit guards. In Stage 2, null genes are filtered by `is_clean_bg`: exclusion of the entire `EXCLUDE_NULL` set (APP13 genes, housekeeping controls, and every perturbation target family including HDACs, ESR1, JAK/STAT axis, and chromatin regulators), plus prefix-based removal of mitochondrial and ribosomal genes (`MT-`, `RPL`, `RPS`, `MRPL`, `MRPS`). Survivors must fall inside the target rank band — `[max(400, min(ref_ranks) − 350), max(ref_ranks) + 350]` around the V2 median ranks of HDAC1/2/3, JAK1, STAT1 — and within detection-fraction windows that ensure co-deletion eligibility for combinations.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L454-L470), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L448-L452), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L54-L57)

Stage 2 additionally performs a direct **calibration self-check**: a Spearman correlation between the 40 single-null genes' matched V2 rank and their APP4 mean shift (`single_null_rank_vs_shift_rho`, `single_null_rank_vs_shift_p`, written into the `_meta` spec block alongside the realized `null_rank_band` and `null_counts`). A non-zero rank-vs-shift association would indicate residual rank confounding leaking into the calibrated p-values; the check operationalizes the claim that the nulls are rank-matched, not merely rank-filtered. Cell-level balance is inherited from the shared `patient_balanced_subsample` routine used for both observed and null perturbations, so patient composition cannot differ systematically between the two arms.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L592-L610), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L137-L149)

## Reading the Calibrated Artifacts

Every field described on this page lands in four inspectable artifacts: `gf_null_summary.csv` (one row per Geneformer null, with `null_type`, `targets`, `mean_v2_rank`, and all calibrated statistics), `gf_perturbation_summary.json` (per-perturbation `null_p_*`, `null_*_mean`, `matched_null_type`, `n_nulls`, `p_min_floor`, plus the flat `_meta` spec block), `st_null_summary.csv` (per-permutation APP4 displacement and percentile rows keyed by `pert` and `perm`), and `st_perturbation_summary.json` (per-KO `null_p_app4_disp`, `null_p_app4_pct`, null means, and `_meta.n_perm`/`_meta.p_min_floor`). The complete artifact inventory and formats are detailed in [Output Artifact Reference](21-output-artifact-reference).

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L594-L621), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L370-L380)

Downstream, Stage 5 consumes the per-gene shift tables (`gf_*_gene_shifts.csv`, `st_*_gene_shifts.csv`) — the same tables whose aggregate APP4 summaries feed the calibration formulas — for inductive-bias residualization and cross-method diagnostics, and folds cohort-level effects into DerSimonian–Laird meta-analysis with bootstrap CIs. The empirical p-values documented here answer "is this KO's APP response distinguishable from matched random perturbations?"; uncertainty quantification of *effect estimates* across cohorts is treated separately in [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics) and [Meta-Analysis & Bootstrap Intervals](18-meta-analysis-and-bootstrap-intervals). All null sampling flows through the shared seeded RNG (`SEED = 20261119`), so every p-value on this page is bit-reproducible under the regime described in [Seeded Determinism & Environment](19-seeded-determinism-and-environment).

Sources: [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L2-L14), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L116-L117), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L40-L41), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L43-L44)

## Key Takeaways

| Design question | Stage 2 (Geneformer) answer | Stage 3 (scTenifoldKnk) answer |
|---|---|---|
| Null matching axis | V2 median token rank band ±350 + detection-fraction window | Per-target out-degree ±25% relative band |
| Null count / floor | 115 nulls in 4 families; floors 0.0244 / 0.0385 | 100 per KO; floor 1/101 ≈ 0.0099 |
| Calibrated statistics | `app4_mean_shift`, `app4_mean_pct`, `delta_cos_normal` | `app4_mean_disp`, `app4_mean_pct` |
| Null computation cost | Forward pass per null on capped cell subsets | Full manifold alignment per null (1,000 total) |
| Validity instrumentation | Rank-vs-shift Spearman self-check in `_meta` | Same-pipeline nulls; per-permutation audit trail |
| Estimator | `(1 + #{null ≥ obs}) / (N + 1)` — identical in both engines | Identical |

The unifying insight for advanced readers: this repository treats empirical calibration not as a post-hoc correction but as a **paired-experiment guarantee** — each observed statistic is scored by the exact estimator under the exact pipeline, on nulls matched on the known confound axes (expression rank, detection, network degree, target cardinality, patient composition). The estimator's simplicity is deliberate: with floors recorded and full null distributions persisted, the calibration is auditable end-to-end from a single CSV.

To continue through the calibration block, the null-construction mechanics preceding this page are covered in [Rank-Matched Null Design](12-rank-matched-null-design); the empirical validation layer that consumes these calibrated results begins with [LINCS L1000 Signature Parsing](14-lincs-l1000-signature-parsing).