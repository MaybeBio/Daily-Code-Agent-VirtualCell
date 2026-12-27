

This page documents the empirical null-control architecture for Geneformer-V2-104M virtual perturbations in Stage 2 of the NullPerturbBench pipeline. Because Geneformer's median-rescaled rank-value tokenization makes embedding displacement magnitude partially a function of *where* a gene sits in a cell's expression ordering, any claim that a perturbation (e.g., HDAC deletion or STAT1 overexpression) activates antigen-presentation genes must be benchmarked against perturbations of genes occupying **the same token-rank neighborhood**. The design produces **115 rank- and cardinality-matched empirical nulls** — 40 single deletions, 25 two-gene deletions, 25 three-gene deletions, and 25 rank-1 overexpressions — scored identically to the real perturbations, yielding exact empirical p-values with a known minimum floor.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L1-L21), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L12-L14)

## Design Rationale: Why Rank Matching Matters

The core confound this design neutralizes is **rank-induced displacement bias**. Under Geneformer-V2 tokenization (CP10K-normalized, then divided by per-gene medians, sorted descending), highly expressed genes occupy early token positions where the transformer's contextual mixing is strongest. A naive null — deleting 40 random genes — would mix genes that barely register in the embedding with top-ranked housekeeping genes, inflating null variance in ways that do not isolate the perturbation operator. By instead drawing null targets from genes whose **median token rank and detection rate** statistically match the APP-relevant perturbation targets (HDAC1/2/3, JAK1, STAT1), the null distribution estimates what the *same perturbation operator* does to APP displacement when applied to genes with equivalent tokenization profile but no expected biological role in antigen presentation.

```mermaid
graph TB
    subgraph STAT["Per-Gene Statistics over 450-Cell ER+ Core Pool"]
        R["gene_v2_med_rank<br/>(median token position)"]
        D["gene_v2_det<br/>(detection fraction)"]
    end
    subgraph BAND["Reference Rank Band"]
        RT["Reference targets:<br/>HDAC1/2/3, JAK1, STAT1"]
        B["[rank_lo, rank_hi]<br/>= min−350 / max+350, floor 400"]
    end
    subgraph POOLS["Clean Background Pools"]
        EX["EXCLUDE_NULL + organelle/ribosomal<br/>prefix filters"]
        S["bg_single: det ∈ [0.22, 0.72]"]
        C["bg_combo: det ∈ [0.35, 0.78]"]
    end
    subgraph STRATA["115 Nulls, 4 Cardinality Strata"]
        N1["40 single_del"]
        N2["25 combo2_del"]
        N3["25 combo3_del"]
        N4["25 rank-1 oe"]
    end
    P["Empirical p-values<br/>(1 + #nulls ≥ obs) / (1 + N)"]
    R --> B
    D --> S
    D --> C
    RT --> B
    B --> EX
    EX --> S
    EX --> C
    S --> N1
    S --> N4
    C --> N2
    C --> N3
    N1 --> P
    N2 --> P
    N3 --> P
    N4 --> P
```

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L356-L367), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L446-L452)

## Foundation: Per-Gene Rank and Detection Statistics

Everything downstream rests on two statistics computed over the **patient-balanced ER+ Core Pool** (50 HLA-A+B2M+ ER+ cells × 9 patients = 450 cells). For every gene tokenized in the pool, the pipeline accumulates the positional index (1-based) of the gene within each cell's sorted token sequence and computes:

- **`gene_v2_med_rank`** — the median token position across all 450 cells, the *rank coordinate* used for matching
- **`gene_v2_det`** — the detection fraction (`len(rank_list) / 450`), the *prevalence coordinate* used for stratified eligibility

The median (rather than the mean) is deliberately robust: a gene detected in only 10% of cells would have its mean rank dragged by those cells alone. The script also logs median ranks for key genes (B2M, HLA-A, TAP1, PSMB8, ESR1, HDACs, JAK/STAT regulators) at runtime, making the rank neighborhood of the real perturbation targets directly inspectable during reproduction.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L356-L367), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L325-L334)

## Reference Rank Band Construction

The band is derived from the five primary deletion targets themselves:

```python
ref_targets = ["HDAC1", "HDAC2", "HDAC3", "JAK1", "STAT1"]
rank_lo = max(400.0, float(min(ref_ranks)) - 350.0)
rank_hi = float(max(ref_ranks)) + 350.0
```

Two design decisions are encoded here. First, the ±350 rank window keeps null targets in a *tight neighborhood* of the reference targets, so token-position effects on embedding displacement are approximately held constant. Second, the `max(400.0, ...)` floor is a guard against the band collapsing toward the sequence head: if the least-ranked reference target sat at position ~300, an unguarded `min − 350` would admit ultra-high-abundance genes whose removal changes sequence length and positional encodings in qualitatively different ways. The realized band and the reference targets' own ranks are persisted in the output metadata under `null_rank_band` and `key_gene_v2_median_ranks` for exact reproducibility audits.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L446-L452), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L608-L614)

## Clean Background Filtering

Before any null target is drawn, candidate genes pass a two-layer exclusion:

| Filter layer | Contents | Rationale |
|---|---|---|
| `EXCLUDE_NULL` set | All 13 APP genes, 4 housekeeping controls, full HDAC family (HDAC1–HDAC11), lineage regulators (ESR1, FOXA1, GATA3), interferon axis (JAK1, JAK2, STAT1, IRF1, NLRC5, CIITA) | Prevents nulls from being "real perturbations in disguise" — any gene with a plausible APP activation mechanism would contaminate the null distribution |
| Prefix filter | `MT-`, `RPL`, `RPS`, `MRPL`, `MRPS` | Mitochondrial and ribosomal protein genes dominate expression ranks genome-wide; deleting them measures transcript composition, not regulatory biology |

This is what makes the nulls *clean background*: rank-matched against the real targets, but depleted of every gene family with a priori mechanistic connection to antigen presentation.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L54-L57), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L454-L459)

## Stratified Eligibility Pools

Rank-matching alone is insufficient for the combinatorial strata: a pair/triple deletion can only be scored in cells where **all** targets are expressed, so low-detection genes would produce empty eligibility sets. The design therefore maintains two pools within the same rank band but different detection windows:

| Pool | Used by | Rank condition | Detection condition | Design consequence |
|---|---|---|---|---|
| `bg_single` | 40 single_del + 25 oe nulls | `[rank_lo, rank_hi]` | `[0.22, 0.72]` | Each gene expressed in ~100–320 core cells → viable per-null cell budget |
| `bg_combo` | 25 combo2 + 25 combo3 nulls | `[rank_lo, rank_hi]` | `[0.35, 0.78]` | Higher floor raises pairwise/triplewise co-occurrence probability above the rejection-sampling viability threshold |

> [!TIP]
> The two detection windows are the hidden load-bearing constraint of the whole design: rejection sampling for combo nulls fails silently (loops exhaust their try budget) if candidate pairs rarely co-occur, and the `[0.35, 0.78]` floor exists precisely so that `len(elig_c) ≥ 25/20` gates succeed within the 5,000/10,000 try caps.

To make eligibility lookups O(1) during null generation, the script pre-indexes each background gene to the set of core-pool cells expressing it (`cell_sets`), so a combo null's candidate cells are a set intersection, not a scan.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L461-L471), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L473-L478)

## Null Strata Generation

The 115 nulls are generated as four strata, each an **exact cardinality and operator match** to a class of real perturbations:

| Stratum | Count | Operator | Cell budget per null | Eligibility gate | P-value floor |
|---|---|---|---|---|---|
| `single_del` | 40 | token delete | ≤ 60 patient-balanced cells | gene expressed (`cell_sets`) | 1/41 = 0.0244 |
| `combo2_del` | 25 | joint delete, 2 targets | ≤ 50 cells | both expressed, ≥ 25 eligible cells | 1/26 = 0.0385 |
| `combo3_del` | 25 | joint delete, 3 targets | ≤ 45 cells | all three expressed, ≥ 20 eligible cells | 1/26 = 0.0385 |
| `oe` | 25 | rank-1 insertion after `<cls>` | fixed 60-cell patient-balanced subset | drawn from `bg_single \ null_single_genes` | 1/26 = 0.0385 |

```mermaid
flowchart TD
    A["Draw 40 genes from bg_single (no replacement)"] --> B["For each: eligible = cell_sets[g]<br/>patient_balanced_subsample → ≤60 cells"]
    B --> C["score_perturbation_v2<br/>mode=delete, target=g"]
    D["Rejection loop (≤5000 tries):<br/>draw pair from bg_combo"] --> E{"len(elig_c) ≥ 25?"}
    E -- no --> D
    E -- yes --> F["≤50 cells, delete pair"]
    G["Rejection loop (≤10000 tries):<br/>draw triple from bg_combo"] --> H{"len(elig_c) ≥ 20?"}
    H -- no --> G
    H -- yes --> I["≤45 cells, delete triple"]
    J["oe_pool = bg_single minus<br/>already-used single null genes"] --> K["Draw 25 genes → rank-1 insert<br/>on fixed 60-cell oe subset"]
    C --> L["null_rows → gf_null_summary.csv"]
    F --> L
    I --> L
    K --> L
```

Three implementation details deserve attention. **Rejection sampling with capped attempts** (5,000 for pairs, 10,000 for triples) prevents infinite loops when co-occurrence is sparse, while the eligibility gates (≥25 / ≥20 cells) guarantee each accepted null has statistical substance. **Patient balancing is re-applied per null** via `patient_balanced_subsample`, which round-robins across the 9 patients rather than naive-shuffling, so no null's cell subset is patient-dominated. **OE nulls share one fixed cell subset** (`oe_null_sub`, 60 cells from the 180-cell OE patient-balanced subset), making the 25 OE nulls exactly comparable to each other — and to the real `oe_STAT1/IRF1/NLRC5` perturbations, which run on the same 180-cell parent subset.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L480-L497), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L499-L521), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L523-L545), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L547-L563), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L137-L158)

## Symmetric Scoring: Nulls as First-Class Perturbations

A critical architectural property is that every null is scored through the **identical** `score_perturbation_v2` function used for the real perturbations — same forward pass, same penultimate-layer token cosine displacements, same APP4/APP13/housekeeping aggregation, same cell-state cosine deltas against Normal-epithelial and TNBC centroids. There is no separate "null scoring path" that could drift from the real one. Each null row records the target's `mean_v2_rank` alongside the full summary metric set (`app4_mean_shift`, `app4_mean_pct`, `app13_*`, `hk_mean_shift`, `delta_cos_normal`, `delta_cos_tnbc`, `global_mean_shift`, `n_cells`), which is what makes downstream rank-vs-shift auditing possible.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L161-L264), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L486-L495)

## Empirical P-Values with Exact Cardinality Matching

After the null table is assembled, every real perturbation is routed to its stratum by mode and target count (`oe` / 3 targets / 2 targets / 1 target) and evaluated against *only* same-cardinality nulls. The empirical p-value is the standard mid-p-free discrete form:

$$p = \frac{1 + \#\{\text{nulls} \geq \text{observed}\}}{1 + N_{\text{nulls}}}$$

This yields the hard floors recorded per perturbation (`p_min_floor = 1/(1+N)`): a single-del perturbation can never report p < 0.0244, and combo/OE perturbations never p < 0.0385. The comparison is one-sided (≥) because the scientific claim is that real perturbations *increase* APP displacement above rank-matched expectation. Three matched nulls metrics are attached to each perturbation: `null_p_app4_shift`, `null_p_app4_pct`, `null_p_delta_normal`, plus null means for effect-size context. The full calibration machinery — including how these floors interact with meta-analysis downstream — is treated in depth in [Empirical P-Value Calibration](13-empirical-p-value-calibration).

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L568-L589)

## Residual Rank-Confounding Audit

Rank matching is an approximation, not a guarantee — so the design includes a self-diagnostic: a Spearman correlation between each single-del null's `mean_v2_rank` and its `app4_mean_shift`. If rank matching worked, residual correlation within the matched band should be weak; a strong positive rho would signal that rank still drives displacement even inside the band, undermining the null interpretation. The statistic (`single_null_rank_vs_shift_rho` / `_p`) is persisted in the `_meta.spec` block of `gf_perturbation_summary.json` alongside `null_rank_band` and `null_counts`, making the health of the null distribution a first-class, machine-readable output. Deeper bias structure analysis builds on this in [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics).

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L592-L610), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L594-L617)

## Artifacts

| Artifact | Producer | Contents |
|---|---|---|
| `results/stage2_geneformer/gf_null_summary.csv` | Stage 2, section 4 | 115 rows: `null_type`, `targets`, `mean_v2_rank`, all summary metrics per null |
| `results/stage2_geneformer/gf_perturbation_summary.json` | Stage 2 | Per-perturbation summaries + `null_p_*` fields + `_meta.spec` (rank band, null counts, rho diagnostic, key gene ranks) |
| `results/stage2_geneformer/gf_<pert>_gene_shifts.csv` | Stage 2 | Per-gene displacement tables (real perturbations; nulls score with `save_gene_df=False` to keep volume bounded) |

Stage 5 reads these directories (`results/stage2_geneformer`, `results/stage3_sctenifold`) as inputs for cross-method residualization and meta-analysis, so the null fields above flow directly into the benchmark conclusions.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L565-L566), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L618-L621), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L25-L31)

## Cross-Engine Contrast: Matched-Null Design Parity

The rank-matched design has a deliberate structural counterpart in the scTenifoldKnk engine: each of the 10 real knockouts receives **100 out-degree- and target-size-matched random KO nulls** (1,000 total alignments), where each null target must fall within ±25% relative GRN out-degree of the real target. Both engines share the same empirical p formula and floor semantics, but match on the axis that confounds *their* displacement metric — token rank for an embedding model, network out-degree for a GRN manifold model:

| Dimension | Geneformer rank-matched nulls | scTenifoldKnk out-degree-matched nulls |
|---|---|---|
| Matching axis | Median V2 token rank (±350 band, floor 400) + detection band | Absolute GRN out-degree (±25% relative) |
| Cardinality matching | Exact (single/combo2/combo3/oe strata) | Exact (same number of KO targets per permutation) |
| Null count | 115 total, shared across perturbation classes | 100 per perturbation, per-perturbation null sets |
| Cell sampling | Patient-balanced subsample per null (≤60 cells) | Fixed 1,000-cell expression matrix (nulls perturb the GRN, not the cells) |
| P-value floor | 0.0244 / 0.0385 by stratum | 1/(1+100) ≈ 0.0099 |
| Fallback | Rejection-loop try caps | Relax to any unused background gene if no ±25% candidate exists |

> [!TIP]
> The ±25% out-degree window (line 342, `abs(out_deg[i]−td)/(td+1e-9) < 0.25`) with a degrade-to-any fallback mirrors the rank band's floor logic: both engines bound how far a null may drift from its real target while guaranteeing the null budget is always reachable.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L18-L18), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L330-L368), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L371-L379)

## Summary and Next Steps

The rank-matched null design converts "is this displacement big?" into "is this displacement bigger than rank-equivalent genes produce?" — the only question the tokenization allows a zero-shot embedding model to answer cleanly. Its four pillars are: (1) median-rank/detection statistics on a patient-balanced pool, (2) a guarded reference band around the real perturbation targets, (3) two detection-stratified clean background pools feeding exact-cardinality rejection-sampled strata, and (4) symmetric scoring with discrete empirical p-values and a persisted residual-rank audit.

Suggested reading path from here:

- Forward: [Empirical P-Value Calibration](13-empirical-p-value-calibration) — how the discrete p-values and floors propagate into benchmark calls
- Upstream: [Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization) and [In-Silico Deletion & Overexpression](9-in-silico-deletion-and-overexpression) — the tokenization and operators being null-controlled
- Contrast: [Manifold Alignment & dRegulation](11-manifold-alignment-and-dregulation) — the scTenifold displacement metric its out-degree-matched nulls calibrate
- Downstream: [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics) — the Stage 5 analysis that consumes both engines' null-calibrated outputs
