

This page documents the core virtual perturbation machinery of **Stage 2** (`code/02_geneformer_epithelial_perturb.py`): how Geneformer-V2-104M token sequences are surgically edited to simulate gene deletion and overexpression, how perturbed cells are re-embedded and scored, and how the resulting perturbation plan is structured for downstream null calibration. We assume familiarity with the median-rescaled rank-value tokenization described in [Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization); here we focus strictly on the **operators and scoring** that transform a wild-type (WT) token sequence into a perturbed one.

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L2-L21)

## Architectural Position & Concept Model

Stage 2 sits between cohort construction (Stage 1) and network-based perturbation (Stage 3). Its input is the Wu et al. GSE176078 count matrix plus the three Geneformer-V2-104M dictionaries (token, gene-name-ID, gene-median); its output is a per-gene displacement table and a summary JSON for every perturbation, consumed later by [Empirical P-Value Calibration](13-empirical-p-value-calibration). The entire stage is single-file and deterministic (`SEED = 20261119`), running the BERT encoder (`BertForMaskedLM.from_pretrained(...).bert`) under `torch.no_grad()` on MPS/CPU.

The conceptual dataflow is a fork-join pattern: one WT tokenization pass fans out into 13 experimental perturbations plus 115 matched nulls, all rejoining at a shared scoring function.

```mermaid
flowchart TD
    A["Wu et al. scRNA-seq counts + V2 dictionaries"] --> B["Median-rescaled rank-value tokenization<br/>(encode_cells_v2)"]
    B --> C["WT sequences: [cls] + genes(rank order) + [eos]"]
    C --> D{"apply_perturbation_v2"}
    D -->|"mode='delete'"| E["Remove target tokens;<br/>survivors keep rank order"]
    D -->|"mode='oe'"| F["Remove target occurrences;<br/>insert target token(s) at rank 1"]
    E --> G["Batched forward pass,<br/>penultimate hidden states (L11)"]
    F --> G
    G --> H["Gene displacement:<br/>1 − cos(h_WT, h_PT) per token"]
    G --> I["Directional shift:<br/>Δcos to Normal / TNBC centroids"]
    H --> J["gf_*_gene_shifts.csv<br/>+ gf_perturbation_summary.json"]
    I --> J
```

The diagram's key prerequisite: token sequences are *rank-encoded*, so deleting a token does not merely remove a gene — it also shifts every lower-ranked gene's position, which is precisely the context-dependent effect the foundation model is being probed for.

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L267-L300), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L40-L46)

## The Two Perturbation Operators

Both operators live in `apply_perturbation_v2` and operate purely on token ID/symbol arrays — no count-matrix arithmetic is involved, which is what makes them "zero-shot" edits in token space.

**Deletion (`mode="delete"`)** rebuilds the sequence from scratch: `[<cls>]` + all expressed tokens except targets (preserving their descending rank-value order) + `[<eos>]`. This mirrors Geneformer's standard in-silico knockout semantics.

**Overexpression (`mode="oe"`)** implements a *rank-1 insertion*: existing occurrences of the target symbol are stripped out, then the target token is inserted at index 1 — immediately after `<cls>` — before all remaining genes. The combined sequence is truncated to `MAX_LEN - 2 = 4094` gene tokens, and `<eos>` is always preserved at the end.

| Dimension | `delete` | `oe` |
|---|---|---|
| Target handling | Tokens removed entirely | Existing occurrences removed, then re-inserted at rank 1 |
| Positional semantics | Survivors shift up one rank per removed upstream token | All survivors demoted below rank 1 |
| Sequence length | `L − \|targets\|` | `min(L, 4094)` after truncation |
| `<cls>`/`<eos>` | Both preserved | Both preserved |
| Operator provenance | Geneformer in-silico deletion convention | Faithful reimplementation of `perturber_utils.overexpress_tokens` (documented in-line) |
| Matched null type | `single_del` / `combo2_del` / `combo3_del` | `oe` |

> [!TIP]
> The `oe` branch is annotated as replicating Geneformer's official `perturber_utils.overexpress_tokens` behavior — remove-then-insert-at-rank-1 with `<eos>` preservation. This is not an ad-hoc operator: rank-1 insertion forces the model to treat the target as the cell's dominant transcript, which is the strongest representable overexpression prior in a rank-value vocabulary.

The table below shows concrete sequence-level effects (gene order = descending median-rescaled rank value):

| Perturbation | WT sequence | Perturbed sequence | Structural consequence |
|---|---|---|---|
| `del_HDAC1` | `[cls] B2M, HLA-A, HDAC1, TAP1, ESR1 [eos]` | `[cls] B2M, HLA-A, TAP1, ESR1 [eos]` | Length −1; TAP1/ESR1 each shift up one position |
| `oe_STAT1` | `[cls] B2M, HLA-A, STAT1, TAP1 [eos]` | `[cls] STAT1, B2M, HLA-A, TAP1 [eos]` | STAT1 re-inserted at rank 1; all others demoted |
| `del_HDAC1_HDAC2` | `[cls] B2M, HDAC2, HDAC1, TAP1 [eos]` | `[cls] B2M, TAP1 [eos]` | Combinatorial deletion; both targets dropped in one pass |

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L108-L134), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L44-L45)

## Cell-Level Validity Gating

Not every cell is eligible for every perturbation. In `score_perturbation_v2`, a delete-mode cell is **valid only if the full target set is a subset of its expressed symbols** (`tset.issubset(set(syms))`) — you cannot delete what is not there. Cells failing the gate are silently excluded, and `summary["n_cells"]` reports the post-gate count. OE mode has no presence requirement (insertion is meaningful regardless of endogenous expression), so every cell in the designated subset is valid.

For two target genes whose detection rates are too low to sustain the 450-cell Core Pool gate — JAK2 alone and the JAK1+JAK2 pair — the script builds **secondary pools**: cells are first filtered by explicit count-matrix expression requirements (e.g., `JAK2 + HLA-A + B2M > 0`), then patient-balanced subsampled to ≤200/180 cells, re-tokenized, and re-embedded. This per-perturbation pool construction is why the summary records both a `pool` label and per-pool `target_median_v2_ranks` for secondary deletions.

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L167-L178), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L405-L438)

## Perturbation Scoring Engine

`score_perturbation_v2` is the shared evaluator for all 13 experimental perturbations and all 115 nulls. It performs a batched forward pass on the perturbed sequences (`forward_batched_v2`, length-sorted batching, penultimate layer `hidden_states[-2]`) and extracts two orthogonal effect readouts:

**1. Token-level gene displacement.** For every non-target gene surviving in both sequences, the code locates its position in the WT sequence and its (first-occurrence) position in the perturbed sequence via token ID, then computes cosine similarity between the two penultimate-layer hidden vectors. The displacement is `1 − cos`, averaged across cells per gene, and converted to an empirical percentile within the perturbation. Note that positions are *not* index-aligned — the lookup by token ID is what allows displacement to measure representational drift as genes move through the rank-ordered context.

**2. Cell-state directional shift.** Mean-pooled cell embeddings (gene tokens only, excluding `<cls>`/`<eos>`) are compared against two reference centroids built once at startup: a Normal Epithelial centroid (HLA-A⁺B2M⁺, 200 patient-balanced cells) and a High-APP TNBC centroid (TNBC ∩ HLA-A⁺B2M⁺PSMB8⁺, 200 patient-balanced cells). The directional readout is `Δcos = cos(emb_PT, centroid) − cos(emb_WT, centroid)` for each centroid — a signed indicator of whether the perturbation pushes ER+ cells toward or away from the normal and high-antigen-presentation states.

```mermaid
flowchart LR
    subgraph WT["Cached WT artifacts"]
        H1["h_wt_core<br/>(per-token hidden states)"]
        E1["emb_wt_core<br/>(mean-pooled embeddings)"]
    end
    subgraph PT["Per-perturbation artifacts"]
        H2["h_pt (perturbed token states)"]
        E2["emb_pt"]
    end
    H1 --> M["Token-ID position match<br/>→ cosine per gene"]
    H2 --> M
    M --> S1["gene_shifts.csv:<br/>gene, mean_shift, n_cells, percentile"]
    E1 --> N["Δcos vs centroid_norm / centroid_tnbc"]
    E2 --> N
    N --> S2["summary: delta_cos_normal,<br/>delta_cos_tnbc, app4/app13/hk means"]
```

| Summary metric | Meaning | Interpretation anchor |
|---|---|---|
| `global_mean_shift` | Mean displacement over all scored genes | Global context disruption |
| `app4_mean_shift` / `app4_mean_pct` | Displacement of HLA-A/B2M/TAP1/PSMB8 (mean + percentile) | Primary APP-activation readout |
| `app13_mean_shift` / `app13_mean_pct` | Displacement across the 13-gene full APP panel | Secondary, broader APP readout |
| `hk_mean_shift` | Displacement of ACTB/GAPDH/RPLP0/HPRT1 | Housekeeping negative control |
| `delta_cos_normal` / `delta_cos_tnbc` | Signed directional shift toward normal / TNBC centroids | Phenotype-level trajectory |
| `n_cells`, `n_genes_scored` | Post-validity-gate cardinality | Power/coverage diagnostics |

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L78-L105), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L189-L263), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L309-L323)

## The Perturbation Plan

The experimental design concentrates on the HDAC/JAK-STAT/ER axis and the antigen-presentation machinery. The **ER+ Core Pool** — exactly 50 HLA-A⁺B2M⁺ ER+ malignant epithelial cells per patient × 9 patients = 450 cells — anchors the primary plan; WT encodings and hidden states for these 450 cells are computed once and reused by every perturbation run against the pool.

| Perturbation | Mode | Targets | Cell pool | Cardinality logic |
|---|---|---|---|---|
| `del_HDAC1` / `del_HDAC2` / `del_HDAC3` | delete | single HDAC | Core (450) | Full-pool, presence-gated |
| `del_HDAC1_HDAC2` | delete | 2-gene combo | Core (450) | Requires co-expression of both |
| `del_HDAC1_HDAC2_HDAC3` | delete | 3-gene combo | Core (450) | Requires co-expression of all three |
| `del_JAK1`, `del_STAT1`, `del_ESR1` | delete | single gene | Core (450) | Full-pool, presence-gated |
| `oe_STAT1`, `oe_IRF1`, `oe_NLRC5` | oe | rank-1 insertion | 180-cell patient-balanced subset | 20 cells/patient × 9 |
| `del_JAK2` | delete | JAK2 | Secondary (≤200) | Count-level filter: JAK2+HLA-A+B2M > 0 |
| `del_JAK1_JAK2` | delete | 2-gene combo | Secondary (≤180) | Filter: JAK1+JAK2+HLA-A+B2M > 0 |

Three design invariants are worth noting for anyone extending the plan. First, **patient balancing is uniform**: `patient_balanced_subsample` round-robins across patients so no single donor dominates any pool (max patient share is logged per pool). Second, **per-gene median V2 ranks and detection rates** are computed over the Core Pool (L356–362) and recorded in every perturbation summary as `target_median_v2_ranks` — these are the matching variables for the null design. Third, the OE readout runs on a fixed 180-cell subset so that all three OE perturbations (and their 25 OE nulls) share an identical evaluation cohort.

> [!TIP]
> The WT forward pass for the 450-cell Core Pool is memoized once (`h_wt_core, emb_wt_core`) and threaded through every subsequent `score_perturbation_v2` call — 13 perturbations and 115 nulls all reuse it. If you extend the plan, preserve this pattern: recomputing WT states per perturbation would multiply GPU/MPS cost by ~128× with zero information gain.

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L325-L384), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L336-L354), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L137-L158)

## Handoff to Null Calibration

The scoring engine is deliberately perturbation-agnostic: null deletions of background genes call the *same* `score_perturbation_v2` with `save_gene_df=False`, so null and experimental statistics are computed by identical code paths. The stage assembles **115 cardinality-matched nulls** — 40 `single_del` (P_min = 1/41 = 0.0244), 25 `combo2_del` + 25 `combo3_del` + 25 `oe` (each P_min = 1/26 = 0.0385) — drawn from a rank band derived from the reference targets' median V2 ranks (±350, floored at 400) and filtered against a mechanistic exclusion set (APP genes, HDACs, housekeeping, ER/JAK-STAT regulators, mitochondrial/ribosomal prefixes).

Empirical p-values are then computed per matched null type as `(1 + #{null ≥ observed}) / (1 + n_nulls)` — a +1-corrected empirical CDF that guarantees the reported floors above. The full construction details of the rank-matching bands belong to [Rank-Matched Null Design](12-rank-matched-null-design), and the calibration mathematics to [Empirical P-Value Calibration](13-empirical-p-value-calibration); here we only note the structural contract: every perturbation summary is annotated with `matched_null_type`, `n_nulls`, and `p_min_floor` before serialization.

| Null type | Count | Detection band | Cell budget | P_min floor |
|---|---|---|---|---|
| `single_del` | 40 | 0.22–0.72 | ≤60, patient-balanced | 0.0244 |
| `combo2_del` | 25 | 0.35–0.78 (≥25 co-expressing cells) | ≤50 | 0.0385 |
| `combo3_del` | 25 | 0.35–0.78 (≥20 co-expressing cells) | ≤45 | 0.0385 |
| `oe` | 25 | rank-band, non-confounded | 60 (subset of OE cohort) | 0.0385 |

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L446-L563), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L568-L589)

## Outputs and Reading Path

Stage 2 writes four artifact families into `results/stage2_geneformer/`: the Core Pool cell manifest, per-perturbation gene-shift tables, the null summary table, and a single JSON spec. The JSON preserves flat top-level perturbation keys for downstream compatibility (Stage 5's diagnostics read these) plus a `_meta` block recording the full model/operator specification — including the explicit `"oe_operator": "rank1_insertion"` provenance tag and the Spearman correlation between null rank and shift magnitude, which quantifies residual rank confounding.

| Artifact | Contents | Primary consumer |
|---|---|---|
| `er_core_pool_cells.csv` | Barcode, patient, UMI/gene counts, seq_len per Core Pool cell | Audit of patient balance |
| `gf_<pert_name>_gene_shifts.csv` | Per-gene `mean_shift`, `n_cells`, `percentile` | Stage 5 diagnostics, figures |
| `gf_null_summary.csv` | 115 rows: null type, mean rank, all summary statistics | Null calibration |
| `gf_perturbation_summary.json` | Flat perturbation summaries + `_meta` spec | Cross-modal benchmark alignment |

To continue the Deep Dive in catalog order: the parallel GRN-based engine begins at [pcNet Construction & Tensor Denoising](10-pcnet-construction-and-tensor-denoising); to understand how this stage's output statistics are turned into significance calls, proceed to [Rank-Matched Null Design](12-rank-matched-null-design) and then [Empirical P-Value Calibration](13-empirical-p-value-calibration). For how these scores are ultimately contrasted against the scTenifoldKnk engine's inductive biases, see [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics).
