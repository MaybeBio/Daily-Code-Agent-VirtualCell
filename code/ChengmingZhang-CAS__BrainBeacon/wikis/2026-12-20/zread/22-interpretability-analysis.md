

BrainBeacon's interpretability layer answers a deceptively narrow question with unusually rigorous machinery: *which molecular input components and genes drive a frozen model's scalar readout?* The entire implementation lives in a single 1,055-line module, `brainbeacon/pipeline/interpretability.py`, which exports twenty-three public functions spanning frozen-model scaffolding, token decomposition, two complementary attribution paradigms (integrated gradients and exact Shapley values), perturbation-based validation, gene-level statistical aggregation, and publication-grade visualization. This page explains the architecture of that module for advanced developers who intend to build attribution experiments on top of it — it deliberately does not re-explain the underlying encoder or latent VAE internals, which are covered in [OmicsFormer Encoder and Flowformer Layers](10-omicsformer-encoder-and-flowformer-layers) and [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives).

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L1-L6), [__init__.py](brainbeacon/__init__.py#L1-L8)

## Design Philosophy: The Frozen-Model Contract

The module opens with an explicit behavioral contract that governs every function inside it: *"Callers own token composition, gene identity, masks, pooling, spatial context, background selection, and the scalar output being explained. These functions never load checkpoints, change parameters, or choose biological labels."* This is a strict separation between **mechanism** (attribution math, maintained here) and **policy** (experimental design, owned by the caller). The consequence is visible throughout the code: `load_frozen_model` loads a checkpoint strictly (`strict=True`) and freezes it in one expression, `molecular_token_components` refuses to run if any base molecular input flag is disabled rather than silently substituting a fallback decomposition, and marker panels must be supplied by the caller with provenance/species filters — "this function never fetches them."

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L1-L6), [interpretability.py](brainbeacon/pipeline/interpretability.py#L17-L45), [interpretability.py](brainbeacon/pipeline/interpretability.py#L48-L52), [interpretability.py](brainbeacon/pipeline/interpretability.py#L137-L145)

Three design invariants recur across the module and should anchor your mental model. First, **fixed positions are sacred**: rank slots, prefix tokens, and padding are never replaced during counterfactual construction — `grouped_component_shapley` actively raises an error if a coalition touched a non-gene position. Second, **invalid is not zero**: unevaluable cells, unmapped cell types, and unobserved genes are returned with explicit `reason` fields or simply absent, never imputed to zero. Third, **completeness is reported, not assumed**: `integrated_gradients` returns a `pass_completeness` flag and the full convergence `history`, and downstream summarizers (`_validate_gene_summary_input`) refuse to aggregate rows whose completeness check failed.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L123-L134), [interpretability.py](brainbeacon/pipeline/interpretability.py#L377-L383), [interpretability.py](brainbeacon/pipeline/interpretability.py#L608-L620), [interpretability.py](brainbeacon/pipeline/interpretability.py#L649-L653)

## Attribution Landscape

The module implements four cooperating layers, which can be read as a pipeline from raw model access up to validated biological claims. The concept map below shows how data flows from the frozen `OmicsFormer` through decomposition and attribution to statistical validation and figures.

```mermaid
flowchart TB
    subgraph S["Layer 1 - Frozen Scaffolding"]
        FM["load_frozen_model"]
        CT["compose_token_embeddings"]
        F1["forward_stage1_tokens"]
        F2["forward_stage2_latent"]
        RC["_FrozenLayerRecompute"]
    end
    subgraph D["Layer 2 - Decomposition"]
        MC["molecular_token_components<br/>gid / homo / rna / esm / dev"]
        TB["estimate_token_backgrounds<br/>rank + global means"]
        BL["build_token_baseline"]
    end
    subgraph A["Layer 3 - Attribution"]
        IG["integrated_gradients<br/>adaptive Gauss-Legendre"]
        SH["grouped_component_shapley<br/>+ exact_shapley"]
        GI["gene_component_integrated_gradients"]
        RE["replacement_effects<br/>+ sample_weight_matched_sets"]
    end
    subgraph V["Layer 4 - Validation & Figures"]
        MT["attribution_marker_tables"]
        CS["cross_slice_gene_consistency"]
        MI["matched_identity_markers"]
        PF["plot_formal_* / plot_component_*"]
    end
    S --> D --> A
    IG --> GI
    RE --> V
    SH --> PF
    A --> MT & CS & MI --> PF
```

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L17-L45)

## Frozen Scaffolding and the OmicsFormer Interface

Attribution begins by reconstructing — bit-for-bit — the forward path the model takes during normal inference, because any drift between the native forward and the attribution forward invalidates the explanation. The module exposes three forward primitives that mirror `OmicsFormer`'s internals. `compose_token_embeddings` reproduces the additive Stage-1 token composition: the base gene embedding lookup, plus scale-weighted ESM enrichment (`model._scale("esm") * projected_esm[ids]`), plus neighbor-deviation projection when `neighbor_enhance` is enabled, plus positional embeddings when `use_pos_emb` is enabled, followed by dropout and the density-token zeroing branch that activates when `use_density_emb` is false.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L55-L74), [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L13-L52)

`forward_stage2_latent` mirrors the `mask_type='hidden'` inference path of `OmicsFormer` without ever decoding expression: Stage-1 embeddings are projected through `linear_bb`, optionally receive Fourier positional encodings of coordinates (`pe_weight * pe_enc(coordinates)`, refused when covariate injection or concatenated PE is configured), pass through `bb_norm`, traverse the encoder stack, pass through `pre_latent_norm`, and finally land in the `latent` model. A `recompute=True` flag routes encoder layers through `_FrozenLayerRecompute`, a custom `torch.autograd.Function` that saves only layer *inputs* in forward and recomputes each frozen layer in backward to obtain input derivatives — a memory-bounded strategy that hard-fails if any layer parameter still requires gradients.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L83-L120), [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L104-L120)

The functions that compose these primitives assume the following model attributes exist and behave as in the native training path. Any custom model subclass used for attribution must satisfy this contract:

| Attribute / method | Role in attribution | Verified at |
|---|---|---|
| `model.embedding(ids, connect_comp, rna_type)` | Base molecular lookup for gene/rank/RNA-type | [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L25-L26) |
| `model._scale("esm"/"dev"/"pos"/"gid"/"homo"/"rna")` | Native additive coefficients reused verbatim in decomposition | [interpretability.py](brainbeacon/pipeline/interpretability.py#L146-L154) |
| `model._encode_layers(...)` / `model.encoder` | Stage-1 token encoder and Stage-2 hidden encoder | [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L52) |
| `model.linear_bb`, `model.bb_norm` | bb-embedding projection into `enc_hid` + LayerNorm | [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L33-L36), [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L97-L101) |
| `model.latent` (`LatentModel`) | Terminal latent head; `forward_stage2_latent` stops here | [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L54-L70) |
| `model.mask_type == "hidden"` | Required evaluation-mode config; enforced with an explicit error | [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L41), [interpretability.py](brainbeacon/pipeline/interpretability.py#L105-L106) |

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L48-L120), [cellformer.py](brainbeacon/bbcellformer/model/cellformer.py#L25-L120)

`forward_stage1_tokens` completes the scaffold by applying the *caller's* pooling weights as a weighted sum over encoded hidden states — the module does not choose pooling, it consumes it. Before any attribution run, `check_output_consistency` compares the attribution forward's scalar output against the native pipeline's output (`allclose` with `atol=1e-4`, `rtol=1e-5`) and returns a structured verdict (`passed`, `max_abs`, `relative_l2`) — the docstring warns explicitly that numerical parity is *not* biological validity, it is only a necessary gate.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L77-L80), [interpretability.py](brainbeacon/pipeline/interpretability.py#L123-L134)

> [!TIP]
> Always run `check_output_consistency` against a native pipeline output before trusting any attribution table. A relative L2 drift above the tolerance means your composed forward diverges from the native path (e.g., a missing positional-embedding scale), and every downstream Shapley or IG number is explaining a different model than the one you think you deployed.

## Token Decomposition and Background Construction

The decomposition layer answers "what is a token made of?" Every Stage-1 token embedding is a sum of *molecular components*, each carrying its native coefficient from the model itself: `gid` (gene identity), `homo` (homology connectivity), `rna` (RNA type), and `esm` (protein language-model enrichment), plus an optional `dev` (neighbor deviation) component when `neighbor_enhance` is enabled. Because coefficients are read from the model rather than re-estimated, the decomposition is exact by construction — and the guard at the top of `molecular_token_components` refuses to run when the base configuration includes mean-bias ablation fallbacks, which would need "their own native decomposition instead of silently using this one."

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L137-L154)

Attribution requires a *background* — the value each component takes in a reference population. `estimate_token_backgrounds` accumulates unweighted valid-gene means across a batched background corpus at two granularities: per-rank means (position in the expression ranking) and a global mean, with unobserved ranks falling back to the global mean. Rank-matched backgrounds control for positional confounds; global backgrounds answer a flatter "typical gene" question. `build_token_baseline` then assembles the counterfactual input: it swaps in background components **only at valid molecular gene positions**, preserves the caller's `fixed_embedding` (rank/prefix/padding inputs), and validates shape, dtype, device, and finiteness via `_check_inputs` before returning.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L157-L198), [interpretability.py](brainbeacon/pipeline/interpretability.py#L201-L232)

## Integrated Gradients: Adaptive, Completeness-Audited

The IG implementation is not a textbook loop — it is an *adaptive* Gauss–Legendre quadrature with an explicit convergence audit. The algorithm starts at `steps=32` nodes, computes per-node gradients of the caller's scalar `forward_score` (which must return exactly one finite scalar per interpolation point, shape `(batch,)`), forms `attribution = (x − b) · mean_gradient`, and checks the **completeness axiom**: the sum of token attributions must reproduce the observed output difference `delta = f(x) − f(b)` within `atol + rtol·|delta|`. On failure, the node count doubles (up to `max_steps=128`) and the process repeats; the final result reports `pass_completeness` and the entire convergence `history` rather than silently returning a failed estimate.

```mermaid
flowchart LR
    A["Start n = steps (32)"] --> B["Gauss-Legendre nodes/weights"]
    B --> C["Batched interpolation points<br/>xx = b + alpha·(x−b)"]
    C --> D["autograd.grad of scalar score"]
    D --> E["attribution = (x−b)·avg grad"]
    E --> F{"Completeness:<br/>|Σattr − Δ| ≤ atol + rtol·|Δ|?"}
    F -- "yes" --> G["Return attributions,<br/>token_scores, history,<br/>pass_completeness=True"]
    F -- "no, n < 128" --> H["n ← min(2n, max_steps)"] --> B
    F -- "no, n = 128" --> I["Return pass_completeness=False"]
```

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L235-L306)

Two constraints deserve attention. The function *refuses to run* under `torch.inference_mode()` because IG requires autograd through the frozen model. And the docstring encodes a subtle batching hazard: the first axis of the input batches interpolation points of **one focal cell**, whose spatial context must not change — a readout that couples batch entries (e.g., through train-mode batch normalization) would silently corrupt the integral. Completeness is reported in float-precision-neutral form: the token reduction is deliberately done in CPU/NumPy to match "the established task's" reduction order, with a comment acknowledging that Torch and NumPy may differ by a few ULPs on float32 sums.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L257-L306)

## Exact Grouped Shapley: Component-Level Game Theory

Where IG asks "which genes matter," the Shapley layer asks "which *molecular component groups* matter," via an exact cooperative game over the component decomposition. `grouped_component_shapley` enumerates all `2^m` coalitions of the `m` components; for each coalition it subtracts the corresponding component *delta* (`real − background`) from the focal input at valid gene positions only, evaluates the frozen model through a callback that must return exactly one finite scalar per coalition, and feeds the complete bitmask-indexed value function to `exact_shapley`.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L347-L395)

`exact_shapley` then computes factorial-weighted marginal contributions in closed form — no sampling approximation is involved — verifies **efficiency** (`Σφ − (v(N) − v(∅)) ≤ 1e-6`, otherwise a hard error), and additionally returns pairwise *interaction* terms defined as the unweighted mean conditional second difference `v(S∪{i,j}) − v(S∪{i}) − v(S∪{j}) + v(S)`. The docstring is careful about scope: interactions are descriptive of the frozen readout, "NOT a retraining or causal effect." A distinctive guard inside the game loop re-verifies, for every coalition, that `changed[~valid_gene_mask] == inputs[~valid_gene_mask]` — the fixed prefix/padding invariant is enforced *per coalition*, not once.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L309-L344), [interpretability.py](brainbeacon/pipeline/interpretability.py#L377-L383)

The two attribution paradigms are complementary rather than redundant, and the module's structure reflects that:

| Dimension | Integrated gradients | Exact grouped Shapley |
|---|---|---|
| Unit of explanation | Per-gene/per-token (dimension-level) | Per component group (gid/homo/rna/esm/dev) |
| Mechanism | Gradient path integral, adaptive quadrature | Complete coalition enumeration, closed-form marginals |
| Cost | O(steps) forward+backward passes | O(2^m) forward passes (m ≈ 4–5 → practical) |
| Axiom audited | Completeness (`pass_completeness`) | Efficiency (`efficiency_error ≤ 1e-6`) |
| Extra outputs | `average_gradients`, convergence `history` | Pairwise `interaction` terms, coalition `values` |
| Best for | Fine-grained gene ranking (feeds marker tables) | Component dependence structure (feeds component plots) |

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L235-L306), [interpretability.py](brainbeacon/pipeline/interpretability.py#L309-L344)

A bridge function, `gene_component_integrated_gradients`, decomposes a *single completed IG path* into per-component gene scores using the linear identity `(x−b)·∇̄ = Σ_components (x_c−b_c)·∇̄`. It returns per-component token scores, a `reconstruction_error` against `ig_result['token_scores']` (checked with `allclose` at `atol=1e-4`), and flags for fixed-position preservation and IG completeness — an explicitly linear decomposition, not a set of separate integration paths.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L558-L588)

## Perturbation-Based Validation: Replacement Effects and Matched Nulls

The third paradigm is direct counterfactual experimentation on token inputs. `replacement_effects` swaps specified token vectors for their baseline values and measures the representational consequence against a fixed reference `z0` via three detached geometry metrics — signed projection drop, cosine distance, and relative L2 — plus optional score drops using `representation_score` in either `"signature"` mode (`Σ|ref·rep|`, matching the public SCimilarity signature-scoring convention) or `"projection"` mode (signed, native-norm-normalized). The reference is always detached, even if it arrived with gradients, so no attribution experiment can leak gradients into the frozen encoder.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L398-L424), [interpretability.py](brainbeacon/pipeline/interpretability.py#L427-L445), [interpretability.py](brainbeacon/pipeline/interpretability.py#L498-L555)

Raw replacement effects are confounded by *what was replaced*: high-pooling-weight tokens moved further from baseline will naturally produce larger geometry shifts. `sample_weight_matched_sets` addresses this by generating null token sets that match the target set's size, native rank-bin counts, total pooling mass (within `total_weight_rtol=0.05`), and sorted weight distribution (within `distribution_rtol=0.20`) — while being sampled "without consulting model outcomes." It returns acceptance statistics and an explicit `usable` verdict (full requested controls, ≥3 distinct sets, median target overlap ≤0.8); poor null diversity is surfaced, not hidden. `fixed_class_support` completes this layer with a differentiable readout — the cosine of a representation against a fixed class-mean contrast direction — that is explicitly documented as "NOT the discrete native weighted kNN"; native kNN outcomes must be reported separately by the caller.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L448-L495), [interpretability.py](brainbeacon/pipeline/interpretability.py#L591-L605)

## Gene-Level Aggregation and Marker Validation

The statistical layer turns raw attribution tensors into auditable tables. All summarizers share a common validator, `_validate_gene_summary_input`, which rejects: mixed attribution objectives in one frame, any row with failed IG completeness, missing gene identity, duplicate `(slice, background, cell, gene)` records, and nonfinite attribution values. This is the enforcement point for the module's "report exclusions before summarizing" discipline.

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L608-L620)

Four analysis functions then build on it, each with a distinct evidentiary role:

| Function | Question answered | Key outputs | Scope discipline |
|---|---|---|---|
| `attribution_marker_tables` | Do external marker genes rank high in |IG|? | Per-cell marker AUROC, IG percentiles, per-type summary, dotplot table | Unmapped types / missing markers → `reason='unmapped_type'` / `'no_marker_or_no_nonmarker'`, never AUROC=0 |
| `cross_slice_gene_consistency` | Do gene ranks agree across slices? | Per-pair Spearman ρ over median IG percentiles of covered genes | `min_coverage=0.5` coverage rule; `eligible` column; unobserved genes absent |
| `conditional_gene_profiles` | What are conditional gene rank profiles? | Median IG percentile + `input_coverage` per (slice, background, type, gene) | Coverage denominator = cells with complete nonempty attribution; duplicate symbols raise |
| `matched_identity_markers` | Do markers beat *input-matched* controls in signed class-support IG? | Per-cell matched gap, marker AUROC | Hungarian assignment matches token-position & pooling-weight percentiles (tolerance 0.1); rival-type shared markers excluded |

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L623-L673), [interpretability.py](brainbeacon/pipeline/interpretability.py#L676-L708), [interpretability.py](brainbeacon/pipeline/interpretability.py#L711-L730), [interpretability.py](brainbeacon/pipeline/interpretability.py#L733-L780)

`matched_identity_markers` deserves a closer look because it is the module's most careful causal-hygiene construction. For each focal cell with a fixed predicted class and rival class, it matches each external marker gene to a control gene using Hungarian assignment (`linear_sum_assignment`) on a cost matrix built from absolute percentile distances in **token position** and **pooling weight** — matching on input properties *only*, never on IG values — then reports the signed IG-percentile gap per pair. This design neutralizes the positional/pooling confound that would otherwise let high-weight tokens masquerade as identity-relevant ones. The companion `summarize_marker_replacements` then aggregates actual marker-token *replacements* against matched-random controls, computing excess support drop and label-change rates, plus a norm-matched sensitivity slice filtered by input L2 displacement (±20%) — with the filter explicitly applied to controls "never on output effects."

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L733-L780), [interpretability.py](brainbeacon/pipeline/interpretability.py#L783-L817)

## Formal Visualization Suite

The plotting functions are opinionated, self-annotating figure builders that all save both PDF (fonttype 42, editable text) and PNG via `_save_attribution_figure`. They read *existing* summary-table schemas — "No model execution or statistical significance is implied" — and several enforce single-slice plotting to prevent silently pooled comparisons.

| Function | Figure anatomy | Encoded caveat |
|---|---|---|
| `plot_component_summary` | Overall component-share bars (rank vs global backgrounds) + per-cell-type heatmaps, shared linear % scale | "Shares are within the tested molecular groups, not task-performance contributions"; `n` annotation auto-generated |
| `plot_component_detail` | Per-cell scatter of absolute share + signed Shapley for one component, type-faceted | "Neighbor inputs, density and position remain fixed" |
| `plot_formal_components` | Paired-slice heatmaps on one 0–100% scale, zero background, all-cells row from full-slice type proportions | All native types retained |
| `plot_formal_markers` | Dot plot: color = conditional |IG| percentile, area = token coverage, outline = catalogue-associated type | Coverage is token presence, "not expression" |
| `plot_identity_validation` | 4 panels: (A) marker matched-IG gaps, (B) marker replacement excess support, (C) native kNN label changes, (D) norm-matched displacement control | "Label change is not accuracy loss" |

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L820-L923), [interpretability.py](brainbeacon/pipeline/interpretability.py#L926-L1054)

## End-to-End Workflow and Quality Gates

A complete attribution experiment chains the layers in a fixed order, with each stage gated by an explicit check before the next may claim validity. The workflow below reflects the control flow embedded in the module's guards and return values.

```mermaid
flowchart TD
    Q0["Compose model + config<br/>(hidden-input Stage 2, base flags on)"] --> S1["load_frozen_model<br/>strict=True, eval, requires_grad_(False)"]
    S1 --> S2["compose_token_embeddings → forward_stage1_tokens<br/>→ forward_stage2_latent"]
    S2 --> G1{"check_output_consistency<br/>vs native output?"}
    G1 -- "fail" --> X["Fix forward drift;<br/>no attribution is valid"]
    G1 -- "pass" --> S3["estimate_token_backgrounds<br/>(rank + global) over caller's corpus"]
    S3 --> S4["build_token_baseline per focal cell"]
    S4 --> S5a["integrated_gradients<br/>(gene-level |IG|)"]
    S5a --> G2{"pass_completeness?"}
    S4 --> S5b["grouped_component_shapley<br/>(component game, 2^m coalitions)"]
    S5a -- "yes" --> S6["gene_component_integrated_gradients<br/>(reconstruction_error checked)"]
    S5a -- "no" --> X2["Exclude cell, report in QC"]
    S6 --> S7["attribution_marker_tables +<br/>conditional_gene_profiles +<br/>cross_slice_gene_consistency"]
    S5b --> S7
    S7 --> S8["matched_identity_markers →<br/>sample_weight_matched_sets →<br/>replacement_effects →<br/>summarize_marker_replacements"]
    S8 --> S9["plot_component_summary / plot_formal_markers /<br/>plot_identity_validation<br/>→ PDF + PNG"]
```

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L48-L134), [interpretability.py](brainbeacon/pipeline/interpretability.py#L157-L232), [interpretability.py](brainbeacon/pipeline/interpretability.py#L235-L395), [interpretability.py](brainbeacon/pipeline/interpretability.py#L558-L817)

For configuration plumbing that determines which decomposition branches are legal (`use_esm_emb`, `neighbor_enhance`, `use_density_emb`, `mask_type`), consult [Configuration System Reference](19-configuration-system-reference). For how the pooling weights consumed by `forward_stage1_tokens` and `replacement_effects` are produced, see [Pooling and Readout Strategies](14-pooling-and-readout-strategies); for where the ESM vectors fed to `compose_token_embeddings` originate, see [Prior Knowledge: Homology and ESM2 Embeddings](8-prior-knowledge-homology-and-esm2-embeddings). To place interpretability within the broader benchmarking story, continue to [Benchmark Scripts for Public Datasets](21-benchmark-scripts-for-public-datasets) and [Clustering and Annotation Metrics](20-clustering-and-annotation-metrics).

Sources: [interpretability.py](brainbeacon/pipeline/interpretability.py#L17-L45), [interpretability.py](brainbeacon/pipeline/interpretability.py#L55-L74)

> [!TIP]
> The cost asymmetry between the two attribution paradigms is the practical planning constraint: `integrated_gradients` scales with token count and needs at most 128 forward+backward passes per cell, while `grouped_component_shapley` needs exactly 2^m forwards per cell — trivial for the default 4–5 molecular groups, but adding even two more components multiplies runtime by 4×. Reserve Shapley for the component-level question and IG for gene-level tables.