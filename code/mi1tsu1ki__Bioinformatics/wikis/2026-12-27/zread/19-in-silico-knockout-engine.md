

The In-Silico Knockout Engine is scBridge-FM's perturbation-based interpretability layer: instead of only *observing* what the model attends to (as Integrated Gradients does), it *intervenes* on the expression matrix — setting specific gene columns to zero — and measures how the model's latent state, classification confidence, and reconstruction of downstream genes respond. The engine supports single-gene and combinatorial multi-gene knockouts, projects per-cell latent drift as a perturbation vector field onto 2D coordinates, and wraps all of this in a statistically validated screening protocol (canonical markers vs. random controls, Mann-Whitney U, double-gene synergy). This page documents the engine end-to-end: the counterfactual mechanics in `interpret.py`, the systematic screen, the serving path through the pipeline and REST API, the exact output schema, and how the engine is verified and reproduced.

Sources: [interpret.py](src/scbridge_fm/interpret.py#L1-L19), [run_experiments.py](scripts/run_experiments.py#L1-L11)

## Counterfactual Perturbation Model

The core primitive is `run_in_silico_knockout` — a paired wild-type (WT) vs. knockout (KO) counterfactual executed entirely under `torch.no_grad()`. The requested gene symbols are matched against the model's gene vocabulary **case-insensitively** (uppercased, whitespace-stripped); a `ValueError` is raised only if *none* of the requested genes exist in the vocabulary. The KO matrix is a copy of the WT matrix with the matched gene columns zeroed (`x_ko[:, ko_indices] = 0.0`), leaving all other cells' genes untouched. Both matrices then pass through the same batched inference loop using `model.forward_classify(..., return_recon=True)` under the hardware-aware `amp_context`, yielding three paired tensors per branch: L2-normalized cell embeddings `z`, softmax probabilities `p`, and reconstructed expression `r`.

Sources: [interpret.py](src/scbridge_fm/interpret.py#L139-L183)

> [!TIP]
> Because WT and KO inference run on the *identical* cell set, the design is fully paired — every downstream statistic (latent shift, probability delta, reconstruction delta) is a within-cell difference, so cell-level heterogeneity (batch, depth, subtype mixture) cancels out rather than confounding the perturbation effect.

The three measurable consequences of a knockout are:

1. **Latent drift** — per-cell Euclidean distance `‖z_ko − z_wt‖₂` between the normalized embeddings, reported as `mean_latent_shift` / `std_latent_shift`. This quantifies how much the model's internal representation of identity depends on the gene.
2. **Identity confidence delta** — `prob_delta = p_ko − p_wt` for the target class. A strongly negative `mean_prob_delta` means knocking the gene out collapses the model's confidence that these cells belong to the target cell type.
3. **Co-regulated downstream shifts** — the reconstruction difference `mean(r_ko − r_wt)` per gene, with the knocked-out genes themselves excluded (their `abs_recon` is set to −1.0 before ranking), surfacing the top-12 genes most entangled with the KO targets in the model's learned co-expression manifold.

Sources: [interpret.py](src/scbridge_fm/interpret.py#L180-L210)

## Perturbation Data Flow

The following diagram traces the complete computational path from raw expression to the four output families (drift statistics, probability deltas, downstream genes, vector field):

```mermaid
flowchart TD
    X["WT matrix X (N × G)"] --> M["Mask KO columns<br/>x_ko[:, i] = 0.0"]
    X --> I1["Paired inference<br/>forward_classify + recon"]
    M --> I2["Paired inference<br/>forward_classify + recon"]
    I1 --> Z1["z_wt / p_wt / r_wt"]
    I2 --> Z2["z_ko / p_ko / r_ko"]
    Z1 --> D1["‖z_ko − z_wt‖₂<br/>latent shift per cell"]
    Z2 --> D1
    Z1 --> D2["Δp = p_ko − p_wt<br/>(target class)"]
    Z2 --> D2
    Z1 --> D3["mean recon delta<br/>(KO genes excluded)"]
    Z2 --> D3
    D1 --> O["mean/std shift<br/>prob deltas"]
    D2 --> O
    D3 --> T["Top-12 co-regulated<br/>downstream genes"]
    Z1 --> U["kNN barycentric<br/>2D projection"]
    Z2 --> U
    U --> V["Per-cell perturbation<br/>vector field (dx, dy)"]
```

Sources: [interpret.py](src/scbridge_fm/interpret.py#L139-L233)

## UMAP Perturbation Vector Field

When reference embeddings and 2D reference coordinates are supplied (`ref_embeddings`, `ref_umap`), the engine adds a fourth output: a per-cell **perturbation vector field** showing *where each cell would move* in the 2D map after knockout. The projection avoids requiring the `umap` package's non-parametric `transform`: reference embeddings are L2-normalized, a 15-nearest-neighbor index is built with cosine metric, and each query embedding is mapped via **inverse-distance-weighted barycentric interpolation** of its neighbors' 2D coordinates (`1/(dist + 1e-4)` weights, renormalized). Applying this to both `z_wt` and `z_ko` yields `du = u_ko − u_wt`, and the result carries rounded `x, y, dx, dy` arrays suitable for direct canvas rendering of arrows from each WT position.

Sources: [interpret.py](src/scbridge_fm/interpret.py#L212-L231)

> [!TIP]
> The parameter is named `ref_umap`, but the web serving path actually feeds it a deterministic `PCA(n_components=2, random_state=42)` projection of up to 600 reference-cell embeddings — trading UMAP's cluster aesthetics for reproducibility and zero heavyweight dependencies in the interactive loop. Any 2D embedding works, since only the barycentric geometry matters.

## Systematic Knockout Screen and Statistical Validation

A single gene's latent shift is only meaningful relative to a null distribution. `run_systematic_knockout_screen` provides that framing by comparing knockout effects of **canonical markers** against **randomly sampled expressed non-marker genes**, using the canonical marker knowledge base as the biology oracle:

- **Marker arm**: the top-10 canonical markers of the target cell type that exist in the vocabulary are knocked out one at a time.
- **Control arm**: 25 genes are sampled (seeded, `seed=42`) from genes that are (a) not canonical markers and (b) measurably expressed (`mean_expr > 0.05`), so the null reflects genes the model actually sees.
- **Hypothesis test**: a one-sided Mann-Whitney U test (`alternative="greater"`) checks that marker knockout latent shifts dominate control shifts; the output also reports `fold_enrichment = mean_marker_shift / mean_control_shift` for effect-size intuition.

Sources: [interpret.py](src/scbridge_fm/interpret.py#L236-L279)

```mermaid
flowchart LR
    KB["get_canonical_markers(cell_type)"] --> A["Top-10 in-vocab<br/>canonical markers"]
    A --> K1["Single-gene KO<br/>→ latent shift"]
    C["25 random expressed<br/>non-marker controls"] --> K2["Single-gene KO<br/>→ latent shift"]
    K1 --> MW["Mann-Whitney U<br/>alternative = greater"]
    K2 --> MW
    MW --> FE["fold enrichment<br/>+ p-value"]
    K1 --> SY["Top-2 markers →<br/>double-gene KO"]
    SY --> SD["synergy delta =<br/>shift_AB − (shift_A + shift_B)"]
```

Sources: [interpret.py](src/scbridge_fm/interpret.py#L236-L308)

## Double-Gene Synergy Test

The screen closes with a **combinatorial epistasis probe**: the two markers with the largest individual latent shifts are knocked out *together*, and `synergy_delta = shift_AB − (shift_A + shift_B)` quantifies non-additivity. A positive value indicates super-additive drift — the model treats the pair as encoding redundant-but-entangled identity information whose joint removal disrupts the latent state more than the sum of parts. The synergy record includes the individual shifts, the joint shift, the joint probability delta for the target class, and the top-8 downstream co-regulated genes under the double knockout. Degenerate cases (fewer than 2 samples per arm) fall back to `u=0, p=1.0`, and the screen returns the full ranked marker/control lists alongside summary statistics.

Sources: [interpret.py](src/scbridge_fm/interpret.py#L281-L308)

## Serving Path: Pipeline, REST API, and Reasoning Backend

The engine is exposed to end users through three layers. `ScBridgePipeline.perturb_genes` orchestrates it: it resolves the model checkpoint (with tier preference and LoRA-aware loading), loads the dataset, aligns the matrix to the model vocabulary, selects up to 80 cells of the requested cell type (falling back to the first 80 cells if ground-truth labels are absent), builds the PCA-2D reference from up to 600 cells, and invokes `run_in_silico_knockout` with the vector-field references enabled. It then attaches a **biological reasoning block**: if `use_llm=True`, the perturbation summary (knocked-out genes, latent shift, confidence drop, top affected genes) is sent to the local Ollama GPTCelltype backend for a narrative explanation; otherwise a deterministic offline knowledge-base summary is composed in Chinese, embedding the Δz, confidence delta, and the top-6 affected genes.

Sources: [pipeline.py](src/scbridge_fm/pipeline.py#L260-L328), [pipeline.py](src/scbridge_fm/pipeline.py#L31-L46)

```mermaid
sequenceDiagram
    participant UI as Workbench Tab 3
    participant API as POST /api/perturb
    participant Pipe as pipeline.perturb_genes
    participant KO as run_in_silico_knockout
    participant LLM as GPTCelltype backend
    UI->>API: {dataset, cell_type, genes[], use_llm}
    API->>Pipe: perturb_genes(demo.h5ad, ...)
    Pipe->>Pipe: select ≤80 target-type cells
    Pipe->>Pipe: PCA-2D reference (≤600 cells)
    Pipe->>KO: paired WT/KO counterfactual
    KO-->>Pipe: shift, Δp, downstream, umap_vectors
    alt use_llm = true
        Pipe->>LLM: explain perturbation
        LLM-->>Pipe: bio_reasoning
    else offline
        Pipe-->>Pipe: offline KB summary (zh)
    end
    Pipe-->>API: result dict
    API-->>UI: JSON payload
```

Sources: [server.py](app/server.py#L227-L241)

The REST contract is compact. The FastAPI endpoint accepts a `PerturbRequest` and translates errors (unknown cell type, missing dataset) into HTTP 400 responses:

| Field | Type | Default | Purpose |
|---|---|---|---|
| `dataset` | `str` | `"hpancreas"` | Demo slice key (`hpancreas` / `myeloid` / `ms`) |
| `cell_type` | `str` | required | Target class resolved against checkpoint `class_names` |
| `genes` | `list[str]` | required | KO targets, case-insensitive, multi-gene supported |
| `tier` | `str \| None` | `None` | Model tier override (`light`/`base`/`large`) |
| `use_llm` | `bool` | `False` | Enable Ollama GPTCelltype narrative reasoning |
| `ollama_model` | `str \| None` | `None` | Local LLM model name override |

Sources: [server.py](app/server.py#L73-L80), [server.py](app/server.py#L227-L241)

The workbench renders the returned payload as the interactive knockout view, combining the vector field with confidence and downstream-gene readouts:

![In-Silico Knockout Tab](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab3_knockout.png?raw=true)

Sources: [ui_tab3_knockout.png](docs/ui_tab3_knockout.png)

## Output Schema Reference

Single knockout (`run_in_silico_knockout`):

| Key | Type | Semantics |
|---|---|---|
| `knocked_out_genes` | `list[str]` | Vocabulary-matched KO genes actually applied |
| `n_cells` | `int` | Number of cells in the counterfactual |
| `mean_latent_shift` / `std_latent_shift` | `float` | Mean/per-cell spread of `‖z_ko − z_wt‖₂` |
| `mean_prob_wt` / `mean_prob_ko` / `mean_prob_delta` | `float` | Target-class confidence before/after and the delta |
| `top_affected_genes` | `list[dict]` | Up to 12 co-regulated genes with `delta_expr` and `abs_delta` |
| `umap_vectors` | `dict` | Optional `{x, y, dx, dy}` arrays for the 2D vector field |

Screen (`run_systematic_knockout_screen`):

| Key | Type | Semantics |
|---|---|---|
| `marker_knockouts` / `control_knockouts` | `list[dict]` | Per-gene `{gene, group, latent_shift, prob_delta}`, ranked by shift |
| `mean_marker_shift` / `mean_control_shift` | `float` | Group-level drift means |
| `fold_enrichment` | `float` | Marker-to-control shift ratio |
| `mann_whitney_u` / `p_value` | `float` | One-sided U statistic and p-value |
| `double_gene_synergy` | `dict \| None` | `{gene_a, gene_b, shift_a, shift_b, shift_ab, synergy_delta, prob_delta_ab, top_affected_genes}` |

Sources: [interpret.py](src/scbridge_fm/interpret.py#L201-L233), [interpret.py](src/scbridge_fm/interpret.py#L298-L308)

## Verification and Reproduction

Engine correctness is pinned by a dedicated unit test that constructs a 48-gene model with LoRA adapters injected, knocks out `["INS", "GCG"]` simultaneously, and asserts that the applied KO list round-trips exactly, the latent shift is non-negative, and downstream affected genes are reported. This verifies the multi-gene combinatorial path — not just single-gene masking — on CPU with no external data.

Sources: [test_core.py](tests/test_core.py#L75-L87)

At experiment scale, the master suite ([Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline)) runs the screen as stage **[5/6]** on the hPancreas benchmark: for each of the `beta`, `alpha`, and `acinar` classes it draws 120 test cells, applies the screen with 25 random controls, and persists results per cell type into `summary["in_silico_knockout"]` with per-type resume-skip semantics — each result is checkpointed to disk immediately, so an interrupted suite never recomputes a completed screen. The console output reports marker vs. control shift, fold enrichment, and the Mann-Whitney p-value per cell type, and the aggregated visual result is rendered as the publication figure `fig6_in_silico_knockout_and_synergy.png` (see [Figures and Measured Results](29-figures-and-measured-results)).

Sources: [run_experiments.py](scripts/run_experiments.py#L700-L718), [fig6_in_silico_knockout_and_synergy.png](outputs/figures/fig6_in_silico_knockout_and_synergy.png)

## Positioning Within the Interpretability Suite

The knockout engine is the *causal* counterpart to the *observational* methods in this suite. Attribution ([Integrated Gradients Attribution](18-integrated-gradients-attribution)) asks "which genes does the model look at?"; the knockout engine asks "which genes does the model actually *depend on*?" — the two can diverge when attention is diffuse but the latent state is sensitive to few inputs. Its validation arm consumes the same canonical marker knowledge base that powers offline naming ([Canonical Marker Knowledge Base](21-canonical-marker-knowledge-base)), its confidence-drop analysis shares the prototype head with [LoRA Adapters and Prototype Head](9-lora-adapters-and-prototype-head), and its novelty-adjacent sibling — detecting genuinely unseen identities rather than perturbing known ones — is documented in [Open-Set Cell Discovery](20-open-set-cell-discovery). For integration details of the `/api/perturb` endpoint within the broader HTTP surface, continue to [REST API Contract](26-rest-api-contract), and for the canvas rendering techniques behind the vector field, see [Zero-CDN Canvas Visualization](25-zero-cdn-canvas-visualization).
