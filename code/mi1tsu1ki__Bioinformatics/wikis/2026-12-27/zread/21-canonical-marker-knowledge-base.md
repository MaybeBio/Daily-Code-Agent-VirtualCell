

The **Canonical Marker Knowledge Base** is the biological ground-truth layer of scBridge-FM: a statically curated, fully offline dictionary mapping human cell-type names to authoritative marker gene symbols, paired with deterministic scoring functions that consume it. It serves two distinct masters — it *validates* the model's biological plausibility (by checking whether Integrated Gradients attributions recover known markers) and it *substitutes* for a language model (by providing a zero-dependency GPTCelltype fallback when no local LLM is available). This page explains the knowledge base's internal design, its scoring algorithms, and the exact integration surface that connects it to the interpretability engine and the LLM synergy chain.

Sources: [markers.py](/src/scbridge_fm/markers.py#L1-L5), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L1-L7)

## Design Principles: Static, Curated, Deterministic

The module is deliberately anti-magical: it is a single Python file with **no network calls, no model weights, and no probabilistic behavior**. The module docstring states its contract explicitly — curated human single-cell markers covering *Human Pancreas*, *Human Immune (PBMC / Bone Marrow)*, and *Human Lung* lineages, built "for quantitative Marker Hit Rate@K validation and offline GPTCelltype fallback." This makes the KB the only component in the LLM synergy chain guaranteed to produce identical output on any machine — including a CPU-only Mac with no Ollama installed — which is precisely why the neighboring degradation logic treats it as the terminal fallback tier.

Sources: [markers.py](/src/scbridge_fm/markers.py#L1-L5), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L6-L7)

## The Knowledge Base Data Model

The KB is anchored by two module-level dictionaries. **`CANONICAL_MARKERS`** maps *normalized lowercase cell-type keys* to lists of authoritative human gene symbols, organized into five tissue domains spanning **63 cell-type entries**. Keys follow a normalization convention (lowercase, hyphens collapsed to spaces, e.g. `"cd4+ t cells"`, `"oligodendrocyte precursor cell"`), and within each marker list the **first two genes are treated as primary anchors** — a convention the scoring layer exploits (see below). The companion **`CELLTYPE_DESCRIPTIONS_ZH`** dictionary provides human-readable Chinese biological descriptions (e.g. `"beta": "胰岛 β 细胞（分泌胰岛素 INS，维持血糖稳态的核心内分泌细胞）"`) used to enrich naming reports with functional rationale.

Sources: [markers.py](/src/scbridge_fm/markers.py#L10-L12), [markers.py](/src/scbridge_fm/markers.py#L83-L123)

| Tissue Domain | Source Lines | Entries | Representative Types | Example Anchor Markers |
|---|---|---|---|---|
| Human Pancreas | L13–30 | 17 | `beta`, `acinar`, `psc`, `activated_stellate`, `epsilon` | INS, IAPP / PRSS1, CPA1 / COL1A1, RGS5 |
| Human Immune (PBMC / BM) | L31–47 | 16 | `cd4+ t cells`, `nk cells`, `plasma cells`, `hspcs`, `plasmacytoid dendritic cells` | CD3D, CD4 / GNLY, NKG7 / MZB1, JCHAIN |
| Human Lung | L48–59 | 11 | `type 1`, `type 2`, `ciliated`, `secretory`, `basal 1` | AGER, HOPX / SFTPC, SFTPB / FOXJ1 |
| Pan-Cancer Myeloid Subtypes | L60–71 | 11 | `mono_cd14`, `macro_spp1`, `cdc1_clec9a`, `pdc_lilra4` | S100A8, FCN1 / SPP1, VEGFA / CLEC9A, XCR1 |
| Human Brain / CNS (MS) | L72–80 | 8 | `astrocyte`, `oligodendrocyte a`, `microglial cell`, `sst-expressing interneuron` | AQP4, GFAP / MBP, PLP1 / P2RY12 |

Sources: [markers.py](/src/scbridge_fm/markers.py#L12-L81)

The five domains mirror the five benchmark datasets wired into the experiment suite — pancreas, myeloid, MS, lung, and PBMC are all loaded by `scripts/run_experiments.py` — so every evaluated class label has a KB-backed ground truth. This is a deliberate coupling: the KB's tissue coverage *is* the biological validation surface of the whole project.

Sources: [markers.py](/src/scbridge_fm/markers.py#L3-L4), [run_experiments.py](/scripts/run_experiments.py#L130-L137)

## Cell-Type Resolution Strategy

Two functions turn arbitrary string labels into canonical gene sets. **`normalize_celltype_key`** applies a fixed pipeline — strip whitespace, lowercase, replace hyphens with spaces, collapse double spaces — so that `"CD4-T cells"` and `"cd4+ t cells "` variants converge on one key. **`get_canonical_markers`** then performs an exact dictionary lookup, and on miss falls back to a **bidirectional fuzzy substring match** (`k in key or key in k`) over all keys before returning an empty list. The empty-list terminal case is important: every downstream consumer must tolerate it, and `compute_marker_hit_rate` guards against division-by-zero when the canonical set is empty.

Sources: [markers.py](/src/scbridge_fm/markers.py#L126-L138)

## Quantitative Validation: Marker Hit Rate@K

**`compute_marker_hit_rate`** is the KB's scientific instrumentation. It takes a ranked list of attributed genes and a cell type, upper-cases everything, intersects the top-K genes with the canonical set, and returns a structured verdict. Two normalization subtleties make the metric fair across cell types: the **hit-rate denominator is capped at `min(top_k, len(canonical_set))`** so a cell type with only 8 known markers isn't penalized for the missing 2 slots, and `precision_at_k` is reported separately as hits divided by the actual number of genes examined. The returned dictionary is the *contract* consumed by both the interpretability suite and the REST API:

| Field | Type | Meaning |
|---|---|---|
| `cell_type` | `str` | The queried cell type label |
| `top_k` | `int` | Rank cutoff applied to attributed genes |
| `canonical_count` | `int` | Size of the resolved canonical marker set |
| `hit_count` | `int` | How many top-K genes are canonical markers |
| `hits` | `list[str]` | The matched gene symbols themselves |
| `hit_any` | `bool` | Whether at least one canonical marker was recovered |
| `hit_rate` | `float` | `hit_count / min(top_k, max(canonical_count, 1))`, rounded to 4 dp |
| `precision_at_k` | `float` | `hit_count / len(top_genes)`, rounded to 4 dp |

Sources: [markers.py](/src/scbridge_fm/markers.py#L141-L161)

The primary consumer is `evaluate_marker_attribution_suite` in the interpretability module. For every class it computes **Integrated Gradients** attributions plus CLS attention, blends them with fixed weights `0.75 · IG_normalized + 0.25 · attention_normalized`, extracts the **top-15 driver genes**, and calls `compute_marker_hit_rate` — then enriches each gene record with an `is_canonical` boolean so every reported gene is visibly annotated against the KB. The suite aggregates per-class results into four portfolio metrics: `mean_marker_hit_rate`, `any_marker_hit_ratio`, `mean_precision_at_k`, and `evaluated_classes_with_kb`.

Sources: [interpret.py](/src/scbridge_fm/interpret.py#L77-L136)

The experiment suite runs this exact validation as part of its biological-validation stage — the master script's headline item 5 is "**Biological Validation: Marker Hit Rate@10, In-Silico Knockout Screen & Synergy, Open-Set Discovery + DEG**" — and persists results under the `marker_attribution` key of `experiment_summary.json`. A symmetric baseline comparison exists too: `compute_input_grad_mlp` computes Input×Gradient attributions for the deep MLP baseline "for quantitative Marker Hit Rate comparison," meaning the KB arbitrates whether the foundation model attributes markers *better than* a plain MLP.

Sources: [run_experiments.py](/scripts/run_experiments.py#L5-L6), [run_experiments.py](/scripts/run_experiments.py#L40-L46), [run_experiments.py](/scripts/run_experiments.py#L71), [interpret.py](/src/scbridge_fm/interpret.py#L61-L74)

The results surface both in the generated publication figures and in the interactive workbench — the marker attribution tab renders per-gene canonical flags and hit statistics directly from the pipeline payload (see the workbench marker view below and Figure 5's attribution/dotplot panel).

![Marker attribution workbench tab](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab2_markers.png?raw=true)

![Figure 5: marker attribution and dotplot](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig5_marker_attribution_and_dotplot.png?raw=true)

Sources: [attribute_cell_type in pipeline.py](/src/scbridge_fm/pipeline.py#L236-L258), [generate_figures.py](/scripts/generate_figures.py#L1-L1)

## Deterministic Offline Naming: Weighted Overlap Scoring

**`offline_match_celltype_from_genes`** is the KB's second face: a complete, dependency-free reimplementation of the GPTCelltype *naming* task. Given a ranked gene list, it scores every cell type in the dictionary using a three-part formula that respects gene rank, list length, and anchor genes:

1. **Rank decay weight**: each input gene at 0-based position `i` receives weight `w(i) = 1 / (1 + 0.15·i)` — the top gene counts fully, and influence decays down the ranking.
2. **Length normalization**: the summed weight of matched genes is divided by `√|canonical markers|`, preventing cell types with long marker lists from accumulating inflated scores purely by breadth.
3. **Primary-anchor bonus**: each match against the **first two** canonical markers adds `+0.35`, so evidence like `INS` or `IAPP` (β-cell anchors) dominates over tail markers.

The function returns the top-N candidates, each carrying `cell_type`, `score`, `matched_markers`, `primary_hits`, and a `description_zh` narrative pulled from the KB's description dictionary (with a generic fallback string when a type lacks one).

Sources: [markers.py](/src/scbridge_fm/markers.py#L164-L196)

The project's own test pins this behavior end-to-end: the gene list `["GHRL", "MBOAT4", "PHGR1", "ACSL1"]` — ghrelin-axis markers — must resolve to `"epsilon"` as the top candidate, while the β-cell hit-rate probe `["INS", "IAPP", "FOO", "GCG", "PDX1"]` against `top_k=5` must yield exactly `hit_count == 3`. These assertions double as executable documentation of the scoring semantics.

Sources: [test_core.py](/tests/test_core.py#L90-L94)

> [!TIP]
> The `+0.35` primary-anchor bonus is the single most decisive term in practice: because the first two canonical genes per type are the widely cited "textbook" markers, a single `INS` match can outweigh several tail-gene matches. When extending the KB, always place your two most diagnostic markers first — ordering is functionally significant, not decorative.

## Consumption Map: Who Reads the KB

The KB sits at the center of a small, well-defined fan-out. Everything flows through one import edge (`from scbridge_fm.markers import ...`) and no consumer mutates the dictionaries — read-only access by construction:

```mermaid
graph TD
    KB["markers.py — Canonical Marker KB<br/>CANONICAL_MARKERS + CELLTYPE_DESCRIPTIONS_ZH"]
    RES["Resolution Layer<br/>normalize_celltype_key + get_canonical_markers"]
    SCORE["Scoring Layer<br/>compute_marker_hit_rate + offline_match_celltype_from_genes"]
    IG["interpret.py<br/>evaluate_marker_attribution_suite"]
    PIPE["pipeline.py<br/>attribute_cell_type + name_genes_gptcelltype"]
    LLM["ollama_bio.py<br/>gptcelltype_name_cluster"]
    API["app/server.py<br/>/api/attribute + /api/gptcelltype"]
    EXP["scripts/run_experiments.py<br/>Marker Hit Rate@10 + summary JSON"]
    TEST["tests/test_core.py<br/>hit-rate + epsilon naming assertions"]

    KB --> RES --> SCORE
    SCORE --> IG
    SCORE --> LLM
    IG --> PIPE
    IG --> EXP
    LLM --> PIPE
    PIPE --> API
    SCORE --> TEST
```

Sources: [markers.py](/src/scbridge_fm/markers.py#L126-L196), [interpret.py](/src/scbridge_fm/interpret.py#L16), [pipeline.py](/src/scbridge_fm/pipeline.py#L21-L27), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L18), [run_experiments.py](/scripts/run_experiments.py#L46), [test_core.py](/tests/test_core.py#L18)

The serving path is the workbench's attribute endpoint. `ScBridgePipeline.attribute_cell_type` recomputes the IG + attention blend for a requested cell type, attaches per-gene `is_canonical` flags from `get_canonical_markers`, and returns a `marker_validation` block from `compute_marker_hit_rate` with `top_k=min(10, top_k)` — so the interactive UI and the batch experiment report share byte-identical scoring semantics.

Sources: [pipeline.py](/src/scbridge_fm/pipeline.py#L201-L258), [server.py](/app/server.py#L212-L224)

The live request flow, end to end:

```mermaid
sequenceDiagram
    participant UI as Workbench UI
    participant API as POST /api/attribute
    participant PL as ScBridgePipeline
    participant IG as interpret.py
    participant KB as markers.py KB
    UI->>API: dataset + cell_type + top_k
    API->>PL: attribute_cell_type()
    PL->>IG: compute_integrated_gradients_scbridge()
    IG-->>PL: per-gene IG + CLS attention
    PL->>PL: blend 0.75*IGn + 0.25*Attn, rank Top-K
    PL->>KB: get_canonical_markers(cell_type)
    KB-->>PL: canonical set → is_canonical flags
    PL->>KB: compute_marker_hit_rate(top_genes, top_k=min(10, top_k))
    KB-->>PL: hit_count / hit_rate / precision_at_k
    PL-->>API: top_genes + marker_validation
    API-->>UI: JSON payload
```

Sources: [server.py](/app/server.py#L212-L224), [pipeline.py](/src/scbridge_fm/pipeline.py#L230-L258), [interpret.py](/src/scbridge_fm/interpret.py#L20-L58)

## Degradation Cascade in the LLM Synergy Chain

The KB's most architecturally significant role is as the **terminal fallback tier** of `gptcelltype_name_cluster`. The design inverts the usual order of operations: `offline_match_celltype_from_genes` is executed **unconditionally and first**, before any LLM probing — its results are attached as `offline_candidates` to every response regardless of which mode ultimately wins. Selection then proceeds through three modes, and no failure path exists that bypasses the KB:

```mermaid
flowchart TD
    A["Input: ranked gene list + tissue"] --> B["offline_match_celltype_from_genes<br/>rank-weighted KB scoring — always runs"]
    B --> C{"Explicit offline mode?<br/>offline / kb / __offline__"}
    C -- "yes" --> D["mode: offline_kb<br/>model: canonical_marker_kb"]
    C -- "no" --> E["Probe Ollama /api/tags"]
    E -- "no text model installed<br/>(VL models excluded)" --> D
    E -- "text model found" --> F["POST /api/generate<br/>temperature 0.1, GPTCelltype prompt"]
    F -- "valid JSON response" --> G["mode: ollama_llm"]
    F -- "timeout / HTTP error" --> H["mode: offline_kb_fallback<br/>model: fallback(chosen)"]
    D --> I["Unified response + offline_candidates"]
    G --> I
    H --> I
```

Sources: [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L85-L117), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L119-L182)

| Response Mode | Trigger | `model` Field | Rationale Source | Latency |
|---|---|---|---|---|
| `offline_kb` | `model` ∈ {`offline`, `kb`, `offline_kb`} **or** no Ollama / no text model found | `"canonical_marker_kb"` | KB `description_zh` + matched markers | `0.0` s |
| `ollama_llm` | Ollama reachable, text model selected (e.g. `qwen2.5:32b`) | Actual model name | LLM-generated JSON rationale | Measured, reported in `latency_sec` |
| `offline_kb_fallback` | Exception during the LLM HTTP call | `"fallback({chosen})"` | KB `description_zh` of top offline match | Measured up to failure |

Sources: [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L96-L117), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L157-L182)

In pure offline mode the KB also emits its own **confidence heuristic** rather than delegating to an LLM: `"high"` when the top candidate matched **≥ 3 canonical markers**, `"medium"` when it matched fewer, and `"low"` when nothing hit. The rationale string even degrades gracefully — when no canonical type matches, the response admits it ("离线权威标志基因库无直接命中…") and suggests switching to a local 32B model, making the KB honest about its own coverage limits. Model selection supports this explicitly: passing `offline` / `none` / `__offline__` short-circuits LLM selection to `None`, and vision-language models are categorically excluded from gene-list reasoning.

Sources: [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L41-L58), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L102-L117), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L50-L51)

The perturbation-explanation path in the same module follows the same philosophy with a distinct flavor: `gptcelltype_explain_perturbation`'s offline mode is a `deterministic_pathway_summary` — a template that reformats the measured knockout numbers (latent shift Δz, confidence delta, top affected genes) rather than consulting marker lists, since pathway narrative generation has no KB analog. At the pipeline level, `perturb_genes` chooses between this LLM call (when `use_llm=True`) and an equivalent inline offline template.

Sources: [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L185-L210), [pipeline.py](/src/scbridge_fm/pipeline.py#L306-L327)

> [!TIP]
> Because `offline_candidates` is attached to *every* GPTCelltype response — including successful LLM ones — the workbench can always display what the deterministic KB would have said next to what the LLM claimed. This is what makes the offline-vs-LLM naming benchmark (next catalog page) a controlled comparison rather than an afterthought: both opinions are computed from the same input in the same request.

## Verification & Test Contract

The KB is covered by `test_markers_and_open_set_novelty`, which asserts both scoring primitives against hand-checkable biology (the β-cell and ghrelin cases above). The test lives alongside open-set novelty evaluation in the same file, reflecting the project's framing of the KB as part of the *biological validation* layer rather than mere configuration data. Any change to marker lists, weights, or normalization must keep these two assertions green — they encode the scoring contract precisely.

Sources: [test_core.py](/tests/test_core.py#L90-L110), [test_core.py](/tests/test_core.py#L18)

## Design Trade-offs: Curated KB versus LLM Naming

The two naming engines in the LLM synergy chain embody opposing engineering philosophies, and the KB's design choices are best understood against the LLM they back up:

| Dimension | Canonical Marker KB | Local Ollama GPTCelltype |
|---|---|---|
| Dependencies | None (pure Python dict + arithmetic) | Ollama runtime + multi-GB weights |
| Latency | ~0 s (`latency_sec: 0.0`) | Seconds to minutes (`timeout=120`) |
| Determinism | Bit-identical output on any machine | Temperature 0.1 minimizes but does not eliminate variance |
| Coverage boundary | Hard — 63 curated types, admits misses with `"low"` confidence | Open-ended — can name novel subtypes outside the KB |
| Biological rationale | `description_zh` curated per type | Generated 60–120-character mechanistic narrative |
| VRAM cost | Zero | Significant (`keep_alive` management, explicit eviction via `keep_alive=0`) |
| Testability | Two deterministic unit assertions | Requires live service or mocks |

Sources: [markers.py](/src/scbridge_fm/markers.py#L1-L5), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L20-L27), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L61-L70)

The KB's key limitation is also its key virtue: it can never hallucinate a cell type, but it can only name what curators anticipated. That is why the system positions them as complements — the KB as the always-available floor and regression-testable oracle, the LLM as the open-vocabulary ceiling. Extending the KB to a new tissue is a single-dictionary edit plus two primary-anchor ordering decisions; extending the LLM chain is a weights download.

Sources: [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L102-L117), [markers.py](/src/scbridge_fm/markers.py#L12-L81)

## Where to Go Next

To see the KB's validation output *inside the attribution engine* it scores, read [Integrated Gradients Attribution](18-integrated-gradients-attribution); for the LLM half of the cascade it anchors, continue to [Ollama GPTCelltype Integration](22-ollama-gptcelltype-integration) and then [LLM versus Offline Naming Benchmarks](23-llm-versus-offline-naming-benchmarks), which quantifies the trade-off table above on measured data. The HTTP contract for both consumption endpoints (`/api/attribute`, `/api/gptcelltype`) is specified in [REST API Contract](26-rest-api-contract), and the full experimental run that produces the `marker_attribution` summary block is documented in [Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline).
