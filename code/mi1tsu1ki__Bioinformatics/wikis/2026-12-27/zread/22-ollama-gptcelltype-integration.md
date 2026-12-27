

This page explains how scBridge-FM implements the **Nature Methods (2024) GPTCelltype paradigm** using a *local, optional* Ollama runtime. Rather than sending data to a cloud LLM, the system ships a thin client module (`ollama_bio.py`) that asks a locally-installed 32B model (e.g. `qwen2.5:32b`, `deepseek-r1:32b`) to perform two biological reasoning tasks — **zero-shot cell-type naming** from marker gene lists, and **pathway interpretation of in-silico knockouts** — with a deterministic offline fallback when no LLM is available. We cover the client architecture, the prompt/JSON contract, the three execution modes, the CLI/REST integration surface, the benchmark harness, and the measured results.

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L1-L7), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L1-L6)

## Design Philosophy: On-Demand, Zero-Image LLM Reasoning

The integration is built on three architectural constraints stated directly in the module docstring. First, the LLM receives only a **structured Top-K marker/DEG gene symbol list plus tissue context — never images**, keeping the interaction fully text-based and cheap. Second, inference runs **only on demand at the cluster level**, not per cell, so a 32B model stays practical even on consumer hardware. Third, the module **explicitly releases VRAM via `keep_alive=0`** when requested and **gracefully degrades to the offline curated Canonical Marker Knowledge Base** whenever Ollama is unavailable (for example, on a Mac CPU-only machine). Ollama is therefore a strictly optional *enhancement* layer, never a hard dependency.

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L1-L7), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L1-L6)

The following diagram shows how every naming request resolves into one of three execution modes:

```mermaid
flowchart TD
    A["Gene list + tissue context"] --> B["offline_match_celltype_from_genes<br/>(always computed first)"]
    B --> C{"model argument?"}
    C -->|"offline_kb / offline / kb"| D["mode = offline_kb<br/>model = canonical_marker_kb"]
    C -->|"None / model name"| E["GET /api/tags<br/>discover installed models"]
    E --> F{"text model available?<br/>(VL models excluded)"}
    F -->|"no"| D
    F -->|"yes"| G["POST /api/generate<br/>structured Chinese prompt"]
    G --> H{"HTTP success and<br/>parseable JSON?"}
    H -->|"yes"| I["mode = ollama_llm<br/>predicted_cell_type + rationale"]
    H -->|"no"| J["mode = offline_kb_fallback<br/>error + KB top match"]
    D --> K["offline_candidates attached<br/>to every response"]
    I --> K
    J --> K
```

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L85-L182)

## Model Discovery and Text-Model Selection

Two small helper functions implement hardware-agnostic model management. `list_ollama_models` performs a 2-second-timeout `GET /api/tags` against `http://127.0.0.1:11434` and returns an empty list on *any* exception — this is what makes the whole feature fail-soft. `select_best_text_model` then applies a strict filter: vision-language models are **never** selected for gene-list text reasoning (`"vl" not in m.lower()`), the keywords `offline`/`none`/`__offline__` force the offline KB, and an explicit preferred name is honored only if installed. When no preference matches, a curated priority chain is walked in order.

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L30-L58)

| Priority | Candidate model | Rationale |
|---|---|---|
| 1 | `qwen2.5:32b` | Best measured naming quality among local text models |
| 2 | `deepseek-r1:32b` | Reasoning model (gets larger `num_predict` budget) |
| 3 | `qwen2.5:14b` | Mid-size fallback for tighter VRAM budgets |
| 4 | `qwen2.5:7b` | Small fallback |
| 5 | `qwen2.5-coder:32b` | General-purpose 32B fallback |
| 6 | `llama3.1:8b` | Last-resort small model |

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L20-L27), [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L41-L58)

> [!TIP]
> All Ollama HTTP calls use `httpx.Client(trust_env=False)` — the client deliberately ignores system proxy environment variables, so the integration works identically on corporate proxies and air-gapped machines. The 2-second discovery timeout means a dead Ollama daemon costs at most 2 seconds before the offline KB takes over.

## Zero-Shot Cluster Naming: `gptcelltype_name_cluster`

This is the core GPTCelltype function. Note the ordering: the **offline KB match is computed first** (line 95) and attached to *every* response as `offline_candidates`, even when the LLM succeeds — enabling side-by-side comparison of deterministic vs. generative naming in a single payload. When a live model is chosen, the function builds a Chinese-language prompt that explicitly invokes the "Nature Methods (2024) GPTCelltype 规范", passes the top 15 genes in descending importance, optionally injects a **candidate cell-type list** (with instructions to still name novel rare subtypes honestly if genes point outside the list), and demands a strict JSON object.

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L85-L138)

The LLM I/O contract has three defensive layers:

1. **JSON schema enforcement in the prompt**: the response must contain `predicted_cell_type`, `predicted_cell_type_zh`, `confidence` (`high|medium|low`), `key_supporting_genes`, and `biological_rationale` (a 60–120 character Chinese mechanistic explanation citing specific marker genes).
2. **Think-block stripping**: `_extract_json_block` removes DeepSeek-R1 `<think>...</think>` blocks with a regex before JSON extraction, falling back to a `raw_text` payload if no valid JSON exists.
3. **Adaptive generation budget**: if the selected model name contains `r1`, `reason`, or `think`, `num_predict` is raised from 512 to **1536** to accommodate chain-of-thought tokens; temperature is pinned at **0.1** for reproducible naming.

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L126-L169)

Every call terminates in exactly one of three response modes:

| Mode | `model` field | Trigger | Payload |
|---|---|---|---|
| `ollama_llm` | Selected Ollama model | Successful HTTP 200 + parseable JSON | Prediction, Chinese name, confidence, supporting genes, rationale, `latency_sec` |
| `offline_kb` | `canonical_marker_kb` | Offline keyword passed, or no text model installed | KB top match; confidence set `high` when ≥3 markers matched, else `medium`/`low` |
| `offline_kb_fallback` | `fallback(<chosen>)` | Timeout or HTTP error | Error string + KB top match with `medium`/`low` confidence |

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L96-L117), [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L159-L182)

## Perturbation Reasoning: `gptcelltype_explain_perturbation`

The second LLM task converts *quantitative* in-silico knockout measurements into *qualitative* biological narrative. It consumes five measured inputs — target cell type, knocked-out genes, **latent shift Δz**, **confidence delta**, and the top MLM-predicted affected downstream genes — and asks for a 100–160 character academic-Chinese mechanism interpretation plus three `pathway_keywords`. The generation parameters mirror the naming function (reasoning detection, `num_predict` 1536 vs 400, temperature 0.15), but the no-model path is different: instead of a KB lookup it emits a **deterministic templated summary** that restates Δz, confidence change, and affected genes — so the `/api/perturb` response *always* contains a `bio_reasoning` block, LLM or not.

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L185-L256), [pipeline.py](src/scbridge_fm/pipeline.py#L306-L327)

## Integration Surface: Pipeline, CLI, and REST API

All access paths funnel through a single thin seam in `ScBridgePipeline`. The pipeline imports the three client functions at module load and exposes exactly two wrappers: `name_genes_gptcelltype` (a direct pass-through with `keep_alive="2m"`) and `perturb_genes` (which calls the explanation function *only* when `use_llm=True`, passing the measured knockout statistics from `run_in_silico_knockout`). The FastAPI server adds input hygiene — `POST /api/gptcelltype` strips and upper-cases gene symbols and rejects empty lists with HTTP 400 — and `system_status()` surfaces `ollama_available` plus the VL-filtered model list so the web UI can render model pickers dynamically.

Sources: [pipeline.py](src/scbridge_fm/pipeline.py#L23-L27), [pipeline.py](src/scbridge_fm/pipeline.py#L330-L348), [server.py](app/server.py#L244-L254)

```mermaid
flowchart LR
    subgraph UI["Access layer"]
        CLI["scbridge CLI<br/>gptcelltype / perturb --use-llm"]
        REST["FastAPI server<br/>POST /api/gptcelltype<br/>POST /api/perturb"]
    end
    subgraph Core["scBridge-FM core"]
        P["ScBridgePipeline<br/>name_genes_gptcelltype<br/>perturb_genes"]
        OB["ollama_bio client"]
    end
    subgraph Ext["External runtimes"]
        OL["Ollama daemon<br/>127.0.0.1:11434"]
        KB["Canonical Marker KB<br/>offline_match_celltype_from_genes"]
    end
    CLI --> P
    REST --> P
    P --> OB
    OB --> OL
    OB --> KB
```

Sources: [cli.py](src/scbridge_fm/cli.py#L44-L47), [cli.py](src/scbridge_fm/cli.py#L80-L83), [server.py](app/server.py#L73-L85), [server.py](app/server.py#L227-L241)

| Access path | Command / Endpoint | Key parameters |
|---|---|---|
| CLI naming | `scbridge gptcelltype --genes ... --tissue ... --model ...` | `--model` optional Ollama name |
| CLI perturbation | `scbridge perturb ... --use-llm` | Opt-in LLM reasoning flag |
| REST naming | `POST /api/gptcelltype` | `genes[]`, `tissue`, `model` (nullable) |
| REST perturbation | `POST /api/perturb` | `use_llm: bool = false`, `ollama_model: str?` |
| Status probe | `GET /api/status` | `ollama_available`, `ollama_models` (VL-filtered) |

Sources: [cli.py](src/scbridge_fm/cli.py#L37-L47), [server.py](app/server.py#L73-L85), [pipeline.py](src/scbridge_fm/pipeline.py#L338-L348)

## VRAM Lifecycle and Resumable Benchmarks

Memory hygiene is a first-class concern because a 32B model monopolizes GPU/CPU memory. Three mechanisms cooperate. During interactive use, `keep_alive` defaults to `"2m"` in the pipeline and `"5m"` in the benchmark, so the model stays warm across a short burst of queries and then auto-evicts. After the final query, `unload_ollama_model` posts an empty-prompt generate request with **`keep_alive=0`** to evict the model immediately. During long benchmark runs, the script writes `gptcelltype_32b_benchmark.json` **incrementally after every single cluster** (line 157) and re-enters results already cached in the file on restart (lines 120–127), so an interrupted multi-hour run resumes without re-paying ~45–220 seconds per query.

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L61-L70), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L117-L157), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L201-L209)

## The 32B Benchmark Harness: Three Evaluations

`scripts/benchmark_gptcelltype_32b.py` isolates LLM naming quality from the foundation model by reading upstream artifacts from `experiment_summary.json` (marker attribution, open-set discovery, knockout results) and grading predictions with a **synonym-aware semantic matcher** (`is_semantic_match` + a 13-entry `SYNONYM_MAP` covering Greek-letter aliases like `δ` for delta and morphological variants like "pancreatic ductal"). Matching never requires exact string equality, which is essential since LLMs freely mix "PP", "gamma cell", and "胰多肽细胞".

Sources: [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L29-L52), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L65-L80)

The harness runs three tasks per model, in increasing difficulty:

1. **Closed-set naming**: 10 pancreatic cell types, each named from either scBridge-FM's Integrated-Gradients Top-10 attributed genes or a Deep MLP baseline's Top-10 genes, *with* the candidate list provided as a hint.
2. **Open-set de novo naming**: the held-out `delta` cluster named purely from its 12 Wilcoxon DEGs with `candidate_types=None` — a pure zero-shot generalization probe with no answer list.
3. **Double-knockout reasoning**: biological pathway interpretation of the measured two-gene knockout experiment, executed with `keep_alive=0` as the final query.

Sources: [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L96-L115), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L117-L136), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L168-L199)

```mermaid
flowchart TD
    S0["Load experiment_summary.json<br/>(attribution / open-set / knockout)"] --> S1["Task 1: deterministic Offline KB baseline<br/>scBridge Top-10 vs MLP Top-10 genes"]
    S1 --> S2["Select installed models<br/>(default: qwen2.5:32b, deepseek-r1:32b)"]
    S2 --> S3["Per model: name all 10 clusters<br/>scbridge_genes + mlp_genes, keep_alive=5m<br/>write JSON checkpoint after each cluster"]
    S3 --> S4["Task 2: de novo open-set delta naming<br/>from Wilcoxon DEGs, candidate_types=None"]
    S4 --> S5["Task 3: double-gene knockout reasoning<br/>final query, keep_alive=0"]
    S5 --> S6["unload_ollama_model<br/>VRAM/RAM fully released"]
    S6 --> S7["Persist gptcelltype_32b_benchmark.json<br/>+ merge into experiment_summary.json"]
```

Sources: [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L55-L80), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L201-L209)

## Measured Results

The committed benchmark artifact contains the full per-cluster details across 10 evaluated pancreatic cell types (`PP, PSC, acinar, alpha, beta, delta, ductal, endothelial, epsilon, mast`). Verified headline numbers:

| Evaluator | Gene source | Accuracy | Mean latency/query |
|---|---|---|---|
| Offline KB (deterministic) | scBridge-FM Top-10 | **0.90** (9/10) | 0 s |
| Offline KB (deterministic) | Deep MLP Top-10 | **1.00** (10/10) | 0 s |
| `qwen2.5:32b` | scBridge-FM Top-10 | 0.60 (6/10) | 47.09 s |
| `deepseek-r1:32b` | Deep MLP Top-10 | 0.70 (7/10) | 220.98 s |

Sources: [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L14-L16), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L182-L185), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L350-L356), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L1018-L1022)

Two qualitative probes are also recorded. In the **open-set de novo** task, `qwen2.5:32b` predicted "Acinar cells" for the held-out delta cluster (incorrect, 48.62 s) — while the offline KB's own candidates (`macro_lyve1`, `mono_cd16`) were also wrong, confirming this is a genuinely hard held-out identification problem rather than an LLM-specific failure. In the **double-knockout** task, the model produced a coherent mechanistic narrative for an IAPP + HADH knockout (Δz = 0.3236, −13.82% confidence) with pathway keywords `胰岛素分泌 / 细胞身份维持 / 基因共表达网络` in 54.25 s. The headline finding — deterministic KB matching *outperforms* 32B LLMs on closed-set naming at zero latency — is analyzed in depth on the next page.

Sources: [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L748-L806), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L807-L817)

![fig7_openset_and_gptcelltype_32b](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig7_openset_and_gptcelltype_32b.png?raw=true)

> [!TIP]
> When reproducing the benchmark on your own hardware, rely on the incremental JSON checkpointing: the script skips any `(model, gene_source, cell_type)` triple whose cached prediction is non-empty, so you can stop a run mid-way (e.g. after `qwen2.5:32b`) and restart later with `--models deepseek-r1:32b` without losing prior work — or VRAM, which is forcibly released via `keep_alive=0` at the end of every model's pass.

## Position in the LLM Synergy Stack

This integration sits between two sibling capabilities: upstream, the **attributed gene lists** it consumes come from [Integrated Gradients Attribution](18-integrated-gradients-attribution) and the knockout statistics from [In-Silico Knockout Engine](19-in-silico-knockout-engine); the deterministic fallback it degrades to is documented in [Canonical Marker Knowledge Base](21-canonical-marker-knowledge-base). The open-set probe it evaluates against is built in [Open-Set Cell Discovery](20-open-set-cell-discovery), and the rigorous offline-vs-LLM accuracy comparison is continued in [LLM versus Offline Naming Benchmarks](23-llm-versus-offline-naming-benchmarks). For serving details of the endpoints introduced here, see [REST API Contract](26-rest-api-contract), and for the visualization of these measured numbers see [Figures and Measured Results](29-figures-and-measured-results).
