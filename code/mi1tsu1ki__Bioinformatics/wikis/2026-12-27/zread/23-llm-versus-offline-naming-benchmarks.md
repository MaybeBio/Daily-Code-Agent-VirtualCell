

This page documents the head-to-head evaluation protocol that pits three zero-shot cell-type **naming engines** — the deterministic Canonical Marker Knowledge Base, the non-reasoning LLM `qwen2.5:32b`, and the long-chain-of-thought LLM `deepseek-r1:32b` — against each other on identical gene inputs. The comparison spans three tasks (closed-set naming, de novo open-set naming, and knockout pathway reasoning), is fully scripted in `scripts/benchmark_gptcelltype_32b.py`, and produces the measured JSON that feeds Figure 7(b). The counter-intuitive headline: on 10 Human Pancreas subtypes, the millisecond-scale offline KB (90–100% accuracy) beats both 32B LLMs (50–70%), while the LLMs win only where the KB structurally cannot — free-text pathway interpretation.

Sources: [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L1-L6), [README.md](README.md#L189-L197)

## Benchmark Design: Three Zero-Shot Task Axes

The benchmark script hard-codes exactly three evaluation axes, each consuming artifacts produced upstream by `scripts/run_experiments.py` (a hard prerequisite — the script aborts if `experiment_summary.json` is missing):

1. **Closed-set naming** — for each of the 10 evaluated pancreas subtypes (`PP, PSC, acinar, alpha, beta, delta, ductal, endothelial, epsilon, mast`), the engine must name the cluster from its Top-10 Integrated Gradients attributed genes, sourced from two attribution models independently: `scbridge_full` (scBridge-FM) and `deep_mlp`. This yields a 2×10 query matrix per engine.
2. **De novo open-set naming** — name the held-out `delta` cluster from its Top-12 Wilcoxon DEGs with `candidate_types=None`, i.e., no candidate list whatsoever.
3. **Double-knockout pathway reasoning** — interpret the measured IAPP+HADH synergy knockout (latent shift Δz, confidence drop, top affected downstream genes).

| Task | Input genes | Candidate list | Upstream artifact | Verified in JSON |
| :--- | :--- | :---: | :--- | :--- |
| Closed-set naming | Top-10 per class, scBridge & MLP | 10 known types | `marker_attribution.per_class` | yes |
| De novo open-set | Top-12 Wilcoxon DEGs | none | `open_set_discovery.hpancreas_holdout_delta` | yes |
| Knockout reasoning | gene pair + Δz + confidence + downstream genes | — | `in_silico_knockout.beta.double_gene_synergy` | yes |

Sources: [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L55-L83), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L2-L13)

## Execution Pipeline and Crash-Safe Persistence

The script executes the offline KB baseline first (instant, deterministic), then sweeps each selected Ollama model sequentially. Two engineering properties matter for reproducibility: per-cell-type results are written to disk **after every single query**, and already-predicted entries are skipped on re-run — making the ~90-minute `deepseek-r1:32b` sweep fully resumable. After each model finishes, `unload_ollama_model` posts `keep_alive=0` so VRAM/RAM is left completely clean, and the results are mirrored back into `experiment_summary.json["gptcelltype_32b"]` — the exact key Figure 7 reads.

```mermaid
flowchart TD
    A["experiment_summary.json<br/>(prerequisite from run_experiments.py)"] --> B["benchmark_gptcelltype_32b.py"]
    B --> C["Task 1: closed-set naming<br/>scBridge Top-10 × MLP Top-10"]
    B --> D["Task 2: de novo open-set naming<br/>delta DEGs, no candidate list"]
    B --> E["Task 3: double-KO reasoning<br/>IAPP + HADH"]
    C --> F["offline_match_celltype_from_genes<br/>deterministic KB baseline"]
    C --> G["gptcelltype_name_cluster<br/>qwen2.5:32b / deepseek-r1:32b"]
    D --> G
    E --> H["gptcelltype_explain_perturbation"]
    F --> I["gptcelltype_32b_benchmark.json<br/>incremental write per query"]
    G --> I
    H --> I
    I --> J["unload_ollama_model<br/>keep_alive=0 VRAM eviction"]
    I --> K["sync into summary['gptcelltype_32b']"]
    K --> L["fig7 panel (b)<br/>generate_figures.py"]
```

Sources: [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L117-L166), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L196-L208), [generate_figures.py](scripts/generate_figures.py#L381-L383)

## The Offline Contender: Rank-Weighted Marker KB Scoring

The offline baseline is `offline_match_celltype_from_genes` in `markers.py`, a deterministic scorer over the curated `CANONICAL_MARKERS` dictionary (~60 cell types spanning pancreas, immune, lung, pan-cancer myeloid, and CNS lineages). The scoring has three deliberate design choices worth internalizing:

- **Rank decay**: each input gene at position *i* carries weight `1/(1 + 0.15·i)`, so the #1 attributed gene contributes 8× the weight of gene #50 — attribution rank is respected, not flattened.
- **Set-size normalization**: matched-weight sums are divided by `√len(markers)`, preventing large marker sets from winning by surface area alone.
- **Primary-marker bonus**: hits against the first two canonical entries earn +0.35 each — GCG at slot 1 of `alpha` is treated as nearly decisive.

> [!TIP]
> The +0.35 primary-marker bonus is the mechanistic root cause of the benchmark's most instructive failure: for the δ cluster's attributed genes (which contain GCG at rank 8 but RBP4 only at rank 1), `alpha` accumulates the primary bonus while `delta` does not — so the KB deterministically mislabels δ as α. The README explicitly attributes this single miss to GCG co-expression, not KB negligence.

Sources: [markers.py](src/scbridge_fm/markers.py#L12-L30), [markers.py](src/scbridge_fm/markers.py#L164-L196), [README.md](README.md#L195)

## The LLM Contender: Three Response Modes of the Ollama Client

`gptcelltype_name_cluster` in `ollama_bio.py` implements the Nature Methods (2024) GPTCelltype paradigm — structured Top-K gene list + tissue context, no images — and is the same engine exposed via `scbridge gptcelltype` on the CLI. The function is tri-modal, and understanding the mode selection is essential for interpreting benchmark rows:

| Mode | Trigger | Latency behavior | Failure semantics |
| :--- | :--- | :--- | :--- |
| `offline_kb` | model name in `{offline_kb, offline, kb}` or no Ollama server | 0.0 s | impossible (is the fallback) |
| `ollama_llm` | text model selected (VL models filtered out) | 47–220 s measured | exceptions degrade to fallback |
| `offline_kb_fallback` | any HTTP/timeout exception | elapsed wait time | error recorded, KB answer substituted |

The LLM prompt enforces a strict JSON contract (`predicted_cell_type`, `predicted_cell_type_zh`, `confidence`, `key_supporting_genes`, `biological_rationale`), runs at `temperature=0.1`, and allocates `num_predict=1536` tokens when the model name matches reasoning signatures (`r1`, `reason`, `think`) versus 512 otherwise. Response parsing strips DeepSeek-R1's `<think>…</think>` blocks before JSON extraction. When a candidate list is supplied, the prompt instructs the model to prefer canonical names from the list *but honestly name out-of-list novel rare subtypes* — the exact affordance the closed-set/de-novo split tests.

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L1-L7), [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L85-L138), [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L140-L169), [README.md](README.md#L147)

## Scoring Protocol: Synonym-Tolerant Semantic Matching

A predicted string is scored correct by `is_semantic_match`: case-insensitive equality, substring containment, or membership in a 13-entry `SYNONYM_MAP`. This tolerance is generous by design and materially affects the numbers — `deepseek-r1:32b` answering `fibroblast` for truth `PSC` is counted correct because `"fibroblast"` is a listed synonym of `psc`, and `gamma`/`pp` are merged. When reading the accuracy table below, treat it as *semantic-family accuracy*, not exact-label accuracy.

Sources: [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L29-L52)

## Measured Results: The Offline KB Wins the Naming War

The committed `gptcelltype_32b_benchmark.json` and the README summary table report the same story from two angles. On closed-set naming, the deterministic KB achieves 90% on scBridge genes and a perfect 100% on MLP genes at sub-millisecond latency; `qwen2.5:32b` reaches 60%/50%; `deepseek-r1:32b` reaches 60%/70% at ~4.8× the latency of its non-reasoning sibling.

| Engine | scBridge Top-10 input | MLP Top-10 input | Mean latency / cluster | De novo δ naming | Behavioral signature |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Offline Marker KB** | **90.0% (9/10)** | **100.0% (10/10)** | **< 0.01 s** | no δ match in top-3 | zero hallucination, fully reproducible |
| `qwen2.5:32b` (non-reasoning) | 60.0% (6/10) | 50.0% (5/10) | 45.34 s | "Acinar cells" (wrong, high conf.) | first-candidate bias, factual gene hallucination |
| `deepseek-r1:32b` (long CoT) | 60.0% (6/10) | 70.0% (7/10) | 220.17 s | "Pancreatic Exocrine Cells" (wrong) | bias eliminated; excels only at KO pathway reading |

![fig7](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig7_openset_and_gptcelltype_32b.png?raw=true)

The figure above is Figure 7: panel (a) plots the held-out δ cluster's Top-10 DEG logFC with canonical δ markers conditionally highlighted in teal alongside the open-set AUROC/AUPRC; panel (b) is the grouped accuracy bars rendered directly from `summary["gptcelltype_32b"]` — offline KB first, then each Ollama model, with MLP-gene and scBridge-gene inputs side by side.

Sources: [README.md](README.md#L189-L197), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L14-L19), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L350-L356), [generate_figures.py](scripts/generate_figures.py#L387-L429)

## Failure Anatomy: When and Why Each Engine Breaks

The per-class `details` records preserve every prediction with its rationale, enabling a failure taxonomy that is far more diagnostic than the accuracy scalars:

| Engine | Verified failure modes | Example evidence |
| :--- | :--- | :--- |
| Offline KB | exactly one miss: δ → α via GCG primary-marker bonus | predicted `alpha` for δ's scBridge genes |
| `qwen2.5:32b` | fabricated marker facts: `mast → PP` with "TPSAB1是胰多肽细胞的特异性标志基因"; `epsilon → acinar` claiming GHRL is an acinar marker | rationales stored verbatim in JSON |
| `deepseek-r1:32b` | `PP → alpha` ("PPY是α细胞的标志基因"); δ → "PP" with Chinese label `脂肪细胞` (adipocyte) — an internal label contradiction; `mast → beta` calling TPSAB1 a β-cell marker | same JSON rationale fields |

Two structural insights emerge. First, **the LLMs fail on exactly the classes where the KB's gene-fact retrieval fails** (δ, ε, PP, mast — the rare/ambiguous endocrine spectrum), suggesting hallucination concentrates where training-disease literature is thin. Second, an interesting protocol leak exists in the deepseek MLP records: the `epsilon` entry is marked correct with latency 300.56 s and its `biological_rationale` is verbatim the KB's Chinese description string — a timeout that silently degraded to the offline fallback yet was still scored into the LLM column.

> [!TIP]
> The ε entry's rationale (`"胰岛 ε 细胞（极稀有内分泌细胞，分泌饥饿素 GHRL）"`) is character-identical to `CELLTYPE_DESCRIPTIONS_ZH["epsilon"]` in markers.py — a fingerprint proving that "LLM accuracy" figures can silently include offline-fallback answers. Audit the `mode`/rationale fields before quoting per-class LLM wins.

Sources: [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L100-L115), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L727-L745), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L826-L843), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L1176-L1194), [markers.py](src/scbridge_fm/markers.py#L84-L89)

## De Novo Open-Set Naming: A Shared Boundary

With `candidate_types=None`, both LLMs receive only 12 Wilcoxon DEGs — `CD9, DUOXA2, RNASE1, IFITM3, IL32, TFPI, AKR1C3, MYL12A, C3, SOX4, SDC4, DHRS3`. Both fail: qwen asserts "Acinar cells" at high confidence with a fabricated rationale (RNASE1/DUOXA2 are not canonical acinar markers), and deepseek answers the more hedged "Pancreatic Exocrine Cells" — still wrong against truth `delta`. The offline KB is even less useful here: its top-3 candidates for the identical DEG set are `macro_lyve1` (score 0.272, sole match RNASE1), `mono_cd16`, and `cd16+ monocytes` — none pancreas-endocrine. The root cause is upstream, not engine-side: this particular holdout's DEG signature simply contains no textbook δ markers (SST, HHEX, LEPR…), so **every text-matching engine is structurally blind**. Figure 7(a) makes this diagnosable by coloring whichever canonical δ markers do appear in the DEG list; here the teal-highlighting set is the reference against which the DEG list's poverty becomes visible.

Sources: [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L168-L183), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L748-L806), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L1216-L1274), [generate_figures.py](scripts/generate_figures.py#L387-L404)

## Pathway Interpretation: The LLM's Asymmetric Win

The third task inverts the ranking. `gptcelltype_explain_perturbation` feeds each model the measured IAPP+HADH knockout statistics (Δz=0.3236, −13.82% β-cell confidence, top downstream genes) under a JSON contract of `summary_zh` + `pathway_keywords`. The non-reasoning qwen2.5:32b returns generic keywords (insulin secretion / cell-identity maintenance / co-expression network) in 54.25 s, while deepseek-r1:32b produces the mechanistically precise trio — β-cell function, **ER stress**, metabolic regulation — correctly identifying `PDIA4` as an ER-stress responder, a claim the README singles out as the LLM stack's genuine contribution. This is the benchmark's core conclusion: the offline KB is unbeatable for *closed-vocabulary naming*, but free-text mechanistic synthesis over quantitative perturbation measurements is a capability the KB cannot have — its offline mode degenerates to a fixed template string interpolating Δz and downstream gene names.

Sources: [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L185-L221), [ollama_bio.py](src/scbridge_fm/ollama_bio.py#L200-L210), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L807-L817), [gptcelltype_32b_benchmark.json](outputs/summary/gptcelltype_32b_benchmark.json#L1275-L1285), [README.md](README.md#L196-L197)

## Reproducing the Benchmark

The sweep requires only that `scripts/run_experiments.py` has produced `experiment_summary.json` and that Ollama serves the pulled 32B text models at `127.0.0.1:11434`; offline environments skip straight to the KB baseline with no functional loss. Model selection is filterable via `--models`, and since predictions are cached per (model, gene-source, cell-type) key, interrupted runs resume from the exact last query.

```bash
python scripts/benchmark_gptcelltype_32b.py                      # both 32B models
python scripts/benchmark_gptcelltype_32b.py --models deepseek-r1:32b   # subset
python scripts/generate_figures.py                               # refresh fig7 from results
```

Latency budgeting matters: at ~45 s and ~220 s per query respectively, one full two-source, ten-class sweep costs ≈15 min (qwen) versus ≈73 min (deepseek) per gene-source set — versus <0.01 s total for the KB baseline. All results persist twice (standalone JSON + `experiment_summary["gptcelltype_32b"]`) so the Web dashboard and Figure 7 stay synchronized without re-running anything.

Sources: [README.md](README.md#L130-L136), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L56-L63), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L120-L127), [benchmark_gptcelltype_32b.py](scripts/benchmark_gptcelltype_32b.py#L201-L208)

## Where to Go Next

The engine internals referenced here are documented in depth elsewhere: the KB contents and scoring live in [Canonical Marker Knowledge Base](21-canonical-marker-knowledge-base), the Ollama client mechanics in [Ollama GPTCelltype Integration](22-ollama-gptcelltype-integration), the open-set holdout that defines the de novo task in [Open-Set Cell Discovery](20-open-set-cell-discovery), the knockout statistics feeding Task 3 in [In-Silico Knockout Engine](19-in-silico-knockout-engine), and the complete figure-rendering pipeline in [Figures and Measured Results](29-figures-and-measured-results).
