

This page documents the server-side text contract between the OpenCell model server and `google/cellgemma-e4b`: how a validated HTTP request is compiled into a **fixed, model-card-faithful prompt**, and how the model's raw token stream is parsed back into **ranked gene lists and continuous log-fold-change (LFC) vectors**. The entire pipeline lives in two Python modules — pure logic in `server/core.py` (numpy-only, torch imported lazily) and GPU orchestration in `server/server.py`. For the HTTP surface, serving mechanics, and hardware requirements, see [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving); for the browser-side flow that consumes these responses, see [Live Run Pipeline & Results](14-live-run-pipeline-and-results).

Sources: [core.py](/server/core.py#L1-L6), [server.py](/server/server.py#L1-L7)

## The Two-Stage Prediction Contract

CellGemma never predicts full expression vectors directly. Per the model card, a single checkpoint operates as **Stage 1** — a decoder-only LM with a gene-extended vocabulary that emits ranked residual differentially expressed genes (`+GENE` for upregulated, `-GENE` for downregulated) — while **Stage 2** consists of 13 dataset-specific `ExpressionDecoder` MLPs shipped under `decoders/<dataset>/` that convert those ranked lists plus baseline expression into continuous post-perturbation expression and LFC. The prompt's job is to hand Stage 1 three ranked inputs (perturbation description, control cell, mean-shift baseline); the parser's job is to hand Stage 2 the ranked residual list.

Sources: [cellgemma-model-card.md](/tests/fixtures/cellgemma-model-card.md#L39-L43), [cellgemma-model-card.md](/tests/fixtures/cellgemma-model-card.md#L45-L51)

```mermaid
flowchart LR
    subgraph Stage1["Stage 1 · CellGemma LM"]
        P["Fixed prompt<br/>(preamble + perturbation +<br/>Source + Mean Global + Target)"] --> G["Ranked residual DEGs<br/>+GENE / -GENE tokens"]
    end
    subgraph Stage2["Stage 2 · ExpressionDecoder (per dataset)"]
        G --> F["decoder_features<br/>[is_up, rank, n_up, n_down] + task one-hot"]
        F --> M["MLP forward<br/>ELU-like, scaled by control"]
        M --> R["Continuous expression + LFC"]
    end
    A[controls_sample.json] -.-> P
    B[kg_sentences.json] -.-> P
    C[mean_delta_global.json] -.-> M
```

The one non-negotiable constraint on this contract is that **the prompt template is frozen**. The `core.py` module docstring states it explicitly: the card says changing the template can degrade predictions, so the preamble is stored verbatim and every section label is byte-exact. Unit tests enforce this — `test_preamble_is_verbatim_from_the_model_card` checks the preamble text against the card, and `test_no_system_prompt_or_thinking_token` asserts no system role and no `<|think|>` token ever enters the prompt.

Sources: [core.py](/server/core.py#L1-L6), [test_core.py](/server/tests/test_core.py#L11-L34)

## Anatomy of the Prompt

`build_prompt()` assembles five ordered sections into a single string, ending with an open `"Target: "` for the model to complete. Each section has a dedicated pure function:

| # | Section label | Content | Builder | Data source |
| --- | --- | --- | --- | --- |
| 1 | *(preamble)* | Verbatim task instruction from the model card | `PREAMBLE` constant | Model card |
| 2 | *(perturbation)* | Kind-specific perturbation description | `perturbation_text()` | Request fields + `kg_sentences.json` |
| 3 | `Source:` | Top-1,000 expressed genes of the control cell, highest first | `top_genes()` | `controls_sample.json` |
| 4 | `Mean Global prediction:` | Top-1,000 genes of the mean-shift baseline | `top_genes()` | `mean_delta_global.json` |
| 5 | `Target:` | Empty — generation starts here | Literal string | — |

Sources: [core.py](/server/core.py#L93-L100), [test_core.py](/server/tests/test_core.py#L21-L29)

Two ranking helpers feed sections 3 and 4. `top_genes(values, genes, k=1000)` performs a stable descending sort, **drops non-positive values**, and joins the top-k symbols with spaces; a length mismatch between values and genes raises `PromptError` immediately. `mean_shift_baseline(ctrl_expr, genes, mean_deltas)` computes the "Mean Global prediction" vector as `max(0, control + mean_delta_global)` — the mean shift captures perturbation responses shared across the dataset, so Stage 1 only predicts the residual. It uppercases the delta dictionary keys, refuses any gene missing a delta, and floors the sum at zero so expression is never negative. The `PromptError` exception type is the single failure channel: `server.py` catches it around the whole build step and converts it to HTTP 422.

Sources: [core.py](/server/core.py#L40-L56), [core.py](/server/core.py#L36-L37), [server.py](/server/server.py#L232-L241)

Before tokenization, `wrap_turn()` embeds the prompt in the Gemma 4 conversational envelope: `<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n`. Note that `<bos>` is baked into the wrapper string itself, which is why the tokenizer is later called with `add_special_tokens=False` — adding BOS twice would shift the entire token budget.

Sources: [core.py](/server/core.py#L23-L24), [core.py](/server/core.py#L103-L104), [test_core.py](/server/tests/test_core.py#L17-L18)

## Perturbation Text: Four Kind-Specific Formats

`perturbation_text()` is a small format compiler that rejects invalid inputs **before** they reach the model — the fixed template means there is no room for free-form injection. Each kind mirrors the field formats seen during training:

| Kind | Datasets | Required fields | Emitted format | Validation |
| --- | --- | --- | --- | --- |
| `drug` | tahoe, l1000, emeraldbay, sciplex | `name`, `smiles`, `concentration` | `Drug name: X\nDrug SMILES: Y\nConcentration: Z` | Concentration must contain a digit **and** a letter/`µ` (e.g. `0.5 uM`, `1µM`, `5 mg/kg` pass; `"lots"` fails) |
| `gene` | k562, hepg2, jurkat, rpe1, vcc, norman | `gene` or `genes` (schema caps at 4) | One `Gene knockdown: <sentence>` per gene | Every gene must have a knowledge-graph sentence; a bare symbol is not accepted |
| `cytokine` | parse, dong | `gene` | `GENE <kg sentence>` (symbol then sentence) | KG sentence mandatory |
| `clinical` | tisch | `text` | Plain text, stripped | Non-empty after trim |

Sources: [core.py](/server/core.py#L59-L90), [server.py](/server/server.py#L134-L141), [test_core.py](/server/tests/test_core.py#L90-L157)

The knowledge-graph sentences come from `kg_sentences.json` downloaded from the Hugging Face repo at load time (keys uppercased in `load_all()`), and the `/genes` route exists precisely because gene and cytokine perturbations are impossible without one — the frontend can only offer genes that have a sentence. Dataset/kind compatibility is enforced at the route level: `DATASET_KIND` maps all 13 shipped decoders to their four kinds, and `/predict` rejects mismatches with 422 (with one documented exception: `tisch` accepts `clinical`).

Sources: [server.py](/server/server.py#L39-L56), [core.py](/server/core.py#L27-L31), [server.py](/server/server.py#L216-L226), [server.py](/server/server.py#L202-L209)

## Tokenization and Generation Guardrails

Inside `/predict`, the wrapped prompt is tokenized and measured before any GPU work happens. Three guardrails protect the single-GPU generation window:

1. **Context budget** — if the prompt exceeds 15,500 tokens, the request is refused with 422 (`prompt is N tokens, over the 16K context`). This is a hard stop, not a truncation, because silently clipping `Source:` or `Mean Global prediction:` would change the task semantics.
2. **Stop tokens** — `eot` is resolved to the literal `<turn|>` token id, and generation passes `eos_token_id=[tok.eos_token_id, eot]` so both natural EOS and the turn-closing marker terminate the run.
3. **Serialization** — a `GEN_LOCK` guarantees one generation at a time on the GPU, and the `QueueGate` (`GATE.enter`/`leave`) sheds load with 429 + `Retry-After` when the queue cap is hit. Queue mechanics belong to [FIFO Queue & Backend Failover](21-fifo-queue-and-backend-failover).

Sources: [server.py](/server/server.py#L243-L269), [server.py](/server/server.py#L29-L29)

Sampling is deterministic-by-request: `do_sample=True` with a client-supplied `temperature` (schema-bounded to 0.05–1.5, default 0.7) and an optional `seed` that sets `torch.manual_seed` inside the lock, so a `(seed, temperature)` pair reproduces a run. Output is decoded from `out[0, n_in:]` only — new tokens are sliced off so the prompt is never echoed back into the parsed text.

Sources: [server.py](/server/server.py#L144-L152), [server.py](/server/server.py#L255-L264), [server.py](/server/server.py#L271-L272)

## Parsing Model Output

Stage 1 returns plain text like `+MYC -TP53 +GAPDH -ACTB`. The card's reference implementation does a naive sign-prefix filter; the server's `parse_genes()` is deliberately more defensive, because generation is sampled and can hallucinate or produce noise. Its rules:

| Rule | Behavior | Example |
| --- | --- | --- |
| Sign convention | `+GENE` → upregulated, `-GENE` → downregulated | `+MYC` lands in `up` |
| Vocabulary filter | Genes not in the dataset's `gene_to_idx` are silently dropped | `+NOTAGENE` disappears |
| Deduplication | First occurrence in each direction wins | `+MYC +MYC -MYC` → `up=["MYC"]`, `down=["MYC"]` |
| **Rank-order preservation** | The order the model emitted them is kept | `+MYC +GAPDH` → `up=["MYC", "GAPDH"]` |
| Case normalization | Symbols uppercased | `+myc` → `MYC` |
| Noise tolerance | Tokens shorter than 2 chars, unsigned tokens, and garbage (`<unk>`, `???`, NUL bytes) are ignored | Never raises; returns `([], [])` on empty/garbage input |

Sources: [core.py](/server/core.py#L107-L120), [test_core.py](/server/tests/test_core.py#L165-L199), [cellgemma-model-card.md](/tests/fixtures/cellgemma-model-card.md#L244-L251)

> [!TIP]
> Rank order is not cosmetic — `decoder_features()` encodes each gene's position (`rank`) as an MLP input feature, so shuffling or re-sorting the parsed list would silently corrupt Stage 2 predictions. `parse_genes` must preserve emission order, and its tests assert `up == ["MYC", "GAPDH"]` for input `"+MYC -TP53 +GAPDH -ACTB"`.

Empty output is a valid outcome, not an error: the API tests feed `tok.out = ""` and assert a well-formed response with `up == []` and `down == []`, and garbage output (`"hello world +- -+ <unk> 12345"`) similarly yields empty lists rather than a 500. The response marks whether generation finished cleanly via `stopped_on_end_token` / `truncated`, which lets clients distinguish a complete ranked list from a token-budget cut-off.

Sources: [test_api.py](/server/tests/test_api.py#L255-L267), [server.py](/server/server.py#L274-L275), [server.py](/server/server.py#L283-L285)

## From Ranked Genes to Numbers: `decoder_features` and `reconstruct`

`reconstruct()` is the bridge between text and vectors. It parses the model text, then for every parsed gene builds a 12-wide feature row and runs the dataset's `ExpressionDecoder` under `torch.no_grad()`:

| Slot | Value | Meaning |
| --- | --- | --- |
| 0 | `1.0` / `0.0` | Direction flag (up / down) |
| 1 | `rank` | Position within its direction list (0-based) |
| 2 | `n_up` | Total upregulated genes parsed |
| 3 | `n_down` | Total downregulated genes parsed |
| 4–10 | `0.0` | Unused task one-hot slots |
| 11 | `1.0` | Task selector: **mean_global residual** (the only task this server issues) |

Sources: [core.py](/server/core.py#L123-L131), [test_core.py](/server/tests/test_core.py#L204-L215)

The decoder MLP then predicts a raw scalar per gene, transformed by an ELU-like activation **scaled by the control expression**: for positive raw outputs the delta is the value itself; for negative ones it becomes `ctrl * (exp(x/ctrl) - 1)`, clamped at `max_exp_arg=88` to avoid float overflow. This construction guarantees the reconstructed expression (`baseline + residual`) can never go negative, mirroring the model card reference implementation line for line. Finally `reconstruct` scatters the per-gene deltas into a full-length residual vector (zeros for unparsed genes), computes `pred = baseline + residual`, and returns `(pred, pred - ctrl_expr, up, down)` — the LFC vector is simply the difference from control.

Sources: [core.py](/server/core.py#L174-L200), [core.py](/server/core.py#L203-L219), [cellgemma-model-card.md](/tests/fixtures/cellgemma-model-card.md#L144-L171)

> [!TIP]
> The `ExpressionDecoder` is built by a factory (`make_decoder_class`) so `import torch` stays inside two functions. Everything else in `core.py` is pure numpy — which is exactly why `test_core.py` runs on any machine without a GPU, while GPU-dependent behavior is isolated behind the `live` pytest marker (see [Python Test Layers & Markers](29-python-test-layers-and-markers)).

## What `/predict` Returns

The response surfaces every intermediate of the prompt/parse pipeline, so clients can audit the text-to-number conversion. Alongside `up`/`down` ranked lists and counts, the display-oriented `top_changes` picks the largest rises and falls from the LFC vector (default 12 each, schema-bounded 1–50), and `lfc_stats` summarizes mean-absolute, max, and min values:

| Field | Produced by | Purpose |
| --- | --- | --- |
| `perturbation_text` | `perturbation_text()` | The exact perturbation block sent to the model |
| `prompt` (optional) | `build_prompt()` via `include_prompt: true` | Full prompt echo for debugging |
| `prompt_tokens` / `new_tokens` | tokenizer slice lengths | Budget diagnostics |
| `text` | decoded new tokens | Raw Stage 1 output |
| `up`, `down`, `n_up`, `n_down` | `parse_genes()` | Ranked residual DEGs |
| `top_changes` | `top_changes()` | Display-ready extremes with rounded LFC |
| `lfc_stats` | numpy reductions over `pred - ctrl` | Sanity metrics |
| `stopped_on_end_token` / `truncated` | last-token check | Completeness flag |
| `seconds`, `tokens_per_second`, `sampling` | timing / request echo | Reproducibility and performance |

Sources: [server.py](/server/server.py#L277-L293), [core.py](/server/core.py#L146-L152), [test_api.py](/server/tests/test_api.py#L248-L252)

## Design Principles

Three principles hold the module together. First, **fidelity over flexibility**: the template, preamble, and turn wrapper are constants pinned to the model card, and tests assert byte-exactness rather than semantic similarity. Second, **fail-fast validation**: every malformed input raises `PromptError` at build time and maps to HTTP 422 before a GPU second is spent — missing KG sentences, bad concentrations, unknown genes, and dataset/kind mismatches are all caught upstream. Third, **pure-function separation**: prompt building and parsing are deterministic numpy functions with no model state, making them independently testable, while the only stateful pieces (tokenizer, LM, decoder cache) live behind `get_decoder()`'s lazy, per-dataset load-once cache.

| Principle | Mechanism | Verified by |
| --- | --- | --- |
| Fidelity over flexibility | `PREAMBLE`, `TURN_OPEN/CLOSE` constants; fixed section labels | [test_core.py](/server/tests/test_core.py#L11-L34) |
| Fail-fast validation | `PromptError` → 422 across all four kinds | [test_api.py](/server/tests/test_api.py#L294-L320) |
| Defensive parsing | Vocabulary filter, dedupe, garbage tolerance in `parse_genes` | [test_core.py](/server/tests/test_core.py#L165-L199) |
| Testable core | Pure numpy + lazy `import torch` | [core.py](/server/core.py#L1-L6) |

Sources: [core.py](/server/core.py#L15-L37), [server.py](/server/server.py#L117-L129)

**Where to go next**: the sibling page [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving) covers load-time state, GPU constraints, and the remaining routes; [Gene Cards & Live Sources](18-gene-cards-and-live-sources) explains where `kg_sentences.json` knowledge-graph data and the `/gene/{symbol}` cards come from; and for the model's architecture and benchmark landscape, start with [CellGemma Model Primer](6-cellgemma-model-primer).