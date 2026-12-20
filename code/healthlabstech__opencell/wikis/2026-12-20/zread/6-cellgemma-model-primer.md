

This page explains the model at the heart of the repository: **CellGemma** (`google/cellgemma-e4b`), Google DeepMind's open perturbation-prediction model. It covers the model's identity, the two-stage prediction architecture, the **mean-shift baseline** idea that makes it tractable, the strict prompt contract, the 13 dataset-specific decoders, and how OpenCell's `server/` wraps all of it into an HTTP API. It deliberately stops at the API boundary — serving mechanics, GPU operations, and the browser pipeline belong to later pages.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L31-L37), [README.md](README.md#L1-L12)

![A 3D cell with the genes that moved after a run, red for up and teal for down](https://github.com/healthlabstech/opencell/blob/main/public/media/step-result.webp?raw=true)

## Why OpenCell Exists: The Model Behind the Interface

CellGemma is a lightweight, open model built by Google DeepMind on the Gemma 4 E4B architecture and fine-tuned for one job: predicting how a human cell's gene expression responds to a perturbation — a drug, a gene edit, a cytokine, or a clinical treatment. The model card's front matter pins the essentials: it is a `text-generation` pipeline model, Apache 2.0 licensed, derived from `google/gemma-4-E4B-it`, and tagged for single-cell transcriptomics and perturbation prediction. OpenCell is an independent interface whose entire reason for being is to make this model's output — a wall of ranked gene symbols — visually legible.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L1-L14), [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L28), [README.md](README.md#L1-L12)

Two properties shape everything else in this document. First, CellGemma is **non-conversational**: it does not chat, takes no system prompt, and supports no thinking mode — it consumes a structured description of a cell plus a treatment and emits ranked genes. Second, it is strictly **research use only**; the OpenCell server stamps this notice into every response and refuses anything that is not a prediction request.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L35), [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L389-L393), [server.py](server/server.py#L1-L8)

## The Core Idea: Predict the Residual, Not the Response

The central design decision is that CellGemma does **not** predict the full post-perturbation expression profile. Instead, it predicts the *residual* from a **mean-shift baseline**. The baseline captures the response shared across all perturbations in a dataset — genes that simply go up when anything happens — computed as `max(0, control + mean_delta_global)` using the `mean_delta_global.json` file shipped alongside each decoder. Because the shared component is already subtracted, the language model only has to model the perturbation-specific part, which is the genuinely hard, drug-or-edit-dependent signal.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L37), [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L336), [core.py](server/core.py#L46-L53)

This decomposition is why a *single* CellGemma checkpoint can serve all 13 datasets while the dataset-specific knowledge lives in small, swappable files: one `mean_delta_global.json` per decoder defines each dataset's shared-response fingerprint, and one lightweight decoder reconstructs continuous numbers from the model's ranked output.

```mermaid
flowchart TD
    CT["Control cell expression (controls_sample.json)"] --> BL["Mean-shift baseline<br/>max(0, ctrl + mean_delta_global)"]
    MD["mean_delta_global.json, per dataset"] --> BL
    PT["Perturbation text<br/>drug / CRISPR / cytokine / clinical"] --> P["Fixed prompt<br/>preamble + perturbation + Source: + Mean Global prediction: + Target:"]
    BL --> P
    P --> S1["Stage 1: CellGemma<br/>Gemma 4 E4B, 16K context, sampled generation"]
    S1 --> OUT["Ranked residual DEGs<br/>+GENE up, -GENE down"]
    OUT --> S2["Stage 2: ExpressionDecoder<br/>dataset-specific MLP"]
    BL --> S2
    S2 --> LFC["Continuous expression + LFC vector"]
```

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L39-L51), [core.py](server/core.py#L1-L7)

## Stage 1 — A Gene-Native Language Model

Stage 1 is a decoder-only language model whose most distinctive feature is a **gene-native vocabulary**: the base Gemma 4 tokenizer is extended with 20K human protein-coding gene symbols so that each gene is exactly one token rather than a pile of subword pieces. This matters both for efficiency — a top-1,000 gene list stays compact — and for semantics, since gene symbols become first-class units the model can rank, negate, and attend to as wholes.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L53-L54), [data.js](src/data.js#L35-L37)

The "E4B" name refers to *effective* parameters. E4B uses **Per-Layer Embeddings (PLE)**: every decoder layer gets its own embedding table per token, which is large in total but used only for fast lookups, so the *effective* parameter count is far smaller than the total. The published specification:

| **Property** | **Value** |
| --- | :---: |
| Base architecture | Gemma 4 E4B (Dense) |
| Total parameters | 8B with embeddings |
| Effective parameters | 4.5B |
| Layers | 42 |
| Sliding window | 512 tokens |
| Context length | 16K tokens |
| Vocabulary size | 282K |
| Modalities | Text |
| Output | Ranked residual DEGs (`+GENE` / `-GENE`) |

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L56-L68)

The 16K context is a hard operational constraint: the prompt must carry a preamble, the perturbation description, and *two* ranked lists of up to 1,000 genes each. OpenCell's server tokenizes the wrapped prompt and rejects anything over 15,500 input tokens with a 422 before touching the GPU.

Sources: [server.py](server/server.py#L243-L248)

## Stage 2 — The ExpressionDecoder

Stage 2 turns ranked gene names into numbers. Each dataset ships an **ExpressionDecoder** — a small MLP (`decoders/<dataset>/model.safetensors` plus a `config.json` describing input dimension and hidden widths) that consumes per-gene features and control expression, and outputs a predicted delta. Its feature vector is explicit and rank-aware: `[is_up, rank, n_up, n_down]` plus an 8-way task one-hot, so the decoder knows both *which* genes moved and *how early* they appeared in the model's ranking — order carries meaning, and earlier genes mean larger predicted changes.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L40-L43), [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L351-L353), [core.py](server/core.py#L120-L128)

The decoder's output activation is deliberately engineered: the raw MLP output passes through an ELU-like transform scaled by the control expression, guaranteeing that `baseline + delta` is **never negative** — a physical constraint on expression that a naive regression head would violate. OpenCell reproduces the decoder class verbatim from the card (via `core.make_decoder_class()`, with torch imported lazily so the rest of `core.py` stays testable on CPU-only machines), and `reconstruct()` stitches the pipeline together: parse the ranked output, run the decoder only on the genes the model named, add residuals to the baseline, and return predicted expression plus log-fold change.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L144-L171), [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L253-L274), [core.py](server/core.py#L1-L7)

Decoders are not interchangeable. They are calibrated to a specific dataset's normalization and sequencing technology — bulk L1000 versus single-cell Tahoe, for example — and Google's guidance is explicit that they do not transfer across mismatched assays; new assay types require retraining a decoder on matched data.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L347-L349)

## The Prompt Contract

CellGemma was trained on a **fixed prompt template**, and the model card warns that changing it degrades predictions. OpenCell treats this contract as inviolable: `core.py`'s module docstring states the template "is fixed on purpose," and every prompt is assembled from the same five sections in the same order.

| **Section** | **Content** | **Built by** |
| --- | --- | --- |
| Preamble | Verbatim task instruction (residual-from-mean framing) | `core.PREAMBLE` |
| Perturbation | Field-format description (see table below) | `core.perturbation_text()` |
| `Source:` | Top 1,000 expressed genes of the control cell, highest first | `core.top_genes()` |
| `Mean Global prediction:` | Top 1,000 genes of the mean-shift baseline, same ranking rule | `core.mean_shift_baseline()` |
| `Target:` | Generation cue — nothing follows it | `core.build_prompt()` |

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L187-L193), [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L322-L328), [core.py](server/core.py#L1-L7), [core.py](server/core.py#L80-L101)

Perturbation descriptions must match the field formats seen during training, and OpenCell validates them eagerly, raising `PromptError` before any GPU work:

| **Kind** | **Required format** | **Validation in OpenCell** |
| --- | --- | --- |
| Drug | `Drug name:` + `Drug SMILES:` + `Concentration:` with units (e.g. `0.5 uM`) | rejects missing fields; concentration must contain a digit and a unit character |
| Gene knockdown | `Gene knockdown:` + the gene's knowledge-graph sentence from `kg_sentences.json` — never the bare symbol | rejects genes with no KG sentence |
| Cytokine | Gene symbol + its KG sentence (IFN-γ written as `IFNG` + sentence) | requires KG entry |
| Clinical | Plain-text treatment name | non-empty text |
| Combinatorial | Each perturbation written in full, sequentially | up to 4 genes per request |

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L338-L345), [core.py](server/core.py#L55-L87)

Generation is equally pinned down. The prompt is wrapped in the Gemma 4 turn format — `<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n` — tokenized with `add_special_tokens=False` so `<bos>` is not doubled, and sampled at `temperature=0.7` with `do_sample=True` and up to 8,192 new tokens, stopping on either EOS or the `<turn|>` end-of-turn token. The recommended sampling configuration matches Google's own evaluation setup exactly.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L221-L242), [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L313-L320), [core.py](server/core.py#L23-L24)

> [!TIP]
> The prompt template is fixed *on purpose* — the model card explicitly warns that reordering sections, rewording the preamble, adding a system prompt or a `<|think|>` token degrades predictions. If you ever call OpenCell's API with `include_prompt: true` to inspect a real prompt, treat it as a specimen to replicate, not a template to improve.

Output parsing is forgiving but strict about vocabulary: output is split on whitespace, tokens are classified by leading `+` (up) or `-` (down), the symbol is upper-cased, and anything not present in the dataset's gene list is discarded — duplicates are dropped while preserving the model's ranking order.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L244-L251), [core.py](server/core.py#L104-L117)

## The Decoder Catalog: 13 Datasets, Two Live Today

Google publishes pretrained decoders for 13 datasets across four perturbation families. OpenCell encodes this exact mapping in `core.DATASET_KIND` and exposes it through `GET /datasets`:

| **Family** | **Datasets (server names)** | **Runs live in OpenCell today** |
| --- | --- | --- |
| Drugs (small molecules) | `tahoe`, `l1000`, `emeraldbay`, `sciplex` | Yes — Tahoe-100M |
| Gene knockdown / CRISPR | `k562`, `hepg2`, `jurkat`, `rpe1`, `vcc`, `norman` | Yes — K562 knockdown |
| Cytokines | `parse`, `dong` | Not yet |
| Clinical treatments | `tisch` | Not yet |

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L39-L43), [core.py](server/core.py#L26-L29), [cellgemma/index.html](cellgemma/index.html#L58-L66)

The gap between "decoder exists" and "prediction can run" is a data-availability constraint, not a model one: a live run needs a real untreated control cell from the same dataset, and only two datasets — `tahoe` (drug) and `k562` (knockdown) — ship control cells inside the model repo's `controls_sample.json`. Requests for other datasets fail fast with a 404 that lists exactly what is available.

Sources: [cellgemma/index.html](cellgemma/index.html#L58-L67), [server.py](server/server.py#L216-L226)

> [!TIP]
> Cytokine and clinical treatments are drawn and explained in the OpenCell interface but cannot run live yet — the server's `/datasets` endpoint reports `available: false` for any dataset without shipped control cells. Adding control cells for the remaining datasets is open work tracked on GitHub.

## What the Benchmarks Say

Google validated CellGemma across 10 perturbation benchmarks spanning 32 held-out generalization splits — unseen perturbations, unseen mechanisms of action, unseen donors, unseen cell lines, and unseen combinations — measured as **Pearson Δ** against the mean-shift baseline. The headline pattern is consistent: the model adds the most value exactly where the shared-response baseline is weakest, and less where the baseline is already strong.

| **Dataset** | **Split** | **CellGemma** | **Mean-shift baseline** |
| --- | :---: | :---: | :---: |
| Tahoe | Unseen Pert./Cell | 0.76 ± 0.01 | 0.56 ± 0.02 |
| Tahoe | Unseen Perturbation | 0.56 ± 0.02 | 0.26 ± 0.02 |
| Nadig/Replogle RPE1 | Unseen Perturbation | 0.61 ± 0.02 | 0.54 ± 0.02 |
| VCC | Unseen Perturbation | 0.16 ± 0.02 | 0.11 ± 0.01 |
| TISCH | Cross-Study | 0.28 ± 0.02 | 0.05 ± 0.01 |

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L72-L108)

Two honesty caveats apply, and OpenCell surfaces both: scores vary widely between datasets — from strong to close-to-baseline — and the underlying technical report has not been peer reviewed. Interpretation belongs to the lab, not to the leaderboard.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L73), [cellgemma/index.html](cellgemma/index.html#L77-L78)

## How OpenCell Wraps CellGemma

The model's contract maps cleanly onto OpenCell's server layer: `server/core.py` holds every card-derived rule as pure, testable functions; `server/server.py` is a thin FastAPI shell that validates, queues, generates, and enriches; `server/guard.py` supplies the access key, rate limit, and queue gate; and `server/sources.py` fetches live public numbers about the model's own data lineage (Hugging Face model stats, Tahoe-100M size, CELLxGENE corpus counts, and per-gene NCBI cards via MyGene.info).

```mermaid
flowchart LR
    FE["Browser app<br/>src/live.js"] -->|POST /predict| API["server/server.py<br/>FastAPI"]
    API -->|prompt building + parsing| CORE["server/core.py<br/>pure functions"]
    API -->|key, rate limit, queue| GUARD["server/guard.py"]
    API -->|model assets| HUB["Hugging Face Hub<br/>controls_sample.json<br/>kg_sentences.json<br/>decoders"]
    API -->|tokenize + generate| MODEL["google/cellgemma-e4b<br/>GPU, bfloat16"]
    CORE -->|decode residual| DEC["ExpressionDecoder<br/>one per dataset"]
    SRC["server/sources.py<br/>HF / CELLxGENE / MyGene.info"] -->|live stats, gene cards| API
```

Sources: [core.py](server/core.py#L1-L7), [sources.py](server/sources.py#L1-L8), [server.py](server/server.py#L1-L8)

At startup the server loads tokenizer and model in a background thread (`device_map="auto"`, bfloat16), plus the shared JSON assets; decoders load lazily on first use per dataset and are cached in process state. During a request the pipeline runs exactly the card's recipe — validate dataset and perturbation kind, build baseline and prompt, tokenize, generate under a **single-GPU lock**, parse, reconstruct — and `/health` reports readiness honestly, including load failures.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L131-L135), [server.py](server/server.py#L250-L269)

The response payload is built for visualization rather than for parsing raw text: alongside the model's raw ranked output, it returns deduplicated `up`/`down` gene lists, `top_changes` (largest predicted rises and falls by LFC), `lfc_stats`, prompt/new token counts, per-run timings, `tokens_per_second`, and a `truncated` flag derived from whether generation actually stopped on an end token. Requests may pin a `seed` for reproducibility, since sampling at temperature 0.7 means identical inputs produce different runs by design.

Sources: [server.py](server/server.py#L277-L290), [server.py](server/server.py#L255-L263)

## Capabilities, Limits, and Safety Posture

The card's intended-usage list frames CellGemma as a preclinical and computational-biology tool: in-silico compound screening, therapeutic target prioritization, mechanism-of-action exploration, cross-condition generalization, and a fine-tuning backbone for custom assays. It is not a chat assistant, and it is emphatically not clinical software.

| **Dimension** | **What it does** | **What it does not** |
| --- | --- | --- |
| Interaction | Structured cell + perturbation → ranked residual DEGs | No conversation, no system prompts, no thinking mode |
| Scope | 4 perturbation families across 13 datasets | Only 2 datasets ship runnable control cells today |
| Output | Ranked genes + decoder-reconstructed expression/LFC | No protein structures, no pathway graphs, no cell morphology |
| Safety | Output is gene lists, so conversational risks do not directly apply | No conversational alignment; deployers own downstream safeguards |
| Use | Research hypotheses | Diagnosis, patient care, medical decisions |

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L399-L411), [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L389-L393), [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L413-L417), [cellgemma/index.html](cellgemma/index.html#L80-L86)

The card assigns responsibility for application-level safeguards — laboratory validation and checks against biological baselines — to developers and deployers. OpenCell takes that seriously in its own framing: every prediction is labeled a hypothesis, runs are downloadable but not silently retained, and the built-in simulations use only published, lab-verified examples rather than live model output.

Sources: [cellgemma-model-card.md](tests/fixtures/cellgemma-model-card.md#L393), [data.js](src/data.js#L1-L7)

## Where to Go Next

With the model's contract in hand, the natural reading order follows the request's path through the system. For the big picture first, return to [Architecture Overview](5-architecture-overview); to see the prompt and parsing rules implemented line by line, continue to [Prompt Building & Output Parsing](15-prompt-building-and-output-parsing); for loading, GPU behavior, and the API surface, read [Prediction API & GPU Serving](16-prediction-api-and-gpu-serving). If your interest is how a run's results flow back into the browser, follow [Live Run Pipeline & Results](14-live-run-pipeline-and-results) and [Gene Cards & Live Sources](18-gene-cards-and-live-sources). Newcomers wanting setup instructions should start at [Overview](1-overview), [Quick Start](2-quick-start), and [Three Ways to Run](3-three-ways-to-run).