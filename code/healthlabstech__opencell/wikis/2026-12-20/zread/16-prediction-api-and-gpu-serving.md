

The `server/` directory wraps `google/cellgemma-e4b` in a FastAPI application designed for one specific environment: a single machine with a single NVIDIA GPU. This page explains how the `/predict` endpoint turns a JSON request into a generation call on the GPU, how the model and its per-dataset decoders are loaded and kept warm, and the three supported ways to serve the stack (`start.sh`, `run.sh`, Docker). Prompt construction internals and output parsing semantics are covered in depth on [Prompt Building & Output Parsing](15-prompt-building-and-output-parsing); here we focus on the API contract and the GPU serving architecture.

Sources: [server.py](/server/server.py#L1-L7), [README.md](/server/README.md#L1-L6)

## The Single-GPU Serving Model

The entire API is shaped by one physical constraint, stated directly in the source: `GEN_LOCK` is a `threading.Lock` guarding "one generation at a time on the single GPU" ([server.py](/server/server.py#L29)). The server intentionally runs uvicorn with `--workers 1` in every launch method ([run.sh](/server/run.sh#L14), [start.sh](/server/start.sh#L41), [Dockerfile](/server/Dockerfile#L15)), so the process is single-worker, single-threaded-for-generation, and queue-bounded. This means concurrent HTTP requests do not multiply GPU throughput — they either serialize on the lock or get rejected when the queue is full. The `/health` endpoint surfaces the hardware reality back to clients: the detected GPU name (`torch.cuda.get_device_name(0)`), the device string, the dtype, and call/error counters ([server.py](/server/server.py#L157-L167)).

The following sequence shows the full life of a prediction request:

```mermaid
sequenceDiagram
    participant C as Client (explorer)
    participant F as FastAPI /predict
    participant Q as QueueGate + RateLimiter
    participant G as GEN_LOCK (GPU)
    participant M as CellGemma model
    participant D as ExpressionDecoder

    C->>F: POST /predict (JSON)
    F->>F: require_key + _rate_limit + validation
    F->>F: build prompt (baseline, perturbation text)
    F->>F: tokenize, check ≤15500 tokens
    F->>Q: GATE.enter(max_queue)
    Q-->>F: 429 if queue full
    F->>G: acquire GEN_LOCK
    G->>M: model.generate(do_sample=True)
    M-->>G: generated token ids
    G-->>F: release lock
    F->>D: reconstruct() → MLP deltas
    D-->>F: predicted expression
    F-->>C: JSON (up/down genes, lfc, timing)
```

Sources: [server.py](/server/server.py#L28-L29), [server.py](/server/server.py#L212-L293), [README.md](/server/README.md#L6)

## Endpoint Surface

Seven routes make up the API. All model-dependent routes require a bearer key (enforced by `require_key`, which returns a 401 pointing users to the Connect screen) except `/health`, which is deliberately open so monitoring tools and pairing screens can check readiness without credentials ([server.py](/server/server.py#L95-L97), [server.py](/server/server.py#L157-L158)).

| Route | Method | Purpose | Needs model ready? |
| --- | --- | --- | --- |
| `/health` | GET | Model, GPU, dtype, load time, call/error counters, guard config | No — reports load state itself |
| `/datasets` | GET | The 13 decoders with control-cell availability per dataset | Yes |
| `/genes?q=MY` | GET | Genes with a knowledge-graph sentence (needed for gene/cytokine perturbations) | Yes |
| `/gene/{symbol}` | GET | Gene card from NCBI Gene via MyGene.info, cached 1 h | No — works while model loads |
| `/sources` | GET | Live counts from CELLxGENE, Tahoe-100M, Hugging Face | No |
| `/predict` | POST | One prediction: dataset, perturbation, control cell, sampling | Yes |
| `/share` | POST | Consent-gated run sharing; off unless `CELLGEMMA_SHARE_DIR` is set | No |

Sources: [server.py](/server/server.py#L157-L167), [server.py](/server/server.py#L170-L209), [server.py](/server/server.py#L212-L213), [server.py](/server/server.py#L302-L307), [README.md](/server/README.md#L12-L21)

The `/sources` and `/gene/{symbol}` routes delegate to `sources.py` and are documented on [Gene Cards & Live Sources](18-gene-cards-and-live-sources). The `/share` route is gated on an explicit `consent: true` boolean and returns 403 if consent is missing, 413 if the body exceeds `SHARE_BODY_MAX`, and 404 when the share directory is not configured — sharing is opt-in at both the operator and visitor level ([server.py](/server/server.py#L302-L319)).

Sources: [server.py](/server/server.py#L296-L319), [server.py](/server/server.py#L187-L199), [server.py](/server/server.py#L181-L184)

## Anatomy of a Prediction Request

The `PredictRequest` schema is strict: every field is length- or range-bounded by Pydantic, so malformed input fails fast at validation time rather than inside the GPU call ([server.py](/server/server.py#L134-L152)).

| Field | Type / Constraints | Default | Role |
| --- | --- | --- | --- |
| `dataset` | string, must be in `DATASET_KIND` | — | Selects decoder + control cells |
| `perturbation.kind` | `drug` \| `gene` \| `cytokine` \| `clinical` | — | Must match the dataset's kind |
| `perturbation.*` | name ≤120, smiles ≤600, concentration ≤40, genes ≤4, gene ≤30, text ≤300 | — | Perturbation description fields |
| `cell_idx` | int ≥ 0 | 0 | Which shipped control cell to use |
| `temperature` | 0.05–1.5 | 0.7 | Sampling temperature |
| `max_new_tokens` | 16–8192 | 1024 | Generation cap |
| `seed` | optional int ≤ 2³¹−1 | None | Reproducible sampling |
| `top_n` | 1–50 | 12 | Genes in `top_changes` |
| `include_prompt` | bool | false | Echo the full prompt back |

Sources: [server.py](/server/server.py#L134-L152), [core.py](/server/core.py#L27-L31)

Validation happens in a defined order, and each failure mode has a distinct status code and message ([server.py](/server/server.py#L214-L251)):

| Condition | Status | Example message |
| --- | --- | --- |
| Missing/invalid bearer key | 401 | "This server needs an access key…" |
| Rate limit exceeded | 429 | "Too many requests… Retry-After" header |
| Unknown dataset name | 404 | "unknown dataset 'foo'" |
| No control cells for dataset | 404 | Lists which datasets are available |
| `cell_idx` out of range | 422 | Shows valid range `0..N-1` |
| Perturbation kind ≠ dataset kind | 422 | "dataset tahoe is for drug perturbations…" |
| Invalid perturbation fields | 422 | e.g. "concentration needs a number and a unit" |
| Prompt over 15500 tokens | 422 | "prompt is N tokens, over the 16K context" |
| Queue full | 429 | "The model is busy… Retry-After: 30" |
| Model still loading / failed load | 503 | "model is still loading" / load error text |
| Generation raised an exception | 500 | "generation failed: {ExceptionType}" |

Sources: [server.py](/server/server.py#L214-L226), [server.py](/server/server.py#L246-L251), [server.py](/server/server.py#L110-L114), [server.py](/server/server.py#L265-L267)

> [!TIP]
> The 15500-token check exists because the prompt includes up to 1000 space-separated gene symbols twice (Source + Mean Global prediction). With a 16K context window, only ~500 tokens of headroom remain for generation, which is why `max_new_tokens` defaults to 1024 rather than the schema maximum of 8192.

Sources: [server.py](/server/server.py#L243-L247), [core.py](/server/core.py#L93-L100)

## The Inference Pipeline Inside `/predict`

Once validation passes, `/predict` executes a fixed five-stage pipeline. Stages 1–4 are pure CPU/numpy work via `core.py`; only stage 5 touches the GPU ([server.py](/server/server.py#L228-L269)):

```mermaid
flowchart TD
    A[controls from controls_sample.json] --> B["mean_shift_baseline<br/>max(0, control + mean_delta_global)"]
    P[perturbation fields] --> C[perturbation_text<br/>kind-specific field formatting]
    B --> D["build_prompt<br/>top-1000 genes, fixed template"]
    C --> D
    D --> E["tokenize wrapped turn<br/>&lt;bos&gt;&lt;|turn&gt;user … &lt;|turn&gt;model"]
    E --> F{≤ 15500 tokens?}
    F -- no --> G[422 over context]
    F -- yes --> H["GATE.enter(max_queue)"]
    H --> I["GEN_LOCK.acquire<br/>optional torch.manual_seed"]
    I --> J["model.generate<br/>do_sample=True, eos = [eos, &lt;turn|&gt;]"]
    J --> K["decode new token ids"]
    K --> L["core.reconstruct<br/>parse_genes → decoder MLP → residual"]
    L --> M["pred = baseline + residual<br/>assemble JSON response"]
```

Sources: [server.py](/server/server.py#L228-L247), [server.py](/server/server.py#L250-L269), [core.py](/server/core.py#L49-L56), [core.py](/server/core.py#L93-L104)

The generation call itself is deliberately simple: `torch.no_grad()`, `do_sample=True` with the request's temperature, optional deterministic seeding, and a custom stop set — `eos_token_id` is a list of the tokenizer's EOS plus the `<turn|>` end-of-turn token, so generation stops either when the model finishes or emits the turn boundary ([server.py](/server/server.py#L255-L264)). After decoding, `core.reconstruct` parses the `+GENE`/`-GENE` ranked output, feeds those genes plus their baseline control values through the dataset's `ExpressionDecoder` MLP, and composes the final expression as `baseline + residual` ([core.py](/server/core.py#L203-L218)). The decoder runs under `torch.no_grad()` on the same GPU-attached torch runtime already in `STATE` — no second device or process is involved ([core.py](/server/core.py#L174-L200)).

The response payload is unusually rich, exposing serving telemetry alongside biology: `seconds.generate` vs `seconds.total`, `tokens_per_second`, `prompt_tokens`/`new_tokens`, a `stopped_on_end_token` flag (with `truncated` as its inverse), and the sampling parameters echoed back ([server.py](/server/server.py#L271-L290)). This lets clients distinguish a clean completion from a context-truncated run without inspecting raw text.

Sources: [server.py](/server/server.py#L271-L293), [core.py](/server/core.py#L107-L131)

## Model Loading, Lazy Decoders, and Failure Semantics

Model loading is asynchronous by design. FastAPI's lifespan starts `load_all` in a daemon thread, so the HTTP server binds and answers `/health` immediately — even while a 16 GB download and weight-load are in progress ([server.py](/server/server.py#L64-L72)). Any exception during loading is captured into `STATE["error"]` instead of crashing the process, so `/health` reports *why* the model isn't ready rather than returning a connection error ([server.py](/server/server.py#L39-L61)). The 503 responses from `_need_ready()` distinguish "still loading" from a captured load failure ([server.py](/server/server.py#L110-L114)).

Decoders follow a **lazy-load** pattern: the main model loads at startup, but each of the 13 dataset decoders (`decoders/{name}/model.safetensors` from the Hugging Face repo) is fetched, deserialized, and cached in `STATE["decoders"]` only on first use by a prediction ([server.py](/server/server.py#L117-L129)). Two shared data files come from the same hub repo at startup: `controls_sample.json` (control cells per dataset, the fixed source cells) and `kg_sentences.json` (knowledge-graph sentences, keys uppercased for lookup) ([server.py](/server/server.py#L47-L56)).

Environment overrides affect this stage directly: `CELLGEMMA_MODEL` swaps the model ID for testing with a stand-in, and `CELLGEMMA_SKIP_LOAD=1` skips loading entirely so the API layer can be tested without a GPU ([server.py](/server/server.py#L25), [server.py](/server/server.py#L66-L67)). The test suite exploits both — see [Python Test Layers & Markers](29-python-test-layers-and-markers).

Sources: [server.py](/server/server.py#L39-L72), [server.py](/server/server.py#L117-L129)

## Three Ways to Serve on a GPU

The repository ships three launch paths for the same single-worker uvicorn app, differing in process management and PyTorch sourcing:

| Aspect | `start.sh` (foreground) | `run.sh` (daemon) | Docker Compose |
| --- | --- | --- | --- |
| Process model | `exec uvicorn` in your shell | `nohup` + PID file, `start/stop/status/logs` | `restart: unless-stopped` |
| PyTorch source | Host-installed CUDA build, reused via `venv --system-site-packages` | `$CELLGEMMA_HOME/venv` (built by start.sh) | Base image `pytorch/pytorch:2.5.1-cuda12.4-cudnn9-runtime` |
| Model cache | `HF_HOME=$ROOT/hf`, first run downloads ~16 GB | `HF_HOME` + `HF_HUB_OFFLINE=1` (no re-download) | Named volume `/models`, persisted across restarts |
| Default bind | `0.0.0.0:8811` | `0.0.0.0:8811` | `127.0.0.1:8811` (private by default) |
| GPU access | Host CUDA directly | Host CUDA directly | `deploy.resources` NVIDIA reservation |
| Status in repo | Fully working launcher | Fully working launcher | Marked "UNTESTED" in a header comment |

Sources: [start.sh](/server/start.sh#L1-L42), [run.sh](/server/run.sh#L1-L23), [Dockerfile](/server/Dockerfile#L1-L16), [docker-compose.yml](/server/docker-compose.yml#L1-L24), [requirements.txt](/server/requirements.txt#L1-L11)

The PyTorch sourcing strategy is the most interesting engineering decision here. All three paths refuse to install torch themselves: `requirements.txt` expects "torch (a CUDA build) … installed already", `start.sh` creates its venv with `--system-site-packages` precisely so the host's GPU-matched PyTorch is reused instead of downloaded again, and the Dockerfile strips `torch` lines out of requirements because the CUDA runtime image already carries it ([requirements.txt](/server/requirements.txt#L1-L2), [start.sh](/server/start.sh#L16-L20), [Dockerfile](/server/Dockerfile#L8-L9)). `start.sh` further refuses to continue if `import torch` fails, telling the operator to pick the correct wheel from pytorch.org, and warns if `torch.cuda.is_available()` is false since the ~16 GB model "will be very slow or fail on CPU" ([start.sh](/server/start.sh#L24-L37)).

Hardware guidance is explicit in the README: any NVIDIA GPU with about 24 GB or more, weights about 16 GB, port 8811 ([README.md](/server/README.md#L6)). The Docker GPU reservation requests one NVIDIA device with `capabilities: [gpu]`, which requires the NVIDIA Container Toolkit on the host ([docker-compose.yml](/server/docker-compose.yml#L16-L20)). Docker defaults to publishing on `127.0.0.1` — private to the machine — and the compose file passes through all the guard environment variables (`CELLGEMMA_API_KEY`, `CELLGEMMA_CORS`, `CELLGEMMA_RATE_PER_MIN`, `CELLGEMMA_MAX_QUEUE`, `CELLGEMMA_TRUST_PROXY`, `CELLGEMMA_SHARE_DIR`), whose semantics belong to [Access Guard & Rate Limits](17-access-guard-and-rate-limits) ([docker-compose.yml](/server/docker-compose.yml#L5-L12)).

> [!TIP]
> `run.sh` sets `HF_HUB_OFFLINE=1` on every start ([run.sh](/server/run.sh#L13)). After the first successful model download this eliminates hub network calls entirely — startup becomes faster and the server keeps working with no outbound internet, but it also means a corrupted cache must be cleared manually rather than silently re-downloaded.

Sources: [run.sh](/server/run.sh#L12-L14), [docker-compose.yml](/server/docker-compose.yml#L4-L12), [README.md](/server/README.md#L23-L24)

## Concurrency Control at the API Edge

Three mechanisms layer together to protect the GPU, and their interaction defines the server's capacity behavior. The `RateLimiter` (keyed per bucket + visitor IP) rejects requests before they reach the model; the `QueueGate` bounds how many requests may be *inside* the gated section simultaneously; and `GEN_LOCK` serializes actual generation among those admitted ([server.py](/server/server.py#L73-L74), [server.py](/server/server.py#L250-L269)).

```mermaid
flowchart LR
    R[Request] --> K{auth key ok?}
    K -- no --> X401[401]
    K -- yes --> RL{rate limiter<br/>per IP bucket}
    RL -- no --> X429a[429 + Retry-After]
    RL -- yes --> V{request valid?}
    V -- no --> X42x[404 / 422]
    V -- yes --> Q{queue gate<br/>GATE.enter max_queue}
    Q -- full --> X429b[429 + Retry-After 30]
    Q -- admitted --> LK[GEN_LOCK acquire]
    LK --> GEN[GPU generation]
    GEN --> REL[release lock + gate]
    REL --> RESP[JSON response]
```

Sources: [server.py](/server/server.py#L73-L74), [server.py](/server/server.py#L95-L107), [server.py](/server/server.py#L250-L269)

Because admission to the queue happens *after* prompt building and tokenization but *before* generation, rejected requests cost the server only cheap CPU work — never GPU time. The rate limiter configuration and visitor-IP resolution (`CELLGEMMA_TRUST_PROXY` affects which header is trusted) are detailed on [Access Guard & Rate Limits](17-access-guard-and-rate-limits).

Sources: [server.py](/server/server.py#L228-L251), [server.py](/server/server.py#L100-L101)

## CORS and Browser Accessibility

A hand-rolled middleware handles CORS rather than a library, because the default posture is deliberate: any site may call the API unless `CELLGEMMA_CORS` restricts origins to an explicit list ([server.py](/server/server.py#L77-L92)). Preflight `OPTIONS` requests get a 204 with the allowed methods/headers and a 600-second max-age to suppress repeated preflights. This openness is safe only because every meaningful route requires the bearer key anyway — a browser page cannot invoke the model without the operator's key entered on the Connect screen (see [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing)).

Sources: [server.py](/server/server.py#L77-L92), [server.py](/server/server.py#L95-L97)

## Testing Without a GPU

The serving stack is testable on CPU-only machines through three hooks: `CELLGEMMA_SKIP_LOAD=1` bypasses model loading, `CELLGEMMA_MODEL` swaps in a stand-in, and `core.py` keeps all prompt/scoring functions numpy-pure with torch imported only inside `make_decoder_class` and `reconstruct` ([core.py](/server/core.py#L1-L6), [server.py](/server/server.py#L66-L67)). The pytest marker layers (`not live and not network` for logic, `live` against a real server at `CELLGEMMA_URL`) are documented on [Python Test Layers & Markers](29-python-test-layers-and-markers), and the server README shows the exact commands ([README.md](/server/README.md#L26-L30)).

Sources: [core.py](/server/core.py#L1-L6), [server.py](/server/server.py#L25-L28), [README.md](/server/README.md#L26-L30)

## Where to Go Next

- Understand exactly what goes into the prompt template and how model text becomes gene rankings: [Prompt Building & Output Parsing](15-prompt-building-and-output-parsing)
- Deep-dive the key check, rate limiter, queue gate, and proxy trust logic touched above: [Access Guard & Rate Limits](17-access-guard-and-rate-limits)
- The live data sources behind `/sources` and `/gene/{symbol}`: [Gene Cards & Live Sources](18-gene-cards-and-live-sources)
- How the browser pairs with this server and stores the key: [Connect Screen & Server Pairing](12-connect-screen-and-server-pairing)
- Putting this server behind Docker and a reverse proxy in production: [Docker & Reverse Proxy Deployment](24-docker-and-reverse-proxy-deployment)