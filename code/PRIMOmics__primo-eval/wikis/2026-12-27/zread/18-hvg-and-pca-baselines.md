

On the PRIMO leaderboard, every entry is a **set of embeddings** that a fixed probe is fit on — so a "baseline" is never a special piece of model code. It is simply a deliberately simple choice of embedding: the expression matrix itself, either cut to its most variable genes (the **HVG-1200 reference**) or compressed by **PCA** (the quickstart example and maintainers-tagged entries). This page explains what those baselines are, exactly how their features are built, how the `+ HVG` mechanism concatenates the reference with every submission, and how baseline entries are named, ranked and published. For the general submission mechanics these baselines plug into, see [Embedding Model Outputs into Submissions](3-embedding-model-outputs-into-submissions).

## Why a Baseline Is an Embedding Choice

The evaluator scores a submission by fitting its fixed task probe — linear for scalar targets, multi-output ridge for perturbation responses — on the submitted vectors. A "linear baseline" therefore requires no new model code: the embedding **is** the normalized expression, reduced to the 1,200 highest-variance genes. The pipeline is unsupervised and label-blind: feature extraction runs once per dataset on the **full** expression, including the held-out folds, while only the probe is fit per fold inside `space/evaluator.py`. This makes the selection *transductive* — a pipeline that picks its genes inside each training fold would see strictly less information.

```mermaid
flowchart TD
    A["raw counts<br/>(one row per bulk sample, or per cell)"] --> B{"modality?"}
    B -- "bulk RNA" --> C["log2(CPM + 1)<br/>target_sum = 1,000,000"]
    B -- "Single Cell RNA" --> D["per-cell log2(CP10K + 1)<br/>target_sum = 10,000"]
    D --> E["mean-pool cells<br/>per sample_id"]
    C --> F["sample-level matrix"]
    E --> F
    F --> G["keep top 1,200 genes<br/>by plain variance"]
    G --> H["float32 embedding,<br/>one row per sample"]
```

> [!TIP]
> The transductive design is a fairness reference point, not an accident: because the baseline's gene selection sees the full dataset, a competitor's embedding must be at least as information-rich as the whole expression matrix to beat it — and a foundation model can legitimately lose to it.

Sources: [baselines.py](/scripts/baselines.py#L1-L37), [evaluator.py](/space/evaluator.py#L1-L27)

## The HVG-1200 Feature Pipeline

The reference baseline is declared as a frozen dataclass: `HVG_1200 = BaselineConfig("HVG-1200-genes", n_hvg=1200)`, where `n_hvg` is an upper bound — a dataset with fewer genes keeps them all, and `n_hvg=None` would mean raw, uncut expression. Normalization scales each row to a per-modality `target_sum` and takes log2(x + 1); a row with zero total counts stays at zero because the divisor is guarded against 0. Gene selection uses plain variance of the normalized expression with a stable sort, so among genes **tied at the cut, the higher column index wins**, and selected indices are returned in column order (not variance order). For single-cell data, cells are normalized individually at CP10K and then mean-pooled into their collection sample, and sample order comes from the public file order (`obs["sample_id"]` uniqueness or `obs_names`).

| Design decision | Implementation | Behaviour |
|---|---|---|
| Bulk normalization | `log_normalize(x, 1_000_000)` | row-scaled log2(CPM + 1) |
| Single-cell normalization | `log_normalize(x, 10_000)` then mean per sample | per-cell CP10K, mean-pooled |
| Gene selection | plain variance, stable argsort | ties keep the higher column index |
| Selection cap | `n_hvg=1200` | fewer genes → keep all |
| Output dtype | `np.float32` | one row per sample |

Sources: [baselines.py](/scripts/baselines.py#L83-L111), [baselines.py](/scripts/baselines.py#L114-L141), [test_baselines.py](/tests/test_baselines.py#L79-L98), [test_baselines.py](/tests/test_baselines.py#L123-L149)

## Building the Submission Table

`build_submission` reads the downloaded `datasets.yaml` manifest via the package's `local_manifest`, optionally filters to one modality or explicit dataset ids, and embeds every dataset under one config into a **single parquet file**. Datasets whose embedding widths differ are aligned into one table: a narrower dataset's unused `dim_i` columns stay `NaN`, and the evaluator drops all-NaN columns per dataset, so each dataset keeps its own embedding dimension. The first two columns are `dataset_id` and `sample_id`, exactly the format the Submit tab expects.

You run the whole build with one command:

```bash
uv run python scripts/baselines.py --data-dir primo-data --modality bulk-rna \
    --out-dir baselines
```

| CLI flag | Purpose |
|---|---|
| `--data-dir` | data written by `primo download` (default `primo-data`) |
| `--out-dir` | where `submission_HVG-1200-genes.parquet` is written |
| `--modality` | embed one modality only (`bulk-rna` / `single-cell-rna`) |
| `--datasets` | comma-separated dataset ids, for a partial download |
| `--score` | score every task locally with the Space scorer |
| `--labels-dir` | a local labels-repo copy instead of Hub reads |
| `--publish` | upload the features as the `+ HVG` reference of a new board version |

Sources: [baselines.py](/scripts/baselines.py#L144-L219), [baselines.py](/scripts/baselines.py#L319-L397), [test_baselines.py](/tests/test_baselines.py#L152-L188)

## Scoring and Publishing the Baseline

With `--score`, the script calls the Space's own `score_all` with `representation="gene_space"`, so the local numbers come from the **exact leaderboard protocol** — labels are read from the Hub with `HF_TOKEN`, or from a local labels checkout with `--labels-dir`. With `--publish`, the script first verifies the download matches the Hub: it compares the dataset ids the Hub lists at its current commit against the downloaded manifest, and checks that no dataset changed since `primo download`, aborting with instructions to re-run `primo download --revision main` otherwise. It then uploads the parquet to the private results repo via `upload_hvg_reference` and prints the two commits — data and reference — to pin in `space/versions.yaml`, so the next board version rescores the `HVG-1200-genes` baseline and every `+ HVG` entry from them.

```mermaid
flowchart LR
    A["primo download --revision main"] --> B["baselines.py --publish"]
    B --> C{"check_data_is_current"}
    C -- "manifest/file mismatch" --> D["SystemExit:<br/>re-download, then retry"]
    C -- "current" --> E["build + write HVG-1200 parquet"]
    E --> F["upload_hvg_reference<br/>-> private results repo"]
    F --> G["print data commit + reference commit"]
    G --> H["pin both in space/versions.yaml"]
    H --> I["new board version rescores<br/>HVG-1200-genes and + HVG rows"]
```

Sources: [baselines.py](/scripts/baselines.py#L222-L303), [baselines.py](/scripts/baselines.py#L361-L396), [results.py](/space/results.py#L273-L287)

## The `+ HVG` Mechanism

Every accepted submission is scored a second time **concatenated** with the HVG-1200 features, and stored as a separate entry named `<model> + HVG` that shares the parent's owner, credits and submission id. This isolates what a model adds on top of plain expression: the evaluator joins the submission columns (prefixed `model_`) with the reference columns (prefixed `reference_`) per sample, then L2-normalizes each joined row onto the unit sphere — the same treatment embeddings get alone. The reference is fetched from the private results repo at the commit the board version pins, so a fresh upload takes effect only once a release pins it. Because a defect in the reference is the maintainers' fault, a missing labelled sample on the reference side raises an `EvaluatorError` rather than a submitter-facing `SubmissionError`.

```mermaid
flowchart TD
    subgraph "results repo (private)"
        REF["baselines/HVG-1200-genes/submission.parquet"]
        CSV["task_results.csv rows"]
    end
    subgraph "space/evaluator.py"
        JOIN["_concat_reference:<br/>model_ cols + reference_ cols, inner join"]
        L2["_l2_normalize_rows:<br/>unit sphere per sample"]
    end
    subgraph "space/results.py"
        FETCH["fetch_hvg_reference(revision=CURRENT.reference)"]
        NAME["hvg_name(model) = '<model> + HVG'"]
    end
    REF --> FETCH --> JOIN --> L2 --> CSV
    NAME --> CSV
```

Sources: [results.py](/space/results.py#L39-L44), [evaluator.py](/space/evaluator.py#L475-L524), [results.py](/space/results.py#L204-L270)

## The PCA Baselines

PCA appears in this repository in two distinct roles, and it helps beginners to keep them apart. The **quickstart baseline** is a teaching artifact: `space/quickstart.py` (mirrored in the README) embeds each sample with log2(CPM + 1) — or per-cell CP10K mean-pooled, for single-cell data — followed by scikit-learn `PCA` capped at 50 components (`k = min(50, n_samples - 1, n_genes)`, `random_state=0`). Its docstring calls the embedding "deliberately dumb": you replace only the `embed` function with your model and nothing else in the pipeline changes. The **tagged submitted entries** are different: maintainers list names in `space/baselines.yaml` — e.g. `PCA-16 (HVG-1200)`, `DenoisingAE-64x3 (HVG-1200)`, `VST + per-sample z-score` — to tag community submissions that "use nothing pretrained on outside data: for example PCA, highly variable genes, a normalization, or a model fitted on the PRIMO data only". The tag changes only how an entry is displayed, never how it is scored, ranked or owned, and it automatically covers the listed name's `+ HVG` variant too.

| Kind of baseline | Code source | Who owns it | Tag on the board |
|---|---|---|---|
| `HVG-1200-genes` reference | `scripts/baselines.py` | maintainers (`is_baseline=True`) | `(baseline)`, self-tagged |
| PCA quickstart (50 comps) | `space/quickstart.py`, `README.md` | you, when you submit it | only if listed in `baselines.yaml` |
| Tagged entries (e.g. `PCA-16 (HVG-1200)`) | submitted like any model | their submitter | `(baseline)` via `is_tagged_baseline` |

> [!TIP]
> Names matter in two directions: a model's `+ HVG` entry is recognized purely by the `+ HVG` suffix (`split_hvg_name`), and `is_tagged_baseline` strips that suffix before checking `baselines.yaml` — so the tag you see on `PCA-16 (HVG-1200) + HVG` comes from the parent name, not the child.

Sources: [quickstart.py](/space/quickstart.py#L1-L15), [quickstart.py](/space/quickstart.py#L68-L83), [README.md](/README.md#L130-L184), [baselines.yaml](/space/baselines.yaml#L1-L13), [results.py](/space/results.py#L20-L27), [results.py](/space/results.py#L199-L227)

## How Baselines Behave on the Leaderboard

Baselines are first-class rows, not footnotes. The maintainers' own reference submissions carry `is_baseline=True`, which renders the visible `(baseline)` tag in the model column and puts them in their own namespace — so publishing a baseline never reserves its name against user submissions. They **rank where their score puts them** and are never pinned to the bottom: the stated purpose is that a foundation model losing to an information-rich expression baseline should be visible, not hidden. The `HVG-1200-genes` name is also load-bearing for ranking itself: it is the **Elo anchor** (`ELO_ANCHOR_MODEL`), the published baseline the rating scale is pinned to, and boards only rank models that covered every task the anchor scored. A dedicated test asserts `ELO_ANCHOR_MODEL == HVG_1200.name`, because if the two names ever diverged, every rating would silently fall back to a mean-centred scale.

Sources: [results.py](/space/results.py#L7-L23), [results.py](/space/results.py#L184-L201), [leaderboard.py](/space/leaderboard.py#L1-L14), [leaderboard.py](/space/leaderboard.py#L58-L71), [test_baselines.py](/tests/test_baselines.py#L129-L136)

## Where You Are in the Pipeline

Conceptually, the baselines sit at the intersection of data ingestion, scoring and board governance: `primo download` feeds them ([Dataset Manifest and Hub Downloads](15-dataset-manifest-and-hub-downloads)), the fixed probe scores them ([Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol)), the Elo anchor ties them into ranking ([Bradley-Terry Elo Ranking](13-bradley-terry-elo-ranking)), and version pinning governs when a new reference takes effect ([Results Ledger and Board Versioning](21-results-ledger-and-board-versioning)). The duplication of normalization logic between `scripts/baselines.py`, `space/quickstart.py` and `space/evaluator.py` is deliberate — the Space code must run standalone inside a public Hugging Face Space, a trade-off analyzed in [Package and Space Code Split](7-package-and-space-code-split) and [Code Parity Between Package and Space](25-code-parity-between-package-and-space).
