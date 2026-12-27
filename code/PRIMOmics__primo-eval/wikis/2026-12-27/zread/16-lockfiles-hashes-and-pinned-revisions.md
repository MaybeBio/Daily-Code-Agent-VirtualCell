

A benchmark is only credible if the same submission scores the same number every time it is run. This page explains the three mechanisms PRIMO uses to make that true: a **dependency lockfile** (`uv.lock`) that freezes the Python environment, a **board-version pin file** (`versions.yaml`) that freezes which Hub commits every score reads, and a set of **runtime content hashes** that make caching, checkpointing, and concurrent ledger writes safe. The release policy that governs *when* new board versions open is covered in [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning); the content of the data repo itself is covered in [Dataset Manifest and Hub Downloads](15-dataset-manifest-and-hub-downloads).

Sources: [versions.py](space/versions.py#L1-L12), [results.py](space/results.py#L35-L44)

## Three Layers of Reproducibility

The pinning story splits cleanly along the two halves of the repository described in [Architecture Overview](6-architecture-overview). The **package** half (`src/primomics`) pins its Python environment with a classic lockfile, the **Space** half pins its *inputs* — three Hugging Face Hub repositories — with commit hashes recorded per board version, and both halves use content hashes at runtime so that caches and checkpoints can never silently mix results computed from different bytes. The layers are independent on purpose: bumping a dependency must not change a published score, and pushing new data to a Hub repo must not either.

```mermaid
graph TB
    subgraph L1["Layer 1 — Python environment"]
        PY["pyproject.toml<br/>declared ranges"] --> LOCK["uv.lock<br/>exact versions + sha256 hashes"]
    end
    subgraph L2["Layer 2 — benchmark data"]
        VY["versions.yaml<br/>current: 0.1 + commit pins"] --> V["versions.py<br/>load_versions validation"]
        V --> CUR["CURRENT: data / labels / reference"]
        CUR -->|data| R1[("PRIMOmics/primo")]
        CUR -->|labels| R2[("PRIMOmics/primo-labels")]
        CUR -->|reference| R3[("PRIMOmics/primo-results")]
    end
    subgraph L3["Layer 3 — runtime integrity"]
        FP["task fingerprints"] --> CK["task checkpoints"]
        RH["results-file hash"] --> CACHE["page caches"]
    end
    R1 --> S["Score rows stamped<br/>version = 0.1"]
    R2 --> S
    R3 --> S
    S --> BOARD["Board 0.1 — stable for visitors"]
```

| Layer | File(s) | What is frozen | Primary consumer |
|---|---|---|---|
| Python environment | `pyproject.toml` + `uv.lock` | Exact dependency versions and distribution sha256 hashes | `uv` installs, tests, releases |
| Benchmark data | `space/versions.yaml` | One Hub commit per repo, per board version | `space/evaluator.py`, `space/results.py` fetches |
| Runtime integrity | In-code digests | Task inputs, submission bytes, results file | Checkpoints, page caches, archive manifests |

Sources: [pyproject.toml](pyproject.toml#L1-L20), [versions.yaml](space/versions.yaml#L1-L9), [evaluator.py](space/evaluator.py#L1-L26)

## The Dependency Lockfile: `uv.lock`

`pyproject.toml` deliberately declares *ranges*, not versions: `anndata>=0.10`, `huggingface-hub>=0.34`, `gradio-client>=1.0,<3`, and `scikit-learn>=1.9,<1.10`. The upper caps are the interesting part — they bound how far the numerical and Gradio stacks can drift before a human must intervene, which is exactly what a benchmark harness needs. The ranges constrain *resolution*; they do not make an install reproducible by themselves.

Sources: [pyproject.toml](pyproject.toml#L9-L20)

Reproducibility comes from `uv.lock`, which records the resolved answer: a `version = 1` / `revision = 5` lock format, `requires-python = ">=3.12"`, and resolution markers covering the supported Python/platform matrix. Every package entry then carries an exact version plus a sha256 hash for its sdist and each wheel, keyed to the PyPI URL. For example, the `anndata` entry pins `0.13.4` with hashes for both distribution artifacts, so any install from this lockfile verifies the same bytes that were tested when the lock was committed.

| Dependency | `pyproject.toml` range | `uv.lock` guarantee |
|---|---|---|
| anndata | `>=0.10` | Exact version + sha256 for sdist and wheel (locked: `0.13.4`) |
| gradio-client | `>=1.0,<3` | Exact version + hashes, within the cap |
| scikit-learn | `>=1.9,<1.10` | Exact version + hashes, within the cap |
| huggingface-hub | `>=0.34` | Exact version + hashes |

Sources: [uv.lock](uv.lock#L1-L11), [uv.lock](uv.lock#L13-L33)

The two environments are intentionally asymmetric. The evaluator module's docstring states it imports only `scoring.py`, `versions.py`, and the packages of `requirements.txt`, so the public Space runtime stays minimal; `uv.lock` governs the installed package and development environment on the package side. This split is the concrete manifestation of the package/Space boundary described in [Package and Space Code Split](7-package-and-space-code-split).

Sources: [evaluator.py](space/evaluator.py#L20-L26), [pyproject.toml](pyproject.toml#L30-L31)

## Board Versions as Data Pins

`space/versions.yaml` is the benchmark's equivalent of the lockfile, but for data. Its docstring states the contract plainly: a board version is a minor release of primo-eval — version `0.1` is scored by the `v0.1.x` releases — and it **pins the commit of every Hub repo that a score reads**, so a push to one of these repos changes no score until a release opens a new version. Version `0.1` pins three 40-character commit hashes plus metadata shown on the board.

| Field | Value in v0.1 | Meaning |
|---|---|---|
| `current` | `"0.1"` | The version this code scores and shows by default |
| `number` | `"0.1"` | Board version id; must be a quoted string |
| `release` | `"v0.1.0"` | Package release tag that scores this board |
| `opened` | `"2026-10-19"` | Day the version opened |
| `data` | `4b5aaaf922…` | Commit of the public data repo |
| `labels` | `b5cd56fc5c…` | Commit of the private labels repo |
| `reference` | `6f3e0b3e94…` | Commit of the results repo holding the HVG features |
| `notes` | "First board version: 70 tasks…" | One line shown to every visitor |

Sources: [versions.py](space/versions.py#L1-L12), [versions.yaml](space/versions.yaml#L1-L9)

The three pins map onto three Hub repositories whose ids are constants in the evaluator: `PRIMOmics/primo` (public data), `PRIMOmics/primo-labels` (private labels), and `PRIMOmics/primo-results` (results plus the `HVG-1200-genes` reference features). The evaluator docstring specifies that each read — the public manifest, the private task registry, each task's `labels.csv`, and hidden `targets.npz` matrices — happens at the commit `versions.py` pins for the current board version, *unless a caller passes another revision*. That escape hatch is what makes historical board views possible.

| Pin key | Hub repo | Contents read at the pinned commit |
|---|---|---|
| `data` | `PRIMOmics/primo` | Public `datasets.yaml` manifest, public task files |
| `labels` | `PRIMOmics/primo-labels` | Private `tasks.yaml`, per-task `labels.csv`, `targets.npz` |
| `reference` | `PRIMOmics/primo-results` | `baselines/HVG-1200-genes/submission.parquet` |

Sources: [evaluator.py](space/evaluator.py#L16-L26), [evaluator.py](space/evaluator.py#L56-L85), [results.py](space/results.py#L39-L44)

The loader, `load_versions()`, is small but strict, and its rules exist to make version arithmetic impossible to get wrong. It deserializes each entry into a frozen `Version` dataclass, rejects duplicate version numbers, and requires that `current` be one of the listed versions. Most distinctively, the `_quoted()` guard refuses any value that YAML would coerce to a number or date — so `"0.10"` cannot silently become the float `0.1`, and `opened` cannot become a date object. The module then loads the file once at import time, exporting `CURRENT` and the full `VERSIONS` list to the rest of the Space.

Sources: [versions.py](space/versions.py#L24-L42), [versions.py](space/versions.py#L45-L58)

Consumption happens at two points. At **score time**, `task_rows()` stamps every persisted result row with `VERSION: CURRENT.number`, so each row permanently records which board version's harness and pins produced it. At **display time**, `version_rows(df, number)` filters the ledger to one version's rows, and the app docstring specifies that a `&version=<number>` URL opens a closed board *read-only*: its registry fetched at its own pinned commits, showing only the rows it scored. A version column, not a mutable table, is what keeps old boards coherent.

```mermaid
sequenceDiagram
    participant M as Maintainer
    participant R as primo-results (Hub)
    participant F as versions.yaml
    participant S as Space at score time
    M->>R: upload_hvg_reference(features.parquet)
    R-->>M: commit oid returned "to pin"
    M->>F: record reference = oid in a version entry
    Note over F,S: current stays 0.1 until the release opens
    S->>R: hf_hub_download(HVG file, revision=CURRENT.reference)
    R-->>S: features exactly as pinned
```

Sources: [results.py](space/results.py#L290-L312), [results.py](space/results.py#L148-L159), [app.py](space/app.py#L10-L13)

> [!TIP]
> The quoting rule in `versions.py` is load-bearing: YAML parses the unquoted `0.10` as the float `0.1`, which would alias two distinct board versions into one. `_quoted()` turns that class of mistake into a startup failure naming the offending keys instead of a corrupted board.

## Writing Safely on Top of Pinned Commits

Pins freeze *reads*, but the results ledger keeps receiving writes. `results.py` handles this with optimistic concurrency built on commit identity: `read_csv()` fetches a ledger CSV at an explicit revision or the latest commit — and raises on Hub failure rather than returning a partial file, so an append can never replace the ledger with its new rows alone. `upload_csv()` then uploads the merged file with `parent_commit` set, which makes the Hub reject the write if any commit landed in between.

Sources: [results.py](space/results.py#L315-L350)

`_append_csv()` wraps that pair in a retry loop: it reads the repo's current head via `dataset_info(...).sha`, extends the CSV read at that head, and attempts the upload against it. On a `412 Precondition Failed` — meaning another Space process or a `rescore.py` run won the race — it re-reads the new head and tries again, up to `WRITE_ATTEMPTS = 3`, before giving up with an error that says the rows were *not* saved and to try again. Two crossing appends therefore never lose a row; the loser simply replays.

```mermaid
flowchart TD
    A["append rows to task_results.csv"] --> B["head = dataset_info(repo).sha"]
    B --> C["read CSV at head, add new rows"]
    C --> D["upload with parent_commit = head"]
    D --> E{"Hub returns 412<br/>Precondition Failed?"}
    E -- "no" --> F["done — rows saved"]
    E -- "yes" --> G{"attempts < WRITE_ATTEMPTS (3)?"}
    G -- "yes" --> B
    G -- "no" --> H["EvaluatorError: rows were not saved, try again"]
```

Sources: [results.py](space/results.py#L353-L376), [results.py](space/results.py#L46-L51)

The same commit discipline closes the loop on the `reference` pin: `upload_hvg_reference()` uploads new HVG-1200 features and returns the commit `.oid` explicitly documented as the value *to pin*. The operational sequence is therefore: upload first, capture the commit, and only record it in `versions.yaml` — where `fetch_hvg_reference()` will pick it up as the default `revision=CURRENT.reference`. Until a release pins the new commit, the Space keeps scoring against the old features even though a newer upload exists in the repo.

Sources: [results.py](space/results.py#L258-L287), [results.py](space/results.py#L39-L44)

> [!TIP]
> Notice the asymmetry: `read_csv()` defaults to `revision=None` (latest commit) while `fetch_hvg_reference()` defaults to `revision=CURRENT.reference` (pinned). Ledger appends must always build on the true head to avoid losing rows, but feature reads must always use the pin to avoid changing scores mid-version.

## Runtime Hashes: Fingerprints, Checkpoints, and Cache Keys

Beyond environment and commit pins, the Space hashes *content* to make its caches trustworthy. The front end keeps rendered pages in memory and, per its docstring, asks the Hub on each page load only for the **hash of the results file**, rebuilding every page only when that hash changed. One digest comparison replaces any timestamp bookkeeping for cache invalidation.

Sources: [app.py](space/app.py#L39-L48)

Scoring checkpoints use a two-level hash scheme so a cached task result is reused only when it is provably still valid. The checkpoint *directory* is keyed by a sha256 digest over the submission file's bytes, the `CHECKPOINT_PROTOCOL` string (`grouped-inner-cv-spectral-ridge-v2`), the modality/representation, and a JSON blob of every hyperparameter that affects a score — ridge alphas, logistic Cs, inner CV count, tolerances, iteration caps, and the random state. Change any of these and the digest changes, so stale checkpoints from a protocol tweak are simply never found.

Sources: [evaluator.py](space/evaluator.py#L154-L199), [evaluator.py](space/evaluator.py#L86-L99)

Inside that directory, each task's saved outcome carries a **fingerprint** computed by `_task_fingerprint()`: a sha256 over the task's JSON, the labels frame's column names, dtypes, and row-hash bytes, and — for perturbation tasks — the raw `delta` matrix and `gene_ids` bytes. On load, a mismatched fingerprint causes the checkpoint to be ignored and the task recomputed, so even a silently edited labels file invalidates the cache correctly. A related `_regression_geometry()` digest identifies tasks whose design matrices and evaluation splits are byte-identical, allowing compatible regression targets to share fold factorizations.

Sources: [evaluator.py](space/evaluator.py#L202-L250), [evaluator.py](space/evaluator.py#L253-L279)

| Hash | Where defined | Digests over | Effect |
|---|---|---|---|
| Distribution sha256 | `uv.lock` per-package entries | PyPI sdist/wheel bytes | Install-time integrity of the Python environment |
| Results-file hash | `results.py`, polled by `app.py` | `task_results.csv` | Pages rebuilt only when the ledger changed |
| Checkpoint directory digest | `_TaskCheckpoints.__init__` | Submission bytes + protocol + hyperparameters | Submission-scoped, protocol-scoped checkpoint reuse |
| Task fingerprint | `_task_fingerprint()` | Task JSON + labels frame + target arrays | Cached outcomes reused only for identical inputs |
| Regression geometry | `_regression_geometry()` | Design-matrix columns + values | Detect byte-identical task evaluation setups |
| Archive manifest digest | `_embedding_manifest()` | Uploaded submission bytes | Privacy-preserving provenance of what was scored |

Sources: [uv.lock](uv.lock#L30-L33), [app.py](space/app.py#L39-L48), [evaluator.py](space/evaluator.py#L161-L199), [evaluator.py](space/evaluator.py#L253-L279), [results.py](space/results.py#L388-L399)

## What the Pins Freeze — and What They Do Not

A precise mental model needs the boundary cases. Pins make a *board version* immutable to its visitors, but they do not make the repository immutable: the ledger grows, references get re-uploaded, and the next version accumulates its own commits. The table below separates what each mechanism guarantees from what deliberately keeps moving.

| Dimension | Frozen by a mechanism | Deliberately still moving |
|---|---|---|
| Task data and labels | `data` / `labels` commit pins per version | New commits serve the *next* version only |
| HVG reference features | `reference` commit pin | New uploads wait for a release to pin them |
| Historical board views | Read-only at their own pins | The current board reflects the current pins |
| Results ledger | `version` column separates boards' rows | Appends continue at the latest commit, with retries |
| Python environment | `uv.lock` exact versions + hashes | Bumps require a committed lockfile update |

Sources: [versions.py](space/versions.py#L1-L12), [results.py](space/results.py#L35-L51), [uv.lock](uv.lock#L1-L11)

The unifying principle: **identity is always a hash, never a timestamp or a name**. Dependencies are identified by content hashes, board inputs by commit oids, checkpoints by input digests, cache freshness by a file hash, and rows by the version that scored them. That is why a closed board can be revisited years later and reproduce its numbers exactly — every layer of the stack it depended on is addressable by content.

Sources: [versions.py](space/versions.py#L45-L58), [evaluator.py](space/evaluator.py#L253-L268)

## Where to Go Next

To see what the pinned `data` commit actually contains and how downloads flow through the manifest, continue to [Dataset Manifest and Hub Downloads](15-dataset-manifest-and-hub-downloads). For the release policy — when versions open, how boards compose, and how the ledger evolves — read [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning). If you are extending the Space itself, [Code Parity Between Package and Space](25-code-parity-between-package-and-space) explains how `versions.py` stays importable from both halves, and [Error Taxonomy and Exit Codes](23-error-taxonomy-and-exit-codes) covers how pin- and fetch-related failures are surfaced.
