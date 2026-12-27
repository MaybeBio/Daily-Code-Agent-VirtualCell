

This page teaches you how to turn your model's output vectors into the one file that PRIMO accepts: a **submission**. PRIMO is a benchmark of *representations* — you embed every sample of the PRIMO datasets with your own omics foundation model, and a fixed probe (identical for every model) predicts each task's target from those embeddings, so the score measures the embedding itself. Master this page and you will have a valid `submission.parquet` in your hands; scoring it locally and sending it to the leaderboard are covered by the next two pages.

![primo-social-preview](https://github.com/PRIMOmics/primo-eval/blob/main/space/assets/primo-social-preview.png?raw=true)

Sources: [README.md](README.md#L3-L15)

## The Big Picture: Two Repos, One File

You work in two side-by-side folders. The clone of `primo-eval` runs the `primo` command line in its own environment (download, score, submit); your own repo runs your model in your environment, and its only job on this page is to *produce* the submission file. This separation is deliberate: the benchmark never imports your code, so your dependencies can never interfere with the evaluation.

```mermaid
flowchart LR
    subgraph clone["primo-eval clone — runs the primo CLI"]
        DL["primo download"] --> DATA[("primo-data/<br/>expression.h5ad<br/>datasets.yaml<br/>public_tasks/")]
        EVAL["primo evaluate<br/>(validate + score public tasks)"]
        SUB["primo submit<br/>(validate + score all tasks)"]
    end
    subgraph yours["your repo — runs your model"]
        ENC["your encoder<br/>one vector per sample"] --> OUT[("submission.parquet<br/>dataset_id, sample_id, e0…eN")]
    end
    DATA -- "read inputs" --> ENC
    OUT --> EVAL
    OUT --> SUB
```

Sources: [README.md](README.md#L34-L41), [cli.py](src/primomics/cli.py#L1-L9)

## Step 1 — Get the Inputs Your Model Will Read

From the clone, download one modality's datasets: `uv run primo download --modality bulk-rna` (or `single-cell-rna`). The command fetches the exact data commit that the leaderboard scores into `primo-data/`, which contains `datasets.yaml` (one entry per dataset with its `id`, `modality` and `path`), one `expression.h5ad` per dataset, the public task labels under `public_tasks/`, and `primo-lock.json` recording a hash of every file. Keep this folder — every later `primo` command checks your submission against this local copy.

Sources: [README.md](README.md#L91-L113), [data.py](src/primomics/data.py#L46-L56)

Each `expression.h5ad` is an AnnData object, and its anatomy decides what you must embed:

| Dataset property | Bulk RNA | Single-cell RNA |
|---|---|---|
| Rows of `X` | one row = **one sample** (`obs_names`) | one row = **one cell** |
| What you submit | one embedding per row | one embedding per **sample**, after pooling cells (`obs["sample_id"]`) |
| Columns | genes | genes |
| Gene identifiers | `var_names` = NCBI Gene IDs; `var["gene_symbols"]` = symbols | same |
| Value scale of `X` | raw counts, unless `input_normalization` in `datasets.yaml` says otherwise (e.g. FPKM, microarray intensities) | same |

Sources: [README.md](README.md#L124-L128), [quickstart.py](space/quickstart.py#L74-L80)

The framework itself tells you the exact ids you must produce one embedding for: for cell-level datasets it takes the unique values of `obs["sample_id"]`, for sample-level datasets it takes `obs_names`. Always embed *these* ids — they are the keys the evaluator will join your file against.

Sources: [data.py](src/primomics/data.py#L301-L310), [quickstart.py](space/quickstart.py#L41-L45)

## Step 2 — The Submission File Contract

Write **all the embeddings of one modality into one file**, with one row per sample: a `dataset_id` column, a `sample_id` column, then one numeric column per embedding dimension. The loader accepts four formats and normalises them all into the same internal table:

| Format | How to produce it | How it is read |
|---|---|---|
| `.parquet` / `.pq` | `pd.DataFrame.to_parquet` | `pd.read_parquet` |
| `.csv` | `pd.DataFrame.to_csv(index=False)` | `pd.read_csv` |
| `.tsv` / `.txt` | tab-separated values | `pd.read_csv(sep="\t")` |
| `.npz` | `np.savez` with three arrays | arrays mapped by key |

Sources: [README.md](README.md#L117-L122), [submission.py](src/primomics/submission.py#L27-L42)

Two contract details matter for real models. First, **each dataset can have its own embedding width**: stack datasets of different dimensions into one table by leaving the extra columns of narrower datasets empty — the loader drops all-empty columns per dataset block before scoring, so every dataset keeps its own embedding size. Second, `.npz` files replace columns with arrays: `dataset_ids`, `sample_ids` and a 2-D `embeddings` matrix (the loader also accepts `ids`, `emb`, or `X` as key names), and ids must be saved as text.

> [!TIP]
> The "leave extra columns empty" trick works because `_split_by_dataset` drops all-NaN columns from each `dataset_id` group. If your model emits different widths per dataset, pad with empty columns up to the maximum width instead of writing separate files — one file per modality is a hard rule.

Sources: [submission.py](src/primomics/submission.py#L78-L96), [quickstart.py](space/quickstart.py#L119-L125), [submission.py](src/primomics/submission.py#L45-L75)

A minimal submission looks exactly like this — ids in the first two columns, dense numeric vectors after:

```csv
dataset_id,sample_id,e0,e1,e2
d002,SAMPLE_A,0.121,-0.443,0.982
d002,SAMPLE_B,-0.075,0.310,0.044
d003,SAMPLE_C,0.512,0.028,-0.157
d003,SAMPLE_D,-0.301,-0.119,0.663
```

Sources: [example_submission.csv](space/example_submission.csv#L1-L5)

## Step 3 — Generate the Embeddings (Quickstart Script)

The fastest path from `expression.h5ad` to a valid file is the standalone `quickstart.py` script, which you copy into your own repo and run with your model's environment (`pip install anndata scikit-learn pandas pyarrow pyyaml huggingface_hub`, then `python quickstart.py --modality bulk-rna --out submission.parquet`). It downloads the public datasets at the same pinned commit the leaderboard scores, embeds them with a deliberately simple baseline (log2(CPM+1) normalization, then PCA to ≤ 50 dimensions), and writes the submission — no imports from the leaderboard Space, so it keeps working standalone.

Sources: [quickstart.py](space/quickstart.py#L1-L15), [quickstart.py](space/quickstart.py#L86-L109)

The entire generation pipeline is a fixed scaffold with **one designed swap point** — the `embed` function:

```mermaid
flowchart TD
    A["datasets.yaml entry"] --> B{"observation_level?"}
    B -- "cell" --> C["unique obs['sample_id'] values"]
    B -- "sample" --> D["obs_names"]
    C --> E["prediction_ids: the ids to embed"]
    D --> E
    E --> F["embed(adata): ONE vector per id<br/>— replace this with your model —"]
    F --> G["DataFrame with columns e0…eN-1"]
    G --> H["insert sample_id, then dataset_id"]
    H --> I["concat all dataset blocks"]
    I --> J["to_parquet → submission.parquet"]
    J --> K{"primo evaluate checks"}
    K -- "all ok" --> L["ready to score / submit"]
    K -- "verdict: fix" --> M["repair the file, rerun"]
    M --> K
```

Sources: [quickstart.py](space/quickstart.py#L119-L144), [README.md](README.md#L130-L184)

The swap is a pure function replacement — everything around it stays untouched:

| Aspect | Quickstart baseline `embed` | Your model's `embed` |
|---|---|---|
| Input | one AnnData + `cells` flag | same |
| Internal logic | log-normalize, (mean-pool cells), PCA | your encoder forward pass |
| Must return | `np.ndarray`, one finite row per id, in `prediction_ids` order | **identical contract** |
| Width | ≤ 50, may differ per dataset | any width, may differ per dataset |

> [!TIP]
> Never re-derive sample ids yourself — always call `prediction_ids(adata, cells)`. Your embedding rows are joined to labels by position against those exact ids, so a reordered or re-spelled id list silently misaligns every prediction.

Sources: [quickstart.py](space/quickstart.py#L68-L83), [README.md](README.md#L181-L184)

For single-cell datasets, keep the script's mean-pooling step: per-cell log2(CP10K+1) profiles are averaged into one vector per `sample_id`, because tasks are labelled per sample, not per cell. Then rerun the whole chain with `MODALITY = "Single Cell RNA"` (and `--modality single-cell-rna` in every `primo` command).

Sources: [quickstart.py](space/quickstart.py#L55-L65), [README.md](README.md#L182-L184)

## Step 4 — Validate Before You Score

`primo evaluate` runs the same checks as the leaderboard before scoring, printing one verdict per dataset in your file; a failed check tells you what to fix and exits with code 1. Internally, a dataset passes only when every sample of its local `expression.h5ad` has exactly one finite embedding.

Sources: [README.md](README.md#L195-L208), [data.py](src/primomics/data.py#L358-L373), [cli.py](src/primomics/cli.py#L1-L9)

| Verdict you may see | What it means | Fix |
|---|---|---|
| `unknown dataset id` | `dataset_id` not in `datasets.yaml` | copy ids verbatim from the manifest |
| `not a bulk-rna dataset` | file mixes modalities | one file per modality |
| `not downloaded: run primo download` | dataset missing locally | rerun step 1 for that modality |
| `submission needs a 'sample_id' column` | id column missing/renamed | keep both id columns, any letter case |
| `embedding columns must be numeric` | strings in `e*` columns | write floats only |
| `duplicate sample_ids` | repeated id within a dataset | one row per sample |
| `N/M samples missing, e.g. [...]` | some samples not embedded | embed all ids from `prediction_ids` |
| `contains NaN or inf values` | non-finite vectors | sanitize model output |

Sources: [data.py](src/primomics/data.py#L313-L345), [submission.py](src/primomics/submission.py#L99-L121)

Id handling is forgiving at the edges: column lookup is case-insensitive (`Sample_ID` works), integer-valued floats like `2.0` are normalised to `"2"`, and extra sample ids not in the dataset are ignored with a logged warning rather than failing the whole file.

Sources: [submission.py](src/primomics/submission.py#L20-L24), [data.py](src/primomics/data.py#L338-L345)

## What Happens to Your Embeddings Downstream

Your file is the only model-specific input to everything that follows. By default, every embedding row is placed on the unit sphere (L2-normalized) before scoring — an embedding dimension carries no unit, so only direction should matter. The one exception is the `gene_space` representation used by the `HVG-1200-genes` baseline, whose "embeddings" are gene expression values scored as-is.

Sources: [submission.py](src/primomics/submission.py#L124-L131), [README.md](README.md#L198-L198), [README.md](README.md#L270-L271), [evaluate.py](src/primomics/evaluate.py#L57-L59)

Then the fixed probe — standardize features, then a logistic regression or ridge with subject-grouped inner cross-validation for penalty selection — maps your vectors to task predictions. The probe is frozen: every model faces the identical head, which is precisely why a well-formed embedding file is all it takes to compete.

Sources: [probe.py](src/primomics/probe.py#L1-L6)

## Where to Go Next

With a validated `submission.parquet`, you are ready for the natural continuation of this workflow: score the public tasks on your own machine with [Local Scoring of Public Tasks](4-local-scoring-of-public-tasks), then send the file to the leaderboard with [Submitting Embeddings to the Leaderboard](5-submitting-embeddings-to-the-leaderboard). When you want the fine print, the complete rule list lives in [Submission Format and Validation Checks](17-submission-format-and-validation-checks), the statistical head is dissected in [Fixed Linear Probe Protocol](8-fixed-linear-probe-protocol), and the downloaded folder you relied on in step 1 is explained in [Dataset Manifest and Hub Downloads](15-dataset-manifest-and-hub-downloads).
