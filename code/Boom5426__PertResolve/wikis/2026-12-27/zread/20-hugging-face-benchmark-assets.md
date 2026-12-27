

This page explains how PertResolve-Bench distributes its benchmark materials between the GitHub repository and the [Hugging Face Datasets Hub](https://huggingface.co/datasets/Boom5426/PertResolve_Bench). It covers what each tier contains, how to download the Hugging Face bundle step by step, and how the local metadata table you already have connects to the larger release. If you have followed [Benchmark Metadata & Split Design](18-benchmark-metadata-and-split-design) and [θ₆ Variant Feature Vector](19-th6-variant-feature-vector), you have already met the metadata table — this page explains where the *heavier* assets live and how to reach them.

Sources: [data/README.md](/data/README.md#L14-L22), [README.md](/README.md#L246-L248)

## The Two-Tier Distribution Model

PertResolve deliberately splits its benchmark assets into two tiers. **Tier 1 lives in the GitHub repository**: a small metadata table (`data/pertresolve_bench.csv`, 472 rows) and a self-contained demo matrix (`data/demo/pertresolve_resolution_demo.npz`). These are small enough to clone instantly, which keeps the quick-start path lightweight — you can run the resolution demo without downloading anything from the network. **Tier 2 lives on Hugging Face** under the dataset ID `Boom5426/PertResolve_Bench`: the compact processed allele-response products, protein embeddings, barcode-level source tables and the Supplementary Data workbook.

The repository README states the boundary explicitly: GitHub contains the lightweight metadata and demo; Hugging Face hosts the listed compact derived products including response vectors and embeddings; neither mirrors the full original cell-by-gene expression matrices, and the original source data (GEO, ENA, Zenodo, PerturbNet) is never relicensed by this project. The Hugging Face dataset card's README is declared the **authority for the exact file list and provenance** — treat anything this page says as a guide and the dataset card as the contract.

![PertResolve framework overview](https://github.com/Boom5426/PertResolve/blob/main/assets/fig1_overview.png?raw=true)

Sources: [data/README.md](/data/README.md#L5-L22), [README.md](/README.md#L248), [data/demo/README.md](/data/demo/README.md#L14-L17)

The flow below shows how the three asset origins feed a working analysis environment:

```mermaid
flowchart LR
    subgraph GH["GitHub repo (Tier 1 — lightweight)"]
        CSV["pertresolve_bench.csv<br/>472 metadata rows"]
        DEMO["demo .npz<br/>160 profiles"]
    end
    subgraph HF["Hugging Face (Tier 2 — full bundle)"]
        HFR["PertResolve_Bench dataset card<br/>(authority for file list)"]
        RD["real_deltas.npz"]
        EMB["ESM-1v embeddings"]
        BC["TP53/KRAS barcode tables"]
    end
    subgraph EXT["External sources (never mirrored)"]
        GEO["GEO GSE161824"]
        PN["PerturbNet on HF Hub"]
        ZEN["Zenodo JAK1"]
    end
    SNAP["snapshot_download()"]
    WS["Local workspace<br/>(--base / PERTRESOLVE_DATA)"]
    GH --> LOADER["PertResolveBench"]
    SNAP --> HF
    SNAP --> WS
    EXT -->|"wget / hf_hub_download"| WS
    WS --> SCRIPTS["scripts/analysis/*"]
    LOADER --> SCRIPTS
```

Sources: [data/README.md](/data/README.md#L14-L22), [README.md](/README.md#L250-L267), [pertresolve/paths.py](/pertresolve/paths.py#L15-L29)

## What the Hugging Face Release Contains

According to the repository's own data documentation, the HF bundle redistributes compact derived files rather than raw sequencing output. The items named in the repository are:

| Asset group | Contents | Why it is compact |
| :--- | :--- | :--- |
| Allele-response products | `real_deltas.npz` and compact processed response vectors | Per-variant delta profiles, not per-cell matrices |
| Protein embeddings | ESM-1v embeddings | Fixed-size per-variant vectors from a protein language model |
| Source-level tables | TP53/KRAS barcode and annotation tables | Lookup tables, not expression matrices |
| Processed JAK1 array | The processed JAK1 array used by the paper analyses | Already reduced from the raw scSNV-seq output |
| Documentation assets | Supplementary Data workbook, release README with provenance | Spreadsheet and text |

Sources: [data/README.md](/data/README.md#L14-L22), [data/README.md](/data/README.md#L60-L68)

> [!TIP]
> The Hugging Face README — not the GitHub `data/README.md` — is the declared authority for exact file names and provenance. If a file you expect is missing or renamed, trust the dataset card first; the GitHub docs describe the release at a summary level.

## The Local Metadata Table You Always Get

Regardless of whether you download the HF bundle, every clone ships `data/pertresolve_bench.csv`: **470 protein-coding variant conditions plus 2 WT reference rows**, each carrying θ₆ features, six split assignments and per-row cell counts. The first row of the file declares the full 23-column schema. The columns named `d_hydro`, `d_vol` and `d_charge` appear twice — once as the released values and once with a `_raw` suffix in physical units (Kyte-Doolittle, cubic Ångströms, charge at pH 7); the standardization story behind this duplication is covered in [θ₆ Variant Feature Vector](19-th6-variant-feature-vector).

| Column group | Columns | Meaning |
| :--- | :--- | :--- |
| Identity | `gene`, `protein`, `variant` | Gene symbol, UniProt accession (e.g. `P04637` for TP53), variant name (e.g. `A159P`) |
| Scale | `n_cells`, `r` | Cells behind the condition; measured effect size |
| Evaluation flags | `is_heldout_default`, `dataset`, `cell_type` | Default held-out status; source dataset (e.g. `Ursu2022`); cellular context (e.g. `A549`) |
| θ₆ features | `d_hydro`, `d_vol`, `d_charge`, `fold_core`, `cat_switch`, `is_hotspot` | The six-dimensional biophysical vector |
| Raw physics | `d_hydro_raw`, `d_vol_raw`, `d_charge_raw` | Pre-standardization physical-unit values |
| Splits | `split1_role` … `split6_role` | `train`/`test` assignment under each of the six splits |

Sources: [data/README.md](/data/README.md#L5-L12), [data/pertresolve_bench.csv](/data/pertresolve_bench.csv#L1-L2)

## Downloading the Assets Step by Step

The download path has three steps, all beginner-safe: install the Hugging Face client, call `snapshot_download`, and point the repo at a local directory. Note that `huggingface_hub` is **not** part of any package extra — the `bench` extra covers `scipy`, `scikit-learn`, `pyyaml` and `openpyxl` for the benchmark loader and analysis scripts, so the HF client is installed separately per the README instructions.

```bash
# Step 1 — install the client (one-time)
python -m pip install huggingface_hub
```

```python
# Step 2 + 3 — fetch the whole dataset bundle into a local directory
from huggingface_hub import snapshot_download

snapshot_download(
    repo_id="Boom5426/PertResolve_Bench",
    repo_type="dataset",
    local_dir="data_external/PertResolve_Bench",
)
```

The `repo_type="dataset"` argument matters: without it the client assumes a *model* repository and will fail to find `Boom5426/PertResolve_Bench`, which is registered as a dataset, not a model. The recommended `local_dir` keeps downloaded assets outside the repository tree, which matters because repository output guards protect committed directories (see [Explicit Path & Output Guards](22-explicit-path-and-output-guards)).

| Parameter | Value | Purpose |
| :--- | :--- | :--- |
| `repo_id` | `Boom5426/PertResolve_Bench` | Dataset identifier on the Hub |
| `repo_type` | `"dataset"` | Selects the Datasets Hub, not Models |
| `local_dir` | `data_external/PertResolve_Bench` | Where the bundle lands; outside the repo's protected trees |

Sources: [README.md](/README.md#L250-L267), [pyproject.toml](/pyproject.toml#L39-L46), [pertresolve/paths.py](/pertresolve/paths.py#L121-L137)

## Reading the Benchmark Locally: the `PertResolveBench` Loader

The class `PertResolveBench` in `pertresolve/bench.py` is the programmatic front door to the local metadata table. Its `load()` classmethod defaults to the package's own `data/` directory, so after `pip install -e .` the table is available with no arguments and no downloads. The loader reads the CSV into pandas, then exposes filtered views and per-split train/test partitions. A typical session:

```python
from pertresolve.bench import PertResolveBench

bench = PertResolveBench.load()
print(bench)                                  # summary: 472 rows, 4 genes, cell counts
train_vars, test_vars = bench.split("split1", gene="TP53")
theta = bench.get_theta("TP53")               # {variant: np.array(6)}
meta = bench.gene_data("GATA1")               # n_variants, n_cells, protein, cell_type
```

| API member | Returns | Beginner note |
| :--- | :--- | :--- |
| `PertResolveBench.load(data_dir=None)` | Loader instance | `None` reads the shipped CSV; pass a path only if you maintain your own copy |
| `.variants` | Raw 472-row table | Includes the two `WT` reference rows |
| `.variant_conditions` | 470 rows | Excludes `WT` — this is the scored benchmark set |
| `.reference_rows` | 2 rows | The `WT` metadata references; not additional scored variants |
| `.split(split_name, gene=None)` | `(train, test)` variant lists | `split_name` is `split1`–`split6` |
| `.get_theta(gene=None)` | `{variant: np.array(6)}` | θ₆ vectors; `include_reference=True` opts back into `WT` rows |
| `.gene_data(gene)` | Per-gene metadata dict | Counts, protein, cell type, dataset |
| `.split_summary()` | Pivot table | Test-variant counts per (split, gene) |

Sources: [pertresolve/bench.py](/pertresolve/bench.py#L19-L57), [pertresolve/bench.py](/pertresolve/bench.py#L70-L90), [pertresolve/bench.py](/pertresolve/bench.py#L92-L137)

The six split names map to the roles recorded in the CSV columns:

| CSV column | Split label |
| :--- | :--- |
| `split1_role` | Random |
| `split2_role` | OOD-Position |
| `split3_role` | OOD-Mechanism |
| `split4_role` | Cross-Gene |
| `split5_role` | Low-N |
| `split6_role` | PerturbNet-Compat |

The design rationale for these six partitions is the subject of [Benchmark Metadata & Split Design](18-benchmark-metadata-and-split-design); here they matter only as the reason the loader exists — a single CSV column per split is what lets one table serve six evaluation protocols.

Sources: [pertresolve/bench.py](/pertresolve/bench.py#L6-L12), [pertresolve/bench.py](/pertresolve/bench.py#L157-L183)

The interaction between the loader, the CSV and your analysis scripts looks like this:

```mermaid
flowchart TD
    A["Your script / notebook"] -->|"PertResolveBench.load()"| B["pertresolve.bench"]
    B -->|"pd.read_csv"| C["data/pertresolve_bench.csv<br/>(shipped in repo)"]
    B -->|"split(), get_theta(),"<br/>"variant_conditions"| A
    A -->|"analysis generators"| D["scripts/analysis/*"]
    D -->|"--base / PERTRESOLVE_DATA"| E["HF bundle + external<br/>processed matrices"]
    E -->|"real_deltas.npz,<br/>embeddings, barcodes"| D
```

Sources: [pertresolve/bench.py](/pertresolve/bench.py#L44-L57), [pertresolve/paths.py](/pertresolve/paths.py#L86-L105)

## What Stays Outside: External Source Data

The HF release is intentionally **not** a mirror of every original input. Three external resources must be fetched separately when you want to reproduce paper-level analyses, and each uses a different channel:

| Resource | Assay / context | Download channel |
| :--- | :--- | :--- |
| TP53 + KRAS (Ursu et al. 2022) | A549 Perturb-seq, GEO `GSE161824` | `wget` from NCBI FTP suppl directory |
| GATA1 (PerturbNet, Yu & Welch 2025) | HSPC base editing | `hf_hub_download` from `cyclopeta/PerturbNet_reproduce` on the HF Hub |
| JAK1 (Cooper et al. 2024) | HT-29 scSNV-seq | `wget` + unzip from Zenodo record 10418435 |

Sources: [data/README.md](/data/README.md#L24-L51)

Once downloaded, these larger local matrices are consumed through an explicit path, never inferred. The `--base` flag or the `PERTRESOLVE_DATA` environment variable names the processed workspace, and `pertresolve.paths.resolve_base` refuses to guess: if neither source is provided it exits with a message naming both options, so a missing dependency cannot turn into a confusing read error deep inside a script. A second variable, `PERTRESOLVE_ATLAS_DIR`, serves the broader perturbation atlases (Replogle, Norman, Adamson, sci-Plex, VCC).

> [!TIP]
> There is deliberately no fallback in `resolve_base`. If a paper-reproduction script complains that it "could not locate the compute workspace", the fix is always the same: export `PERTRESOLVE_DATA=/absolute/path` (pointing at the directory where you unpacked the HF bundle and external inputs) or pass `--base` on the command line.

Sources: [pertresolve/paths.py](/pertresolve/paths.py#L15-L38), [pertresolve/paths.py](/pertresolve/paths.py#L86-L105), [PROJECT_STRUCTURE.md](/PROJECT_STRUCTURE.md#L78-L86)

## How the Bundled Demo Traces Back to HF

Even the tiny local demo is a derived product of the Hugging Face release. `pertresolve_resolution_demo.npz` contains 160 profiles (32 controls plus 32 profiles for each of four TP53 variants) with 939 features, generated with a fixed seed **from four public TP53 response vectors in the PertResolve-Bench Hugging Face release**. This provenance chain matters for interpretation: the demo validates the software interface only, and its scores are not biological results from the TP53 benchmark. When you later run the demo via [Quick Start](2-quick-start), you are exercising the same `resolution_report` API that the HF-sourced data feeds at full scale.

Sources: [data/demo/README.md](/data/demo/README.md#L1-L17), [README.md](/README.md#L45-L49)

A related provenance guard exists inside the metadata itself. The committed `is_hotspot` column once leaked measured response information, so the repository now carries `data/hotspot_external_definition.txt`, which fixes the annotation to external-only sources (COSMIC/IARC hotspot codons, KRAS activating codons, GATA1 zinc-coordinating cysteines plus ClinVar, JAK1 functional modules) with the rule "NO single-cell outcome/severity used". This file documents what the θ₆ columns *should* encode, independent of any measured outcome — the rebuild workflow that enforces it belongs to the θ₆ page and to the feature-builder script.

Sources: [data/hotspot_external_definition.txt](/data/hotspot_external_definition.txt#L1-L7), [configs/bench_features.yaml](/configs/bench_features.yaml#L6-L14), [scripts/build_bench_features.py](/scripts/build_bench_features.py#L4-L13)

## Where to Go Next

You now know what the HF bundle holds, how to fetch it, and how the local loader reads the metadata that ships with every clone. Logical next steps in the catalog:

- [Benchmark Metadata & Split Design](18-benchmark-metadata-and-split-design) — why the six splits exist and how they were constructed.
- [θ₆ Variant Feature Vector](19-th6-variant-feature-vector) — the physics and annotation behind the feature columns you just saw in the schema table.
- [CLI & AnnData Contract](21-cli-and-anndata-contract) — the command-line entry point that consumes AnnData inputs alongside these assets.
- [Paper Reproduction Pipeline](23-paper-reproduction-pipeline) — wiring `PERTRESOLVE_DATA` and the downloaded assets into the full analysis generators.
