

This page documents the substrate of the Benchmark Layer: the committed metadata table `data/pertresolve_bench.csv` and the six evaluation partitions stored inside it as per-row role columns. It covers what each column means, how `PertResolveBench` exposes the splits, how the paper scripts consume them, and the contracts that keep partition membership from drifting between the table and the scorer. Feature construction for the θ₆ columns is deferred to [θ₆ Variant Feature Vector](19-th6-variant-feature-vector); the redistributed data bundle around this table is covered in [Hugging Face Benchmark Assets](20-hugging-face-benchmark-assets).

Sources: [bench.py](pertresolve/bench.py#L1-L18), [data/README.md](data/README.md#L3-L6)

## One Table, One Source of Truth

The benchmark's evaluation geometry is **data, not code**. Every train/test membership decision lives in six `{split}_role` columns of the committed CSV — there is no in-repository generator that recomputes them. The shared analysis harness binds this table at import time and exists, by its own docstring, so that "a split cannot drift between the table and the scorer." Even the feature-rebuilding script treats split roles as pass-through inputs: it regenerates the θ columns only, because "the variant list, cell counts, split roles and measured columns are … measured or assigned quantities that no annotation spec can produce."

Sources: [harness.py](scripts/analysis/harness.py#L21-L23), [harness.py](scripts/analysis/harness.py#L53-L54), [build_bench_features.py](scripts/build_bench_features.py#L25-L27)

The table sits at the center of a small, tightly-wired module graph: the public loader reads it for API consumers, the harness reads it for paper analyses, the evaluation grid reads it through the harness, the feature builder writes only its feature columns, and the contract tests pin its shape.

```mermaid
flowchart TB
    CSV["data/pertresolve_bench.csv<br/>472 rows = 470 variant conditions + 2 WT reference rows"]
    ID["identity: gene, protein, variant, dataset, cell_type"]
    MEAS["measured: n_cells, r, is_heldout_default"]
    TH["theta features: d_hydro, d_vol, d_charge, fold_core, cat_switch, is_hotspot (+ _raw copies)"]
    ROLES["splits: split1_role ... split6_role, values train / test"]
    CSV --- ID
    CSV --- MEAS
    CSV --- TH
    CSV --- ROLES
    LOADER["PertResolveBench (pertresolve/bench.py)"]
    HARNESS["harness.split_vars (scripts/analysis/harness.py)"]
    GRID["scripts/run_all_splits.py: 20 methods x 5 within-gene splits"]
    BUILDER["scripts/build_bench_features.py + configs/bench_features.yaml"]
    TESTS["tests/test_repo_contracts.py"]
    LOADER -- "variant_conditions, get_theta, split()" --> CSV
    HARNESS -- "binds table at import time;<br/>reads roles, never recomputes" --> ROLES
    GRID -- "train/test variant sets per gene and split" --> HARNESS
    BUILDER -- "rebuilds feature columns only;<br/>roles and measured columns pass through" --> CSV
    TESTS -- "pins 472 / 470 / 2 and the loader's views" --> CSV
```

Sources: [bench.py](pertresolve/bench.py#L20-L63), [harness.py](scripts/analysis/harness.py#L176-L184), [run_all_splits.py](scripts/run_all_splits.py#L194-L197), [test_repo_contracts.py](tests/test_repo_contracts.py#L120-L143)

The 472-row count decomposes exactly into **470 protein-coding variant conditions plus 2 WT reference rows**. The two WT rows are metadata references, not additional scored variants — a distinction the loader enforces in its API surface and a repository test asserts numerically (472 total, 470 non-WT, 2 WT), alongside a guard that a legacy leaked column name (`is_hotspot_leaked_OLD`) must never reappear in the header.

Sources: [data/README.md](data/README.md#L3-L6), [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md#L60-L70), [test_repo_contracts.py](tests/test_repo_contracts.py#L120-L129)

## Metadata Schema of pertresolve_bench.csv

The header defines four column groups: identity, measured quantities, the θ₆ feature block (with raw copies of the physicochemical terms), and the six split-role columns. The first committed rows illustrate the schema concretely — e.g., TP53 variant `A159P` with protein accession `P04637`, `n_cells=1000`, `dataset=Ursu2022`, `cell_type=A549`.

| Group | Columns | Meaning |
| :--- | :--- | :--- |
| Identity | `gene`, `protein`, `variant`, `dataset`, `cell_type` | Which resource a row belongs to and what it labels |
| Measured | `n_cells`, `r`, `is_heldout_default` | Cell budget per condition, per-variant measured effect size, and a boolean default-holdout flag |
| Features | `d_hydro`, `d_vol`, `d_charge`, `fold_core`, `cat_switch`, `is_hotspot` plus `d_hydro_raw`, `d_vol_raw`, `d_charge_raw` | The θ₆ vector and raw physicochemical copies (see [θ₆ Variant Feature Vector](19-th6-variant-feature-vector)) |
| Splits | `split1_role` … `split6_role` | Per-row `train` / `test` membership for each of the six partitions |

Sources: [pertresolve_bench.csv](data/pertresolve_bench.csv#L1-L5), [bench.py](pertresolve/bench.py#L16-L17)

Two measured columns deserve explicit attention because they interact with split integrity. The `r` column is the per-variant measured effect size — it is named as the `leak_column` in the annotation spec's leakage gate, making it the reference against which every feature column is checked. The `is_heldout_default` boolean ships a per-row default holdout designation alongside the six role columns rather than deriving holdouts at runtime.

Sources: [bench_features.yaml](configs/bench_features.yaml#L128-L136), [pertresolve_bench.csv](data/pertresolve_bench.csv#L1-L2)

## Four Genes, Four Public Resources

Each gene block in the table maps to one public dataset, identified in the CSV's `dataset`/`cell_type` columns and documented with download instructions in `data/README.md`. These are the resources that `run_all_splits.py` and the harness load as per-gene cell-by-gene matrices.

| Gene | Resource | Cell type / system | External source |
| :--- | :--- | :--- | :--- |
| TP53 | Ursu et al. 2022 (Perturb-seq) | A549 | GEO GSE161824 |
| KRAS | Ursu et al. 2022 (Perturb-seq) | A549 | GEO GSE161824 |
| GATA1 | PerturbNet, Yu & Welch 2025 | HSPC base editing | Hugging Face (`cyclopeta/PerturbNet_reproduce`) |
| JAK1 | Cooper et al. 2024 | HT-29 scSNV-seq | Zenodo record 10418435 |

Sources: [data/README.md](data/README.md#L19-L48), [pertresolve_bench.csv](data/pertresolve_bench.csv#L1-L4)

The metadata table itself is committed to the repository so the quick-start path stays lightweight; the larger bundle (processed allele-response products, embeddings, barcode-level tables) is redistributed separately on Hugging Face, as described in [Hugging Face Benchmark Assets](20-hugging-face-benchmark-assets).

Sources: [data/README.md](data/README.md#L10-L17)

## Six Splits, Six Role Columns

The partition catalog is declared once, as a module-level constant in the loader, mapping each `splitN` key to a display name. Membership is then read from the matching `{split}_role` column — never recomputed.

| Key | Declared name | Role column | Axis suggested by the name |
| :--- | :--- | :--- | :--- |
| `split1` | Random | `split1_role` | Uniform within-gene partition |
| `split2` | OOD-Position | `split2_role` | Held-out variants along a residue-position axis |
| `split3` | OOD-Mechanism | `split3_role` | Held-out variants along a mechanism axis |
| `split4` | Cross-Gene | `split4_role` | Transfer across genes |
| `split5` | Low-N | `split5_role` | Reduced training-set regime |
| `split6` | PerturbNet-Compat | `split6_role` | Roles aligned to the PerturbNet evaluation protocol |

Sources: [bench.py](pertresolve/bench.py#L8-L15), [bench.py](pertresolve/bench.py#L108-L131)

Two boundaries matter when reading this table. First, the names above are declared in code, but the **committed role columns are the only authority for membership** — the glosses in the rightmost column are name-derived, and the feature builder deliberately passes roles through unchanged rather than generating them. Second, the paper's v4 evaluation grid (`run_all_splits.py`, 20 methods × 5 splits × 4 genes × 10 metrics) iterates `['split1','split2','split3','split5','split6']` — **split4 is absent from the within-gene grid**, consistent with its cross-gene rather than within-gene scope.

Sources: [bench.py](pertresolve/bench.py#L8-L15), [build_bench_features.py](scripts/build_bench_features.py#L25-L27), [run_all_splits.py](scripts/run_all_splits.py#L28-L31), [run_all_splits.py](scripts/run_all_splits.py#L196-L197)

## Consuming a Split Through the Public API

`PertResolveBench` is the intended read path. `load()` resolves the packaged `data/` directory by default (an explicit `data_dir` overrides it) and raises a `FileNotFoundError` with recovery guidance if the table is missing. `split()` resolves the `{split}_role` column, filters by gene if requested, and returns `(train_variants, test_variants)`; unknown split names raise a `ValueError` listing the valid range.

```python
from pertresolve.bench import PertResolveBench

bench = PertResolveBench.load()                 # binds data/pertresolve_bench.csv
train, test = bench.split("split2", gene="KRAS")
audit = bench.split_summary()                   # test-variant counts per (split, gene)
theta = bench.get_theta("TP53")                 # {variant: np.array(6)}, WT excluded by default
```

Sources: [bench.py](pertresolve/bench.py#L42-L63), [bench.py](pertresolve/bench.py#L108-L131), [bench.py](pertresolve/bench.py#L171-L183)

| API member | Returns | Split-relevant behavior |
| :--- | :--- | :--- |
| `variants` | Raw 472-row table | Includes the 2 WT reference rows |
| `variant_conditions` | 470 rows | Excludes WT; the scored-conditions view |
| `reference_rows` | 2 rows | Metadata references, not scored variants |
| `split(split_name, gene=None)` | `(train, test)` name lists | Pure role-column filter; gene filter optional |
| `get_theta(gene, include_reference=False)` | `{variant: θ₆ array}` | WT excluded by default "to avoid presenting a reference row as a scored variant" |
| `gene_data(gene)` | Per-gene metadata dict | Note: the docstring promises a `technology` key, but the returned dict actually carries `dataset` — a small docstring drift worth knowing when unpacking |
| `split_summary()` | Pivot of test counts per (split × gene) | Quick audit view using the declared split names |

Sources: [bench.py](pertresolve/bench.py#L79-L106), [bench.py](pertresolve/bench.py#L133-L151), [bench.py](pertresolve/bench.py#L153-L169)

End-to-end, a split flows from the role column through deterministic pseudobulk construction to scoring against the **same-gene candidate pool**, which spans both training and held-out variants — the pool contract that [Perturbation Discrimination Score](14-perturbation-discrimination-score) and the [evaluate_variant Metric Adapter](17-evaluate_variant-metric-adapter) build upon.

```mermaid
flowchart LR
    A["bench.split('split2', gene='KRAS')"] --> B["resolve column split2_role<br/>ValueError for unknown split names"]
    B --> C["train = rows where role == 'train'"]
    B --> D["test = rows where role == 'test'"]
    C --> E["consumer sorts variant names<br/>before any seeded draw"]
    D --> E
    E --> F["deterministic pseudobulk deltas<br/>NSUB = 300 cell cap,<br/>sub-5-cell variants dropped"]
    F --> G["same-gene candidate pool:<br/>train + held-out variants"]
    G --> H["10 metrics per held-out variant"]
```

Sources: [run_all_splits.py](scripts/run_all_splits.py#L243-L302), [harness.py](scripts/analysis/harness.py#L109-L115), [metrics.py](pertresolve/metrics.py#L51-L55)

## Contracts That Keep Splits Honest

The split design is protected less by convention than by mechanism. Each contract below closes a specific failure mode observed in evaluation pipelines that re-derive partitions or rescale features carelessly.

| Mechanism | Where | Failure it prevents |
| :--- | :--- | :--- |
| Splits read from the committed table, never recomputed | `harness.split_vars`, bound at module import | Drift between table and scorer |
| Sorted iteration over variant sets | `run_all_splits.py` per-gene loop | Hash-randomized set order changing seeded draws between runs |
| Per-gene fixed `RandomState(2024_0709 + gene_seed)` | `harness.pseudobulk_deltas` | Call-order-dependent pseudobulk profiles |
| Physicochemical θ terms standardized on the **current split's training variants only** | `run_all_splits.py` feature assembly | Held-out variants setting the scale of training features |
| Single global seed (42) applied at entry | `run_all_splits.py` main guard | Non-reproducible grid reruns |
| Same-gene candidate pool = train + held-out | `run_all_splits.py` scoring | Candidate-set leakage across genes |
| Cell-count floor (< 5 cells dropped) and `NSUB = 300` cap | `harness.pseudobulk_deltas` | Scoring means the sample cannot support |
| `--out` refused if it resolves inside `results/` | `reject_repo_results` in every `--out` script | Reruns overwriting committed canonical tables |

Sources: [harness.py](scripts/analysis/harness.py#L176-L184), [harness.py](scripts/analysis/harness.py#L109-L149), [run_all_splits.py](scripts/run_all_splits.py#L243-L250), [run_all_splits.py](scripts/run_all_splits.py#L269-L283), [run_all_splits.py](scripts/run_all_splits.py#L413-L415), [run_all_splits.py](scripts/run_all_splits.py#L300-L302)

> [!TIP]
> Never re-derive split membership from the raw single-cell data. The harness reads `*_role` columns at import precisely so the table and every scorer see one partition definition; if you need a new evaluation design, add a new `splitN_role` column rather than recomputing or overwriting the committed six.

## Leakage Governance at the Split Boundary

The annotation spec defines an explicit **leakage gate**: no θ component may carry information about the measured per-variant response. The builder fails if any feature column's |Spearman| against `leak_column: r` exceeds `max_abs_spearman: 0.20` on at least `min_variants: 20` rows. This gate exists because a real defect slipped through the original table: `is_hotspot` for GATA1 was reproducible as a thresholded readout of the measured response (correlating with it at Pearson 1.0000) and reached **+0.74 Spearman against `r`** — a model input that was, in effect, a thresholded view of the prediction target, with the threshold computed across held-out variants.

Sources: [bench_features.yaml](configs/bench_features.yaml#L128-L136), [build_bench_features.py](scripts/build_bench_features.py#L7-L13)

A second, subtler leakage path ran through **standardization**. The physicochemical terms shipped in the committed table were standardized over all 444 non-JAK1 non-wild-type rows at once — 76 of which are test variants under split1 — so held-out variants influenced the normalization of training features. The spec now emits physical units and delegates standardization to the fitting step; `run_all_splits.py` accordingly refits the scaler inside each split on that split's training variants only, while `harness.theta_map` deliberately does not standardize at all.

Sources: [bench_features.yaml](configs/bench_features.yaml#L92-L104), [run_all_splits.py](scripts/run_all_splits.py#L269-L283)

The loader adds its own boundary defense: `get_theta` excludes the WT reference rows by default so a reference row can never masquerade as a scored variant, and the contract tests pin both the table's 472/470/2 decomposition and the loader's variant/reference views, so any regression in these counts fails CI rather than silently reshaping an evaluation.

Sources: [bench.py](pertresolve/bench.py#L133-L151), [test_repo_contracts.py](tests/test_repo_contracts.py#L120-L143)

> [!TIP]
> When consuming the table downstream, standardize the three physicochemical θ terms on the current split's training variants only — the released table ships physical units (Kyte-Doolittle, cubic angstroms, charge at pH 7) by design, and whole-table scaling is precisely the leakage the split design exists to prevent.

## Position in the Benchmark Layer

Within the catalog, this page is the schema-and-partition foundation of the Benchmark Layer. Continue to [θ₆ Variant Feature Vector](19-th6-variant-feature-vector) for how the feature columns are rebuilt from the annotation spec, then [Hugging Face Benchmark Assets](20-hugging-face-benchmark-assets) for the redistributed bundle that surrounds this metadata table. For how scores produced under these partitions are aggregated into paper figures, see [Canonical Results & Provenance](24-canonical-results-and-provenance); for how the contracts described above are enforced as executable checks, see [Tests as Repository Contracts](25-tests-as-repository-contracts).
