

This page dissects EMBER's unseen-drug evaluation subsystem: the within-cell-line log2-fold-change (log2FC) regression task that scores how well contextual gene embeddings generalize to **drugs never observed during training**. It covers the DESeq2 log2FC atlas data model, target-aware 10-fold drug splits, the `DrugGeneDeepSet` regression head, the hyperparameter-sweep evaluation driver, the raw-vs-delta metric design, and the two benchmark instantiations (LINCS and Tahoe). All components live in `ember/eval/drug_lfc.py` and `ember/eval/run_drug.py`, dispatched by `evaluate.py` under `evaluator: drug`.

## Task Formulation: Unseen-Drug log2FC Regression

The task is deliberately scoped as a **within-cell-line generalization test**: for one fixed cell line, the model must predict the DESeq2 log2FC of every `(drug, gene)` pair for drugs held out by target-aware 10-fold splits. A drug is represented as a DeepSet over the contextual embeddings of its annotated target genes (augmented with a per-target mechanism-of-action identifier), while the readout gene is its own contextual embedding — both retrieved from an embedding layer built on that cell line's control cells only. Training, validation, and test all operate within the same cell line, so the embedding never needs data from other lines. The loss is MSE restricted to *observed* atlas cells. This design isolates one specific failure mode: can the embedding infrastructure support **de-novo drug reasoning** through target-gene sets, rather than memorizing per-drug response profiles?

Sources: [run_drug.py](/ember/eval/run_drug.py#L1-L20), [drug_lfc.py](/ember/eval/drug_lfc.py#L1-L16)

The subsystem is a pipeline of five cooperating units, each with a strict data contract. `evaluate.py` selects the driver from the config's `evaluator` key (`drug` → `ember.eval.run_drug.run`), making the drug benchmark a sibling of the gene-pair probe framework.

```mermaid
flowchart TD
    subgraph Inputs["Static inputs (one per cell line)"]
        A["atlas.h5ad<br/>X = DESeq2 log2FC, NaN = untested"] --> B["LFCAtlas"]
        S["&#123;cell_line&#125;_split.json<br/>target-aware 10 folds"] --> C["split_obs_for_fold"]
        L["drug_lookup.csv<br/>broad_id,targets,moa_classes"] --> D["load_drug_targets"]
        P["embeddings.pkl<br/>{cell_line_key: {gene: vec}}"] --> DS["LFCDrugGeneDataset"]
    end
    B -->|"dense lfc + validity index"| DS
    C -->|"train / val / test (obs, gene) pairs"| DS
    D -->|"drug → targets + MoA ids"| DS
    DS -->|"(drug_x, mask, gene, moa_ids, y)"| M["DrugGeneDeepSet"]
    M -->|"predicted log2FC"| E["_train + _infer<br/>(MSE loss, early stopping)"]
    E --> MET["per_group_corr<br/>compute_regression_metrics"]
    MET --> O["summary.csv + preds.csv"]
```

Sources: [evaluate.py](/evaluate.py#L24-L39), [run_drug.py](/ember/eval/run_drug.py#L150-L177)

## The LFC Atlas and the Missing-Value Contract

`LFCAtlas` loads an h5ad whose `X` matrix holds log2FC values with `obs` identifying the `(cell_line, drug)` contrast per row and `var` holding genes. The constructor optionally restricts the gene axis to an allowlist (the benchmark's evaluation gene panel, preserving `var` order), then materializes three artifacts: the dense float32 `lfc` matrix, a `{(cell_line, drug): obs_idx}` lookup, and a **CSR-style validity index** — `valid_offsets` (a cumulative-sum offsets array) plus `valid_gene_flat` (a flat int32 array of non-NaN gene indices per obs). Slicing `valid_gene_flat[valid_offsets[i]:valid_offsets[i+1]]` yields, in O(1), every observed gene of any contrast. A `padj` layer, when present in the atlas, is only applied if `use_padj=true` — an opt-in guard ensuring that adding a significance layer to an atlas never silently shrinks the valid-gene set.

Sources: [drug_lfc.py](/ember/eval/drug_lfc.py#L53-L115)

The missing-value policy is the load-bearing invariant of the whole subsystem: **a NaN means the contrast was untested or filtered by DESeq2 — it is genuinely missing, not zero.** Nothing in the module ever zero-fills or mean-fills a missing LFC. The validity index excludes NaN cells from train, val, and test alike; per-drug metrics are computed on each drug's own observed cells; and test cells the embedding cannot cover are reported with the per-gene *train-mean* LFC and explicitly flagged `source='imputed'` so downstream consumers can exclude them.

> [!TIP]
> The rationale is statistical: an imputed constant block shared by the truth and prediction vectors would manufacture correlation. This is why the delta metric *drops* cells whose gene has no finite train mean rather than imputing them — imputation at metric time would silently inflate Pearson coefficients with trivially correlated constants.

Sources: [drug_lfc.py](/ember/eval/drug_lfc.py#L18-L29), [run_drug.py](/ember/eval/run_drug.py#L83-L86)

## Target-Aware 10-Fold Drug Holdout

Each cell line ships a `<cell_line>_split.json` spec encoding the fold structure: `ct_label` (the atlas key — a DepMap ACH id for LINCS, a Cellosaurus CVCL id for Tahoe), `core_training_cts`, `n_folds`, and per-fold `val_perts`/`test_perts` lists. The defining property is `split_strategy: exact_target_set_group`: drugs sharing an **exact target set** are assigned to the same fold, so a held-out drug's target-set signature is never partially visible in training. This prevents leakage through chemically/GENE-wise identical compounds landing in different folds.

Sources: [a549_split.json](/tasks/lincs-unseen-drugs/a549_split.json#L1-L14), [drug_lfc.py](/ember/eval/drug_lfc.py#L118-L121)

`split_obs_for_fold` translates the spec into obs-index partition dictionaries by walking the atlas's `(cell_line, drug)` index: drugs of the held-out line are routed to `val` or `test` by fold membership, and — in the within-line setup used here, where the held-out line is itself a core line — its remaining drugs form the training pool. For other core lines, training drugs are kept unless `exclude_unseen_from_train=true`, in which case any drug appearing in *any* fold's held-out set is stripped from cross-line training data (the flag defaults to `True` in code but is explicitly `false` in the shipped within-line split specs).

Sources: [drug_lfc.py](/ember/eval/drug_lfc.py#L122-L151), [a549_split.json](/tasks/lincs-unseen-drugs/a549_split.json#L8-L11)

## Drug Representation: Target-Set DeepSet vs Morgan Fingerprints

Before any tensor is built, `load_drug_targets` parses `drug_lookup.csv` where `targets` and `moa_classes` are `|`-joined strings aligned per target. Mechanism-of-action classes are quantized through `MOA_CLASS_TO_ID = {inhibitory: 0, activating: 1, other: 2}`, with mismatched MoA/target counts falling back to `'other'`. A drug is **dropped** — and entirely excluded from evaluation — when it has no targets, no target with an embedding, or when more than half of its targets lack embeddings. This drop policy trades coverage for representation integrity: a DeepSet built from mostly-missing targets would be noise.

Sources: [drug_lfc.py](/ember/eval/drug_lfc.py#L45-L46), [drug_lfc.py](/ember/eval/drug_lfc.py#L158-L178)

The system supports two interchangeable drug representations, selected by `drug_repr_mode`:

| Dimension | `targets` (default) | `morgan` |
|---|---|---|
| Drug input | `(max_targets, D)` stack of target-gene contextual embeddings, zero-padded | Fixed per-drug Morgan fingerprint vector from the pickle |
| Mechanism of action | Per-target MoA class → learned `nn.Embedding(3, 8)`, concat to each token | None (dummy values) |
| Readout gene | Same cell line's contextual embedding, projected `D → hidden_dim` | Learnable `nn.Embedding(n_genes, gene_embed_dim)` |
| Drug encoder | Shared MLP over tokens + masked sum-pooling | `drug_proj`: `Linear` (1 layer) or MLP (`≥2` layers) |
| Embedding requirement | Nested pickle `{cell_line: {gene: vec}}` or flat `{gene: vec}` | Flat `{drug_id: fingerprint}` |
| Sensitivity to missing targets | Drops drug if >½ targets unembedded | None — fingerprint always available |

Sources: [drug_lfc.py](/ember/eval/drug_lfc.py#L181-L208), [drug_lfc.py](/ember/eval/drug_lfc.py#L269-L284), [lincs_unseen_drugs.yaml](/configs/eval/lincs_unseen_drugs.yaml#L36-L45)

## Inside DrugGeneDeepSet

The `targets`-mode forward pass treats a drug as an unordered set — the canonical DeepSet formulation. Each target token is formed by concatenating its contextual embedding with its MoA embedding (`D + 8` dimensions), passed through a **shared** `n_layers`-deep `Linear → ReLU [→ Dropout]` encoder applied to all `B × T` tokens at once via a single view/reshape. Padding positions (`mask=True`) are zeroed after encoding, and the token axis is **sum-pooled** — permutation-invariant by construction, which matters because target-gene order in `drug_lookup.csv` carries no biological meaning. The gene branch is a linear projection of the candidate gene's contextual embedding into the same `hidden_dim`. A small fusion head — `concat([drug_vec, gene_vec]) → Linear(2h → h) → ReLU → Linear(h → 1)` — emits the scalar log2FC prediction.

```mermaid
flowchart LR
    subgraph Drug["Drug branch (DeepSet, permutation-invariant)"]
        direction TB
        T1["target₁ emb (D)"] --> CC
        T2["target₂ emb (D)"] --> CC
        T3["… targetₜ (padded)"] --> CC
        M1["MoA id ∈ {0,1,2}"] -->|"Embedding(3→8)"| CC["concat → (D+8) per token"]
        CC --> ENC["shared MLP encoder<br/>n_layers × (Linear → ReLU)"]
        ENC --> MSK["zero-out padded tokens<br/>(mask=True)"]
        MSK --> SUM["sum-pool over T<br/>→ drug_vec (hidden_dim)"]
    end
    subgraph Gene["Gene branch"]
        G["candidate gene emb (D)"] --> GP["gene_proj<br/>D → hidden_dim"]
    end
    SUM --> HEAD["concat drug‖gene<br/>→ Linear(2h→h) → ReLU → Linear(h→1)"]
    GP --> HEAD
    HEAD --> OUT["scalar log2FC"]
```

Sources: [drug_lfc.py](/ember/eval/drug_lfc.py#L269-L345), [drug_lfc.py](/ember/eval/drug_lfc.py#L331-L340)

In `morgan` mode the set encoder is replaced entirely: the fingerprint is projected by `drug_proj` (a single `Linear` when `drug_proj_layers=1`, an MLP otherwise), and the gene side switches to a **learnable** gene-id embedding table rather than contextual vectors — making this mode a pure baseline that consumes no EMBER embeddings at all. Note the deliberate construction-order comment in `__init__`: module creation order is fixed because it determines the RNG stream at initialization, a prerequisite for the bit-level reproducibility guarantees described below.

Sources: [drug_lfc.py](/ember/eval/drug_lfc.py#L290-L322)

## Dataset Engineering: Pure-Index Sampling

`LFCDrugGeneDataset` is engineered so that `__getitem__` performs **zero computation beyond indexing**. At construction, it scans the obs array to discover the cell lines in play, then precomputes (a) a per-line gene table — a `(n_genes, D)` float32 matrix mapping every atlas gene to its embedding in that line's layer — and (b) a cache keyed by `(drug, cell_line)` holding the padded target tensor `(max_targets, D)`, the boolean padding mask, and the per-target MoA id vector. Because a drug's target set is fixed per line, this cache is shared across every sample of that `(drug, line)` pair; `__getitem__` reduces to dictionary lookups plus fetching `atlas.lfc[obs_idx, gene_idx]` as the label.

Sources: [drug_lfc.py](/ember/eval/drug_lfc.py#L193-L247), [drug_lfc.py](/ember/eval/drug_lfc.py#L252-L262)

The embedding pickle follows a two-tier contract: nested `embeds[cell_line_key][gene_symbol] → float32[D]`, where the key is the split's `ct_label` (DepMap ACH id for LINCS, Cellosaurus CVCL id for Tahoe), detected dynamically by checking whether the first value is itself a dict. A flat `{gene_symbol: vector}` pickle is also accepted, in which case the same embedding serves every cell line. When nested, the gene-coverage check during cell filtering consults the specific line's layer — a gene embedded in A549 but not in MCF7 yields usable samples in one line and imputed cells in the other.

Sources: [run_drug.py](/ember/eval/run_drug.py#L27-L30), [run_drug.py](/ember/eval/run_drug.py#L63-L64), [run_drug.py](/ember/eval/run_drug.py#L132-L147)

> [!TIP]
> Determinism is engineered at three stacked levels: `seed_everything` fixes Python/NumPy/Torch/CUDA seeds and pins cuDNN to deterministic mode; each hyperparameter combination gets its own seed `base_seed + fold*100 + combo_idx` plus a dedicated `torch.Generator` for DataLoader shuffling; and module construction order inside `DrugGeneDeepSet.__init__` is documented as RNG-stream-relevant. Identical re-runs therefore produce bit-identical results.

Sources: [run_drug.py](/ember/eval/run_drug.py#L52-L60), [run_drug.py](/ember/eval/run_drug.py#L241-L246), [drug_lfc.py](/ember/eval/drug_lfc.py#L290-L291)

## The Evaluation Driver: Fold Loop, Sweep, and Early Stopping

`run(cfg)` orchestrates everything per fold: build the split → materialize flat `(obs, gene)` arrays for each role → filter to usable cells (drug present in lookup; in `targets` mode, gene embedded in that line — dropped *test* cells are retained separately for imputation) → compute the per-gene train-mean baseline → run the hyperparameter sweep → evaluate. The per-gene train mean is computed **from training data only** using an `argsort` + `np.add.reduceat` grouped-sum so validation and test never inform the baseline; it serves double duty as both the delta-metric floor and the imputation value.

Sources: [run_drug.py](/ember/eval/run_drug.py#L150-L239), [run_drug.py](/ember/eval/run_drug.py#L214-L226)

The sweep is the Cartesian product of `lr × batch_size × weight_decay × dropout` — 8 combinations under the shipped configs. Each combination trains a freshly initialized `DrugGeneDeepSet` with MSE loss and **early stopping** on a configurable validation criterion: negative MSE (the default), mean per-group Pearson, or mean per-group delta-Pearson, each coded as "higher is better" with a tolerance-gated improvement check (`score > best + tol`) and patience-based termination. Only the best-scoring combination's weights (restored from a cloned CPU `state_dict`) survive to test inference.

```mermaid
flowchart TD
    START["run(cfg)"] --> ATLAS["LFCAtlas(atlas_path, allowlist)<br/>+ load embeddings + drug_lookup + split_spec"]
    ATLAS --> FOLD{"fold in<br/>folds_to_run"}
    FOLD -->|yes| SPLIT["split_obs_for_fold<br/>→ build_split_arrays"]
    SPLIT --> FILT["_filter_cells<br/>(kept / dropped-test)"]
    FILT --> GMEAN["per-gene TRAIN-mean gmean<br/>(train-only baseline)"]
    GMEAN --> SWEEP{"HP combo<br/>lr, bs, wd, dr"}
    SWEEP -->|each| TRAIN["_train: MSE + early stop<br/>on val_selection_criteria"]
    TRAIN --> INFER["_infer on test"]
    INFER --> BEST{"best val score<br/>so far?"}
    BEST -->|yes| KEEP["keep yp + HP"]
    BEST -->|no| SWEEP
    KEEP --> ASM["assemble full test set:<br/>model preds + imputed cells<br/>(coverage assert: count matches atlas)"]
    ASM --> METRICS["per_group_corr raw + delta<br/>compute_regression_metrics pooled"]
    METRICS --> ROWS["summary row + per-cell preds rows"]
    ROWS --> FOLD
    FOLD -->|no| OUT["{embed_name}_{mode}_summary.csv<br/>+ _preds.csv, + 'all' mean row"]
```

Sources: [run_drug.py](/ember/eval/run_drug.py#L100-L129), [run_drug.py](/ember/eval/run_drug.py#L184-L263), [run_drug.py](/ember/eval/run_drug.py#L89-L97)

A subtle fairness property: because all sweep combinations see the same validation data and the winner is chosen on the validation score, test cells are touched exactly once per fold by the selected model — there is no test-informed model selection at any stage.

Sources: [run_drug.py](/ember/eval/run_drug.py#L255-L263)

## Metrics: Why Raw Pearson Is Not Enough — The Delta Design

`per_group_corr` computes mean per-group Pearson and Spearman where a **group is one obs** — a `(cell_line, drug)` contrast — using only that drug's own observed cells. Groups with fewer than `min_n=5` cells, or with zero-variance truth or prediction (std < 1e-12), are skipped, and the function returns a `drop_stats` dictionary accounting for every excluded group (`n_too_few`, `n_constant_truth`, `n_constant_pred`, `n_exception`) so metric attrition is always auditable. `compute_regression_metrics` complements this with pooled Pearson, Spearman, MSE, and RMSE over all test cells.

Sources: [drug_lfc.py](/ember/eval/drug_lfc.py#L352-L398)

The headline metric is **`per_drug_pearson_delta`**, and understanding it is understanding the benchmark. Raw per-drug Pearson is inflated by the *average drug response*: genes that move under essentially any perturbation form a large shared component that any model — or even the per-gene train-mean itself — reproduces without drug-specific signal. The delta metric therefore subtracts the per-gene **train-mean** LFC from both truth and prediction vectors before correlating, isolating each drug's signal *above* the train-mean floor. Cells whose gene has no finite train mean are dropped from the delta computation, never imputed. A useful consequence: fully-imputed drugs predict the train-mean exactly, so their delta predictions are constant and are correctly auto-skipped as zero-variance groups.

| Metric | Aggregation | Baseline correction | Purpose |
|---|---|---|---|
| `per_drug_pearson` | Mean over held-out drugs, per-drug cells | None | Overall rank fidelity per drug |
| `per_drug_pearson_delta` | Mean over held-out drugs | Per-gene train-mean subtracted from truth *and* prediction | **Drug-specific** signal above the trivial floor |
| `per_drug_spearman(_delta)` | Mean per-drug Spearman | As above | Rank-based robustness |
| `pearson` / `spearman` / `rmse` | Pooled over all test cells | None | Global calibration summary |

Sources: [run_drug.py](/ember/eval/run_drug.py#L9-L18), [run_drug.py](/ember/eval/run_drug.py#L287-L298)

## Imputation and the Coverage Guarantee

`_filter_cells` keeps every cell whose drug is usable and whose gene has an embedding, but dropped **test** cells are not discarded — they are assembled back into the final prediction set with truth from the atlas and prediction set to the per-gene train mean (falling back to the global train mean when the gene was never observed in training, and never to zero), each tagged `source='imputed'` in the predictions CSV. Before scoring, an assertion enforces the coverage invariant: the assembled test set must contain **exactly one entry per observed atlas test cell** — the driver fails loudly rather than silently losing predictions. A `[coverage]` log line reports how many cells were imputed and how many held-out drugs were affected.

Sources: [run_drug.py](/ember/eval/run_drug.py#L205-L212), [run_drug.py](/ember/eval/run_drug.py#L265-L285)

## Benchmark Instantiations: LINCS vs Tahoe

Both benchmarks run the identical driver, model, sweep, and split logic — they differ only in atlas source, gene panel, cell lines, and embedding keying:

| Aspect | `lincs_unseen_drugs` | `tahoe_unseen_drugs` |
|---|---|---|
| Atlas | LINCS DESeq2 log2FC, **964 landmark genes** | Tahoe analogue DESeq2 log2FC, **1024 genes, 172 DrugBank drugs** |
| Cell lines (`ct_label`) | a375=ACH-000219, a549=ACH-000681, ht29=ACH-000552, mcf7=ACH-000019 | a172=CVCL_0131, sw480=CVCL_0546, ncih460=CVCL_0459, bt474=CVCL_0179 |
| Embedding pickle key | DepMap ACH id per line | Cellosaurus CVCL id per line |
| `padj` handling | Not exposed (default off) | `use_padj` opt-in flag |
| Default `drug_proj_layers` | 1 (Linear, morgan mode) | 2 (MLP 2048→64→64, morgan mode) |
| Defaults shared | `drug_repr_mode: targets`, `use_moa: true`, `moa_embed_dim: 8`, `max_targets: 25`, `hidden_dim: 64`, `n_layers: 2`, sweep lr {1e-3, 1e-4} × bs 512 × wd {0, 0.01} × dropout {0, 0.1}, `patience: 8` | identical |

Sources: [lincs_unseen_drugs.yaml](/configs/eval/lincs_unseen_drugs.yaml#L1-L62), [tahoe_unseen_drugs.yaml](/configs/eval/tahoe_unseen_drugs.yaml#L1-L62)

Key configuration knobs (identical schema in both configs):

| Knob | Default | Effect |
|---|---|---|
| `drug_repr_mode` | `targets` | `targets` (DeepSet over embeddings) vs `morgan` (fingerprint baseline) |
| `use_moa` / `moa_embed_dim` | `true` / `8` | Concatenate learned MoA embedding to each target token |
| `max_targets` | `25` | Padding width of the target tensor; extra targets truncated |
| `val_selection_criteria` | `mse` | `mse` \| `pearson_per_group` \| `pearson_per_group_delta` |
| `folds` (CLI `+folds=[1]`) | all 10 | Run a subset of folds for quick iteration |
| `optimizer` | `adam` | `adam` or `adamw` (weight decay applied) |
| `seed` / `patience` / `tol` | 42 / 8 / 1e-4 | Determinism base seed; early-stopping patience and improvement tolerance |

Sources: [lincs_unseen_drugs.yaml](/configs/eval/lincs_unseen_drugs.yaml#L41-L62), [run_drug.py](/ember/eval/run_drug.py#L184-L197)

## Running the Benchmark and the Output Contract

Invocation is a single Hydra command per cell line; `folds` subset selection enables smoke-testing before the full 10-fold run:

```bash
python evaluate.py --config-name lincs_unseen_drugs cell_line=a549 embed_name=ember_base_lincs
python evaluate.py --config-name tahoe_unseen_drugs cell_line=sw480 embed_path=/abs/path/to/embeds.pkl +folds=[1]
```

Outputs land in `output_dir` as `{embed_name}{name_suffix}_{mode}_summary.csv` — one row per fold plus an `all` row holding fold means — and `{embed_name}{name_suffix}_{mode}_preds.csv`, a per-cell table of `fold, cell_line, broad_id, gene, y_true, y_pred, source` where `source` distinguishes `model` from `imputed` predictions. The summary columns include both raw and delta per-drug metrics, per-drug group counts (`n_drugs`, `n_drugs_delta`), pooled metrics, `n_imputed`, and the winning sweep hyperparameters per fold.

Sources: [run_drug.py](/ember/eval/run_drug.py#L22-L25), [run_drug.py](/ember/eval/run_drug.py#L299-L329)

The synthetic smoke test in `tests/test_eval_drug.py` exercises the full contract end-to-end in a temp directory: a 40-gene/30-drug atlas with ~10% injected NaNs, one drug (`D29`) whose targets are entirely missing from the embedding, and one gene (`G39`) lacking an embedding. It asserts the driver exits cleanly, no NaN leaks into `y_true`/`y_pred`, imputed rows carry `source='imputed'` and cover exactly the D29/G39 cells, and the total prediction count equals the atlas's observed test cells — a executable specification of the coverage and imputation invariants described above.

Sources: [test_eval_drug.py](/tests/test_eval_drug.py#L1-L74)

## Continuing the Evaluation Framework Tour

This page is the drug-facing branch of the Evaluation Framework. To understand how the sibling probe family works over the same embeddings, continue with [Gene-Pair MLP Probes](13-gene-pair-mlp-probes); for the split-design principles shared across all six benchmarks, see [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits). If you plan to evaluate your own model's embeddings, the pickle keying rules detailed here are formalized in [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models), and the residual-based metrics of the final benchmark family are covered in [Genetic Interaction Residual Metrics](15-genetic-interaction-residual-metrics).