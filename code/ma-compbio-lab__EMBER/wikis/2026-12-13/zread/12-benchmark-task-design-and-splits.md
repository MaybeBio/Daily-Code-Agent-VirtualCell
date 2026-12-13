

Ember ships with six frozen-embedding benchmarks that probe whether a gene-embedding model captures perturbation biology, genetic interactions, and drug mechanisms. This page explains how those benchmarks are **designed**: what is held out in each task, how the split artifacts are encoded, and which invariants the evaluation loop guarantees so that different models are always scored on identical test sets. Model-side details of the probes themselves are deliberately out of scope here — see [Gene-Pair MLP Probes](13-gene-pair-mlp-probes), [Drug Response DeepSet Regression](14-drug-response-deepset-regression), and [Genetic Interaction Residual Metrics](15-genetic-interaction-residual-metrics).

Sources: [README.md](tasks/lincs-unseen-drugs/README.md#L1-L6), [evaluate.py](evaluate.py#L1-L12)

## One Entry Point, Two Evaluation Drivers

All six benchmarks are launched through a single Hydra entry point, `evaluate.py`. The only architectural switch is the `evaluator` key in each config: `pairs` dispatches to `ember.eval.run_pairs` (the gene-pair probe used by the three perturbation-response tasks and the genetic-interaction task), while `drug` dispatches to `ember.eval.run_drug` (the unseen-drug log2FC regression used by the LINCS and Tahoe tasks). Everything else — dataset paths, label columns, model hyperparameters, and the sweep — is ordinary Hydra configuration under `configs/eval/`.

```mermaid
graph TD
    A["evaluate.py<br/>(single Hydra entry point)"] --> B{"config: evaluator"}
    B -->|"pairs"| C["ember.eval.run_pairs<br/>gene-pair probe"]
    B -->|"drug"| D["ember.eval.run_drug<br/>unseen-drug regression"]
    C --> E["pert-response-unseen-pert"]
    C --> F["pert-response-cross-cellline"]
    C --> G["pert-response-cross-cellline-unseen-pert"]
    C --> H["genetic-interaction"]
    D --> I["lincs-unseen-drugs"]
    D --> J["tahoe-unseen-drugs"]
```

Sources: [evaluate.py](evaluate.py#L20-L44), [run_pairs.py](ember/eval/run_pairs.py#L10), [run_drug.py](ember/eval/run_drug.py#L20)

## The Benchmark Taxonomy: What Is Held Out

Each benchmark is defined by its **holdout unit** — the thing the model must generalize to that is never seen in training. The three perturbation-response tasks hold out CRISPRi perturbations along an escalating leakage ladder (within-line unseen, cross-line transfer, cross-line + globally unseen); the genetic-interaction task holds out *library* genes of a CRISPR double-knockout pair; the two drug tasks hold out drugs, grouped so that a held-out drug's target set never leaks into training. This is the core design principle of the suite: a model cannot score well by memorizing a perturbation, a gene pair, or a mechanism — it must generalize along the axis the fold removes.

| Benchmark | Data unit & label | Holdout unit | Split artifact | Driver | Task type | Val criterion |
|---|---|---|---|---|---|---|
| pert-response-unseen-pert | (pert, gene) → binary DE label | Perturbations within one cell line | `split_1…10` columns in `<cell_line>.csv` | pairs | classification | AUROC |
| pert-response-cross-cellline | (pert, gene) → binary DE label | Target line's perturbations; other lines stay in train | `split_1…10` columns (all 4 lines in one CSV) | pairs | classification | AUROC |
| pert-response-cross-cellline-unseen-pert | (pert, gene) → binary DE label | Target line's perturbations, *also removed from every other line* (`exclude`) | `split_1…10` columns with `exclude` values | pairs | classification | AUROC |
| genetic-interaction | (library, query) → signed qGI | Library genes (query may be seen) | `split_1…10` columns in `gi_dataset.csv` | pairs | regression | residual AUPRC (any arm) |
| lincs-unseen-drugs | (drug, gene) → DESeq2 log2FC | Drugs grouped by exact target set | `<cell_line>_split.json` | drug | regression | val MSE |
| tahoe-unseen-drugs | (drug, gene) → DESeq2 log2FC | Drugs grouped by exact target set (Tahoe-100M) | `<cell_line>_split.json` | drug | regression | val MSE |

Sources: [pert_response_unseen_pert.yaml](configs/eval/pert_response_unseen_pert.yaml#L3-L11), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L3-L10), [lincs_unseen_drugs.yaml](configs/eval/lincs_unseen_drugs.yaml#L3-L17), [README.md](tasks/tahoe-unseen-drugs/README.md#L1-L5)

## Split Format 1: `split_N` Fold Columns (Pair Tasks)

The four pair-based tasks encode their folds directly as **columns** in the task CSVs: `split_1` through `split_10`, one deterministic 10-fold scheme, where each row carries the value `train`, `val`, `test`, or anything else. Any value other than the three canonical ones — most notably `exclude` — simply drops the row for that fold, which is how the strictest perturbation task removes held-out perturbations from every cell line. The driver discovers fold columns by prefix (`split_` or `fold`), optionally caps them with `max_folds`, and then slices the dataframe per fold; no splitting is ever done at runtime, so fold k means exactly the same rows for every embedding being compared.

```mermaid
flowchart TD
    A["Load task CSV<br/>(rows = gene pairs + label)"] --> B["Detect split_N / foldN columns"]
    B --> C{"max_folds set?"}
    C -->|yes| D["Sort by fold number,<br/>keep first N"]
    C -->|no| E["Keep all 10 folds"]
    D --> F["Per fold:<br/>filter df by column value"]
    E --> F
    F --> G["train / val / test rows"]
    F --> H["any other value (e.g. exclude)<br/>→ dropped for this fold"]
    G --> I["Train MLP with sweep,<br/>early-stop on val criterion"]
    I --> J["Score test set,<br/>append fold metrics"]
```

Sources: [run_pairs.py](ember/eval/run_pairs.py#L3-L8), [run_pairs.py](ember/eval/run_pairs.py#L106-L116), [pert_response_unseen_pert.yaml](configs/eval/pert_response_unseen_pert.yaml#L8-L11)

### The Three Perturbation-Response Variants

The three perturbation tasks share one dataset schema — columns `pert, gene, cell_line, lfc, padj, label, neg_type, split_1 … split_10`, where `label` is 1 when the readout gene is differentially expressed under the perturbation — over four CRISPRi cell lines (HepG2, Jurkat, K562, RPE1). What differs is purely the **split semantics**, forming a deliberate difficulty ladder from easiest to strictest.

| Variant | What val/test contain | What train contains | Question answered |
|---|---|---|---|
| unseen-pert | Held-out perts of the target line | All other perts of the same line | Can the model generalize to perturbations it has never seen, in the same line's context? |
| cross-cellline | Held-out perts of the target line only | The other three lines *including those same perts* | Can a response seen in other cell lines transfer to the target line? |
| cross-cellline-unseen-pert | Held-out perts of the target line | Other three lines, *minus the held-out perts* (marked `exclude`) | Strictest: can the model handle a pert unseen in **any** line, cross-line? |

Sources: [README.md](tasks/pert-response-unseen-pert/README.md#L1-L6), [README.md](tasks/pert-response-cross-cellline/README.md#L1-L4), [pert_response_cross_cellline.yaml](configs/eval/pert_response_cross_cellline.yaml#L9-L14), [pert_response_cross_cellline_unseen_pert.yaml](configs/eval/pert_response_cross_cellline_unseen_pert.yaml#L9-L14)

The genetic-interaction task uses the same column mechanism but holds out **library genes** instead of perturbations: every library gene lands in exactly one of train/val/test per fold, so each test pair involves a library gene the model never saw, while the query gene may have been seen. The target is the signed quantitative interaction score `qGI` (negative = synthetic lethal, positive = buffering), and model selection uses a main-effect-corrected validation residual AUPRC rather than raw loss — the metric machinery is documented in [Genetic Interaction Residual Metrics](15-genetic-interaction-residual-metrics).

Sources: [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L3-L10), [README.md](tasks/genetic-interaction/README.md#L1-L6)

## Split Format 2: Target-Aware Drug Fold JSONs

The two drug benchmarks use a different artifact: one `<cell_line>_split.json` per cell line, checked into the repo. Instead of per-row columns, folds enumerate **drugs**: each `fold_k` lists `val_perts` and `test_perts` by drug id, and training is defined implicitly as every other drug of the line. The critical field is `split_strategy: exact_target_set_group` — drugs sharing an exact target set are kept in the same fold. Because the evaluation's drug representation is built from target-gene embeddings, ordinary random drug folds would let a held-out drug's mechanism leak in through its targets; target-set grouping closes that channel, so a held-out drug's target set never appears in training.

| Field | Meaning | Example (A549) |
|---|---|---|
| `ct_label` | Atlas & embedding key for the held-out line | `ACH-000681` (DepMap id) |
| `ct_slug` / `cell_name` | CLI name / readable name | `a549` / `A549` |
| `core_training_cts` | Lines forming the training pool | `{A549: ACH-000681}` (the same line) |
| `exclude_unseen_from_train` | Whether held-out perts are stripped from other core lines | `false` (within-line task) |
| `n_folds` / `seed` | Fold count / split seed | `10` / `42` |
| `split_strategy` | Grouping rule | `exact_target_set_group` |
| `fold_k` | `val_perts` + `test_perts` drug-id lists | ~38 + ~38 BRD ids per fold |

Sources: [README.md](tasks/lincs-unseen-drugs/README.md#L35-L46), [a549_split.json](tasks/lincs-unseen-drugs/a549_split.json#L1-L16), [lincs_unseen_drugs.yaml](configs/eval/lincs_unseen_drugs.yaml#L3-L7)

At runtime, `split_obs_for_fold` translates the JSON into atlas observation indices: obs rows of the held-out line whose drug id is in `val_perts`/`test_perts` become val/test, and its remaining drugs become the within-line training pool (this is why `core_training_cts` maps the line to itself and why `exclude_unseen_from_train` is false — the `exclude` branch only matters when other core lines exist, which is reserved for cross-line variants of the driver). The same loader, model, and sweep are reused verbatim for the Tahoe-100M variant, which swaps in 172 DrugBank drugs × 1024 genes × 4 cell lines, with keys being Cellosaurus `CVCL_…` ids instead of DepMap `ACH-…` ids.

Sources: [drug_lfc.py](ember/eval/drug_lfc.py#L122-L151), [README.md](tasks/tahoe-unseen-drugs/README.md#L2-L5), [README.md](tasks/tahoe-unseen-drugs/README.md#L32-L42)

## Data Contracts Behind the Splits

Both drug tasks share a fixed file contract inside their `tasks/<name>/` directories. The atlas (`atlas.h5ad`, downloaded, not in git) is a dense matrix of DESeq2 log2FC contrasts — 1088 (cell line × drug) contrasts × 964 landmark genes for LINCS, 688 × 1024 for Tahoe — restricted at load time to the `genes_eval.txt` allowlist in original `var` order. `drug_lookup.csv` supplies per-drug `targets` and `moa_classes` as `|`-joined, aligned lists (MoA ∈ {inhibitory, activating, other}), and is also where unusable drugs are detected: a drug is dropped if it has no targets, no target with an embedding, or more than half its targets lacking embeddings.

The split design is inseparable from the **missing-value policy**. A NaN in the atlas means the contrast was untested or filtered by DESeq2 — genuinely missing, never zero — and nothing in the evaluation pipeline ever zero-fills or mean-fills it: the validity index excludes NaN cells from train, val, and test alike. Tahoe's `layers['padj']` is ignored by default (`use_padj: false`) and must be opted into on the CLI, so adding a padj layer to an atlas can never silently change the valid-gene set.

Sources: [README.md](tasks/lincs-unseen-drugs/README.md#L12-L33), [README.md](tasks/tahoe-unseen-drugs/README.md#L13-L30), [drug_lfc.py](ember/eval/drug_lfc.py#L18-L28), [drug_lfc.py](ember/eval/drug_lfc.py#L158-L175)

## Missing-Embedding Scoring: Fixed Test Sets for Fair Comparison

A recurring pitfall in embedding benchmarks is that models covering different vocabularies are silently evaluated on different test sets. Ember's splits are designed to prevent that. In the pair tasks, test pairs whose pert or gene has no embedding are *kept* and scored at the training base rate — the train positive rate for classification, the train-mean qGI for regression — so every embedding is evaluated on the identical test set, and missing-vocabulary degradation shows up as scores instead of silently disappearing rows. In the drug tasks, test cells the embedding cannot cover are reported with the per-gene train-mean LFC and flagged `source='imputed'` in the predictions file, and the delta metric drops cells whose gene has no finite train mean rather than imputing them (a constant imputed block shared by truth and prediction would manufacture correlation).

> [!TIP]
> When comparing models on pert-response tasks, check the `n_present + n_missing` test counts in the logs rather than AUROC alone: a model with broader gene coverage earns its base-rate-scored cells honestly, while the identical test-set guarantee means the comparison is apples-to-apples regardless of coverage.

Sources: [run_pairs.py](ember/eval/run_pairs.py#L7-L8), [run_pairs.py](ember/eval/run_pairs.py#L143-L152), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L20-L21), [run_drug.py](ember/eval/run_drug.py#L12-L17), [drug_lfc.py](ember/eval/drug_lfc.py#L20-L28)

## Determinism, Fold Control, and Resumability

Every benchmark is deterministic by construction: a single fixed seed (42 in all configs, and in the split JSONs) seeds Python, NumPy, and Torch at driver start; folds are precomputed artifacts, not runtime randomness; and MLP training uses deterministic cuDNN settings. For cheap experiments you can subsample folds without touching the artifacts — `max_folds=2` runs the first two `split_N` columns of a pair task, while the drug driver accepts `+folds=[1]` to restrict its JSON-driven folds to a subset. Wrapper scripts make full sweeps resumable: `scripts/run_pert_response.sh` skips any (task, cell line, embedding) run whose summary CSV already contains the final fold (`split_10`), and the LINCS/Tahoe runners are likewise resumable across all four cell lines.

Sources: [run_pairs.py](ember/eval/run_pairs.py#L1-L8), [run_pairs.py](ember/eval/run_pairs.py#L110-L116), [pairs.py](ember/eval/pairs.py#L33-L42), [lincs_unseen_drugs.yaml](configs/eval/lincs_unseen_drugs.yaml#L56-L57), [run_pert_response.sh](scripts/run_pert_response.sh#L11-L13)

## Cell-Line Key Registry: The Split-to-Embedding Handshake

Each task's split artifact defines the **key** by which the embedding pickle must be indexed, and this is the contract most likely to bite during integration. Pair tasks use nested pickles `{cell_line: {gene: vector}}` indexed by each row's `cell_line` column value; drug tasks use the split JSON's `ct_label`. A model whose pickle keys don't match the registry below will fail the lookup (or, worse, only partially cover the test set — visible in the missing-gene logs).

| Task family | Pickle shape | Cell-line key source | Keys |
|---|---|---|---|
| pert-response-* | nested `{cell_line: {gene: vec}}` | `cell_line` column of task CSV | `HepG2`, `Jurkat`, `K562`, `RPE1` |
| genetic-interaction | nested, indexed by `cell_line` column | task CSV | `HAP1` |
| lincs-unseen-drugs | nested keyed by `ct_label` | `<cell_line>_split.json` | `ACH-000219` (A375), `ACH-000681` (A549), `ACH-000552` (HT-29), `ACH-000019` (MCF7) |
| tahoe-unseen-drugs | nested keyed by `ct_label` | `<cell_line>_split.json` | `CVCL_0131` (A172), `CVCL_0546` (SW480), `CVCL_0459` (NCI-H460), `CVCL_0179` (BT-474) |

> [!TIP]
> Flat `{gene: vector}` pickles are also accepted by both drivers (the same embedding is used for every line), which is handy for cell-line-agnostic baselines — but note that per-line contextual embeddings built from each line's own control cells are what the reference Ember pickle provides, and that the control-cell recipe differs per task family (sci-Plex/GSE vehicle controls for LINCS lines, DMSO plate-12 controls for Tahoe).

Sources: [run_pert_response.sh](scripts/run_pert_response.sh#L3-L6), [genetic_interaction.yaml](configs/eval/genetic_interaction.yaml#L6), [lincs_unseen_drugs.yaml](configs/eval/lincs_unseen_drugs.yaml#L9-L12), [README.md](tasks/lincs-unseen-drugs/README.md#L48-L53), [README.md](tasks/tahoe-unseen-drugs/README.md#L36-L47)

## Running a Benchmark and Reading the Outputs

Each task README pairs a single-line `evaluate.py` invocation (override `cell_line` and `embed_name`) with a resumable wrapper script that sweeps all cell lines. Outputs are deterministic two-file bundles per run: pair tasks write `{output_dir}/{embed_name}{name_suffix}_mlp_{summary,preds}.csv` (one metrics row per fold and cell line, plus per-test-pair predictions), and drug tasks write `{name}_targets_{summary,preds}.csv` with a `fold='all'` mean row. Headline metrics: AUROC/AUPRC for perturbation classification, Pearson/Spearman on qGI for genetic interaction, and for the drug tasks `per_drug_pearson_delta` — the per-drug Pearson after subtracting the per-gene train-mean LFC floor, so the number reflects drug-specific signal rather than the average response any model can reproduce.

```bash
# Pair tasks (three pert-response variants; genetic interaction)
python evaluate.py --config-name pert_response_unseen_pert cell_line=k562 embed_name=<pkl stem>
scripts/run_pert_response.sh <embed_name>                  # 3 tasks x 4 cell lines
python evaluate.py --config-name genetic_interaction embed_name=<pkl stem>

# Drug tasks (LINCS and Tahoe)
python evaluate.py --config-name lincs_unseen_drugs cell_line=a549 embed_name=<name>
./scripts/run_lincs_unseen_drugs.sh <name>                 # all 4 lines, resumable
python evaluate.py --config-name tahoe_unseen_drugs cell_line=sw480 embed_name=<name>
```

Sources: [run_pairs.py](ember/eval/run_pairs.py#L20-L22), [README.md](tasks/lincs-unseen-drugs/README.md#L63-L67), [README.md](tasks/lincs-unseen-drugs/README.md#L3-L6), [README.md](tasks/tahoe-unseen-drugs/README.md#L3-L9), [run_drug.py](ember/eval/run_drug.py#L9-L18)

## Where to Go Next

With the task surfaces and split contracts covered, the natural reading order is: [Gene-Pair MLP Probes](13-gene-pair-mlp-probes) for the per-fold training and sweep mechanics shared by the pair tasks, [Drug Response DeepSet Regression](14-drug-response-deepset-regression) for how `drug_lookup.csv` targets become DeepSet drug representations, [Genetic Interaction Residual Metrics](15-genetic-interaction-residual-metrics) for the residual-AUPRC selection criterion, and [Embedding Pickle Contract for Custom Models](16-embedding-pickle-contract-for-custom-models) if you are bringing your own model's embeddings to these benchmarks.