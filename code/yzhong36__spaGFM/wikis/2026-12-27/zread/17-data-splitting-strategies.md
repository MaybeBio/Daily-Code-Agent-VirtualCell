

Every downstream claim in spaGFM — whether a fine-tuned checkpoint or a zero-shot embedding generalizes — rests on how cells of a spatial transcriptomics graph are partitioned into train, validation, and test sets. This page explains the two split families implemented in the repository: **random node-ratio splits** for low-label-regime probing, and **spatially coherent held-out region splits** (`fov_group`) that prevent information leakage along random walks. It covers where splits are generated, how boolean masks flow through filtering and probing, how repeated splits are aggregated statistically, and how the fine-tuning CLI consumes file-based `train.pt`/`val.pt` splits.

Sources: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L1-L97), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L100-L117)

## The Split Contract: Masks, Not Graph Surgery

A split in spaGFM is not a set of extracted subgraphs — it is a plain dictionary of three boolean tensors: `{'train': mask, 'val': mask, 'test': mask}`, each of shape `[num_nodes]`. The `idx2mask` helper (data_split.py#L44-L47) converts an index tensor into such a mask by scattering ones into a zero-initialized boolean vector. This design means the *same full graph object* is always used for forward passes; only node selection changes per split, which keeps embedding computation cheap and allows one set of embeddings to be scored against many different splits.

Sources: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L29-L47), [online_eval.py](spaGFM/stRoamer/utils/online_eval.py#L204-L208)

The single entry point is `get_split(graph, setting, **fov_group_kwargs)` (data_split.py#L7-L42). It dispatches on the `setting` string: the value `'fov_group'` routes to spatial splitting and requires the graph to carry `fov`, `pos`, and `edge_index` attributes (raising an `AttributeError` listing any missing ones); every other recognized value routes to ratio-based random splitting; anything unrecognized raises `ValueError("Split setting error!")`. Because masks are plain tensors, the dispatcher only needs `graph.num_nodes` for the random path — it even accepts a lightweight `SimpleNamespace(num_nodes=...)` stand-in when labels have been pre-filtered.

Sources: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L7-L27), [online_eval.py](spaGFM/stRoamer/utils/online_eval.py#L201-L203)

## Ratio-Based Random Splits: Four Low-Label Settings

The random path uses `torch.randperm(num_nodes)` to shuffle node indices and slices them sequentially into train, validation, and test segments. spaGFM defines four named settings targeting the label-scarce regime typical of spatial omics — even the most generous setting keeps only 80% of cells for training:

| Setting | Train | Val | Test | Typical use |
|---|---|---|---|---|
| `low` | 10% | 10% | 80% | Few-shot benchmarking (default for `--eval_split`) |
| `median` | 50% | 25% | 25% | Moderate label availability |
| `high` | 60% | 20% | 20% | Abundant annotations |
| `very_high` | 80% | 10% | 10% | Label-rich tissues |

Sources: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L14-L34), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L106)

Two properties of this scheme deserve attention for intermediate developers. First, the test set is always the remainder, so its share varies dramatically across settings (80% under `low` versus 10% under `very_high`) — this is intentional, since the point is to measure how the model degrades as supervision shrinks. Second, there is no stratification: class proportions in each segment are left to sampling chance, which is why the pipeline layers a separate low-abundance label filter on top (covered below) rather than stratifying inside the splitter.

Sources: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L14-L27), [eval_filter.py](spaGFM/stRoamer/utils/eval_filter.py#L35-L43)

## `fov_group_split`: Spatially Coherent Held-Out Regions

Random splits are optimistic for spatial data: a test cell sitting between two training cells is trivially interpolated. `fov_group_split` (data_split.py#L50-L96) instead holds out *whole neighborhoods*. The algorithm works in four stages: (1) compute the centroid of every field of view (FOV) from its member cells' coordinates; (2) cluster FOV centroids into `n_regions` contiguous regions with k-means (`n_init=10`, seeded); (3) shuffle regions and assign roughly one third to test and one sixth (at least one region) to validation; (4) drop a buffer zone around the test regions.

Sources: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L50-L82)

The buffer is the scientifically load-bearing step. Using `scipy.sparse.csgraph.dijkstra` with `unweighted=True`, `min_only=True`, and `limit=buffer_hops` (default 48), the splitter computes the graph-hop distance from every cell to its nearest test cell, then removes all non-test cells within 48 hops *from both train and validation masks*. These buffer cells belong to no mask — a no-man's-land whose only purpose is leakage prevention. The docstring records the quantitative rationale: with default 128 random walks per cell, 99% of cells at walk length 64 reach a cell within 24 hops, and 48 = 2 × 24; this guarantees that no training walk and no test walk ever visit the same cell, for *every* walk length up to 64, so all walk lengths are scored on identical cell populations.

Sources: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L50-L63), [data_split.py](spaGFM/stRoamer/utils/data_split.py#L83-L96)

```mermaid
flowchart LR
    A["fov, pos, edge_index"] --> B["KMeans on FOV centroids<br/>(n_regions=4, seeded)"]
    B --> C["Permute regions<br/>n_test = max(1, round(N/3))<br/>n_val = max(1, round(N/6))"]
    C --> D["4 regions → 1 test / 1 val / 2 train"]
    D --> E["Dijkstra hops from any test cell<br/>limit=buffer_hops (48)"]
    E --> F["near_test = within 48 hops, not test"]
    F --> G["train = ~test & ~val & ~near_test<br/>val = val & ~near_test"]
    G --> H{"train.any() and val.any()?"}
    H -- no --> I["ValueError: reduce regions<br/>or shrink buffer"]
    H -- yes --> J["{'train','val','test'} masks"]
```

Failure handling is explicit: if the buffer consumes every remaining training or validation cell, the function raises a `ValueError` that tells you exactly which knob to turn (`n_regions` or `buffer_hops`). Also note the seeding asymmetry — if `seed=None`, the layout seed is drawn from the torch RNG (`torch.randint(0, 2**31 - 1)`), so repeated calls produce different region layouts, which is precisely what the repeat-based aggregation machinery exploits.

Sources: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L75-L96)

## Random vs. Spatial Splits: Pros and Cons

| Dimension | Random ratio splits (`low`/`median`/`high`/`very_high`) | `fov_group` spatial split |
|---|---|---|
| **Leakage risk** | High — spatially adjacent cells can straddle train/test | Low — buffer removes all walk-reachable neighbors of test cells |
| **Difficulty** | Easier; metrics inflated by spatial autocorrelation | Harder; measures true spatial generalization |
| **Prerequisites** | Only `graph.num_nodes` | Requires `fov`, `pos`, `edge_index` attributes |
| **Determinism** | Deterministic given seed via caller | Layout seed from torch RNG unless `seed` passed |
| **Label filtering** | Split drawn directly on filtered cells | Regions drawn on whole graph, masks then intersected with filter |
| **Score variance** | Low within a seed | Higher — region layout dominates; mitigated by repeating |
| **Cost** | Negligible | Dijkstra over cell graph + k-means on FOV centroids |

Sources: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L7-L27), [data_split.py](spaGFM/stRoamer/utils/data_split.py#L50-L96), [online_eval.py](spaGFM/stRoamer/utils/online_eval.py#L184-L203)

## Split Consumption Architecture

Splits are generated in exactly one module and consumed in two distinct pipelines. In the **pretraining/evaluation** path, `get_args.py` exposes the knobs (`--eval_split`, `--eval_split_repeat`, `--eval_split_n_regions`, `--eval_split_buffer_hops`, `--eval_seed`), `online_eval.py` builds splits once per run, and the probes score embeddings against them every `eval_every_steps` training steps. In the **fine-tuning** path, the CLI never calls `get_split` at all — it consumes pre-existing `train.pt`/`val.pt` graph files.

Sources: [get_args.py](spaGFM/stRoamer/utils/get_args.py#L100-L117), [online_eval.py](spaGFM/stRoamer/utils/online_eval.py#L11-L14), [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L19-L50)

```mermaid
flowchart TB
    subgraph PretrainEval["Pretraining online evaluation"]
        A["get_args.py<br/>--eval_split low / fov_group<br/>--eval_split_repeat 10, --eval_seed 2025"] --> B["online_eval.build_online_eval_state<br/>loads eval graph + labels"]
        B --> C["build_eval_splits<br/>saves CPU RNG state → manual_seed(eval_seed)<br/>[get_split(...) × split_repeat]"]
        C --> D["eval_filter.prepare_filtered_labels<br/>+ filter_split_labels (per split)"]
        D --> E["Every eval_every_steps:<br/>embed nodes → linear_probe_node / knn_node"]
        E --> F["_summarize_metric_results<br/>mean ± std over splits"]
    end
    subgraph FineTune["Fine-tuning"]
        G["train_file_fold/<br/>train.pt + val.pt"] --> H["CLI_run_train_ft.main<br/>load_graph → prepare_graph_targets"]
        H --> I["run_ft<br/>get_patterns(train_graph), get_patterns(val_graph)"]
        I --> J["train_ft<br/>WeightedRandomSampler over nodes<br/>val loop drives best-model selection"]
    end
    D -.->|same mask contract| J
```

Sources: [get_args.py](spaGFM/stRoamer/utils/get_args.py#L100-L117), [online_eval.py](spaGFM/stRoamer/utils/online_eval.py#L103-L110), [online_eval.py](spaGFM/stRoamer/utils/online_eval.py#L237-L340), [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L209-L235), [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L80-L110)

## Repeated Splits and Statistical Aggregation

A single random split is a noisy estimator, so `build_eval_splits` (online_eval.py#L103-L110) draws `split_repeat` independent splits (default 10) inside a carefully scoped RNG guard: the CPU torch RNG state is saved before the loop, `torch.manual_seed(eval_seed)` is applied, and the original state is restored in a `finally` block. This means evaluation splits are reproducible *without perturbing the training RNG stream* — a subtle but important property in a pipeline that also samples random walks during training. The analogous guard in `build_eval_patterns` covers the walk sampler separately.

Sources: [online_eval.py](spaGFM/stRoamer/utils/online_eval.py#L88-L110)

Downstream, each probe (linear probe and k-NN) is trained on the union of the ten train masks' probe splits and scored on each split's val and test masks; `_summarize_metric_results` then collapses the arrays with `np.mean`/`np.std` into the final `val`, `val_std`, `test`, `test_std` report. When multiple metrics are requested, the summary nests per-metric dictionaries under the same structure. The train score fields are hardcoded to `0` — training-set fit is deliberately not reported, since the question being answered is generalization, not memorization.

Sources: [model_downstream.py](spaGFM/stRoamer/utils/model_downstream.py#L65-L92), [online_eval.py](spaGFM/stRoamer/utils/online_eval.py#L324-L340)

## Interaction with Low-Abundance Label Filtering

Classification evaluation discards rare labels before splitting logic runs: `prepare_filtered_labels` (eval_filter.py#L12-L85) removes a label only when it is *both* below `min_label_ratio` (default 0.01 of instances) *and* below `min_label_count` (default 100 instances), then filters instances to the surviving labels. Guards raise `ValueError` if filtering eliminates every instance or leaves fewer than two labels — a terminal condition you must resolve by loosening the thresholds.

Sources: [eval_filter.py](spaGFM/stRoamer/utils/eval_filter.py#L12-L85), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L112-L113)

The ordering differs per split family, and this is the subtle part. For random splits, filtering happens *first* and the split is drawn over the already-filtered cell set (via a `SimpleNamespace(num_nodes=...)`). For `fov_group`, regions are drawn on the *whole* graph first so spatial contiguity is computed on true coordinates; the resulting masks are then intersected with the filter (`mask[keep_mask]`), and `filter_split_labels` re-applies the low-abundance rule *per split* — necessary because a label present across the whole tissue may be absent from held-out regions, and it must then be excluded from that split's class space too.

Sources: [online_eval.py](spaGFM/stRoamer/utils/online_eval.py#L172-L208), [eval_filter.py](spaGFM/stRoamer/utils/eval_filter.py#L117-L136)

> [!TIP]
> Remember that `fov_group` buffer cells appear in *no* mask. Any code that assumes `train ∪ val ∪ test = all nodes` will silently overcount the population — compute denominators from the masks themselves, never from `num_nodes`.

## Fine-Tuning: File-Based Train/Val Convention

The fine-tuning CLI decouples splitting from training entirely: you place `train.pt` and `val.pt` graphs (full PyG graph objects produced by the data build pipeline) in a folder and pass that folder as `train_file_fold`. Defaults are `--train-file-name train.pt` and `--val-file-name val.pt`, with `--train-graph`/`--val-graph` as explicit path overrides. Passing `--no-validation` switches to train-only mode: the missing-val `FileNotFoundError` is suppressed and the weighted validation loop plus `best_model.pt` selection are skipped.

Sources: [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L19-L71), [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L209-L235)

Inside `run_ft`, the validation graph is treated as a first-class citizen: `get_patterns` samples random-walk patterns for it independently of the training graph (run_train_ft.py#L84-L88), and `train_ft` dispatches to `_train_ft_weighted_validation` whenever both `val_graph` and `val_patterns` are present (train_ft.py#L160-L172). Model selection uses `_is_better_metric`, which compares against the best-so-far score with direction awareness — lower-is-better for regression metrics (MSE), higher-is-better for classification (macro-F1).

Sources: [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L18-L23), [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L36-L110), [train_ft.py](spaGFM/stRoamer/training/train_ft.py#L148-L172)

The node loader on both sides of the train/val boundary is class-balanced. `class_weights` assigns each labeled cell a sampling weight of inverse label frequency (`1/count`), and cells not marked by the `is_assigned` attribute receive weight `0.0` — they can never be sampled. The `WeightedRandomSampler` draws `num_samples = len(y)` per epoch with replacement, so every "epoch" sees an expected epoch-worth of samples but with uniform effective class exposure despite skewed tissue composition.

Sources: [train_ft.py](spaGFM/stRoamer/training/train_ft.py#L21-L59)

| Knob | Default | Effect on splitting behavior |
|---|---|---|
| `--eval-split` | `low` | Random 10/10/80; or `fov_group` for spatial regions |
| `--eval-split-repeat` | 10 | Number of independent splits aggregated into mean ± std |
| `--eval-split-n-regions` | 4 | FOV clusters; 4 regions → 1 test / 1 val / 2 train |
| `--eval-split-buffer-hops` | 48 | Leakage buffer; set ≥ 2× your max walk length |
| `--eval-seed` | 2025 | Seed for both split draws and eval-pattern sampling |
| `--min-label-ratio` / `--min-label-count` | 0.01 / 100 | Remove labels below both thresholds before probing |
| `--train-file-name` / `--val-file-name` (FT CLI) | `train.pt` / `val.pt` | File-based split consumed directly as graphs |
| `--no-validation` (FT CLI) | off | Skip val graph; train-only mode without best-model selection |

Sources: [get_args.py](spaGFM/stRoamer/utils/get_args.py#L100-L117), [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L41-L65)

> [!TIP]
> When benchmarking with `fov_group`, keep `--eval-split-buffer-hops` at 48 (or at least twice your largest `walk_length`) and rely on `--eval-split-repeat` to average over region-layout variance — a single spatial split can swing metrics substantially because one region layout defines the entire difficulty profile.

## Summary and Reading Path

Data splitting in spaGFM follows one contract — dictionaries of boolean node masks — across two regimes. Random ratio splits (`low` through `very_high`) answer "how does performance scale with label budget?" and feed the online-evaluation and benchmarking loops with seed-controlled, statistically repeated draws. The `fov_group` split answers the harder question "does the model generalize to unseen tissue regions?" by combining k-means FOV clustering with a Dijkstra-computed, walk-length-aware buffer. Fine-tuning sidesteps the splitter with a file convention, letting you control the split upstream and keep training scripts split-agnostic.

Sources: [data_split.py](spaGFM/stRoamer/utils/data_split.py#L1-L97), [online_eval.py](spaGFM/stRoamer/utils/online_eval.py#L103-L110), [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L19-L71)

To continue through the training system, see how the fine-tuning heads consume these splits in [Fine-Tuning Heads and Pooling Strategies](16-fine-tuning-heads-and-pooling-strategies), and how the random-walk sampling that motivates the 48-hop buffer works in [Random Walk Pattern Sampling](13-random-walk-pattern-sampling). For the evaluation side of the contract, proceed to [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction) and [Downstream Task Benchmarking](19-downstream-task-benchmarking).