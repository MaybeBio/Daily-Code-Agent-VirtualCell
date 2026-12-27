

The PRIMO leaderboard does not rank models by a scalar average of heterogeneous metrics. Instead, every board is ordered by a **Bradley-Terry Elo rating**: a maximum-likelihood fit over pairwise "battles" between models, played split-by-split on each task, with the `HVG-1200-genes` expression baseline pinned at exactly 1000 Elo as the scale anchor. This page explains the statistical model, the battle-construction rules, the coverage semantics that decide who plays at all, and how the package and the Gradio Space implement the same algorithm twice. It sits between the per-metric definitions in [Metric Reference: AUROC, Pearson, Spearman](12-metric-reference-auroc-pearson-spearman) and the board slicing rules in [Board Composition and Coverage Rules](14-board-composition-and-coverage-rules).

Sources: [ranking.py](src/primomics/ranking.py#L1-L8), [leaderboard.py](space/leaderboard.py#L1-L14)

## The Rating Pipeline

The Elo is recomputed from scratch on every board render; there is no incremental state. The full path from persisted rows to a public table is deterministic and side-effect free, which is what makes it unit-testable without a network. First the results ledger (a CSV of one row per model × task × submission, including a `repeat_scores` JSON column) is normalized and deduplicated to the latest slot per entry, filtered to the board's tasks, restricted to the tasks the anchor scored, and reduced to the entries with finite full coverage. Those entries then play an all-pairs round robin per task, and the weighted Bradley-Terry likelihood — with a ridge penalty and the anchor pinned — is optimized with L-BFGS-B.

```mermaid
flowchart TD
    A["Results ledger task_results.csv"] --> B["with_baseline_flag<br/>normalize is_baseline"]
    B --> C["latest_only<br/>one row per model × baseline × task slot"]
    C --> D["Filter rows to the board's tasks"]
    D --> E{"Anchor entry present?"}
    E -- "yes" --> F["Tasks = those the anchor scored finitely"]
    E -- "no" --> G["Tasks = every task with a finite score"]
    F --> H["Keep entries covering all tasks<br/>with finite scores"]
    G --> H
    H --> I["Per task: all-pairs round robin,<br/>split-by-split, weight 1 per pair"]
    I --> J["Weighted BT likelihood + ridge,<br/>anchor pinned, L-BFGS-B"]
    J --> K["Elo = 1000 + 400/ln10 × theta<br/>plus per-task mean rank"]
    K --> L["Sort: Elo desc,<br/>tie-break mean of category means"]
    L --> M["Entry list / ranked_table / best_of_hvg"]
```

Sources: [ranking.py](src/primomics/ranking.py#L216-L289), [leaderboard.py](space/leaderboard.py#L312-L380), [results.py](space/results.py#L79-L93)

Two entry points expose this pipeline. The package offers `primomics.ranking.rank(results, tasks)`, which takes a results DataFrame and a board's task dicts and returns best-first `Entry` objects; the Space builds the same entries privately in `leaderboard._entries` and renders them through `ranked_table`. The board object itself — modality, therapeutic area, or task family within a modality — decides which task ids filter the ledger, and modality is never crossed: models from two omics layers are never ranked together.

Sources: [ranking.py](src/primomics/ranking.py#L216-L289), [leaderboard.py](space/leaderboard.py#L464-L522), [boards.py](src/primomics/boards.py#L1-L7)

## The Statistical Model and the Fit

For entries `i` and `j` on a task, the model asserts `P(i beats j) = σ(θ_i − θ_j)`, where σ is the logistic function. Every battle `b` contributes the weighted cross-entropy `w_b · [log(1 + e^{δ_b}) − o_b·δ_b]` with `δ_b = θ_i − θ_j` and outcome `o_b ∈ {1, 0.5, 0}`; the implementation evaluates this numerically stably via `logaddexp(0, δ)` and differentiates it analytically through `expit`, accumulating per-entry gradient contributions with `bincount`. An L2 ridge term `(λ/2)·Σθ²` with `λ = 0.1` keeps the problem strictly convex and well-posed even when the battle graph is sparse or degenerate.

Sources: [ranking.py](src/primomics/ranking.py#L184-L194)

The fitted logits map to Elo through the classic scale: `Elo_i = 1000 + (400 / ln 10) · θ_i`, so a 400-point gap corresponds to a 10× odds ratio. Four module constants define the entire calibration, and they are duplicated verbatim in both implementations:

| Constant | Value | Role |
| --- | --- | --- |
| `ELO_START` | `1000.0` | Rating of a zero-logit entry; fallback when no fit runs |
| `ELO_SCALE` | `400 / ln 10` | Logits → Elo; 400 points = 10× win odds |
| `ELO_REGULARIZATION` | `0.1` | Ridge λ shrinking all logits toward the pinned entry |
| `ELO_ANCHOR_MODEL` | `"HVG-1200-genes"` | The pinned reference, only when `is_baseline` is true |

Sources: [ranking.py](src/primomics/ranking.py#L31-L34), [leaderboard.py](space/leaderboard.py#L55-L58)

**Anchor pinning** is the subtlest part of the fit. The anchor's logit is never a free parameter: the objective reconstructs the full θ vector by inserting `0.0` at the anchor's index into the free parameters (ranking.py lines 184-194), so the optimizer works in `N − 1` dimensions and the anchor holds exactly 1000 Elo by construction. The docstring is explicit about why the anchor is pinned *during* the fit rather than shifted afterward: the ridge penalty shrinks all logits toward whichever entry is pinned, so pinning after the fact would fit against a different implicit target and then move everyone. A test pins this: a weak newcomer added to the board leaves the anchor at exactly 1000.0 while other ratings adjust.

> [!TIP]
> If the anchor entry is absent from a board, the code pins the *last* entry instead, fits, then subtracts the mean of θ so ratings center on 1000 — the ridge still shrinks toward the temporary pin before the re-centering. This is why an anchor-less board is still deterministic, just self-referential rather than anchored to a physical baseline.

Sources: [ranking.py](src/primomics/ranking.py#L135-L145), [ranking.py](src/primomics/ranking.py#L196-L213), [test_ranking.py](tests/test_ranking.py#L292-L303)

Degenerate inputs degrade gracefully to the starting rating rather than failing. If there are no battles (a single ranked entry), or if L-BFGS-B reports failure, every entry receives `ELO_START` flat; if the anchor is missing, mean-centering guarantees the ratings average to 1000 across the board — both paths are directly asserted in tests.

Sources: [ranking.py](src/primomics/ranking.py#L196-L208), [test_ranking.py](tests/test_ranking.py#L336-L357)

## Battles at Split Level: `repeat_scores` and Pairing

Each ledger row may carry `repeat_scores`, a JSON list of the per-repeat (split) scores behind the stored mean. The parser is deliberately strict: the value must be a JSON list of non-boolean, finite numbers, and *any* deviation — including numeric strings like `"[\"0.5\"]"` — causes a silent fallback to the singleton tuple `(task_score,)`. This keeps hostile or legacy rows from crashing a render and makes the fallback the single universal behavior.

| Stored `repeat_scores` | Parsed | Battles per opponent per task |
| --- | --- | --- |
| `"[0.4, 1, 0.6]"` | `(0.4, 1.0, 0.6)` | 3 |
| `""`, `NaN`, `"not json"`, `"[]"`, `'{"a": 1}'` | `()` → task score | 1 |
| `'["0.5"]'` (string element) | `()` → task score | 1 |
| `"[0.5, true]"`, `"[0.5, NaN]"`, `"[1e400]"` | `()` → task score | 1 |
| 200 000 nested brackets (pathological JSON) | `()` → task score | 1 |

Sources: [ranking.py](src/primomics/ranking.py#L87-L112), [test_ranking.py](tests/test_ranking.py#L427-L452)

When two entries meet, their split tuples are aligned element-wise by `_paired_splits`: the longer record plays its real splits, and the shorter record repeats its mean across the length difference. The alignment is **pairwise, never board-wide** — the docstring records the failure mode it prevents: aligning on the longest record on the board would flatten two three-split entries the day a six-split one is published.

> [!TIP]
> Each split outcome carries weight `1 / len(left)`, so a pair's splits jointly share exactly one vote per task. A model with six cross-validation repeats therefore cannot outvote a single-shot rival, and an entry that wins six splits of one task but loses four whole tasks still ranks below the anchor — both properties are pinned by dedicated tests.

Sources: [ranking.py](src/primomics/ranking.py#L115-L127), [ranking.py](src/primomics/ranking.py#L160-L168), [test_ranking.py](tests/test_ranking.py#L389-L424)

Every pair of ranked entries battles on every task — a full round robin per task, sorted by task id for reproducibility — and ties score 0.5. Total battle count grows as `O(T · N² · s̄)` for `T` tasks, `N` entries and average split count `s̄`, which is negligible at leaderboard scale and keeps the fit exact rather than sampled.

Sources: [ranking.py](src/primomics/ranking.py#L148-L168)

## Which Tasks Count: The Anchor Rule and Coverage Semantics

The anchor does double duty: it fixes the rating scale *and* defines the task set. The tasks that count on a board are precisely those the anchor scored with a finite value; any task the anchor skipped is not ranked at all, even if other models scored it — its category simply vanishes from their summaries. Without an anchor, every finitely-scored task counts and ratings center on 1000 instead. The anchor must be the `(name, is_baseline)` pair `("HVG-1200-genes", True)`: a regular submission reusing that name is just another ranked entry and cannot take over the anchor role.

Sources: [ranking.py](src/primomics/ranking.py#L130-L132), [ranking.py](src/primomics/ranking.py#L230-L244), [test_ranking.py](tests/test_ranking.py#L306-L333)

Entry admission is an all-or-nothing coverage filter inside the board: an entry is ranked only if it holds a finite score on *every* counted task, so a partial run cannot win by skipping the hard cohorts. Coverage is nevertheless judged per board — a model that covered every Rheumatology task ranks there even though it skipped Dermatology — and since `build_boards` emits one board per modality, per therapeutic area, and per task family within a modality, the same ledger yields many independent Elo fits. A single model name may hold results on two modalities without any mixing.

| Rule | Behavior | Pinned by |
| --- | --- | --- |
| Full finite coverage required | No finite score on any counted task → not ranked | [test_ranking.py](tests/test_ranking.py#L99-L104), [L178-L190](tests/test_ranking.py#L178-L190) |
| Coverage judged per board | Partial models rank on boards they did cover | [test_ranking.py](tests/test_ranking.py#L117-L123) |
| Anchor's tasks define the board | Anchor-skipped tasks vanish from ranking | [test_ranking.py](tests/test_ranking.py#L306-L321) |
| No anchor → all finite tasks | Ratings mean-centered at 1000 | [test_ranking.py](tests/test_ranking.py#L336-L357) |
| Baselines rank in place | Never pinned to the bottom of the table | [test_ranking.py](tests/test_ranking.py#L206-L217), [results.py](space/results.py#L7-L11) |
| Baseline flag tolerant of CSV round-trip | Missing column → all non-baselines; `" true "`, `1`, `"0"` all parse | [test_ranking.py](tests/test_ranking.py#L220-L245) |

Sources: [ranking.py](src/primomics/ranking.py#L246-L253), [boards.py](src/primomics/boards.py#L39-L68), [leaderboard.py](space/leaderboard.py#L1-L14)

An "entry" is not a submission but the accumulated set of its **slots** `(model_name, is_baseline, task)`. `latest_only` sorts rows by `submitted_at` with `submission_id` as a deterministic tie-break and keeps the tail of each slot group. Consequences, each pinned by a test: a resubmission replaces only the tasks it covers and leaves the others standing; coverage accumulates across partial submissions; two same-timestamp submissions are ordered by submission id so scores cannot be shopped; and a baseline and a model sharing a name are two independent entries — a baseline's slot is never overwritten by a model's submission, which is exactly why the anchor flag matches on `(name, is_baseline)`.

Sources: [ranking.py](src/primomics/ranking.py#L61-L84), [test_ranking.py](tests/test_ranking.py#L126-L175), [test_ranking.py](tests/test_ranking.py#L248-L271)

## Reading the Output: Elo, Mean Rank, and Category Means

`rank()` returns `Entry` records carrying `elo`, `mean_rank`, `categories`, and the raw `task_scores`/`repeat_scores` the rating was fitted on. The public `ranked_table` exposes four comparison dimensions side by side, deliberately separated so nobody reads a cross-metric average as a metric:

| Quantity | Computed from | Displayed as | Role |
| --- | --- | --- | --- |
| **Elo** | Bradley-Terry fit over all tasks | Rounded integer column | Primary ordering |
| **Mean rank** | Average of per-task ranks (ties averaged) | 3 decimals | Pairwise-order diagnostic |
| **Category means** | Mean of the native metric per task family | One column per category, labeled with its metric | The numbers to compare on |
| Mean of category means | Tie-break key only | — | Deterministic secondary sort |

Sources: [ranking.py](src/primomics/ranking.py#L37-L47), [ranking.py](src/primomics/ranking.py#L254-L269), [leaderboard.py](space/leaderboard.py#L494-L519)

Ordering is `Elo` descending, tie-broken by the mean of the category means; per-task ranks with averaged ties feed the `mean_rank` diagnostic (the golden fixture asserts values like `1.8` and `2.4` for a fixed table). When two models split the wins perfectly, their Elos tie at 1000.0 and the tie-break decides — the test names the scenario precisely: model `a` has the better mean task score while `b` has the better mean of family means, and `b` wins the slot.

Sources: [ranking.py](src/primomics/ranking.py#L148-L159), [ranking.py](src/primomics/ranking.py#L283-L288), [test_ranking.py](tests/test_ranking.py#L372-L386)

The Elo is not only display: it is a *selection* input. `best_of_hvg` keeps, of each model and its `<model> + HVG` entry, whichever has more Elo on the board — both entries play in the same fit, a ranked entry beats an unranked one, ties keep the plain entry, and baselines always stay. This exists because every submission is automatically rescored concatenated with the `HVG-1200-genes` reference features and stored as a second entry, so the board shows what a model adds on top of plain expression without duplicating rows.

Sources: [leaderboard.py](space/leaderboard.py#L525-L544), [results.py](space/results.py#L39-L44)

## One Algorithm, Two Implementations

The Space duplicates the package's ranking logic rather than importing it — a deliberate split documented in [Code Parity Between Package and Space](25-code-parity-between-package-and-space) that lets the Space deploy and the package evolve on independent cadences. The two implementations keep the constants, the battle construction, the pairing rule, and the fit math line-for-line identical; the only structural difference is that the Space's `_entries` intersects the ranked entries' task sets before fitting (equivalent to the package passing the anchor's scored tasks, since full coverage is already enforced), plus Space-only adornments like credit columns and `best_of` counts.

```mermaid
flowchart LR
    subgraph Space["Gradio Space (space/)"]
        RES["results.py<br/>ledger schema + Hub IO"] --> LB["leaderboard.py<br/>latest_only, _entries,<br/>_comparison_stats"]
        LB --> RT["ranked_table<br/>best_of_hvg, best_of_families"]
        RT --> APP["app.py / render.py"]
    end
    subgraph Pkg["primomics package (src/primomics/)"]
        DF["results DataFrame"] --> RK["ranking.rank()"]
        RK --> EN["list of Entry"]
    end
    PB1["boards.py (package)"] --> RK
    PB2["boards.py (space)"] --> LB
    G1["tests/test_ranking.py<br/>golden Elo table"] -. pins .-> RK
    G2["space_tests/test_leaderboard.py"] -. pins .-> LB
```

Sources: [ranking.py](src/primomics/ranking.py#L31-L34), [leaderboard.py](space/leaderboard.py#L55-L58), [leaderboard.py](space/leaderboard.py#L312-L380)

| Concern | Package (`src/primomics/`) | Space (`space/`) |
| --- | --- | --- |
| Entry assembly | `ranking.rank()` | `leaderboard._entries()` |
| Latest-slot dedup | `ranking.latest_only()` | `leaderboard.latest_only()` |
| Split pairing | `ranking._paired_splits()` | `leaderboard._paired_splits()` |
| Fit + mean rank | `ranking._comparison_stats()` | `leaderboard._comparison_stats()` |
| Anchor detection | `ranking._is_anchor()` | `leaderboard._is_anchor()` |
| Elo consumers | `Entry.elo`, sort order | `Elo` column, `best_of_hvg` |

Sources: [ranking.py](src/primomics/ranking.py#L216-L289), [leaderboard.py](space/leaderboard.py#L143-L166), [leaderboard.py](space/leaderboard.py#L383-L461)

Drift between the two copies is guarded by a **golden test**: `test_matches_the_live_leaderboard_on_a_fixed_table` fits a fixed four-model table — with 3, 10, and zero stored splits — and asserts the exact ratings the live leaderboard produces, to `1e-3`: `model-a` at 1089.92, `model-b` at 1002.66, the anchor at exactly 1000.0, and `pca-50` at 783.94. Its docstring states the contract plainly: a changed rule moves these numbers. Any behavioral edit to pairing, weighting, regularization, or anchoring fails CI until the golden values are consciously re-approved.

> [!TIP]
> If you change anything in the fit — the ridge λ, the pairing rule, the anchor policy — the golden table in `tests/test_ranking.py` is your change detector: recompute the four pinned Elo values, review the diff deliberately, and mirror the change in `space/leaderboard.py` to preserve parity.

Sources: [test_ranking.py](tests/test_ranking.py#L455-L498), [leaderboard.py](space/leaderboard.py#L47-L58)

## Reproducing a Ranking Locally

To recompute a board's Elo without the Hub, load the persisted rows into a DataFrame with columns `model_name`, `task_id`, `score`, `submitted_at`, and optionally `is_baseline`, `submission_id`, `repeat_scores`, then call `rank(df, board_tasks)` where `board_tasks` are the registry dicts for one board. The function is pure: no network, no caching, no hidden state — the same inputs always yield the same `Entry` list, ordered best first. Baselines are ranked where their scores put them; the project's stated rationale is that pinning a baseline to the bottom would hide a foundation model losing to an information-rich expression baseline.

Sources: [ranking.py](src/primomics/ranking.py#L216-L225), [leaderboard.py](space/leaderboard.py#L5-L13), [results.py](space/results.py#L7-L11)

## Where to Go Next

Three adjacent pages complete the picture. The metrics feeding each battle are defined in [Metric Reference: AUROC, Pearson, Spearman](12-metric-reference-auroc-pearson-spearman); the exact slicing of the registry into boards — modality walls, therapeutic areas, task families, and the excluded "Other" area — is [Board Composition and Coverage Rules](14-board-composition-and-coverage-rules); and the provenance of the `HVG-1200-genes` anchor and its `+ HVG` companions is [HVG and PCA Baselines](18-hvg-and-pca-baselines). For the ledger semantics (versions, ownership, append protocols) that upstream this ranking, see [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning), and for how the duplicated implementations stay honest, see [Code Parity Between Package and Space](25-code-parity-between-package-and-space).
