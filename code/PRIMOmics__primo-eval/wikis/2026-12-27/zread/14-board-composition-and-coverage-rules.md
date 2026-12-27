

Every leaderboard "board" in PRIMO is a self-contained ranking universe: a named slice of the task registry plus a rule that decides who may appear on it. This page explains the two halves of that contract — **composition** (which tasks form a board, derived mechanically from registry facets) and **coverage** (which models are allowed to rank, gated by full task coverage). It covers the parallel implementations in the package (`primomics.boards`) and the leaderboard Space (`space/boards.py`), the open-board declarations, the family-variant collapsing rule, and the version scoping that keeps each board internally consistent.

```mermaid
graph LR
    APP["app.py<br/>(Gradio page)"] --> LB["leaderboard.py<br/>tables + coverage gate"]
    LB --> BO["boards.py<br/>board construction"]
    LB --> RES["results.py<br/>persisted rows"]
    LB --> SCO["scoring.py<br/>category means"]
    BO --> EV["evaluator.py<br/>id normalization"]
    RES --> FAM["families.yaml<br/>variant groups"]
```

The Space keeps these modules deliberately pure: `boards.py` holds no Gradio, network, or HTML, and `leaderboard.py` is testable without either, so board composition and coverage rules can be reasoned about in isolation.

Sources: [boards.py](space/boards.py#L29-L33), [leaderboard.py](space/leaderboard.py#L1-L5), [test_boards.py](space_tests/test_boards.py#L1-L2)

## The Board as a First-Class Unit

A board is not a filter over one big table — it is a real leaderboard with its own task set, and every ranking decision is judged **inside** it. The package `Board` dataclass carries just the ranking essentials: `group` (which facet produced it), `name`, `modality`, and a frozen set of normalized task ids. The Space `Board` extends this with visitor-facing card numbers: a URL `slug`, a three-letter display `code`, a one-line `blurb`, and cohort/patient/disease counts.

| Aspect | Package (`src/primomics/boards.py`) | Space (`space/boards.py`) |
| --- | --- | --- |
| Purpose | Task sets for offline ranking (`ranking.rank`) | Enterable leaderboards rendered by the app |
| Fields | `group`, `name`, `modality`, `task_ids` | + `slug`, `code`, `blurb`, `n_cohorts`, `n_patients`, `n_diseases` |
| Task identity | `norm_id()` normalization | `_norm_id()` normalization |
| Extra types | — | `OpenBoard` (declared gaps), `view_board` crossings |
| Consumers | `primomics.ranking`, CLI evaluation | `leaderboard.py`, `app.py` pills |

One invariant spans both implementations: **modality is the wall**. No board ever spans two modalities, so bulk-RNA and single-cell models are never ranked against each other, regardless of shared disease areas or task families. The tests assert this directly for every constructed board.

Sources: [boards.py](src/primomics/boards.py#L13-L29), [boards.py](space/boards.py#L91-L114), [boards.py](space/boards.py#L1-L12), [test_boards.py](tests/test_boards.py#L42-L47), [test_boards.py](space_tests/test_boards.py#L55-L60)

## Composition: How Registry Facets Become Boards

`build_boards` walks the registry deterministically: for each distinct modality (sorted case-insensitively), it first builds the modality board containing *every* task of that modality, then partitions the same tasks by `therapeutic_area` and by `category`, producing one board per facet value. Because each partition is scoped to its parent modality, two modalities carrying the same category get two distinct boards with distinct slugs (`endotype-bulk-rna` vs `endotype-single-cell`), and growing the registry adds exactly one modality card plus its area and family partitions.

| Facet (`group`) | Task set | Slug form | Open cards allowed | "Other" area |
| --- | --- | --- | --- | --- |
| Modality | Every task of the modality | `bulk-rna` | Yes | n/a |
| Therapeutic area | One area within a modality | `gastroenterology-bulk-rna` | Yes | No board; tasks stay on modality/family boards |
| Category (family) | One family within a modality | `endotype-bulk-rna` | Never | n/a |

Two deliberate exclusions shape the taxonomy. The **"Other" therapeutic area gets no board** — it mixes unrelated diseases, so a ranking over it would mean nothing — but its tasks remain fully ranked on their modality and category boards. And **task categories never receive open cards**: each category is pinned to a single metric in the registry, so advertising an open "biomarker discovery" slice would promise a scoring rule that does not exist; modalities and areas only need a cohort to open.

> [!TIP]
> `build_boards` is total over the registry: a facet value that yields no task simply yields no card, and a registry written before therapeutic areas existed degrades gracefully to modality-only boards. Task ids are normalized through `norm_id`/`_norm_id` at construction, so whitespace variants of an id collapse into one membership slot.

Sources: [boards.py](src/primomics/boards.py#L31-L69), [boards.py](space/boards.py#L233-L253), [boards.py](space/boards.py#L70-L88), [test_boards.py](tests/test_boards.py#L1-L41), [test_boards.py](tests/test_boards.py#L49-L53), [test_boards.py](space_tests/test_boards.py#L61-L79), [test_boards.py](space_tests/test_boards.py#L183-L198)

## Board Cards: Counting Cohorts, Not Tasks

The card numbers on each Space board are computed by `_cohort_stats` over the board's tasks, and the counting unit is the **cohort**, not the task or dataset. Patients are tracked per `cohort_id` (falling back to `dataset_id` for registries written before cohorts existed), keeping the *maximum* `n_subjects`/`n_samples` per cohort — so three clinical scores read off the same biopsies count as one cohort, and two treatment arms of one trial are never advertised twice. Diseases are a set union across tasks.

```mermaid
graph TD
    R["Task registry"] --> B["build_boards: facet partitions"]
    B --> MB["Modality boards"]
    B --> AB["Area boards (no 'Other')"]
    B --> CB["Category boards"]
    MB & AB & CB --> C["Board cards:<br/>cohorts / patients / diseases<br/>counted per cohort_id"]
    C --> P["Public tasks only:<br/>without_public recounts"]
```

The public/private split gets its own transformation: `without_public` returns the same board restricted to tasks *not* flagged `public`, with all card numbers recounted — and it may legitimately return an empty task set (a board with only public tasks has no private residue), which the tests pin as `(0, 0, 0)` counts rather than an error.

Sources: [boards.py](space/boards.py#L126-L158), [boards.py](space/boards.py#L205-L231), [test_boards.py](space_tests/test_boards.py#L24-L53), [test_boards.py](space_tests/test_boards.py#L225-L241)

## Open Boards: Gaps the Page Declares Honestly

Alongside live boards, the Space ships `OPEN_BOARDS` — a hand-written tuple of `OpenBoard` entries naming slices PRIMO does not yet cover (single-cell RNAseq, proteomics, spatial transcriptomics as modalities; neuroscience, cardiovascular as areas). These are deliberately *not* `Board` instances: zeroing cohorts and patients would print "0 patients" where the page invites a contributor instead. Categories are excluded from this mechanism entirely, for the metric-pinning reason above.

The maintenance cost is near zero by construction: `open_in_group` filters the declared tuple against the names of live boards (case-insensitively), so the day a single-cell cohort lands in the registry, its board is built automatically and the matching open card drops out with no edit to the constant. An empty registry still lists every declared gap — the page states its own limitations from the start.

Sources: [boards.py](space/boards.py#L255-L296), [boards.py](space/boards.py#L298-L319), [test_boards.py](space_tests/test_boards.py#L143-L180), [test_boards.py](space_tests/test_boards.py#L200-L216)

## Crossed Views and Stable Links

The leaderboard page selects a board with three pills — modality, therapeutic area, and task family — and `view_board` composes any crossing of them, including area × family slices that have no dedicated card (e.g., *Gastroenterology* × *Clinical scores*). The crossing respects the same taxonomy: `All`/`All` reproduces the modality board, area-only reproduces the area board, and a crossed view returns a properly counted `Board`. Going the other way, `board_view` maps an old `?board=` slug back to its `(modality, area, category)` pills, so historical links keep working; modality spelling variants ("Single Cell RNA", "single-cell RNA") collapse to one pill through the shared slugification and label mapping.

Sources: [boards.py](space/boards.py#L321-L376), [test_boards.py](space_tests/test_boards.py#L243-L314)

## The Coverage Gate: Full Coverage or No Rank

Composition decides *where* a model can rank; coverage decides *whether* it can. The gate is implemented twice — in `primomics.ranking.rank` for offline scoring and in `space.leaderboard._entries` for the live boards — with identical logic, which is what the package/Space parity tests protect.

```mermaid
flowchart TD
    A["Persisted result rows"] --> B["latest_only:<br/>one row per (model, is_baseline, task) slot"]
    B --> C["Restrict to board.task_ids"]
    C --> D{"Anchor baseline on this board?"}
    D -- Yes --> E["Counted tasks = tasks the anchor<br/>scored with a finite score"]
    D -- No --> F["Counted tasks = every finitely-scored task"]
    E --> G{"Model has a finite score<br/>on ALL counted tasks?"}
    F --> G
    G -- No --> H["Excluded from ranking<br/>(still visible in per-task table)"]
    G -- Yes --> I["Ranked entry:<br/>Elo + mean rank over the shared set"]
```

The counted task set is anchored: the tasks that count are those the `HVG-1200-genes` baseline scored with finite values, so the arena is defined by what the anchor could measure, not by what any entrant attempted. Every candidate must then produce a **finite score on all of them** — one `NaN` or one missing task disqualifies the entry from `ranked_table`, whose docstring states the rationale plainly: a partial run cannot win by skipping the hard cohorts. When no anchor exists on a board, the fallback is permissive-but-honest: every finitely-scored task counts, and ratings are mean-centred around 1000 instead of anchored.

> [!TIP]
> Coverage is judged *inside a board*, never globally. A model that covered every Oncology task ranks on the Oncology board even though it skipped Infectious diseases entirely — each board is a real leaderboard, not a view filter. The gate is also re-derived per render: the counted set is recomputed from the anchor's current rows each time, so publishing new anchor results automatically widens the requirement for everyone.

The excluded-but-partial case is handled by a second table: `per_task_table` keeps partial submissions, one row per task and one column per model, and is never a ranking — transparency about scores is preserved without letting sparse entries compete. A task *nobody* scored finitely never blocks anyone; it simply drops out of the counted set.

Sources: [ranking.py](src/primomics/ranking.py#L212-L260), [ranking.py](src/primomics/ranking.py#L1-L8), [leaderboard.py](space/leaderboard.py#L317-L392), [leaderboard.py](space/leaderboard.py#L1-L10), [leaderboard.py](space/leaderboard.py#L428-L484), [leaderboard.py](space/leaderboard.py#L600-L626), [test_ranking.py](tests/test_ranking.py#L93-L111)

## Entries as Accumulated Slots: Partial Submissions Persist

The coverage gate operates on a specific data model. `latest_only` reduces the results ledger to one row per `(model_name, is_baseline, task)` slot, ordered by submission timestamp with submission-id tiebreaks. An entry is therefore **the accumulated set of its slots**, not a single submission: a later submission replaces only the tasks it covers and leaves the rest standing. This is what makes the coverage gate meaningful rather than punitive — a team can improve a weak task incrementally, and the board notices the moment their slot set satisfies the anchor's full requirement.

| Behavior | `ranked_table` | `per_task_table` |
| --- | --- | --- |
| Partial submissions | Excluded from ranking | Kept, shown as blanks elsewhere |
| Slot semantics | Latest slot per task counts | Latest slot per task counts |
| Empty condition | No model has full coverage | No rows or empty board scope |
| Claim to authority | The ranking | Never a ranking |

The Elo that full-coverage entries receive is fitted over the **intersection** of the entries' scored tasks (split-by-split battles), and entries are ordered best-first by Elo then mean family score — but the ranking mathematics themselves are the subject of [Bradley-Terry Elo Ranking](13-bradley-terry-elo-ranking).

Sources: [ranking.py](src/primomics/ranking.py#L69-L93), [leaderboard.py](space/leaderboard.py#L133-L176), [leaderboard.py](space/leaderboard.py#L143-L152), [test_ranking.py](tests/test_ranking.py#L113-L120)

## Variant Families Must Cover the Whole Modality

`families.yaml` lets maintainers declare variants of one model that the leaderboard shows as a single entry. The selection rule on each modality board is `best_of_families`: among a family's plain entries, it keeps the variant with the best `sort_key` (mean of category means) computed over the board's **public tasks** — and eligibility to compete requires a **finite score on every task of the board**. If no variant achieves full modality coverage, every variant stays visible; on a tie, the variant listed first in the YAML wins. The kept variant carries a "Best of N" tag when N ≥ 2 variants were compared, its `+ HVG` sibling entry follows it, and its displayed submission count is the highest among its family's entries of the same kind.

This is coverage applied a second time, at a different granularity: the ranked-table gate requires full coverage *to rank*, while the family rule requires full coverage *to be shown at all as the family's representative*. The parallel `best_of_hvg` rule is simpler — of each model and its `+ HVG` entry, the one with more Elo on the board is kept, with the plain entry winning ties — and baselines are exempt from both collapses.

Sources: [families.yaml](space/families.yaml#L1-L22), [leaderboard.py](space/leaderboard.py#L502-L535), [leaderboard.py](space/leaderboard.py#L486-L500), [results.py](space/results.py#L20-L23)

## Version Scoping: Boards Show Their Own Era

Every persisted result row records the board `version` whose harness scored it, and a board displays only rows of its own version — rows written before versioning existed appear on no board. A version is a minor release of primo-eval that pins the Hub commits (public data, private labels, HVG reference) that every score read, so a push to any of those repos changes no score until a release opens a new version. This interacts with coverage directly: the anchor's scored-task set is always evaluated within one version's rows, keeping the gate's arena stable for the lifetime of a board era. The full ledger mechanics, write-conflict handling, and version-opening process belong to [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning).

Sources: [results.py](space/results.py#L24-L28), [results.py](space/results.py#L137-L146), [versions.py](space/versions.py#L1-L17)

## Design Rationale at a Glance

| Rule | Alternative rejected | Why the shipped rule wins |
| --- | --- | --- |
| Rank only full coverage of anchor-scored tasks | Rank partial runs, penalize blanks | Partial runs would win by skipping hard cohorts |
| Coverage judged per board | Global all-task coverage requirement | Oncology specialists would never appear anywhere |
| "Other" area has no board | Rank the mixed-disease pile | A ranking over unrelated diseases means nothing |
| Categories never get open cards | Declare open categories | Each category pins one metric; no cohort-only promise |
| Family variant needs full modality coverage | Keep best variant regardless | A variant scoring one easy task would shadow better runs |
| Patients counted per cohort | Sum per task or dataset | Same biopsies / trial arms would be advertised twice |

## Where to Go Next

The coverage gate feeds directly into the ranking mathematics — continue with [Bradley-Terry Elo Ranking](13-bradley-terry-elo-ranking) for how full-coverage entries are paired, or [Metric Reference: AUROC, Pearson, Spearman](12-metric-reference-auroc-pearson-spearman) for the per-category numbers the coverage-gated table displays. To understand how boards persist their scores and open new versions, read [Results Ledger and Board Versioning](21-results-ledger-and-board-versioning); to see how the composition functions are kept in lockstep across the package and the Space, see [Code Parity Between Package and Space](25-code-parity-between-package-and-space); and for how the pills and tables reach the visitor, see [Gradio App Architecture](19-gradio-app-architecture).