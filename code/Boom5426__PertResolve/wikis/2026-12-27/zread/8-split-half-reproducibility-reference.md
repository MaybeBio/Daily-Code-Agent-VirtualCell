

The split-half reproducibility reference answers a question that precedes any model comparison: *if you measure the same perturbation twice on disjoint cells, how well does one measurement discriminate the other?* The answer is computed by `pertresolve.resolution` as one field of the `ResolutionReport` — `split_half_reproducibility_reference` — and it serves as an **empirical reference for interpreting model scores**, explicitly *not* a hard ceiling or bound [report.py](pertresolve/resolution/report.py#L53-L55). This page documents where the number comes from, the cutting discipline that makes it trustworthy, the batch-robustness study built on top of it, and the contract tests that pin it.

## The Axis Within the Resolution Report

The public report keeps four questions separate: detection (perturbation against control), identification (perturbation against its closest competitor), split-half reproducibility (disjoint measurements of the *same* perturbation), and model-ranking resolution (recovery of a known graded predictor ordering). The docstring is explicit that these answer different empirical questions — detection is not a logical precondition for identification, and no single reference value labels a dataset as suitable for model ranking [report.py](pertresolve/resolution/report.py#L1-L14). The split-half reference is deliberately positioned as a reference *level*: it tells you what score two halves of the same perturbation achieve through the same cosine-ranking scorer that model predictions are judged with, so a model score can be read against the measurement's own reproducibility rather than against an abstract ideal.

```mermaid
graph TD
    R["ResolutionReport<br/>four independent axes"]
    R --> D["detection_fraction<br/>perturbation vs control"]
    R --> I["identification_fraction<br/>perturbation vs closest competitor"]
    R --> S["split_half_reproducibility_reference<br/>disjoint half vs disjoint half<br/>of the same perturbation"]
    R --> M["model_ranking_resolution<br/>graded predictor ordering recovery"]
    S -->|"scores through"| PDS["tie_aware_pds<br/>scaling.py"]
    M -->|"scores through"| PDS
    D -.->|"separate axis:<br/>energy-distance split halves"| W["detection_window<br/>window.py"]
```

Sources: [report.py](pertresolve/resolution/report.py#L1-L14), [scaling.py](pertresolve/resolution/scaling.py#L436-L455)

The summary printer surfaces it on its own line as `split-half ref`, alongside detection and identification fractions and the ρ² pair — a formatting choice that mirrors the conceptual independence of the axes [report.py](pertresolve/resolution/report.py#L96-L103). For the framing of all four axes in the wider architecture, see [Four Independent Measurement Axes](7-four-independent-measurement-axes).

## Computation Pipeline: From Cells to a Single Number

The pipeline is two-staged by design. `resolution_report` first calls `resolution_profiles`, which performs the expensive step — cutting **four disjoint groups** of cells per perturbation for every one of `n_seeds` splits via `group_profiles(X, labels, control=..., depth=..., n_groups=4, seed=seed + s)` [report.py](pertresolve/resolution/report.py#L206-L248). Group 0 becomes the **build** (prediction-side) profile, group 1 the **truth** (target-side) profile, and groups 2–3 estimate the signal used by the other axes. The comment at the cut site states the invariant directly: *keeping the groups disjoint is what stops one noise realisation from setting both the measurement statistic and the score it is compared against* [report.py](pertresolve/resolution/report.py#L213-L219).

```mermaid
flowchart TD
    A["X (n_cells × K), labels, control"] --> B["resolution_profiles<br/>for s in 0..n_seeds-1:<br/>group_profiles(n_groups=4, seed+s)"]
    B --> C["per split s:<br/>build_s = group 0<br/>truth_s = group 1<br/>signals_s = groups 2..3"]
    C --> D["per split s:<br/>tie_aware_pds(build_s, truth_s,<br/>candidate_mask)"]
    D --> E["split_half_reference =<br/>float(np.mean(split_half_scores))"]
    E --> F["ResolutionReport.<br/>split_half_reproducibility_reference"]
```

Sources: [report.py](pertresolve/resolution/report.py#L206-L248), [report.py](pertresolve/resolution/report.py#L251-L277)

The scoring step is one line with a heavy contract behind it: `split_half_scores = [tie_aware_pds(b, t, candidate_mask=candidate_mask) for b, t in zip(pset.builds, pset.truths)]`, then `split_half_reference = float(np.mean(split_half_scores))` [report.py](pertresolve/resolution/report.py#L276-L277), [report.py](pertresolve/resolution/report.py#L331-L346). Note what is *not* done: the PDS is computed per split on that split's raw profiles and the resulting scalars are averaged — profiles are never averaged before scoring. This mirrors the documented rule for nearest-competitor separations, where averaging profiles first would over-subtract noise because averaged profiles carry a fraction of the noise the debiasing term describes [report.py](pertresolve/resolution/report.py#L281-L288).

### The Scorer: `tie_aware_pds`

`tie_aware_pds(query, truth, candidate_mask=None)` is the mean **tie-aware cosine perturbation discrimination score**. Row *i* of `query` is the replicate (build-half) profile for the perturbation whose measured (truth-half) profile is row *i* of `truth`. Each query is L2-normalised, distances are `1 − Q·Tᵀ`, and each query is ranked against every truth profile [scaling.py](pertresolve/resolution/scaling.py#L436-L458). Ties take the mid-rank: with `less` candidates strictly closer and `eq` candidates at the target's distance (target included), the per-query score is `1 − (less + (eq − 1)/2) / (n − 1)`, so the mean is **0.5 at chance and 1.0 for perfect ranking** — a degenerate, all-tied panel scores exactly chance rather than winning or losing by an arbitrary sort order [scaling.py](pertresolve/resolution/scaling.py#L460-L483).

```mermaid
flowchart LR
    Q["build half<br/>(n × K)"] --> N1["L2-normalise"]
    T["truth half<br/>(n × K)"] --> N2["L2-normalise"]
    N1 --> D["cosine distance<br/>D = 1 − Q̂·T̂ᵀ"]
    N2 --> D
    D --> R["per query i:<br/>less = strictly closer count<br/>eq = tied count (incl. target)"]
    R --> S["score_i = 1 − (less + (eq−1)/2)/(n−1)"]
    S --> M["mean over queries<br/>0.5 = chance · 1.0 = perfect"]
```

Sources: [scaling.py](pertresolve/resolution/scaling.py#L436-L483), [profiles.py](pertresolve/resolution/profiles.py#L156-L200)

> [!TIP]
> The `candidate_mask` is not optional hygiene — it **couples** the split-half reference, the nearest-competitor separation and the ordering recovery. The docstring states that all three are candidate-set dependent, and "a matched analysis that masked only one of them would be measuring three different candidate sets at once." If you sweep candidate sets, the same mask must govern all three, and the profiles are formed exactly once so the sweep cannot change cells or representation by accident [report.py](pertresolve/resolution/report.py#L261-L271).

## The Four-Group Cutting Discipline

`profiles.py` exists because "the cutting is where the mistakes live, so it happens once, here." Three rules are enforced rather than left to the caller, and each closes a specific silent-failure mode [profiles.py](pertresolve/resolution/profiles.py#L1-L19):

| Rule | Mechanism | Failure it prevents |
|---|---|---|
| Groups come from **one shuffle** | every group cut from a single permutation of a perturbation's cells [profiles.py](pertresolve/resolution/profiles.py#L192-L200) | independent shuffles leave chance overlap between signal-estimating cells and the cells scored against them, inflating the answer |
| Every profile subtracts the **same reference** | `shared_reference=True` keeps one control mean for all four groups [profiles.py](pertresolve/resolution/profiles.py#L160-L176) | profiles sharing a control mean cancel its noise; mixing conventions biases the signal-minus-noise difference by twice the control noise — enough to drive a real signal below zero [profiles.py](pertresolve/resolution/profiles.py#L12-L16) |
| Exclusions are **named, not dropped** | perturbations with fewer than `n_groups × depth` cells land in an `excluded` dict with the reason string [profiles.py](pertresolve/resolution/profiles.py#L177-L186) | silent cohort shrinkage that changes what the reference describes |

Because four groups are cut, a perturbation needs `4 × depth` cells to enter the reference at all, and fewer than two surviving perturbations is a hard `ValueError` [profiles.py](pertresolve/resolution/profiles.py#L177-L199). The reference shares this profile matrix with the unbiased signal/noise estimator — groups 2–3 feed `eta2` — which is precisely why the group geometry is fixed at four: two groups score reproducibility and graded predictors, two estimate the noise the scores are interpreted against. The noise model and its unbiasedness argument belong to [Unbiased Signal & Noise Estimation](11-unbiased-signal-and-noise-estimation).

## Interpreting the Reference: What It Is and Is Not

The number is a **reference, not a gate**. The report docstring says the split-half value "is not a hard bound, and no single reference value is used to label a dataset as suitable for model ranking" [report.py](pertresolve/resolution/report.py#L13-L14). Concretely: a model scoring at the reference level is doing no better than re-measuring the assay; headroom exists in proportion to how far a model's PDS exceeds it. A near-0.5 reference on a panel means disjoint cell samples cannot even rank *themselves*, so leaderboard differences below that level report the sampling noise as much as the methods — the framing stated at the top of the package [__init__.py](pertresolve/resolution/__init__.py#L1-L9).

Two adjacent constructs are often conflated with this axis and must be kept distinct. First, the **detection window** computes `d_self` — the median energy distance between two halves of the same perturbation's cells — and calls it "the reproducibility floor," but that is a cell-set-level geometry check against the control, whereas the split-half reference is a profile-level ranking score; both are split-half constructions, neither gates the other [window.py](pertresolve/resolution/window.py#L57-L66). Second, **tie behaviour**: because the scorer mid-ranks ties, a panel whose profiles are numerically indistinguishable returns exactly 0.5 rather than an inflated value from a favourable sort order — the saturation/tie caveats are treated fully in [Saturation, Ties & Interpretation Pitfalls](13-saturation-ties-and-interpretation-pitfalls). The scorer itself is shared with the model-facing metric adapter described in [Perturbation Discrimination Score](14-perturbation-discrimination-score), which is what makes "score against the reference" a like-for-like comparison.

> [!TIP]
> Read `details`, not just the scalar. `score_profiles` stores per-perturbation vectors (`separations`, `separation_spread`, `identified`, `rho2_nn`) and the cross-seed fold results into `details`, so callers can compare the independent axes per perturbation without re-running the measurement — and the cross-seed estimator (competitor fixed on one half of the seeds, evaluated on the other) is reported *beside*, never in place of, the released quantities [report.py](pertresolve/resolution/report.py#L306-L329), [report.py](pertresolve/resolution/report.py#L355-L373).

## Batch Robustness: The Pooled / Within / Cross-Batch Study

The published reference (arm **P**, "pooled") shuffles all of a perturbation's cells and splits them in two, so both halves carry near-identical batch composition and any batch term largely cancels. `scripts/analysis/replicate_reference.py` freezes a preregistered protocol (`docs/PREREG_REPLICATE_REFERENCE_v1.md`) that keeps that construction as arm P and adds two arms that do not cancel it: **W** (within-batch — two disjoint cell sets from the *same* batch) and **X** (cross-batch — one cell set per disjoint batch group). Every arm uses the same matched cell depth, candidate pool, control-splitting rule and scorer, so the arms differ *only* in where the cells come from, and no control cell is ever shared between a prediction and its target. No model is fitted anywhere [replicate_reference.py](scripts/analysis/replicate_reference.py#L1-L28).

| Arm | Construction | What it isolates |
|---|---|---|
| **P** pooled | two disjoint cell sets drawn ignoring batch — the published quantity | the reference as released |
| **W** within-batch | two disjoint cell sets from the same batch | reproducibility with batch composition held constant |
| **X** cross-batch | one cell set per disjoint batch group | reproducibility when batch variance cannot cancel |

Sources: [replicate_reference.py](scripts/analysis/replicate_reference.py#L6-L28)

The study runs over an allele screen (TP53/KRAS from GSE161824, with the batch column rebuilt from the immutable GEO source and asserted against the canonical array's label sequence) plus five public atlases (Norman, sciPlex, VCC, Replogle, GATA1) under a single `MASTER_SEED = 20260825`, with a per-atlas configuration table pinning the perturbation/batch columns exactly as the benchmark harness uses them [replicate_reference.py](scripts/analysis/replicate_reference.py#L36-L54), [replicate_reference.py](scripts/analysis/replicate_reference.py#L64-L95). Batch groups are formed by **alternating over sorted batch labels using batch identity only** — no perturbation label and no expression value enters the assignment, so the split cannot smuggle signal information into the arms [replicate_reference.py](scripts/analysis/replicate_reference.py#L156-L163).

The outcome is classified by a frozen verdict table. `verdict(stats, tau)` compares `pds_P` (with its CI) against `pds_X` (cross-batch) and the CI of their difference `delta_PX`: overlapping-at-chance data is `NOT_INFORMATIVE`; a difference CI inside the margin is `CONCORDANT`; `pds_X` meaningfully below `pds_P` is `OVERSTATING` (the pooled reference was too generous); `pds_X` above is `UNDERSTATING`; and a CI that straddles zero yet extends past the margin is `INCONCLUSIVE` — *absence of evidence is never concordance* [test_replicate_reference.py](tests/test_replicate_reference.py#L86-L108). The eligibility gate `eligible(...)` computes per-perturbation which arms can be supported at the requested depth before any scoring, keeping arm comparisons matched rather than post-hoc [replicate_reference.py](scripts/analysis/replicate_reference.py#L166-L178). Canonical outputs for this study live under `results/replicate_reference/`; the provenance conventions are covered in [Canonical Results & Provenance](24-canonical-results-and-provenance).

## Contract Tests That Pin the Reference

`tests/test_replicate_reference.py` runs from committed code alone — no workspace, no atlas, no GEO download — and pins "the three things that would silently invalidate the study if they drifted, and one that already did go wrong once and was caught by an anchor check" [test_replicate_reference.py](tests/test_replicate_reference.py#L1-L10).

| Test | Contract | Drift prevented |
|---|---|---|
| `test_both_scorers_equal_the_packaged_pds` | `rr.per_pert_pds(...).mean()` and `tp.per_allele_pds(...).mean()` equal `tie_aware_pds(...)` exactly (`abs=1e-12`) across noise levels 0.2/1.0/5.0 [test_replicate_reference.py](tests/test_replicate_reference.py#L26-L35) | the study scoring through a lookalike scorer instead of the manuscript's harness |
| `test_a_degenerate_panel_scores_chance_not_a_win` | identical profiles → exactly 0.5 [test_replicate_reference.py](tests/test_replicate_reference.py#L38-L41) | mid-rank tie handling regressing into sort-order wins |
| `test_batch_groups_partition_without_overlap` | the batch split is a true partition with sizes differing by ≤1 [test_replicate_reference.py](tests/test_replicate_reference.py#L43-L48) | overlapping arms that let batch terms cancel across conditions |
| `test_molecule_halves_are_exact_and_disjoint` | `h1.sum() == n`, `h2.sum() == n`, `h1 + h2 <= counts` [test_replicate_reference.py](tests/test_replicate_reference.py#L50-L60) | binomial thinning that matches depth only in expectation |
| `test_the_shifted_log_transform_cancels_depth_in_a_delta` | the primary transform's depth term is gene-independent and vanishes from a difference, unlike `log2(CPM+1)` [test_replicate_reference.py](tests/test_replicate_reference.py#L62-L76) | depth-ladder artefacts contaminating cross-depth comparisons |
| `test_the_legacy_replicate_reference_rule_matches_the_frozen_decision_table` | every verdict case above [test_replicate_reference.py](tests/test_replicate_reference.py#L78-L108) | silent decision-rule drift after preregistration |
| `test_the_exact_sibling_test_enumerates_and_reports_its_floor` | five pairs → 32 sign patterns → two-sided p floor 2/32 [test_replicate_reference.py](tests/test_replicate_reference.py#L110-L116) | p-value floors reported below their combinatorial minimum |

The first test deserves emphasis: the package exposes only the *mean* PDS, while the study needs per-row values so the paired statistic has a per-unit atom. The tests therefore force the per-row implementations to aggregate to the packaged function **exactly** — "the mean of the rows must equal it exactly, or the study is not measuring the quantity the paper reports" [test_replicate_reference.py](tests/test_replicate_reference.py#L16-L25). The broader test-as-contract philosophy is described in [Tests as Repository Contracts](25-tests-as-repository-contracts).

## Companion Diagnostic: Split-Half Top-k (Hit@k)

`scripts/analysis/split_half_topk.py` reframes the identical experiment as the question an experimenter actually faces: *does the true allele reach a shortlist of the k most similar candidates?* It shares verbatim the build-half construction, evaluation-half candidate profiles, L2-normalised cosine distance, 15 seeds, five splits, 300-cell subsample cap and five-cell minimum from `oracle_ceiling.py` — "changing any of these makes this a different harness" — and adds only that the rank behind each percentile is retained and an indicator is aggregated instead of a percentile [split_half_topk.py](scripts/analysis/split_half_topk.py#L1-L15), [split_half_topk.py](scripts/analysis/split_half_topk.py#L42-L54).

Two design decisions are worth internalising. First, Hit@k **cannot be derived** from the committed percentile table: the mean of a 0/1 indicator is not a function of the mean of its argument (rank 1 in seven seeds and rank 60 in eight ≈ same mean percentile as rank 30 in all fifteen, wildly different Hit@1) — hence the re-run [split_half_topk.py](scripts/analysis/split_half_topk.py#L7-L19). Second, tie handling for the indicator uses the *expected hit under uniform tie-breaking*: with `less` candidates strictly closer and `eq` at the target's distance, `P(rank ≤ k) = clip(k − less, 0, eq) / eq`, reducing to the plain indicator when `eq == 1`; on the committed run exactly one variant produced ties [split_half_topk.py](scripts/analysis/split_half_topk.py#L121-L139). The shortlist lengths are hard-coded `KS = (1, 3, 5, 10)` with an explicit anti-HARKing rationale — "a k chosen after seeing the curves would be a threshold moved to fit the result" [split_half_topk.py](scripts/analysis/split_half_topk.py#L51-L54). Aggregation follows `summarize_variant`'s distinct-variant unit (mean over seeds, then splits, then the 308 distinct variants behind the 518 unit rows), the null is `min(k/N, 1)` computed **per gene pool** because pools differ by gene (98, 92, 254, 26 candidates), and the script re-derives the committed `pds` column as it goes and *refuses to write anything on disagreement* — making the two tables provably the same run of the same harness [split_half_topk.py](scripts/analysis/split_half_topk.py#L223-L246).

## API Summary

| Entry point | Role | Key parameters | Returns |
|---|---|---|---|
| `resolution_report(X, labels, control=...)` | one-call report; computes the reference among four axes | `depth=50`, `n_seeds=8`, `seed=0`, `n_boot=1000`, `with_window=True`, `candidate_mask=None`, `cross_seed=True` [report.py](pertresolve/resolution/report.py#L171-L198) | `ResolutionReport` |
| `resolution_profiles(...)` | the expensive cut: `n_seeds × 4` disjoint groups, reusable across candidate sets [report.py](pertresolve/resolution/report.py#L206-L248) | `depth`, `n_seeds`, `perturbations` | `ResolutionProfiles` |
| `score_profiles(pset, ...)` | scores one candidate set against pre-formed profiles [report.py](pertresolve/resolution/report.py#L251-L271) | `n_boot`, `seed`, `candidate_mask`, `cross_seed` | `ResolutionReport` |
| `tie_aware_pds(query, truth, candidate_mask)` | the scorer itself: mean tie-aware cosine PDS [scaling.py](pertresolve/resolution/scaling.py#L436-L455) | `candidate_mask` follows the row denominator | `float` |
| `group_profiles(X, labels, control, depth, n_groups=4, seed)` | disjoint cutting with shared-reference default [profiles.py](pertresolve/resolution/profiles.py#L84-L135) | `shared_reference=True`, `perturbations` | `GroupedProfiles` |
| `verdict(stats, tau)` (analysis script) | frozen P/W/X decision table [test_replicate_reference.py](tests/test_replicate_reference.py#L78-L88) | `tau` margin | `"CONCORDANT"` / `"OVERSTATING"` / `"UNDERSTATING"` / `"NOT_INFORMATIVE"` / `"INCONCLUSIVE"` |

The CLI entry (`pertresolve-resolution`, defined in `pertresolve/resolution/cli.py`) wraps the same report for `.h5ad` inputs, and the AnnData ingestion contract it relies on is documented in [CLI & AnnData Contract](21-cli-and-anndata-contract).

## Where to Read Next

This page sits inside the Resolution Diagnostics Core. The natural progression: [Detection & Identification Windows](9-detection-and-identification-windows) for the control-facing sibling axis that also uses split halves but at the energy-distance level, [Energy Distance Between Cell Sets](10-energy-distance-between-cell-sets) for that distance function, [Unbiased Signal & Noise Estimation](11-unbiased-signal-and-noise-estimation) for the `eta2` model that explains why the shared-reference rule matters, and [Saturation, Ties & Interpretation Pitfalls](13-saturation-ties-and-interpretation-pitfalls) before quoting any reference value in a leaderboard context. For the model-facing side of the same scorer, continue to [Perturbation Discrimination Score](14-perturbation-discrimination-score).