

Every "is this perturbation distinguishable from control?" question in PertResolve bottoms out in one primitive: the **energy distance** between two sets of single cells. This page documents that primitive exactly as implemented — its statistical definition, its NumPy realization, its computational cost, and the single consumer that turns it into a per-perturbation detection verdict. The window semantics built on top of it belong to the previous page; the profile-space signal/noise machinery that deliberately does *not* use it belongs to the next one.

Sources: [window.py](pertresolve/resolution/window.py#L1-L19), [\_\_init\_\_.py](pertresolve/resolution/__init__.py#L19-L24)

## Position in the Resolution Stack

The energy distance lives at the very bottom of the resolution layer: one pure function in `pertresolve/resolution/window.py`, exported through the package root alongside its only consumer, `detection_window`. Nothing else in the library calls it. The report layer attaches the resulting `WindowResult` to a `ResolutionProfiles` object and reduces it to a single scalar — `detection_fraction` — while the CLI exposes it as the slowest, skippable part of the pipeline. The prerequisite for reading the diagram: `resolution_report()` is the four-axis entry point, and only the *detection* axis (perturbation vs. control) flows through the energy distance; the *identification* axis (perturbation vs. nearest competitor) is computed in `scaling.py` from squared Euclidean distances on averaged profiles, a different statistic on different inputs.

```mermaid
flowchart TD
    X["Cell matrix X (n_cells × K) + labels"] --> ED["energy_distance(a, b)<br/>2·E‖A−B‖ − E‖A−A′‖ − E‖B−B′‖"]
    ED --> DW["detection_window()<br/>per seed: two disjoint halves vs. control draw"]
    DW --> WR["WindowResult<br/>d_self, d_null, signal, width, rankable"]
    WR --> RP["resolution_profiles()<br/>window attached, seeds capped at min(n_seeds, 8)"]
    RP --> SP["score_profiles()<br/>detection_fraction = window.rankable_fraction"]
    RP --> CLI["pertresolve-resolution CLI<br/>--no-window skips the slowest part"]
    scaling["scaling.py: squared distances on mean profiles<br/>(identification axis — no energy distance here)"] -.->|independent axis| SP
```

The design intent is stated in the window module's own header: detection and identification are different questions, and the energy distance exists so that the detection answer is computed **on cells, not on averaged profiles** — "so a detection result does not depend on averaging having preserved the difference."

Sources: [window.py](pertresolve/resolution/window.py#L16-L18), [window.py](pertresolve/resolution/window.py#L27-L27), [\_\_init\_\_.py](pertresolve/resolution/__init__.py#L54-L65), [report.py](pertresolve/resolution/report.py#L238-L242), [cli.py](pertresolve/resolution/cli.py#L79-L81)

## The Metric: Definition and Why Not a Mean Distance

`energy_distance(a, b)` implements the classical energy statistic: `2 · E‖A−B‖ − E‖A−A′‖ − E‖B−B′‖`, where `A`, `A′` are independent draws from sample `a` and `B`, `B′` from sample `b`, and `‖·‖` is Euclidean distance. The docstring pins the two properties that matter: it is **zero when the two samples come from the same distribution and positive otherwise**, and — unlike a distance between means — it **responds to differences in spread and shape**, "so a perturbation that changes the variability of a programme without moving its average is not scored as absent."

Sources: [window.py](pertresolve/resolution/window.py#L30-L45)

The between-set term `E‖A−B‖` grows when the two clouds sit apart; the within-set terms `E‖A−A′‖` and `E‖B−B′‖` measure each cloud's own diameter. The statistic is therefore a contrast: separation in excess of what each cloud's internal spread would produce on its own. This is exactly the contrast the detection question needs — the alternative to comparing against the control is comparing the perturbation's two halves against *each other*, and the decision becomes "is the cross-distance larger than the self-distance?" Both quantities are energy distances, so the comparison is apples-to-apples.

Sources: [window.py](pertresolve/resolution/window.py#L5-L14)

Within the resolution package there are two implemented distance conventions, and keeping them distinct is load-bearing. The table below shows only what the code actually computes:

| Quantity | Location | Input | Statistic | Axis served |
|---|---|---|---|---|
| Energy distance | [window.py](pertresolve/resolution/window.py#L30-L51) | raw cells `(n, K)` | `2·E‖A−B‖ − E‖A−A′‖ − E‖B−B′‖` | detection vs. control |
| Squared profile distance | [scaling.py](pertresolve/resolution/scaling.py#L69-L106) | averaged profiles `(n, H, K)` via Gram matrix | `‖S[i] − S[j]‖²` between perturbation means | identification, signal/noise (`δ²`) |

The `scaling.py` estimator is an unbiased-decomposition machinery built on `delta2 = mean‖μᵢ − μⱼ‖²` with a subtracted noise term — a deliberately different mathematical object from the energy statistic, which is why the two modules never share code.

Sources: [scaling.py](pertresolve/resolution/scaling.py#L9-L31), [scaling.py](pertresolve/resolution/scaling.py#L54-L66)

> [!TIP]
> The energy statistic contrasts a cross-cloud distance with each cloud's own diameter; a perturbation that changes only variability, not the mean, still produces a nonzero value — this is the stated reason the metric was chosen over any mean-based comparison.

## Implementation Walkthrough

The entire function is three NumPy expressions and a return. Both inputs are coerced to `float64` first — a defensive choice given that AnnData matrices frequently arrive as `float32`:

```python
a = np.asarray(a, dtype=np.float64)
b = np.asarray(b, dtype=np.float64)
ab = np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).mean()
aa = np.sqrt(((a[:, None, :] - a[None, :, :]) ** 2).sum(-1)).mean()
bb = np.sqrt(((b[:, None, :] - b[None, :, :]) ** 2).sum(-1)).mean()
return float(2 * ab - aa - bb)
```

Each term broadcasts a `(n, K)` sample against itself or its counterpart to form the full `(n_a, n_b)`, `(n_a, n_a)`, or `(n_b, n_b)` grid of pairwise Euclidean distances (`sqrt` of the summed squared coordinate gaps over the last axis), then takes the plain mean over all entries. Two implementation facts are visible directly in the code and worth recording. First, the within-sample means include the **zero self-distance diagonal** — they are V-statistic-style averages over all ordered pairs, without an unbiased `n/(n−1)` correction. Second, the function returns a Python `float`, not a NumPy scalar.

Sources: [window.py](pertresolve/resolution/window.py#L46-L51)

**Cost is quadratic in the sample sizes**, as the docstring states and the broadcasting makes concrete: the between term costs `O(n_a · n_b · K)` floating-point work and the same order of memory for the pairwise grid. At the default working scale (`depth = 50` cells per set, `K ≈ 50` post-PCA dimensions) this is a 2,500-entry grid — trivial per call. The cost only becomes a pipeline concern through *multiplication*: the detection window invokes the function `2 · n_seeds · n_perturbations` times, which is why the report layer documents the window as "the slowest part" of `resolution_report`.

Sources: [window.py](pertresolve/resolution/window.py#L43-L44), [report.py](pertresolve/resolution/report.py#L144-L146)

## Consumer: The Detection Window

`detection_window` is the only caller in the library. Its construction, per seed `s`, is a disjoint-split discipline enforced by construction rather than checked afterwards: the perturbation's cell indices are shuffled once and cut at position `depth`, and the same `first` half is reused for both comparisons — against the *second* half (the self draw) and against the control draw (the null draw).

```mermaid
flowchart LR
    subgraph SD["one seed s — rng = RandomState(seed + s)"]
    C["control cells<br/>choice(control_idx, depth,<br/>replace=False)"] --> N1
    P["perturbation cells<br/>shuffle(idx)"] --> H1["first = idx[:depth]"]
    P --> H2["second = idx[depth:2·depth]"]
    H1 --> N1["self draw:<br/>energy_distance(first, second)"]
    H1 --> N2["null draw:<br/>energy_distance(first, ctrl)"]
    end
    N1 --> MED["median over n_seeds → d_self"]
    N2 --> MED2["median over n_seeds → d_null"]
```

Sources: [window.py](pertresolve/resolution/window.py#L133-L143)

The draw order is deterministic — control sampled first, then perturbations shuffled in `usable` order with one `RandomState(seed + s)` per seed — a detail that becomes contractual in the test section below. After `n_seeds` rounds, aggregation is by **median**, not mean, for both `d_self` and `d_null`; the spread statistic is the 2.5–97.5 percentile range of the self draws alone. The final arithmetic per perturbation is: `signal = d_null − d_self`, `ratio = d_self / d_null` (emitting `NaN` rather than a divide warning when `d_null == 0`, via `np.where` under `np.errstate`), and the gate `rankable = signal > width`.

Sources: [window.py](pertresolve/resolution/window.py#L136-L137), [window.py](pertresolve/resolution/window.py#L145-L155)

The function signature and the `WindowResult` it returns:

| Parameter | Default | Documented effect |
|---|---|---|
| `depth` | `50` | cells per half; cost is quadratic in this, *and* it "sets what 'detectable' means, since a shallower comparison detects less" — kept as a declared parameter, not a buried default |
| `n_seeds` | `8` | independent random halvings behind each median |
| `seed` | `0` | base seed; per-seed RNG is `RandomState(seed + s)` |
| `control` | required | raises `ValueError` if the label is absent |
| `perturbations` | `None` | every non-control label, sorted; each must supply `2·depth` cells or the run raises |

Sources: [window.py](pertresolve/resolution/window.py#L98-L131)

| `WindowResult` field | Meaning (from the dataclass docstring) |
|---|---|
| `d_self` | median split-half distance — the reproducibility floor |
| `d_null` | median distance from the perturbation to the control |
| `ratio` | `d_self / d_null`; near 1 the window is closed, well below 1 it is open |
| `signal` | `d_null − d_self`, the margin the effect clears its own noise by |
| `width` | 95% spread of `d_self` across splits — what a perturbation must clear to be called reproducibly detectable |
| `rankable` | `signal > width`, per perturbation |
| `rankable_fraction` / `to_frame()` | scalar share of rankable perturbations; one-row-per-perturbation `DataFrame` |

Sources: [window.py](pertresolve/resolution/window.py#L54-L95)

## What the Result Means — and What It Does Not

The `rankable` flag answers exactly one question: does this perturbation's distance from control exceed the spread of its own split-half noise? The dataclass docstring is explicit that this "is only the detection axis; it is not an identification or model-ranking verdict." Several perturbations can each pass detection while remaining indistinguishable from *one another* — detection does not imply identification, and the module header argues it is identification, not detection, that a discrimination score actually requires.

Sources: [window.py](pertresolve/resolution/window.py#L10-L14), [window.py](pertresolve/resolution/window.py#L68-L69)

Downstream, `resolution_report` preserves this independence deliberately: `score_profiles` reads `window.rankable_fraction` into `detection_fraction` (or `NaN` when the window was skipped, with a note "detection was not computed" rather than a guess), while identification is scored from nearest-competitor separations with its own spread test — which additionally refuses to produce a number below three splits. The report's `details` dict records `with_window` and `window_n_seeds` so a serialized report states whether detection was measured at all.

Sources: [report.py](pertresolve/resolution/report.py#L334-L341), [report.py](pertresolve/resolution/report.py#L290-L304), [report.py](pertresolve/resolution/report.py#L355-L361)

## Cost Model and Operational Controls

Three controls govern when the energy distance is paid for. At the API level, `resolution_profiles` caps window seeds at `min(n_seeds, 8)` — more report-level seeds do not multiply the quadratic term. At the CLI level, `--no-window` skips the detection window entirely, with the help text honest about the trade: the detection fraction "is then unavailable rather than guessed." And when `--out` is given, the CLI writes the per-perturbation table as `resolution_window.csv` (exactly the `WindowResult.to_frame()` payload) so the numbers can be inspected rather than taken on trust.

Sources: [report.py](pertresolve/resolution/report.py#L238-L242), [cli.py](pertresolve/resolution/cli.py#L79-L81), [cli.py](pertresolve/resolution/cli.py#L85-L87), [window.py](pertresolve/resolution/window.py#L89-L95)

A quality control sits upstream of the metric itself: because energy distance sums coordinate-wise gaps, raw high-dimensional count data would let directions carrying no perturbation signal dominate every pairwise distance. The report's docstring instructs callers to "reduce dimension first for raw counts," and the CLI enforces a sensible path by defaulting `--n-components` to 50 principal components before any distance is computed.

Sources: [report.py](pertresolve/resolution/report.py#L133-L136), [cli.py](pertresolve/resolution/cli.py#L73-L75)

> [!TIP]
> The per-seed RNG call order in `detection_window` — control draw, then perturbation shuffles in `usable` order — is part of the observable contract: the calibration suite replays the released detection and asserts bit-for-bit equality, which is only possible if the sequence of random draws is reproduced exactly.

## Test Contract

Two tests pin the metric from opposite ends. The property test in the report suite checks the statistic itself: 200×5 samples from one normal distribution must give an energy distance within 0.1 of zero, while shifting one sample's mean by 3.0 per coordinate must exceed 1.0 — "the distance underneath detection, checked on its own."

Sources: [test_resolution_report.py](tests/test_resolution_report.py#L224-L231)

The calibration suite checks the *consumer* against provenance rather than truth values: `test_window_replay_is_bit_identical_to_the_released_detection` re-derives the released control-cell draws and half-splits from `scripts/analysis/resolution_calibration_core.py`, recomputes detection "by exactly its arithmetic," and asserts `np.array_equal` on all five outputs (`d_self`, `d_null`, `width`, `signal`, `rankable`). The file's docstring explains the stakes: if a replay drifted by one RNG call, "every false-positive rate built on it would describe some other rule."

Sources: [test_resolution_calibration.py](tests/test_resolution_calibration.py#L1-L12), [test_resolution_calibration.py](tests/test_resolution_calibration.py#L57-L63)

## Interpretation Pitfalls

| Pitfall | Consequence | Guard in the code |
|---|---|---|
| Feeding raw counts in high dimensions | Distances dominated by non-signal directions | Reduce to ~50 PCs first (`report.py` docstring; CLI default) |
| Raising `depth` for "more power" | Quadratic cost blow-up *and* a shifted definition of "detectable" | Depth is a declared parameter; docstring names both effects |
| `d_null == 0` for a saturated perturbation | `ratio` becomes `NaN`, not a crash or `inf` | `np.where(d_null > 0, …)` under `errstate` |
| Reading `rankable` as a ranking verdict | Overclaiming: detection says nothing about competitor separation | Flag docstring: "not an identification or model-ranking verdict" |
| Assuming detection was measured in an old report | Silent absence | `with_window` / `window_n_seeds` in `details`; "detection was not computed" note |

Sources: [window.py](pertresolve/resolution/window.py#L107-L109), [window.py](pertresolve/resolution/window.py#L150-L151), [window.py](pertresolve/resolution/window.py#L68-L69), [report.py](pertresolve/resolution/report.py#L133-L136), [report.py](pertresolve/resolution/report.py#L360-L361)

## Where to Go Next

The window semantics — how `d_self`, `d_null`, and the identification counterpart combine into per-perturbation eligibility gates — are the subject of the previous page. The profile-space estimator that deliberately replaces cells with disjoint group means, and unbiasedly separates `δ²` from `η²`, is the next one. For how the split-half construction reappears as an empirical reference for model scores, continue to the reproducibility page; for the geometric reason a nearest-competitor statistic (not a mean separation) governs ranking, see the graded-predictors page.

- [Detection & Identification Windows](9-detection-and-identification-windows)
- [Unbiased Signal & Noise Estimation](11-unbiased-signal-and-noise-estimation)
- [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference)
- [Graded Predictors & Ordering Recovery](12-graded-predictors-and-ordering-recovery)
