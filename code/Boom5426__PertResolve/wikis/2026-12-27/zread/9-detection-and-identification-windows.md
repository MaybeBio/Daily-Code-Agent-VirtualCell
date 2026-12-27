

Before any model is scored on a perturbation dataset, PertResolve asks two questions that sound similar but are empirically independent: **can this measurement see the perturbation at all** (detection), and **can this measurement tell the perturbation apart from the other perturbations** (identification)? The first lives in [pertresolve/resolution/window.py](pertresolve/resolution/window.py#L1-L19), which computes a per-perturbation *detection window* against the control condition; the second lives in [pertresolve/resolution/scaling.py](pertresolve/resolution/scaling.py#L234-L309) and [pertresolve/resolution/report.py](pertresolve/resolution/report.py#L290-L304), which compute a per-perturbation *identification window* against each perturbation's closest competitor. Both are surfaced through the `ResolutionReport` and the `pertresolve-resolution` CLI as independent axes — neither gates, replaces, or implies the other. This page explains what each window measures, how the gates are defined, where the two diverge, and what the test suite pins down about their behavior.

Sources: [window.py](pertresolve/resolution/window.py#L1-L19), [report.py](pertresolve/resolution/report.py#L1-L13), [scaling.py](pertresolve/resolution/scaling.py#L234-L245)

## Two Questions, Two Independent Windows

**Detection** asks whether a perturbation is distinguishable from the control condition at all. The implementation compares the distance between two halves of the same perturbation's cells (the perturbation's own sampling variation) with the distance between that perturbation and the control. If the two are comparable, the perturbation's noise is as large as its effect and nothing can be said about it. **Identification** asks whether a perturbation is distinguishable from the *other perturbations* — and the module documentation is explicit that detection does not imply identification: several perturbations can each depart from the control while remaining indistinguishable from one another, and it is identification, not detection, that a discrimination score requires. A benchmark can pass the first gate and have nothing for a discrimination metric to reward.

Sources: [window.py](pertresolve/resolution/window.py#L1-L19), [window.py](pertresolve/resolution/window.py#L10-L14)

The report layer enforces this independence structurally. The `ResolutionReport` docstring states that "detection is not a logical precondition for identification," and inside `score_profiles` the identification rule is described as "a separate empirical axis. It uses the nearest-competitor separation and its split-to-split spread; it is not gated on the control comparison." Conversely, detection is measured against the control alone, so it does not depend on which candidate perturbations are being scored — it is computed once in `resolution_profiles`, while identification (like the split-half reference and ordering recovery) is candidate-set dependent and re-scored per candidate set.

Sources: [report.py](pertresolve/resolution/report.py#L10-L12), [report.py](pertresolve/resolution/report.py#L290-L292), [report.py](pertresolve/resolution/report.py#L188-L191)

Both windows draw from the same raw material — independently random splits of the same cells — but evaluate different comparators with different noise floors:

```mermaid
flowchart TB
    X["X: (n_cells, K) matrix + labels + control"] --> S["n_seeds independent cell splits (default 8)"]
    S --> DET
    S --> IDENT
    subgraph DET["Detection window — window.py"]
        D1["d_self: energy distance between two halves<br/>of the same perturbation (noise floor)"]
        D2["d_null: energy distance from the perturbation<br/>to the control (effect)"]
        G1["Gate: rankable = (d_null − d_self) ><br/>95% spread of d_self"]
        D1 --> G1
        D2 --> G1
    end
    subgraph IDENT["Identification window — scaling.py + report.py"]
        N1["Nearest competitor chosen on one profile,<br/>measured on the other (cross-fitted)"]
        N2["Debiased separation = distance − 2·η²"]
        G2["Gate: identified = mean separation ><br/>95% split-to-split spread"]
        N1 --> N2 --> G2
    end
    G1 --> R["ResolutionReport"]
    G1 -->|"- detection_fraction"| R
    G2 -->|"- identification_fraction"| R
    R --> O["details: identified, separations,<br/>separation_spread (per perturbation)"]
```

Sources: [report.py](pertresolve/resolution/report.py#L3-L8), [window.py](pertresolve/resolution/window.py#L54-L72), [report.py](pertresolve/resolution/report.py#L364-L372)

## The Detection Window: Perturbation vs Control

The distance underlying the detection window is the **energy distance** between two sets of cells: `2·E|A−B| − E|A−A′| − E|B−B′|`, zero when two samples come from the same distribution and positive otherwise. The module deliberately computes it on cells rather than averaged profiles, and it responds to differences in spread and shape, not just location — a perturbation that changes the variability of a program without moving its average is not scored as absent. Its computation is quadratic in the sample sizes, which is why every call subsamples to a fixed `depth` of cells per half.

Sources: [window.py](pertresolve/resolution/window.py#L16-L18), [window.py](pertresolve/resolution/window.py#L30-L51)

The `detection_window` function then runs `n_seeds` independent random halvings. For each seed, it draws `depth` control cells and splits each perturbation's cells into two disjoint halves of `depth`; the two energy distances per perturbation per seed are `energy_distance(first, second)` (self) and `energy_distance(first, ctrl)` (null). Per-perturbation statistics are medians over seeds: `d_self` (the reproducibility floor), `d_null` (distance to control), `width` (the 2.5th–97.5th percentile spread of `d_self` across splits), `signal = d_null − d_self`, and `ratio = d_self / d_null` — near 1 the window is closed, well below 1 it is open. The detection-eligibility gate is **`rankable = signal > width`**: the effect must clear the perturbation's own noise *by more than the margin that noise itself wobbles across splits*.

Sources: [window.py](pertresolve/resolution/window.py#L135-L148), [window.py](pertresolve/resolution/window.py#L149-L155), [window.py](pertresolve/resolution/window.py#L58-L72)

```mermaid
flowchart TD
    A["Loop seeds s = 0 … n_seeds−1 (RandomState(seed + s))"] --> B["Draw `depth` control cells (without replacement)"]
    B --> C["For each perturbation with ≥ 2·depth cells"]
    C --> D["Shuffle its cell indices"]
    D --> E["first = idx[:depth], second = idx[depth:2·depth]"]
    E --> F["self draw: energy_distance(first, second)"]
    E --> G["null draw: energy_distance(first, ctrl)"]
    F --> H["d_self = median over seeds<br/>width = pct(97.5) − pct(2.5) of self draws"]
    G --> I["d_null = median over seeds"]
    H --> J["signal = d_null − d_self<br/>ratio = d_self / d_null"]
    I --> J
    J --> K["rankable = signal > width"]
```

Sources: [window.py](pertresolve/resolution/window.py#L133-L155)

The result is a `WindowResult` dataclass with a `rankable_fraction` property (the share of perturbations whose effect clears their own replicate noise — this becomes the report's `detection_fraction`) and a `to_frame()` export for per-perturbation inspection:

| Field | Meaning |
|---|---|
| `perturbations` | Names kept for scoring, in row order |
| `d_self` | Median split-half energy distance — the reproducibility floor |
| `d_null` | Median energy distance from the perturbation to the control |
| `ratio` | `d_self / d_null`; near 1 = closed window, well below 1 = open |
| `signal` | `d_null − d_self`, the margin the effect clears its noise by |
| `width` | 95% spread of `d_self` across splits — the margin to clear |
| `rankable` | `signal > width`, per perturbation (detection axis only) |
| `n_seeds`, `depth` | Independent splits behind each median; cells per half |

Sources: [window.py](pertresolve/resolution/window.py#L54-L95), [report.py](pertresolve/resolution/report.py#L334-L335)

Two configuration knobs materially shape the result. `depth` is quadratic cost and *also semantic*: the docstring warns that a shallower comparison detects less, so depth "sets what 'detectable' means" — which is why it is "a declared parameter rather than a default buried in the code." `n_seeds` controls how many independent halvings back each median. The function validates its inputs strictly: it raises `ValueError` if the control label is absent, and if no perturbation has `2 * depth` cells (perturbations below the threshold are silently filtered into the usable set, never fabricated).

> [!TIP]
> Changing `depth` changes *which perturbations are detectable*, not just runtime — a perturbation detectable at depth 50 may fall below the gate at depth 20 because both `d_self` and the energy distances themselves depend on the subsample size. Always report `depth` alongside any detection fraction.

Sources: [window.py](pertresolve/resolution/window.py#L107-L109), [window.py](pertresolve/resolution/window.py#L117-L131), [window.py](pertresolve/resolution/window.py#L129-L131)

## The Identification Window: Perturbation vs Closest Competitor

The identification window's comparator is not the control but each perturbation's **nearest competitor**. The rationale in `nearest_neighbour_rho2` is sharp: a discrimination score asks whether a perturbation's own measurement is nearer than *every* competitor, which only its closest competitor can spoil. The mean pairwise separation (`rho2`) can be large while the nearest neighbour is buried in noise — on synthetic configurations of known geometry, the mean ranks the attainable score at Spearman 0.31 while the nearest-neighbour quantity ranks it at 0.93. This is the same conclusion the package init records: "the nearest competitor does" govern discrimination, making `rho2_nn_median` the relevant quantity for model-ranking resolution.

Sources: [scaling.py](pertresolve/resolution/scaling.py#L236-L245), [scaling.py](pertresolve/resolution/scaling.py#L244-L245), [__init__.py](pertresolve/resolution/__init__.py#L26-L31)

The raw distance between perturbation profiles is contaminated by per-profile sampling noise `η²`, so the measured separation is debiased: between two single measurements the expected noise contribution is `2·η²` ("two single measurements, not two means"), and the debiased nearest-competitor squared separation is `distance − 2·η²`. Crucially, the estimator is **cross-fitted**: choosing the nearest competitor and measuring its distance on the same data biases the result downward, because the chosen pair is the one whose noise happened to be most negative. So the competitor is chosen on one measurement and its distance evaluated on the other, and the two directions are averaged.

Sources: [scaling.py](pertresolve/resolution/scaling.py#L247-L250), [scaling.py](pertresolve/resolution/scaling.py#L303-L307)

The identification *gate* then mirrors the detection gate's logic, but over splits rather than within a perturbation. In `score_profiles`, per-split nearest-competitor separations are formed against that split's own noise and averaged; the split-to-split 95% spread is computed; a perturbation is **identified** when `mean separation > spread`; and `identification_fraction` is the share identified. With fewer than three splits the spread is not estimable, so the fraction is reported as `NaN` and a note is added ("identification needs at least three cell splits to estimate its spread") rather than silently falling back to a weaker test that "would read as the same quantity." The per-perturbation vectors (`identified`, `separations`, `separation_spread`) are preserved in `report.details`, aligned with the perturbation order, so callers can compare the independent detection and identification vectors without re-running.

Sources: [report.py](pertresolve/resolution/report.py#L281-L288), [report.py](pertresolve/resolution/report.py#L290-L304), [report.py](pertresolve/resolution/report.py#L364-L372)

An optional **cross-seed identification reference** addresses a residual instability: `nearest_neighbour_rho2` cross-fits within a seed, but every seed still re-chooses the competitor, and when several competitors are near-tied the choice churns between seeds — churn that is then charged to the measurement's noise where it is indistinguishable from a genuinely unstable separation. `cross_seed_separations` fixes each perturbation's competitor from one fold of seeds and evaluates it only on seeds that took no part in choosing it. The measured churn on the project's own data is substantial — `median(spread) / median(separation)` of 3.587 for Norman and 4.303 for Adamson against 1.094 for a Gaussian synthetic matched on `rho2_nn` and pool size. This reference requires at least four seeds, is reported in `details` under `cross_seed_*` keys, and — as the docstring insists — is "reported beside the released quantity, never in place of it."

> [!TIP]
> When averaging over multiple cell splits yourself, follow the caller contract in `nearest_neighbour_rho2`: average the `separations` across splits and summarise once afterwards — never average the profiles first. Averaged profiles carry only `1/n_splits` of the noise that `η²` describes, so the debiasing term over-subtracts and drives every separation negative.

Sources: [scaling.py](pertresolve/resolution/scaling.py#L312-L323), [scaling.py](pertresolve/resolution/scaling.py#L272-L276), [report.py](pertresolve/resolution/report.py#L310-L329)

## Where the Two Windows Diverge

Because the axes answer different empirical questions, they differ on every design dimension — comparator, distance, noise floor, gate arithmetic, and coupling to the candidate set:

| Dimension | Detection window | Identification window |
|---|---|---|
| Question asked | Is the perturbation distinguishable from the control at all? | Is it distinguishable from the *other perturbations*? |
| Module | `pertresolve/resolution/window.py` | `pertresolve/resolution/scaling.py` + `report.py` |
| Comparator | Control condition | Closest (cross-fitted) competitor |
| Distance measure | Energy distance on raw cells (whole distribution, shape-sensitive) | Squared distance between profile means, debiased by `2·η²` |
| Noise floor | `d_self`: split-half energy distance of the same perturbation | `2·η²` per-profile sampling noise |
| Gate criterion | `signal = d_null − d_self > width` (95% spread of `d_self`) | `separation > separation_spread` (95% split-to-split spread) |
| Candidate-set dependence | None — computed once in `resolution_profiles` | Yes — re-scored per `candidate_mask` |
| Missing-data policy | Perturbations with `< 2·depth` cells filtered; error if none qualify | Fraction is `NaN` below three splits; note emitted, no fallback |
| Report field | `detection_fraction`, `report.window` | `identification_fraction`, `report.details["identified"]` |
| What it claims to be | Detection-eligibility only — "not an identification or model-ranking verdict" | A separate empirical axis — not gated on the control comparison |

Sources: [window.py](pertresolve/resolution/window.py#L54-L72), [window.py](pertresolve/resolution/window.py#L66-L69), [report.py](pertresolve/resolution/report.py#L42-L46), [report.py](pertresolve/resolution/report.py#L188-L191), [report.py](pertresolve/resolution/report.py#L290-L304), [scaling.py](pertresolve/resolution/scaling.py#L304)

The asymmetry cuts both ways, and the report's docstring guards against over-reading either axis: "these quantities answer different empirical questions. Detection is not a logical precondition for identification, the split-half value is not a hard bound, and no single reference value is used to label a dataset as suitable for model ranking." In practice this means a dataset can show a high detection fraction (perturbations clearly leave the control) with a low identification fraction (they overlap each other), and nothing in the report hides or merges that disagreement.

Sources: [report.py](pertresolve/resolution/report.py#L10-L12)

## Running the Windows: Library and CLI

From Python, the canonical entry point is `resolution_report`, which returns both windows in one object — `print(report.summary())` reports the fractions side by side (`detection … clear their split-half noise`; `identification … separable from their closest competitor`):

```python
from pertresolve.resolution import resolution_report
report = resolution_report(X, labels, control="non-targeting", depth=50)
print(report.summary())
# per-perturbation vectors, aligned with report.details["perturbations"]:
report.window.rankable          # detection gate
report.details["identified"]    # identification gate
```

Sources: [__init__.py](pertresolve/resolution/__init__.py#L13-L15), [report.py](pertresolve/resolution/report.py#L83-L92), [report.py](pertresolve/resolution/report.py#L364-L372)

From the shell, `pertresolve-resolution data.h5ad --perturbation-key perturbation --control non-targeting` runs the same report on an AnnData file, writing `resolution_report.json` and — when the window is computed — `resolution_window.csv` (the `WindowResult.to_frame()` table) to `--out`. The CLI deliberately refuses to guess: skipping the window leaves the detection fraction unavailable rather than fabricated, and `--out` paths inside the repository's own `results/` directory are rejected by the explicit path guard.

| CLI flag | Effect on the windows |
|---|---|
| `--depth` (default 50) | Cells per half/group; a perturbation needs `2·depth` cells for detection, `4·depth` for the profile groups |
| `--n-seeds` (default 8) | Independent cell splits; ≥ 3 needed for the identification spread, ≥ 4 for the cross-seed reference |
| `--no-window` | Skips the detection window (the slowest, quadratic-in-depth part); detection fraction becomes unavailable |
| `--no-cross-seed` | Skips the optional cross-seed identification reference; primary axes unchanged |
| `--out DIR` | Writes `resolution_report.json` + `resolution_window.csv` (per-perturbation detection table) |

Sources: [cli.py](pertresolve/resolution/cli.py#L1-L7), [cli.py](pertresolve/resolution/cli.py#L63-L88), [cli.py](pertresolve/resolution/cli.py#L121-L144), [report.py](pertresolve/resolution/report.py#L144-L146)

A self-contained demo exercising both windows end to end ships in the repository: `python examples/run_resolution_demo.py` loads `data/demo/pertresolve_resolution_demo.npz` and calls `resolution_report` with `with_window=True`, printing the four-axis summary.

Sources: [examples/run_resolution_demo.py](examples/run_resolution_demo.py#L31-L43)

## Behavioral Contracts Verified by Tests

The calibration test suite treats the two windows as frozen protocols whose arithmetic may not drift. `test_window_replay_is_bit_identical_to_the_released_detection` re-derives the control draws and halvings independently and asserts `np.array_equal` on every field of the detection window (`d_self`, `d_null`, `width`, `signal`, `rankable`) — the rationale, stated in the test module docstring, is that "if a replay drifted by one RNG call, or a copy by one operation, every false-positive rate built on it would describe some other rule."

Sources: [test_resolution_calibration.py](tests/test_resolution_calibration.py#L1-L12), [test_resolution_calibration.py](tests/test_resolution_calibration.py#L57-L64)

On the identification side, the plate-centred identification test asserts that the standalone analysis script's rule is *exactly* the released one: with no centring, `pc.identify(rel, eta, mask)` must equal `score_profiles(...).details["identified"]` array-for-array, across masked and unmasked candidate sets. The same module documents the known failure mode the calibration arms probe: an uncorrected plate effect makes perturbations with no effect identifiable — `test_centring_removes_additive_plate_effect` shows the released rule flags ≥ 90% of plate-confounded null units while the corrected rule flags ≤ 10%, and `test_beta_removes_plate_mean_error_in_expectation` verifies the correction targets exactly the plate-mean error term. Similarly, the detection calibration constructs a four-plate dataset where a null unit confounded onto a plate is marked rankable by the released rule but not by the plate-matched variant — evidence that both windows report on the measurement, including its confounds, rather than smoothing them away.

Sources: [test_resolution_plate_centred_id.py](tests/test_resolution_plate_centred_id.py#L1-L11), [test_resolution_plate_centred_id.py](tests/test_resolution_plate_centred_id.py#L65-L77), [test_resolution_plate_centred_id.py](tests/test_resolution_plate_centred_id.py#L104-L134), [test_resolution_calibration.py](tests/test_resolution_calibration.py#L159-L167)

## Where to Go Next

To see these windows produced step by step on a real dataset, start with the [Dataset Resolution Walkthrough](4-dataset-resolution-walkthrough). The underlying primitives get dedicated coverage on adjacent pages: the split-half statistic that supplies the detection window's noise floor is dissected in [Split-Half Reproducibility Reference](8-split-half-reproducibility-reference); the energy distance itself in [Energy Distance Between Cell Sets](10-energy-distance-between-cell-sets); the `η²`/`δ²` noise model behind the identification debiasing in [Unbiased Signal & Noise Estimation](11-unbiased-signal-and-noise-estimation); and the interpretation traps that arise once these windows are closed in [Saturation, Ties & Interpretation Pitfalls](13-saturation-ties-and-interpretation-pitfalls). For how the frozen arithmetic above is guarded by the test suite at large, see [Tests as Repository Contracts](25-tests-as-repository-contracts).