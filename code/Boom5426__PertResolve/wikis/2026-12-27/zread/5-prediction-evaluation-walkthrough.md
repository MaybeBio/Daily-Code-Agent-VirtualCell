

This walkthrough takes you from raw per-variant prediction vectors to a complete, leak-free PertResolve-Eval scorecard. It covers the single-query API (`evaluate_variant`), the ten metrics it returns, the scorer's guardrails, and how a single query scales up to the canonical multi-seed benchmark loop. It is the model-facing counterpart of [Dataset Resolution Walkthrough](4-dataset-resolution-walkthrough): that page measures what your *dataset* can arbitrate; this page scores what your *model* produced. The mathematical detail of each metric family lives in the Deep Dive pages — here we focus on the working loop.

![PertResolve framework overview](https://github.com/Boom5426/PertResolve/blob/main/assets/fig1_overview.png?raw=true)

Sources: [README.md](README.md#L198-L229), [metrics.py](pertresolve/metrics.py#L1-L7)

## Prerequisites and Installation

The evaluation stack is not part of the minimal install. The core package is deliberately NumPy-and-pandas only, so the resolution diagnostics run anywhere; the prediction metrics live behind the `bench` extra because differential-expression fidelity needs SciPy and the analysis tooling needs SciPy, scikit-learn, PyYAML and openpyxl. One subtlety worth knowing before you install: `de_metrics.py` imports SciPy *inside* the functions that need it rather than at module import, so a numpy-only environment can still import the evaluation package — the call fails with a clear import error only when you actually request a DE metric.

```bash
python -m pip install -e ".[bench]"
```

| Workflow | Extra | Key dependencies added |
| :--- | :--- | :--- |
| Core resolution diagnostics (no evaluation) | *(default install)* | numpy, pandas |
| `evaluate_variant` with DE metrics | `[bench]` | scipy, scikit-learn, pyyaml, openpyxl |
| Running the test suite | `[dev]` | pytest |

Sources: [pyproject.toml](pyproject.toml#L33-L48), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L8-L11), [README.md](README.md#L200-L203)

## The Input Contract: Same-Gene Deltas

Everything in PertResolve-Eval is keyed by variant *within the same gene*. You bring two dictionaries — `predicted_deltas` and `real_deltas` — mapping each variant name to a `(n_genes,)` pseudobulk shift vector (predicted and measured, respectively). The scorer's central rule is that `candidate_variants` is the **full same-gene candidate pool** for a paper-style query and **must include `target_variant`**. The contract makes an important distinction explicit: a query can be held out from model fitting while its measured response is still used *by the evaluator* as the scoring target — the model must never see it, but the metric must rank against it.

The end-to-end flow of one query looks like this:

```mermaid
flowchart TD
    A["Assemble per-variant deltas<br/>predicted_deltas / real_deltas"] --> B["Pick target_variant<br/>+ full same-gene candidate pool"]
    B --> C{"real_t_stats and<br/>real_lfc provided?"}
    C -- "yes" --> D["evaluate_variant → 10 metrics"]
    C -- "no" --> E["DE_overlap / DE_LFC_spearman /<br/>direction_agreement = NaN<br/>(7 metrics scored)"]
    D --> F["Interpret against chance:<br/>PDS vs 0.5, Pearson-δ vs 0"]
    E --> F
    F --> G["Aggregate across held-out variants<br/>(variant-level bootstrap)"]
```

Sources: [metrics.py](pertresolve/metrics.py#L53-L58), [README.md](README.md#L200-L218), [test_evaluation_contract.py](tests/test_evaluation_contract.py#L8-L24)

## Step-by-Step: Score One Held-Out Variant

The README's canonical call needs no benchmark download — it works on any dict of per-variant deltas. You pass the prediction and measured delta for the target, the target's name, the full measured-delta dictionary, and the candidate list:

```python
from pertresolve.metrics import evaluate_variant

scores = evaluate_variant(
    pred_delta=predicted_deltas["R175H"],
    real_delta=real_deltas["R175H"],
    target_variant="R175H",
    all_real_deltas=real_deltas,
    candidate_variants=list(real_deltas),
)
print(f"PDS:       {scores['PDS_cos']:.3f}")
print(f"Pearson-δ: {scores['pearson_delta']:.3f}")
```

The README's one-line summary is the interpretive key: **PDS tests allele specificity; Pearson-δ tests response direction.** For paper-style evaluation, retain the full same-gene candidate pool — including the target and both training and held-out candidates — and score held-out queries without ever giving their measured responses to the predictor.

> [!TIP]
> Calling `evaluate_variant` with a single-element candidate pool silently returns PDS = 0.5 for *every* input — the scorer treats a one-candidate ranking as chance rather than dividing by zero. A PDS stuck at exactly 0.5 is therefore most often a pool-construction bug, not a model result.

Every parameter has a precise role; the optional ones unlock metric families rather than changing how existing metrics are computed:

| Parameter | Type | Required | Role in the score |
| :--- | :--- | :--- | :--- |
| `pred_delta` | array `(n_genes,)` | yes | predicted pseudobulk shift for the target |
| `real_delta` | array `(n_genes,)` | yes | measured shift for the target (direction metrics) |
| `target_variant` | str | yes | the variant being scored |
| `all_real_deltas` | dict `{variant: array}` | yes | measured responses for every candidate |
| `candidate_variants` | list of str | yes | ranking pool; **must include the target** |
| `top20_idx` | array of int | no | top-20 highest-variance gene indices from *training* deltas; enables `pearson_delta_top20` |
| `real_t_stats` | array | no | per-gene t-statistics; their **absolute values select** the real top-k DEGs |
| `real_lfc` | array | no | signed DE effect sizes on the same gene scale as `real_delta`; the rank target for `DE_LFC_spearman` |
| `de_top_k` | int | no (default 50) | size of the DEG set for all DE metrics |

If you need to *generate* the DE metadata rather than receive it, the package ships the matching helper: `compute_de_genes(X, variant_mask, wt_mask, n_sub=300)` runs a per-gene Welch t-test (subsampled to 300 cells per side) and returns `(t_stats, lfc, p_vals)`. Its `lfc` is the variant mean minus the reference mean **on the input scale** — it is a signed effect size, not a log-fold change unless your matrix is already on a log scale. Feed its outputs directly as `real_t_stats` and `real_lfc`.

Sources: [README.md](README.md#L200-L218), [metrics.py](pertresolve/metrics.py#L14-L58), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L14-L39)

## Reading the Ten Scores

`evaluate_variant` always returns the same ten keys. Three metric families answer three different questions, and their degenerate-case behavior differs by design:

| Key | Family | Question answered | Verified edge-case behavior |
| :--- | :--- | :--- | :--- |
| `PDS_cos`, `PDS_L1`, `PDS_L2` | Ranking | Is the correct variant ranked first among same-gene candidates? | Zero-vector prediction → 0.5; non-finite prediction → `ValueError`; single candidate → 0.5 |
| `pearson_delta` | Direction | Does the prediction recover the measured shift's direction across all genes? | Zero-variance input on either side → 0.0 |
| `pearson_delta_top20` | Direction | Same, restricted to the top-20 highest-variance genes (the SCALE convention) | Falls back to `pearson_delta` when `top20_idx` is not given; same 0.0 degenerate rule |
| `delta_cosine` | Direction | Angular alignment, insensitive to magnitude | Zero-norm on either side → 0.0 |
| `MAE` | Direction | Mean absolute magnitude error (lower is better, no fixed chance level) | No guard — magnitude errors pass through |
| `DE_overlap` | DE fidelity | Fraction of the real top-k DEGs recovered in the predicted top-k | Both top-k sets selected by absolute values |
| `DE_LFC_spearman` | DE fidelity | Rank agreement of signed effects *on the t-stat-selected genes*; a rank metric, not a calibration metric | Zero variance on the selected set → 0.0 |
| `direction_agreement` | DE fidelity | Fraction of top-k real DEGs where the predicted sign matches | Mean of sign equality on the selected set |
| `DE_overlap` / `DE_LFC_spearman` / `direction_agreement` *(without DE metadata)* | — | — | Returned as `NaN`, not omitted |

A useful mental check comes from the repository's own regression contract: when the prediction *equals* the measured delta and the pool is the full same-gene set, the contract asserts `PDS_cos == 1.0` and `pearson_delta == 1.0` exactly. If your real model produces those values, suspect a leak before celebrating.

> [!TIP]
> Note the asymmetry between the two "zero" behaviors: a zero *prediction* scores PDS 0.5 (chance) because it carries no ranking information, while a zero-*variance* delta scores Pearson 0.0 because correlation is undefined and the code reports the degenerate case as no agreement. Reading a 0.0 Pearson as "anti-correlated" is a common misread.

The difference between naive and paper-style pool construction is where most self-evaluations go wrong:

| | Naive two-vector scoring | Paper-style same-gene pool |
| :--- | :--- | :--- |
| Candidate pool | `["R175H"]` only | `list(real_deltas)` — every variant of the gene |
| PDS result | Always 0.5 (single-candidate chance) | Meaningful rank against 25–255+ competitors |
| What it measures | Nothing about allele specificity | Whether the model identifies the *allele*, not just the gene programme |
| Leak risk | None (trivially) | None *if* held-out measured responses never reach the model |

Sources: [metrics.py](pertresolve/metrics.py#L47-L87), [pds.py](pertresolve/evaluation/pds.py#L79-L143), [direction_metrics.py](pertresolve/evaluation/direction_metrics.py#L5-L35), [de_metrics.py](pertresolve/evaluation/de_metrics.py#L42-L94), [test_evaluation_contract.py](tests/test_evaluation_contract.py#L8-L24)

## Guardrails the Scorer Enforces

The PDS scorer is defensive in ways the test suite documents as load-bearing properties, not conveniences. Three matter directly to anyone interpreting scores. First, **chance is 0.5 at every candidate-set size**: the mid-rank normalization `1 − avg_rank / (n − 1)` is pinned by a parametrized test across pools from 2 to 100 candidates, which is what makes "at chance" comparisons meaningful across genes whose pools range from 26 to 255 variants. Second, **uniform candidate subsampling does not move the expected score** — shrinking the pool changes only the variance, never the mean — and this invariance is what legitimizes candidate-matched comparisons between differently sized genes. Third, **a non-finite prediction is refused, not scored**: the docstring records the incident this guards, where a model's NaN predictions produced a score of 1.020 on 26 candidates under an unguarded implementation — a value outside the metric's own range. Small pools make this likelier, because one unscorable entry is a larger share of the ranking.

Tie handling is equally deliberate. Distances that agree to within 1e-12 share the *average* of their tied ranks, and a prediction that is exactly equidistant from all candidates scores exactly 0.5 regardless of dictionary ordering. The guardrails translate into a practical troubleshooting table:

| Symptom | Cause | Resolution |
| :--- | :--- | :--- |
| `ValueError: prediction for '…' contains non-finite values` | NaN or ±Inf in `pred_delta` | Sanitize model output; PDS is undefined for non-finite predictions and reports them rather than scoring |
| PDS pinned at exactly 0.5 | Zero-vector prediction, fully tied ranking, or single-candidate pool | Check prediction norm and re-verify the candidate list includes real competitors |
| `PDS_cos == 1.0` with `pearson_delta == 1.0` on a "held-out" query | Prediction equals the measured delta — a holdout leak | Audit that the model never saw the target's measured response |
| `pearson_delta == 0.0` on a plausible prediction | Zero-variance delta (constant prediction or constant target) | Inspect the vectors before interpreting 0.0 as disagreement |
| DE metrics all `NaN` | `real_t_stats` / `real_lfc` not supplied | Run `compute_de_genes` and pass both arrays |
| `ValueError: shared_mean has length … but the profiles have …` (residual axis) | Shared component computed on a different gene scale | Recompute the mean on the same `(n_genes,)` profiles |

The residual axis deserves one paragraph here because it changes your interpretation, not your call signature. `residual_pds_score` removes a gene-shared component from every measured profile before ranking, asking the allele-level question directly; the shared mean is a **required argument** precisely so the caller must declare which variants went into it — passing a mean that includes held-out variants leaks their measured responses into the score. It is an additional axis, not a replacement for `pds_score`. The full treatment is in [Residual PDS for Allele Specificity](15-residual-pds-for-allele-specificity).

Sources: [test_pds.py](tests/test_pds.py#L1-L25), [test_pds.py](tests/test_pds.py#L97-L172), [pds.py](pertresolve/evaluation/pds.py#L109-L142), [pds.py](pertresolve/evaluation/pds.py#L30-L76)

## From One Query to the Benchmark: The Canonical Scoring Loop

A single `evaluate_variant` call scores one held-out variant. The paper's model comparison scales this up with two conventions that your own evaluation should mirror. The canonical generator, `scripts/analysis/score_definitive.py`, rebuilds `real_deltas` from single-cell matrices **fifteen times** (`NSEED = 15`), each time subsampling up to 300 cells per variant and reference (`NSUB = 300`) with a reproducible per-gene seed — so each held-out variant's PDS is averaged over independent pseudobulk draws before any pooling, removing the arbitrariness of one stochastic draw. The point estimate is then the mean over *distinct variants*, each first averaged over the splits that hold it out, with a variant-level bootstrap as the primary uncertainty unit and a cell-level bootstrap reported alongside for comparability.

```python
export PERTRESOLVE_DATA=/absolute/path/to/processed-pertresolve-workspace

# Canonical multi-seed prediction evaluation
python scripts/analysis/score_definitive.py \
  --base "$PERTRESOLVE_DATA" --out /tmp/pertresolve-scores
```

Two details connect this script back to the package API. Its tie-aware mid-rank PDS is written in a vectorized counting form and is *pinned against* the packaged `pds_score` by a test that algebraically equates the two forms across 200 randomized trials with forced ties — the repository carries both forms deliberately, and the test guarantees they never drift. And the candidate pools it ranks against come from the benchmark's split manager, which exposes six named partitions (`split1` Random through `split6` PerturbNet-Compat); how those splits are constructed is a topic of its own, covered in [Benchmark Metadata & Split Design](18-benchmark-metadata-and-split-design). Note also that the script refuses to write inside the repository's `results/` tree — scratch reruns must land elsewhere and be compared against the committed tables such as `results/results_v4_10metrics.csv`.

```mermaid
flowchart LR
    subgraph PKG["pertresolve package"]
        EV["evaluate_variant<br/>(metrics.py adapter)"]
        PDS["pds_score<br/>PDS_cos / L1 / L2"]
        DIR["pearson_delta / delta_cosine / mae<br/>pearson_delta_top20"]
        DEM["de_overlap / de_lfc_spearman /<br/>direction_agreement"]
    end
    EV --> PDS
    EV --> DIR
    EV --> DEM
    PDS --> POOL[("all_real_deltas<br/>same-gene candidate pool")]
    DEM -. "scipy imported lazily" .-> SCI[("scipy.stats")]
    HARN["harness.py conventions<br/>pseudobulk targets, splits, scoring"] -. -> EV
    SD["score_definitive.py<br/>NSEED=15 × NSUB=300"] -. -> HARN
```

Sources: [score_definitive.py](scripts/analysis/score_definitive.py#L1-L30), [score_definitive.py](scripts/analysis/score_definitive.py#L73-L131), [README.md](README.md#L302-L320), [test_pds.py](tests/test_pds.py#L18-L24), [test_pds.py](tests/test_pds.py#L77-L91), [bench.py](pertresolve/bench.py#L8-L17), [scripts/analysis/README.md](scripts/analysis/README.md#L19-L27)

## Where to Go Next

You have now scored predictions end to end. Three Deep Dive pages unpack exactly what you just computed, in the order they matter for interpretation: [Perturbation Discrimination Score](14-perturbation-discrimination-score) formalizes the ranking metric and its tie-aware mid-rank; [Direction & Differential-Expression Metrics](16-direction-and-differential-expression-metrics) covers the Pearson-δ family and the DE fidelity set; and [evaluate_variant Metric Adapter](17-evaluate_variant-metric-adapter) documents the adapter's own contract in full. When you are ready to evaluate against the released 470-condition benchmark rather than your own deltas, [Benchmark Metadata & Split Design](18-benchmark-metadata-and-split-design) and [Hugging Face Benchmark Assets](20-hugging-face-benchmark-assets) are the entry points, and [Paper Reproduction Pipeline](23-paper-reproduction-pipeline) walks the committed canonical tables behind `results/`. If your goal is to first check whether your dataset can even arbitrate a model comparison, return to [Dataset Resolution Walkthrough](4-dataset-resolution-walkthrough) — measurement-limited and model-limited questions are kept deliberately separate in this framework.
