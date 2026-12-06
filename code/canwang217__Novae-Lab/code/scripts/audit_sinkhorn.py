#!/usr/bin/env python3
"""Audit Novae's finite-iteration OT on known, fixed synthetic scores.

This is NOT a trained-model evaluation. No biological data or labels are used.
The 3-step scaling and queue selection follow Novae v1.0.1 (BSD-3-Clause):
https://github.com/prism-oncology/novae/tree/7ec930584b422543abd1679fc873e56db6a0c905
See docs/THIRD_PARTY_NOTICES.md. The synthetic fixture, measurements and plotting
are new. Only numpy, scipy, pandas, matplotlib and sklearn are required.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score


UPSTREAM = "7ec930584b422543abd1679fc873e56db6a0c905"
EPSILON = 0.05


def source_sinkhorn(scores: np.ndarray, n_iter: int = 3) -> np.ndarray:
    """Float64 port of the released source; output rows sum to one."""
    q = np.exp(np.asarray(scores, dtype=np.float64) / EPSILON)
    q /= q.sum()
    n, k = q.shape
    for _ in range(n_iter):
        q /= q.sum(axis=0, keepdims=True)
        q /= k
        q /= q.sum(axis=1, keepdims=True)
        q /= n
    return q / q.sum(axis=1, keepdims=True)


def converged_sinkhorn(scores: np.ndarray, tol: float = 1e-9,
                       max_iter: int = 20000) -> tuple[np.ndarray, int, list]:
    """Same kernel/scaling as source, checking both marginals after rescaling."""
    q = np.exp(np.asarray(scores, dtype=np.float64) / EPSILON)
    q /= q.sum()
    n, k = q.shape
    trace = []
    for i in range(1, max_iter + 1):
        q /= q.sum(axis=0, keepdims=True)
        q /= k
        q /= q.sum(axis=1, keepdims=True)
        q /= n
        if i <= 10 or i % 10 == 0:
            output = q / q.sum(axis=1, keepdims=True)
            col_error = np.abs(output.mean(axis=0) - 1 / k).max()
            row_error = np.abs(output.sum(axis=1) - 1).max()
            trace.append((i, float(col_error), float(row_error)))
            if max(col_error, row_error) < tol:
                return output, i, trace
    raise RuntimeError(f"Sinkhorn did not converge in {max_iter} iterations")


def _counts(probabilities: np.ndarray, n: int) -> np.ndarray:
    desired = probabilities * n
    counts = np.floor(desired).astype(int)
    idx = np.argsort(-(desired - counts), kind="stable")[:n - counts.sum()]
    counts[idx] += 1
    return counts


def fixture(seed: int, n: int = 512) -> tuple[list[np.ndarray], list[np.ndarray]]:
    """Two synthetic slides; six shared score modes, two absent on slide 1.

    Prototypes are the eight orthogonal unit vectors. Each score row is a noisy
    unit-normalized vector around one of these prototypes. Scores are therefore
    valid cosines, not unconstrained artificial logits. True class identity is
    used only for descriptive measurements, never for support selection.
    """
    rng = np.random.default_rng(seed)
    probs = np.array([.30, .25, .20, .10, .07, .04, .03, .01])
    subset = probs.copy()
    subset[6:] = 0
    subset /= subset.sum()
    scores, labels = [], []
    for p in [probs, subset]:
        y = np.repeat(np.arange(8), _counts(p, n))
        rng.shuffle(y)
        z = np.eye(8)[y] + rng.normal(0, .15, size=(n, 8))
        z /= np.linalg.norm(z, axis=1, keepdims=True)
        scores.append(z)
        labels.append(y)
    return scores, labels


def source_support(scores: list[np.ndarray], rho: float) -> list[np.ndarray]:
    """Populate two queue slots per slide, then use source-compatible selection.

    This is a snapshot diagnostic, not an online training simulation. It records
    the third largest projection in each half-batch. No truth labels are read.
    """
    k = scores[0].shape[1]
    weights = np.stack([
        np.stack([np.partition(part, -3, axis=0)[-3]
                  for part in np.array_split(s, 2)]).max(axis=0)
        for s in scores
    ])
    thresholds = weights.max(axis=0) * .99 - .01
    minimum = int(rho * k)
    selected = []
    for w in weights:
        keep = np.flatnonzero(w >= thresholds)
        if len(keep) < minimum:
            other = np.flatnonzero(w < thresholds)
            keep = np.concatenate([keep, other[np.argsort(-w[other], kind="stable")
                                               [:minimum - len(keep)]]])
        selected.append(np.sort(keep))
    return selected


def measurements(q, scores, truth, active):
    mean = q.mean(axis=0)
    k = len(active)
    hard_target = active[q.argmax(axis=1)]
    inference = scores.argmax(axis=1)
    absent = np.setdiff1d(np.arange(scores.shape[1]), np.unique(truth))
    active_absent = np.isin(active, absent)
    return {
        "active_prototypes": k,
        "row_sum_max_error": float(np.abs(q.sum(axis=1) - 1).max()),
        "column_mass_max_error": float(np.abs(mean - 1 / k).max()),
        "column_mass_tv_uniform": float(.5 * np.abs(mean - 1 / k).sum()),
        "target_absent_soft_mass": float(mean[active_absent].sum()),
        "target_argmax_absent_fraction": float(np.isin(hard_target, absent).mean()),
        "target_argmax_ari": float(adjusted_rand_score(truth, hard_target)),
        "inference_argmax_ari": float(adjusted_rand_score(truth, inference)),
        "inference_argmax_absent_fraction": float(np.isin(inference, absent).mean()),
        "target_argmax_disagreement_with_inference": float((hard_target != inference).mean()),
    }


def make_plots(output: Path, metrics: pd.DataFrame, masses: pd.DataFrame,
               traces: pd.DataFrame):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 180})
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.3))
    colors = {"score_argmax": "#8893a3", "source_3": "#2475bc",
              "converged": "#179d87"}
    for slide, ax in enumerate(axes[0]):
        sub = masses[(masses.seed == 0) & (masses.slide == slide) &
                     (masses.support == "full")]
        for i, kind in enumerate(["score_argmax", "source_3", "converged"]):
            ds = sub[sub.solver == kind].sort_values("prototype")
            ax.bar(ds.prototype + (i - 1) * .26, ds.mass, width=.25,
                   label={"score_argmax": "Fixed-score inference labels",
                          "source_3": "OT target: 3 iterations",
                          "converged": "OT target: converged"}[kind],
                   color=colors[kind])
        ax.axhline(1 / 8, ls="--", color="#333333", lw=1, alpha=.6)
        ax.set(title=["Unequal score-mode frequencies", "Two score modes absent"][slide],
               xlabel="Prototype ID", ylabel="Fraction of total mass", xticks=range(8))
        if slide == 1:
            ax.axvspan(5.5, 7.5, color="#d78651", alpha=.09)
        if slide == 0:
            ax.legend(fontsize=8, loc="upper right")

    ax = axes[1, 0]
    for (slide, support), part in traces[traces.seed == 0].groupby(["slide", "support"]):
        ax.loglog(part.iteration, part.column_mass_max_error,
                  label=f"Slide {slide}; {support}", lw=1.8,
                  linestyle="-" if support == "full" else "--")
    ax.axvline(3, color="#555555", ls=":", lw=1)
    ax.set(title="Column balancing is approximate after 3 iterations",
           xlabel="Sinkhorn iterations", ylabel="Maximum column-mass error")
    ax.legend(fontsize=8)
    ax.grid(alpha=.15)

    ax = axes[1, 1]
    sub = metrics[metrics.slide == 1]
    order = [("full", "source_3"), ("full", "converged"),
             ("source_selected", "source_3"), ("source_selected", "converged")]
    for i, (support, solver) in enumerate(order):
        ds = sub[(sub.support == support) & (sub.solver == solver)]
        ax.scatter(np.full(len(ds), i) + np.linspace(-.09, .09, len(ds)),
                   ds.target_absent_soft_mass, s=20, alpha=.75,
                   color=colors[solver])
        ax.plot([i - .22, i + .22], [ds.target_absent_soft_mass.mean()] * 2,
                color="black", lw=1.8)
    ax.set(title="Target mass on absent score modes",
           ylabel=f"Soft OT mass; {metrics.seed.nunique()} independent score seeds",
           xticks=range(4), xticklabels=["Full\n3-step", "Full\nConverged",
                                       "Selected\n3-step", "Selected\nConverged"])
    ax.set_ylim(-.02, max(.3, sub.target_absent_soft_mass.max() + .04))
    fig.suptitle("Novae OT audit | fixed synthetic scores, no model training",
                 fontsize=15, fontweight="bold", y=.99)
    fig.text(.5, .01, "Score-label inference uses argmax of the original scores; "
             "OT supplies training targets. These are different objects.",
             ha="center", fontsize=10, color="#424955")
    fig.tight_layout(rect=[0, .045, 1, .955])
    fig.savefig(output / "sinkhorn_mechanism_audit.png", bbox_inches="tight")
    fig.savefig(output / "sinkhorn_mechanism_audit.pdf", bbox_inches="tight")
    plt.close(fig)


def run(output: Path, seeds: int):
    start = time.perf_counter()
    output.mkdir(parents=True, exist_ok=True)
    rows, mass_rows, trace_rows = [], [], []
    for seed in range(seeds):
        scores, labels = fixture(seed)
        selected = source_support(scores, rho=.3)
        np.savez_compressed(output / f"fixture_seed_{seed:02d}.npz",
                            scores_0=scores[0], scores_1=scores[1],
                            truth_0=labels[0], truth_1=labels[1],
                            selected_0=selected[0], selected_1=selected[1])
        for slide, (s, truth) in enumerate(zip(scores, labels)):
            for support, active in [("full", np.arange(8)),
                                    ("source_selected", selected[slide])]:
                q3 = source_sinkhorn(s[:, active], 3)
                qc, iterations, trace = converged_sinkhorn(s[:, active])
                # Numerical checks: converged output meets both constraints;
                # a prototype-order permutation does not
                # change the mathematical assignment (apart from column order).
                q3_other = source_sinkhorn(s[:, active][:, ::-1], 3)[:, ::-1]
                assert np.allclose(q3, q3_other, rtol=1e-11, atol=1e-12)
                assert np.abs(qc.sum(axis=1) - 1).max() < 1e-9
                assert np.abs(qc.mean(axis=0) - 1 / len(active)).max() < 1e-9
                for solver, q, n_iter in [("source_3", q3, 3),
                                          ("converged", qc, iterations)]:
                    m = measurements(q, s, truth, active)
                    rows.append({"seed": seed, "slide": slide,
                                 "support": support, "solver": solver,
                                 "iterations": n_iter,
                                 "active_ids": ",".join(map(str, active)), **m})
                    means = np.zeros(8)
                    means[active] = q.mean(axis=0)
                    for proto, mass in enumerate(means):
                        mass_rows.append({"seed": seed, "slide": slide,
                                          "support": support, "solver": solver,
                                          "prototype": proto, "mass": float(mass)})
                inference = np.bincount(s.argmax(axis=1), minlength=8) / len(s)
                for proto, mass in enumerate(inference):
                    mass_rows.append({"seed": seed, "slide": slide,
                                      "support": support, "solver": "score_argmax",
                                      "prototype": proto, "mass": float(mass)})
                for iteration, col_error, row_error in trace:
                    trace_rows.append({"seed": seed, "slide": slide,
                                       "support": support, "iteration": iteration,
                                       "column_mass_max_error": col_error,
                                       "row_sum_max_error": row_error})
    metrics = pd.DataFrame(rows)
    masses = pd.DataFrame(mass_rows)
    traces = pd.DataFrame(trace_rows)
    metrics.to_csv(output / "metrics.csv", index=False)
    masses.to_csv(output / "prototype_masses.csv", index=False)
    traces.to_csv(output / "convergence_traces.csv", index=False)
    numeric = [x for x in metrics.select_dtypes("number").columns
               if x not in ["seed", "slide"]]
    aggregate = metrics.groupby(["slide", "support", "solver"])[numeric].agg(["mean", "std"])
    aggregate.to_csv(output / "summary.csv")
    make_plots(output, metrics, masses, traces)
    counts = metrics.groupby(["support", "slide"]).active_prototypes.agg(["min", "max"])
    summary = {
        "scope": "Synthetic fixed-cosine-score diagnostic; no trained model or biological data",
        "upstream_version": "novae==1.0.1", "upstream_commit": UPSTREAM,
        "seed_count": seeds, "scores_per_slide": 512, "slides": 2,
        "prototypes": 8, "epsilon": EPSILON, "source_iterations": 3,
        "convergence_tolerance": 1e-9, "seed_ids": list(range(seeds)),
        "finite_three_step_max_column_error": float(metrics[metrics.solver == "source_3"].column_mass_max_error.max()),
        "converged_max_column_error": float(metrics[metrics.solver == "converged"].column_mass_max_error.max()),
        "minimum_convergence_iterations": int(metrics[metrics.solver == "converged"].iterations.min()),
        "maximum_convergence_iterations": int(metrics[metrics.solver == "converged"].iterations.max()),
        "full_missing_slide_converged_absent_mass_mean": float(metrics[(metrics.support == "full") & (metrics.slide == 1) & (metrics.solver == "converged")].target_absent_soft_mass.mean()),
        "source_selected_missing_slide_converged_absent_mass_mean": float(metrics[(metrics.support == "source_selected") & (metrics.slide == 1) & (metrics.solver == "converged")].target_absent_soft_mass.mean()),
        "minimum_fixed_score_inference_ari": float(metrics.inference_argmax_ari.min()),
        "maximum_fixed_score_inference_absent_fraction": float(metrics.inference_argmax_absent_fraction.max()),
        "runtime_seconds": time.perf_counter() - start,
        "python": platform.python_version(),
        "numpy": np.__version__, "pandas": pd.__version__,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    report = f'''# Sinkhorn mechanism audit: measured results

**Scope:** synthetic fixed cosine scores; no trained Novae or biological data.
The script ports the three-step scaling and the queue snapshot selector from
Novae v1.0.1, commit `{UPSTREAM}`. Float64 arithmetic is used here.

- {seeds} independently generated score fixtures, each with two 512-row slides
  and eight orthogonal score prototypes. Both slides have unequal class sizes;
  the second has no true cells in modes 6 and 7.
- Compare full support and source-compatible selected support with rho=0.3.
  The selector sees only scores. It does not use truth labels. Queue statistics
  use two half-batches of 256 rows, populated before support selection.
- Compare three Sinkhorn iterations with convergence to maximum marginal
  error below 1e-9. The only difference is iteration count.

## Measurements

- Largest column-mass error after 3 steps: **{summary['finite_three_step_max_column_error']:.6f}**.
- Largest column-mass error at convergence: **{summary['converged_max_column_error']:.3g}**.
- Convergence required **{summary['minimum_convergence_iterations']}–{summary['maximum_convergence_iterations']}** iterations in these fixtures.
- Under full support, converged OT allocates **{summary['full_missing_slide_converged_absent_mass_mean']:.2%}** of soft target mass to the two absent modes on slide 1.
- Under selected support, the corresponding mean is **{summary['source_selected_missing_slide_converged_absent_mass_mean']:.2%}**.
- The fixed-score inference rule retains a minimum ARI of **{summary['minimum_fixed_score_inference_ari']:.6f}** and maximum absent-mode prediction fraction **{summary['maximum_fixed_score_inference_absent_fraction']:.2%}**.

## What these measurements support

Three scaling steps are an approximation, not an exact balancing guarantee.
Removing unsupported prototypes can prevent assigning *training-target mass*
to absent score modes in this controlled fixture. Uniform soft target mass
also does not force uniform hard argmax frequencies. The inference rule
remains unchanged because its input scores were held fixed by design.

## What they do not establish

This audit does not show that the learned model overcorrects tissue, that more
Sinkhorn iterations improve representation learning, that rare biology is
preserved, or that rho=0.3 is optimal. It has no encoder, learning dynamics,
gene-expression data or biological replicates. Hard-target ARI is a descriptive
diagnostic, not Novae predictive performance. The selected support is a
populated-queue snapshot, not a simulation of its online training trajectory.

## Files and rerun

`metrics.csv` contains all per-seed/slide/support/solver measurements;
`prototype_masses.csv` records each prototype's mass;
`convergence_traces.csv` contains the numerical convergence trace;
`fixture_seed_*.npz` preserves exact inputs. The figure uses seed 0 for the
example distributions and all seeds for absent target mass. Error bars are
not used: every score-seed observation is shown as a dot.

Run from the repository root:

```bash
python scripts/audit_sinkhorn.py --output results/sinkhorn_audit --seeds {seeds}
```
'''
    (output / "README.md").write_text(report)
    print(json.dumps(summary, indent=2))
    print(counts.to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/sinkhorn_audit"))
    parser.add_argument("--seeds", type=int, default=10)
    args = parser.parse_args()
    if args.seeds < 2:
        parser.error("Use at least two seeds for the reported variability.")
    run(args.output, args.seeds)
