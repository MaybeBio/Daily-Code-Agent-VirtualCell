#!/usr/bin/env python3
"""
BioDisc reproducible benchmark harness
======================================

A self-contained, seed-controlled benchmark that others can run to evaluate BioDisc's
feature-prioritisation against standard baselines (Welch t-test, moderated-t / limma-style,
fold-change, network degree, random) on data with KNOWN ground truth.

It never fabricates numbers: every metric is computed from the predictions and the planted
truth by biodisc.benchmarking. Three regimes are evaluated so the comparison is not rigged
toward any single method:

  * module_network        - the true positives form a differential, co-expressed, and
                            interconnected module (network centrality is genuinely informative).
  * uninformative_network - the true positives are differential but the interaction network is
                            random noise (network centrality should be useless here).
  * mixed                 - a blend: real module edges diluted with heavy background noise.

For each regime the harness runs N seeds and reports mean +/- sd of ROC-AUC, PR-AUC (average
precision), enrichment factor, and precision@k for every method, plus how often each method
attains the highest AUC. Results are written to benchmark_results.csv.

REQUIREMENTS
    Python >= 3.10, numpy, scipy, and the `biodisc` package importable (unzip biodisc.zip and
    run this script from a directory where `import biodisc` works, e.g. next to the package,
    or `pip install -e .` the package).

USAGE
    python benchmark_harness.py                 # default: 20 seeds, all regimes
    python benchmark_harness.py --seeds 50
    python benchmark_harness.py --regime module_network
    python benchmark_harness.py --csv my_matrix.csv --truth-col is_true   # your own data

BRING YOUR OWN (REAL) DATA
    Provide a CSV with features as rows: first column = feature id, a `group` row (or a
    --labels file) giving 0/1 per sample, and optionally a column flagging known positives
    (--truth-col). With real labelled data (e.g. a GEO series with a curated positive set),
    this becomes a real-world benchmark rather than a positive control.
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict

import numpy as np

try:
    from biodisc.benchmarking import run_benchmark
    from biodisc import genesets
except Exception as exc:  # pragma: no cover
    sys.exit("Could not import biodisc. Unzip biodisc.zip and run this from a directory "
             "where `import biodisc` works (or pip install the package). Details: %s" % exc)

METHOD_ORDER = ["BioDisc (integrative)", "moderated-t (limma-style)", "Welch t-test",
                "fold-change", "network degree", "random"]


def synth(seed, regime, n_features=300, n_samples=40, n_true=30, effect=0.7, module=0.4):
    """Simulate a two-group study with a known-true set of differential features."""
    rng = np.random.default_rng(seed)
    lib = genesets.library()
    pname, pgenes = next(((k, v) for k, v in lib.items() if 24 <= len(v) <= 60),
                         (list(lib)[0], list(lib.values())[0]))
    pos = list(dict.fromkeys(pgenes))[:n_true]
    pool = [g for g in genesets.ALL_GENES if g not in set(pos)]
    bg = list(rng.choice(pool, size=max(0, n_features - len(pos)), replace=False))
    feats = pos + bg
    F, S = len(feats), n_samples
    y = np.array([0] * (S // 2) + [1] * (S - S // 2))
    X = rng.normal(0, 1, (F, S))
    latent = rng.normal(0, 1, S)
    for i in range(len(pos)):
        X[i] += effect * (y == 1) + module * latent + rng.normal(0, 0.8, S)

    edges = []
    if regime in ("module_network", "mixed"):
        reps = 2 if regime == "module_network" else 1
        for a in range(len(pos)):
            for _ in range(reps):
                b = int(rng.integers(0, len(pos)))
                if b != a:
                    edges.append({"source": pos[a], "target": pos[b]})
    # background (noise) edges independent of the truth
    for _ in range(len(pos) * 3):
        edges.append({"source": feats[int(rng.integers(0, F))],
                      "target": feats[int(rng.integers(0, F))]})
    truth = np.array([1 if g in set(pos) else 0 for g in feats])
    return dict(X=X, y=y, feature_ids=feats, truth=truth, edges=edges, all_nodes=feats)


def load_csv(path, truth_col=None, labels=None):
    """Load a user matrix (features x samples) with a `group` row for labels."""
    rows = list(csv.reader(open(path)))
    header = rows[0]
    body = rows[1:]
    grp_row = next((r for r in body if r[0].strip().lower() in ("group", "label", "class")), None)
    if grp_row is None and labels is None:
        sys.exit("CSV needs a 'group' row (0/1 per sample) or a --labels file.")
    if grp_row is not None:
        body = [r for r in body if r is not grp_row]
        raw = grp_row[1:]
        uniq = sorted(set(raw))
        y = np.array([0 if v == uniq[0] else 1 for v in raw])
    else:
        y = np.array([int(x) for x in open(labels).read().split()])
    feats = [r[0] for r in body]
    X = np.array([[float(x) for x in r[1:]] for r in body], float)
    truth = None
    if truth_col and truth_col in header:
        ci = header.index(truth_col)
        truth = np.array([1 if str(r[ci]).strip() in ("1", "true", "True") else 0 for r in body])
    return dict(X=X, y=y, feature_ids=feats, truth=truth, edges=None, all_nodes=feats)


def aggregate(runs):
    auc, ap, ef, pk = (defaultdict(list) for _ in range(4))
    best = defaultdict(int)
    for rows in runs:
        d = {x["method"]: x for x in rows}
        for m, x in d.items():
            auc[m].append(x["auc"]); ap[m].append(x["ap"]); ef[m].append(x["ef"]); pk[m].append(x["p_at_k"])
        best[max(d.values(), key=lambda z: z["auc"])["method"]] += 1
    return auc, ap, ef, pk, best


def main():
    ap = argparse.ArgumentParser(description="BioDisc reproducible benchmark")
    ap.add_argument("--seeds", type=int, default=20)
    ap.add_argument("--regime", choices=["module_network", "uninformative_network", "mixed", "all"],
                    default="all")
    ap.add_argument("--csv", help="your own feature matrix (features x samples)")
    ap.add_argument("--truth-col", help="column flagging known positives in --csv")
    ap.add_argument("--labels", help="whitespace-separated 0/1 labels file for --csv")
    ap.add_argument("--out", default="benchmark_results.csv")
    args = ap.parse_args()

    out_rows = [["regime", "method", "roc_auc_mean", "roc_auc_sd", "pr_auc_mean",
                 "enrichment_mean", "precision_at_k_mean", "n_best_auc", "n_seeds"]]

    if args.csv:
        d = load_csv(args.csv, args.truth_col, args.labels)
        rep = run_benchmark(**d, seed=7)
        print("\n=== BENCHMARK on user data:", args.csv, "===")
        for x in rep["accuracy"]["rows"]:
            print(f"  {x['method']:<26} AUC={x['auc']:.3f}  PR-AUC={x['ap']:.3f}  EF={x['ef']:.2f}")
            out_rows.append(["user_data", x["method"], x["auc"], "", x["ap"], x["ef"], x["p_at_k"], "", 1])
    else:
        regimes = (["module_network", "uninformative_network", "mixed"]
                   if args.regime == "all" else [args.regime])
        for regime in regimes:
            runs = [run_benchmark(**synth(s, regime), seed=s)["accuracy"]["rows"]
                    for s in range(1, args.seeds + 1)]
            auc, apr, ef, pk, best = aggregate(runs)
            print(f"\n=== {regime} | {args.seeds} seeds | mean +/- sd ===")
            print(f"{'method':<26}{'ROC-AUC':<16}{'PR-AUC':<10}{'enrich':<9}{'P@k':<7}{'best'}")
            for m in METHOD_ORDER:
                if m not in auc:
                    continue
                print(f"{m:<26}{np.mean(auc[m]):.3f}+/-{np.std(auc[m]):.3f}   "
                      f"{np.mean(apr[m]):.3f}    {np.mean(ef[m]):.2f}    "
                      f"{np.mean(pk[m]):.2f}    {best.get(m, 0)}/{args.seeds}")
                out_rows.append([regime, m, round(float(np.mean(auc[m])), 4),
                                 round(float(np.std(auc[m])), 4), round(float(np.mean(apr[m])), 4),
                                 round(float(np.mean(ef[m])), 3), round(float(np.mean(pk[m])), 3),
                                 best.get(m, 0), args.seeds])

    with open(args.out, "w", newline="") as fh:
        csv.writer(fh).writerows(out_rows)
    print(f"\nWrote {args.out}")


if __name__ == "__main__":
    main()
