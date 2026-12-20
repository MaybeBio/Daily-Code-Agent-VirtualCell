#!/usr/bin/env python
"""Collect the scored runs of the context ablation into ``results/context_ablation.csv``.

One row per arm, dataset, mode, gene variant and seed, with the metrics of ``bin/evaluate.py``,
the shares of the prediction categories from the run's confusion pairs (``all_exact`` to
``all_none``, averaged over true types as in ``results_lists/runs.csv``), the answer-format rates
of ``parse_stats.json``, the sentence statistics of ``sentences.py`` and, for the cluster arms,
the number of clusters among the eval cells. Prints a check of A1 at M2 against the benchmark's
balanced accuracy of gpt-oss-120b with the list.

Also writes ``results/repeated_runs.csv``: per arm and gene variant, the shares of cells per pair
of prediction categories in two runs of the same cells, two runs of genes only (M1) with different
seeds, two of genes + list (M2), and one of each. Shares are averaged over the true types of a
dataset, then over the pairs of runs and the datasets.

    python src/aggregate.py
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
from pathlib import Path

import pandas as pd
import yaml

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(REPO_ROOT / "bin"), str(REPO_ROOT / "paper" / "scripts")]
from methods import _answer_shares, category_transitions, cell_categories  # noqa: E402

# Metrics at the top level of the "metrics" block of evaluate.py's JSON.
METRICS = ("balanced_accuracy", "accuracy", "agreement_score", "lin_avg_similarity",
           "rada_avg_similarity", "reviewed_fraction", "non_cl_ratio", "n_unique_pred_raw",
           "n_unique_pred_mapped")

# Precision, recall and F1 from the classification report (summary_dict), as in bin/aggregate.py.
REPORT_METRICS = {
    "macro_precision": ("macro avg", "precision"),
    "macro_recall": ("macro avg", "recall"),
    "macro_f1": ("macro avg", "f1-score"),
    "weighted_precision": ("weighted avg", "precision"),
    "weighted_recall": ("weighted avg", "recall"),
    "weighted_f1": ("weighted avg", "f1-score"),
}


def load_config(path):
    with open(path) as fh:
        return yaml.safe_load(fh)


def collect(root, cfg):
    rows = []
    tree = root / cfg["studies"]["ablation"]
    for result in sorted((tree / "scored").glob("*/*__sub*.json")):
        arm, dataset, mode, variant, seed = result.parent.name.split("__")
        block = json.loads(result.read_text()).get("metrics") or {}
        if "balanced_accuracy" not in block:
            print(f"  [skip] {result.parent.name}: no metrics found")
            continue
        row = {"arm": arm, "dataset": dataset, "mode": mode, "variant": variant,
               "seed": int(seed.removeprefix("seed"))}

        # Answer-format rates from parse_stats.json, which the runners write next to
        # predictions.csv.
        run_dir = (tree / "predictions" / arm / dataset / mode / variant /
                   f"seed{int(seed.removeprefix('seed'))}")
        ps = None
        stats_file = run_dir / "parse_stats.json"
        if stats_file.exists():
            try:
                ps = json.loads(stats_file.read_text())
            except json.JSONDecodeError:
                print(f"  [warn] unreadable {stats_file}")
        elif (run_dir / "predictions.csv").exists():
            # Without parse_stats.json, the same rates from predictions.csv.
            pred = pd.read_csv(run_dir / "predictions.csv")["predicted_labels"]
            text = pred.astype(str)
            ps = {"n": len(pred),
                  "empty": int((text.str.strip() == "").sum() + pred.isna().sum()),
                  "over_8_words": int((text.str.split().str.len() > 8).sum())}
        if ps:
            n = ps.get("n") or 0
            row["n_predictions"] = n
            row["frac_empty"] = (ps.get("empty") or 0) / n if n else None
            row["frac_over_8_words"] = (ps.get("over_8_words") or 0) / n if n else None

        row.update({m: block.get(m) for m in METRICS})
        report = block.get("summary_dict") or {}
        for name, (group, field) in REPORT_METRICS.items():
            row[name] = (report.get(group) or {}).get(field)
        pairs = pd.read_csv(result.with_name(f"{result.stem}_pairs.csv"))
        row.update(_answer_shares(pairs.assign(model=arm, dataset=dataset)).iloc[0]
                   .add_prefix("all_"))
        rows.append(row)

    if not rows:
        return pd.DataFrame()
    frame = pd.DataFrame(rows)

    # Sentence statistics of sentences.py, per dataset and gene variant.
    stats = tree / "sentence_stats.csv"
    if stats.exists():
        frame = frame.merge(pd.read_csv(stats)[["dataset", "variant", "median_sentence_len",
                                                "frac_below_cap"]],
                            on=["dataset", "variant"], how="left")

    # Clusters among the eval cells, for the cluster arms. cluster_summary.csv has one row per
    # dataset and resolution; a cluster run's variant is its resolution ("res0.5"), and per-cell
    # rows stay unmatched.
    summary = tree / "clusters" / "cluster_summary.csv"
    if summary.exists():
        frame["resolution"] = pd.to_numeric(
            frame["variant"].astype(str).str.extract(r"^res(.+)$", expand=False), errors="coerce")
        clusters = pd.read_csv(summary)[["dataset", "resolution", "n_clusters_in_eval"]]
        before = len(frame)
        frame = frame.merge(clusters, on=["dataset", "resolution"], how="left")
        if len(frame) != before:
            raise SystemExit(f"cluster merge changed the row count ({before} -> {len(frame)}); "
                             f"cluster_summary.csv has duplicate (dataset, resolution) keys")
    return frame


def repeated_runs(root, cfg):
    from lists import scorer
    score = scorer(cfg)[0]
    runs = {}
    tree = root / cfg["studies"]["ablation"]
    for mapped in sorted((tree / "scored").glob("*__M[12]__*/predictions_mapped.csv")):
        arm, dataset, mode, variant, seed = mapped.parent.name.split("__")
        runs.setdefault((arm, variant, dataset), {})[mode, seed] = (
            cell_categories(score(mapped)[1][2]).set_index("cell_id"))
    shares = []
    for (arm, variant, dataset), cells in runs.items():
        seeds = {m: sorted(s for mode, s in cells if mode == m) for m in ("M1", "M2")}
        for a, b in (("M1", "M1"), ("M2", "M2"), ("M1", "M2")):
            pairs = (itertools.combinations(seeds[a], 2) if a == b
                     else itertools.product(seeds[a], seeds[b]))
            per_pair = [category_transitions(cells[a, s], cells[b, t]) for s, t in pairs]
            if per_pair:
                shares.append(pd.concat(per_pair, axis=1).mean(axis=1).rename("share").reset_index()
                              .assign(arm=arm, variant=variant, mode_a=a, mode_b=b))
    keys = ["arm", "variant", "mode_a", "mode_b", "category_a", "category_b"]
    return pd.concat(shares).groupby(keys, sort=False)["share"].mean().reset_index()


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    root = Path(__file__).resolve().parents[1]
    p.add_argument("--config", default=str(root / "config.yml"))
    args = p.parse_args(argv)

    cfg = load_config(args.config)
    frame = collect(root, cfg)
    if frame.empty:
        raise SystemExit("nothing scored yet; run score.py first")

    out = root / cfg["output"]["aggregate_csv"]
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out, index=False)
    print(f"{len(frame)} rows -> {out}")
    print(f"  arms={frame['arm'].nunique()} datasets={frame['dataset'].nunique()} "
          f"modes={sorted(frame['mode'].unique())} variants={sorted(frame['variant'].unique())}")

    # A1 at M2 with expression-ranked sentences against 0.554, the benchmark's mean balanced
    # accuracy of gpt-oss-120b with the list on the four 1,000-cell test sets.
    anchor = frame[(frame.arm == "A1_llm_percell") & (frame["mode"] == "M2")
                   & (frame.variant == "expression_ranked")]
    if not anchor.empty:
        mean = anchor.groupby("seed")["balanced_accuracy"].mean().mean()
        delta = mean - 0.554
        # The tolerance of 0.06 allows for the providers, which differ between the two runs.
        verdict = ("consistent (within provider variation)" if abs(delta) < 0.06
                   else "outside +/-0.06 tolerance (check provider routing or model version)")
        print(f"\nanchor check: A1/M2 balanced accuracy {mean:.3f} vs benchmark 0.554 "
              f"(delta {delta:+.3f}) -> {verdict}")
        print("  Different providers served the two runs, so this is a consistency check, not an "
              "exact reproduction.")

    repeated = repeated_runs(root, cfg)
    out = root / cfg["output"]["repeated_runs_csv"]
    repeated.to_csv(out, index=False)
    print(f"\n{len(repeated)} rows -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
