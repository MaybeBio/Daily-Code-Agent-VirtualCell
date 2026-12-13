#!/usr/bin/env python
"""Nulls that the stage 1 sign accuracy of CellGemma is missing.

It computes, on the files ALREADY PUBLISHED by `raphaelhauser/cellgemma-microglia-eval`
(MIT) and the `mean_delta_global.json` that the model ships, three baselines for the
"sign accuracy" of stage 1:

  1. sign of `mean_delta_global` of the dataset used, on THE SAME genes;
  2. majority class ("goes up" for all), on the same genes;
  3. without a model: the N genes with the highest |mean_delta_global| with the sign of the prior.

Plus the model's binomial 95 % CI and an exact paired McNemar against 1 and 2.
It does not run the language model.

Usage:
    .venv\\Scripts\\python scripts/baseline_microglia.py <mg_eval_folder> model

<mg_eval_folder> must contain `phase2_predictions.jsonl` and `wetlab_ground_truth.json`
as that repo publishes them.
"""
import json, sys, math, collections
import numpy as np


def binom_ci(k, n):
    if n == 0:
        return (float("nan"),) * 2
    p = k / n
    s = 1.96 * math.sqrt(p * (1 - p) / n)
    return max(0.0, p - s), min(1.0, p + s)


def mcnemar(a, b):
    """Exact two-sided binomial on the discordant pairs of two classifiers."""
    from math import comb
    b01 = int(np.sum(a & ~b)); b10 = int(np.sum(~a & b)); n = b01 + b10
    if n == 0:
        return 1.0, b01, b10
    k = min(b01, b10)
    return min(1.0, sum(comb(n, i) for i in range(k + 1)) / 2 ** n * 2), b01, b10


def main(mg, md):
    gt = json.load(open(f"{mg}/wetlab_ground_truth.json", encoding="utf-8"))
    runs = [json.loads(l) for l in open(f"{mg}/phase2_predictions.jsonl", encoding="utf-8") if l.strip()]
    runs = [r for r in runs if r["experiment"] == "phase2_wetlab" and not r["run_id"].startswith("wetlab__NULL")]
    decs = sorted({r["decoder"] for r in runs})
    pri = {d: json.load(open(f"{md}/decoders/{d}/mean_delta_global.json", encoding="utf-8")) for d in decs}

    print(f"{'contraste':30s} {'modo':7s} {'dec':6s} {'n':>5s}  {'MODEL (CI95)':>21s} "
          f"{'prior':>6s} {'mayoria':>8s} {'no model':>8s} {'p vs may':>9s}")
    agg = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in runs:
        contraste = r["run_id"].split("__")[1]
        g = gt.get(contraste)
        if g is None:
            continue
        lf = g["log2fc_map"]; dec = r["decoder"]; pr = pri[dec]
        pred = {}
        for x in r["up_genes"]:
            pred.setdefault(x, +1)
        for x in r["down_genes"]:
            pred.setdefault(x, -1)
        comun = [x for x in pred if x in lf and lf[x] != 0]
        if not comun:
            continue
        y = np.array([1 if lf[x] > 0 else -1 for x in comun])
        ok_m = (np.array([pred[x] for x in comun]) == y)
        may = 1 if (y == 1).mean() >= 0.5 else -1
        ok_may = (np.full(len(y), may) == y)
        ok_pri = (np.array([(1 if pr[x] > 0 else -1) if (x in pr and pr[x] != 0) else 0 for x in comun]) == y)
        n = len(r["up_genes"]) + len(r["down_genes"])
        sel = [(k, v) for k, v in sorted(pr.items(), key=lambda kv: -abs(kv[1]))[:n]
               if k in lf and lf[k] != 0 and v != 0]
        libre = np.mean([(1 if v > 0 else -1) == (1 if lf[k] > 0 else -1) for k, v in sel]) if sel else float("nan")
        lo, hi = binom_ci(int(ok_m.sum()), len(ok_m))
        p, _, _ = mcnemar(ok_m, ok_may)
        modo = "greedy" if float(r["temperature"]) == 0.0 else "T0.7"
        print(f"{contraste:30s} {modo:7s} {dec:6s} {len(comun):5d}  {100*ok_m.mean():6.1f}% "
              f"({100*lo:.1f}-{100*hi:.1f})  {100*ok_pri.mean():5.1f}% {100*ok_may.mean():7.1f}% "
              f"{100*libre:7.1f}% {p:9.2g}")
        for k, v in (("mod", ok_m), ("pri", ok_pri), ("may", ok_may)):
            agg[contraste][k].append(v)
        agg[contraste]["libre"].append(libre)
        agg[contraste]["dec"] = dec

    print("\nPOOLED by contrast (the runs together, gene by gene):")
    for c, d in agg.items():
        m = np.concatenate(d["mod"]); pr = np.concatenate(d["pri"]); ma = np.concatenate(d["may"])
        lo, hi = binom_ci(int(m.sum()), len(m))
        p1, _, _ = mcnemar(m, ma); p2, _, _ = mcnemar(m, pr)
        print(f"  {c:30s} {d['dec']:6s} n={len(m):5d}  modelo {100*m.mean():5.1f}% "
              f"(IC {100*lo:.1f}-{100*hi:.1f})  prior {100*pr.mean():5.1f}%  "
              f"majority {100*ma.mean():5.1f}%  without the model {100*np.mean(d['libre']):5.1f}%"
              f"   p(vs may)={p1:.2g}  p(vs prior)={p2:.2g}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(__doc__); sys.exit(1)
    main(sys.argv[1], sys.argv[2])
