#!/usr/bin/env python
"""Compare CS-CORE with the contextual models on the same 1000 control cells."""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata, wilcoxon
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "scripts"))
import plot_go_boxplots as B                                  # noqa: E402

TAG = "ctrl1000"
OUTDIR = os.path.join(HERE, "results", "topk", TAG)

CSCORE = ["CSCORE+raw", "CSCORE_cos+cos", "CSCORE_stat+raw", "CSCORE_p+raw"]
CONTEXTUAL = ["scGPT_ctx+cos", "scGPT_attn+raw",
              "Geneformer_ctx+cos", "Geneformer_attn+raw",
              "scFoundation_ctx+cos", "scFoundation_attn+raw",
              "GeneCompass_ctx+cos", "GeneCompass_attn+raw",
              "RegFormer_ctx+cos", "scPRINT_ctx+cos", "scPRINT_attn+raw"]

METRICS = [("go_or", "GO"), ("go_auroc", "GO"), ("go_auprc", "GO"),
           ("de_fisher_or", "perturb"), ("de_auroc", "perturb"),
           ("enrich_sig_rate", "perturb")]
DE_METRICS = {"de_fisher_or", "de_auroc"}


def load_arm(subsample):
    """One row per (dataset, method, top_k) with all six metrics, on the panel."""
    B.TOPK = True
    B.SUBSAMPLE_TAG = subsample
    B.RESULTS = os.path.join(HERE, "results", "topk", subsample or "")
    B.SWEEP_COL = "top_k"

    fu = B.fixed_universe_table()
    fu.loc[fu["n_positive_in_edges"] < B.MIN_POSITIVES, sorted(DE_METRICS)] = np.nan
    summ = B.summary_table()[["dataset", "method", "top_k", "enrich_sig_rate",
                              "reg_tested"]]
    d = fu.merge(summ, on=["dataset", "method", "top_k"], how="left")
    d.loc[d["reg_tested"] < B.MIN_REG, "enrich_sig_rate"] = np.nan
    d = d[d["dataset"].isin(B.DATASETS)]
    d["arm"] = subsample or "main"
    return d


def add_ranks(d, methods):
    """Rank methods within each (dataset, top_k) cell, 1 = best."""
    d = d[d["method"].isin(methods)].copy()
    for col, _ in METRICS:
        d[f"rank_{col}"] = (
            d.groupby(["dataset", "top_k"])[col]
             .transform(lambda s: pd.Series(rankdata(-s.to_numpy(), nan_policy="omit"),
                                            index=s.index)))
    return d


def rank_biserial(x, y):
    """Matched-pairs rank-biserial r for the signed-rank test: +1 = x above y in every pair."""
    d = np.asarray(x) - np.asarray(y)
    d = d[d != 0]
    if d.size == 0:
        return np.nan
    r = rankdata(np.abs(d))
    return (r[d > 0].sum() - r[d < 0].sum()) / r.sum()


def group_tests(d, cscore_methods=None, label="CS-CORE"):
    """Paired Wilcoxon of CS-CORE vs the contextual group over datasets."""
    rows = []
    sel = d if cscore_methods is None else d[
        d["method"].isin(list(cscore_methods) + CONTEXTUAL)]
    for col, family in METRICS:
        per_ds = (sel.groupby(["dataset", "group"])[col].mean().unstack("group")
                     .dropna())
        if len(per_ds) < 3:
            rows.append(dict(cscore_side=label, metric=col, family=family,
                             n_datasets=len(per_ds),
                             wilcoxon_p=np.nan, rank_biserial_r=np.nan))
            continue
        cs, ctx = per_ds["CS-CORE"].to_numpy(), per_ds["contextual"].to_numpy()
        stat, p = wilcoxon(cs, ctx)
        rows.append(dict(
            cscore_side=label, metric=col, family=family, n_datasets=len(per_ds),
            cscore_mean=cs.mean(), contextual_mean=ctx.mean(),
            median_delta=float(np.median(cs - ctx)),
            datasets_favouring_cscore=int((cs > ctx).sum()),
            wilcoxon_p=p, rank_biserial_r=rank_biserial(cs, ctx)))
    out = pd.DataFrame(rows)
    ok = out["wilcoxon_p"].notna()
    out["q_bh"] = np.nan
    if ok.any():
        out.loc[ok, "q_bh"] = multipletests(out.loc[ok, "wilcoxon_p"],
                                            method="fdr_bh")[1]
    return out


def cell_matching(ctrl, main):
    """Compare CS-CORE on 1000 control cells with CS-CORE on all cells, paired per (dataset, K)."""
    key = ["dataset", "method", "top_k"]
    m = ctrl.merge(main, on=key, suffixes=("_ctrl", "_main"))
    rows = []
    for method in CSCORE:
        block = m[m["method"] == method]
        for col, family in METRICS:
            a = block[f"{col}_ctrl"].to_numpy(dtype=float)
            b = block[f"{col}_main"].to_numpy(dtype=float)
            keep = np.isfinite(a) & np.isfinite(b)
            a, b = a[keep], b[keep]
            row = dict(method=method, metric=col, family=family, n_pairs=int(keep.sum()))
            if keep.sum() >= 5 and np.any(a != b):
                row.update(ctrl1000_mean=a.mean(), main_mean=b.mean(),
                           median_delta=float(np.median(a - b)),
                           wilcoxon_p=wilcoxon(a, b).pvalue,
                           rank_biserial_r=rank_biserial(a, b))
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    ctrl = load_arm(TAG)
    main_arm = load_arm(None)

    present = set(ctrl["method"].unique())
    missing = [m for m in CSCORE + CONTEXTUAL if m not in present]
    if missing:
        print(f"WARNING: not in the {TAG} arm yet: {missing}")
    d = add_ranks(ctrl, CSCORE + CONTEXTUAL)
    d["group"] = np.where(d["method"].isin(CSCORE), "CS-CORE", "contextual")
    print(f"{TAG} arm: {d['dataset'].nunique()} datasets x {d['method'].nunique()} "
          f"methods x {d['top_k'].nunique()} K = {len(d)} runs")

    # ── 1. per-method table ────────────────────────────────────────────────────
    agg = {}
    for col, _ in METRICS:
        agg[f"{col}_mean"] = (col, "mean")
        agg[f"{col}_rank"] = (f"rank_{col}", "mean")
        agg[f"{col}_n"] = (col, "count")
    table = d.groupby(["group", "method"]).agg(**agg).reset_index()
    table = table.sort_values(["group", "go_auroc_rank"])
    table.to_csv(os.path.join(OUTDIR, "cscore_ctrl1000_method_table.csv"), index=False)

    show = ["group", "method"] + [f"{c}_{s}" for c, _ in METRICS for s in ("mean", "rank")]
    print("\n# Per method on the matched 1000 control cells "
          "(mean over 14 datasets x 3 K; *_rank is the mean within-cell rank, 1 = best of "
          f"{d['method'].nunique()})")
    print(table[show].to_string(index=False, float_format=lambda v: f"{v:8.3f}"))

    tests = pd.concat(
        [group_tests(d)] + [group_tests(d, [m], m) for m in CSCORE],
        ignore_index=True)
    tests.to_csv(os.path.join(OUTDIR, "cscore_ctrl1000_group_tests.csv"), index=False)
    print("\n# CS-CORE vs contextual (11 sources), SAME cells, dataset-paired Wilcoxon")
    print(tests.to_string(index=False, float_format=lambda v: f"{v:9.4f}"))

    # ── 3. what the extra cells were worth ─────────────────────────────────────
    cm = cell_matching(ctrl[ctrl["method"].isin(CSCORE)],
                       main_arm[main_arm["method"].isin(CSCORE)])
    cm.to_csv(os.path.join(OUTDIR, "cscore_ctrl1000_vs_mainarm.csv"), index=False)
    print("\n# CS-CORE on 1000 control cells vs on ALL control cells "
          "(paired per dataset x K; delta > 0 = the 1000-cell estimate scored higher)")
    print(cm.to_string(index=False, float_format=lambda v: f"{v:9.4f}"))
    print(f"\nWrote three CSVs -> {OUTDIR}/")


if __name__ == "__main__":
    main()
