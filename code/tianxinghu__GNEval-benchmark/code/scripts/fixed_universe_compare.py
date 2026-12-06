#!/usr/bin/env python
"""Compare fixed-universe scoring with the original per-method scoring."""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "scripts"))
import plot_go_boxplots as B

MIN_POSITIVES = 10
OLD = ["support_rate", "edge_support_rate", "enrich_sig_rate"]
NEW = ["de_fisher_or", "de_auroc", "de_auprc_fold", "de_precision_all_edges"]
LABEL = {"support_rate": "Regulator support", "edge_support_rate": "Edge support",
         "enrich_sig_rate": "DE-overlap sig.", "de_fisher_or": "DE Fisher OR",
         "de_auroc": "DE AUROC", "de_auprc_fold": "DE AUPRC fold",
         "de_precision_all_edges": "DE precision"}
C_OLD, C_NEW, INK, MUTED, GRID = B.C_GAUSS, B.C_RAW, B.INK, B.INK_MUTED, B.GRID


def de_density():
    """Per-dataset DE ground-truth density."""
    from GNEval.de_eval import load_de_reference
    out = {}
    for ds in os.listdir(os.path.join(HERE, "data")):
        si = os.path.join(HERE, "data", ds, "sceptre_input", "response_ids.txt")
        de = os.path.join(HERE, "data", ds, "sceptre_de.csv")
        if not (os.path.exists(si) and os.path.exists(de)):
            continue
        genes = [ln.strip() for ln in open(si) if ln.strip()]
        pairs, _, n_testable = load_de_reference(de, genes)
        if pairs is None or not n_testable:
            continue
        out[ds] = len(pairs) / n_testable
    return pd.Series(out, name="de_density")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--topk", action="store_true")
    args = ap.parse_args()
    B.TOPK = args.topk
    B.RESULTS = os.path.join(HERE, "results", "topk" if args.topk else "")
    B.SWEEP_COL = "top_k" if args.topk else "target_density"
    sweep, pre = B.SWEEP_COL, ("topk_" if args.topk else "")

    new = pd.read_csv(os.path.join(B.RESULTS, "fixed_universe_summary.csv"))
    raw_new = new[~new["missing_run"].astype(bool)].copy()   # floor applied per-sweep
    new = raw_new[raw_new["n_positive_in_edges"] >= MIN_POSITIVES]
    old = B.summary_table(min_reg=B.MIN_REG)
    esr = B.edge_support_table(B.MIN_REG)
    esr = esr.rename(columns={"target_density": sweep,
                              "mean_edge_support_rate": "edge_support_rate"})
    old = old.merge(esr[["dataset", "method", sweep, "edge_support_rate"]],
                    on=["dataset", "method", sweep], how="left")
    dens = de_density()

    key = ["dataset", "method", sweep]
    go_cols = [c for c in ("go_or", "go_or_methodspace", "go03_or",
                           "go03_or_methodspace") if c in new.columns]
    merged = new[key + NEW + go_cols
                 + ["n_positive_in_edges", "n_genes_covered", "n_genes_universe"]].merge(
        old[key + OLD], on=key, how="inner")
    print(f"{len(merged)} (dataset, method, {sweep}) cells with both views "
          f"[>= {MIN_POSITIVES} positives, reg_tested >= {B.MIN_REG}]")

    # ---- 0. is the floor doing the work? --------------------------------------
    print(f"\n=== 0. positive-count floor sweep (does the floor drive the answer?) ===")
    print(f"  {'floor':>6} {'cells':>6} {'ds':>4}   "
          + "".join(f"{LABEL[m]:>16}" for m in NEW))
    for floor in (10, 25, 50, 100, 250, 500):
        sub = raw_new[raw_new["n_positive_in_edges"] >= floor]
        pv = sub.groupby("dataset")[NEW].mean()
        pv["d"] = dens.reindex(pv.index)
        pv = pv.dropna(subset=["d"])
        if len(pv) < 5:
            print(f"  {floor:>6} {len(sub):>6} {len(pv):>4}   (too few datasets)")
            continue
        l = np.log10(pv["d"].clip(lower=1e-6))
        cells = "".join(f"{spearmanr(l, pv[m]).correlation:>+16.3f}" for m in NEW)
        mark = "  <- default" if floor == MIN_POSITIVES else ""
        print(f"  {floor:>6} {len(sub):>6} {len(pv):>4}   {cells}{mark}")

    # ---- 1. decoupling from DE density, at the dataset level -------------------
    per_ds = merged.groupby("dataset")[OLD + NEW].mean()
    per_ds["de_density"] = dens.reindex(per_ds.index)
    per_ds = per_ds.dropna(subset=["de_density"])
    ld = np.log10(per_ds["de_density"].clip(lower=1e-6))
    print(f"\n=== 1. still tracking DE density?  (n = {len(per_ds)} datasets) ===")
    rows = []
    for m in OLD + NEW:
        v = per_ds[m].dropna()
        r = spearmanr(ld.loc[v.index], v)
        rows.append(dict(metric=m, family=("hit-rate (old)" if m in OLD else "GO-style (new)"),
                         rho_de_density=r.correlation, p=r.pvalue, n=len(v)))
        print(f"  {LABEL[m]:22s} {'old' if m in OLD else 'new'}  "
              f"rho = {r.correlation:+.3f}  p = {r.pvalue:.2g}")
    dec = pd.DataFrame(rows)

    # ---- 2. do the methods change places? -------------------------------------
    print("\n=== 2. method-level re-ranking (Spearman, old vs new ordering) ===")
    rr = []
    for ds, blk in merged.groupby("dataset"):
        mm = blk.groupby("method")[OLD + NEW].mean()
        if len(mm) < 5:
            continue
        for o in OLD:
            for n in NEW:
                r = spearmanr(mm[o], mm[n])
                rr.append(dict(dataset=ds, old=o, new=n, rho=r.correlation))
    rr = pd.DataFrame(rr)
    if len(rr):
        piv = rr.pivot_table(index="new", columns="old", values="rho", aggfunc="median")
        print("  median rho across datasets (1.0 = same ordering, 0 = unrelated):")
        print(piv.round(3).to_string())

    # ---- 3. where it moves ----------------------------------------------------
    print("\n=== 3. per-dataset means (sorted by DE density) ===")
    show = per_ds.sort_values("de_density")[["de_density"] + OLD + NEW]
    print(show.round(4).to_string())

    # ---- 4. the GO coverage bias, per method ----------------------------------
    if {"go_or", "go_or_methodspace"} <= set(merged.columns):
        g = merged.dropna(subset=["go_or", "go_or_methodspace", "n_genes_covered"]).copy()
        g["coverage"] = g["n_genes_covered"] / g["n_genes_universe"]
        g["or_ratio"] = g["go_or_methodspace"] / g["go_or"]
        per_m = (g.groupby("method")[["coverage", "or_ratio"]]
                 .median().sort_values("coverage"))
        print("\n=== 4. GO odds ratio: method gene space / fixed universe ===")
        print("  (< 1 means the published OR understates the network; "
              "1.00 at full coverage is the correctness check)")
        print(per_m.round(3).to_string())
        r = spearmanr(per_m["coverage"], per_m["or_ratio"])
        print(f"  coverage vs ratio: rho = {r.correlation:+.3f}, p = {r.pvalue:.2g}")

    outcsv = os.path.join(HERE, "results", f"{pre}fixed_universe_comparison.csv")
    show.to_csv(outcsv)
    dec.to_csv(outcsv.replace(".csv", "_decoupling.csv"), index=False)
    print(f"\nwrote {outcsv}")

    # ---- figure: every metric against DE density -------------------------------
    metrics = OLD + NEW
    fig, axes = plt.subplots(1, len(metrics), figsize=(2.05 * len(metrics), 2.6),
                             squeeze=False)
    for j, m in enumerate(metrics):
        ax = axes[0][j]
        v = per_ds[m]
        c = C_OLD if m in OLD else C_NEW
        ax.set_axisbelow(True)
        ax.grid(True, color=GRID, lw=0.7)
        ax.scatter(ld, v, s=22, color=c, alpha=.85, lw=0)
        r = spearmanr(ld, v)
        ax.set_title(f"{LABEL[m]}\n$\\rho$ = {r.correlation:+.2f}", fontsize=8,
                     color=INK if abs(r.correlation) < 0.5 else MUTED)
        ax.set_xlabel("log$_{10}$ DE density", fontsize=7, color=MUTED)
        ax.tick_params(labelsize=6.5, colors=MUTED)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.suptitle("Hit-rate metrics (orange) are capped by DE density; "
                 "GO-style metrics (blue) should not be", fontsize=9.5, y=1.06)
    fig.tight_layout()
    png = os.path.join(HERE, "paper", "figures", f"{pre}fixed_universe_decoupling.png")
    fig.savefig(png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {png}")


if __name__ == "__main__":
    main()
