#!/usr/bin/env python
"""Check whether the similarity definition changes the method ranking."""
import itertools
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.argv = [sys.argv[0], "--topk"]           # read at import time by the loader
sys.path.insert(0, os.path.join(HERE, "scripts"))
import plot_go_boxplots as B                                        # noqa: E402

BASES = ["GenePT", "gene2vec", "UCE_ESM", "scGPT", "scFoundation", "Geneformer",
         "scGPT_ctx", "Geneformer_ctx"]
VARIANTS = [("+cos", "raw cosine (reported)"),
            ("+cos_pc1", "cosine after PC1 removal"),
            ("+cos_gauss", "cosine after PC1 removal + gaussianization")]
GO_KEYS = ["go_or", "go_auroc", "go_auprc"]
PERT_KEYS = ["de_or", "de_auroc", "enrich_sig_rate"]


def medians(variant):
    """method -> {metric: median over the 14 datasets}, for one similarity variant."""
    B.METHODS = [b + variant for b in BASES]
    B.BASELINE = B.METHODS[0]                # load() appends it; harmless duplicate
    out = {}
    for key in GO_KEYS + PERT_KEYS:
        cfg = dict((B.SELECTED_GO03 if key.startswith("go") else B.SELECTED_PERT)[key])
        wide = B.load(cfg)
        out[key] = wide.median(axis=0, skipna=True)
    med = pd.DataFrame(out)
    med.index = [i[: -len(variant)] if i.endswith(variant) else i for i in med.index]
    return med[~med.index.duplicated()].reindex(BASES)


def overall_rank(med):
    """The figures' composite: mean of the GO and perturbational average ranks."""
    rank = med.apply(lambda c: c.rank(ascending=False, na_option="keep"))
    score = pd.concat([rank[GO_KEYS].mean(axis=1, skipna=True),
                       rank[PERT_KEYS].mean(axis=1, skipna=True)], axis=1).mean(axis=1)
    return score.rank(), rank


def main():
    meds = {v: medians(v) for v, _ in VARIANTS}
    ranks = pd.DataFrame({v: overall_rank(meds[v])[0] for v, _ in VARIANTS})

    print("overall rank by similarity definition (1 = best of the eight)")
    print(ranks.to_string(float_format=lambda x: f"{x:.1f}"))

    rs = {}
    for a, b in itertools.combinations([v for v, _ in VARIANTS], 2):
        rs[(a, b)] = spearmanr(ranks[a], ranks[b]).statistic
        print(f"  Spearman {a:11s} vs {b:11s} = {rs[(a, b)]:.3f}")
    print(f"  mean pairwise Spearman = {np.mean(list(rs.values())):.3f}")
    span = ranks.max(axis=1) - ranks.min(axis=1)
    print(f"  rank span: median {span.median():.1f}, max {span.max():.1f}")

    print("\nmetric medians by variant (over the eight representations)")
    for key in GO_KEYS + PERT_KEYS:
        vals = {v: meds[v][key].median() for v, _ in VARIANTS}
        lo, hi = min(vals.values()), max(vals.values())
        print(f"  {key:16s} " + "  ".join(f"{v}={x:.3f}" for v, x in vals.items())
              + f"   (spread {hi - lo:+.3f})")

    rows = []
    for v, label in VARIANTS:
        for m in BASES:
            rows.append({"variant": v, "variant_label": label, "method": m,
                         "overall_rank": ranks.at[m, v],
                         **{k: meds[v].at[m, k] for k in GO_KEYS + PERT_KEYS}})
    out = os.path.join(HERE, "results", "robustness_similarity.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print("\nwrote", os.path.relpath(out, HERE))


if __name__ == "__main__":
    main()
