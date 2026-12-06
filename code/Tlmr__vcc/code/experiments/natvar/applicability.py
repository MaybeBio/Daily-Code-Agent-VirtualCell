"""Is the estimator applicable to the 2026 challenge at all?

The method needs the target gene to vary in the control population: the rule is
at least 5% of control cells with non-zero expression. The 2026 challenge hands
us 18,400 control cells per context and 300 targets per context, and nothing
else -- so this is the first thing to check, before any accuracy question.
"""
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

targets = pd.read_csv("data/raw/pert_counts.csv")["target_gene"].astype(str).unique()
z = np.load("data/proc/bulk_profiles_gwps.npz", allow_pickle=True)
covered = set(z["perts"].astype(str))
print(f"{len(targets)} targets; {sum(t in covered for t in targets)} covered by the K562 lookup, "
      f"{sum(t not in covered for t in targets)} on the model fallback\n")

for ctx in "ABC":
    A = ad.read_h5ad(f"data/raw/context_{ctx}.h5ad")
    X = sp.csr_matrix(A.X)
    gpos = {g: i for i, g in enumerate(A.var_names.astype(str))}
    idx = np.array([gpos[t] for t in targets if t in gpos])
    names = [t for t in targets if t in gpos]
    sub = X[:, idx]
    frac = np.asarray((sub > 0).sum(0)).ravel() / X.shape[0]
    cpm = np.asarray(sub.sum(0)).ravel() / np.asarray(X.sum()) * 1e6
    ok = frac >= 0.05
    unc = np.array([n not in covered for n in names])
    print(f"context {ctx}: {X.shape[0]} control cells, {len(names)}/{len(targets)} targets on the panel")
    print(f"  usable (>=5% of cells non-zero): {ok.sum()} ({ok.mean():.0%})")
    print(f"  among the {unc.sum()} lookup-uncovered targets: {int((ok & unc).sum())} usable")
    print(f"  non-zero fraction: median {np.median(frac):.1%}, q10 {np.quantile(frac,.1):.1%}, "
          f"q90 {np.quantile(frac,.9):.1%}")
    print(f"  target expression: median {np.median(cpm):.1f} CPM, q10 {np.quantile(cpm,.1):.1f}\n")
