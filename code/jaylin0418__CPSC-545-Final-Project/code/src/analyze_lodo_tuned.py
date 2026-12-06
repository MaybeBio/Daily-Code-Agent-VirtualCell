"""Leave-one-donor-out cross-validation in blood: the donor, not the cell, is the unit of replication.

For each of the 8 donors, probes are fitted on the cells of the other 7 (a random 10 % of them are validation cells,
which choose the penalties and the best layer) and scored on the held-out donor. PCA-50 and HVG-2000 are refitted in
every fold. Per fold and representation:
  f1                 cell type (l2) macro-F1
  protein_r          mean Pearson r over 224 proteins
  protein_resid_r    same after removing the cell-type mean (means from the fold's training cells)
  depth_r2           R^2 for log total RNA count
  depth_r2_within    same after centring truth and prediction within each cell type of the held-out donor
Writes results/lodo_tuned.csv and results/lodo_tuned_tests.csv (donor-level paired differences, t intervals with 7 d.f.,
and two one-sided tests for equivalence within +-0.02).
"""
import numpy as np
import pandas as pd
import torch
from scipy import stats

from common import DEV, MODELS, fit_cls, hvg2000, labels, load, lognorm, macro_f1, pca50, pearson_cols, remove_means, \
    ridge, standardise

D = load()
ad, obs = D.ad, D.obs
donor = obs["donor"].astype(str).values
ct_names = obs["celltype.l2"].astype(str).values
u = np.random.default_rng(0).random(ad.n_obs)
depth = torch.as_tensor(obs["log_ncounts"].values.astype(np.float32)[:, None], device=DEV)
P = torch.as_tensor(D.P, device=DEV)

FOLDS = []
for d in sorted(set(donor)):
    tr = np.where((donor != d) & (u >= 0.1))[0]
    y, n_cls = labels(ct_names, tr)
    FOLDS.append(dict(donor=d, tr=tr, va=np.where((donor != d) & (u < 0.1))[0], te=np.where(donor == d)[0], y=y,
                      n_cls=n_cls, Pr=torch.as_tensor(remove_means(D.P, y, tr), device=DEV)))


def one_fold(X, F):
    tr, va, te, y = F["tr"], F["va"], F["te"], F["y"]
    Z = standardise(X, tr)
    W, b, l2, val_f1 = fit_cls(Z, y, F["n_cls"], tr, va)
    with torch.no_grad():
        out = dict(f1=macro_f1(y[te], (Z[te] @ W + b).argmax(1)), val_f1=val_f1, cls_l2=l2)
        for name, Y in [("protein_r", P), ("protein_resid_r", F["Pr"])]:
            Wr, ymu, lam = ridge(Z, Y, tr, va)
            out[name] = pearson_cols(Z[te] @ Wr + ymu, Y[te]).mean().item()
            if name == "protein_resid_r":
                out["val_protein_resid_r"] = pearson_cols(Z[va] @ Wr + ymu, Y[va]).mean().item()
                out["ridge_lam"] = lam
        Wr, ymu, _ = ridge(Z, depth, tr, va)
        pd_, yt_ = (Z[te] @ Wr + ymu).squeeze(1), depth[te].squeeze(1)
        out["depth_r2"] = (1 - ((pd_ - yt_) ** 2).sum() / ((yt_ - yt_.mean()) ** 2).sum()).item()
        pc, yc = pd_.clone(), yt_.clone()
        lab = torch.as_tensor(pd.factorize(ct_names[te])[0], device=DEV)
        for c in lab.unique():
            m = lab == c
            pc[m] -= pc[m].mean(); yc[m] -= yc[m].mean()
        out["depth_r2_within"] = (1 - ((pc - yc) ** 2).sum() / (yc ** 2).sum()).item()
    return out


rows = []
REPS = [(m, l) for m, L in MODELS.items() for l in (range(0, 13, 2) if L == 12 else [0, 6, 12, 18, 24, 27, 30, 33])]
for m, l in sorted(REPS, key=lambda r: -r[1]):  # every second layer (UCE: 8 layers), deepest first
    X = torch.as_tensor(np.asarray(np.load(f"emb/{m}_mean.npy", mmap_mode="r")[:, l], dtype=np.float32), device=DEV)
    rows += [dict(model=m, layer=l, donor=F["donor"], **one_fold(X, F)) for F in FOLDS]
    print("done", m, l, flush=True)
lib = np.asarray(ad.X.sum(1)).ravel()
for F in FOLDS:  # baselines refitted without the held-out donor
    H = lognorm(ad, hvg2000(ad, F["tr"]), lib)
    for name, feat in [("hvg2000", H), ("pca50", pca50(H, F["tr"])(H))]:
        rows.append(dict(model=name, layer=-1, donor=F["donor"], **one_fold(torch.as_tensor(feat, device=DEV), F)))
    print("done baselines", F["donor"], flush=True)
d = pd.DataFrame(rows)
d.to_csv("results/lodo_tuned.csv", index=False)


def test(x, name, **kw):
    x = np.asarray(x); n = len(x); se = x.std(ddof=1) / np.sqrt(n); tcrit = stats.t.ppf(0.975, n - 1)
    p_tost = max(stats.t.sf((x.mean() + 0.02) / se, n - 1), stats.t.sf((0.02 - x.mean()) / se, n - 1))
    return dict(comparison=name, **kw, mean_diff=x.mean(), sd=x.std(ddof=1), ci_lo=x.mean() - tcrit * se, ci_hi=x.mean() + tcrit * se,
                n_donors_positive=int((x > 0).sum()), p_ttest=stats.ttest_1samp(x, 0).pvalue, p_equivalent_within_0p02=p_tost)


tests = []
base = d[d.model == "pca50"].set_index("donor")
for m in MODELS:
    q = d[d.model == m]
    last = q[q.layer == q.layer.max()].set_index("donor")
    l0 = q[q.layer == 0].set_index("donor")
    for metric, sel in [("f1", "val_f1"), ("protein_resid_r", "val_protein_resid_r")]:
        best = q.loc[q.groupby("donor")[sel].idxmax()].set_index("donor")  # best layer chosen on the fold's validation cells
        tests.append(test(best[metric] - last[metric].loc[best.index], "best layer - last layer", model=m, metric=metric))
        tests.append(test(last[metric] - l0[metric], "last layer - layer 0", model=m, metric=metric))
        tests.append(test(last[metric] - base[metric].loc[last.index], "last layer - PCA-50", model=m, metric=metric))
    for metric in ["depth_r2", "depth_r2_within"]:
        tests.append(test(last[metric] - base[metric].loc[last.index], "last layer - PCA-50", model=m, metric=metric))
t = pd.DataFrame(tests)
t.to_csv("results/lodo_tuned_tests.csv", index=False)
pd.set_option("display.width", 250)
print(d.groupby(["model", "layer"])[["f1", "protein_r", "protein_resid_r", "depth_r2", "depth_r2_within"]].mean().round(3).to_string())
print(t.round(4).to_string(index=False))
