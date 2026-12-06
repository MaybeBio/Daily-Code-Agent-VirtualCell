"""The within-type protein claim under every control at once, with the donor as unit of replication.

Leave-one-donor-out (8 folds). In each fold everything is refitted without the held-out donor: cell-type means,
the regression of technical covariates, HVG selection, PCA, and ridge probes (penalty chosen on 10 % validation cells).

Targets (224 proteins, mean Pearson r on the held-out donor)
  resid_l2        protein minus its mean in the cell's l2 type (the main-text target)
  resid_l3        protein minus its mean in the cell's l3 type (finer)
  resid_l3_tech   resid_l3 after regressing out log RNA counts, log genes detected and log total ADT counts
Representations
  last layers of scGPT / Geneformer / UCE; PCA-50 and HVG-2000 (2,000 Seurat HVGs of the fold's training cells); pca768_all (768 PCs of every gene
  detected in >= 0.5 % of training cells: the width of Geneformer and broader gene coverage than PCA-50);
  pca768_all+rnacov (the same plus log RNA counts and log genes detected as two extra features);
  pca768_all+cov (plus log total ADT as well: an oracle, since no RNA model can observe it).

Also reports the Geneformer - pca768_all difference per cell type (l2) on resid_l3_tech.
Writes results/protein_lodo.csv, results/protein_lodo_tests.csv, results/protein_lodo_by_type.csv.
"""
import numpy as np
import pandas as pd
import scanpy as sc
import torch
from scipy import stats

from common import DEV as dev, MODELS, hvg2000, lognorm, pca50, pearson_cols, remove_means, ridge, standardise

ad = sc.read_h5ad("data/pbmc50k.h5ad")
obs = ad.obs
donor = obs["donor"].astype(str).values
DONORS = sorted(set(donor))
l2 = obs["celltype.l2"].astype(str).values
l3 = obs["celltype.l3"].astype(str).values
names = [str(n) for n in ad.uns["protein_names"]]
raw = sc.read_h5ad("data/pbmc_seurat_v4.h5ad", backed="r")
log_adt = np.log(raw.obsm["protein_counts"].loc[ad.obs_names][names].values.sum(1).astype(np.float64))
P = np.asarray(ad.obsm["protein"], dtype=np.float64)
COV = np.stack([obs["log_ncounts"].values, obs["log_ngenes"].values, log_adt], 1)
u = np.random.default_rng(0).random(ad.n_obs)
X = ad.X.tocsr()
lib = np.asarray(X.sum(1)).ravel()
EMB = {m: np.asarray(np.load(f"emb/{m}_mean.npy", mmap_mode="r")[:, L], dtype=np.float32) for m, L in MODELS.items()}


def ridge_predict(Z, Y, tr, va, te):
    W, ymu, _ = ridge(Z, Y, tr, va)
    return Z[te] @ W + ymu


rows, bytype = [], []
for d in DONORS:
    te = np.where(donor == d)[0]
    tr = np.where((donor != d) & (u >= 0.1))[0]
    va = np.where((donor != d) & (u < 0.1))[0]
    R2, R3 = remove_means(P, l2, tr), remove_means(P, l3, tr)
    C = (COV - COV[tr].mean(0)) / COV[tr].std(0)
    C1 = np.hstack([C, np.ones((len(C), 1))])
    beta, *_ = np.linalg.lstsq(C1[tr], R3[tr], rcond=None)
    T = {k: torch.as_tensor(v.astype(np.float32), device=dev) for k, v in
         [("resid_l2", R2), ("resid_l3", R3), ("resid_l3_tech", R3 - C1 @ beta)]}
    # baselines refitted without the held-out donor
    keep = np.asarray((X[tr] > 0).mean(0)).ravel() >= 0.005
    A = torch.as_tensor(np.log1p(X[:, keep].multiply(1e4 / lib[:, None]).toarray()).astype(np.float32), device=dev)
    mu, sd = A[tr].mean(0), A[tr].std(0) + 1e-6
    Zs = ((A - mu) / sd).clamp(-10, 10)
    torch.manual_seed(0)  # pca_lowrank is randomised: fix its seed in every fold so that reruns agree
    _, _, V = torch.pca_lowrank(Zs[tr], q=768, center=True, niter=4)
    pca_all = ((Zs - Zs[tr].mean(0)) @ V).cpu().numpy()
    H = lognorm(ad, hvg2000(ad, tr), lib)  # PCA-50 and HVG-2000 as in make_baselines.py, on the fold's training cells
    F = dict(EMB)
    F["pca50"] = pca50(H, tr)(H)
    F["hvg2000"] = H
    F["pca768_all"] = pca_all
    F["pca768_all+rnacov"] = np.hstack([pca_all, C[:, :2].astype(np.float32)])  # RNA-side covariates only
    F["pca768_all+cov"] = np.hstack([pca_all, C.astype(np.float32)])  # also total ADT, which no RNA model can see
    del A, Zs
    torch.cuda.empty_cache()
    pred = {}
    for name, x in F.items():
        Z = standardise(x, tr)
        for tname, Y in T.items():
            yh = ridge_predict(Z, Y, tr, va, te)
            rows.append(dict(donor=d, rep=name, target=tname, r=pearson_cols(yh, Y[te]).mean().item()))
            if tname == "resid_l3_tech" and name in ("geneformer", "uce33", "pca768_all"):
                pred[name] = yh
    Yte = T["resid_l3_tech"][te]
    for c in np.unique(l2[te]):
        m = torch.as_tensor(l2[te] == c, device=dev)
        if int(m.sum()) < 50:
            continue
        bytype.append(dict(donor=d, celltype=c, n=int(m.sum()),
                           **{k: pearson_cols(v[m], Yte[m]).mean().item() for k, v in pred.items()}))
    pd.DataFrame(rows).to_csv("results/protein_lodo.csv", index=False)
    print("done", d, flush=True)

r = pd.DataFrame(rows)
bt = pd.DataFrame(bytype); bt.to_csv("results/protein_lodo_by_type.csv", index=False)
w = r.pivot_table(index=["target", "donor"], columns="rep", values="r")
tests = []
for t in ["resid_l2", "resid_l3", "resid_l3_tech"]:
    for m in ["geneformer", "uce33", "scgpt"]:
        for b in ["pca50", "hvg2000", "pca768_all", "pca768_all+rnacov", "pca768_all+cov"]:
            x = (w.loc[t][m] - w.loc[t][b]).values
            se = x.std(ddof=1) / np.sqrt(len(x)); tc = stats.t.ppf(0.975, len(x) - 1)
            tests.append(dict(target=t, model=m, versus=b, mean_diff=x.mean(), ci_lo=x.mean() - tc * se, ci_hi=x.mean() + tc * se,
                              n_donors_positive=int((x > 0).sum()), p=stats.ttest_1samp(x, 0).pvalue))
tt = pd.DataFrame(tests); tt.to_csv("results/protein_lodo_tests.csv", index=False)
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 200)
print(r.groupby(["target", "rep"]).r.mean().unstack("rep").round(3).to_string())
print(tt.round(4).to_string(index=False))
g = bt.groupby("celltype")[["geneformer", "uce33", "pca768_all", "n"]].mean()
g["gf_minus_pca"] = g.geneformer - g.pca768_all
print(g.sort_values("gf_minus_pca", ascending=False).round(3).to_string())
