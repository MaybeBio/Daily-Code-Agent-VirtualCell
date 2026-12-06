"""Both `fid` and `jac` hinge on one thing: can we name the genes the
reference will call significant? Stage 35 showed our top-K by |predicted lfc|
contains only 9-20% of them, and that a coin-flip sign on the rest pins `fid`
at its observed 0.50. A gene is called significant when its effect is large
AND it is well enough expressed to be powered, and we use only the first half.
This ranks by |predicted lfc| * expression^gamma and measures the hit rate."""
import sys
import numpy as np
import polars as pl
import anndata as ad
import scipy.sparse as sp

LINE = sys.argv[1] if len(sys.argv) > 1 else "jurkat"
R = pl.read_parquet(f"data/proc/ce2/{LINE}_run_ce2_s1.0/de_real.parquet")
A = ad.read_h5ad(f"data/proc/submission/real_{LINE}_k100_ce2_s1.0.h5ad")
ctrl = sp.csr_matrix(A[A.obs.target_gene == "non-targeting"].X).toarray().astype(np.float32)
cpm = ctrl * (1e6 / np.maximum(ctrl.sum(1, keepdims=True), 1))
ex = {g: v for g, v in zip(A.var_names.astype(str), np.log10(cpm.mean(0) + 1))}
z = np.load("data/proc/bulk_profiles_gwps.npz", allow_pickle=True)
kp = {p: i for i, p in enumerate(z["perts"].astype(str))}
kgi = {g: i for i, g in enumerate(z["genes"].astype(str))}
KL = z["logfc"].astype(np.float32)

GAM = [0.0, 1.0, 2.0, 3.0]
out = {g: {K: {"hit": [], "prec": []} for K in (400, 800, 1500, 3000)} for g in GAM}
nreal = []
for t, g in R.group_by("target"):
    t = t[0] if isinstance(t, tuple) else t
    if t not in kp:
        continue
    d = g.select(["feature", "log2_fold_change", "p_adj"]).to_numpy()
    f = d[:, 0].astype(str); real = d[:, 1].astype(float)
    sig = np.nan_to_num(d[:, 2].astype(float), nan=1.0) < 0.05
    pred = np.array([KL[kp[t], kgi[x]] if x in kgi else 0.0 for x in f])
    e = np.array([ex.get(x, 0.0) for x in f])
    adj = np.isfinite(real) & (real != 0) & (pred != 0)
    if adj.sum() < 500 or sig.sum() < 10:
        continue
    nreal.append(int(sig.sum()))
    for gam in GAM:
        s = np.abs(pred) * (e ** gam if gam else 1.0)
        o = np.argsort(-s); o = o[adj[o]]
        for K in out[gam]:
            sel = o[:K]
            if len(sel) == K:
                out[gam][K]["hit"].append(sig[sel].mean())
                out[gam][K]["prec"].append((np.sign(pred[sel]) == np.sign(real[sel])).mean())
nreal = np.array(nreal)
b, r = 0.513, 0.813
print(f"{LINE}: {len(nreal)} targets, n_real median {np.median(nreal):.0f} mean {nreal.mean():.0f}")
print(f"\n{'gamma':>6}{'K':>6}{'in ref sig set':>16}{'sign precision':>16}{'fid scaled':>12}")
for gam in GAM:
    for K in (400, 800, 1500, 3000):
        v = out[gam][K]
        if not v["hit"]:
            continue
        p = np.mean(v["prec"]); cov = np.minimum(1.0, K / np.maximum(nreal, 1)).mean()
        print(f"{gam:6.1f}{K:6d}{np.mean(v['hit']):16.3f}{p:16.4f}{(p*cov-b)/(r-b):12.3f}")
