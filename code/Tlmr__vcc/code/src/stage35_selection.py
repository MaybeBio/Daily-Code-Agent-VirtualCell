"""What `fid` and `jac` would actually pay for a top-K selection.

Stage 34 measured precision on the genes the reference calls significant, but
`fid` counts over the genes WE call, scored against the reference's fold change
whether or not the reference called it significant. This measures the quantity
the metric actually uses, on the full DE table:

    precision  share of our top-K whose sign matches the reference's lfc  -> fid
    hit rate   share of our top-K that are in the reference's significant set
    n_real     how many genes the reference calls, which is the K to aim for
"""
import sys
import numpy as np
import polars as pl

LINE = sys.argv[1] if len(sys.argv) > 1 else "jurkat"
run = f"data/proc/ce2/{LINE}_run_ce2_s1.0"
R = pl.read_parquet(f"{run}/de_real.parquet")
print(f"{LINE}: full DE table {R.shape}")

z = np.load("data/proc/bulk_profiles_gwps.npz", allow_pickle=True)
kp = {p: i for i, p in enumerate(z["perts"].astype(str))}
kgi = {g: i for i, g in enumerate(z["genes"].astype(str))}
KL = z["logfc"].astype(np.float32)

nreal, res = [], {K: {"prec": [], "hit": []} for K in (20, 50, 100, 200, 400)}
for t, g in R.group_by("target"):
    t = t[0] if isinstance(t, tuple) else t
    if t not in kp:
        continue
    d = g.select(["feature", "log2_fold_change", "p_adj"]).to_numpy()
    feats = d[:, 0].astype(str)
    real = d[:, 1].astype(float)
    padj = d[:, 2].astype(float)
    sig = np.nan_to_num(padj, nan=1.0) < 0.05
    nreal.append(int(sig.sum()))
    pred = np.array([KL[kp[t], kgi[f]] if f in kgi else 0.0 for f in feats])
    adj = np.isfinite(real) & (real != 0) & (pred != 0)
    if adj.sum() < 50:
        continue
    order = np.argsort(-np.abs(pred))
    order = order[adj[order]]
    for K in res:
        sel = order[:K]
        if len(sel) < K:
            continue
        res[K]["prec"].append((np.sign(pred[sel]) == np.sign(real[sel])).mean())
        res[K]["hit"].append(sig[sel].mean())

nreal = np.array(nreal)
print(f"  n_real per target: median {np.median(nreal):.0f}, mean {nreal.mean():.0f}, "
      f"q25 {np.quantile(nreal,.25):.0f}, q75 {np.quantile(nreal,.75):.0f}")
b, r = 0.513, 0.813                      # the fid anchors from the spec
print(f"\n{'K':>6}{'precision':>11}{'-> fid scaled':>15}{'in ref sig set':>16}")
for K, v in res.items():
    if v["prec"]:
        p = np.mean(v["prec"])
        cov = np.minimum(1.0, K / np.maximum(nreal, 1)).mean()
        print(f"{K:6d}{p:11.4f}{(p*cov-b)/(r-b):15.3f}{np.mean(v['hit']):16.3f}")
print("\nfid scaled = (precision * coverage - 0.513) / 0.300, coverage = mean min(1, K/n_real)")
