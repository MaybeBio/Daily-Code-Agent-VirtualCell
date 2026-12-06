"""A continuous version of the same signal, defined for every gene.

Clustering leaves most genes as singletons -- at the tightest cut only 125 of
4,000 responsive genes land in any module at all, which is too little to weight
a profile with. But the quantity that matters is not membership, it is how
coherently a gene moves with its closest partners across perturbations. That is
defined for every gene without any clustering or threshold:

    coherence(g) = mean of the k largest |correlation| of g with other genes,
                   taken across the response matrix

If sign accuracy rises with it, we have a trust weight covering the whole
readout rather than three percent of it.
"""
import numpy as np
import polars as pl
from pathlib import Path

PROC = Path("data/proc")
K = 10
z = np.load(PROC / "bulk_profiles_gwps.npz", allow_pickle=True)
genes = z["genes"].astype(str)
L = z["logfc"].astype(np.float32)
perts = z["perts"].astype(str)
X = L - L.mean(0)
X /= (X.std(0) + 1e-9)
n = X.shape[1]
print(f"{X.shape[0]} perturbations x {n} genes; computing coherence over the whole readout")

coh = np.zeros(n, np.float32)
step = 1000
for a in range(0, n, step):
    b = min(a + step, n)
    C = np.abs((X[:, a:b].T @ X) / len(X))
    for i in range(b - a):
        C[i, a + i] = 0.0
    part = np.partition(C, -K, axis=1)[:, -K:]
    coh[a:b] = part.mean(1)
print(f"  coherence: median {np.median(coh):.3f}, q10 {np.quantile(coh,.1):.3f}, "
      f"q90 {np.quantile(coh,.9):.3f}")
np.savez(PROC / "gene_coherence.npz", genes=genes, coherence=coh)

R = pl.read_parquet("data/proc/ce2/jurkat_run_ce2_s1.0/de_real.parquet").filter(pl.col("p_adj") < 0.05)
truth = {}
for t, f, v in R.select(["target", "feature", "log2_fold_change"]).iter_rows():
    truth.setdefault(t, {})[f] = v
zp = {x: i for i, x in enumerate(perts)}
gi = {g: i for i, g in enumerate(genes)}
q = np.quantile(coh, [0.2, 0.4, 0.6, 0.8])
print(f"\n{'coherence quintile':>20}{'genes':>8}{'scored pairs':>14}{'sign accuracy':>15}")
bins = [(-1, q[0]), (q[0], q[1]), (q[1], q[2]), (q[2], q[3]), (q[3], 2)]
for lo, hi in bins:
    acc, tot = [], 0
    for t, dd in truth.items():
        if t not in zp:
            continue
        v = L[zp[t]]
        a = [(np.sign(v[gi[g]]) == np.sign(x)) for g, x in dd.items()
             if g in gi and v[gi[g]] != 0 and x != 0 and lo < coh[gi[g]] <= hi]
        if len(a) >= 5:
            acc.append(np.mean(a))
        tot += len(a)
    ng = int(((coh > lo) & (coh <= hi)).sum())
    if acc:
        print(f"  {lo:6.3f} - {hi:6.3f}{ng:>8}{tot:>14}{np.mean(acc):>15.4f}")
