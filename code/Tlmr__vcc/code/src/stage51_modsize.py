"""Does module size matter, or is tightness what matters?

The >=10 threshold in the first co-response run was borrowed from WGCNA
convention and it left only 349 of 4,000 responsive genes assigned. A
three-gene co-response module is not noise -- it is what a small complex looks
like, and those are the units whose members should move together most reliably.
This measures sign accuracy by module size, singletons included.
"""
import numpy as np
import polars as pl
from pathlib import Path
from scipy.cluster.hierarchy import linkage, fcluster

PROC = Path("data/proc")
z = np.load(PROC / "bulk_profiles_gwps.npz", allow_pickle=True)
genes = z["genes"].astype(str)
L = z["logfc"].astype(np.float32)
perts = z["perts"].astype(str)
X = L - L.mean(0)
X /= (X.std(0) + 1e-9)
sel = np.argsort(-L.std(0))[:4000]
C = (X[:, sel].T @ X[:, sel]) / len(X)
np.fill_diagonal(C, 1.0)
d = 1.0 - np.abs(C)
np.fill_diagonal(d, 0.0)
Z = linkage(d[np.triu_indices(len(sel), 1)], method="average")

R = pl.read_parquet("data/proc/ce2/jurkat_run_ce2_s1.0/de_real.parquet").filter(pl.col("p_adj") < 0.05)
truth = {}
for t, f, v in R.select(["target", "feature", "log2_fold_change"]).iter_rows():
    truth.setdefault(t, {})[f] = v
zp = {x: i for i, x in enumerate(perts)}
gi = {g: i for i, g in enumerate(genes)}

for cut in (0.5, 0.6, 0.7):
    lab = fcluster(Z, t=cut, criterion="distance")
    sizes = np.bincount(lab)
    size_of = {genes[sel[i]]: int(sizes[lab[i]]) for i in range(len(sel))}
    bins = [(1, 1), (2, 2), (3, 4), (5, 9), (10, 19), (20, 10 ** 6)]
    hits = {b: [] for b in bins}
    cov = {b: 0 for b in bins}
    for t, dd in truth.items():
        if t not in zp:
            continue
        v = L[zp[t]]
        for lo, hi in bins:
            a = [(np.sign(v[gi[g]]) == np.sign(x)) for g, x in dd.items()
                 if g in gi and v[gi[g]] != 0 and x != 0 and lo <= size_of.get(g, 0) <= hi]
            if len(a) >= 5:
                hits[(lo, hi)].append(np.mean(a))
            cov[(lo, hi)] += len(a)
    print(f"\ncut {cut}: {lab.max()} clusters over {len(sel)} genes")
    print(f"  {'module size':>14}{'genes':>9}{'scored pairs':>14}{'sign accuracy':>15}")
    for lo, hi in bins:
        n_genes = sum(1 for i in range(len(sel)) if lo <= sizes[lab[i]] <= hi)
        if hits[(lo, hi)]:
            lbl = f"{lo}" if lo == hi else (f"{lo}+" if hi > 10 ** 5 else f"{lo}-{hi}")
            print(f"  {lbl:>14}{n_genes:>9}{cov[(lo,hi)]:>14}{np.mean(hits[(lo,hi)]):>15.4f}")
