"""Find the gene sets ourselves, from the responses rather than from a database.

Every set we have tried came from somewhere else: curated pathways, a rank-100
SVD, co-expression across CCLE lines, WGCNA on control cells (which produced no
module larger than twelve genes). The substrate none of them used is the one
place where sets are actually visible -- the response matrix itself, 9,787
perturbations by 8,246 genes, where genes that move together across thousands
of knockdowns form real co-response modules.

And the question asked of them here is not reconstruction, which has failed
four times, but membership as a *weight*: do genes that sit inside a tight
co-response module transfer to another line better than genes that do not?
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
print(f"response matrix: {L.shape[0]} perturbations x {L.shape[1]} genes")

X = L - L.mean(0)
X /= (X.std(0) + 1e-9)
sel = np.argsort(-L.std(0))[:4000]           # the genes that actually move
C = (X[:, sel].T @ X[:, sel]) / len(X)
np.fill_diagonal(C, 1.0)
print(f"  clustering the {len(sel)} most responsive genes")
d = 1.0 - np.abs(C)
np.fill_diagonal(d, 0.0)
iu = np.triu_indices(len(sel), 1)
Z = linkage(d[iu], method="average")
for t in (0.6, 0.7, 0.8):
    lab = fcluster(Z, t=t, criterion="distance")
    s = np.bincount(lab)
    print(f"    cut {t}: {lab.max()} clusters, {(s >= 10).sum()} with >=10 genes, "
          f"largest {s.max()}, assigned {(s[lab] >= 10).sum()}/{len(sel)}")
lab = fcluster(Z, t=0.7, criterion="distance")
sizes = np.bincount(lab)
in_mod = sizes[lab] >= 10
print(f"  {in_mod.sum()} of {len(sel)} responsive genes sit in a module of >=10")

R = pl.read_parquet("data/proc/ce2/jurkat_run_ce2_s1.0/de_real.parquet").filter(pl.col("p_adj") < 0.05)
truth = {}
for t, f, v in R.select(["target", "feature", "log2_fold_change"]).iter_rows():
    truth.setdefault(t, {})[f] = v
zp = {x: i for i, x in enumerate(perts)}
gi = {g: i for i, g in enumerate(genes)}
mod_of = {genes[sel[i]]: (lab[i] if in_mod[i] else 0) for i in range(len(sel))}

acc_in, acc_out = [], []
for t, d2 in truth.items():
    if t not in zp:
        continue
    v = L[zp[t]]
    a = [(np.sign(v[gi[g]]) == np.sign(x)) for g, x in d2.items()
         if g in gi and v[gi[g]] != 0 and x != 0 and mod_of.get(g, 0) > 0]
    b = [(np.sign(v[gi[g]]) == np.sign(x)) for g, x in d2.items()
         if g in gi and v[gi[g]] != 0 and x != 0 and mod_of.get(g, -1) == 0]
    if len(a) >= 10:
        acc_in.append(np.mean(a))
    if len(b) >= 10:
        acc_out.append(np.mean(b))
print(f"\nsign accuracy on the Jurkat reference's significant genes:")
print(f"  genes inside a co-response module : {np.mean(acc_in):.4f}  (n={len(acc_in)} targets)")
print(f"  genes outside one                 : {np.mean(acc_out):.4f}  (n={len(acc_out)} targets)")
np.savez(PROC / "coresponse_modules.npz", genes=genes[sel], labels=lab)
