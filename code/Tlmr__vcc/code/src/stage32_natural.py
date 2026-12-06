"""Nature as the perturbation source.

Cell lines differ from each other by mutation, copy number and regulatory
state, so a panel of them is a set of experiments nobody had to run: the lines
that happen to express gene g weakly are its natural hypomorphs. Across CCLE's
~1,400 lines the covariation of every gene with g is therefore a knockdown-like
profile of g -- available for EVERY gene, including the 31 challenge targets
the K562 screen never perturbed, and computable within a chosen lineage so the
profile is matched to the context we are predicting.

Scored the same way as every other predictor: sign accuracy on the genes the
target line's own reference calls significant.
"""
import sys
import numpy as np
import pandas as pd
import polars as pl
import anndata as ad
import scipy.sparse as sp

LINE = sys.argv[1] if len(sys.argv) > 1 else "jurkat"
LINEAGE = sys.argv[2] if len(sys.argv) > 2 else "all"
NPC = int(sys.argv[3]) if len(sys.argv) > 3 else 0

run = f"data/proc/ce2/{LINE}_run_ce2_s1.0"
R = pl.read_parquet(f"{run}/de_real.parquet").filter(pl.col("p_adj") < 0.05)
truth = {}
for t, f, v in R.select(["target", "feature", "log2_fold_change"]).iter_rows():
    truth.setdefault(t, []).append((f, v))

A = ad.read_h5ad(f"data/proc/submission/real_{LINE}_k100_ce2_s1.0.h5ad")
panel = A.var_names.astype(str).to_numpy()
ppos = {g: i for i, g in enumerate(panel)}

ex = pd.read_csv("data/raw/depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
ex.columns = [c.split(" (")[0] for c in ex.columns]
ex = ex.loc[:, ~ex.columns.duplicated()]
if LINEAGE != "all":
    mo = pd.read_csv("data/raw/depmap/Model.csv", index_col=0)
    col = "OncotreeLineage" if "OncotreeLineage" in mo.columns else "lineage"
    keep = mo.index[mo[col].astype(str).str.contains(LINEAGE, case=False, na=False)]
    ex = ex.loc[ex.index.intersection(keep)]
print(f"CCLE panel: {ex.shape[0]} lines x {ex.shape[1]} genes (lineage filter: {LINEAGE})")

shared = [g for g in ex.columns if g in ppos]
E = ex[shared].to_numpy(dtype=np.float32)
E = E - E.mean(0)
sd = E.std(0) + 1e-9
E = E / sd
if NPC > 0:
    # the leading axes of a cell-line panel are tissue identity, which is not
    # what a knockdown does; strip them so the residue is regulatory coupling
    U, S, Vt = np.linalg.svd(E, full_matrices=False)
    E = E - (U[:, :NPC] * S[:NPC]) @ Vt[:NPC]
    E = E / (E.std(0) + 1e-9)
    print(f"  removed the top {NPC} components of the line panel")
n = len(E)
sidx = {g: i for i, g in enumerate(shared)}

z = np.load("data/proc/bulk_profiles_gwps.npz", allow_pickle=True)
kp = {p: i for i, p in enumerate(z["perts"].astype(str))}
kgi = {g: i for i, g in enumerate(z["genes"].astype(str))}
KL = z["logfc"].astype(np.float32)

acc = {k: [] for k in ("lookup", "natural", "lookup+natural")}
for t, items in truth.items():
    if t not in sidx:
        continue
    pairs = [(g, v) for g, v in items if g in sidx]
    if len(pairs) < 20:
        continue
    idx = np.array([sidx[g] for g, _ in pairs])
    real = np.array([v for _, v in pairs])
    nat = -(E[:, sidx[t]] @ E) / n                      # knocking g down lowers what tracks g
    lk = np.zeros(len(shared))
    if t in kp:
        have = [(i, kgi[g]) for i, g in enumerate(shared) if g in kgi]
        ii = np.array([a for a, _ in have]); jj = np.array([b for _, b in have])
        lk[ii] = KL[kp[t], jj]
    for name, p in (("lookup", lk), ("natural", nat),
                    ("lookup+natural", lk / (lk.std() + 1e-9) + nat / (nat.std() + 1e-9))):
        m = (p[idx] != 0) & (real != 0)
        if m.sum() >= 20:
            acc[name].append((np.sign(p[idx][m]) == np.sign(real[m])).mean())

print(f"{len(acc['natural'])} perturbations scored")
for k in ("lookup", "natural", "lookup+natural"):
    if acc[k]:
        print(f"  {k:16s} sign accuracy {np.mean(acc[k]):.4f}   (n={len(acc[k])})")
