"""Does a transfer operator learned from DRUGS help a KNOCKDOWN prediction?

If the operator captures how a transcriptional programme re-expresses in
another line, the perturbagen that produced the programme should not matter.
Tahoe gives the same drugs in many lines; this fits T on one such pair and
adds it to the K562 lookup exactly as Stage 30 added the CRISPRi-derived
operator, then scores sign accuracy on the Jurkat reference.

A positive result would replace two CRISPRi lines with a hundred drug-screened
ones as the training set for the transfer.
"""
import glob
import itertools
import sys
import numpy as np
import pandas as pd
import polars as pl
import anndata as ad
import scipy.sparse as sp

RANK = int(sys.argv[1]) if len(sys.argv) > 1 else 24
EVAL = "jurkat"

run = f"data/proc/ce2/{EVAL}_run_ce2_s1.0"
R = pl.read_parquet(f"{run}/de_real.parquet").filter(pl.col("p_adj") < 0.05)
truth = {}
for t, f, v in R.select(["target", "feature", "log2_fold_change"]).iter_rows():
    truth.setdefault(t, []).append((f, v))
A = ad.read_h5ad(f"data/proc/submission/real_{EVAL}_k100_ce2_s1.0.h5ad")
panel = set(A.var_names.astype(str))

frames = {}
for f in sorted(glob.glob("data/raw/tahoe/de/*.parquet")):
    d = pd.read_parquet(f, columns=["gene_name", "log2FoldChange", "drug", "Cell_Name_Vevo"])
    d = d[d.gene_name.isin(panel)]
    for ln, sub in d.groupby("Cell_Name_Vevo"):
        frames.setdefault(str(ln), []).append(sub)
mats = {}
for ln, parts in frames.items():
    d = pd.concat(parts)
    m = d.pivot_table(index="drug", columns="gene_name", values="log2FoldChange", aggfunc="mean")
    if m.shape[0] >= 40:
        mats[ln] = m
print(f"{len(mats)} Tahoe lines with >=40 drugs on the challenge gene space")

best = sorted(((len(set(a.index) & set(b.index)), la, lb)
               for (la, a), (lb, b) in itertools.combinations(mats.items(), 2)), reverse=True)[:3]
print("  pairs used:", [(x[1], x[2], x[0]) for x in best])

z = np.load("data/proc/bulk_profiles_gwps.npz", allow_pickle=True)
kp = {p: i for i, p in enumerate(z["perts"].astype(str))}
kg = z["genes"].astype(str)
kgi = {g: i for i, g in enumerate(kg)}
KL = z["logfc"].astype(np.float32)

for nshared, la, lb in best:
    Am, Bm = mats[la], mats[lb]
    drugs = sorted(set(Am.index) & set(Bm.index))
    genes = [g for g in Am.columns if g in Bm.columns and g in kgi]
    X = Am.loc[drugs, genes].to_numpy(np.float64)
    Y = Bm.loc[drugs, genes].to_numpy(np.float64)
    ok = np.isfinite(X).all(0) & np.isfinite(Y).all(0)
    genes = [g for g, k in zip(genes, ok) if k]
    X, Y = X[:, ok], Y[:, ok]
    KK = X @ X.T
    lam = 1e-2 * np.trace(KK) / len(X)
    B = np.linalg.solve(KK + lam * np.eye(len(X)), Y)
    P = KK @ B
    r = min(RANK, len(drugs) - 1)
    U, S, Vt = np.linalg.svd(P, full_matrices=False)
    Vr = Vt[:r]
    gi = {g: i for i, g in enumerate(genes)}
    ki = np.array([kgi[g] for g in genes])

    acc = {"lookup": [], "drug-op": [], "lookup+drug-op": []}
    for t, items in truth.items():
        if t not in kp:
            continue
        pairs = [(gi[g], v) for g, v in items if g in gi]
        if len(pairs) < 20:
            continue
        idx = np.array([i for i, _ in pairs]); real = np.array([v for _, v in pairs])
        x = KL[kp[t], ki].astype(np.float64)
        pr = ((x @ X.T) @ B @ Vr.T) @ Vr
        for name, p in (("lookup", x), ("drug-op", pr),
                        ("lookup+drug-op", x / (x.std() + 1e-9) + pr / (pr.std() + 1e-9))):
            m = (p[idx] != 0) & (real != 0)
            if m.sum() >= 20:
                acc[name].append((np.sign(p[idx][m]) == np.sign(real[m])).mean())
    print(f"\n  {la} -> {lb}: {len(drugs)} shared drugs, {len(genes)} genes, rank {r}")
    for k in acc:
        if acc[k]:
            print(f"    {k:16s} sign accuracy {np.mean(acc[k]):.4f}")
