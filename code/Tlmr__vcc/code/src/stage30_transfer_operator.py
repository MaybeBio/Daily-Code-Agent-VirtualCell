"""A learned transfer operator, K562 -> another line.

Every correction tried so far has been diagonal: one global scale, one shared
offset, one slope per gene. None can move signal BETWEEN genes, which is what
"the same programme is carried by different genes here" requires. The data to
fit a non-diagonal map exists -- 2,252 perturbations measured in both the K562
genome-wide screen and the Jurkat screen, 2,143 in both K562 and HepG2.

    lfc_target ~ lfc_K562 . T,    T low rank (reduced-rank ridge)

Fitted on perturbations disjoint from the evaluated ones, and -- the test that
matters for the challenge -- fitted on ONE line and applied to ANOTHER, which
is what "an unseen context" means.
"""
import sys
import numpy as np
import polars as pl
import anndata as ad
import scipy.sparse as sp

EVAL_LINE = sys.argv[1] if len(sys.argv) > 1 else "jurkat"
FIT_LINE = sys.argv[2] if len(sys.argv) > 2 else "jurkat"      # same => in-line upper bound
RANKS = [int(x) for x in (sys.argv[3].split(",") if len(sys.argv) > 3 else ["8", "32", "128"])]

run = f"data/proc/ce2/{EVAL_LINE}_run_ce2_s1.0"
R = pl.read_parquet(f"{run}/de_real.parquet").filter(pl.col("p_adj") < 0.05)
truth = {}
for t, f, v in R.select(["target", "feature", "log2_fold_change"]).iter_rows():
    truth.setdefault(t, []).append((f, v))

A = ad.read_h5ad(f"data/proc/submission/real_{EVAL_LINE}_k100_ce2_s1.0.h5ad")
genes = A.var_names.astype(str).to_numpy()
gpos = {g: i for i, g in enumerate(genes)}

k = np.load("data/proc/bulk_profiles_gwps.npz", allow_pickle=True)
kp = {p: i for i, p in enumerate(k["perts"].astype(str))}
kgi = {g: i for i, g in enumerate(k["genes"].astype(str))}
KL = k["logfc"].astype(np.float32)

f = np.load(f"data/proc/bulk_profiles_{FIT_LINE}.npz", allow_pickle=True)
fp = {p: i for i, p in enumerate(f["perts"].astype(str))}
fgi = {g: i for i, g in enumerate(f["genes"].astype(str))}
FL = f["logfc"].astype(np.float32)

shared = [g for g in k["genes"].astype(str) if g in gpos and g in fgi]
sidx = {g: i for i, g in enumerate(shared)}
ksh = np.array([kgi[g] for g in shared])
fsh = np.array([fgi[g] for g in shared])

evaluated = set(truth)
fit_perts = sorted((set(kp) & set(fp)) - evaluated)
print(f"eval on {EVAL_LINE}, operator fitted on K562->{FIT_LINE}")
print(f"  {len(shared)} shared genes, {len(fit_perts)} fitting perturbations "
      f"(evaluated ones excluded: {len(evaluated & set(kp) & set(fp))})")

X = KL[[kp[p] for p in fit_perts]][:, ksh].astype(np.float64)
Y = FL[[fp[p] for p in fit_perts]][:, fsh].astype(np.float64)
# reduced-rank ridge in the row space of X: cheap because n_perts << n_genes
lam = 1e-2 * np.trace(X @ X.T) / len(X)
# kernel form: T = X' (XX' + lam I)^-1 Y, so a new row x predicts (x X') B
KK = X @ X.T
B = np.linalg.solve(KK + lam * np.eye(len(X)), Y)     # n x genes
P = KK @ B                                            # fitted values, n x genes
U, S, Vt = np.linalg.svd(P, full_matrices=False)      # rank-truncate the FITTED map

acc = {"raw": []}
for r in RANKS:
    acc[f"T r={r}"] = []
    acc[f"T r={r} + raw"] = []
for t, items in truth.items():
    if t not in kp:
        continue
    pairs = [(sidx[g], v) for g, v in items if g in sidx]
    if len(pairs) < 20:
        continue
    idx = np.array([i for i, _ in pairs]); real = np.array([v for _, v in pairs])
    x = KL[kp[t], ksh].astype(np.float64)
    m0 = (x[idx] != 0) & (real != 0)
    if m0.sum() < 20:
        continue
    acc["raw"].append((np.sign(x[idx][m0]) == np.sign(real[m0])).mean())
    c = (x @ X.T) @ B                            # full-rank fitted map
    for r in RANKS:
        pr = (c @ Vt[:r].T) @ Vt[:r]             # rank-r version of the same map
        m = (pr[idx] != 0) & (real != 0)
        if m.sum() >= 20:
            acc[f"T r={r}"].append((np.sign(pr[idx][m]) == np.sign(real[m])).mean())
            mix = pr / (pr.std() + 1e-9) + x / (x.std() + 1e-9)
            acc[f"T r={r} + raw"].append((np.sign(mix[idx][m]) == np.sign(real[m])).mean())

print(f"  {len(acc['raw'])} evaluated perturbations")
for kk in acc:
    if acc[kk]:
        print(f"    {kk:16s} sign accuracy {np.mean(acc[kk]):.4f}")
