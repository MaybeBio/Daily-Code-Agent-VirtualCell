"""Transfer through modules instead of gene by gene.

A per-gene log2FC transferred from K562 carries two kinds of error: the K562
measurement's own noise (~100 cells per perturbation) and the part of the
response that is genuinely K562-specific. A module basis attacks both. The
response is projected onto a small set of programmes, which averages the noise
away, and the programmes are then RE-EXPRESSED in the target line's own gene
loadings, estimated from that line's control cells -- the same programme, the
genes that carry it *here*.

Three predictors are compared on the same ground truth (the genes the Jurkat
reference calls significant), so the two steps are separable:

    raw        the K562 log2FC as we submit it today
    projected  K562 log2FC through the K562 module basis and back  (denoising)
    aligned    K562 module coefficients, reconstructed with loadings fitted on
               the TARGET line's control cells                     (+ alignment)
"""
import sys
import numpy as np
import polars as pl
import anndata as ad
import scipy.sparse as sp

K = int(sys.argv[1]) if len(sys.argv) > 1 else 100
LINE = sys.argv[2] if len(sys.argv) > 2 else "jurkat"

run = f"data/proc/ce2/{LINE}_run_ce2_s1.0"
R = pl.read_parquet(f"{run}/de_real.parquet").filter(pl.col("p_adj") < 0.05)
truth = {}
for t, f, v in R.select(["target", "feature", "log2_fold_change"]).iter_rows():
    truth.setdefault(t, []).append((f, v))

A = ad.read_h5ad(f"data/proc/submission/real_{LINE}_k100_ce2_s1.0.h5ad")
genes = A.var_names.astype(str).to_numpy()
ctrl = sp.csr_matrix(A[A.obs.target_gene == "non-targeting"].X).toarray().astype(np.float32)
lib = ctrl.sum(1, keepdims=True)
Z = np.log1p(ctrl * (1e4 / np.maximum(lib, 1)))
Z = Z - Z.mean(0)
l = np.log(lib.ravel()); l = (l - l.mean()) / (l.std() + 1e-9)
Z = Z - np.outer(l, (Z * l[:, None]).sum(0) / (l @ l))      # drop the depth axis
gpos = {g: i for i, g in enumerate(genes)}

z = np.load("data/proc/bulk_profiles_gwps.npz", allow_pickle=True)
kp = {p: i for i, p in enumerate(z["perts"].astype(str))}
kg = z["genes"].astype(str)
L = z["logfc"].astype(np.float32)

shared = [g for g in kg if g in gpos]
ki = np.array([{g: i for i, g in enumerate(kg)}[g] for g in shared])
ti = np.array([gpos[g] for g in shared])
print(f"{len(shared)} genes shared between the K562 readout and the {LINE} panel; k = {K}")

# module basis from the K562 response matrix itself
Ls = L[:, ki]
Ls = Ls - Ls.mean(0)
U, S, Vt = np.linalg.svd(Ls, full_matrices=False)
V = Vt[:K]                                        # K x genes
print(f"  top {K} components carry {100*(S[:K]**2).sum()/(S**2).sum():.1f}% of the K562 response variance")

# the same programmes, re-expressed in the target line's control cells
Zs = Z[:, ti]
Sc = Zs @ V.T                                     # cells x K, programme activity here
G = Sc.T @ Sc + 1e-3 * np.trace(Sc.T @ Sc) / K * np.eye(K)
W = np.linalg.solve(G, Sc.T @ Zs)                 # K x genes, loadings fitted in this line
print(f"  programme activity in {LINE} controls explains "
      f"{1 - ((Zs - Sc @ W)**2).sum()/ (Zs**2).sum():.3f} of its control variance")

acc = {"raw": [], "projected": [], "aligned": [], "aligned+raw": []}
npairs = 0
for t, items in truth.items():
    if t not in kp:
        continue
    fs = [f for f, _ in items if f in gpos]
    if len(fs) < 20:
        continue
    real = np.array([v for f, v in items if f in gpos])
    col = {g: i for i, g in enumerate(shared)}
    keep = [i for i, f in enumerate(fs) if f in col]
    if len(keep) < 20:
        continue
    idx = np.array([col[fs[i]] for i in keep]); real = real[keep]
    x = L[kp[t], ki]
    a = x @ V.T
    preds = {"raw": x[idx], "projected": (a @ V)[idx], "aligned": (a @ W)[idx]}
    preds["aligned+raw"] = preds["aligned"] / (np.abs(preds["aligned"]).std() + 1e-9) \
                         + preds["raw"] / (np.abs(preds["raw"]).std() + 1e-9)
    for k, p in preds.items():
        m = (p != 0) & (real != 0)
        if m.sum() >= 20:
            acc[k].append((np.sign(p[m]) == np.sign(real[m])).mean())
    npairs += len(idx)

print(f"\n{len(acc['raw'])} perturbations, {npairs:,} scored pairs")
for k in ("raw", "projected", "aligned", "aligned+raw"):
    if acc[k]:
        print(f"  {k:12s} sign accuracy {np.mean(acc[k]):.4f}")
