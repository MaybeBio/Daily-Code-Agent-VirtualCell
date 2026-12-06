"""Turn natural-variation deltas into the profile format the rest of the
pipeline speaks, so the method can be scored by the competition's own metrics
rather than by a correlation.

The estimator works in log1p(CP10k) space; everything downstream works in log2
fold change against the control mean. The conversion is exact:

    mu_pert = expm1( log1p(mu_ctrl) + delta )
    log2FC  = log2( (mu_pert + eps) / (mu_ctrl + eps) )
"""
import argparse
import numpy as np
import scipy.sparse as sp
import anndata as ad

import sys
sys.path.insert(0, ".")
from experiments.natvar.natvar import lognorm, confounders, residualize, natvar_batch

LINES = {
    "jurkat": ("data/raw/scperturb/NadigOConner2024_jurkat.h5ad", "perturbation", "control"),
    "hepg2": ("data/raw/scperturb/NadigOConner2024_hepg2.h5ad", "perturbation", "control"),
}

ap = argparse.ArgumentParser()
ap.add_argument("--line", default="jurkat")
ap.add_argument("--n-bins", type=int, default=30)
ap.add_argument("--kd-frac", type=float, default=0.15)
ap.add_argument("--n-pc", type=int, default=5)
ap.add_argument("--no-residualize", action="store_true")
ap.add_argument("--out", default="")
a = ap.parse_args()

path, pcol, ctrl_label = LINES[a.line]
A = ad.read_h5ad(path, backed="r")
pert = A.obs[pcol].astype(str).to_numpy()
genes = A.var_names.astype(str).to_numpy()
gpos = {g: i for i, g in enumerate(genes)}

rows = np.where(pert == ctrl_label)[0]
counts = sp.csr_matrix(A[rows].to_memory().X)
Y = lognorm(counts)
lib = np.asarray(counts.sum(1)).ravel()
del counts
if a.no_residualize:
    Yres = Y
    print("  residualize: OFF (the ablation that carries the signal)")
else:
    Z = confounders(Y, lib, gpos, a.n_pc)
    Yres = residualize(Y, Z)
ctrl_mean_log = Yres.mean(0)
mu_ctrl = np.expm1(ctrl_mean_log)
pass

targets = sorted({p for p in pert if p != ctrl_label} & set(gpos))
keep, D, _ = natvar_batch(Yres, [gpos[t] for t in targets], a.n_bins, a.kd_frac)
kept = {gi: i for i, gi in enumerate(keep)}
names = [t for t in targets if gpos[t] in kept]
D = D[[kept[gpos[t]] for t in names]]
print(f"{a.line}: {len(rows)} control cells, {len(names)}/{len(targets)} targets estimated")

eps = 0.1
mu_pert = np.expm1(ctrl_mean_log[None, :] + D)
lfc = np.log2((np.maximum(mu_pert, 0) + eps) / (mu_ctrl[None, :] + eps)).astype(np.float32)
print(f"  log2FC: RMS {np.sqrt((lfc ** 2).mean()):.4f}, "
      f"|lfc|>0.5 in {np.mean(np.abs(lfc) > 0.5):.2%} of entries")
out = a.out or f"data/proc/natvar_profiles_{a.line}.npz"
np.savez(out, perts=np.array(names), genes=genes, logfc=lfc)
print("wrote", out)
