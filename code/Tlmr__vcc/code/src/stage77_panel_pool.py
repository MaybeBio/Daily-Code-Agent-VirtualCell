"""Write a panel-whitened pseudobulk pool (stage76) for a 300-target panel.

pds compares each prediction with every panel target's truth, so a target is
better separated when its predicted profile loses what it shares with the
other panel targets' predictions. With M the panel's predicted profiles on the
genes the SVD is fitted on, (M'M/n + lam I)^-1 m_p = A M with
A = U diag(lam / (ev + lam)) U' (an n x n mix of the panel's predictions), so
the same A is applied to every gene. Each target keeps its own norm (so the
pseudobulk spread, and with it the mse credit budget, stays put); the KEEP
fraction of targets with the largest predicted norm is left unwhitened: they
carry most of the mse member (a ratio of sums) and are separated already.

    python -m src.stage77_panel_pool OUT BASE ALPHA KEEP [--panel h1|challenge] [--min-umi 0.5]

--panel challenge: the 300 targets in data/raw/pert_counts.csv, SVD on genes
with a mean of at least --min-umi UMI per control cell across contexts A-C;
--panel h1: the H1 truth's 300 targets and genes (for the H1 cell harness).
Panel target genes are left out of the SVD and keep their values.
"""
import sys
import numpy as np
import anndata as ad
from pathlib import Path

PROC = Path("data/proc")
args = [a for a in sys.argv[1:] if not a.startswith("--")]
opt = {sys.argv[i]: sys.argv[i + 1] for i in range(len(sys.argv) - 1) if sys.argv[i].startswith("--")}
out, base, alpha, keep = args[0], args[1], float(args[2]), float(args[3])
panel_kind = opt.get("--panel", "challenge")
min_umi = float(opt.get("--min-umi", 0.5))

d = np.load(PROC / f"bulk_profiles_{base}.npz", allow_pickle=True)
P, G = d["perts"].astype(str), d["genes"].astype(str)
pi = {p: i for i, p in enumerate(P)}
gi = {g: i for i, g in enumerate(G)}
if panel_kind == "challenge":
    panel = list(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
    cm = None
    for ctx in "ABC":
        a = ad.read_h5ad(f"data/raw/context_{ctx}.h5ad")
        m = np.asarray(a.X.mean(0)).ravel()
        cm = dict(zip(a.var_names, m)) if cm is None else {g: max(v, cm.get(g, 0)) for g, v in zip(a.var_names, m)}
    fit_genes = [g for g, v in cm.items() if v >= min_umi and g in gi]
else:
    h = np.load(PROC / "bulk_profiles_h1.npz", allow_pickle=True)
    panel = list(h["perts"].astype(str))
    ok = h["ctrl_mean"] >= min_umi
    fit_genes = [g for g, e in zip(h["genes"].astype(str), ok) if e and g in gi]
pset = set(panel)
panel = [p for p in panel if p in pi]
fit_genes = [g for g in fit_genes if g not in pset]
rows = np.array([pi[p] for p in panel])
M = np.nan_to_num(d["logfc"][rows]).astype(np.float64)
fc = np.array([gi[g] for g in fit_genes])
U, s, _ = np.linalg.svd(M[:, fc], full_matrices=False)
ev = s ** 2 / len(panel)
lam = alpha * ev.mean()
A = (U * (lam / (ev + lam))) @ U.T
W = A @ M
pcols = np.array([gi[g] for g in panel if g in gi])
nonp = np.ones(len(G), bool); nonp[pcols] = False
n0 = np.linalg.norm(M[:, nonp], axis=1)
W[:, nonp] *= (n0 / np.maximum(np.linalg.norm(W[:, nonp], axis=1), 1e-12))[:, None]
W[:, pcols] = M[:, pcols]
thr = np.quantile(n0, 1 - keep) if keep > 0 else np.inf
strong = n0 >= thr
W[strong] = M[strong]
np.savez(PROC / f"bulk_profiles_{out}.npz", perts=np.array(panel), genes=G, logfc=W.astype(np.float32))
print(f"{out}: {base} panel-whitened ({panel_kind}, {len(panel)} targets, SVD on {len(fit_genes)} genes), "
      f"alpha {alpha:g}, {strong.sum()} strongest kept; mean |cos(new, old)| over whitened "
      f"{np.mean([np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-12) for a, b in zip(W[~strong][:, nonp], M[~strong][:, nonp])]):.3f}")
