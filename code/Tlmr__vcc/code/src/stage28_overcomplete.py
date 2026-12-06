"""Many small subgraphs, not one global basis.

Stage 27 tested a rank-K SVD of the K562 response matrix: a handful of global
components. The hypothesis to beat is different -- an OVERCOMPLETE dictionary
of small, overlapping modules (curated pathways and complexes, plus de-novo
sets), where each module is a synthetic node joining the genes that carry it.
A response is then a sparse combination of module activations, and the
reconstruction in a new line re-expresses each module with the loadings that
module has THERE.

Reported on the same ground truth as Stage 27: sign accuracy on the genes the
target line's reference calls significant.
"""
import sys
import numpy as np
import polars as pl
import anndata as ad
import scipy.sparse as sp

LINE = sys.argv[1] if len(sys.argv) > 1 else "jurkat"
RIDGE = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
MINSZ, MAXSZ = 5, 400


def read_gmt(path, keep):
    out = {}
    for line in open(path, encoding="utf-8", errors="replace"):
        f = line.rstrip("\n").split("\t")
        if len(f) < 3:
            continue
        g = [x for x in f[2:] if x in keep]
        if MINSZ <= len(g) <= MAXSZ:
            out[f[0]] = g
    return out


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
Z -= Z.mean(0)
l = np.log(lib.ravel()); l = (l - l.mean()) / (l.std() + 1e-9)
Z -= np.outer(l, (Z * l[:, None]).sum(0) / (l @ l))
gpos = {g: i for i, g in enumerate(genes)}

z = np.load("data/proc/bulk_profiles_gwps.npz", allow_pickle=True)
kp = {p: i for i, p in enumerate(z["perts"].astype(str))}
kg = z["genes"].astype(str)
kgi = {g: i for i, g in enumerate(kg)}
L = z["logfc"].astype(np.float32)
shared = [g for g in kg if g in gpos]
sidx = {g: i for i, g in enumerate(shared)}
ki = np.array([kgi[g] for g in shared])
ti = np.array([gpos[g] for g in shared])

sets = {}
for p in ["data/raw/pathways/ReactomePathways.gmt", "data/raw/pathways/wikipathways.gmt",
          "data/raw/pathways/msigdb/h.all.gmt", "data/raw/pathways/msigdb/c2.cp.gmt",
          "data/raw/pathways/msigdb/c5.go.bp.gmt", "data/raw/pathways/msigdb/c5.go.cc.gmt",
          "data/raw/pathways/msigdb/c3.tft.gmt"]:
    try:
        d = read_gmt(p, sidx)
        sets.update({f"{p.split('/')[-1]}:{k}": v for k, v in d.items()})
    except FileNotFoundError:
        pass
print(f"{len(shared)} shared genes, {len(sets)} curated modules of size {MINSZ}-{MAXSZ}")

M = np.zeros((len(sets), len(shared)), dtype=np.float32)
for i, (_, gl) in enumerate(sets.items()):
    idx = [sidx[g] for g in gl]
    M[i, idx] = 1.0 / np.sqrt(len(idx))          # unit-norm indicator
keep = M.sum(1) > 0
M = M[keep]
print(f"  module matrix {M.shape}, genes covered {int((M.sum(0) > 0).sum())}")

Zs = Z[:, ti]
Sc = Zs @ M.T                                     # each module's activity per control cell
G = Sc.T @ Sc
G += RIDGE * np.trace(G) / G.shape[0] * np.eye(G.shape[0])
W = np.linalg.solve(G, Sc.T @ Zs)                 # module -> gene loadings, fitted in THIS line
print(f"  modules explain {1 - ((Zs - Sc @ W) ** 2).sum() / (Zs ** 2).sum():.3f} of control variance")

MMt = M @ M.T
MMt += RIDGE * np.trace(MMt) / MMt.shape[0] * np.eye(MMt.shape[0])

acc = {k: [] for k in ("raw", "projected", "aligned", "aligned+raw")}
for t, items in truth.items():
    if t not in kp:
        continue
    pairs = [(f, v) for f, v in items if f in sidx]
    if len(pairs) < 20:
        continue
    idx = np.array([sidx[f] for f, _ in pairs])
    real = np.array([v for _, v in pairs])
    x = L[kp[t], ki]
    a = np.linalg.solve(MMt, M @ x)               # module activations of the K562 response
    preds = {"raw": x[idx], "projected": (a @ M)[idx], "aligned": (a @ W)[idx]}
    preds["aligned+raw"] = (preds["aligned"] / (preds["aligned"].std() + 1e-9)
                            + preds["raw"] / (preds["raw"].std() + 1e-9))
    for k, p in preds.items():
        m = (p != 0) & (real != 0)
        if m.sum() >= 20:
            acc[k].append((np.sign(p[m]) == np.sign(real[m])).mean())

print(f"\n{len(acc['raw'])} perturbations")
for k in ("raw", "projected", "aligned", "aligned+raw"):
    if acc[k]:
        print(f"  {k:12s} sign accuracy {np.mean(acc[k]):.4f}")
