"""Module consensus as a denoiser, not a least-squares basis.

Stage 28 solved for module coefficients with a ridge over 10,867 modules and
7,354 genes -- underdetermined, so it fit the control cells (R^2 0.82) and
lost accuracy everywhere. The robust form of the same idea needs no solve: a
module's score is the mean response of its members, and a gene's denoised
response is the consensus of the modules it belongs to. Blending that with the
raw value trades measurement noise against module coarseness, and the blend
weight is the only free parameter.
"""
import sys
import numpy as np
import polars as pl
import anndata as ad
import scipy.sparse as sp

LINE = sys.argv[1] if len(sys.argv) > 1 else "jurkat"
MAXSZ = int(sys.argv[2]) if len(sys.argv) > 2 else 60
MINSZ = 4

run = f"data/proc/ce2/{LINE}_run_ce2_s1.0"
R = pl.read_parquet(f"{run}/de_real.parquet").filter(pl.col("p_adj") < 0.05)
truth = {}
for t, f, v in R.select(["target", "feature", "log2_fold_change"]).iter_rows():
    truth.setdefault(t, []).append((f, v))

A = ad.read_h5ad(f"data/proc/submission/real_{LINE}_k100_ce2_s1.0.h5ad")
genes = A.var_names.astype(str).to_numpy()
gpos = {g: i for i, g in enumerate(genes)}
z = np.load("data/proc/bulk_profiles_gwps.npz", allow_pickle=True)
kp = {p: i for i, p in enumerate(z["perts"].astype(str))}
kg = z["genes"].astype(str)
kgi = {g: i for i, g in enumerate(kg)}
L = z["logfc"].astype(np.float32)
shared = [g for g in kg if g in gpos]
sidx = {g: i for i, g in enumerate(shared)}
ki = np.array([kgi[g] for g in shared])


def read_gmt(path):
    out = []
    for line in open(path, encoding="utf-8", errors="replace"):
        f = line.rstrip("\n").split("\t")
        g = [sidx[x] for x in f[2:] if x in sidx] if len(f) > 2 else []
        if MINSZ <= len(g) <= MAXSZ:
            out.append(np.array(sorted(set(g))))
    return out


mods = []
for p in ["ReactomePathways.gmt", "wikipathways.gmt", "msigdb/c2.cp.gmt",
          "msigdb/c5.go.bp.gmt", "msigdb/c5.go.cc.gmt", "msigdb/h.all.gmt"]:
    try:
        mods += read_gmt(f"data/raw/pathways/{p}")
    except FileNotFoundError:
        pass
rows = np.concatenate([np.full(len(m), i) for i, m in enumerate(mods)])
cols = np.concatenate(mods)
Mb = sp.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)),
                   shape=(len(mods), len(shared)))
size = np.asarray(Mb.sum(1)).ravel()
memb = np.asarray(Mb.sum(0)).ravel()
print(f"{LINE}: {len(shared)} genes, {len(mods)} modules of size {MINSZ}-{MAXSZ}; "
      f"genes in >=1 module: {(memb > 0).mean():.1%}, median memberships {np.median(memb[memb>0]):.0f}")

acc = {}
for t, items in truth.items():
    if t not in kp:
        continue
    pairs = [(sidx[f], v) for f, v in items if f in sidx]
    if len(pairs) < 20:
        continue
    idx = np.array([i for i, _ in pairs]); real = np.array([v for _, v in pairs])
    x = L[kp[t], ki].astype(np.float64)
    score = (Mb @ x) / size                      # each module's mean response
    cons = (Mb.T @ score) / np.maximum(memb, 1)  # each gene's consensus over its modules
    for a in (0.0, 0.25, 0.5, 0.75, 1.0):
        p = a * x + (1 - a) * cons
        m = (p[idx] != 0) & (real != 0)
        if m.sum() >= 20:
            acc.setdefault(a, []).append((np.sign(p[idx][m]) == np.sign(real[m])).mean())
    # consensus only where the gene has module support, raw elsewhere
    mix = np.where(memb > 0, 0.5 * x + 0.5 * cons, x)
    m = (mix[idx] != 0) & (real != 0)
    if m.sum() >= 20:
        acc.setdefault("hybrid", []).append((np.sign(mix[idx][m]) == np.sign(real[m])).mean())

print(f"{len(acc[1.0])} perturbations")
for k in sorted(acc, key=str):
    lab = f"alpha={k}" if k != "hybrid" else "hybrid"
    extra = "  (raw)" if k == 1.0 else ("  (pure consensus)" if k == 0.0 else "")
    print(f"  {lab:14s} sign accuracy {np.mean(acc[k]):.4f}{extra}")
