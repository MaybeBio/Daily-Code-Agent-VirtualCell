"""Pool from the genome-wide CRISPRi screen in primary human CD4+ T cells (Marson lab 2025).

GWCD4i.DE_stats.h5ad holds DESeq2 results per (target, culture condition) over
10,282 genes, three conditions (Rest, Stim8hr, Stim48hr), four donors pooled.
The log_fc layer is log2, like our other pools. Rows are kept where the
on-target knockdown is significant; a target's profile is the mean over the
conditions selected.

    python -m src.stage59_cd4_pool [Rest,Stim8hr,Stim48hr]

Writes bulk_profiles_cd4.npz (all three conditions) or bulk_profiles_cd4_<cond>.npz.
"""
import sys
import h5py
import numpy as np
from pathlib import Path

CONDS = sys.argv[1].split(",") if len(sys.argv) > 1 else ["Rest", "Stim8hr", "Stim48hr"]
out = "cd4" if len(CONDS) == 3 else "cd4_" + "_".join(CONDS)


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])


def col(f, k):
    d = f["obs"][k]
    if isinstance(d, h5py.Group):
        return dec(d["categories"][:])[d["codes"][:]]
    return d[:]


with h5py.File("data/raw/cd4/GWCD4i.DE_stats.h5ad", "r") as f:
    var = f["var"]
    gk = "gene_name" if "gene_name" in var else "_index"
    g = var[gk]
    genes = dec(g["categories"][:])[g["codes"][:]] if isinstance(g, h5py.Group) else dec(g[:])
    tgt = col(f, "target_contrast_gene_name")
    cond = col(f, "culture_condition")
    ok = col(f, "ontarget_significant").astype(bool)
    rows = np.where(ok & np.isin(cond, CONDS))[0]
    L = f["layers"]["log_fc"]
    X = np.stack([L[i] for i in rows]).astype(np.float32) if len(rows) < 5000 else L[:][rows]
tgt = tgt[rows]
perts = np.array(sorted(set(tgt)))
pos = {p: i for i, p in enumerate(perts)}
acc = np.zeros((len(perts), len(genes)))
n = np.zeros(len(perts))
X = np.nan_to_num(X)
for r, p in enumerate(tgt):
    acc[pos[p]] += X[r]
    n[pos[p]] += 1
acc /= n[:, None]
np.savez(Path("data/proc") / f"bulk_profiles_{out}.npz", perts=perts, genes=genes,
         logfc=acc.astype(np.float32), n_cells=n)
print(f"{out}: {len(rows)} rows with a significant knockdown, {len(perts)} targets x {len(genes)} genes")
