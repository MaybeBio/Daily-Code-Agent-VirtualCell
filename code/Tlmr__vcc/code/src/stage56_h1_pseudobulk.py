"""Pseudobulk logFC for the VCC 2025 H1 hESC screen (Arc's own CRISPRi + 10x Flex platform).

The 2025 challenge data are public in full (train 150, validation 50, test 100
targets, ~300k cells) and were produced by the same group, with the same
chemistry, as the 2026 reference. That makes them the only screen we have on the
board's platform: they calibrate platform-level quantities (knockdown depth,
CRISPRi cis-spreading) and 25 of their targets are also 2026 targets.

    python -m src.stage56_h1_pseudobulk [Training Validation Test]

Writes data/proc/bulk_profiles_h1.npz in the same layout as the other pools:
perts, genes, logfc = log2((mean UMI + 0.1) / (non-targeting mean UMI + 0.1)),
the convention of src/stage15_bulk_profiles, n_cells, plus ctrl_mean.
"""
import sys
import h5py
import numpy as np
from pathlib import Path

RAW = Path("data/raw/vcc2025")
SPLITS = sys.argv[1:] or ["Training", "Validation", "Test"]
CHUNK = 20000


def decode(a):
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a])


def obs_col(f, name):
    d = f["obs"][name]
    if isinstance(d, h5py.Group):
        return decode(d["categories"][:])[d["codes"][:]]
    return decode(d[:])


sums, cells, genes = {}, {}, None
for s in SPLITS:
    with h5py.File(RAW / f"adata_{s}.h5ad", "r") as f:
        g = decode(f["var"]["_index"][:])
        if genes is None:
            genes = g
        assert (g == genes).all(), s
        lab = obs_col(f, "target_gene")
        names, code = np.unique(lab, return_inverse=True)
        G = len(genes)
        acc = np.zeros(len(names) * G)
        X = f["X"]
        ip = X["indptr"][:]
        n = len(ip) - 1
        for a in range(0, n, CHUNK):
            b = min(n, a + CHUNK)
            lo, hi = ip[a], ip[b]
            data = X["data"][lo:hi].astype(np.float64)
            idx = X["indices"][lo:hi].astype(np.int64)
            rows = np.repeat(np.arange(a, b), np.diff(ip[a:b + 1]))
            acc += np.bincount(code[rows] * G + idx, weights=data, minlength=len(names) * G)
        acc = acc.reshape(len(names), G)
        nc = np.bincount(code, minlength=len(names))
        for j, p in enumerate(names):
            if p in sums:
                sums[p] += acc[j]
                cells[p] += int(nc[j])
            else:
                sums[p] = acc[j]
                cells[p] = int(nc[j])
        print(f"{s}: {n} cells, {len(sums)} labels so far", flush=True)

ctrl = sums.pop("non-targeting") / cells.pop("non-targeting")
perts = np.array(sorted(sums))
mean = np.stack([sums[p] / cells[p] for p in perts])
logfc = np.log2((mean + 0.1) / (ctrl + 0.1)).astype(np.float32)
np.savez(Path("data/proc/bulk_profiles_h1.npz"), perts=perts, genes=genes, logfc=logfc,
         n_cells=np.array([cells[p] for p in perts]), ctrl_mean=ctrl.astype(np.float32))
print(f"wrote {len(perts)} perturbations x {len(genes)} genes")
