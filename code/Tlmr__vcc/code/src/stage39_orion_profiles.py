"""Turn the Orion sums into a log2FC pool in the project's usual format, and
answer the one question that decides whether this was worth 49 GB: does a
consensus over independent genome-wide screens transfer better than the single
K562 measurement we have been shipping?
"""
import sys
import numpy as np
import polars as pl
from pathlib import Path

PROC = Path("data/proc")
LINE = sys.argv[1] if len(sys.argv) > 1 else "HCT116"
CONTROL = "Non-Targeting"
EPS = 0.1

z = np.load(PROC / f"orion_{LINE}_sums.npz", allow_pickle=True)
targets = z["targets"].astype(str)
S = z["sums"].astype(np.float64)
ncells = z["ncells"]
genes = z["genes"].astype(str)
print(f"{LINE}: {len(targets)} targets, {int(ncells.sum()):,} cells, {len(genes)} genes")

ci = int(np.where(targets == CONTROL)[0][0])
tot = S.sum(1, keepdims=True)
cp = S * (1e4 / np.maximum(tot, 1))

# Each target is compared against the non-targeting cells of the SAME batches it
# came from, weighted by how many of its cells each batch contributed. Against
# the pooled control the screen's own self-knockdown reads -0.43 instead of the
# -1.4 a 75%-efficient CRISPRi should give; the difference is batch structure.
ctrl_b = z["ctrl"].astype(np.float64)
ctrl_cp = ctrl_b * (1e4 / np.maximum(ctrl_b.sum(1, keepdims=True), 1))
tb = z["tb"].astype(np.float64)
w = tb / np.maximum(tb.sum(1, keepdims=True), 1)
matched = w @ ctrl_cp                                  # one matched control per target
print(f"  batches: {ctrl_cp.shape[0]}, control cells {int(z['ctrl_n'].sum()):,}; "
      f"targets spread over {np.median((tb > 0).sum(1)):.0f} batches (median)")

keep = (ncells >= 20) & (np.arange(len(targets)) != ci)
lfc = np.log2((cp[keep] + EPS) / (matched[keep] + EPS)).astype(np.float32)
perts = targets[keep]
print(f"  control: {int(ncells[ci]):,} cells; {keep.sum()} targets with >=20 cells")
print(f"  cells per target: median {int(np.median(ncells[keep]))}, q10 {int(np.quantile(ncells[keep],.1))}")
gi = {g: i for i, g in enumerate(genes)}
self_ = np.array([lfc[i, gi[p]] for i, p in enumerate(perts) if p in gi])
print(f"  log2FC RMS {np.sqrt((lfc**2).mean()):.4f}; self-knockdown median "
      f"{np.median(self_):+.3f}, below -0.5 in {np.mean(self_ < -0.5):.1%} of targets")
out = PROC / f"bulk_profiles_{LINE.lower()}.npz"
np.savez(out, perts=perts, genes=genes, logfc=lfc)
print("wrote", out)

t = pl.read_csv("data/raw/pert_counts.csv")["target_gene"].unique().to_list()
g = np.load(PROC / "bulk_profiles_gwps.npz", allow_pickle=True)
cov = set(g["perts"].astype(str))
have = set(perts)
unc = [x for x in t if x not in cov]
print(f"\nchallenge coverage: {sum(x in have for x in t)}/{len(t)} targets in {LINE}")
print(f"  of the {len(unc)} the K562 screen never perturbed: {sum(x in have for x in unc)} covered here")
print(f"  union of K562 and {LINE}: {sum(x in have or x in cov for x in t)}/{len(t)}")
