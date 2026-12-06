"""Build a consensus pool from several screens: the mean log2FC where more than
one screen measured a (target, gene), and the single measurement otherwise.
Motivated by rho -- the quantity that bounds `pds` -- being higher for the mean
of K562 and HCT116 (0.061) than for either alone (0.049, 0.031)."""
import sys
import numpy as np
from pathlib import Path

PROC = Path("data/proc")
pools = sys.argv[1].split(",") if len(sys.argv) > 1 else ["gwps", "hct116"]
out = sys.argv[2] if len(sys.argv) > 2 else "consensus"

loaded = []
genes, perts = set(), set()
for p in pools:
    z = np.load(PROC / f"bulk_profiles_{p}.npz", allow_pickle=True)
    g = z["genes"].astype(str)
    t = z["perts"].astype(str)
    loaded.append((p, {x: i for i, x in enumerate(t)}, g, z["logfc"]))
    genes |= set(g)
    perts |= set(t)
genes = sorted(genes)
perts = sorted(perts)
gi = {g: i for i, g in enumerate(genes)}
print(f"consensus of {pools}: {len(perts)} targets x {len(genes)} genes")

acc = np.zeros((len(perts), len(genes)), np.float32)
cnt = np.zeros((len(perts), len(genes)), np.uint8)
for p, ti, g, L in loaded:
    col = np.array([gi[x] for x in g])
    rows = [(i, ti[t]) for i, t in enumerate(perts) if t in ti]
    print(f"  folding {p}: {len(rows)} targets")
    for i, j in rows:
        acc[i, col] += L[j]
        cnt[i, col] += 1
acc /= np.maximum(cnt, 1)
both = float((cnt >= 2).mean())
np.savez(PROC / f"bulk_profiles_{out}.npz", perts=np.array(perts), genes=np.array(genes), logfc=acc)
print(f"  {both:.1%} of entries measured by more than one screen; wrote bulk_profiles_{out}.npz")
