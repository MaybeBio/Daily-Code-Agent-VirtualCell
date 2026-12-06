"""Pool from the KOLF2.1J genome-scale CRISPRi Perturb-seq atlas (Mali lab, Nat Biotechnol 2026).

11,739 targets in one iPSC line, >2.5M cells (~200 per target), 10x 3' HT.
The raw h5ad sits behind a Jackson Labs permission, but the project's viewer
(github.com/y-doctor/KOLF2.1J_Perturbation_Cell_Atlas, docs/data/panel/all)
ships the per-perturbation matrix: 10,167 perturbations x 38,606 genes, NTC
z-scores stored as int8 / 25 (clipped at +-5.08). Z-scores are not log fold
changes; `--unit` sets how they are brought to log2:

  z      keep z (the ensemble's :s suffix can then equalise the screen norm)
  hipsci per gene, multiply by sd(HipSci iPSC log2FC) / sd(z) over the targets
         both screens carry -- a same-cell-type calibration of each gene's scale

Genes whose z is 0 for every target (not expressed) are dropped. A target is
kept unless its own gene is measured and its z is above --kd (default -0.1; the values are per-cell z averaged over
cells, so a strong knockdown reads about -1 to -2).

    python -m src.stage64_kolf_pool [--unit z|hipsci] [--kd -1] [--out kolf]
"""
import json
import sys
import numpy as np
from pathlib import Path

arg = lambda k, d: sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d
unit, kd = arg("--unit", "z"), float(arg("--kd", "-0.1"))
out = arg("--out", "kolf" if unit == "z" else f"kolf_{unit}")
RAW = Path("data/raw/kolf")
m = json.load(open(RAW / "meta.json"))
P, G = np.array(m["perts"], dtype=str), np.array(m["genes"], dtype=str)
Z = np.concatenate([np.fromfile(RAW / f"chunk_{i}.bin", dtype=np.int8) for i in range(m["n_chunks"])])
Z = Z.reshape(m["n_perts"], m["n_genes"])
live = (Z != 0).mean(0) > 0.05
_, first = np.unique(G, return_index=True)      # duplicate symbols: keep the first
live &= np.isin(np.arange(len(G)), first)
Z, G = Z[:, live].astype(np.float32) * m["scale"], G[live]
gi = {g: i for i, g in enumerate(G)}
own = np.array([Z[i, gi[p]] if p in gi else np.nan for i, p in enumerate(P)])
keep = ~(np.isfinite(own) & (own > kd))
P, Z = P[keep], Z[keep]
if unit == "hipsci":
    h = np.load("data/proc/bulk_profiles_hipsci.npz", allow_pickle=True)
    hp = {p: i for i, p in enumerate(h["perts"].astype(str))}
    hg = {g: i for i, g in enumerate(h["genes"].astype(str))}
    both = [i for i, p in enumerate(P) if p in hp]
    H = h["logfc"][[hp[P[i]] for i in both]]
    Zb = Z[both]
    fac = np.full(len(G), np.nan)
    for j, g in enumerate(G):
        if g in hg:
            a, b = H[:, hg[g]], Zb[:, j]
            ok = np.isfinite(a)
            if ok.sum() > 50 and b[ok].std() > 0:
                fac[j] = a[ok].std() / b[ok].std()
    # genes HipSci does not measure take the median factor
    fac = np.where(np.isfinite(fac), fac, np.nanmedian(fac))
    Z = Z * fac[None, :]
    print(f"  per-gene factor median {np.nanmedian(fac):.4f}, IQR "
          f"{np.nanpercentile(fac, 25):.4f}-{np.nanpercentile(fac, 75):.4f}, from {len(both)} shared targets")
np.savez(Path("data/proc") / f"bulk_profiles_{out}.npz", perts=P, genes=G, logfc=Z.astype(np.float32))
t = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
print(f"{out}: {keep.sum()}/{len(keep)} targets kept (own gene measured {np.isfinite(own).sum()}, "
      f"median own z {np.nanmedian(own):.2f}) x {len(G)} genes; covers {len(t & set(P))}/300 challenge targets")
