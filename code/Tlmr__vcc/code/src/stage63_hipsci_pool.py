"""Pool from the HipSci genome-scale CRISPRi Perturb-seq (Feng et al., Cell Genomics 2026).

34 human iPSC lines from 26 donors, 7,226 targets (6,673 with profiles), ~25
cells per target, 6,472 expressed genes; figshare 10.6084/m9.figshare.26819743,
GenomeWideScreen_LFC_byGene.tsv.gz (lines pooled). The LFC is natural log
(their scripts label it so); it is converted to log2 like our other pools.
A target is kept unless its own gene is measured and not knocked down
(own-gene lfc > --kd, default -0.2 in log2), the analogue of CD4's
`ontarget_significant`.

    python -m src.stage63_hipsci_pool [--kd -0.2] [--out hipsci]
"""
import sys
import numpy as np
import pandas as pd
from pathlib import Path

kd = float(sys.argv[sys.argv.index("--kd") + 1]) if "--kd" in sys.argv else -0.2
out = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else "hipsci"
src = Path("data/raw/hipsci/gw_lfc_bygene.parquet")
if not src.exists():
    pd.read_csv("data/raw/hipsci/GenomeWideScreen_LFC_byGene.tsv.gz", sep="\t",
                usecols=["Target", "Expressed_Gene_Symbol", "lfc"]).to_parquet(src)
df = pd.read_parquet(src)
df = df.groupby(["Target", "Expressed_Gene_Symbol"], as_index=False)["lfc"].mean()
W = df.pivot(index="Target", columns="Expressed_Gene_Symbol", values="lfc") / np.log(2)
P, G = W.index.to_numpy(str), W.columns.to_numpy(str)
L = W.to_numpy(np.float32)
gi = {g: i for i, g in enumerate(G)}
own = np.array([L[i, gi[p]] if p in gi else np.nan for i, p in enumerate(P)])
keep = ~(np.isfinite(own) & (own > kd))
np.savez(Path("data/proc") / f"bulk_profiles_{out}.npz", perts=P[keep], genes=G, logfc=L[keep])
t = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
print(f"{out}: {keep.sum()}/{len(P)} targets kept (own-gene measured {np.isfinite(own).sum()}, "
      f"median own lfc {np.nanmedian(own):.2f}) x {len(G)} genes; "
      f"covers {len(t & set(P[keep]))}/300 challenge targets")
