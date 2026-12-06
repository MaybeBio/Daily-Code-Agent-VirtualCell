"""CRISPRi cis-spreading: the target's genomic neighbours are knocked down too.

dCas9-KRAB silences a window around the guide, so a gene whose TSS lies within a
few kb of the target's TSS (typically a bidirectional-promoter partner) loses
expression along with the target. Measured on the working knockdowns
(self logFC < -0.5) of three screens, logFC of genes by |TSS distance|:

    |TSS distance|   Jurkat   HepG2   K562 gwps   other chromosomes
    < 1 kb           -1.06    -0.60     -0.60         ~0
    1-5 kb           -0.64    -0.39     -0.36
    5-20 kb          -0.15    -0.12     -0.12

It is mechanical rather than biological, so it transfers across lines, and the
neighbour is never itself a panel target (0 of 75), so pds keeps the coordinate.
74 of the 300 challenge targets have a panel gene within 5 kb (54 within 1 kb).
The K562 lookup already carries it (r 0.66 against Jurkat at those genes) but at
half the amplitude (-0.53 against -1.00).

    python -m src.stage55_cis SRC FACTOR [MAXDIST] [FLOOR]

multiplies the pool's value at every neighbour within MAXDIST (default 5000) by
FACTOR, and, when FLOOR is given (e.g. -0.5), also lowers any neighbour whose
value is above FLOOR*w(d) to it, w = 1 below 1 kb and 0.6 from 1 to 5 kb
(FLOOR "none" skips this). BG (default 1) scales every other gene except the
target's own, so BG 0 leaves a cis-only profile and BG < 1 shrinks the trans
part toward the control while the neighbours keep their amplitude.
Writes bulk_profiles_<SRC>_cis<FACTOR>[f<FLOOR>].npz, a drop-in pool for --profiles.
"""
import sys
import numpy as np
import pandas as pd
from pathlib import Path

PROC = Path("data/proc")
SRC = sys.argv[1]
FACTOR = float(sys.argv[2])
MAXD = float(sys.argv[3]) if len(sys.argv) > 3 else 5000.0
FLOOR = float(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4] != "none" else None
BG = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
tag = f"{SRC}_cis{FACTOR:g}" + (f"f{FLOOR:g}" if FLOOR is not None else "") + \
      (f"bg{BG:g}" if BG != 1.0 else "")

ann = pd.read_csv("data/raw/annotation/genes_grch38.tsv", sep="\t").drop_duplicates("gene")
ann["tss"] = np.where(ann.strand == "+", ann.start, ann.end)
A = ann.set_index("gene")

d = np.load(PROC / f"bulk_profiles_{SRC}.npz", allow_pickle=True)
out = {k: d[k] for k in d.files}
P, G = d["perts"].astype(str), d["genes"].astype(str)
L = d["logfc"].copy()
gchr = pd.Series(G).map(A.chrom).values
gtss = pd.Series(G).map(A.tss).values.astype(float)

n_t = n_g = 0
for i, p in enumerate(P):
    if p not in A.index:
        continue
    dist = np.abs(gtss - A.tss[p])
    m = (gchr == A.chrom[p]) & (dist < MAXD) & (G != p)
    if BG != 1.0:
        keep = m | (G == p)
        L[i, ~keep] *= BG
    if not m.any():
        continue
    n_t += 1
    n_g += int(m.sum())
    v = L[i, m] * FACTOR
    if FLOOR is not None:
        w = np.where(dist[m] < 1000, 1.0, 0.6)
        v = np.minimum(v, FLOOR * w)
    L[i, m] = v
out["logfc"] = L
np.savez(PROC / f"bulk_profiles_{tag}.npz", **out)
print(f"{tag}: {n_t} perturbations, {n_g} neighbour entries rescaled")
