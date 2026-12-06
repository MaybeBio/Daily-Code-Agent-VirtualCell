"""Is Orion's deficit a platform effect?

X-Atlas/Orion uses a fix-cryopreserve protocol with dual guides; the K562,
Jurkat and HepG2 screens all come from Replogle-style pipelines. If a screen
predicts another screen from its OWN platform far better than it predicts one
from the other platform, then Orion is not a weak donor -- it is a donor from a
different pipeline, and the challenge's 10x Flex data is a third pipeline that
privileges neither.

Everything is measured the same way: for each shared target, sign agreement on
the genes where the TRUTH pool's response is strongest.
"""
import sys
import numpy as np
from pathlib import Path

PROC = Path("data/proc")
TOPN = 200
pairs = [("gwps", "jurkat", "Replogle -> Replogle"),
         ("gwps", "hepg2", "Replogle -> Replogle"),
         ("hct116", "hek293t", "Orion -> Orion"),
         ("hek293t", "hct116", "Orion -> Orion"),
         ("gwps", "hct116", "Replogle -> Orion"),
         ("hct116", "jurkat", "Orion -> Replogle")]

cache = {}
def load(p):
    if p not in cache:
        z = np.load(PROC / f"bulk_profiles_{p}.npz", allow_pickle=True)
        cache[p] = ({x: i for i, x in enumerate(z["perts"].astype(str))},
                    {x: i for i, x in enumerate(z["genes"].astype(str))}, z["logfc"])
    return cache[p]

print(f"{'donor':10s}{'truth':10s}{'platforms':22s}{'targets':>9}{'sign acc':>10}")
for a, b, lab in pairs:
    ap, ag, AL = load(a)
    bp, bg, BL = load(b)
    shared_t = sorted(set(ap) & set(bp))
    shared_g = [g for g in ag if g in bg]
    ai = np.array([ag[g] for g in shared_g]); bi = np.array([bg[g] for g in shared_g])
    accs = []
    for t in shared_t:
        y = BL[bp[t]][bi].astype(np.float64)
        x = AL[ap[t]][ai].astype(np.float64)
        idx = np.argsort(-np.abs(y))[:TOPN]
        m = (x[idx] != 0) & (y[idx] != 0)
        if m.sum() >= 50:
            accs.append((np.sign(x[idx][m]) == np.sign(y[idx][m])).mean())
    if accs:
        print(f"{a:10s}{b:10s}{lab:22s}{len(accs):9d}{np.mean(accs):10.4f}")
