"""Signed topology propagation — the SPIA / ROntoTools idea.

Four forms of the gene-set idea have been scored and lost here: curated sets as
a linear basis, module consensus smoothing, a rank-100 SVD of the response
matrix, and covariation across CCLE lines. Every one of them treats a set as an
unordered bag and reconstructs a profile from a low-dimensional summary, which
is what destroys the gene-specific signal.

What none of them used is **direction and sign**. OmniPath ships 86,189
directed interactions annotated as stimulation or inhibition, which is exactly
what SPIA and ROntoTools propagate over. Knock a gene down and the genes it
stimulates should fall while the genes it inhibits should rise, with the effect
damped at each further step.

    influence = sum_k alpha^k (A_signed^T)^k e_g

Scored as a profile pool, through the standard protocol, like every other
candidate.
"""
import argparse
import glob
import pickle

import numpy as np
import pandas as pd
import scipy.sparse as sp
from pathlib import Path

PROC = Path("data/proc")


def load_network() -> pd.DataFrame:
    best = None
    for f in glob.glob("/home/redman/.cache/omnipathdb/*.pickle"):
        try:
            d = pickle.load(open(f, "rb"))
        except Exception:
            continue
        if isinstance(d, pd.DataFrame) and {"source_genesymbol", "target_genesymbol",
                                            "is_stimulation"} <= set(d.columns):
            if best is None or len(d) > len(best):
                best = d
    return best


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--alpha", type=float, default=0.5, help="damping per step")
    ap.add_argument("--steps", type=int, default=3)
    ap.add_argument("--out", default="topology")
    a = ap.parse_args()

    net = load_network()
    net = net[net.is_directed.astype(bool)]
    sgn = net.is_stimulation.astype(int) - net.is_inhibition.astype(int)
    net = net.assign(sign=sgn)
    net = net[net["sign"] != 0]
    print(f"OmniPath: {len(net)} directed, signed interactions")

    ref = np.load(PROC / "bulk_profiles_gwps.npz", allow_pickle=True)
    genes = ref["genes"].astype(str)
    gi = {g: i for i, g in enumerate(genes)}
    src = net.source_genesymbol.astype(str).map(gi)
    dst = net.target_genesymbol.astype(str).map(gi)
    ok = src.notna() & dst.notna()
    print(f"  {int(ok.sum())} of them connect two genes in the readout")
    A = sp.csr_matrix((net["sign"].to_numpy()[ok.to_numpy()],
                       (src[ok].astype(int), dst[ok].astype(int))),
                      shape=(len(genes), len(genes)), dtype=np.float32)
    # column-normalise so a hub does not dominate purely by degree
    deg = np.asarray(np.abs(A).sum(0)).ravel()
    A = A @ sp.diags(1.0 / np.maximum(deg, 1.0))

    perts = ref["perts"].astype(str)
    have = [p for p in perts if p in gi]
    out = np.zeros((len(have), len(genes)), np.float32)
    for i, p in enumerate(have):
        v = np.zeros(len(genes), np.float32)
        v[gi[p]] = -1.0                      # the knockdown itself
        acc = v.copy()
        cur = v
        for _ in range(a.steps):
            cur = (cur @ A) * a.alpha
            acc = acc + cur
        out[i] = acc
    nz = (out != 0).sum(1)
    print(f"  {len(have)} targets reachable; genes moved per target: "
          f"median {int(np.median(nz))}, max {int(nz.max())}")
    np.savez(PROC / f"bulk_profiles_{a.out}.npz", perts=np.array(have), genes=genes, logfc=out)
    print(f"  wrote bulk_profiles_{a.out}.npz")


if __name__ == "__main__":
    main()
