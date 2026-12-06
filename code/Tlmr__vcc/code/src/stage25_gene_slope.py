"""Per-gene transfer slopes from K562 to another line.

The lookup transfers a K562 profile unchanged. Genes do not transfer equally:
some responses reproduce in a new line, some are K562-specific. For gene g,
fit the scalar that best maps the K562 log2FC to the other line's, over the
perturbations both screens share:

    b_g = sum_p x_pg y_pg / (sum_p x_pg^2 + lam)

with a ridge term that pulls a gene with little K562 signal to zero. `lam` is
set as a multiple of the mean sum of squares, so one number covers all genes.

Fitted on a line OTHER than the one being predicted, this is a generic
cross-line correction that the challenge's unseen contexts can also use;
fitted on the predicted line itself (with the evaluated perturbations held
out) it is the upper bound that correction can reach.
"""
import sys
import numpy as np
from pathlib import Path

PROC = Path("data/proc")


def fit(src: str, lam_mult: float = 1.0, exclude: set[str] | None = None):
    g = np.load(PROC / "bulk_profiles_gwps.npz", allow_pickle=True)
    t = np.load(PROC / f"bulk_profiles_{src}.npz", allow_pickle=True)
    gp = {p: i for i, p in enumerate(g["perts"].astype(str))}
    tp = {p: i for i, p in enumerate(t["perts"].astype(str))}
    shared = sorted(set(gp) & set(tp) - (exclude or set()))
    gg = {x: i for i, x in enumerate(g["genes"].astype(str))}
    tg = {x: i for i, x in enumerate(t["genes"].astype(str))}
    genes = sorted(set(gg) & set(tg))
    gi = np.array([gg[x] for x in genes])
    ti = np.array([tg[x] for x in genes])
    X = g["logfc"][[gp[p] for p in shared]][:, gi].astype(np.float64)
    Y = t["logfc"][[tp[p] for p in shared]][:, ti].astype(np.float64)
    num = (X * Y).sum(0)
    den = (X * X).sum(0)
    lam = lam_mult * den.mean()
    b = num / (den + lam)
    print(f"[{src}] {len(shared)} shared perturbations, {len(genes)} shared genes, "
          f"lam {lam:.1f}; slope median {np.median(b):.3f}, "
          f"q10 {np.quantile(b, .1):.3f}, q90 {np.quantile(b, .9):.3f}, "
          f"negative {np.mean(b < 0):.1%}")
    # how much of the other line's variance a slope-corrected transfer explains,
    # against the raw transfer, on the fitting data itself
    for name, P in (("raw", X), ("slope", X * b[None, :])):
        ss = 1 - ((Y - P) ** 2).sum() / (Y ** 2).sum()
        print(f"    {name:6s} R2 on the fit set: {ss:+.4f}")
    return np.array(genes), b


if __name__ == "__main__":
    src = sys.argv[1] if len(sys.argv) > 1 else "hepg2"
    lam = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
    genes, b = fit(src, lam)
    out = PROC / f"gene_slope_{src}_lam{lam:g}.npz"
    np.savez(out, genes=genes, slope=b)
    print("wrote", out)
