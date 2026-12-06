"""Centred multi-screen ensemble, shrunk entry-wise by cross-screen agreement.

The stage58 ensemble is an equal-weight gene-wise mean over screens. Where the
screens disagree on a gene the mean is mostly noise, and every entry still
enters the emitted profile at full weight. This keeps the mean and shrinks
each entry m[p, g] by

    f = m^2 / (m^2 + k * s2_g / n[p, g])

with s2_g the across-screen variance of gene g pooled over every target the
ensemble carries (an estimate of each screen's noise on that gene), n[p, g] the
number of screens measuring the entry, and k the strength. The result is
rescaled, one global factor, to REF's median per-target norm like stage58's
--match-norm, so the change is a reallocation between entries, not a scale.

    python -m src.stage65_agree_shrink OUT SPEC K [--match-norm REF] [--kd-thr T]

SPEC is a stage57 combo (equal weights only), e.g.
gwps:c+hct116:c+...+kolf_hipsci:c.
"""
import sys
import numpy as np
from pathlib import Path
from src.stage57_h1_bench import pool

PROC = Path("data/proc")


def kd_mask(P, G, L, thr):
    """Rows whose own target gene is measured and knocked down less than thr (log fold
    change above thr) carry no working perturbation: blank them so they drop out."""
    gi = {g: i for i, g in enumerate(G)}
    L = L.copy()
    n = 0
    for i, p in enumerate(P):
        j = gi.get(p)
        if j is not None and np.isfinite(L[i, j]) and L[i, j] > thr:
            L[i] = np.nan
            n += 1
    return L, n


def proj_out(L, k):
    """Remove each screen's top-k response axes (COMPASS-style: the screen's shared
    template, decomposed per screen before averaging) from every row."""
    X = np.where(np.isfinite(L), L, 0).astype(np.float32)
    from sklearn.utils.extmath import randomized_svd
    _, _, Vt = randomized_svd(X, k, n_iter=4, random_state=0)
    Y = X - (X @ Vt.T) @ Vt
    return np.where(np.isfinite(L), Y, np.nan)


def moments(spec, kd_thr=None, pk=0):
    """Mean, count and pooled per-gene across-screen variance of an equal-weight combo."""
    parts = [pool(t) for t in spec.split("+")]
    if pk:
        parts = [(P, G, proj_out(L, pk)) for P, G, L in parts]
    if kd_thr is not None:
        masked = []
        for t, (P, G, L) in zip(spec.split("+"), parts):
            L2, n = kd_mask(P, G, L, kd_thr)
            masked.append((P, G, L2))
            print(f"  {t}: {n} rows with own-gene lfc > {kd_thr:g} blanked")
        parts = masked
    perts = sorted(set().union(*[set(p[0]) for p in parts]))
    genes = sorted(set().union(*[set(p[1]) for p in parts]))
    pi = {p: i for i, p in enumerate(perts)}
    gi = {g: i for i, g in enumerate(genes)}
    num = np.zeros((len(perts), len(genes)), np.float32)
    sq = np.zeros_like(num)
    den = np.zeros(num.shape, np.uint8)
    for P, G, L in parts:
        r = np.array([pi[p] for p in P])
        c = np.array([gi[g] for g in G])
        ok = np.isfinite(L)
        V = np.where(ok, L, 0).astype(np.float32)
        num[np.ix_(r, c)] += V
        sq[np.ix_(r, c)] += V * V
        den[np.ix_(r, c)] += ok.astype(np.uint8)
    n = den.astype(np.float32)
    with np.errstate(invalid="ignore", divide="ignore"):
        m = num / n
        within = (sq - n * m * m) / (n - 1)            # unbiased across-screen variance
    within[den < 2] = np.nan
    s2 = np.nanmean(within, 0)
    s2 = np.where(np.isfinite(s2), s2, np.nanmedian(s2))
    m[den == 0] = np.nan
    return np.array(perts), np.array(genes), m, n, s2


def shrink(m, n, s2, k):
    se2 = k * s2[None, :] / np.maximum(n, 1)
    return m * (m * m / (m * m + se2 + 1e-12))


if __name__ == "__main__":
    out, spec, k = sys.argv[1], sys.argv[2], float(sys.argv[3])
    kd = float(sys.argv[sys.argv.index("--kd-thr") + 1]) if "--kd-thr" in sys.argv else None
    pk = int(sys.argv[sys.argv.index("--proj-out") + 1]) if "--proj-out" in sys.argv else 0
    P, G, m, n, s2 = moments(spec, kd, pk)
    L = np.nan_to_num(shrink(m, n, s2, k))
    del m, n
    note = ""
    if "--match-norm" in sys.argv:
        ref = sys.argv[sys.argv.index("--match-norm") + 1]
        r = np.load(PROC / f"bulk_profiles_{ref}.npz", allow_pickle=True)
        rp = {p: i for i, p in enumerate(r["perts"].astype(str))}
        both = [i for i, p in enumerate(P) if p in rp]
        n_ens = np.median(np.linalg.norm(L[both], axis=1))
        n_ref = np.median(np.linalg.norm(np.nan_to_num(r["logfc"][[rp[P[i]] for i in both]]), axis=1))
        L *= n_ref / n_ens
        note = f", rescaled x{n_ref / n_ens:.3f} to {ref}'s median norm"
    np.savez(PROC / f"bulk_profiles_{out}.npz", perts=P, genes=G, logfc=L.astype(np.float32))
    t = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
    print(f"{out}: k={k:g}, {len(P)} perturbations x {len(G)} genes{note}; "
          f"covers {len(t & set(P))}/300 challenge targets; median s2 {np.median(s2):.4f}")
