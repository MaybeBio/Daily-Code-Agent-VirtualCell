"""Re-add each target's share of the line's shared response, carried into the target line.

Pilot (K562 / Jurkat / HepG2 essential screens, 1,595 shared targets, leave-one-
line-out, scorer-style pds on uncentred profiles):

  * the donors' mean response points 0.72-0.80 (cosine) along the target line's
    own mean response; mapped through the target's control covariance,
    T = C_X^1/2 (C_D + lam m I)^-1/2, it points 0.88-0.92 along it;
  * adding each target's loading on that axis back to the centred ensemble,
    beta_p * T mu_D, lifts the stacked cosine to the truth by 12-35 % and the
    per-target r by 0.03-0.08, at a pds cost of 0.01-0.03.

This builds that profile from a stage65/58 pool (centred screens) for a harness
or challenge context:

  mu_s      screen s's mean response over all its targets (uncentred profiles)
  b_sp      <z_sp, mu_s> / |mu_s|^2: target p's loading on its screen's shared axis
  beta_p    mean of b_sp over the screens that measured p (1 where none did)
  c         mean of mu_s over screens; c_X = T c on the genes the covariances
            share (rest of c unchanged), rescaled to |c| on those genes
  out_p     base_p + gamma * beta_p * c_X     (or c, with --no-map)

    python -m src.stage82_template_pool OUT BASE TARGET LAM GAMMAS SCREENS DONORS

writes OUT_g{gamma}_{map|nomap}_{beta|flat} for every gamma in the comma list.

SCREENS: comma list of bulk_profiles names (uncentred), e.g. gwps,hct116,...
DONORS:  comma list of control sources for C_D (stage81 names), e.g. k562,hepg2,h1
"""
import sys
import numpy as np
from pathlib import Path
from src.stage57_h1_bench import pool
from src.stage81_cov_map import controls, lognorm, cov, mpow

PROC = Path("data/proc")


def shared_axis(screens, genes):
    gi = {g: i for i, g in enumerate(genes)}
    num = np.zeros(len(genes)); den = np.zeros(len(genes))
    loads = {}
    for s in screens:
        P, G, L = pool(s)
        mu = np.nanmean(L, 0)
        ok = np.isfinite(mu)
        idx = np.array([gi.get(g, -1) for g in G]); m = ok & (idx >= 0)
        num[idx[m]] += mu[m]; den[idx[m]] += 1
        mu0 = np.where(ok, mu, 0)
        b = np.nan_to_num(L) @ mu0 / max(float(mu0 @ mu0), 1e-12)
        for p, v in zip(P, b):
            loads.setdefault(p, []).append(v)
    c = np.where(den > 0, num / np.maximum(den, 1), 0)
    return c, {p: float(np.mean(v)) for p, v in loads.items()}


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out, base, target, lam = args[0], args[1], args[2], float(args[3])
    gammas = [float(x) for x in args[4].split(",")]
    screens, donors = args[5].split(","), args[6].split(",")
    d = np.load(PROC / f"bulk_profiles_{base}.npz", allow_pickle=True)
    P, G = d["perts"].astype(str), d["genes"].astype(str)
    keep = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
    keep |= set(np.loadtxt("data/raw/final/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
    for t in ("h1", "jurkat", "hepg2"):
        keep |= set(np.load(PROC / f"bulk_profiles_{t}.npz", allow_pickle=True)["perts"].astype(str))
    rows = np.array([i for i, p in enumerate(P) if p in keep])
    L = np.nan_to_num(d["logfc"][rows]).astype(np.float64)
    c, loads = shared_axis(screens, G)
    beta_t = np.array([loads.get(p, 1.0) for p in P[rows]])
    cX = c.copy()
    note = "unmapped"
    if True:
        tsym, tX, tlib = controls(target)
        dsets = [controls(x) for x in donors]
        tmean = dict(zip(tsym, np.asarray(tX.mean(0)).ravel()))
        common = set(G) & set(tsym)
        for s, _, _ in dsets:
            common &= set(s)
        genes = sorted(g for g in common if tmean[g] >= 0.2)
        Ct = cov(lognorm(tsym, tX, tlib, genes))
        Cd = np.mean([cov(lognorm(s, X, lib, genes)) for s, X, lib in dsets], 0)
        m = np.trace(Cd) / len(genes)
        T = mpow(Ct, 0.5, 0) @ mpow(Cd, -0.5, lam * m)
        gi = {g: i for i, g in enumerate(G)}
        gc = np.array([gi[g] for g in genes])
        v = T @ c[gc]
        cX[gc] = v * np.linalg.norm(c[gc]) / max(np.linalg.norm(v), 1e-12)
        note = f"mapped into {target} on {len(genes)} genes (cos to unmapped {np.dot(v, c[gc]) / np.linalg.norm(v) / np.linalg.norm(c[gc]):.3f})"
    for gamma in gammas:
        for mp, axis in (("map", cX), ("nomap", c)):
            for bn, beta in (("beta", beta_t), ("flat", np.ones(len(rows)))):
                if bn == "flat" and mp == "nomap":
                    continue
                name = f"{out}_g{gamma:g}_{mp}_{bn}"
                np.savez(PROC / f"bulk_profiles_{name}.npz", perts=P[rows], genes=G,
                         logfc=(L + gamma * np.outer(beta, axis)).astype(np.float32))
                print(f"{name}: {base} + {gamma:g} x {bn} x shared axis ({mp}) of {len(screens)} screens")
    print(f"{note}; beta quantiles {np.percentile(beta_t, [5, 25, 50, 75, 95]).round(2).tolist()}")
