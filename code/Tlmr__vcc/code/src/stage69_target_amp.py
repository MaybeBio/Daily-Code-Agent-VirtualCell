"""Per-target amplitude for the pseudobulk: scale each target by its expected transfer.

The pseudobulk carries the agreement-shrunk ensemble at one global scale (x0.30
on the board). pds is cosine and blind to a per-target factor; the mse member
is not. It is a ratio of sums over targets of ||pred - truth||^2, so the best
amplitude for target p is <pred_p, truth_p> / ||pred_p||^2, and that differs
by target: a target whose screens agree carries a shared response that will
also appear in the challenge line, one whose screens disagree carries mostly
line-specific noise.

With m[p, g] the screen mean over n[p, g] screens and s2_g the pooled
across-screen variance (stage65), m^2 - s2/n is an unbiased estimate of the
shared signal mu^2, so for the shrunk entry f*m (f the stage65 factor)

    alpha_p = sum_g f (m^2 - s2/n) / sum_g (f m)^2

is the expected best amplitude up to the cross-line factor every target
shares. The output is the shrunk profile times (alpha_p / median alpha)^gamma,
clipped to [0, CLIP]. Target's own gene left out of both sums.

    python -m src.stage69_target_amp build OUT SPEC K GAMMA [--match-norm BASE] [--clip 3]

Only the challenge targets and the H1/Jurkat/HepG2 truths' targets are built;
--match-norm BASE rescales to BASE's median norm over the challenge targets, so
the board's --bulk-scale keeps its meaning (gamma 0 reproduces BASE there).
    python -m src.stage69_target_amp bench TRUTH BASE ARM ...

`bench` prints the mse proxy on pseudobulk profiles against a held-out
screen: 1 - (sum <x,y>)^2 / (sum ||x||^2 sum ||y||^2), i.e. the panel
ratio at the best single global scale (which the board's --bulk-scale sets),
on the truth's targets, panel genes excluded, and pds for reference.
"""
import sys
import numpy as np
from pathlib import Path
from src.stage57_h1_bench import pool, pds

PROC = Path("data/proc")


def moments(spec, keep=None):
    parts = [pool(t) for t in spec.split("+")]
    perts = sorted(set().union(*[set(p[0]) for p in parts]))
    if keep is not None:
        perts = [p for p in perts if p in keep]
    genes = sorted(set().union(*[set(p[1]) for p in parts]))
    pi = {p: i for i, p in enumerate(perts)}
    gi = {g: i for i, g in enumerate(genes)}
    num = np.zeros((len(perts), len(genes)), np.float32)
    sq = np.zeros_like(num)
    den = np.zeros(num.shape, np.uint8)
    for P, G, L in parts:
        rows = [i for i, p in enumerate(P) if p in pi]
        r = np.array([pi[P[i]] for i in rows])
        c = np.array([gi[g] for g in G])
        Lr = L[rows]
        ok = np.isfinite(Lr)
        V = np.where(ok, Lr, 0).astype(np.float32)
        num[np.ix_(r, c)] += V
        sq[np.ix_(r, c)] += V * V
        den[np.ix_(r, c)] += ok.astype(np.uint8)
    n = den.astype(np.float32)
    with np.errstate(invalid="ignore", divide="ignore"):
        m = num / n
        within = (sq - n * m * m) / (n - 1)
    within[den < 2] = np.nan
    return np.array(perts), np.array(genes), m, n, within


def all_s2(spec):
    """Pooled per-gene across-screen variance over every target (as stage65)."""
    acc, cnt, genes = None, None, None
    P_all = sorted(set().union(*[set(pool(t)[0]) for t in spec.split("+")]))
    for lo in range(0, len(P_all), 3000):
        P, G, m, n, w = moments(spec, set(P_all[lo:lo + 3000]))
        if acc is None:
            genes, acc, cnt = G, np.zeros(len(G)), np.zeros(len(G))
        acc += np.nansum(w, 0)
        cnt += np.isfinite(w).sum(0)
    s2 = acc / np.maximum(cnt, 1)
    s2 = np.where(cnt > 0, s2, np.median(s2[cnt > 0]))
    return genes, s2


def build(out, spec, k, gamma, match_ref=None, clip=3.0):
    G0, s2 = all_s2(spec)
    keep = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
    for t in ("h1", "jurkat", "hepg2"):
        keep |= set(pool(t)[0])
    P, G, m, n, _ = moments(spec, keep)
    assert (G == G0).all()
    gi = {g: i for i, g in enumerate(G)}
    se2 = k * s2[None, :] / np.maximum(n, 1)
    f = m * m / (m * m + se2 + 1e-12)
    L = np.nan_to_num(m * f)
    shared = np.where(n >= 2, m * m - s2[None, :] / np.maximum(n, 1), 0)
    num = np.nansum(np.nan_to_num(f) * np.nan_to_num(shared), 1)
    own = np.array([gi.get(p, -1) for p in P])
    rows = np.flatnonzero(own >= 0)
    num[rows] -= (np.nan_to_num(f) * np.nan_to_num(shared))[rows, own[rows]]
    L_own = L[rows, own[rows]].copy()
    L[rows, own[rows]] = 0
    den = (L * L).sum(1)
    L[rows, own[rows]] = L_own
    alpha = np.where(den > 0, num / np.maximum(den, 1e-12), 0)
    t = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
    ch = np.array([p in t for p in P])
    med = np.median(alpha[ch]) if ch.any() else np.median(alpha)
    a = np.clip(alpha / med, 0, clip) ** gamma
    L *= a[:, None]
    note = ""
    if match_ref:
        r = np.load(PROC / f"bulk_profiles_{match_ref}.npz", allow_pickle=True, mmap_mode="r")
        rp = {p: i for i, p in enumerate(r["perts"].astype(str))}
        both = [i for i, p in enumerate(P) if p in rp and ch[i]]
        n_ens = np.median(np.linalg.norm(L[both], axis=1))
        n_ref = np.median(np.linalg.norm(np.nan_to_num(np.asarray(r["logfc"][sorted(rp[P[i]] for i in both)])), axis=1))
        L *= n_ref / n_ens
        note = f", rescaled x{n_ref / n_ens:.3f} to {match_ref}"
    np.savez(PROC / f"bulk_profiles_{out}.npz", perts=P, genes=G, logfc=L.astype(np.float32),
             alpha=alpha.astype(np.float32))
    q = np.percentile(alpha[ch] / med, [5, 25, 50, 75, 95])
    print(f"{out}: k={k:g} gamma={gamma:g}{note}; challenge alpha/median quantiles "
          + " ".join(f"{x:.2f}" for x in q) + f"; zero-or-negative {np.mean(alpha[ch] <= 0):.1%}")


def load_arm(arm):
    """NAME, or NAME@GAMMA: a stage69 build (saved at gamma 0) with its alpha applied."""
    if "@" not in arm:
        return pool(arm)
    name, g = arm.split("@")
    d = np.load(PROC / f"bulk_profiles_{name}.npz", allow_pickle=True)
    P, alpha = d["perts"].astype(str), d["alpha"]
    t = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
    ch = np.array([p in t for p in P])
    a = np.clip(alpha / np.median(alpha[ch]), 0, 3) ** float(g)
    return P, d["genes"].astype(str), d["logfc"] * a[:, None]


def bench(truth, arms, targets=None):
    tP, tG, tL = pool(truth)
    d = np.load(PROC / f"bulk_profiles_{truth}.npz", allow_pickle=True)
    expressed = d["ctrl_mean"] >= 0.5 if "ctrl_mean" in d.files else np.ones(len(tG), bool)
    panel = set(tP)
    ti = {p: i for i, p in enumerate(tP)}
    tgi = {g: i for i, g in enumerate(tG)}
    first = None
    for arm in arms:
        P, G, L = load_arm(arm)
        pi = {p: i for i, p in enumerate(P)}
        common = [p for p in tP if p in pi and (targets is None or p in targets)]
        genes = [g for g in G if g in tgi and g not in panel and expressed[tgi[g]]]
        gpos = {g: i for i, g in enumerate(G)}
        X = np.nan_to_num(L[[pi[p] for p in common]][:, [gpos[g] for g in genes]])
        Y = np.nan_to_num(tL[[ti[p] for p in common]][:, [tgi[g] for g in genes]])
        xy, xx, yy = (X * Y).sum(1), (X * X).sum(1), (Y * Y).sum(1)
        ratio = 1 - xy.sum() ** 2 / (xx.sum() * yy.sum())
        c = xy.sum() / xx.sum()
        v = pds(X, Y).mean()
        rng = np.random.default_rng(0)
        boot = []
        for _ in range(500):
            i = rng.integers(0, len(common), len(common))
            boot.append(1 - xy[i].sum() ** 2 / (xx[i].sum() * yy[i].sum()))
        boot = np.array(boot)
        if first is None:
            first, fb, dl = ratio, boot, ""
        else:
            db = boot - fb
            dl = f"  Δ {ratio - first:+.4f} [{np.percentile(db, 2.5):+.4f}, {np.percentile(db, 97.5):+.4f}]"
        print(f"  {truth:7s} {arm:18s} n {len(common):4d} genes {len(genes):5d}  mse-ratio {ratio:.4f} "
              f"(best scale {c:.3f})  pds {v:.4f}{dl}")


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    opt = {sys.argv[i]: sys.argv[i + 1] for i in range(len(sys.argv) - 1) if sys.argv[i].startswith("--")}
    if a[0] == "build":
        build(a[1], a[2], float(a[3]), float(a[4]), opt.get("--match-norm"), float(opt.get("--clip", 3)))
    else:
        tg = None
        if "--challenge" in opt or "--challenge" in sys.argv:
            tg = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
        bench(a[1], a[2:], tg)
