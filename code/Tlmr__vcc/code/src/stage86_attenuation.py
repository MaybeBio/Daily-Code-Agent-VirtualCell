"""How much does a borrowed effect shrink in a new cell line?  (Part 20)

For each held-out line with a measured truth (H1, Jurkat, HepG2) and the pool
that was built WITHOUT it (the pipeline's prediction object), fit per target
    truth_p = s_p * pool_p      (over the shared genes, target gene excluded)
s_p is the mse-optimal scalar; its distribution is the attenuation the fixed
--bulk-scale stands in for.  Also leave-one-screen-out among the raw screens:
pred = mean of the other screens' uncentred profiles.

    python -m src.stage86_attenuation
"""
import numpy as np
from src.stage57_h1_bench import pool

SCREENS = "gwps,hct116,hek293t,hepg2,jurkat,rpe1,cd4,h1,hipsci,kolf_hipsci".split(",")


def align(Pp, Gp, Lp, Pt, Gt, Lt, min_genes=2000):
    gi = {g: i for i, g in enumerate(Gp)}
    cols = np.array([gi.get(g, -1) for g in Gt]); m = cols >= 0
    pi = {p: i for i, p in enumerate(Pp)}
    rows = []
    for j, p in enumerate(Pt):
        if p not in pi:
            continue
        x = Lp[pi[p], cols[m]]; y = Lt[j, m]
        ok = np.isfinite(x) & np.isfinite(y) & (Gt[m] != p)
        if ok.sum() < min_genes:
            continue
        rows.append((p, x[ok], y[ok]))
    return rows


def summarise(tag, rows):
    if not rows:
        print(f"{tag}: no shared targets"); return
    s = np.array([float(x @ y / max(x @ x, 1e-12)) for _, x, y in rows])
    cos = np.array([float(x @ y / max(np.linalg.norm(x) * np.linalg.norm(y), 1e-12)) for _, x, y in rows])
    X = np.concatenate([x for _, x, _ in rows]); Y = np.concatenate([y for _, _, y in rows])
    stacked = float(X @ Y / (X @ X))
    # strength-weighted: strong targets dominate the pseudobulk mse
    w = np.array([float(x @ x) for _, x, _ in rows]); sw = float((s * w).sum() / w.sum())
    q = np.percentile(s, [25, 50, 75])
    print(f"{tag:34s} n={len(rows):4d}  slope median {q[1]:.2f} [IQR {q[0]:.2f}..{q[2]:.2f}]  "
          f"stacked {stacked:.2f}  strength-wtd {sw:.2f}  cos median {np.median(cos):.2f}")
    return s


if __name__ == "__main__":
    print("== pipeline pools against the held-out line's measured truth")
    for line, pl in (("h1", "e7kpo1c2"), ("jurkat", "e10Jpo1c2"), ("hepg2", "e10Hpo1c2")):
        Pp, Gp, Lp = pool(pl); Pt, Gt, Lt = pool(line)
        summarise(f"{pl} -> {line}", align(Pp, Gp, Lp, Pt, Gt, Lt))
    print("== leave-one-screen-out, mean of the other raw screens")
    data = {s: pool(s) for s in SCREENS}
    for t in SCREENS:
        Pt, Gt, Lt = data[t]
        gi = {g: i for i, g in enumerate(Gt)}
        num = {}; den = {}
        for s in SCREENS:
            if s == t:
                continue
            Ps, Gs, Ls = data[s]
            cols = np.array([gi.get(g, -1) for g in Gs]); m = cols >= 0
            for i, p in enumerate(Ps):
                v = Ls[i, m]; ok = np.isfinite(v)
                a = num.setdefault(p, np.zeros(len(Gt))); b = den.setdefault(p, np.zeros(len(Gt)))
                a[cols[m][ok]] += v[ok]; b[cols[m][ok]] += 1
        Pp = np.array([p for p in num if (den[p] >= 2).sum() >= 2000])
        if len(Pp) == 0:
            print(f"{t}: nothing shared"); continue
        Lp = np.array([np.where(den[p] >= 2, num[p] / np.maximum(den[p], 1), np.nan) for p in Pp])
        summarise(f"mean(others) -> {t}", align(Pp, Gt, Lp, Pt, Gt, Lt))
