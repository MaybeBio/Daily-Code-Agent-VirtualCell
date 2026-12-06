"""STRING functional partners as 'mates': borrow measured profiles of a target's partners.

Stage 66 found complex mates (CORUM) the only prior that does not lose, at
46-60 % coverage. STRING v12 covers nearly every gene and splits its evidence
into channels, so this asks which kind of partnership predicts a shared
knockdown response, and whether the wider coverage turns the tie into a gain.

For target p, prior = sum_q w_pq * unit(L_q) over its top-N partners q that the
ensemble measures (p excluded), w = the channel score; blended as in stage 66.

    python -m src.stage67_string_mates [h1 jurkat hepg2]
    python -m src.stage67_string_mates --build OUT BASE LAM
"""
import sys
import gzip
import numpy as np
import pandas as pd
from pathlib import Path
from src.stage57_h1_bench import pool
from src.stage66_prior_knowledge import TRUTHS, unit, score

PROC = Path("data/proc")
RAW = Path("data/raw/string")
LAMS = [0.1, 0.25, 0.5, 1.0]
ARMS = [  # (name, channel, min score, top N)
    ("combined≥900 top10", "combined_score", 900, 10),
    ("combined≥700 top20", "combined_score", 700, 20),
    ("experiments≥400", "experimental", 400, 10),
    ("database≥400", "database", 400, 10),
    ("coexpression≥400", "coexpression", 400, 10),
    ("textmining≥700", "textmining", 700, 10),
]


def load_string():
    info = pd.read_csv(RAW / "info.txt.gz", sep="\t", usecols=[0, 1])
    name = dict(zip(info.iloc[:, 0], info.iloc[:, 1]))
    e = pd.read_csv(RAW / "links.txt.gz", sep=" ")
    e["a"] = e.protein1.map(name)
    e["b"] = e.protein2.map(name)
    return e.drop(columns=["protein1", "protein2"])


def run(truth, base, top, links, rng=np.random.default_rng(0)):
    tP, tG, tL = pool(truth)
    bP, bG, bL = pool(base)
    d = np.load(PROC / f"bulk_profiles_{truth}.npz", allow_pickle=True)
    expressed = d["ctrl_mean"] >= 0.5 if "ctrl_mean" in d.files else np.ones(len(tG), bool)
    bpi = {p: i for i, p in enumerate(bP)}
    ti = {p: i for i, p in enumerate(tP)}
    targets = [p for p in tP if p in bpi]
    if top:
        nrm = np.nanmean(tL[[ti[p] for p in targets]] ** 2, 1)
        targets = [targets[i] for i in np.argsort(-nrm)[:top]]
    panel = set(tP)
    tgi = {g: i for i, g in enumerate(tG)}
    bgi = {g: i for i, g in enumerate(bG)}
    genes = [g for g in bG if g in tgi and g not in panel and expressed[tgi[g]]]
    gcol = np.array([bgi[g] for g in genes])
    Y = np.nan_to_num(tL[[ti[p] for p in targets]][:, [tgi[g] for g in genes]])
    rows = np.array([bpi[p] for p in targets])
    L = np.nan_to_num(bL[rows][:, gcol])
    base_v, base_r = score(L, Y)
    print(f"\n== truth {truth} vs {base}: {len(targets)} targets, {len(genes)} genes;"
          f" base pds {base_v.mean():.4f}  r {base_r:+.4f}")
    tset = set(targets)
    sub = links[links.a.isin(tset) & links.b.isin(bpi)]
    Fcache = {}

    def F(q):
        if q not in Fcache:
            Fcache[q] = unit(np.nan_to_num(bL[bpi[q]][gcol])[None])[0]
        return Fcache[q]

    for name, ch, lo, n in ARMS:
        s = sub[sub[ch] >= lo]
        prior = L.copy()
        has = np.zeros(len(targets), bool)
        grp = {k: v for k, v in s.groupby("a")}
        for i, p in enumerate(targets):
            if p not in grp:
                continue
            g = grp[p].nlargest(n, ch)
            prior[i] = sum(w * F(q) for q, w in zip(g.b, g[ch]))
            has[i] = True
        alone, _ = score(prior, Y)
        prior = unit(prior) * np.linalg.norm(L, axis=1, keepdims=True)
        out = []
        for lam in LAMS:
            v, r = score((1 - lam) * L + lam * prior, Y)
            dv = v - base_v
            b = [dv[rng.integers(0, len(dv), len(dv))].mean() for _ in range(1000)]
            out.append(f"λ{lam:g} {dv.mean():+.4f} [{np.percentile(b, 2.5):+.3f},{np.percentile(b, 97.5):+.3f}] r{r - base_r:+.3f}")
        print(f"  {name:20s} covers {has.sum():4d}/{len(targets)} alone {alone[has].mean():.3f}"
              f" (own {base_v[has].mean():.3f})  " + "  ".join(out))


def main():
    if sys.argv[1:2] == ["--build"]:
        return build(sys.argv[2], sys.argv[3], float(sys.argv[4]))
    links = load_string()
    print(f"STRING: {len(links)} directed links")
    for truth, base, top in [t for t in TRUTHS if len(sys.argv) < 2 or t[0] in sys.argv[1:]]:
        run(truth, base, top, links)


def build(out, base, lam, ch="combined_score", lo=900, n=10):
    """Write bulk_profiles_OUT.npz: BASE blended with its STRING-mates prior for every target."""
    import scipy.sparse as sp
    links = load_string()
    P, G, L = pool(base)
    L = np.nan_to_num(L).astype(np.float32)
    pi = {p: i for i, p in enumerate(P)}
    s = links[(links[ch] >= lo) & links.a.isin(pi) & links.b.isin(pi)]
    s = s.sort_values(ch, ascending=False).groupby("a").head(n)
    W = sp.csr_matrix((s[ch].to_numpy(np.float32), (s.a.map(pi), s.b.map(pi))), shape=(len(P),) * 2)
    nrm = np.linalg.norm(L, axis=1, keepdims=True)
    prior = np.asarray(W @ (L / np.maximum(nrm, 1e-12)))
    has = np.asarray(W.sum(1)).ravel() > 0
    prior = prior / np.maximum(np.linalg.norm(prior, axis=1, keepdims=True), 1e-12) * nrm
    prior[~has] = L[~has]
    X = ((1 - lam) * L + lam * prior).astype(np.float32)
    X *= np.median(nrm) / np.median(np.linalg.norm(X, axis=1))   # keep the base's median norm
    np.savez(PROC / f"bulk_profiles_{out}.npz", perts=P, genes=G, logfc=X)
    print(f"{out}: {base} + STRING {ch}>={lo} top{n} mates, lam {lam}; {has.sum()}/{len(P)} targets have mates")


if __name__ == "__main__":
    main()
