"""Cell-level bootstrap confidence intervals for tier-1 steering results.

For each direction, at the alpha selected on the other held-out donor (two-fold, as in 08_report.py),
resample source cells and target cells with replacement (B draws, shared across directions so that
differences are paired) and recompute
    E = clip(1 - ED(steered, target) / ED(source, target), 0, 1)
    S = rescaled class-balanced nuisance-label preservation
    composite = hmean(E, S, V) with V held fixed at its point estimate when the run has a decoder readout,
                hmean(E, S) otherwise.
SAE rows average the 5 seeds within each bootstrap draw. Reported: mean, 95 % percentile interval, and the
paired difference to diff-of-means with its interval ("separated" = interval excludes 0).
Uncertainty covered: sampling of cells within the two held-out donors. NOT covered: donor-to-donor
variation (only two held-out donors) or dictionary-fit variation for PCA / ICA / diff-of-means.
"""
import argparse
import json
import os
import pickle

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from scsteer.metrics import EmbeddingReference

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--layers", type=int, nargs="+", required=True)
p.add_argument("--level", default="token")
p.add_argument("--tag", default="")
p.add_argument("--tier", type=int, default=1)
p.add_argument("--nuisance", default="cell_type")
p.add_argument("--B", type=int, default=300)
p.add_argument("--max_n", type=int, default=1000)
p.add_argument("--cluster", default=None, help="obs column (e.g. donor): resample whole clusters instead of cells")
p.add_argument("--root", default="results")
a = p.parse_args()


def label(name):
    if ":" not in name:
        return name
    d, k = name.split(":", 1)
    return "random" if d.startswith("random") else f"{d.split('_s')[0]}:{k}"


def hmean(*xs):
    xs = np.stack(xs)
    out = np.zeros(xs.shape[1])
    ok = (xs > 0).all(0)
    out[ok] = len(xs) / (1.0 / xs[:, ok]).sum(0)
    return out


rng = np.random.default_rng(0)
meta = pd.read_parquet(f"{a.root}/acts/{a.run}/meta.parquet")
tr = (meta["split"] == "train").values
nuis = meta[a.nuisance].astype(str).values
rows = []
for L in a.layers:
    sdir = f"{a.root}/steer/{a.run}/L{L}_{a.level}{a.tag}"
    R = np.load(f"{sdir}/steer_tier{a.tier}.npz", allow_pickle=True)
    info = json.load(open(f"{sdir}/directions_tier{a.tier}.json"))
    names = [d["name"] for d in info]
    pca = pickle.load(open(f"{sdir}/pca.pkl", "rb"))
    sd = np.sqrt(pca.explained_variance_).astype(np.float32)
    Ztr = pca.transform(np.load(f"{a.root}/acts/{a.run}/final_emb.npy")[tr]).astype(np.float32) * sd
    ref = EmbeddingReference(Ztr, meta["y"].values[tr], {a.nuisance: nuis[tr]}, n_pc=None)
    clf = ref.nuis[a.nuisance]
    ncls = len(clf.classes_)
    alphas = list(R["alphas"])
    df = pd.read_parquet(f"{a.root}/eval/{a.run}/L{L}_{a.level}{a.tag}_tier{a.tier}_all.parquet").reset_index(drop=True)
    has_v = df["V"].notna().any() and not df.get("composite_def", pd.Series(["hmean(E,S,V)"])).iloc[0].startswith("hmean(E,S)")
    for sel, rep in (("val", "test"), ("test", "val")):
        s = df[df["split"] == sel]
        best = s.loc[s.groupby("name")["composite"].idxmax()].set_index("name")["alpha"]
        vrep = df[df["split"] == rep].set_index(["name", "alpha"])["V"]
        Zb, Zt = R[f"Z_{rep}_src"] * sd, R[f"Z_{rep}_tgt"] * sd
        ns, nt = len(Zb), len(Zt)
        ks = rng.choice(ns, min(a.max_n, ns), replace=False)
        kt = rng.choice(nt, min(a.max_n, nt), replace=False)
        Zb, Zt = Zb[ks], Zt[kt]
        ns, nt = len(Zb), len(Zt)
        if a.cluster:  # cluster bootstrap: resample donors (with replacement), keep all of their cells
            cs = meta[a.cluster].astype(str).values[R[f"rows_{rep}_src"]][ks]
            ct = meta[a.cluster].astype(str).values[R[f"rows_{rep}_tgt"]][kt]
            us, ut = np.unique(cs), np.unique(ct)
            gs = {u: np.where(cs == u)[0] for u in us}
            gt = {u: np.where(ct == u)[0] for u in ut}
            bs = [np.concatenate([gs[u] for u in rng.choice(us, len(us))]) for _ in range(a.B)]
            bt = [np.concatenate([gt[u] for u in rng.choice(ut, len(ut))]) for _ in range(a.B)]
            print(f"  cluster bootstrap over {len(us)} source / {len(ut)} target {a.cluster}s", flush=True)
        else:
            bs = rng.integers(0, ns, (a.B, ns))
            bt = rng.integers(0, nt, (a.B, nt))
        Dtt, Dbt, Dbb = cdist(Zt, Zt), cdist(Zb, Zt), cdist(Zb, Zb)
        tt = np.array([Dtt[np.ix_(j, j)].mean() for j in bt])
        ed0 = np.array([2 * Dbt[np.ix_(i, j)].mean() - Dbb[np.ix_(i, i)].mean() for i, j in zip(bs, bt)]) - tt
        pr = clf.predict(Zb)
        for i, name in enumerate(names):
            al = float(best[name])
            Zs = R[f"Zs_{rep}_src"][i, alphas.index(al)][ks].astype(np.float32) * sd
            Dst, Dss = cdist(Zs, Zt), cdist(Zs, Zs)
            ed1 = np.array([2 * Dst[np.ix_(ii, j)].mean() - Dss[np.ix_(ii, ii)].mean() for ii, j in zip(bs, bt)]) - tt
            E = np.clip(1 - ed1 / ed0, 0, 1)
            keep = (clf.predict(Zs) == pr)
            S = np.zeros(a.B)
            for b, ii in enumerate(bs):
                S[b] = np.mean([keep[ii][pr[ii] == c].mean() for c in clf.classes_ if (pr[ii] == c).any()])
            S = np.clip((S - 1 / ncls) / (1 - 1 / ncls), 0, 1)
            if has_v:
                V = np.full(a.B, float(np.clip(vrep.get((name, al), 0.0), 0, 1)))
                C = hmean(E, S, V)
            else:
                C = hmean(E, S)
            for b in range(a.B):
                rows.append((L, rep, name, label(name), b, E[b], S[b], C[b]))
        print(f"layer {L} fold reporting on {rep}: done ({ns} src, {nt} tgt)", flush=True)

d = pd.DataFrame(rows, columns=["layer", "rep", "name", "method", "b", "E", "S", "composite"])
# average seeds / random draws within (layer, fold, draw), then average the two folds within draw
m = d.groupby(["layer", "rep", "method", "b"])[["E", "S", "composite"]].mean().groupby(["layer", "method", "b"]).mean()
out = []
for (L, mth), g in m.groupby(level=[0, 1]):
    r = dict(layer=L, method=mth)
    has_dm = (L, "diffmeans") in m.index.droplevel(2)  # tier 3 has no diff-of-means row: differences are then NaN
    base = m.loc[(L, "diffmeans")] if has_dm else None
    for k in ("E", "S", "composite"):
        v = g[k].values
        dv = v - base[k].values if has_dm else np.full(len(v), np.nan)
        r.update({k: v.mean(), f"{k}_lo": np.percentile(v, 2.5), f"{k}_hi": np.percentile(v, 97.5),
                  f"d{k}_vs_diffmeans": dv.mean(), f"d{k}_lo": np.percentile(dv, 2.5), f"d{k}_hi": np.percentile(dv, 97.5)})
    r["separated_from_diffmeans"] = bool(r["dcomposite_lo"] > 0 or r["dcomposite_hi"] < 0) if mth != "diffmeans" else False
    out.append(r)
out = pd.DataFrame(out)
os.makedirs(f"{a.root}/report", exist_ok=True)
stem = f"{a.root}/report/{a.run}{a.tag}_tier{a.tier}_bootstrap" + (f"_by{a.cluster}" if a.cluster else "")
out.to_csv(f"{stem}.csv", index=False)
pd.set_option("display.width", 250)
print(out[["layer", "method", "composite", "composite_lo", "composite_hi", "dcomposite_vs_diffmeans", "dcomposite_lo",
           "dcomposite_hi", "separated_from_diffmeans", "E", "E_lo", "E_hi", "S", "S_lo", "S_hi"]].round(3).to_string(index=False))
print("DONE", flush=True)
