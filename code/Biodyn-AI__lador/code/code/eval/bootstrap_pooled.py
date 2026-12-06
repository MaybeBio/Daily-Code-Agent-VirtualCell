"""Cross-dataset pooled bootstrap: is model A better than B ACROSS tissues?

Single-dataset results answered "is A better on THIS tissue". That is the weaker question and it gave
a significant answer on aging and a non-significant one on gut. TFs are the replicates, so pooling
TF units across datasets both raises power (212 + 145 = 357 units) and asks the question we actually
care about: does the advantage hold across tissues?

Design points that keep it honest:
  * The bootstrap unit is (dataset, TF). Resampling those units propagates BOTH the within-tissue
    sampling noise and the between-tissue heterogeneity, which a fixed-effect average of the two
    point estimates would hide.
  * Probe/layer selection is GLOBAL and recomputed INSIDE each resample — one argmax over the pooled
    units, not one per dataset. Selecting per dataset would be two bites at the apple.
  * Each dataset keeps its own matched sets and its own null (built from its own cells), so the
    per-TF AUROCs are comparable units even though the pools differ.
"""
import os, sys, json, glob, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED, matched_pairs  # noqa: E402
from score_2d import auroc, score  # noqa: E402

NBOOT = 5000


def units_for(prep, mats):
    """per-(model,probe,layer) per-TF AUROCs for ONE dataset, on its own 2-D matched sets."""
    d = np.load(prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    tf2t = {tfs.index(k): v for k, v in json.loads(str(d["tf2t"])).items() if k in tfs}
    COEX, ABUND = d["coex"], d["abund"]
    T, P = len(tfs), len(pool)
    models = {os.path.basename(f)[:-4]: np.load(f) for f in sorted(glob.glob(os.path.join(mats, "*.npz")))}
    va = np.ones((T, P), bool)
    for z in models.values():
        va &= (z["cnt"] >= 3)
    sets = []
    for r in range(T):
        cols = set(tf2t.get(r, []))
        pos = [j for j in cols if va[r, j]]
        neg = [j for j in range(P) if j not in cols and va[r, j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        pr = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg, ABUND[pos], ABUND[neg])
        if len(pr) >= 3:
            sets.append((r, np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
    rng = np.random.default_rng(SEED)
    out = {}
    for lbl, z in models.items():
        for probe in ("attention", "ffn", "cosine"):
            if probe not in z:
                continue
            A = z[probe]; A = A[None] if A.ndim == 2 else A
            M = np.zeros((A.shape[0], len(sets)))
            for li in range(A.shape[0]):
                S = np.nan_to_num(A[li])
                for i, (r, pp, nn) in enumerate(sets):
                    M[li, i] = auroc(S[r, pp], S[r, nn])
            b = int(np.argmax(M.mean(1)))
            st = score(np.nan_to_num(A[b]), sets, rng)
            out[(lbl, probe)] = (M, st["null_mean"], st["null_sd"], A.shape[0])
    return out, len(sets)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", nargs="+", required=True, help="name=prep.npz=matsdir ...")
    ap.add_argument("--out", default="pooled.json")
    args = ap.parse_args()

    per_ds, sizes = {}, {}
    for spec in args.datasets:
        name, prep, mats = spec.split("=", 2)
        u, n = units_for(prep, mats)
        per_ds[name] = u; sizes[name] = n
        print(f"[pool] {name}: {n} TFs, {len(u)} (model,probe) combos", flush=True)

    names = list(per_ds)
    keys = set.intersection(*[set(per_ds[n].keys()) for n in names])
    models = sorted({k[0] for k in keys})
    print(f"[pool] shared combos: {sorted(keys)}", flush=True)

    # concatenate per-TF AUROCs across datasets, per (model, probe, layer)
    cat, nmax = {}, {}
    for k in keys:
        mats = [per_ds[n][k][0] for n in names]
        nl = mats[0].shape[0]
        cat[k] = np.concatenate(mats, axis=1)                    # (layers, total_units)
        # depth-fair null: average the per-dataset null moments, weighted by unit count
        w = np.array([sizes[n] for n in names], float); w /= w.sum()
        mu = sum(wi * per_ds[n][k][1] for wi, n in zip(w, names))
        sd = sum(wi * per_ds[n][k][2] for wi, n in zip(w, names))
        rng = np.random.default_rng(0)
        nmax[k] = float(np.mean(rng.normal(mu, sd, (20000, nl)).max(1)))
    N = cat[list(keys)[0]].shape[1]
    print(f"[pool] {N} pooled (dataset,TF) units\n", flush=True)

    brng = np.random.default_rng(SEED)
    idx = brng.integers(0, N, size=(NBOOT, N))
    boot = {m: np.zeros(NBOOT) for m in models}
    for b in range(NBOOT):
        ix = idx[b]
        for m in models:
            boot[m][b] = max(cat[k][:, ix].mean(1).max() - nmax[k] for k in keys if k[0] == m)

    out = {"n_units": int(N), "per_dataset_tfs": sizes, "per_model": {}, "pairwise": {}}
    print(f"{'model':<24}{'excess':>9}{'95% CI':>22}")
    for m in models:
        lo, hi = np.percentile(boot[m], [2.5, 97.5])
        out["per_model"][m] = dict(mean=float(boot[m].mean()), lo=float(lo), hi=float(hi))
        print(f"{m:<24}{boot[m].mean():>+9.4f}   [{lo:+.4f}, {hi:+.4f}]")
    print()
    for i, a in enumerate(models):
        for bl in models[i + 1:]:
            df = boot[a] - boot[bl]; lo, hi = np.percentile(df, [2.5, 97.5])
            sig = "SIGNIFICANT" if (lo > 0 or hi < 0) else "n.s."
            out["pairwise"][f"{a} vs {bl}"] = dict(delta=float(df.mean()), lo=float(lo), hi=float(hi),
                                                   p=float((df > 0).mean()))
            print(f"{a+' vs '+bl:<44}{df.mean():>+9.4f}   [{lo:+.4f}, {hi:+.4f}]  "
                  f"P={float((df>0).mean()):.3f}  {sig}")
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
