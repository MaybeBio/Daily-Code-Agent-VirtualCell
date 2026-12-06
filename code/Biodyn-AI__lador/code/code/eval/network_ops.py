"""SET operations on networks: take a curated network and EXTEND / PRUNE it with model evidence.

`combine_perturb.py` fitted a weighted sum of scores. That cannot express the operation that actually
matters here, because the curated network and the model have completely different SHAPES:

  * DoRothEA A commits to a FEW genes per TF and is good on them (1.33x at matched-K) but has nothing
    to say beyond them (0.96-1.10x when forced to fill K=20/100).
  * the model ranks EVERY gene but is mediocre at the very top (1.10-1.63x).

A linear score combiner has to choose one weighting for all slots. A CASCADE does not: spend the
first slots on the database's own edges, then fill the remaining budget from the model. If the
database's core really is more precise than the model's head, the cascade beats both, and no weighted
sum can reach it.

Operations tested at a fixed budget of K nominated genes per TF, so every strategy is judged on the
same number of predictions:

  db-only            the database's edges (fewer than K when it runs out — its real coverage)
  model-only         the model's top K
  CASCADE db->model  database edges first, model fills the rest        <- the user's "enrich" idea
  CASCADE model->db  model's top K, then database edges the model missed replace its worst picks
  PRUNE              database edges the model ALSO ranks highly, then model backfills
  INTERSECT-first    (db AND model-top-K) first, then remaining db, then model

Metric is fold enrichment of the K picks against the top decile of |dE| — same scale as everything
else, so these are directly comparable to the components.
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import adjacency, load_mat, zrows, fit_weights  # noqa: E402
from perturb_residual import load_replogle  # noqa: E402
from db_perturb import load_omnipath  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replogle", required=True); ap.add_argument("--line", required=True)
    ap.add_argument("--prep", required=True); ap.add_argument("--dorothea-lv", required=True)
    ap.add_argument("--levels", default="A")
    ap.add_argument("--model", required=True, help="label=key=path")
    ap.add_argument("--ks", default="20,50,100"); ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    f = os.path.join(args.replogle, "rpe1_normalized_bulk_01.h5ad" if args.line == "rpe1"
                     else "K562_gwps_normalized_bulk_01.h5ad")
    X, genes, pert = load_replogle(f)
    by = defaultdict(list)
    for i, p in enumerate(pert):
        by[p].append(i)
    names = sorted(by); ridx = {p: i for i, p in enumerate(names)}
    R = np.array([X[np.array(by[p])].mean(0) for p in names]); del X
    gpos = {g: j for j, g in enumerate(genes)}
    for i, p in enumerate(names):
        if p in gpos:
            R[i, gpos[p]] = np.nan
    TOP = np.zeros(R.shape, bool)
    for i in range(R.shape[0]):
        v = np.abs(R[i]); ok = np.isfinite(v)
        if ok.sum() > 200:
            TOP[i, np.flatnonzero(ok)] = v[ok] >= np.quantile(v[ok], 0.90)

    Ad, COEX, tfs, pool = adjacency(args.prep)
    ti = {t: i for i, t in enumerate(tfs)}
    shared = [g for g in pool if g in gpos]
    sidx = {g: k for k, g in enumerate(shared)}
    cm = np.array([pool.index(g) for g in shared]); cr = np.array([gpos[g] for g in shared])

    db = {}
    for lv in args.levels.split(","):
        for k, v in load_omnipath(args.dorothea_lv, level_filter=lv).items():
            db.setdefault(k, set()).update(v)

    lab, key, path = args.model.split("=", 2)
    M = load_mat(path, key)
    if M is not None and M.ndim == 3:
        w, _ = fit_weights(M, Ad, [r for r in range(Ad.shape[0])
                                   if 20 <= Ad[r].sum() <= Ad.shape[1] - 20], rng)
        S = np.tensordot(w, zrows(M, np.arange(M.shape[1])), axes=(0, 0))
    else:
        S = np.nan_to_num(M).astype(np.float32)
    del M
    # co-expression as the strong reference the cascade also has to beat
    CX = np.abs(COEX)

    SH = set(shared)
    tl = [p for p in names if p in ti and len(db.get(p, set()) & SH) >= 3]
    print(f"[data] {args.line}: {len(tl)} TFs with >=3 DB edges among {len(shared)} shared genes",
          flush=True)
    ncov = np.array([len(db[p] & SH) for p in tl])
    print(f"[cov ] DB edges per TF among shared genes: median {np.median(ncov):.0f} "
          f"mean {ncov.mean():.1f}", flush=True)

    def run(K, src):
        """src: the continuous score matrix used for ranking / backfill."""
        out = defaultdict(list)
        for p in tl:
            i = ridx[p]; g = ti[p]
            d = np.array(sorted(sidx[x] for x in (db[p] & SH)))
            order = np.argsort(-src[g, cm])
            mtop = order[:K]
            rest = [j for j in order if j not in set(d.tolist())]
            picks = {
                "db-only":            d[:K],
                "model-only":         mtop,
                "CASCADE db->model":  np.r_[d[:K], np.array(rest[:max(0, K - len(d))], int)],
                "CASCADE model->db":  np.r_[np.array([j for j in mtop if j in set(d.tolist())], int),
                                            d[:K], np.array(rest, int)][:K],
                "PRUNE (db AND model-top500) + backfill":
                    np.r_[np.array([j for j in d if j in set(order[:500].tolist())], int),
                          np.array(rest[:K], int)][:K],
                "INTERSECT-first":    np.r_[np.array([j for j in d if j in set(mtop.tolist())], int),
                                            d, np.array(rest, int)][:K],
            }
            for k, v in picks.items():
                v = np.unique(v)[:K] if len(v) else v
                if len(v):
                    out[k] += TOP[i, cr[v]].tolist()
        res = {}
        for k, v in out.items():
            h = np.array(v, float)
            bs = np.array([h[rng.integers(0, len(h), len(h))].mean() for _ in range(2000)])
            res[k] = (h.mean() / 0.10, np.percentile(bs, 2.5) / 0.10,
                      np.percentile(bs, 97.5) / 0.10, len(h))
        return res

    allout = {}
    for srcname, src in (("model=" + lab, S), ("model=co-expression", CX)):
        print(f"\n########## backfill source: {srcname} ##########")
        for K in [int(x) for x in args.ks.split(",")]:
            r = run(K, src)
            base = max(r["db-only"][0], r["model-only"][0])
            print(f"\n  K={K}")
            for k, (m, lo, hi, n) in sorted(r.items(), key=lambda x: -x[1][0]):
                flag = "  <-- BEATS BOTH PARTS" if lo > base else ""
                print(f"    {k:<42}{n:>8,}{m:>7.2f} [{lo:.2f},{hi:.2f}]{flag}")
            allout.setdefault(srcname, {})[str(K)] = {k: list(v) for k, v in r.items()}
    json.dump(allout, open(args.out, "w"), indent=1, default=float)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
