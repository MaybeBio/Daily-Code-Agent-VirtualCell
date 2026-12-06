"""Classical / SOTA GRN inference on the SAME cells and pool as the model benchmark.

Methods (all operate on the expression matrix only — no foundation model):
  * GENIE3      — per-target ExtraTrees regression on TF expression; importances are edge weights.
                  The canonical tree-based GRN method (Huynh-Thu 2010), DREAM5 winner.
  * GRNBoost2   — the same recipe with gradient boosting instead of ExtraTrees (Moerman 2019), the
                  scalable successor used in SCENIC.
  * partial correlation — PPCOR-style; correlation between TF and target with all other TFs
                  partialled out, via the precision matrix.
  * Pearson correlation — plain co-expression, the reference point everything else must beat.

TWO SCORES ARE REPORTED, and the difference between them is the whole point:
  * RAW AUROC — what the GRN literature quotes. Comparable to published GENIE3/GRNBoost2 numbers.
  * 2-D MATCHED EXCESS — our strict benchmark, where negatives are matched on co-expression AND
    abundance. Co-expression-driven methods are expected to collapse toward 0.5 here BY CONSTRUCTION;
    that is not a bug, it is the question — does the method know anything beyond co-expression?
"""
import os, sys, json, argparse, time
from collections import defaultdict
import numpy as np, h5py
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED, matched_pairs  # noqa: E402
from score_2d import auroc, score, build_sets, layer_excess  # noqa: E402


def load_expr(h5ad, rows, genes_wanted):
    """(cells x genes_wanted) log1p-CPM from raw counts — standard preprocessing for GRN inference."""
    with h5py.File(h5ad, "r") as f:
        var = [x.decode() if isinstance(x, bytes) else str(x) for x in f["var"]["index"][:]]
        gidx = {g: j for j, g in enumerate(var)}
        cols = np.array([gidx[g] for g in genes_wanted])
        X = f["X"]; indptr = X["indptr"][:]
        out = np.zeros((len(rows), len(var)), np.float32)
        for i, r in enumerate(rows):
            a, b = int(indptr[r]), int(indptr[r + 1])
            out[i, X["indices"][a:b]] = X["data"][a:b]
    tot = out.sum(1, keepdims=True); tot[tot == 0] = 1
    return np.log1p(out / tot * 1e4)[:, cols]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--h5ad", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--methods", default="pearson,pcor,genie3,grnboost2")
    ap.add_argument("--trees", type=int, default=30)
    ap.add_argument("--max-targets", type=int, default=0, help="0 = all")
    ap.add_argument("--jobs", type=int, default=-1)
    args = ap.parse_args()

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    rows = d["cells"]
    T, P = len(tfs), len(pool)
    allg = pool + [t for t in tfs if t not in set(pool)]
    E = load_expr(args.h5ad, rows, allg)
    gi = {g: i for i, g in enumerate(allg)}
    Xtf = E[:, [gi[t] for t in tfs]]                      # (n_cells, T)
    Xtg = E[:, [gi[g] for g in pool]]                     # (n_cells, P)
    print(f"[cls] expr {E.shape} | {T} TFs x {P} targets | {len(rows)} cells", flush=True)

    want = [m.strip() for m in args.methods.split(",")]
    S = {}

    if "pearson" in want:
        A = (Xtf - Xtf.mean(0)) / (Xtf.std(0) + 1e-8)
        B = (Xtg - Xtg.mean(0)) / (Xtg.std(0) + 1e-8)
        S["pearson"] = np.abs(A.T @ B / len(A))
        print("[cls] pearson done", flush=True)

    if "pcor" in want:
        # PPCOR-style: partial correlation among the TFs+targets via the precision matrix.
        Z = np.concatenate([Xtf, Xtg], 1)
        Z = (Z - Z.mean(0)) / (Z.std(0) + 1e-8)
        C = np.corrcoef(Z, rowvar=False)
        C[np.isnan(C)] = 0.0
        Pm = np.linalg.pinv(C + 1e-3 * np.eye(C.shape[0]))
        dg = np.sqrt(np.abs(np.diag(Pm)))
        PC = -Pm / (dg[:, None] * dg[None, :] + 1e-12)
        S["pcor"] = np.abs(PC[:T, T:])
        print("[cls] partial correlation done", flush=True)

    ntg = P if not args.max_targets else min(P, args.max_targets)
    if "genie3" in want or "grnboost2" in want:
        from sklearn.ensemble import ExtraTreesRegressor
        from joblib import Parallel, delayed
        import xgboost as xgb
        tf_index = {t: i for i, t in enumerate(tfs)}

        # PARALLELISE ACROSS TARGETS, single-threaded trees. The obvious n_jobs=-1 inside each fit
        # spawns a worker pool PER TARGET — 11,741 pool spin-ups whose overhead swamps the actual
        # tree building (measured: <1 core busy on a 10-core box, 0.77 s/target). One pool over
        # targets instead keeps every core saturated.
        def one_target(j, meth):
            y = Xtg[:, j]
            if y.std() < 1e-8:
                return j, None, None
            self_i = tf_index.get(pool[j])
            keep = np.ones(T, bool)
            if self_i is not None:
                keep[self_i] = False
            Xin = Xtf[:, keep]
            if meth == "genie3":
                r = ExtraTreesRegressor(n_estimators=args.trees, max_features="sqrt",
                                        n_jobs=1, random_state=SEED).fit(Xin, y)
            else:
                r = xgb.XGBRegressor(n_estimators=args.trees, max_depth=3, learning_rate=0.1,
                                     subsample=0.9, colsample_bytree=0.1, n_jobs=1,
                                     verbosity=0, random_state=SEED).fit(Xin, y)
            return j, keep, r.feature_importances_

        for meth in [m for m in ("genie3", "grnboost2") if m in want]:
            M = np.zeros((T, P), np.float32)
            t0 = time.time()
            CH = 500
            for c0 in range(0, ntg, CH):
                res = Parallel(n_jobs=args.jobs, backend="loky", batch_size=8)(
                    delayed(one_target)(j, meth) for j in range(c0, min(c0 + CH, ntg)))
                for j, keep, imp in res:
                    if imp is not None:
                        M[keep, j] = imp
                el = time.time() - t0; done = min(c0 + CH, ntg)
                print(f"  {meth}: {done}/{ntg}  ({el:.0f}s, eta {el/done*(ntg-done)/60:.0f}m)", flush=True)
            S[meth] = M
            np.savez_compressed(args.out + f".{meth}.npz", mat=M)
            print(f"[cls] {meth} done in {(time.time()-t0)/60:.1f}m", flush=True)

    np.savez_compressed(args.out, **S)
    print(f"[cls] wrote {args.out}: {list(S)}", flush=True)


if __name__ == "__main__":
    main()
