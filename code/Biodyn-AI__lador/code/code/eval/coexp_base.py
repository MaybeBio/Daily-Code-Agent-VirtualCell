"""Start from CO-EXPRESSION (the best single predictor) and try to improve it.

Addendum 11 always used the curated database as the base and extended it. That was the wrong way
round: co-expression is the strongest component (2.79x at K=20 on RPE1 vs DoRothEA A's 1.94x and our
model's 1.32x), so the question is whether anything can improve on IT.

The operation that has never been tested is a FILTER: let co-expression nominate a shortlist of M
candidates, then use the model (or the database) to pick the best K within it. That is a far easier
job than ranking all ~14,000 genes, and it is not expressible as a weighted score sum — the model
never gets to promote a gene co-expression did not shortlist, so its (bad) global ranking cannot hurt.

  coexp-only                    baseline: co-expression's top K
  coexp-M -> model              shortlist M by co-expression, take top K by MODEL
  coexp-M -> DB-then-model      shortlist M, put DB edges first, model orders the rest
  coexp-M ∩ model-M -> coexp    keep genes BOTH like, backfill by co-expression
  model-M -> coexp              the mirror: model shortlists, co-expression picks
  coexp + DB promoted           co-expression's top K with DB edges pulled to the front

A filter can only help if the model carries information co-expression lacks WITHIN co-expression's
own shortlist. If every variant lands at or below the baseline, the two are measuring one thing and
there is nothing left to combine — which is the standing hypothesis this is designed to break.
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
    ap.add_argument("--model", nargs="+", required=True, help="label=key=path")
    ap.add_argument("--k", type=int, default=20); ap.add_argument("--ms", default="50,100,200")
    ap.add_argument("--out", required=True)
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
    shared = [g for g in pool if g in gpos]; SH = set(shared)
    sidx = {g: k for k, g in enumerate(shared)}
    cm = np.array([pool.index(g) for g in shared]); cr = np.array([gpos[g] for g in shared])
    CX = np.abs(COEX)

    MODELS = {}
    for s in args.model:
        lab, key, path = s.split("=", 2)
        M = load_mat(path, key)
        if M is None:
            print(f"[skip] {lab}"); continue
        if M.ndim == 3:
            w, _ = fit_weights(M, Ad, [r for r in range(Ad.shape[0])
                                       if 20 <= Ad[r].sum() <= Ad.shape[1] - 20], rng)
            MODELS[lab] = np.tensordot(w, zrows(M, np.arange(M.shape[1])), axes=(0, 0))
        else:
            MODELS[lab] = np.nan_to_num(M).astype(np.float32)
        del M
        print(f"[load] {lab}", flush=True)

    db = load_omnipath(args.dorothea_lv, level_filter="A")
    tl = [p for p in names if p in ti]
    K = args.k
    print(f"[data] {args.line}: {len(tl)} perturbed TFs, {len(shared)} shared genes, K={K}",
          flush=True)

    def score(strategy):
        hits = []
        for p in tl:
            i = ridx[p]; g = ti[p]
            sel = strategy(g, p)
            if sel is None or len(sel) == 0:
                continue
            hits += TOP[i, cr[np.asarray(sel)[:K]]].tolist()
        h = np.array(hits, float)
        bs = np.array([h[rng.integers(0, len(h), len(h))].mean() for _ in range(2000)])
        return h.mean() / .10, np.percentile(bs, 2.5) / .10, np.percentile(bs, 97.5) / .10, len(h)

    cx_order = {}
    for p in tl:
        cx_order[p] = np.argsort(-CX[ti[p], cm])

    strategies = {"coexp-only (baseline)": lambda g, p: cx_order[p][:K]}
    for M in [int(x) for x in args.ms.split(",")]:
        for lab, S in MODELS.items():
            strategies[f"coexp-{M} -> {lab}"] = (
                lambda g, p, M=M, S=S: cx_order[p][:M][np.argsort(-S[g, cm[cx_order[p][:M]]])])
            strategies[f"coexp-{M} INT {lab}-{M} -> coexp"] = (
                lambda g, p, M=M, S=S: (lambda sh, mt: np.r_[
                    np.array([j for j in sh if j in set(mt.tolist())], int),
                    sh])(cx_order[p][:M], np.argsort(-S[g, cm])[:M]))
            strategies[f"{lab}-{M} -> coexp"] = (
                lambda g, p, M=M, S=S: (lambda mt: mt[np.argsort(-CX[g, cm[mt]])])(
                    np.argsort(-S[g, cm])[:M]))
        strategies[f"coexp-{M} -> DB-then-coexp"] = (
            lambda g, p, M=M: (lambda sh, d: np.r_[
                np.array([j for j in sh if j in d], int), sh])(
                    cx_order[p][:M], {sidx[x] for x in (db.get(p, set()) & SH)}))
    strategies["coexp + DB promoted"] = (
        lambda g, p: np.r_[np.array(sorted({sidx[x] for x in (db.get(p, set()) & SH)}), int),
                           cx_order[p]])

    res = {}
    for nm, fn in strategies.items():
        m, lo, hi, n = score(fn)
        res[nm] = [m, lo, hi, n]
    base = res["coexp-only (baseline)"][0]
    print(f"\n{'strategy':<40}{'pairs':>9}{'fold':>7}{'95% CI':>16}   vs baseline")
    print("-" * 86)
    for nm, (m, lo, hi, n) in sorted(res.items(), key=lambda x: -x[1][0]):
        flag = "  <<< BEATS baseline" if lo > base else ("  (tie)" if hi > base else "")
        print(f"{nm:<40}{n:>9,}{m:>7.2f}{f' [{lo:.2f},{hi:.2f}]':>16}{flag}")
    print(f"\nbaseline co-expression alone = {base:.2f}")
    json.dump(res, open(args.out, "w"), indent=1, default=float)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
