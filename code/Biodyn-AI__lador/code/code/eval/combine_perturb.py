"""Do the weak perturbation signals COMBINE? Database + co-expression + model scores.

Everything measured so far is individually weak and individually real: DoRothEA A 1.33x, co-expression
1.48x, scGPT attention 1.27x, our FFN ~1.0-1.8x (K562 / RPE1 matched-K). None is usable alone. The
open question is whether they are REDUNDANT or COMPLEMENTARY — if they carry different information, a
combiner should beat every component.

Target: is gene h in the top decile of |dE| when TF g is knocked down? (null 10%)
Metric: fold enrichment of the top-K predictions, the same scale as every database number, so a
combiner and its parts are directly comparable.

DESIGN POINTS THAT MAKE IT HONEST
  * SPLIT BY TF, 60/40. A test TF is never seen in training, so the combiner cannot memorise which
    genes a particular TF hits — the only route to generalisation is the features.
  * every feature is converted to a PER-TF PERCENTILE first. Raw scales differ by orders of magnitude
    across probes and a logistic fit would otherwise just track whichever has the largest variance.
  * the components are re-scored ON THE SAME TEST TFs, so "combiner beats parts" is a paired
    statement, not a comparison against numbers from a different TF set.
  * responsiveness a(h) is reported but kept OUT of the combiner by default: it is TF-agnostic and
    would dominate the fit while contributing nothing TF-specific (it is the term the whole residual
    analysis exists to remove). `--with-ah` includes it for the practical-prediction question.
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import adjacency, load_mat, zrows, fit_weights  # noqa: E402
from perturb_residual import load_replogle  # noqa: E402
from db_perturb import load_omnipath  # noqa: E402


def pct(v):
    """percentile rank within a TF's candidate list; ties -> average."""
    v = np.asarray(v, float)
    o = np.argsort(v, kind="mergesort")
    r = np.empty(len(v)); r[o] = np.arange(len(v))
    return r / max(1, len(v) - 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replogle", required=True); ap.add_argument("--line", required=True)
    ap.add_argument("--prep", required=True); ap.add_argument("--dorothea-lv", required=True)
    ap.add_argument("--spec", nargs="+", default=[], help="label=key=path")
    ap.add_argument("--ks", default="20,100"); ap.add_argument("--with-ah", action="store_true")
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
    AH = np.nan_to_num(np.nanmean(np.abs(R), 0))                 # responsiveness a(h)

    Ad, COEX, tfs, pool = adjacency(args.prep)
    ti = {t: i for i, t in enumerate(tfs)}
    shared = [g for g in pool if g in gpos]
    cm = np.array([pool.index(g) for g in shared]); cr = np.array([gpos[g] for g in shared])
    dA = load_omnipath(args.dorothea_lv, level_filter="A")
    tl = [p for p in names if p in ti]
    print(f"[data] {args.line}: {len(tl)} perturbed TFs, {len(shared)} shared genes", flush=True)

    FEAT = {"DoRothEA A": None, "co-expression": np.abs(COEX)}
    for s in args.spec:
        lab, key, path = s.split("=", 2)
        M = load_mat(path, key)
        if M is None:
            print(f"[skip] {lab}"); continue
        if M.ndim == 3:
            w, _ = fit_weights(M, Ad, [r for r in range(Ad.shape[0])
                                       if 20 <= Ad[r].sum() <= Ad.shape[1] - 20], rng)
            FEAT[lab] = np.tensordot(w, zrows(M, np.arange(M.shape[1])), axes=(0, 0))
        else:
            FEAT[lab] = np.nan_to_num(M).astype(np.float32)
        del M
        print(f"[load] {lab}", flush=True)
    fnames = list(FEAT)
    if args.with_ah:
        fnames.append("responsiveness a(h)")

    rows, ys, tfid = [], [], []
    for p in tl:
        i = ridx[p]; g = ti[p]
        v = np.abs(R[i, cr]); ok = np.isfinite(v)
        if ok.sum() < 500:
            continue
        idx = np.flatnonzero(ok)
        y = (v[idx] >= np.quantile(v[idx], 0.90)).astype(float)
        cols = []
        for fn in fnames:
            if fn == "DoRothEA A":
                s = np.array([1.0 if shared[k] in dA.get(p, ()) else 0.0 for k in idx])
            elif fn == "responsiveness a(h)":
                s = pct(AH[cr[idx]])
            else:
                s = pct(FEAT[fn][g, cm[idx]])
            cols.append(s)
        rows.append(np.column_stack(cols)); ys.append(y); tfid.append(p)
    print(f"[build] {len(tfid)} usable TFs, {sum(len(y) for y in ys):,} candidate pairs", flush=True)

    perm = rng.permutation(len(tfid)); ntr = int(0.6 * len(perm))
    tr, te = perm[:ntr], perm[ntr:]
    from sklearn.linear_model import LogisticRegression
    Xtr = np.vstack([rows[i] for i in tr]); ytr = np.concatenate([ys[i] for i in tr])
    KS = [int(x) for x in args.ks.split(",")]

    def fold_at(score_fn, K):
        hits = []
        for i in te:
            s = score_fn(rows[i])
            hits += ys[i][np.argsort(-s)[:K]].tolist()
        h = np.array(hits, float)
        bs = np.array([h[rng.integers(0, len(h), len(h))].mean() for _ in range(2000)])
        return h.mean() / 0.10, np.percentile(bs, 2.5) / 0.10, np.percentile(bs, 97.5) / 0.10, len(h)

    COMBOS = {"DB + co-expression": ["DoRothEA A", "co-expression"],
              "DB + models": ["DoRothEA A"] + [f for f in fnames if f not in
                                               ("DoRothEA A", "co-expression",
                                                "responsiveness a(h)")],
              "ALL FEATURES": fnames}
    out = {}
    print(f"\n{'method':<28}{'K':>5}{'pairs':>9}{'fold':>7}{'95% CI':>16}")
    print("-" * 66)
    for K in KS:
        for j, fn in enumerate(fnames):
            m, lo, hi, n = fold_at(lambda X_, j=j: X_[:, j], K)
            print(f"{fn:<28}{K:>5}{n:>9,}{m:>7.2f}{f' [{lo:.2f},{hi:.2f}]':>16}")
            out.setdefault(str(K), {})[fn] = [m, lo, hi]
        for cname, feats in COMBOS.items():
            js = [fnames.index(x) for x in feats if x in fnames]
            if len(js) < 2:
                continue
            lr = LogisticRegression(C=1.0, max_iter=2000).fit(Xtr[:, js], ytr)
            w = lr.coef_.ravel()
            m, lo, hi, n = fold_at(lambda X_, js=js, w=w: X_[:, js] @ w, K)
            star = "*" if lo > max(out[str(K)][x][0] for x in feats if x in out[str(K)]) else " "
            print(f"{'>> ' + cname:<28}{K:>5}{n:>9,}{m:>7.2f}{f' [{lo:.2f},{hi:.2f}]':>16}{star}")
            out[str(K)][cname] = [m, lo, hi]
        print()
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print(f"* = combiner's lower CI exceeds every component's point estimate\nwrote {args.out}")


if __name__ == "__main__":
    main()
