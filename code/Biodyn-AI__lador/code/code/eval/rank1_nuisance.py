"""Is the whole perturbation leaderboard measuring a RANK-1 NUISANCE?

The response matrix behaves roughly as

    |dE(h | KD g)|  ~=  a(h) * b(g)          gene responsiveness x perturbation strength

Two things follow, and both attack results this project has already registered.

1. THE DIRECTION LABEL MAY BE DEGENERATE. "does knocking down A move B more than B moves A" is
   a(B)b(A) > a(A)b(B), i.e. **c(B) > c(A) where c(x) = a(x)/b(x)** — ONE NUMBER PER GENE, no causal
   content whatsoever. If c(x) scores high on the direction task, then the 0.4968 null never tested
   anything: a symmetric predictor is pinned at 0.50 by construction, so that experiment could not
   have come out any other way. And any future "we predicted direction" claim is presumed to be c(x)
   leaking until matched against it.

2. THE FORWARD METRIC MAY BE SCORING a(h). Fold enrichment is measured against the top decile of
   |dE| for that TF, and that decile is mostly a(h). If co-expression's 2.79x is largely an a(h)
   estimate, then "co-expression is the best method" means "co-expression is the best responsiveness
   prior", and the redundancy result becomes trivial (everything estimates the same NUISANCE) rather
   than deep (everything estimates the same SIGNAL).

Fit by alternating least squares in log space (a multiplicative model is additive there), which is
the right geometry for a product and is not what the earlier double-z-score residual did.

Outputs, all on the same data already used for every other number:
  * how much variance the rank-1 model absorbs
  * direction accuracy of c(x) alone, on the both-perturbed pairs
  * fold enrichment of every method against the RESIDUAL target vs the RAW target
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import adjacency, load_mat, zrows, fit_weights  # noqa: E402
from perturb_residual import load_replogle  # noqa: E402
from db_perturb import load_omnipath  # noqa: E402


def fit_rank1(L, mask, iters=60):
    """|dE| ~= a(h) b(g)  ->  log|dE| ~= log a(h) + log b(g). Alternating means on observed cells."""
    A = np.zeros(L.shape[1]); B = np.zeros(L.shape[0])
    for _ in range(iters):
        R = L - B[:, None]
        A = np.where(mask.sum(0) > 0, np.nansum(np.where(mask, R, 0), 0) / np.maximum(mask.sum(0), 1), 0)
        R = L - A[None, :]
        B = np.where(mask.sum(1) > 0, np.nansum(np.where(mask, R, 0), 1) / np.maximum(mask.sum(1), 1), 0)
    return A, B


def boot_mean(v, rng, B=2000):
    v = np.asarray(v, float)
    bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(B)])
    return float(v.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replogle", required=True); ap.add_argument("--line", default="k562")
    ap.add_argument("--prep", required=True); ap.add_argument("--dorothea-lv", required=True)
    ap.add_argument("--spec", nargs="+", default=[]); ap.add_argument("--k", type=int, default=20)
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
    R = np.array([X[np.array(by[p])].mean(0) for p in names], np.float64); del X
    gpos = {g: j for j, g in enumerate(genes)}
    for i, p in enumerate(names):
        if p in gpos:
            R[i, gpos[p]] = np.nan                     # self-knockdown is not regulation
    AB = np.abs(R)
    mask = np.isfinite(AB) & (AB > 0)
    L = np.where(mask, np.log(np.where(mask, AB, 1.0)), 0.0)
    loga, logb = fit_rank1(L, mask)
    FIT = logb[:, None] + loga[None, :]
    resid = np.where(mask, L - FIT, np.nan)
    tot = np.nanvar(np.where(mask, L, np.nan)); rv = np.nanvar(resid)
    print(f"[fit] {args.line}: rank-1 model absorbs {100*(1-rv/tot):.1f}% of log|dE| variance "
          f"({mask.sum():,} observed cells)", flush=True)

    # ---------- 1. DIRECTION: is the label just c(x) = a(x)/b(x)? ----------
    # loga is indexed by GENE (measured axis), logb by PERTURBATION (row axis) — different spaces.
    # For a gene that is both perturbed and measured, c(x) = a(x)/b(x) needs BOTH of its indices.
    both = [p for p in names if p in gpos]
    gi = np.array([gpos[p] for p in both])          # its column in the measured axis
    pi = np.array([ridx[p] for p in both])          # its row in the perturbation axis
    c = loga[gi] - logb[pi]                         # log c(x), one number per gene
    a_only = loga[gi]
    print(f"[dir] {len(both)} genes both perturbed and measured", flush=True)
    E = AB[np.ix_(pi, gi)]                          # E[i,j] = |dE(gene_j | KD gene_i)|
    iu, ju = np.triu_indices(len(both), k=1)
    e_ab = E[iu, ju]; e_ba = E[ju, iu]              # A->B vs B->A
    ok = np.isfinite(e_ab) & np.isfinite(e_ba) & (e_ab != e_ba)
    iu, ju, e_ab, e_ba = iu[ok], ju[ok], e_ab[ok], e_ba[ok]
    lab = (e_ab > e_ba)
    print(f"[dir] {len(lab):,} ordered pairs with both directions measured", flush=True)
    for nm, pr in (("c(x) = a(x)/b(x)", c[ju] - c[iu]),
                   ("a(x) alone (responsiveness)", a_only[ju] - a_only[iu])):
        m, lo, hi = boot_mean(((pr > 0) == lab).astype(float), rng)
        print(f"    {nm:<28} direction accuracy {m:.4f} [{lo:.4f},{hi:.4f}]", flush=True)
        out_dir = (m, lo, hi)
    globals()["_DIRN"] = int(len(lab))

    # ---------- 2. FORWARD: enrichment against RAW vs RESIDUAL target ----------
    Ad, COEX, tfs, pool = adjacency(args.prep)
    ti = {t: i for i, t in enumerate(tfs)}
    shared = [g for g in pool if g in gpos]
    cm = np.array([pool.index(g) for g in shared]); cr = np.array([gpos[g] for g in shared])
    dA = load_omnipath(args.dorothea_lv, level_filter="A"); SH = set(shared)

    SC = {"co-expression": np.abs(COEX)}
    for s in args.spec:
        lab_, key, path = s.split("=", 2)
        M = load_mat(path, key)
        if M is None:
            print(f"[skip] {lab_}"); continue
        if M.ndim == 3:
            w, _ = fit_weights(M, Ad, [r for r in range(Ad.shape[0])
                                       if 20 <= Ad[r].sum() <= Ad.shape[1] - 20], rng)
            SC[lab_] = np.tensordot(w, zrows(M, np.arange(M.shape[1])), axes=(0, 0))
        else:
            SC[lab_] = np.nan_to_num(M).astype(np.float32)
        del M
    SC["responsiveness a(h)"] = np.tile(loga[cr][None, :], (len(tfs), 1)) if False else None
    SC.pop("responsiveness a(h)")
    SC["random"] = rng.random((len(tfs), len(pool)))

    tl = [p for p in names if p in ti]
    TOPS = {}
    for tag, MAT in (("RAW |dE|", AB), ("RESIDUAL (a(h)b(g) removed)", resid)):
        T = np.zeros(AB.shape, bool)
        for i in range(AB.shape[0]):
            v = MAT[i]; ok = np.isfinite(v)
            if ok.sum() > 200:
                T[i, np.flatnonzero(ok)] = v[ok] >= np.quantile(v[ok], 0.90)
        TOPS[tag] = T

    out = {"variance_absorbed": float(1 - rv / tot), "n_pairs": int(len(lab))}
    print(f"\n{'method':<24}{'RAW fold':>12}{'95% CI':>16}{'RESIDUAL fold':>15}{'95% CI':>16}")
    print("-" * 85)
    for nm, S in SC.items():
        row = {}
        for tag, T in TOPS.items():
            hits = []
            for p in tl:
                i = ridx[p]; g = ti[p]
                hits += T[i, cr[np.argsort(-S[g, cm])[:args.k]]].tolist()
            row[tag] = boot_mean(np.array(hits, float), rng)
        r0, r1 = row["RAW |dE|"], row["RESIDUAL (a(h)b(g) removed)"]
        print(f"{nm:<24}{r0[0]/.1:>12.2f}{f' [{r0[1]/.1:.2f},{r0[2]/.1:.2f}]':>16}"
              f"{r1[0]/.1:>15.2f}{f' [{r1[1]/.1:.2f},{r1[2]/.1:.2f}]':>16}")
        out.setdefault("forward", {})[nm] = {k: [x / .1 for x in v] for k, v in row.items()}
    # DoRothEA A at matched K
    for tag, T in TOPS.items():
        hits = []
        for p in tl:
            if p not in dA:
                continue
            i = ridx[p]
            d = [k for k, x in enumerate(shared) if x in dA[p]]
            if d:
                hits += T[i, cr[np.array(d)]].tolist()
        if len(hits) > 50:
            m, lo, hi = boot_mean(np.array(hits, float), rng)
            out.setdefault("forward", {}).setdefault("DoRothEA A (matched)", {})[tag] = \
                [m / .1, lo / .1, hi / .1]
    da = out["forward"].get("DoRothEA A (matched)", {})
    if da:
        r0 = da["RAW |dE|"]; r1 = da["RESIDUAL (a(h)b(g) removed)"]
        c0 = "[%.2f,%.2f]" % (r0[1], r0[2]); c1 = "[%.2f,%.2f]" % (r1[1], r1[2])
        print(f"{'DoRothEA A (matched)':<24}{r0[0]:>12.2f}{c0:>16}{r1[0]:>15.2f}{c1:>16}")
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print(f"\nnull fold = 1.00\nwrote {args.out}")


if __name__ == "__main__":
    main()
