"""EXPERIMENT 1 — does the model predict the TF-SPECIFIC part of a real perturbation response?

THE GATING QUESTION for the whole perturbation programme. Measured CRISPRi response decomposes as

    dE(g->h) = a(h)  gene-intrinsic responsiveness   [LARGE: AUROC 0.6623, and Crow 2019's DE prior]
             + b(g)  perturbation strength            [nuisance]
             + c(g,h) TF-SPECIFIC                     [REAL: reproduces across cell lines at 0.8165]
             + noise

Every previous Replogle number in this project scored the model against the RAW response, which a(h)
dominates — so ours314M's 0.5800 there says almost nothing about whether the model knows anything
TF-specific. This strips a(h) and b(g) and asks the only question that matters: **does S(g,h) rank
c(g,h)?**

Ground truth here is MEASURED, so none of the objections that sank the DoRothEA numbers apply — no
curation bias, no literature bias, no degree confound, no annotation circularity.

Design points that make it a real test:
  * residual = z-score DOWN columns (kills a(h)), then ACROSS rows (kills b(g)). Order matters: genes
    first, because a(h) is the larger term.
  * the perturbed gene itself is excluded — knocking down g lowers g, which is not regulation.
  * positives are the top-decile |residual| genes for that TF, negatives the bottom half, so the
    ambiguous middle is dropped rather than fudged.
  * baselines are the ones that have beaten us before: co-expression, popularity/degree, and the
    per-gene responsiveness constant itself. Random included as a floor.
  * per-TF AUROC, then CLUSTER BOOTSTRAP OVER TFs — pair-level resampling is invalid here.
  * the RAW-response version is computed side by side, so the size of the a(h) illusion is visible.

  python perturb_residual.py --prep .../lung_prep.npz --mats "ours314M FFN=.../{t}_asym314M_all24.npz" ...
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import adjacency, load_mat, zrows, fit_weights  # noqa: E402


def load_replogle(path):
    import h5py
    with h5py.File(path, "r") as h:
        X = h["X"][:]
        cats = [c.decode() if isinstance(c, bytes) else str(c)
                for c in h["var/__categories/gene_name"][:]]
        gi = h["var/gene_name"][:]
        genes = [cats[i] if 0 <= i < len(cats) else f"?{i}" for i in gi]
        pert = [p.decode() if isinstance(p, bytes) else str(p) for p in h["obs/gene_transcript"][:]]
    # obs/gene_transcript is "<libid>_<SYMBOL>_<P1|P1P2>_<ENSG>", e.g. 10005_ZBTB4_P1_ENSG00000174282.
    # The bare symbol is field 1. Matching the raw string against gene symbols silently yields ZERO
    # overlap — which is exactly how structure_budget.part_c's self-knockdown exclusion came to be a
    # no-op (harmless there at 1/7049 genes, but the control never actually fired).
    pert = [q.split("_")[1] if len(q.split("_")) > 2 else q for q in pert]
    ok = np.isfinite(X).all(0)                 # these files contain +inf, not NaN
    return X[:, ok], [g for g, o in zip(genes, ok) if o], pert


def auroc(sp, sn):
    sp, sn = np.asarray(sp, float), np.asarray(sn, float)
    if len(sp) < 3 or len(sn) < 3:
        return np.nan
    allv = np.r_[sp, sn]
    o = allv.argsort(kind="mergesort"); r = np.empty(len(allv)); r[o] = np.arange(1, len(allv) + 1)
    _, inv, cnt = np.unique(allv, return_inverse=True, return_counts=True)
    s = np.zeros(len(cnt)); np.add.at(s, inv, r); r = (s / cnt)[inv]
    n1, n0 = len(sp), len(sn)
    return float((r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def cboot(v, rng, B=2000):
    v = np.asarray([x for x in v if np.isfinite(x)], float)
    if len(v) < 3:
        return float("nan"), float("nan"), float("nan"), 0
    bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(B)])
    return float(v.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)), len(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True, help="tissue prep whose matrices we score")
    ap.add_argument("--fit-prep", required=True, help="tissue the combiner weights are fitted on")
    ap.add_argument("--mats", nargs="+", required=True, help="label=path.npz (layered FFN/attn)")
    ap.add_argument("--replogle", required=True)
    ap.add_argument("--line", default="rpe1", choices=["rpe1", "k562"])
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    f = os.path.join(args.replogle, "rpe1_normalized_bulk_01.h5ad" if args.line == "rpe1"
                     else "K562_gwps_normalized_bulk_01.h5ad")
    X, genes, pert = load_replogle(f)
    by = defaultdict(list)
    for r, p in enumerate(pert):
        by[p].append(r)
    pnames = sorted(by)
    R = np.array([X[np.array(by[p])].mean(0) for p in pnames], np.float64)
    del X
    print(f"[data] {args.line}: {R.shape[0]} perturbations x {R.shape[1]} finite genes", flush=True)

    gpos = {g: j for j, g in enumerate(genes)}
    for i, p in enumerate(pnames):                 # self-knockdown is not regulation
        if p in gpos:
            R[i, gpos[p]] = np.nan
    # residual: genes first (a(h) is the larger term), then perturbations (b(g))
    A_ = np.abs(R)
    col_mu = np.nanmean(A_, 0, keepdims=True); col_sd = np.nanstd(A_, 0, keepdims=True) + 1e-9
    Z = (A_ - col_mu) / col_sd
    row_mu = np.nanmean(Z, 1, keepdims=True); row_sd = np.nanstd(Z, 1, keepdims=True) + 1e-9
    RESID = (Z - row_mu) / row_sd
    RESPONSIVENESS = np.nan_to_num(col_mu.ravel())      # the a(h) term, as its own predictor

    Ad, COEX, tfs, pool = adjacency(args.prep)
    indeg = Ad.sum(0).astype(float)
    ti = {t: i for i, t in enumerate(tfs)}; ci = {g: j for j, g in enumerate(pool)}
    shared = [g for g in pool if g in gpos]
    cols_m = np.array([ci[g] for g in shared]); cols_r = np.array([gpos[g] for g in shared])
    pert_tf = [p for p in pnames if p in ti]
    print(f"[map] {len(shared)} shared genes | {len(pert_tf)} perturbed genes that are TFs in the "
          f"prep", flush=True)
    if len(pert_tf) < 20:
        print("[abort] too few perturbed TFs"); return

    Afit, _, _, _ = adjacency(args.fit_prep)
    fit_rows = [r for r in range(Afit.shape[0]) if 20 <= Afit[r].sum() <= Afit.shape[1] - 20]

    # THE DIAGNOSTIC: does the GROUND TRUTH WE WIN AT itself predict measured response? If DoRothEA
    # scores ~0.5 on the residual too, then annotation and knockdown response are simply different
    # things and the model is faithful to a target that does not transfer — no contradiction. If
    # DoRothEA scores well above 0.5 while the model does not, the model is winning DoRothEA by
    # capturing something OTHER than its regulatory content, and the contradiction is ours.
    scores = {"DoRothEA edge (GROUND TRUTH)": Ad.astype(float),
              "co-expression": np.abs(COEX),
              "popularity indeg(h)": np.tile(indeg, (len(tfs), 1)),
              "responsiveness a(h)": None,          # filled below (Replogle-derived, per gene)
              "random": rng.random((len(tfs), len(pool)))}
    for spec in args.mats:
        label, path = spec.split("=", 1)
        p_fit = path.format(t=os.path.basename(args.fit_prep).split("_prep")[0])
        p_use = path.format(t=os.path.basename(args.prep).split("_prep")[0])
        def _load(pp):                      # `a or b` is ambiguous on ndarrays
            m = load_mat(pp, "ffn")
            return load_mat(pp, "attention") if m is None else m
        Mf, Mu = _load(p_fit), _load(p_use)
        if Mf is None or Mu is None:
            print(f"[skip] {label}: {p_fit} / {p_use}"); continue
        w, bl = fit_weights(Mf, Afit, fit_rows, rng)      # frozen prior, fitted on DoRothEA only
        del Mf
        rows = np.arange(Mu.shape[1])
        Zl = zrows(Mu, rows); del Mu
        scores[label] = np.tensordot(w, Zl, axes=(0, 0)); del Zl
        print(f"[model] {label}: combiner fitted on {args.fit_prep.split('/')[-1]}, layer {bl}",
              flush=True)

    out = {}
    STRENGTH = np.nan_to_num(np.nanmean(np.abs(R), 1))     # how much this perturbation did at all
    strong = set(np.array(pnames)[STRENGTH >= np.quantile(STRENGTH, 0.75)].tolist())
    RESID_A = Z                                            # a(h) removed only, b(g) left in
    for tag, TARGET, subset in (("RESIDUAL (a,b removed)", RESID, None),
                                ("RESIDUAL a-only (weaker control)", RESID_A, None),
                                ("RESIDUAL, TOP-25% STRONGEST perturbations", RESID, strong),
                                ("RAW |dE|", np.abs(R), None)):
        print(f"\n=== {tag} ===", flush=True)
        per = defaultdict(list)
        for p in (pert_tf if subset is None else [x for x in pert_tf if x in subset]):
            gi_ = ti[p]; ri = pnames.index(p)
            v = TARGET[ri, cols_r]
            ok = np.isfinite(v)
            if ok.sum() < 200:
                continue
            vv = v[ok]
            hi = np.nanquantile(vv, 0.90); lo = np.nanquantile(vv, 0.50)
            pos = np.flatnonzero(ok)[vv >= hi]; neg = np.flatnonzero(ok)[vv <= lo]
            for name, S in scores.items():
                if name == "responsiveness a(h)":
                    s_all = RESPONSIVENESS[cols_r]
                else:
                    s_all = S[gi_, cols_m]
                per[name].append(auroc(s_all[pos], s_all[neg]))
        for name in scores:
            m, l, h, n = cboot(per[name], rng)
            star = "*" if (np.isfinite(l) and l > 0.5) else " "
            print(f"  {name:<24} {m:.4f} [{l:.4f},{h:.4f}]{star}  ({n} TFs)", flush=True)
            out.setdefault(tag, {})[name] = dict(auroc=m, lo=l, hi=h, n=n)
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
