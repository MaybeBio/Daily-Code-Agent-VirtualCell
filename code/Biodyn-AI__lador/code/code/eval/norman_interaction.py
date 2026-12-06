"""Can any method predict whether two genes INTERACT?

THE TARGET. For a double perturbation A_B, the interaction is what the pair does beyond the sum of
each alone: I = dAB - (dA + dB). On Norman this is 60% of the response magnitude and it reproduces at
split-half r = 0.613, so predicting it is a well-posed task with a ceiling near 0.78. That is the
opposite of the single-gene targets in this project (Replogle ceiling 0.07).

WHY IT IS THE RIGHT GRN TEST. A single knockout gives the TOTAL effect of removing one gene — direct
and indirect paths mixed. A double perturbation asks whether two SPECIFIC genes interact, which is
what a regulatory edge means, without inferring it from correlation.

TWO QUESTIONS, scored separately:
  strength  does the method know these two genes interact at all? Correlate the method's score
            s(A,B) against ||I|| across pairs. This is the "is there an edge" question.
  profile   does it know WHAT the interaction does? Correlate s(A,.) against the I vector, per pair.

THE CONTROL THAT MATTERS. ||I|| is larger when both single perturbations are strong, so a method that
merely detects "these are big perturbations" scores well for the wrong reason. Every score is
therefore also reported as a PARTIAL correlation, holding ||dA|| and ||dB|| fixed.
"""
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import load_mat  # noqa: E402


def partial(x, y, Z):
    """corr(x, y) with the columns of Z regressed out of both."""
    Z = np.column_stack([np.ones(len(x))] + [z for z in Z])
    bx = np.linalg.lstsq(Z, x, rcond=None)[0]; by = np.linalg.lstsq(Z, y, rcond=None)[0]
    rx, ry = x - Z @ bx, y - Z @ by
    if rx.std() <= 0 or ry.std() <= 0:
        return 0.0
    return float(np.corrcoef(rx, ry)[0, 1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True); ap.add_argument("--prep", required=True)
    ap.add_argument("--mat", nargs="+", default=[]); ap.add_argument("--top-genes", type=int, default=4000)
    ap.add_argument("--min-single", type=int, default=60); ap.add_argument("--min-double", type=int, default=120)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    import scanpy as sc
    rng = np.random.default_rng(SEED)

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; rows = [str(x) for x in d["tfs"]]
    COEX = np.abs(np.asarray(d["coex"], float))
    ri = {g: i for i, g in enumerate(rows)}; ci = {g: j for j, g in enumerate(pool)}

    a = sc.read_h5ad(args.h5ad)
    if a.X.max() > 50:
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    X = a.X.tocsr(); var = list(a.var_names.astype(str))
    lab = a.obs["perturbation"].astype(str).values
    low = np.array([x.lower() for x in lab])
    ctrl = np.flatnonzero(np.isin(low, ["control", "ctrl"]))
    gm = np.asarray(X.mean(0)).ravel(); keep = np.argsort(-gm)[: args.top_genes]
    kept = [var[j] for j in keep]
    cmean = np.asarray(X[ctrl].mean(0)).ravel()[keep]

    def delta(idx):
        return np.asarray(X[idx].mean(0)).ravel()[keep] - cmean

    singles = {p: np.flatnonzero(lab == p) for p in np.unique(lab)
               if "_" not in p and p.lower() not in ("control", "ctrl")}
    singles = {p: i for p, i in singles.items() if len(i) >= args.min_single}
    DA = {p: delta(i) for p, i in singles.items()}
    pairs = []
    for p in np.unique(lab):
        if "_" not in p or (lab == p).sum() < args.min_double:
            continue
        x, y = p.split("_", 1)
        if x in singles and y in singles and x in ri and y in ci and y in ri and x in ci:
            pairs.append((p, x, y))
    print(f"[norman] {len(singles)} singles | {len(pairs)} doubles usable (both singles measured AND "
          f"both genes in the model's row/column space)", flush=True)
    if len(pairs) < 25:
        print("[abort] too few pairs"); return

    Inorm, I1n, I2n, Iprof, mA, mB = [], [], [], [], [], []
    for p, x, y in pairs:
        idx = np.flatnonzero(lab == p); rng.shuffle(idx); h = len(idx) // 2
        ab1, ab2 = delta(idx[:h]), delta(idx[h:2 * h])
        add = DA[x] + DA[y]
        I = 0.5 * (ab1 + ab2) - add
        Inorm.append(np.linalg.norm(I)); I1n.append(np.linalg.norm(ab1 - add))
        I2n.append(np.linalg.norm(ab2 - add)); Iprof.append(I)
        mA.append(np.linalg.norm(DA[x])); mB.append(np.linalg.norm(DA[y]))
    Inorm = np.array(Inorm); Iprof = np.stack(Iprof)
    mA, mB = np.array(mA), np.array(mB)
    ceil_strength = float(np.corrcoef(I1n, I2n)[0, 1])
    print(f"[ceiling] interaction STRENGTH split-half r = {ceil_strength:.4f} "
          f"-> a perfect method reaches ~{np.sqrt(max(ceil_strength,0)):.3f}", flush=True)

    S = {"co-expression": COEX, "random": rng.random(COEX.shape)}
    for spec in args.mat:
        lab_, key, path = spec.split("=", 2)
        M = load_mat(path, key)
        if M is None:
            print(f"  [skip] {lab_}"); continue
        M = np.nan_to_num(M)
        if M.ndim == 3:
            # one layer per probe, chosen on HALF the pairs and scored on the other half below
            S[lab_] = np.abs(M)
        else:
            S[lab_] = np.abs(M)
        print(f"  [load] {lab_} {M.shape}", flush=True)

    # 2-FOLD CROSS-VALIDATION rather than one split: choose the layer on fold A and score fold B,
    # then swap, so all pairs are evaluated. With ~94 pairs a single split leaves only ~47 and the
    # intervals swamp everything.
    perm = rng.permutation(len(pairs)); half = len(pairs) // 2
    folds = [(perm[:half], perm[half:]), (perm[half:], perm[:half])]

    def pair_scores(M2, idxs):
        # symmetric: an interaction has no direction, so use both orientations
        return np.array([0.5 * (M2[ri[pairs[k][1]], ci[pairs[k][2]]]
                                + M2[ri[pairs[k][2]], ci[pairs[k][1]]]) for k in idxs])

    out = {}
    print(f"\n{'method':<22}{'corr(||I||)':>13}{'95% CI':>19}{'partial':>10}{'profile':>9}")
    print("-" * 76)
    for nm, M in S.items():
        s_all, y_all, ma_all, mb_all, chosen = [], [], [], [], []
        for sel, ev in folds:
            if M.ndim == 3:
                best, bl = -9, 0
                for L in range(M.shape[0]):
                    v = pair_scores(M[L], sel)
                    c = abs(np.corrcoef(v, Inorm[sel])[0, 1]) if v.std() > 0 else 0.0
                    if c > best:
                        best, bl = c, L
                M2 = M[bl]; chosen.append(bl)
            else:
                M2 = M
            s_all.append(pair_scores(M2, ev)); y_all.append(Inorm[ev])
            ma_all.append(mA[ev]); mb_all.append(mB[ev])
        if chosen:
            nm = f"{nm} (L{'/'.join(map(str, chosen))})"
        s = np.concatenate(s_all); y = np.concatenate(y_all)
        ev = np.concatenate([f[1] for f in folds])
        mA_e, mB_e = np.concatenate(ma_all), np.concatenate(mb_all)
        r = float(np.corrcoef(s, y)[0, 1]) if s.std() > 0 else 0.0
        bs = np.array([np.corrcoef(s[i], y[i])[0, 1]
                       for i in (rng.integers(0, len(ev), len(ev)) for _ in range(2000))
                       if s[i].std() > 0 and y[i].std() > 0])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        pr = partial(s, y, [mA_e, mB_e])
        kidx = [i for i, g in enumerate(kept) if g in ci]
        kcol = [ci[kept[i]] for i in kidx]
        pv = []
        for k in ev:
            u = M2[ri[pairs[k][1]], kcol]; w = Iprof[k][kidx]
            if u.std() > 0 and w.std() > 0:
                pv.append(abs(np.corrcoef(u, w)[0, 1]))
        prof = float(np.mean(pv)) if pv else float("nan")
        out[nm] = dict(corr=r, lo=float(lo), hi=float(hi), partial=pr, profile=prof)
        print(f"{nm:<22}{r:>13.3f}  [{lo:+.3f},{hi:+.3f}]{pr:>10.3f}{prof:>9.3f}", flush=True)
    out["_ceiling"] = dict(strength_split_half=ceil_strength,
                           strength_ceiling=float(np.sqrt(max(ceil_strength, 0))), n_pairs=len(pairs),
                           n_eval=len(ev))
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
