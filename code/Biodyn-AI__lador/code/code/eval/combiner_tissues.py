"""Does the IDEA-6 cross-layer combiner replicate across tissues?

The combiner beat ours314M's best single FFN layer by +0.0191 [+0.0061, +0.0320] on aging. That is one
tissue, and this project has been burned before by one-tissue results (the ours-vs-scGPT margin halved
on gut and its CI crossed zero). This runs the identical analysis on every available tissue and then
asks the only question that matters for a new dataset: RANDOM EFFECTS across tissues.

Per tissue, identical to crosslayer_loto.py:
  * matched sets from the tissue's own 2-D null (co-expression + log-occurrence)
  * best single layer chosen LEAVE-ONE-TF-OUT (the honest baseline — the circular best-layer is also
    printed, since it is the registered number)
  * combiner: z-score each layer within the TF's matched set, fit one weight per layer LOTO
  * paired bootstrap over that tissue's TFs

Then across tissues:
  * POOLED over (tissue, TF) units — propagates within-tissue noise only
  * RANDOM EFFECTS over tissue means — the test that answers "will it hold on a new tissue".
    With n tissues the critical value is t(n-1); at n=3 it is 4.303 and almost nothing passes, which
    is exactly how the six-tissue result was mis-called once already.
"""
import os, sys, json, glob, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs, SEED  # noqa: E402
from score_2d import auroc  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402


def sets_for(prep, matsdir):
    d = np.load(prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    COEX, ABUND = d["coex"], d["abund"]; tf2t = json.loads(str(d["tf2t"]))
    valid = np.ones((T, P), bool)
    for f in sorted(glob.glob(os.path.join(matsdir, "*.npz"))):
        z = np.load(f)
        if "cnt" in z:
            valid &= (z["cnt"] >= 3)
    out = []
    for r in range(T):
        cols = set(tf2t.get(tfs[r], []))
        pos = [j for j in cols if valid[r, j]]
        neg = [j for j in range(P) if j not in cols and valid[r, j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        pr = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg, ABUND[pos], ABUND[neg])
        if len(pr) >= 3:
            out.append((r, np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
    gates = {}
    for nm, M in (("coexpr", COEX), ("abund", np.tile(ABUND, (T, 1)))):
        gates[nm] = float(np.mean([auroc(M[r, p], M[r, n]) for r, p, n in out])) if out else float("nan")
    return out, gates


def analyse(A, sets):
    """returns per-TF arrays: honest best-layer, circular best-layer, combiner"""
    L = A.shape[0]; n = len(sets)
    Z, Y = [], []
    for r, pp, nn in sets:
        it = np.concatenate([pp, nn])
        y = np.concatenate([np.ones(len(pp)), np.zeros(len(nn))])
        zz = np.zeros((len(it), L))
        for li in range(L):
            s = np.nan_to_num(A[li, r, it]).astype(float)
            zz[:, li] = (s - s.mean()) / (s.std() + 1e-12)
        Z.append(zz); Y.append(y)
    per = np.array([[auroc(Z[t][:, li][Y[t] == 1], Z[t][:, li][Y[t] == 0]) for li in range(L)]
                    for t in range(n)])                     # (n, L)
    circ = per[:, int(np.argmax(per.mean(0)))]
    tot = per.sum(0)
    honest = np.array([per[t, int(np.argmax((tot - per[t]) / (n - 1)))] for t in range(n)])
    comb = np.zeros(n)
    for t in range(n):
        Xtr = np.concatenate([Z[i] for i in range(n) if i != t])
        ytr = np.concatenate([Y[i] for i in range(n) if i != t])
        lr = LogisticRegression(C=0.01, max_iter=500).fit(Xtr, ytr)
        s = Z[t] @ lr.coef_[0]
        comb[t] = auroc(s[Y[t] == 1], s[Y[t] == 0])
    return honest, circ, comb, int(np.argmax(per.mean(0)))


def boot(dl, rng, B=5000):
    bs = np.array([dl[rng.integers(0, len(dl), len(dl))].mean() for _ in range(B)])
    return float(dl.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--roots", nargs="+", required=True, help="name=dir (dir holds prep.npz, mats/, ffn314M.npz)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    res, units = {}, []
    print(f"{'tissue':<12}{'TFs':>5}{'gates':>16}{'bestL(hon)':>12}{'combiner':>10}{'Δ':>9}{'95% CI':>22}")
    for spec in args.roots:
        nm, root = spec.split("=", 1)
        prep = os.path.join(root, "prep.npz"); ffn = os.path.join(root, "ffn314M.npz")
        if not (os.path.exists(prep) and os.path.exists(ffn)):
            print(f"{nm:<12}  (incomplete, skipped)"); continue
        sets, gates = sets_for(prep, os.path.join(root, "mats"))
        if len(sets) < 30:
            print(f"{nm:<12}  only {len(sets)} TFs, skipped"); continue
        A = np.load(ffn)["ffn"]
        hon, circ, comb, bl = analyse(A, sets)
        dl = comb - hon
        m, lo, hi = boot(dl, rng)
        res[nm] = dict(n_tf=len(sets), gate_coexpr=gates["coexpr"], gate_abund=gates["abund"],
                       best_layer=bl, honest=float(hon.mean()), circular=float(circ.mean()),
                       combiner=float(comb.mean()), delta=m, lo=lo, hi=hi,
                       win=float((dl > 0).mean()))
        units.append(dl)
        print(f"{nm:<12}{len(sets):>5}{gates['coexpr']:>8.4f}/{gates['abund']:.4f}"
              f"{hon.mean():>12.4f}{comb.mean():>10.4f}{m:>+9.4f}"
              f"  [{lo:+.4f}, {hi:+.4f}]{'  SIG' if lo > 0 else '  n.s.'}", flush=True)

    if len(res) >= 2:
        pooled = np.concatenate(units)
        m, lo, hi = boot(pooled, rng)
        print(f"\nPOOLED ({len(pooled)} tissue×TF units): {m:+.4f} [{lo:+.4f}, {hi:+.4f}]"
              f"{'  SIG' if lo > 0 else '  n.s.'}")
        means = np.array([v["delta"] for v in res.values()]); k = len(means)
        se = means.std(ddof=1) / np.sqrt(k)
        try:
            from scipy.stats import t as tdist
            tc = float(tdist.ppf(0.975, k - 1))
        except Exception:
            tc = {2: 12.706, 3: 4.303, 4: 3.182, 5: 2.776, 6: 2.571}.get(k, 2.0)
        relo, rehi = means.mean() - tc * se, means.mean() + tc * se
        print(f"RANDOM EFFECTS (n={k} tissues, t_crit={tc:.3f}): {means.mean():+.4f} "
              f"[{relo:+.4f}, {rehi:+.4f}]{'  SIG' if relo > 0 else '  n.s.'}")
        print(f"same sign in {int((means > 0).sum())}/{k} tissues")
        res["_meta"] = dict(pooled=[m, lo, hi], random_effects=[float(means.mean()), float(relo),
                            float(rehi)], n_tissues=k, t_crit=tc,
                            same_sign=int((means > 0).sum()))
    json.dump(res, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
