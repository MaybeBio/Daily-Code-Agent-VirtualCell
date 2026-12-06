"""IDEA 6 — does combining the FFN probe ACROSS ITS OWN LAYERS beat its best single layer?

`COMPARISON_TABLE.md` Table D established that combining across PROBES hurts ours314M (supervised LOTO
0.5430, below the best single probe). It also noted that within-probe combination across layers is
where combining might still pay. This tests exactly that, and nothing else.

Honesty rules, inherited from combine_2d.py:
  * Each layer's scores are z-scored WITHIN each TF's matched set. Per-TF AUROC is invariant to any
    monotone transform within a row, so this changes nothing for a single layer — it only puts the 24
    layers on a common scale so they can be averaged.
  * The UNIFORM mean of z-scores touches no labels at all. It is zero-shot; there is nothing to correct.
  * SUPERVISED weights are fitted LEAVE-ONE-TF-OUT; the held-out TF is scored with weights it never
    influenced.
  * The best-single-layer baseline is reported BOTH ways — chosen on all TFs (the registered 0.6508,
    circular) and chosen leave-one-TF-out (honest). Comparing a LOTO combiner against a circular
    baseline is the exact selection asymmetry this project corrects for everywhere else.
"""
import os, sys, json, glob, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs, SEED  # noqa: E402
from score_2d import auroc  # noqa: E402


def build_sets(prep, matsdir):
    d = np.load(prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    COEX, ABUND = d["coex"], d["abund"]
    tf2t = json.loads(str(d["tf2t"]))
    valid = np.ones((T, P), bool)
    for f in sorted(glob.glob(os.path.join(matsdir, "*.npz"))):
        z = np.load(f)
        if "cnt" in z:
            valid &= (z["cnt"] >= 3)
    sets = []
    for r in range(T):
        cols = set(tf2t.get(tfs[r], []))
        pos = [j for j in cols if valid[r, j]]
        neg = [j for j in range(P) if j not in cols and valid[r, j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        pr = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg, ABUND[pos], ABUND[neg])
        if len(pr) >= 3:
            sets.append((r, np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
    return sets, T, P


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--mats", required=True)
    ap.add_argument("--ffn", required=True); ap.add_argument("--out", required=True)
    args = ap.parse_args()

    sets, T, P = build_sets(args.prep, args.mats)
    A = np.load(args.ffn)["ffn"]                       # (L, T, P)
    L = A.shape[0]
    print(f"[cl] {len(sets)} TFs, {L} layers", flush=True)

    # per TF: z-scored layer scores for its matched items, plus labels
    Z, Y = [], []
    for r, pp, nn in sets:
        items = np.concatenate([pp, nn])
        y = np.concatenate([np.ones(len(pp)), np.zeros(len(nn))])
        zz = np.zeros((len(items), L), np.float64)
        for li in range(L):
            s = np.nan_to_num(A[li, r, items]).astype(np.float64)
            zz[:, li] = (s - s.mean()) / (s.std() + 1e-12)
        Z.append(zz); Y.append(y)
    n = len(sets)

    def au(z, y):
        return auroc(z[y == 1], z[y == 0])

    per_layer = np.array([[au(Z[t][:, li], Y[t]) for li in range(L)] for t in range(n)])  # (n, L)

    res = {}
    # --- baseline 1: best layer chosen on ALL TFs (circular; the registered number) ---
    li_all = int(np.argmax(per_layer.mean(0)))
    res["best_layer_circular"] = dict(auroc=float(per_layer[:, li_all].mean()), layer=li_all)
    # --- baseline 2: best layer chosen LEAVE-ONE-TF-OUT (honest) ---
    tot = per_layer.sum(0)
    loto_layer = [int(np.argmax((tot - per_layer[t]) / (n - 1))) for t in range(n)]
    res["best_layer_loto"] = dict(
        auroc=float(np.mean([per_layer[t, loto_layer[t]] for t in range(n)])),
        n_distinct_layers=len(set(loto_layer)))
    # --- combination 1: uniform mean of z-scores (zero-shot, no labels) ---
    res["uniform_mean_z"] = dict(auroc=float(np.mean([au(Z[t].mean(1), Y[t]) for t in range(n)])))
    # --- combination 2: mean of z over the top-k layers, k chosen LOTO ---
    for k in (3, 5, 8):
        v = []
        for t in range(n):
            m = (tot - per_layer[t]) / (n - 1)
            top = np.argsort(-m)[:k]
            v.append(au(Z[t][:, top].mean(1), Y[t]))
        res[f"top{k}_layer_mean_loto"] = dict(auroc=float(np.mean(v)))
    # --- combination 3: supervised LOTO weights (ridge on the z-features) ---
    from sklearn.linear_model import LogisticRegression
    for C in (0.01, 0.1, 1.0):
        v = []
        for t in range(n):
            Xtr = np.concatenate([Z[i] for i in range(n) if i != t])
            ytr = np.concatenate([Y[i] for i in range(n) if i != t])
            lr = LogisticRegression(C=C, max_iter=500, solver="lbfgs")
            lr.fit(Xtr, ytr)
            v.append(au(Z[t] @ lr.coef_[0], Y[t]))
        res[f"supervised_loto_C{C}"] = dict(auroc=float(np.mean(v)))
        print(f"    supervised C={C}: {np.mean(v):.4f}", flush=True)

    base = res["best_layer_loto"]["auroc"]
    print(f"\n{'method':<28}{'AUROC':>9}{'vs honest best layer':>22}")
    for k, v in sorted(res.items(), key=lambda x: -x[1]["auroc"]):
        print(f"{k:<28}{v['auroc']:>9.4f}{v['auroc']-base:>+22.4f}")
    print(f"\nregistered best-layer (circular) = {res['best_layer_circular']['auroc']:.4f} "
          f"at L{res['best_layer_circular']['layer']}")
    json.dump(res, open(args.out, "w"), indent=1)
    print(f"[cl] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
