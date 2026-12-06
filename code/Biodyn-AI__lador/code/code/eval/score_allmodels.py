"""The 13-model strict-null table, rebuilt on the BIG benchmark instead of the 600-cell ENETS2 one.

The registered breadth scan (BENCHMARK.md, "BREADTH SCAN") ran on 600 cells, a 4,951 x 87 pool and
ENETS2 ground truth, where only 52 TFs survive pairing. Everything else in the project runs on 2,500
cells, an 11,741 x 654 pool and DoRothEA u TRRUST, where 212 do. Both use the same 2-D matched null,
so the two tables differ in SUBSTRATE and POWER, not in strictness — this script removes that
difference by running the same per-model readouts on the big setup.

Columns, per model:
  cosine                unlayered, so E[best of N] is 0.5 by definition and AUROC is reported directly
  attention best        + E[best of N] null ceiling from a permutation test + count of layers with z>2
  FFN best              same, bilinear architectures only
  combiner              IDEA 6 — z-score each layer within the TF's matched set, fit weights
                        LEAVE-ONE-TF-OUT, score the held-out TF. Applied to EVERY model's layer stack,
                        so the comparison stays symmetric: if the combiner simply helps everyone, that
                        shows up here as a uniform lift rather than as an advantage for ours.

The validity mask is the AND over every model present in --mats, exactly as the paired head-to-head
does, so all models are scored on identical TFs and identical matched pairs.
"""
import os, sys, json, glob, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs, SEED  # noqa: E402
from score_2d import auroc  # noqa: E402

N_PERM = 500


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--mats", required=True)
    ap.add_argument("--extra-ffn", nargs="+", default=[],
                    help="label=path.npz for FFN tensors computed separately (ffn_gpu.py)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--no-combiner", action="store_true")
    args = ap.parse_args()

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    COEX, ABUND = d["coex"], d["abund"]; tf2t = json.loads(str(d["tf2t"]))

    files = sorted(glob.glob(os.path.join(args.mats, "*.npz")))
    valid = np.ones((T, P), bool)
    for f in files:
        z = np.load(f)
        if "cnt" in z:
            valid &= (z["cnt"] >= 3)
    print(f"[am] {len(files)} models, validity {valid.mean()*100:.1f}% of {T}x{P}", flush=True)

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
    n = len(sets)
    print(f"[am] {n} paired TFs, {sum(len(p) for _, p, _ in sets)} matched pairs", flush=True)

    # ---- gates: score the confounders against their own matched negatives ----
    rng = np.random.default_rng(SEED)
    for nm, M in (("co-expression", COEX), ("abundance", np.tile(ABUND, (T, 1)))):
        g = float(np.mean([auroc(M[r, p], M[r, nn]) for r, p, nn in sets]))
        print(f"[am] GATE {nm}: {g:.4f}" + ("   *** LEAKING ***" if abs(g - .5) > .02 else ""),
              flush=True)

    def layer_stats(A):
        """per-layer AUROC, the E[best of N] null ceiling, and how many layers clear z>2"""
        per = np.array([[auroc(np.nan_to_num(A[li])[r, p], np.nan_to_num(A[li])[r, nn])
                         for r, p, nn in sets] for li in range(A.shape[0])])   # (L, nTF)
        mean_l = per.mean(1)
        nulls = np.zeros((N_PERM, A.shape[0]))
        for b in range(N_PERM):
            v = []
            for li in range(A.shape[0]):
                S = np.nan_to_num(A[li]); acc = []
                for r, p, nn in sets:
                    a = np.concatenate([S[r, p], S[r, nn]]); rng.shuffle(a)
                    acc.append(auroc(a[:len(p)], a[len(p):]))
                v.append(np.mean(acc))
            nulls[b] = v
        z = (mean_l - nulls.mean(0)) / (nulls.std(0) + 1e-9)
        return dict(best=float(mean_l.max()), best_layer=int(mean_l.argmax()),
                    null_ceiling=float(nulls.max(1).mean()), z_gt2=int((z > 2).sum()),
                    n_layers=int(A.shape[0]), per_layer=mean_l.tolist())

    def combiner(A):
        """IDEA 6: LOTO-weighted combination across this model's layers"""
        from sklearn.linear_model import LogisticRegression
        L = A.shape[0]
        Z, Y = [], []
        for r, pp, nn in sets:
            it = np.concatenate([pp, nn])
            y = np.concatenate([np.ones(len(pp)), np.zeros(len(nn))])
            zz = np.zeros((len(it), L))
            for li in range(L):
                s = np.nan_to_num(A[li, r, it]).astype(float)
                zz[:, li] = (s - s.mean()) / (s.std() + 1e-12)
            Z.append(zz); Y.append(y)
        out = []
        for t in range(n):
            Xtr = np.concatenate([Z[i] for i in range(n) if i != t])
            ytr = np.concatenate([Y[i] for i in range(n) if i != t])
            lr = LogisticRegression(C=0.01, max_iter=500).fit(Xtr, ytr)
            s = Z[t] @ lr.coef_[0]
            out.append(auroc(s[Y[t] == 1], s[Y[t] == 0]))
        return float(np.mean(out)), np.array(out)

    extra = {}
    for spec in args.extra_ffn:
        lbl, path = spec.split("=", 1)
        extra[lbl] = path

    res, per_tf = {}, {}
    for f in files:
        lbl = os.path.basename(f)[:-4]
        z = np.load(f)
        row = {}
        if "cosine" in z and z["cosine"].ndim == 2:
            row["cosine"] = float(np.mean([auroc(np.nan_to_num(z["cosine"])[r, p],
                                                 np.nan_to_num(z["cosine"])[r, nn])
                                           for r, p, nn in sets]))
        if "attention" in z:
            A = z["attention"]
            row["attention"] = layer_stats(A)
            if not args.no_combiner:
                v, pt = combiner(A); row["attention"]["combiner"] = v
                per_tf[f"{lbl}:attention"] = pt
        ffn_src = z["ffn"] if "ffn" in z else (np.load(extra[lbl])["ffn"] if lbl in extra else None)
        if ffn_src is not None:
            row["ffn"] = layer_stats(ffn_src)
            if not args.no_combiner:
                v, pt = combiner(ffn_src); row["ffn"]["combiner"] = v
                per_tf[f"{lbl}:ffn"] = pt
        res[lbl] = row
        a = row.get("attention", {}); ff = row.get("ffn", {})
        print(f"[am] {lbl:<22} cos {row.get('cosine', float('nan')):.4f} | "
              f"attn {a.get('best', float('nan')):.4f} (ceil {a.get('null_ceiling', float('nan')):.4f}, "
              f"{a.get('z_gt2','-')}/{a.get('n_layers','-')}, comb {a.get('combiner', float('nan')):.4f}) | "
              f"ffn {ff.get('best', float('nan')):.4f} (comb {ff.get('combiner', float('nan')):.4f})",
              flush=True)

    res["_meta"] = dict(n_tf=n, n_models=len(files),
                        n_pairs=int(sum(len(p) for _, p, _ in sets)))
    json.dump(res, open(args.out, "w"), indent=1)
    np.savez_compressed(args.out.replace(".json", "_pertf.npz"), **per_tf)
    print(f"\n[am] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
