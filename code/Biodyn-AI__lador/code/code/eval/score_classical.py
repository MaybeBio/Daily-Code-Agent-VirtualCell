"""Score classical GRN methods and the foundation models on ONE table, under TWO rulers.

  RAW AUROC          — positives vs ALL other pool genes, no matching. This is what the GRN
                       literature reports, so it is the number comparable to published
                       GENIE3 / GRNBoost2 results.
  2-D MATCHED EXCESS — negatives matched on co-expression AND abundance, depth-fair excess.
                       Co-expression-driven methods should collapse toward 0 here BY CONSTRUCTION.
                       The gap between the two columns IS the finding: how much of a method's raw
                       performance is co-expression it was always going to get for free.
"""
import os, sys, json, glob, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED, matched_pairs  # noqa: E402
from score_2d import auroc, score, layer_excess  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--classical", nargs="+", default=[])
    ap.add_argument("--mats", default=None); ap.add_argument("--out", default="classical_vs_models.json")
    args = ap.parse_args()

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    tf2t = {tfs.index(k): v for k, v in json.loads(str(d["tf2t"])).items() if k in tfs}
    COEX, ABUND = d["coex"], d["abund"]
    T, P = len(tfs), len(pool)

    # validity: the pairs the MODELS can see (so classical and models are judged on one pool)
    va = np.ones((T, P), bool)
    if args.mats:
        for f in glob.glob(os.path.join(args.mats, "*.npz")):
            va &= (np.load(f)["cnt"] >= 3)
    print(f"[cv] pool {P} x {T} TFs | valid pairs {va.sum():,}", flush=True)

    sets, raw_sets = [], []
    for r in range(T):
        cols = set(tf2t.get(r, []))
        pos = [j for j in cols if va[r, j]]
        neg = [j for j in range(P) if j not in cols and va[r, j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        raw_sets.append((r, np.array(pos), np.array(neg)))     # RAW: all negatives, unmatched
        pr = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg, ABUND[pos], ABUND[neg])
        if len(pr) >= 3:
            sets.append((r, np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
    print(f"[cv] {len(raw_sets)} TFs (raw) / {len(sets)} TFs (2-D matched)", flush=True)

    rng = np.random.default_rng(SEED)

    def both(Mat, nlayer_mats=None):
        """returns (raw_auroc, matched_auroc, matched_z, excess)"""
        if nlayer_mats is None:
            A = Mat[None]
        else:
            A = nlayer_mats
        # pick the layer by MATCHED performance, then report raw for that same layer
        per = [score(np.nan_to_num(A[i]), sets, rng) for i in range(A.shape[0])]
        ex = layer_excess(per)
        bi = ex["best_layer"]
        S = np.nan_to_num(A[bi])
        raw = float(np.mean([auroc(S[r, p], S[r, n]) for r, p, n in raw_sets]))
        return raw, ex["best"], ex["z_at_best"], ex["excess"], A.shape[0]

    out = {}
    rows = []
    for f in args.classical:
        z = np.load(f)
        for k in z.files:
            M = z[k]
            if M.ndim != 2 or M.shape != (T, P):
                continue
            raw, mt, mz, ex, nl = both(M)
            out[k] = dict(raw=raw, matched=mt, z=mz, excess=ex, kind="classical")
            rows.append((k, "classical", raw, mt, mz, ex, nl))
            print(f"  {k:14s} raw {raw:.4f} | matched {mt:.4f} (z={mz:+.2f}) excess {ex:+.4f}", flush=True)

    if args.mats:
        for f in sorted(glob.glob(os.path.join(args.mats, "*.npz"))):
            lbl = os.path.basename(f)[:-4]
            z = np.load(f)
            for probe in ("attention", "ffn", "cosine"):
                if probe not in z:
                    continue
                A = z[probe]; A = A[None] if A.ndim == 2 else A
                raw, mt, mz, ex, nl = both(None, A)
                nm = f"{lbl}:{probe}"
                out[nm] = dict(raw=raw, matched=mt, z=mz, excess=ex, kind="model", layers=nl)
                rows.append((nm, "model", raw, mt, mz, ex, nl))
                print(f"  {nm:28s} raw {raw:.4f} | matched {mt:.4f} (z={mz:+.2f}) excess {ex:+.4f}",
                      flush=True)

    print(f"\n{'method':<30}{'kind':<11}{'RAW AUROC':>11}{'matched':>10}{'excess':>10}")
    for nm, kind, raw, mt, mz, ex, nl in sorted(rows, key=lambda r: -r[2]):
        print(f"{nm:<30}{kind:<11}{raw:>11.4f}{mt:>10.4f}{ex:>+10.4f}")
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
