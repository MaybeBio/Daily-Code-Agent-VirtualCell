"""Paired head-to-head with bootstrap CIs: is the gap between the top models real?

Point estimates cannot answer "is A better than B" — this does it properly:

  * PAIRED. All models are scored on the SAME TFs and the SAME matched pairs (validity = AND over
    every model's coverage), so each bootstrap resample perturbs all models identically. A paired
    comparison is far more powerful than comparing two independent AUROCs.
  * SELECTION INSIDE THE RESAMPLE. Each model's headline is a max over probes and layers. If you
    select once on the full data and then bootstrap, the CI is too narrow and the winner is locked in.
    Here the argmax is recomputed within every resample, so the reported interval includes the
    selection variability.
  * DEPTH-FAIR. Each probe keeps its own E[best of N | null] correction, so a 24-layer model does not
    beat a 12-layer one just by having more draws.

The bootstrap unit is the TF, because the reported AUROC is a mean over per-TF AUROCs — TFs are the
independent replicates, not gene pairs (pairs within a TF share its matched set).
"""
import os, sys, json, argparse, glob
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED, matched_pairs  # noqa: E402
from score_2d import auroc, score  # noqa: E402

NBOOT = 5000


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--mats", required=True)
    ap.add_argument("--out", default="bootstrap_h2h.json")
    args = ap.parse_args()

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    tf2t = {tfs.index(k): v for k, v in json.loads(str(d["tf2t"])).items() if k in tfs}
    COEX, ABUND = d["coex"], d["abund"]
    T, P = len(tfs), len(pool)

    models = {}
    for f in sorted(glob.glob(os.path.join(args.mats, "*.npz"))):
        models[os.path.basename(f)[:-4]] = np.load(f)
    print(f"[h2h] models: {list(models)}", flush=True)

    # ---- COMMON validity: only pairs every model actually covers, so the test is truly paired ----
    va = np.ones((T, P), bool)
    for lbl, z in models.items():
        va &= (z["cnt"] >= 3)
    print(f"[h2h] common valid pairs: {va.sum():,} "
          f"(per-model: {[int((z['cnt']>=3).sum()) for z in models.values()]})", flush=True)

    # ---- fixed 2-D matched sets on the common mask ----
    sets = []
    for r in range(T):
        cols = set(tf2t.get(r, []))
        pos = [j for j in cols if va[r, j]]
        neg = [j for j in range(P) if j not in cols and va[r, j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        pr = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg, ABUND[pos], ABUND[neg])
        if len(pr) >= 3:
            sets.append((r, np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
    nTF = len(sets)
    print(f"[h2h] {nTF} TFs scored (paired across all models)", flush=True)

    # ---- per-TF AUROC for every (model, probe, layer), plus that probe's null-max correction ----
    rng = np.random.default_rng(SEED)
    comp = {}          # (model, probe) -> (perTF matrix [nlayer, nTF], null_max)
    for lbl, z in models.items():
        for probe in ("attention", "ffn", "cosine"):
            if probe not in z:
                continue
            A = z[probe]
            A = A[None] if A.ndim == 2 else A
            M = np.zeros((A.shape[0], nTF))
            for li in range(A.shape[0]):
                S = np.nan_to_num(A[li])
                for i, (r, pp, nn) in enumerate(sets):
                    M[li, i] = auroc(S[r, pp], S[r, nn])
            # null sd from a permutation test on the best layer -> E[best of N]
            best = int(np.argmax(M.mean(1)))
            st = score(np.nan_to_num(A[best]), sets, rng)
            sd = st["null_sd"]; mu = st["null_mean"]
            nmax = float(np.mean(rng.normal(mu, sd, (20000, A.shape[0])).max(1)))
            comp[(lbl, probe)] = (M, nmax)
            print(f"  {lbl:22s} {probe:10s} layers={A.shape[0]:2d} "
                  f"best={M.mean(1).max():.4f} nullmax={nmax:.4f} "
                  f"excess={M.mean(1).max()-nmax:+.4f}", flush=True)

    # ---- bootstrap over TFs; argmax over probes AND layers recomputed inside each resample ----
    labels = sorted(models)
    boot = {l: np.zeros(NBOOT) for l in labels}
    brng = np.random.default_rng(SEED)
    idx_all = brng.integers(0, nTF, size=(NBOOT, nTF))
    for b in range(NBOOT):
        ix = idx_all[b]
        for l in labels:
            best = -9.0
            for (ml, probe), (M, nmax) in comp.items():
                if ml != l:
                    continue
                v = M[:, ix].mean(1).max() - nmax
                best = max(best, v)
            boot[l][b] = best

    out = {"n_tf": nTF, "n_boot": NBOOT, "per_model": {}, "pairwise": {}}
    print(f"\n{'model':<24}{'excess':>9}{'95% CI':>22}")
    for l in labels:
        lo, hi = np.percentile(boot[l], [2.5, 97.5])
        out["per_model"][l] = dict(mean=float(boot[l].mean()), lo=float(lo), hi=float(hi))
        print(f"{l:<24}{boot[l].mean():>+9.4f}   [{lo:+.4f}, {hi:+.4f}]")
    print(f"\n{'pair':<44}{'Δ':>9}{'95% CI':>22}{'P(A>B)':>9}")
    for i, a in enumerate(labels):
        for bl in labels[i + 1:]:
            dif = boot[a] - boot[bl]
            lo, hi = np.percentile(dif, [2.5, 97.5])
            p = float((dif > 0).mean())
            sig = "  SIGNIFICANT" if (lo > 0 or hi < 0) else "  n.s."
            out["pairwise"][f"{a} vs {bl}"] = dict(delta=float(dif.mean()), lo=float(lo),
                                                   hi=float(hi), p_a_gt_b=p)
            print(f"{a+' vs '+bl:<44}{dif.mean():>+9.4f}   [{lo:+.4f}, {hi:+.4f}]{p:>9.3f}{sig}")
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
