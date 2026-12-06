"""Score MODELS against a scPerturb perturbation dataset, with the dataset's CEILING quoted.

Why this exists: perturb_residual.py and enrich_bench.py are hardcoded to the Replogle bulk files,
whose response barely reproduces (K562 ceiling ~0.09). Every model-vs-perturbation number in this
project came from that. netdb_perturb.load_perturb() already returns (R, RESID, genes, perts,
ceiling) for any registered scPerturb dataset, so this reuses it and adds the model arm.

REPORTING RULE: an AUROC is meaningless here without the ceiling beside it. 0.55 against a ceiling of
0.09 is noise; 0.55 against 0.80 is a real effect. Both columns are printed together, always.

Two readouts, because they disagree and both are real:
  AUROC   whole-ranking separation of big responders from small, per perturbed TF
  fold@K  of the model's top-K nominated targets, what fraction land in the top decile of |dE|
"""
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED                                       # noqa: E402
from replicate_score import adjacency, load_mat, zrows, fit_weights  # noqa: E402
from netdb_perturb import DATASETS, load_perturb                   # noqa: E402
from perturb_residual import auroc, cboot                          # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True, choices=sorted(DATASETS))
    ap.add_argument("--prep", required=True)
    ap.add_argument("--spec", nargs="+", required=True, help="label=key=path")
    ap.add_argument("--ks", default="20,100")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    # NOTE netdb_perturb.load_perturb's DOCSTRING says it returns 5 values; the code returns 6
    # (trailing r_half, the split-half correlation the ceiling is derived from). Unpack defensively.
    _lp = load_perturb(DATASETS[args.dataset])
    R, RESID, genes, perts, ceiling = _lp[:5]
    r_half = _lp[5] if len(_lp) > 5 else float("nan")
    gpos = {g: j for j, g in enumerate(genes)}
    print(f"[data] {args.dataset}: {len(perts)} perturbations x {len(genes)} genes | "
          f"split-half r={r_half:.4f} -> CEILING ~{ceiling:.3f}", flush=True)

    A, COEX, tfs, pool = adjacency(args.prep)
    ti = {t: i for i, t in enumerate(tfs)}
    shared = [g for g in pool if g in gpos]
    cm = np.array([pool.index(g) for g in shared]); cr = np.array([gpos[g] for g in shared])
    tl = [p for p in perts if p in ti]
    print(f"[map ] {len(shared)} shared genes | {len(tl)} perturbed genes that are TFs in the prep",
          flush=True)
    if len(tl) < 5:
        print("[abort] too few perturbed TFs in the prep"); return
    pidx = {p: i for i, p in enumerate(perts)}

    SC = {"co-expression": np.abs(COEX), "random": rng.random((len(tfs), len(pool)))}
    for s in args.spec:
        lab, key, path = s.split("=", 2)
        M = load_mat(path, key)
        if M is None:
            print(f"[skip] {lab}: {path} absent", flush=True); continue
        if M.ndim == 3:
            w, _ = fit_weights(M, A, [r for r in range(A.shape[0])
                                      if 20 <= A[r].sum() <= A.shape[1] - 20], rng)
            SC[lab] = np.tensordot(w, zrows(M, np.arange(M.shape[1])), axes=(0, 0))
        else:
            SC[lab] = np.nan_to_num(M).astype(np.float32)
        del M
        print(f"[load] {lab}", flush=True)

    KS = [int(x) for x in args.ks.split(",")]
    out = {"ceiling": float(ceiling), "n_tf": len(tl)}
    hdr = f"{'method':<24}{'AUROC raw':>22}{'AUROC resid':>22}" + "".join(f"{'fold@'+str(k):>10}" for k in KS)
    print("\n" + hdr); print("-" * len(hdr))
    for lab, S in SC.items():
        raw, res, folds = [], [], {k: [] for k in KS}
        for p in tl:
            i = pidx[p]; g = ti[p]
            v = np.abs(R[i, cr]); rr = RESID[i, cr]
            ok = np.isfinite(v) & np.isfinite(rr)
            if ok.sum() < 200:
                continue
            idx = np.flatnonzero(ok); s_all = S[g, cm]
            for arr, acc in ((v[ok], raw), (rr[ok], res)):
                hi = np.quantile(arr, 0.90); lo = np.quantile(arr, 0.50)
                acc.append(auroc(s_all[idx][arr >= hi], s_all[idx][arr <= lo]))
            top = v[ok] >= np.quantile(v[ok], 0.90)
            order = idx[np.argsort(-s_all[idx])]
            for k in KS:
                sel = order[:k]
                folds[k] += (np.abs(R[i, cr[sel]]) >= np.quantile(v[ok], 0.90)).tolist()
        m1, l1, h1, n = cboot(raw, rng); m2, l2, h2, _ = cboot(res, rng)
        fs = []
        for k in KS:
            f = np.array(folds[k], float)
            fs.append(f.mean() / 0.10 if len(f) else np.nan)
        print(f"{lab:<24}{f'{m1:.4f} [{l1:.4f},{h1:.4f}]':>22}"
              f"{f'{m2:.4f} [{l2:.4f},{h2:.4f}]':>22}" + "".join(f"{x:>10.2f}" for x in fs))
        out[lab] = dict(raw=[m1, l1, h1], resid=[m2, l2, h2],
                        folds={str(k): float(v) for k, v in zip(KS, fs)}, n=n)
    print(f"\nCEILING for any method on this dataset: ~{ceiling:.3f}  "
          f"(an AUROC without this number is not interpretable)")
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
