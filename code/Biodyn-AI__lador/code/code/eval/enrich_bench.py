"""Perturbation ENRICHMENT benchmark — every model, both cell lines, on one honest metric.

WHY NOT AUROC. Per-TF AUROC of a SPARSE BINARY predictor is mechanically pinned near 0.5 (its ceiling
for DoRothEA A is 0.5070, not 1.0), which is how "no curated database predicts perturbation" got
registered and then retracted. The metric here has no such ceiling and puts a continuous probe and a
binary database on the same footing:

    of the (TF, gene) pairs a method NOMINATES, what fraction land in the top decile of |dE| for
    their own TF?   null = 10%.   fold = observed / 10%.

K is swept because the answer depends on it: a method can be good at the head of the ranking and bad
in the tail, or the reverse. `matched` gives each method exactly as many picks per TF as DoRothEA A
has MEASURED targets for that TF, which is the only like-for-like comparison against the database.

Bootstrap is over PAIRS within the pooled set; the per-TF variant is reported too because pairs from
one TF are not independent.
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import adjacency, load_mat, zrows, fit_weights  # noqa: E402
from perturb_residual import load_replogle  # noqa: E402
from db_perturb import load_omnipath  # noqa: E402


def response_top(replogle_dir, line):
    f = os.path.join(replogle_dir, "rpe1_normalized_bulk_01.h5ad" if line == "rpe1"
                     else "K562_gwps_normalized_bulk_01.h5ad")
    X, genes, pert = load_replogle(f)
    by = defaultdict(list)
    for i, p in enumerate(pert):
        by[p].append(i)
    names = sorted(by)
    R = np.array([X[np.array(by[p])].mean(0) for p in names]); del X
    gpos = {g: j for j, g in enumerate(genes)}
    for i, p in enumerate(names):
        if p in gpos:
            R[i, gpos[p]] = np.nan            # self-knockdown is not regulation
    TOP = np.zeros(R.shape, bool)
    for i in range(R.shape[0]):
        v = np.abs(R[i]); ok = np.isfinite(v)
        if ok.sum() < 200:
            continue
        TOP[i, np.flatnonzero(ok)] = v[ok] >= np.quantile(v[ok], 0.90)
    return TOP, names, genes, gpos


def boot(v, rng, B=2000):
    v = np.asarray(v, float)
    if len(v) < 50:
        return float("nan"), float("nan"), float("nan")
    bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(B)])
    return float(v.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replogle", required=True); ap.add_argument("--lines", default="k562,rpe1")
    ap.add_argument("--prep", required=True); ap.add_argument("--fit-prep", required=True)
    ap.add_argument("--spec", nargs="+", required=True, help="label=key=path (layered or 2-D)")
    ap.add_argument("--fit-spec", nargs="+", default=[], help="label=key=path on the FIT tissue")
    ap.add_argument("--dorothea-lv", required=True)
    ap.add_argument("--ks", default="20,100,500")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    Ad, COEX, tfs, pool = adjacency(args.prep)
    ti = {t: i for i, t in enumerate(tfs)}
    Afit, _, _, _ = adjacency(args.fit_prep)
    fit_rows = [r for r in range(Afit.shape[0]) if 20 <= Afit[r].sum() <= Afit.shape[1] - 20]
    fitmap = {}
    for s in args.fit_spec:
        lab, key, path = s.split("=", 2)
        fitmap[lab] = (key, path)

    SC = {"co-expression": np.abs(COEX)}
    for s in args.spec:
        lab, key, path = s.split("=", 2)
        M = load_mat(path, key)
        if M is None:
            print(f"[skip] {lab}: {path} absent", flush=True); continue
        if M.ndim == 2:
            SC[lab] = np.nan_to_num(M).astype(np.float32)
        else:
            if lab not in fitmap:
                print(f"[skip] {lab}: layered but no --fit-spec", flush=True); del M; continue
            fk, fp = fitmap[lab]
            Mf = load_mat(fp, fk)
            if Mf is None or Mf.shape[0] != M.shape[0]:
                print(f"[skip] {lab}: fit matrix missing/mismatched", flush=True); del M; continue
            w, _ = fit_weights(Mf, Afit, fit_rows, rng); del Mf
            SC[lab] = np.tensordot(w, zrows(M, np.arange(M.shape[1])), axes=(0, 0))
        del M
        print(f"[load] {lab}  {SC[lab].shape}", flush=True)
    SC["random"] = rng.random(SC["co-expression"].shape).astype(np.float32)

    dA = load_omnipath(args.dorothea_lv, level_filter="A")
    KS = [int(x) for x in args.ks.split(",")]
    out = {}
    for line in args.lines.split(","):
        TOP, names, genes, gpos = response_top(args.replogle, line)
        ridx = {p: i for i, p in enumerate(names)}
        shared = [g for g in pool if g in gpos]
        cm = np.array([pool.index(g) for g in shared]); cr = np.array([gpos[g] for g in shared])
        sset = set(shared)
        tl = [p for p in names if p in ti]
        print(f"\n=== {line.upper()} — {len(tl)} perturbed TFs, {len(shared)} shared genes ===",
              flush=True)
        print(f"{'method':<26}{'K':>8}{'pairs':>9}{'%top':>8}{'fold':>7}{'95% CI pair':>16}"
              f"{'fold(perTF)':>13}{'95% CI TF':>16}")
        print("-" * 103)
        # DoRothEA A reference
        for lab, sel in [("DoRothEA A (ref)", None)] + [(k, k) for k in SC]:
            for K in (["matched"] + KS if lab != "DoRothEA A (ref)" else ["matched"]):
                hits, per_tf = [], []
                for p in tl:
                    i = ridx[p]; g = ti[p]
                    n_a = len(dA.get(p, set()) & sset)
                    if lab == "DoRothEA A (ref)":
                        if n_a < 1:
                            continue
                        idx = np.array([k for k, x in enumerate(shared) if x in dA[p]])
                    else:
                        kk = n_a if K == "matched" else K
                        if kk < 1 or (K == "matched" and n_a < 1):
                            continue
                        idx = np.argsort(-SC[sel][g, cm])[:kk]
                    if len(idx) == 0:
                        continue
                    h = TOP[i, cr[idx]]
                    hits += h.tolist(); per_tf.append(h.mean())
                if len(hits) < 50:
                    continue
                m, lo, hi = boot(np.array(hits, float), rng)
                mt, lot, hit = boot(np.array(per_tf, float), rng)
                print(f"{lab:<26}{str(K):>8}{len(hits):>9,}{m*100:>7.2f}%{m/0.10:>7.2f}"
                      f"{f' [{lo/0.10:.2f},{hi/0.10:.2f}]':>16}{mt/0.10:>13.2f}"
                      f"{f' [{lot/0.10:.2f},{hit/0.10:.2f}]':>16}", flush=True)
                out.setdefault(line, {}).setdefault(lab, {})[str(K)] = dict(
                    n=len(hits), fold=m / 0.10, ci=[lo / 0.10, hi / 0.10],
                    fold_pertf=mt / 0.10, ci_pertf=[lot / 0.10, hit / 0.10])
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print(f"\nnull = 10% in top decile, fold 1.00\nwrote {args.out}")


if __name__ == "__main__":
    main()
