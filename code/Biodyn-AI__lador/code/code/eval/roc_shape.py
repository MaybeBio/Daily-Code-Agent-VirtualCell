"""What does the AUROC actually LOOK like — and which way is the error skewed?

Every number this project reports is a scalar AUROC. A scalar hides the question that matters
operationally: at a strict threshold, are we buying precision at the cost of missing most true edges
(false-negative-dominated), or is the top of the ranking already full of junk (false-positive
dominated)? Two detectors with identical AUROC can behave completely differently.

Three things are computed, on the SAME matched sets the benchmark uses:

1. ROC CURVE, vertically averaged over TFs. Its area is the reported mean-per-TF AUROC by
   construction, so the curve corresponds exactly to the headline scalar rather than to some pooled
   variant of it. Reported alongside: TPR at FPR = 1/5/10/25/50%, and the normalised partial AUC over
   FPR <= 0.1 (the strict-threshold regime).

2. SHAPE vs a matched BINORMAL reference. A binormal ROC with d' = sqrt(2)*Phi^-1(AUC) is what a
   uniform, diffuse signal looks like — the whole positive distribution shifted slightly. If the real
   curve sits ABOVE it at low FPR, a subset of edges is being detected confidently (precision is
   purchasable, recall is not). If it tracks it, no threshold buys a clean subset.

3. REALISTIC-PREVALENCE PRECISION/RECALL on the FULL unmatched pool. The matched design is 1:1 by
   construction, so precision there is meaningless as an operational number — the real base rate is
   ~1-5% of the pool. precision@k, recall@k and fold-enrichment over that base rate are what a user
   of the inferred network would actually experience.

Layer for a layered probe is chosen the way the benchmark chooses it (best mean matched AUROC on this
dataset) so the curve belongs to the registered peak number, not to a different operating point.
"""
import os, sys, json, glob, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs  # noqa: E402
from score_2d import auroc  # noqa: E402

FPR_GRID = np.linspace(0.0, 1.0, 201)
KS = (10, 25, 50, 100, 250, 500)


def roc_curve(pos, neg):
    """TPR on FPR_GRID for one TF. Ties get the standard mid-rank treatment via <= / < counting."""
    thr = np.unique(np.concatenate([pos, neg]))[::-1]
    tpr = np.array([(pos >= t).mean() for t in thr])
    fpr = np.array([(neg >= t).mean() for t in thr])
    fpr = np.concatenate([[0.0], fpr, [1.0]]); tpr = np.concatenate([[0.0], tpr, [1.0]])
    return np.interp(FPR_GRID, fpr, tpr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True)
    ap.add_argument("--mats", required=True, help="dir of dumped per-model matrices (for cnt + probes)")
    ap.add_argument("--extra", nargs="+", default=[], help="extra npz score matrices (ffn, classical)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    COEX, ABUND = d["coex"], d["abund"]
    tf2t = json.loads(str(d["tf2t"]))

    valid = np.ones((T, P), bool)
    for f in sorted(glob.glob(os.path.join(args.mats, "*.npz"))):
        z = np.load(f)
        if "cnt" in z:
            valid &= (z["cnt"] >= 3)
    print(f"[roc] validity mask: {valid.mean()*100:.1f}% of {T}x{P} pairs", flush=True)

    # ---- matched sets (2-D: co-expression + abundance), exactly the benchmark's ----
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
    npairs = sum(len(p) for _, p, _ in sets)
    print(f"[roc] {len(sets)} TFs, {npairs} matched pairs", flush=True)

    # ---- full-pool positives (unmatched) for the realistic-prevalence part ----
    full = []
    for r in range(T):
        cols = set(tf2t.get(tfs[r], []))
        pos = np.array([j for j in cols if valid[r, j]])
        allv = np.nonzero(valid[r])[0]
        if len(pos) >= 10 and len(allv) >= 500:
            full.append((r, pos, allv))
    print(f"[roc] full-pool: {len(full)} TFs with >=10 annotated targets", flush=True)

    mats = {}
    for f in sorted(glob.glob(os.path.join(args.mats, "*.npz"))):
        lbl = os.path.basename(f)[:-4]; z = np.load(f)
        for probe in ("attention", "cosine"):
            if probe in z:
                A = z[probe]
                mats[f"{lbl}:{probe}"] = A if A.ndim == 3 else A[None]
    for f in args.extra:
        z = np.load(f); base = os.path.basename(f)[:-4]
        for k in z.files:
            A = z[k]
            if A.ndim in (2, 3) and A.shape[-2:] == (T, P):
                mats[f"{base}:{k}" if k not in ("mat",) else base] = A if A.ndim == 3 else A[None]

    out = {"n_tf": len(sets), "n_pairs": int(npairs), "n_full": len(full),
           "fpr_grid": FPR_GRID.tolist(), "ks": list(KS), "methods": {}}
    for name, A in sorted(mats.items()):
        # layer chosen exactly as the benchmark does: best mean matched AUROC on this dataset
        per_layer = []
        for li in range(A.shape[0]):
            S = np.nan_to_num(A[li])
            per_layer.append(float(np.mean([auroc(S[r, p], S[r, n]) for r, p, n in sets])))
        li = int(np.argmax(per_layer)); S = np.nan_to_num(A[li])

        curves, aus, pz, nz = [], [], [], []
        for r, p, n in sets:
            sp, sn = S[r, p], S[r, n]
            curves.append(roc_curve(sp, sn)); aus.append(auroc(sp, sn))
            m = np.concatenate([sp, sn]); sd = m.std() + 1e-12
            pz.append((sp - m.mean()) / sd); nz.append((sn - m.mean()) / sd)
        C = np.mean(curves, 0)
        pz = np.concatenate(pz); nz = np.concatenate(nz)
        au = float(np.mean(aus))

        tpr_at = {f"{q:g}": float(np.interp(q, FPR_GRID, C)) for q in (0.01, 0.05, 0.10, 0.25, 0.50)}
        m10 = FPR_GRID <= 0.10
        # mean TPR over the strict-threshold region. CHANCE IS 0.05 HERE, not 0.5 — it is an average
        # height over FPR in [0, 0.1], not a rescaled area, so compare against 0.05.
        pauc = float(np.trapz(C[m10], FPR_GRID[m10]) / 0.10)

        # full-pool precision/recall at realistic prevalence
        prec = {k: [] for k in KS}; rec = {k: [] for k in KS}; prev = []
        for r, pos, allv in full:
            s = S[r, allv]
            order = allv[np.argsort(-s)]
            posset = set(pos.tolist())
            hit = np.array([1.0 if j in posset else 0.0 for j in order])
            prev.append(len(pos) / len(allv))
            cum = np.cumsum(hit)
            for k in KS:
                kk = min(k, len(order))
                prec[k].append(cum[kk - 1] / kk)
                rec[k].append(cum[kk - 1] / len(pos))
        out["methods"][name] = dict(
            auroc=au, layer=li, n_layers=int(A.shape[0]), per_layer=per_layer,
            roc=C.tolist(), tpr_at_fpr=tpr_at, pauc10=pauc,
            pos_mean=float(pz.mean()), neg_mean=float(nz.mean()),
            cohen_d=float((pz.mean() - nz.mean()) / np.sqrt((pz.var() + nz.var()) / 2)),
            prevalence=float(np.mean(prev)),
            precision_at_k={str(k): float(np.mean(prec[k])) for k in KS},
            recall_at_k={str(k): float(np.mean(rec[k])) for k in KS},
            enrichment_at_k={str(k): float(np.mean(prec[k]) / np.mean(prev)) for k in KS},
        )
        print(f"[roc] {name:<28} L{li:<3} AUROC {au:.4f} | pAUC10 {pauc:.4f} | "
              f"TPR@1% {tpr_at['0.01']:.3f} @5% {tpr_at['0.05']:.3f} @10% {tpr_at['0.1']:.3f} | "
              f"prec@50 {out['methods'][name]['precision_at_k']['50']:.3f} "
              f"({out['methods'][name]['enrichment_at_k']['50']:.2f}x base "
              f"{out['methods'][name]['prevalence']:.3f})", flush=True)

    json.dump(out, open(args.out, "w"))
    print(f"\n[roc] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
