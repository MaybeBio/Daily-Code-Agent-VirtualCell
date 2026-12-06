"""Held-out CAUSAL validation on the FULL Replogle screens (K562 genome-wide + RPE1).

The earlier 201-perturbation subset gave 11 usable TFs, mostly core transcription machinery, and every
method landed at chance — an uninformative null. These screens give 625 TFs (K562) and 148 (RPE1),
overwhelmingly genuine sequence-specific factors, so the test finally has power to resolve something.

PRE-REGISTERED PROTOCOL (fixed before looking at any result, matching the earlier run):
  * layer for each layered probe is imported from the DoRothEA benchmark — never chosen on Replogle
  * positives = genes in the top decile of |knockdown effect| for that TF
  * negatives = matched on the SCREEN'S OWN co-expression and abundance (not the inference tissue)
  * every method supplies a TF x target score matrix and is scored identically
  * bootstrap over TFs for the CI; TFs are the replicates, not edges

The bulk files are per-perturbation pseudobulk. `fold_expr` / the expression matrix is already
relative to controls, so the knockdown effect is read directly rather than recomputed from cells.
"""
import os, sys, json, glob, argparse
import numpy as np, h5py
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED, matched_pairs  # noqa: E402
from score_2d import auroc  # noqa: E402


def load_bulk(path):
    with h5py.File(path, "r") as f:
        cats = [x.decode() if isinstance(x, bytes) else str(x)
                for x in f["var"]["__categories"]["gene_name"][:]]
        var = [cats[i] for i in f["var"]["gene_name"][:]]
        gt = [x.decode() if isinstance(x, bytes) else str(x) for x in f["obs"]["gene_transcript"][:]]
        X = f["X"]
        M = X[:].astype(np.float32) if not isinstance(X, h5py.Group) else None
        if M is None:
            ip = X["indptr"][:]; idx = X["indices"][:]; dat = X["data"][:]
            M = np.zeros((len(gt), len(var)), np.float32)
            for i in range(len(gt)):
                a, b = int(ip[i]), int(ip[i + 1])
                M[i, idx[a:b]] = dat[a:b]
    pert = np.array([s.split("_")[1] if s.count("_") >= 3 else s for s in gt])
    ctrl = np.array(["non-targeting" in s or s.startswith("control") for s in gt])
    return M, var, pert, ctrl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--mats", required=True)
    ap.add_argument("--classical", nargs="+", default=[])
    ap.add_argument("--bulk", required=True); ap.add_argument("--name", required=True)
    ap.add_argument("--top-frac", type=float, default=0.10)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    col = {g: j for j, g in enumerate(pool)}; row = {t: i for i, t in enumerate(tfs)}
    COEXd, ABUNDd = d["coex"], d["abund"]
    tf2t = json.loads(str(d["tf2t"]))

    M, var, pert, isctrl = load_bulk(args.bulk)
    vcol = {g: j for j, g in enumerate(var)}
    print(f"[pf] {args.name}: {M.shape} | {isctrl.sum()} controls", flush=True)
    # the bulk matrices contain inf entries (~0.01%); they propagate NaN through the z-scoring and
    # silently wipe out every TF's matched set. Drop non-finite genes before anything else.
    finite_gene = np.isfinite(M).all(0)
    usable = [g for g in pool if g in vcol and finite_gene[vcol[g]]]
    ui = np.array([vcol[g] for g in usable]); uc = np.array([col[g] for g in usable])
    print(f"[pf] dropped {int((~finite_gene).sum())} genes with non-finite values", flush=True)
    Ctrl = M[isctrl][:, ui] if isctrl.sum() >= 5 else M[:, ui]
    ab = np.log1p(np.abs(Ctrl).mean(0) * 1e3)
    Cz = (Ctrl - Ctrl.mean(0)) / (Ctrl.std(0) + 1e-8)
    ptfs = [t for t in tfs if t in set(pert) and t in vcol]
    print(f"[pf] {len(usable)} usable genes | {len(ptfs)} perturbed TFs", flush=True)

    # knockdown effect per TF, z-scored across genes (bulk is already control-relative)
    base = M[isctrl][:, ui].mean(0) if isctrl.sum() >= 5 else M[:, ui].mean(0)
    SETS = {}
    for t in ptfs:
        sel = pert == t
        eff = M[sel][:, ui].mean(0) - base
        eff = (eff - eff.mean()) / (eff.std() + 1e-8)
        de = np.abs(eff)
        thr = np.quantile(de, 1 - args.top_frac)
        pl = np.nonzero(de >= thr)[0]; nl = np.nonzero(de < thr)[0]
        if len(pl) < 5 or len(nl) < 5:
            continue
        uidx = {g: i for i, g in enumerate(usable)}
        tv = Ctrl[:, uidx[t]] if t in uidx else None
        if tv is None or tv.std() < 1e-8:
            cox = np.zeros(len(usable))
        else:
            tz = (tv - tv.mean()) / (tv.std() + 1e-8)
            cox = (tz @ Cz) / len(tz)
        pr = matched_pairs(cox[pl], cox[nl], list(pl), list(nl), ab[pl], ab[nl])
        if len(pr) >= 5:
            SETS[t] = ([a for a, _ in pr], [b for _, b in pr])
    print(f"[pf] {len(SETS)} TFs with usable matched sets", flush=True)

    mats = {}
    for f2 in sorted(glob.glob(os.path.join(args.mats, "*.npz"))):
        lbl = os.path.basename(f2)[:-4]; z = np.load(f2)
        for probe in ("ffn", "attention", "cosine"):
            if probe in z:
                A = z[probe]
                mats[f"{lbl}:{probe}"] = (A, None) if A.ndim == 2 else (None, A)
    for f2 in args.classical:
        z = np.load(f2)
        for k in z.files:
            if z[k].ndim == 2 and z[k].shape == (T, P):
                nm = os.path.basename(f2).split(".")[0] if k == "mat" else k
                mats[nm] = (z[k], None)

    # layer fixed on DoRothEA — never on Replogle
    vad = np.ones((T, P), bool)
    for f2 in glob.glob(os.path.join(args.mats, "*.npz")):
        vad &= (np.load(f2)["cnt"] >= 3)
    bsets = []
    for r2 in range(T):
        cols = set(tf2t.get(tfs[r2], []))
        p2 = [j for j in cols if vad[r2, j]]; n2 = [j for j in range(P) if j not in cols and vad[r2, j]]
        if len(p2) < 3 or len(n2) < 3: continue
        pr2 = matched_pairs(COEXd[r2, p2], COEXd[r2, n2], p2, n2, ABUNDd[p2], ABUNDd[n2])
        if len(pr2) >= 3:
            bsets.append((r2, np.array([a for a, _ in pr2]), np.array([b for _, b in pr2])))
    FIXED = {}
    for nm, (fl, ly) in mats.items():
        if ly is None: continue
        best_v, best_li = -1, 0
        for li in range(ly.shape[0]):
            S2 = np.nan_to_num(ly[li])
            v2 = float(np.mean([auroc(S2[r2, a], S2[r2, b]) for r2, a, b in bsets]))
            if v2 > best_v: best_v, best_li = v2, li
        FIXED[nm] = best_li
        print(f"[pf] {nm}: layer L{best_li} (DoRothEA {best_v:.4f})", flush=True)

    rng = np.random.default_rng(SEED)
    res = {}
    tl = list(SETS)
    for nm, (fl, ly) in mats.items():
        S = np.nan_to_num(ly[FIXED[nm]]) if ly is not None else np.nan_to_num(fl)
        aus = []
        for t in tl:
            pp, nn = SETS[t]; s = S[row[t], uc]
            aus.append(auroc(s[pp], s[nn]))
        a_ = np.array(aus)
        bs = np.array([a_[rng.integers(0, len(a_), len(a_))].mean() for _ in range(5000)])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        res[nm] = dict(auroc=float(a_.mean()), lo=float(lo), hi=float(hi), n_tf=len(a_))
    print(f"\n{args.name}: {len(tl)} TFs")
    print(f"{'method':<30}{'AUROC':>9}{'95% CI':>21}")
    for k, v in sorted(res.items(), key=lambda x: -x[1]["auroc"]):
        print(f"{k:<30}{v['auroc']:>9.4f}  [{v['lo']:.4f}, {v['hi']:.4f}]"
              f"{'  *' if v['lo'] > 0.5 else ''}")
    json.dump(res, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
