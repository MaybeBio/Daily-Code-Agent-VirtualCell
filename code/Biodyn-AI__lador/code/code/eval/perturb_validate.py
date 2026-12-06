"""Held-out CAUSAL validation: does the INFERRED network predict CRISPRi knockdown effects?

Everything so far scored inferred edges against a literature edge list (DoRothEA/TRRUST) — an
association test against an annotation. This is different: take the network our probe outputs and ask
whether knocking the TF down actually moves the predicted targets, in data no model ever saw
(Replogle K562 CRISPRi, 14k cells, 201 perturbations, 6k non-targeting controls).

The evaluated object is the EDGE SCORE MATRIX, not a model forward pass — so foundation models,
co-expression and GENIE3 all compete on identical terms: each supplies a TF x target score, and we
ask how well it ranks genes by their measured knockdown response.

Readout per perturbed TF g:
    DE_h = ( mean_perturbed(h) - mean_control(h) ) / pooled_sd     (per measured gene h)
    positives = genes in the top decile of |DE|   (i.e. genes the knockdown actually moved)
    negatives = matched to those positives on K562 co-expression AND abundance
    score     = the method's edge score for (g, h)
    -> AUROC per TF, averaged over TFs.

Matching statistics come from the K562 CONTROL cells, not from the inference data — otherwise
abundance in a different tissue would leak in.
"""
import os, sys, json, glob, argparse
from collections import defaultdict
import numpy as np, h5py
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED, matched_pairs  # noqa: E402
from score_2d import auroc  # noqa: E402

REP = ("/Volumes/Crucial X6/MacBook/Code/biomi_automation/projects/biotensor/"
       "data/state_st_activations/replogle_k562_st_subset.h5ad")


def load_replogle():
    with h5py.File(REP, "r") as f:
        var = [x.decode() if isinstance(x, bytes) else str(x) for x in f["var"]["gene_name_index"][:]]
        gcat = [c.decode() if isinstance(c, bytes) else str(c) for c in f["obs"]["gene"]["categories"][:]]
        gcode = f["obs"]["gene"]["codes"][:]
        tcat = [c.decode() if isinstance(c, bytes) else str(c) for c in f["obs"]["transcript"]["categories"][:]]
        tcode = f["obs"]["transcript"]["codes"][:]
        X = f["X"]
        n = len(gcode)
        if isinstance(X, h5py.Group):
            ip = X["indptr"][:]; idx = X["indices"][:]; dat = X["data"][:]
            M = np.zeros((n, len(var)), np.float32)
            for i in range(n):
                a, b = int(ip[i]), int(ip[i + 1])
                M[i, idx[a:b]] = dat[a:b]
        else:
            M = X[:].astype(np.float32)
    pert = np.array([gcat[c] for c in gcode])
    is_ctrl = np.array([tcat[c] == "non-targeting" for c in tcode])
    tot = M.sum(1, keepdims=True); tot[tot == 0] = 1
    M = np.log1p(M / tot * 1e4)
    return M, var, pert, is_ctrl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--mats", required=True)
    ap.add_argument("--classical", nargs="+", default=[])
    ap.add_argument("--layer-pick", default="best", help="which layer of a layered probe to use")
    ap.add_argument("--top-frac", type=float, default=0.10)
    ap.add_argument("--out", default="perturb_validation.json")
    args = ap.parse_args()

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    col = {g: j for j, g in enumerate(pool)}; row = {t: i for i, t in enumerate(tfs)}

    M, var, pert, is_ctrl = load_replogle()
    vcol = {g: j for j, g in enumerate(var)}
    ctrl = M[is_ctrl]
    print(f"[pv] replogle {M.shape}, {is_ctrl.sum()} control cells, "
          f"{len(set(pert))-1} perturbations", flush=True)

    # genes usable: measured in K562 AND in our inference pool
    usable = [g for g in pool if g in vcol]
    ui = np.array([vcol[g] for g in usable]); uc = np.array([col[g] for g in usable])
    # matching stats from the K562 CONTROL cells only
    C = ctrl[:, ui]
    ab = np.log1p((C > 0).sum(0)).astype(float)
    Cz = (C - C.mean(0)) / (C.std(0) + 1e-8)
    perturbed_tfs = [t for t in tfs if t in set(pert) and t in vcol]
    print(f"[pv] {len(usable)} usable genes | {len(perturbed_tfs)} perturbed TFs: {perturbed_tfs}", flush=True)

    # ---- per-TF differential expression from the knockdown ----
    DE = {}
    for t in perturbed_tfs:
        sel = (pert == t)
        if sel.sum() < 10:
            continue
        a = M[sel][:, ui]; b = ctrl[:, ui]
        sd = np.sqrt((a.var(0) + b.var(0)) / 2) + 1e-6
        DE[t] = (a.mean(0) - b.mean(0)) / sd
        print(f"    {t}: {sel.sum()} perturbed cells, |DE| median {np.median(np.abs(DE[t])):.3f}", flush=True)

    # ---- candidate score matrices ----
    mats = {}
    for f in sorted(glob.glob(os.path.join(args.mats, "*.npz"))):
        lbl = os.path.basename(f)[:-4]; z = np.load(f)
        for probe in ("ffn", "attention", "cosine"):
            if probe not in z:
                continue
            A = z[probe]
            mats[f"{lbl}:{probe}"] = (A, None) if A.ndim == 2 else (None, A)
    for f in args.classical:
        z = np.load(f)
        for k in z.files:
            if z[k].ndim == 2 and z[k].shape == (T, P):
                mats[k] = (z[k], None)

    # Choose each layered probe's layer ONCE, on the DoRothEA benchmark — data independent of
    # Replogle. Picking the best layer per perturbed TF would give layered probes a best-of-24 draw
    # that Pearson/GENIE3 never get, which is the exact selection asymmetry this project corrects for.
    FIXED_LAYER = {}
    dt_sets = json.loads(str(d["tf2t"]))
    COEXd, ABUNDd = d["coex"], d["abund"]
    vad = np.ones((T, P), bool)
    for f2 in glob.glob(os.path.join(args.mats, "*.npz")):
        vad &= (np.load(f2)["cnt"] >= 3)
    bsets = []
    for r2 in range(T):
        cols = set(dt_sets.get(tfs[r2], []))
        pos2 = [j for j in cols if vad[r2, j]]
        neg2 = [j for j in range(P) if j not in cols and vad[r2, j]]
        if len(pos2) < 3 or len(neg2) < 3: continue
        pr2 = matched_pairs(COEXd[r2, pos2], COEXd[r2, neg2], pos2, neg2, ABUNDd[pos2], ABUNDd[neg2])
        if len(pr2) >= 3:
            bsets.append((r2, np.array([a for a, _ in pr2]), np.array([b for _, b in pr2])))
    for nm, vv2 in mats.items():
        fl, ly = vv2
        if ly is None: continue
        best_li, best_v = 0, -1
        for li in range(ly.shape[0]):
            S2 = np.nan_to_num(ly[li])
            v2 = float(np.mean([auroc(S2[r2, p2], S2[r2, n2]) for r2, p2, n2 in bsets]))
            if v2 > best_v: best_v, best_li = v2, li
        FIXED_LAYER[nm] = best_li
        print(f"[pv] {nm}: layer fixed to L{best_li} (DoRothEA AUROC {best_v:.4f})", flush=True)

    rng = np.random.default_rng(SEED)
    results = {}
    for name, val in mats.items():
        flat, layered = val if isinstance(val, tuple) else (val, None)
        aus = []
        for t in DE:
            r = row[t]; de = np.abs(DE[t])
            thr = np.quantile(de, 1 - args.top_frac)
            pos_l = np.nonzero(de >= thr)[0]; neg_l = np.nonzero(de < thr)[0]
            if len(pos_l) < 5 or len(neg_l) < 5:
                continue
            # co-expression of the perturbed TF with each usable gene, in K562 controls
            tvec = ctrl[:, vcol[t]]
            tz = (tvec - tvec.mean()) / (tvec.std() + 1e-8)
            cox = (tz @ Cz) / len(tz)
            pr = matched_pairs(cox[pos_l], cox[neg_l], list(pos_l), list(neg_l), ab[pos_l], ab[neg_l])
            if len(pr) < 5:
                continue
            pp = [a for a, _ in pr]; nn = [b for _, b in pr]
            s = (layered[FIXED_LAYER[name]] if layered is not None else flat)[r, uc]
            aus.append(auroc(s[pp], s[nn]))
        if aus:
            a_ = np.array(aus)
            bs_ = np.array([a_[rng.integers(0, len(a_), len(a_))].mean() for _ in range(5000)])
            lo, hi = np.percentile(bs_, [2.5, 97.5])
            results[name] = dict(auroc=float(a_.mean()), lo=float(lo), hi=float(hi), n_tf=len(a_))
    print(f"\n{'method':<30}{'AUROC':>9}{'95% CI':>20}{'nTF':>5}")
    for k, v in sorted(results.items(), key=lambda x: -x[1]["auroc"]):
        sig = " *" if v["lo"] > 0.5 else ""
        print(f"{k:<30}{v['auroc']:>9.4f}  [{v['lo']:.4f}, {v['hi']:.4f}]{v['n_tf']:>5}{sig}")
    json.dump(results, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
