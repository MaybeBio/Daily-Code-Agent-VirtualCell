"""Comprehensive sweep: EVERY mechanistic-interpretability probe we have, on the CORRECTED targets.

Most probes in this project were only ever scored against RAW |dE| or against DoRothEA — both of
which we now know are dominated by nuisances (the rank-1 a(h)b(g) term; target degree). Only three
probes were ever re-scored on the residual. This runs all of them, on the two targets that survive:

  FORWARD (residual)  fold enrichment of a probe's top-K, against the top decile of the RESIDUAL
                      |dE| after removing a(h)b(g). Immune to the responsiveness nuisance.
  SIGN                for SIGNED probes only, does the predicted direction match the observed one?
                      Reported as a balancing-free 2x2 odds ratio, because balanced accuracy changes
                      materially with which axis is balanced (0.599 vs 0.529 on the same data).

Probes are read from whatever artifacts exist; each is labelled SIGNED or UNSIGNED, since only signed
ones can attempt the sign task and attention is non-negative by construction.
"""
import os, sys, csv, json, glob, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import load_mat, zrows, fit_weights, adjacency  # noqa: E402
from perturb_residual import load_replogle  # noqa: E402


def fit_rank1(L, mask, iters=60):
    A = np.zeros(L.shape[1]); B = np.zeros(L.shape[0])
    for _ in range(iters):
        R = L - B[:, None]
        A = np.where(mask.sum(0) > 0, np.nansum(np.where(mask, R, 0), 0) / np.maximum(mask.sum(0), 1), 0)
        R = L - A[None, :]
        B = np.where(mask.sum(1) > 0, np.nansum(np.where(mask, R, 0), 1) / np.maximum(mask.sum(1), 1), 0)
    return A, B


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replogle", required=True); ap.add_argument("--line", default="k562")
    ap.add_argument("--prep", required=True); ap.add_argument("--tissue", required=True)
    ap.add_argument("--runs", required=True); ap.add_argument("--k", type=int, default=20)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    f = os.path.join(args.replogle, "rpe1_normalized_bulk_01.h5ad" if args.line == "rpe1"
                     else "K562_gwps_normalized_bulk_01.h5ad")
    X, genes, pert = load_replogle(f)
    by = defaultdict(list)
    for i, p in enumerate(pert):
        by[p].append(i)
    names = sorted(by); ridx = {p: i for i, p in enumerate(names)}
    Rm = np.array([X[np.array(by[p])].mean(0) for p in names], np.float64); del X
    gpos = {g: j for j, g in enumerate(genes)}
    for i, p in enumerate(names):
        if p in gpos:
            Rm[i, gpos[p]] = np.nan
    AB = np.abs(Rm); mask = np.isfinite(AB) & (AB > 0)
    Lg = np.where(mask, np.log(np.where(mask, AB, 1.0)), 0.0)
    loga, logb = fit_rank1(Lg, mask)
    RESID = np.where(mask, Lg - (logb[:, None] + loga[None, :]), np.nan)
    TOPR = np.zeros(AB.shape, bool)
    for i in range(AB.shape[0]):
        v = RESID[i]; ok = np.isfinite(v)
        if ok.sum() > 200:
            TOPR[i, np.flatnonzero(ok)] = v[ok] >= np.quantile(v[ok], 0.90)
    print(f"[data] {args.line}: residual target built ({mask.sum():,} cells)", flush=True)

    Ad, COEXa, tfs, pool = adjacency(args.prep)
    COEX = np.asarray(np.load(args.prep, allow_pickle=True)["coex"], float)   # SIGNED
    ti = {t: i for i, t in enumerate(tfs)}
    shared = [g for g in pool if g in gpos]
    cm = np.array([pool.index(g) for g in shared]); cr = np.array([gpos[g] for g in shared])
    tl = [p for p in names if p in ti]
    fit_rows = [r for r in range(Ad.shape[0]) if 20 <= Ad[r].sum() <= Ad.shape[1] - 20]
    T = args.tissue; RN = args.runs

    # ---- assemble every probe we have ----
    P = {}   # label -> (matrix, is_signed)
    P["co-expression |r|"] = (np.abs(COEX), False)
    P["co-expression SIGNED"] = (COEX, True)
    P["random"] = (rng.random((len(tfs), len(pool))), False)
    cand = [
        ("ours314M FFN sym", f"{RN}/matrices/{T}_sym314M_all24.npz", "ffn", False),
        ("ours314M FFN asym", f"{RN}/matrices/{T}_asym314M_all24.npz", "ffn", False),
        ("ours314M attn", f"{RN}/tissue_runs/{T}/mats/ours314M.npz", "attention", False),
        ("ours314M cosine", f"{RN}/tissue_runs/{T}/mats/ours314M.npz", "cosine", False),
        ("scGPT attn", f"{RN}/tissue_runs/{T}/mats/scGPT.npz", "attention", False),
        ("scGPT cosine", f"{RN}/tissue_runs/{T}/mats/scGPT.npz", "cosine", False),
        ("MaxToki-217M attn", f"{RN}/tissue_runs/{T}/mats/MaxToki-217M.npz", "attention", False),
        ("Geneformer-30M attn", f"{RN}/tissue_runs/{T}/mats/Geneformer-30M(18L).npz", "attention", False),
        ("ours1.13B FFN asym", f"{RN}/matrices1p13B/{T}_1p13B_ffn.npz", "ffn", False),
        ("ours1.13B attn", f"{RN}/matrices1p13B/{T}_1p13B_attn.npz", "attention", False),
    ]
    for lab, path, key, sg in cand:
        M = load_mat(path, key)
        if M is None:
            print(f"  [absent] {lab}"); continue
        if M.ndim == 3:
            if M.shape[-2:] != (len(tfs), len(pool)):
                print(f"  [shape ] {lab} {M.shape[-2:]}"); del M; continue
            w, _ = fit_weights(M, Ad, fit_rows, rng)
            P[lab] = (np.tensordot(w, zrows(M, np.arange(M.shape[1])), axes=(0, 0)), sg)
        else:
            if M.shape != (len(tfs), len(pool)):
                print(f"  [shape ] {lab} {M.shape}"); del M; continue
            P[lab] = (np.nan_to_num(M).astype(np.float32), sg)
        del M
        print(f"  [loaded] {lab}", flush=True)
    # in-silico knockdown, if it has finished
    isk = f"{RN}/isko_{T}.npz"
    if os.path.exists(isk):
        z = np.load(isk)
        for key, lab, sg in (("delta", "IN-SILICO KO signed", True),):
            if key in z and z[key].shape == (len(tfs), len(pool)):
                P[lab] = (np.nan_to_num(z[key]).astype(np.float64), sg)
                P["IN-SILICO KO |delta|"] = (np.abs(P[lab][0]), False)
                print(f"  [loaded] {lab}", flush=True)

    # ---- 1. FORWARD on the RESIDUAL target ----
    print(f"\n{'probe':<26}{'signed':>7}{'fold(residual)':>16}{'95% CI':>16}")
    print("-" * 66)
    out = {}
    rows_f = []
    for lab, (S, sg) in P.items():
        hits = []
        for p in tl:
            i = ridx[p]; g = ti[p]
            hits += TOPR[i, cr[np.argsort(-S[g, cm])[:args.k]]].tolist()
        h = np.array(hits, float)
        bs = np.array([h[rng.integers(0, len(h), len(h))].mean() for _ in range(2000)])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        rows_f.append((h.mean() / .1, lab, sg, lo / .1, hi / .1))
        out.setdefault("forward_residual", {})[lab] = [h.mean() / .1, lo / .1, hi / .1]
    for m, lab, sg, lo, hi in sorted(rows_f, reverse=True):
        star = "*" if lo > 1.0 else " "
        print(f"{lab:<26}{'yes' if sg else '-':>7}{m:>16.3f}{f' [{lo:.3f},{hi:.3f}]':>16}{star}")

    # ---- 2. SIGN task, signed probes only, balancing-free 2x2 ----
    try:
        from scipy.stats import fisher_exact
    except Exception:
        fisher_exact = None
    print(f"\n{'SIGNED probe':<26}{'pred-up->obs-up':>17}{'pred-dn->obs-up':>17}{'OR':>8}{'p':>10}{'n':>8}")
    print("-" * 86)
    for lab, (S, sg) in P.items():
        if not sg:
            continue
        pu, pd = [], []
        for p in tl:
            i = ridx[p]; g = ti[p]
            v = Rm[i, cr]; ok = np.isfinite(v)
            if ok.sum() < 200:
                continue
            thr = np.quantile(np.abs(v[ok]), 0.90)
            sel = np.flatnonzero(ok & (np.abs(v) >= thr))
            sc = S[g, cm[sel]]
            # probe positive = g raises h  ->  knocking g down LOWERS h  ->  predict dE<0
            pu += list((v[sel] > 0)[sc < 0]); pd += list((v[sel] > 0)[sc > 0])
        a = int(len(pu) - sum(pu)); b = int(sum(pu))     # predicted-up: obs down / obs up
        cc = int(len(pd) - sum(pd)); dd = int(sum(pd))
        if min(a + b, cc + dd) < 30:
            continue
        orr, pv = (fisher_exact([[b, a], [dd, cc]]) if fisher_exact else (float("nan"),) * 2)
        print(f"{lab:<26}{b/max(1,a+b):>17.3f}{dd/max(1,cc+dd):>17.3f}{orr:>8.3f}{pv:>10.2e}"
              f"{a+b+cc+dd:>8,}")
        out.setdefault("sign", {})[lab] = dict(or_=orr, p=pv, n=a + b + cc + dd)
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print(f"\nfold null = 1.00; OR null = 1.00\nwrote {args.out}")


if __name__ == "__main__":
    main()
