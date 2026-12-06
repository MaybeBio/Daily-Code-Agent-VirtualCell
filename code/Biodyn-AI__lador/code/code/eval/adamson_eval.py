"""Evaluate perturbation prediction on ADAMSON — the one local dataset with a usable ceiling.

WHY HERE. Reliability (cell-split, common response removed) is +0.820 on Adamson vs +0.005 on
Replogle K562. Ceiling for any model ~0.91 vs ~0.07. Every result this project produced was measured
against Replogle, where a perfect model scores 0.07 — so "weak" was uninterpretable. Here a score can
be read as a FRACTION OF WHAT IS ACHIEVABLE.

THE QUESTION IS NOT "does OUR model work" — only 2 Adamson perturbations are TFs in our prep. It is
**does ANYTHING work when the target is reliable?** If co-expression reaches a decent fraction of 0.91,
the task is solvable and Replogle was simply bad data. If nothing does, the problem is deeper.

Everything is scored two ways, both against a measured ceiling computed the same way:
  correlation  Spearman of the predicted score against |Delta| over genes, per perturbation.
               Directly comparable to the reliability ceiling, which is also a correlation.
  enrichment   fold-enrichment of the top-K nominated genes in the top decile of |Delta| (null 1.0),
               so the numbers are comparable to every other table in this project.
A PERTURBATION-IDENTITY PERMUTATION control accompanies both: score perturbation p's genes using a
DIFFERENT perturbation's ranking. Without it, "predicts which genes respond to anything" reads as
success — the failure mode that produced and then retracted the circuit TF-specificity result.
"""
import os, sys, json, argparse
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True); ap.add_argument("--reps", default="")
    ap.add_argument("--vocab", required=True); ap.add_argument("--ckpt", default="")
    ap.add_argument("--min-cells", type=int, default=80); ap.add_argument("--K", type=int, default=100)
    ap.add_argument("--nperm", type=int, default=20); ap.add_argument("--out", required=True)
    args = ap.parse_args()
    import scanpy as sc
    rng = np.random.default_rng(20260801)

    a = sc.read_h5ad(args.h5ad)
    if a.X.max() > 50:
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    X = a.X.tocsr(); var = a.var_names.astype(str).values
    cond = a.obs["condition"].astype(str).values
    lab = np.array([c.replace("+ctrl", "").replace("ctrl+", "") for c in cond])
    ctrl = lab == "ctrl"
    perts = [p for p in np.unique(lab) if p != "ctrl" and "+" not in p
             and (lab == p).sum() >= args.min_cells]
    cmean = np.asarray(X[ctrl].mean(0)).ravel()
    D, half = {}, {}
    for p in perts:
        idx = np.flatnonzero(lab == p); rng.shuffle(idx); h = len(idx) // 2
        D[p] = np.asarray(X[idx].mean(0)).ravel() - cmean
        half[p] = (np.asarray(X[idx[:h]].mean(0)).ravel() - cmean,
                   np.asarray(X[idx[h:2 * h]].mean(0)).ravel() - cmean)
    print(f"[adamson] {X.shape[0]:,} cells | {len(perts)} perturbations | {len(var)} genes | "
          f"{int(ctrl.sum()):,} control", flush=True)

    # CEILING, measured on the same quantity the models are scored against: |Delta|
    ceil_r = np.mean([abs(np.corrcoef(np.abs(half[p][0]), np.abs(half[p][1]))[0, 1]) for p in perts])
    print(f"[ceiling] split-half Spearman-equivalent on |Delta|: r = {ceil_r:.4f}  "
          f"-> a perfect model reaches ~{np.sqrt(ceil_r):.3f}", flush=True)

    # ---- candidate scores -------------------------------------------------
    gi = {g: j for j, g in enumerate(var)}
    scv = json.load(open(args.vocab))
    S = {}
    # co-expression among CONTROL cells only (no perturbation information leaks in)
    Xc = np.asarray(X[ctrl].todense()) if hasattr(X[ctrl], "todense") else X[ctrl]
    Xc = np.asarray(Xc, np.float32)
    Xz = (Xc - Xc.mean(0)) / (Xc.std(0) + 1e-8)
    COEX = (Xz.T @ Xz) / Xc.shape[0]
    S["co-expression |r|"] = np.abs(COEX)
    del Xz, Xc
    # model gene-embedding cosine (context-free, so every vocab gene is usable)
    if args.ckpt and os.path.exists(args.ckpt):
        import torch
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from scale_lib import ScratchSCGPT, N_BINS
        ck = torch.load(args.ckpt, map_location="cpu", weights_only=False); c = ck["config"]
        m = ScratchSCGPT(len(scv), "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
        m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()}); del ck
        E = m.gene_emb.weight.detach().numpy()
        E = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)
        idx = np.array([scv.get(g, -1) for g in var])
        Em = np.zeros((len(var), E.shape[1]), np.float32)
        ok = idx >= 0; Em[ok] = E[idx[ok]]
        S["model emb cosine"] = np.abs(Em @ Em.T)
        print(f"  [emb] {ok.sum()}/{len(var)} genes in vocab", flush=True)
    S["random"] = rng.random((len(var), len(var)))

    usable = [p for p in perts if p in gi]
    print(f"[eval] {len(usable)} perturbations usable as a source gene", flush=True)
    TOP = {p: np.abs(D[p]) >= np.quantile(np.abs(D[p]), 0.90) for p in usable}

    out = {}
    print(f"\n{'method':<22}{'corr':>8}{'perm':>8}{'gain':>8}   {'fold@K':>8}{'perm':>7}{'gain':>7}")
    print("-" * 72)
    for nm, M in S.items():
        cs, cp, fs, fp = [], [], [], []
        order = {p: np.argsort(-M[gi[p]]) for p in usable}
        for i, p in enumerate(usable):
            y = np.abs(D[p])
            cs.append(abs(np.corrcoef(M[gi[p]], y)[0, 1]))
            fs.append(TOP[p][order[p][:args.K]].mean() / 0.10)
            for _ in range(args.nperm):
                q = usable[rng.integers(0, len(usable))]
                if q == p:
                    continue
                cp.append(abs(np.corrcoef(M[gi[q]], y)[0, 1]))
                fp.append(TOP[p][order[q][:args.K]].mean() / 0.10)
        r = dict(corr=float(np.mean(cs)), corr_perm=float(np.mean(cp)),
                 fold=float(np.mean(fs)), fold_perm=float(np.mean(fp)))
        r["corr_gain"] = r["corr"] - r["corr_perm"]; r["fold_gain"] = r["fold"] - r["fold_perm"]
        r["frac_of_ceiling"] = r["corr"] / np.sqrt(ceil_r)
        out[nm] = r
        print(f"{nm:<22}{r['corr']:>8.3f}{r['corr_perm']:>8.3f}{r['corr_gain']:>+8.3f}   "
              f"{r['fold']:>8.2f}{r['fold_perm']:>7.2f}{r['fold_gain']:>+7.2f}", flush=True)
    print(f"\nCEILING (perfect model) corr ~ {np.sqrt(ceil_r):.3f}")
    for nm, r in out.items():
        print(f"  {nm:<22} reaches {100*r['frac_of_ceiling']:5.1f}% of the ceiling")
    out["_ceiling"] = dict(split_half_r=float(ceil_r), corr_ceiling=float(np.sqrt(ceil_r)),
                           n_pert=len(usable))
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
