"""Score our model's FFN, attention and circuit readouts on ADAMSON, against a measured ceiling.

WHY THIS IS THE FAIR TEST. Every earlier perturbation result used Replogle, where two guide sets
against the same gene agree at r = 0.0099 — a perfect model could only reach ~0.07, so "weak" meant
nothing. On Adamson two halves of the same experiment agree at r = 0.94, so a score can be read as a
fraction of what is actually achievable. And unlike the first Adamson run, which could only use the
gene-embedding lookup table (2 of 86 perturbed genes were TFs in our old prep), `adamson_prep.npz`
makes the ROWS the genes Adamson switched off, so the real readouts run.

LAYER SELECTION. FFN and attention give 24 numbers per gene pair. Taking the best is a max over 24
draws and inflates the score. Here the layer is chosen on HALF the perturbations and scored on the
OTHER half. The all-layer mean is reported too, since it needs no selection at all.

THE CONTROL THAT MATTERS. For every method, score perturbation p's genes using a DIFFERENT
perturbation's ranking (20 draws). Adamson's perturbations nearly all hit one stress pathway, so
"which genes respond to anything" alone scores well — co-expression gets 0.400 real against 0.346
permuted. Only the gap between them is about the specific gene.
"""
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402


def load_delta(h5ad, pool, tfs, min_cells):
    import scanpy as sc
    a = sc.read_h5ad(h5ad)
    if a.X.max() > 50:
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    X = a.X.tocsr(); var = list(a.var_names.astype(str))
    gi = {g: j for j, g in enumerate(var)}
    cols = np.array([gi[g] for g in pool])
    cond = a.obs["condition"].astype(str).values
    lab = np.array([c.replace("+ctrl", "").replace("ctrl+", "") for c in cond])
    cmean = np.asarray(X[lab == "ctrl"].mean(0)).ravel()[cols]
    rng = np.random.default_rng(SEED)
    D, H = {}, {}
    for p in tfs:
        idx = np.flatnonzero(lab == p)
        if len(idx) < min_cells:
            continue
        rng.shuffle(idx); h = len(idx) // 2
        D[p] = np.asarray(X[idx].mean(0)).ravel()[cols] - cmean
        H[p] = (np.asarray(X[idx[:h]].mean(0)).ravel()[cols] - cmean,
                np.asarray(X[idx[h:2 * h]].mean(0)).ravel()[cols] - cmean)
    return D, H


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--h5ad", required=True)
    ap.add_argument("--mat", nargs="+", default=[], help="label=key=path")
    ap.add_argument("--min-cells", type=int, default=60); ap.add_argument("--K", type=int, default=100)
    ap.add_argument("--nperm", type=int, default=20); ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    COEX = np.abs(np.asarray(d["coex"], float))
    ti = {t: i for i, t in enumerate(tfs)}
    D, H = load_delta(args.h5ad, pool, tfs, args.min_cells)
    use = [p for p in tfs if p in D]
    print(f"[eval] {len(use)} perturbations with >={args.min_cells} cells | {len(pool)} genes",
          flush=True)
    ceil = np.mean([abs(np.corrcoef(np.abs(H[p][0]), np.abs(H[p][1]))[0, 1]) for p in use])
    print(f"[ceiling] split-half r on |Delta| = {ceil:.4f} -> perfect model reaches ~{np.sqrt(ceil):.3f}",
          flush=True)
    TOP = {p: np.abs(D[p]) >= np.quantile(np.abs(D[p]), 0.90) for p in use}

    # fixed split of PERTURBATIONS: layers are chosen on `sel`, every method is scored on `ev`
    u = np.array(use); rng.shuffle(u)
    sel, ev = list(u[: len(u) // 2]), sorted(u[len(u) // 2:])
    print(f"[split] layer choice on {len(sel)} perturbations, scored on {len(ev)}", flush=True)

    def score(S, rows):
        cs, cp, fs, fp = [], [], [], []
        order = {p: np.argsort(-S[ti[p]]) for p in rows}
        for p in rows:
            y = np.abs(D[p])
            v = S[ti[p]]
            cs.append(abs(np.corrcoef(v, y)[0, 1]) if v.std() > 0 else 0.0)
            fs.append(TOP[p][order[p][: args.K]].mean() / 0.10)
            for _ in range(args.nperm):
                q = rows[rng.integers(0, len(rows))]
                if q == p:
                    continue
                w = S[ti[q]]
                cp.append(abs(np.corrcoef(w, y)[0, 1]) if w.std() > 0 else 0.0)
                fp.append(TOP[p][order[q][: args.K]].mean() / 0.10)
        return (float(np.mean(cs)), float(np.mean(cp)), float(np.mean(fs)), float(np.mean(fp)))

    cand = {"co-expression |r|": COEX, "random": rng.random(COEX.shape)}
    layered = {}
    for spec in args.mat:
        lab, key, path = spec.split("=", 2)
        if not os.path.exists(path):
            print(f"  [skip] {lab}: {path} absent"); continue
        z = np.load(path)
        k = key if key in z else None
        if k is None:
            print(f"  [skip] {lab}: key '{key}' not in {list(z.keys())}"); continue
        M = np.nan_to_num(z[k]).astype(np.float64)
        if M.ndim == 3:
            layered[lab] = np.abs(M)
            cand[f"{lab} (all-layer mean)"] = np.abs(M).mean(0)
        else:
            cand[lab] = np.abs(M)
        print(f"  [load] {lab} {M.shape}", flush=True)

    # layered probes: choose the layer on `sel` by correlation, then score on `ev`
    for lab, M in layered.items():
        best, bl = -1, 0
        for L in range(M.shape[0]):
            c = np.mean([abs(np.corrcoef(M[L][ti[p]], np.abs(D[p]))[0, 1])
                         if M[L][ti[p]].std() > 0 else 0.0 for p in sel])
            if c > best:
                best, bl = c, L
        cand[f"{lab} (layer {bl}, split-half chosen)"] = M[bl]
        print(f"  [layer] {lab}: chose L{bl} on the held-out-selection half", flush=True)

    out = {}
    print(f"\n{'method':<40}{'corr':>7}{'perm':>7}{'gain':>8}  {'fold':>7}{'perm':>7}{'gain':>7}"
          f"{'%ceil':>7}")
    print("-" * 92)
    rows = []
    for nm, S in cand.items():
        c, cpp, f, fpp = score(S, ev)
        r = dict(corr=c, corr_perm=cpp, corr_gain=c - cpp, fold=f, fold_perm=fpp,
                 fold_gain=f - fpp, frac_ceiling=c / np.sqrt(ceil))
        out[nm] = r; rows.append((c, nm, r))
    for c, nm, r in sorted(rows, reverse=True):
        print(f"{nm:<40}{r['corr']:>7.3f}{r['corr_perm']:>7.3f}{r['corr_gain']:>+8.3f}  "
              f"{r['fold']:>7.2f}{r['fold_perm']:>7.2f}{r['fold_gain']:>+7.2f}"
              f"{100*r['frac_ceiling']:>6.1f}%", flush=True)
    out["_ceiling"] = dict(split_half=float(ceil), corr_ceiling=float(np.sqrt(ceil)),
                           n_eval=len(ev), n_sel=len(sel))
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
