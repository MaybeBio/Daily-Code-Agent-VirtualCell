"""How reproducible is the perturbation response, per dataset? The ceiling nobody reports.

WHY THIS EXISTS. On Replogle K562, two independent guide sets against the SAME gene give response
profiles correlating at r = 0.0099 (retrieval AUROC 0.544). Reliability caps prediction: if two
measurements of the same quantity agree at r, the best possible predictor correlates with either at
about sqrt(r). For K562 that is ~0.10 — so a PERFECT model scores 0.10, and every weak result in this
project sits exactly there. No loss function, architecture or prior can exceed it.

Reliability is a property of the DATASET, not the method, and it is never reported. This measures it
the same way for every dataset so they can be ranked before anyone trains on them.

TWO ESTIMATORS, deliberately both:
  cell-split   split a perturbation's CELLS at random into two halves, take each half's mean profile
               minus the control mean -> two independent estimates of the same Delta. This isolates
               SAMPLING noise and is an OPTIMISTIC upper bound on reliability.
  guide-split  two different guides against the same gene. Adds guide efficiency and off-target
               differences, so it is CONSERVATIVE — but it is the right estimate for "generalise to a
               new measurement of this gene", which is what a model is asked to do.
The truth for modelling purposes sits between them; report both.

Correlations are over genes, per perturbation, then averaged. A MISMATCHED control (pair a
perturbation's half with a DIFFERENT perturbation's half) is reported alongside, because with
thousands of genes even unrelated profiles share the mean-expression trend.
"""
import os, sys, json, argparse
import numpy as np


def load(path, min_cells=40, hvg=4000):
    import scanpy as sc
    a = sc.read_h5ad(path)
    obs = a.obs
    col = "condition" if "condition" in obs else ("perturbation" if "perturbation" in obs else None)
    if col is None:
        raise ValueError(f"no condition column in {path}: {list(obs.columns)[:10]}")
    cond = obs[col].astype(str).values
    # normalise only if these look like raw counts
    X = a.X
    if X.max() > 50:
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        X = a.X
    X = X.tocsr() if hasattr(X, "tocsr") else np.asarray(X)
    # control cells: 'ctrl'/'control'/'NT'/non-targeting
    low = np.array([c.lower() for c in cond])
    ctrl = np.isin(low, ["ctrl", "control", "nt", "non-targeting", "ctrl+ctrl", "unperturbed"])
    if ctrl.sum() < min_cells:
        ctrl = np.array(["ctrl" == c.lower() or "control" in c.lower() or c.lower().startswith("nt")
                         for c in cond])
    # perturbation label: strip GEARS' '+ctrl' suffix; single-gene perturbations only
    lab = np.array([c.replace("+ctrl", "").replace("ctrl+", "") for c in cond])
    # GEARS files mark a double as "A+B"; scPerturb files (Norman) use "A_B". Treat either as a
    # combination so doubles are not silently scored as singles.
    single = np.array(["+" not in l and "_" not in l for l in lab]) & ~ctrl
    gid = a.obs["guide_id"].astype(str).values if "guide_id" in a.obs else None
    return X, lab, ctrl, single, gid, a.var_names.astype(str).values


def halves_r(X, rows_a, rows_b, ctrl_mean, keep):
    ma = np.asarray(X[rows_a].mean(0)).ravel()[keep] - ctrl_mean
    mb = np.asarray(X[rows_b].mean(0)).ravel()[keep] - ctrl_mean
    if ma.std() <= 0 or mb.std() <= 0:
        return np.nan, ma, mb
    return float(np.corrcoef(ma, mb)[0, 1]), ma, mb


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True); ap.add_argument("--name", required=True)
    ap.add_argument("--min-cells", type=int, default=40)
    ap.add_argument("--top-genes", type=int, default=4000)
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    rng = np.random.default_rng(20260801)

    X, lab, ctrl, single, gid, var = load(args.h5ad, args.min_cells)
    n_ctrl = int(ctrl.sum())
    if n_ctrl < args.min_cells:
        print(f"[{args.name}] only {n_ctrl} control cells — cannot form Delta; ABORT"); return
    # restrict to the most-expressed genes: the long tail of zeros inflates correlations
    gm = np.asarray(X.mean(0)).ravel()
    keep = np.argsort(-gm)[: args.top_genes]
    ctrl_mean = np.asarray(X[ctrl].mean(0)).ravel()[keep]

    perts = [p for p in np.unique(lab[single]) if (lab == p).sum() >= 2 * args.min_cells]
    print(f"[{args.name}] {X.shape[0]:,} cells, {X.shape[1]:,} genes | {n_ctrl:,} control | "
          f"{len(perts)} perturbations with >={2*args.min_cells} cells", flush=True)
    if len(perts) < 10:
        print(f"[{args.name}] too few usable perturbations; ABORT"); return

    cs, prof = [], {}
    for p in perts:
        idx = np.flatnonzero(lab == p); rng.shuffle(idx)
        h = len(idx) // 2
        r, ma, mb = halves_r(X, idx[:h], idx[h:2 * h], ctrl_mean, keep)
        if np.isfinite(r):
            cs.append(r); prof[p] = (ma, mb)
    cs = np.array(cs)
    # RESIDUALISED reliability: remove the mean perturbation profile (the shared/common response)
    # before correlating. Without this, a screen whose perturbations all hit one pathway looks
    # highly reliable purely because every profile resembles every other — Adamson's mismatched
    # control is 0.586, so most of its raw 0.945 is shared, not perturbation-specific.
    if prof:
        MA = np.stack([prof[p][0] for p in prof]); MB = np.stack([prof[p][1] for p in prof])
        cm = 0.5 * (MA.mean(0) + MB.mean(0))
        rs2 = []
        for i in range(len(MA)):
            a, b = MA[i] - cm, MB[i] - cm
            if a.std() > 0 and b.std() > 0:
                rs2.append(np.corrcoef(a, b)[0, 1])
        rs2 = np.array(rs2)
        mm2 = []
        for i in range(len(MA)):
            j = (i + 1) % len(MA)
            a, b = MA[i] - cm, MB[j] - cm
            if a.std() > 0 and b.std() > 0:
                mm2.append(np.corrcoef(a, b)[0, 1])
        print(f"  RESIDUALISED (common response removed): r = {rs2.mean():+.4f}  "
              f"mismatched {np.mean(mm2):+.4f}  -> ceiling {np.sqrt(max(rs2.mean(),0)):.3f}")
    # mismatched control: pair a's first half with a DIFFERENT perturbation's second half
    ks = list(prof); mm = []
    for i, p in enumerate(ks):
        q = ks[(i + 1) % len(ks)]
        a1, _ = prof[p]; _, b2 = prof[q]
        if a1.std() > 0 and b2.std() > 0:
            mm.append(np.corrcoef(a1, b2)[0, 1])
    mm = np.array(mm)
    res = dict(dataset=args.name, n_pert=len(cs), cell_split_r=float(cs.mean()),
               cell_split_median=float(np.median(cs)), mismatched_r=float(np.mean(mm)),
               ceiling=float(np.sqrt(max(cs.mean(), 0))))
    print(f"  CELL-SPLIT   r = {cs.mean():+.4f} (median {np.median(cs):+.4f})  "
          f"mismatched {mm.mean():+.4f}  |  n={len(cs)}")

    if gid is not None:
        gs = []
        for p in perts:
            m = lab == p
            gg = np.unique(gid[m])
            if len(gg) < 2:
                continue
            ia = np.flatnonzero(m & (gid == gg[0])); ib = np.flatnonzero(m & (gid == gg[1]))
            if len(ia) < args.min_cells or len(ib) < args.min_cells:
                continue
            r, _, _ = halves_r(X, ia, ib, ctrl_mean, keep)
            if np.isfinite(r):
                gs.append(r)
        if len(gs) >= 10:
            gs = np.array(gs)
            res["guide_split_r"] = float(gs.mean()); res["n_guide_pairs"] = len(gs)
            res["ceiling_guide"] = float(np.sqrt(max(gs.mean(), 0)))
            print(f"  GUIDE-SPLIT  r = {gs.mean():+.4f} (median {np.median(gs):+.4f})  n={len(gs)}")
        else:
            print(f"  GUIDE-SPLIT  only {len(gs)} usable gene/guide pairs — skipped")

    print(f"  => CEILING for any model (cell-split): r_max ~ {res['ceiling']:.3f}"
          + (f" | (guide-split): {res.get('ceiling_guide', float('nan')):.3f}"
             if "ceiling_guide" in res else ""), flush=True)
    if args.out:
        json.dump(res, open(args.out, "w"), indent=1)


if __name__ == "__main__":
    main()
