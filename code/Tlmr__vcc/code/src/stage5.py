"""
Stage 5 -- predict a perturbation's program coefficients from gene features.

Stage 1c reduced the prediction problem from 8,562 genes to 10-20 NMF
coefficients and measured what is attainable: a perturbation's coefficient
vector reproduces at 0.89 within a line and transfers at 0.51 between lines.
This step asks the question the challenge actually poses -- can those
coefficients be predicted for a gene whose perturbation was never measured?

Features of the perturbed gene, all built from what is already on disk:
  membership   binary indicators for curated sets (Hallmark, complexes, KEGG,
               Reactome, GO-CC, C6) that contain at least MIN_SET_HITS of the
               perturbed genes -- a gene is described by the machines it is in
  network      signed influence, column g of (I - alpha*A)^-1 on the signed
               OmniPath/DoRothEA graph, reduced by SVD. Signed, directed, and
               not a diffusion kernel, as the plan requires
  scalar       control expression level, and cells recovered per perturbation
               (a knockdown that kills the cell leaves fewer of them -- an
               essentiality proxy that costs nothing)

Estimator: the closed-form weighted reduced-rank ridge in src/rrr_perturb.py,
row-weighted by cells per perturbation, lambda by LOO from the hat matrix.

Three things are measured, each against a baseline that must be beaten:
  within-line   5-fold over perturbations; baseline = the training mean
                coefficient vector, i.e. "every knockdown looks average"
  null          the same features with gene labels shuffled inside degree
                bins, so network degree alone cannot explain a result
  cross-line    fit on K562, predict RPE1 in the K562 basis; the ceiling is
                the 0.51 coefficient transfer measured in Stage 1c

Run: python -m src.stage5
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.rrr_perturb import WeightedRRR, row_weights
from src.stage1c import coefficients, fit_basis, line_target
from src.stage1p import all_sources

PROC = Path("data/proc")
REPORTS = Path("reports")
SEED = 0
K_PROGRAMS = 10
ALPHA = 0.3                 # Neumann damping
N_NET_SVD = 150             # dimensions kept from the signed influence block
MIN_SET_HITS = 3
LAMS = np.logspace(-2, 5, 30)
LINES = ["K562_essential", "RPE1"]


def signed_adjacency(genes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """A[i, j] = +-1 if j acts on i, from the signed curated layers only."""
    idx = {g: i for i, g in enumerate(genes)}
    n = len(genes)
    A = np.zeros((n, n), dtype=np.float32)
    for layer in ("omnipath_signalling", "dorothea"):
        f = PROC / "network" / f"{layer}.parquet"
        if not f.exists():
            continue
        d = pd.read_parquet(f)
        d = d[d.consensus_direction & (d.consensus_stimulation | d.consensus_inhibition)]
        for s_, t_, stim in zip(d.source_genesymbol.astype(str), d.target_genesymbol.astype(str),
                                d.consensus_stimulation.to_numpy()):
            i, j = idx.get(t_), idx.get(s_)
            if i is not None and j is not None and i != j:
                A[i, j] = 1.0 if stim else -1.0
    deg = (np.abs(A) > 0).sum(0) + (np.abs(A) > 0).sum(1)
    return A, deg


def shared_blocks(genes: np.ndarray, only: str = "all"):
    """Line-independent features for a FIXED gene list.

    Built once over the union of both lines' perturbed genes, so the two lines
    live in the same feature space and a model fitted on one can be applied to
    the other. Filtering sets per line would silently give them different
    columns -- which is how the first version of this failed.
    """
    blocks, names = [], []
    idx = {g: i for i, g in enumerate(genes)}

    for label, sets in (all_sources().items() if only in ("all", "curated") else []):
        cols = []
        for sid, members in sets.items():
            hit = [idx[g] for g in set(members) if g in idx]
            if len(hit) >= MIN_SET_HITS:
                v = np.zeros(len(genes), dtype=np.float32)
                v[hit] = 1.0
                cols.append(v)
        if cols:
            blocks.append(np.stack(cols, 1))
            names.append(f"{label} ({len(cols)})")

    if only in ("all", "depmap", "scalar+depmap"):
        from src.features.essentiality import gene_features
        dm, dm_names, found = gene_features(genes)
        blocks.append(dm)
        names.append(f"DepMap ({dm.shape[1]}; {found.mean():.0%} of genes found)")

    A, deg = signed_adjacency(genes)
    if only not in ("all", "network"):
        X0 = np.zeros((len(genes), 0), dtype=np.float32) if not blocks else np.concatenate(blocks, 1)
        if X0.shape[1]:
            X0 = (X0 - X0.mean(0)) / (X0.std(0) + 1e-8)
        return X0, names, deg
    scale = np.abs(A).sum(1).max()
    if scale > 0:
        A = A / scale
    M = np.linalg.inv(np.eye(len(genes), dtype=np.float32) - ALPHA * A)
    np.fill_diagonal(M, 0.0)
    U, s, _ = np.linalg.svd(M.T, full_matrices=False)       # rows = perturbed gene
    blocks.append((U[:, :N_NET_SVD] * s[:N_NET_SVD]).astype(np.float32))
    names.append(f"signed influence SVD ({N_NET_SVD})")

    X = np.concatenate(blocks, 1)
    X = (X - X.mean(0)) / (X.std(0) + 1e-8)
    return X, names, deg


def line_features(shared_X: np.ndarray, gene_pos: dict, perts: np.ndarray,
                  expr: np.ndarray, n_cells: np.ndarray) -> np.ndarray:
    rows = np.array([gene_pos[p] for p in perts])
    sc = np.stack([expr, np.log10(np.maximum(n_cells, 1))], 1).astype(np.float32)
    sc = (sc - sc.mean(0)) / (sc.std(0) + 1e-8)
    return np.concatenate([shared_X[rows], sc, np.ones((len(rows), 1), np.float32)], 1)


def ridge_loo_fit(X: np.ndarray, Y: np.ndarray, w: np.ndarray, lams=LAMS):
    """Weighted ridge, lambda by LOO from the hat matrix. One SVD per call.

    The intercept column stays inside the penalty, which is what the LOO
    selector was measured to prefer here: exempting it made the coefficient
    head pick lambda 0.28 instead of 1170 and pushed cross-line pdisc from
    0.358 to 0.398. The pathology it was meant to fix is real but belongs to
    the TARGET, not the design: a target centred to mean zero flattens the LOO
    curve and the search runs to the top of the grid (the magnitude head chose
    1e5 instead of 7.9, costing cross-line log-norm 0.51 -> 0.33). So the
    magnitude head is fitted on the RAW log-norm instead of a centred one.
    """
    m = WeightedRRR(lam=lams[0]).fit(X, Y, w=w)
    lam = lams[int(np.argmin([m.loo_mse(l) for l in lams]))]
    d = m.s_ / (m.s_ ** 2 + lam)
    m.W_ = (m.Vt_.T * d) @ (m.U_.T @ m.Yw_)
    return (lambda Xn: Xn @ m.W_), lam


def coef_corr(P: np.ndarray, Y: np.ndarray) -> float:
    """Median over components of the correlation between predicted and measured."""
    out = []
    for j in range(Y.shape[1]):
        if P[:, j].std() > 1e-12 and Y[:, j].std() > 1e-12:
            out.append(np.corrcoef(P[:, j], Y[:, j])[0, 1])
    return float(np.median(out)) if out else float("nan")


def profile_metrics(Wp: np.ndarray, H: np.ndarray, Ytrue: np.ndarray) -> dict:
    P = Wp @ H
    Pz = (P - P.mean(1, keepdims=True)) / (P.std(1, keepdims=True) + 1e-12)
    Yz = (Ytrue - Ytrue.mean(1, keepdims=True)) / (Ytrue.std(1, keepdims=True) + 1e-12)
    S = Pz @ Yz.T / P.shape[1]
    rank = (S > np.diag(S)[:, None]).sum(1) / (len(P) - 1)
    dead = P.std(1) < 1e-12
    rank[dead] = 0.5
    r = [np.corrcoef(P[i], Ytrue[i])[0, 1] for i in range(len(P)) if not dead[i]]
    return {"pdisc": float(rank.mean()), "col_corr": float(np.mean(r)) if r else np.nan,
            "first": float((rank == 0).mean())}


def line_setup(line: str, k: int):
    t = line_target(line)
    idx = np.where(t["ok"])[0]
    Y = t["full"][idx]
    perts, genes = t["perts"][idx], t["genes"]
    H, _ = fit_basis(Y, k, "nmf")
    W = coefficients(Y, H)
    gmap = {g: i for i, g in enumerate(genes)}
    keep = np.array([i for i, p in enumerate(perts) if p in gmap])
    expr = np.array([Y[:, gmap[perts[i]]].mean() for i in keep])   # placeholder, replaced below
    z = np.load(PROC / f"{line}_strata_0b1.npz", allow_pickle=True)
    ntc_expr = np.log1p(z["x_s"].astype(np.float64).mean(0)[z["expressed"]])
    expr = np.array([ntc_expr[gmap[perts[i]]] for i in keep])
    c = np.load(PROC / f"{line}_halfsplit_sums.npz")
    n_cells = c["pert_n"].sum(1)[idx][keep]
    return {"Y": Y[keep], "W": W[keep], "H": H, "perts": perts[keep],
            "genes": genes, "expr": expr, "n_cells": n_cells}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=K_PROGRAMS)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--only", default="all", choices=["all", "curated", "network", "scalar", "depmap", "scalar+depmap"],
                    help="feature ablation: which blocks to keep (scalars always kept)")
    ap.add_argument("--lines", default=",".join(LINES))
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    rows = []

    # both lines are always loaded so the shared feature space does not change
    # with --lines; --lines only selects what gets evaluated
    lines = [l for l in args.lines.split(",") if l]
    setups = {line: line_setup(line, args.k) for line in LINES}
    union = np.array(sorted(set().union(*[set(setups[l]["perts"]) for l in LINES])))
    shared_X, names, deg_all = shared_blocks(union, args.only)
    gene_pos = {g: i for i, g in enumerate(union)}
    print(f"shared feature space: {len(union)} genes x {shared_X.shape[1] + 3} features "
          f"({'; '.join(names)}; scalar (control expression, cells recovered); intercept)")
    # Stage 8: magnitude is carried by DepMap essentiality and the two scalars,
    # not by the 11k membership columns (cross-line log-norm r 0.510 vs 0.283),
    # so the magnitude head gets its own small feature matrix.
    from src.features.essentiality import gene_features as depmap_features
    small_X, small_names, found = depmap_features(union)
    # shared_blocks() standardises its output and line_features() standardises the
    # scalars, so the DepMap block has to be put on the same scale explicitly --
    # otherwise one ridge penalty is applied to columns of very different size.
    small_X = (small_X - small_X.mean(0)) / (small_X.std(0) + 1e-8)
    print(f"magnitude features: DepMap {small_X.shape[1]} columns, "
          f"{found.mean():.0%} of genes found")
    for line in LINES:
        s = setups[line]
        s["X"] = line_features(shared_X, gene_pos, s["perts"], s["expr"], s["n_cells"])
        s["Xs"] = line_features(small_X, gene_pos, s["perts"], s["expr"], s["n_cells"])
        s["deg"] = deg_all[[gene_pos[p] for p in s["perts"]]]
        print(f"[{line}] {len(s['perts'])} perturbations, X is {s['X'].shape}")

    # ---- within-line: can a held-out gene's coefficients be predicted? -----
    for line in lines:
        s = setups[line]
        X, W, Y, H = s["X"], s["W"], s["Y"], s["H"]
        w = row_weights(s["n_cells"])
        # The ridge shrinks predicted profiles to about a third of the true
        # norm (stage7), which costs nothing under cosine and a great deal
        # under the L1 the challenge is scored on. So the magnitude is
        # predicted explicitly, as an extra target column sharing the same SVD.
        log_norm = np.log(np.linalg.norm(Y, axis=1) + 1e-12)
        Wn = np.concatenate([W, ((log_norm - log_norm.mean()) / log_norm.std())[:, None]], 1)
        folds = np.array_split(rng.permutation(len(X)), args.folds)
        for tag, Xuse in (("features", X), ("degree-shuffled null", None)):
            if Xuse is None:                      # permute rows inside degree bins
                Xuse = X.copy()
                order = np.argsort(s["deg"])
                for b in np.array_split(order, 20):
                    Xuse[b] = X[rng.permutation(b)]
            Wp, norm_pred = np.zeros_like(W), np.zeros(len(W))
            norm_small = np.zeros(len(W))
            for f in folds:
                tr = np.setdiff1d(np.arange(len(X)), f)
                # one SVD covers the whole lambda path -- that is the point of
                # the closed form, so never refit inside the sweep
                predict_big, _ = ridge_loo_fit(Xuse[tr], Wn[tr], w[tr])
                pred = predict_big(Xuse[f])
                Wp[f], norm_pred[f] = pred[:, :-1], pred[:, -1]
                predict_small, _ = ridge_loo_fit(s["Xs"][tr], log_norm[tr, None], w[tr])
                norm_small[f] = ((predict_small(s["Xs"][f]).ravel() - log_norm.mean())
                                 / log_norm.std())          # same units as norm_pred
            if tag == "features":      # keep the predictions for the geometry sweep
                np.savez_compressed(PROC / f"{line}_stage5_pred_k{args.k}_{args.only}.npz",
                                    W_pred=Wp.astype(np.float32), W_true=W.astype(np.float32),
                                    H=H.astype(np.float32), Y=Y.astype(np.float32),
                                    norm_pred=(norm_pred * log_norm.std() + log_norm.mean()
                                               ).astype(np.float32),
                                    norm_small=(norm_small * log_norm.std() + log_norm.mean()
                                                ).astype(np.float32), perts=s["perts"])
            rows.append({"line": line, "setting": f"within-line, {tag}",
                         "coef_r": coef_corr(Wp, W), **profile_metrics(Wp, H, Y)})
            print(f"  {line} {tag}: coef_r {rows[-1]['coef_r']:.3f} "
                  f"pdisc {rows[-1]['pdisc']:.4f} col_corr {rows[-1]['col_corr']:.3f}")
        # baseline: the training mean coefficient vector
        Wm = np.repeat(W.mean(0)[None], len(W), axis=0)
        rows.append({"line": line, "setting": "within-line, mean baseline",
                     "coef_r": np.nan, **profile_metrics(Wm, H, Y)})
        print(f"  {line} mean baseline: pdisc {rows[-1]['pdisc']:.4f} "
              f"col_corr {rows[-1]['col_corr']:.3f}")

    # ---- cross-line: fit on K562, predict RPE1 in the K562 basis ----------
    if len(lines) < 2:
        df = pd.DataFrame(rows)
        print("\n" + df.to_string(index=False))
        df.to_csv(REPORTS / f"stage5_k{args.k}_{args.only}.csv", index=False, float_format="%.4f")
        print(f"wrote reports/stage5_k{args.k}_{args.only}.csv")
        return
    a, b = lines
    sa, sb = setups[a], setups[b]
    shared = np.array(sorted(set(sa["perts"]) & set(sb["perts"])))
    ia = np.array([list(sa["perts"]).index(p) for p in shared])
    ib = np.array([list(sb["perts"]).index(p) for p in shared])
    gshared = np.array(sorted(set(sa["genes"]) & set(sb["genes"])))
    ga = np.array([{g: i for i, g in enumerate(sa["genes"])}[g] for g in gshared])
    gb = np.array([{g: i for i, g in enumerate(sb["genes"])}[g] for g in gshared])
    H = sa["H"][:, ga]
    Wb_true = coefficients(sb["Y"][np.ix_(ib, gb)], H)
    w = row_weights(sa["n_cells"])
    train = np.setdiff1d(np.arange(len(sa["X"])), ia)          # never see a shared gene
    ln_a = np.log(np.linalg.norm(sa["Y"], axis=1) + 1e-12)
    Wn_a = np.concatenate([sa["W"], ((ln_a - ln_a.mean()) / ln_a.std())[:, None]], 1)
    predict_big, lam = ridge_loo_fit(sa["X"][train], Wn_a[train], w[train])
    pred_b = predict_big(sb["X"][ib])
    Wb_pred, norm_b = pred_b[:, :-1], pred_b[:, -1] * ln_a.std() + ln_a.mean()
    predict_small, lam_s = ridge_loo_fit(sa["Xs"][train], ln_a[train, None], w[train])
    norm_b_small = predict_small(sb["Xs"][ib]).ravel()
    np.savez_compressed(PROC / f"crossline_stage5_pred_k{args.k}_{args.only}.npz",
                        W_pred=Wb_pred.astype(np.float32), W_true=Wb_true.astype(np.float32),
                        H=H.astype(np.float32), Y=sb["Y"][np.ix_(ib, gb)].astype(np.float32),
                        norm_pred=norm_b.astype(np.float32),
                        norm_small=norm_b_small.astype(np.float32), perts=shared)
    rows.append({"line": f"{a} -> {b}", "setting": "cross-line, held-out genes",
                 "coef_r": coef_corr(Wb_pred, Wb_true),
                 **profile_metrics(Wb_pred, H, sb["Y"][np.ix_(ib, gb)])})
    print(f"  cross-line: coef_r {rows[-1]['coef_r']:.3f} pdisc {rows[-1]['pdisc']:.4f} "
          f"col_corr {rows[-1]['col_corr']:.3f}  (n={len(shared)}, lam={lam:.3g})")
    Wm = np.repeat(Wb_true.mean(0)[None], len(Wb_true), axis=0)
    rows.append({"line": f"{a} -> {b}", "setting": "cross-line, mean baseline",
                 "coef_r": np.nan, **profile_metrics(Wm, H, sb["Y"][np.ix_(ib, gb)])})

    df = pd.DataFrame(rows)
    print("\n" + df.to_string(index=False))
    df.to_csv(REPORTS / f"stage5_k{args.k}_{args.only}.csv", index=False, float_format="%.4f")
    with open(REPORTS / f"stage5_k{args.k}_{args.only}.json", "w") as fh:
        json.dump({"k": args.k, "rows": df.to_dict("records")}, fh, indent=1, default=str)
    print(f"wrote reports/stage5_k{args.k}_{args.only}.csv/json")


if __name__ == "__main__":
    main()
