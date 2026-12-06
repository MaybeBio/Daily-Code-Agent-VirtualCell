"""Knockdown from natural variation.

A control population already varies in how much of gene g each cell expresses.
Regress every other gene on that variation and extrapolate to the low-g end and
you have an estimate of the knockdown response -- with no perturbation data for
g at all, which is what an unseen target needs.

Evaluated on the Nadig 2024 Jurkat CRISPRi screen, the one line where the same
experiment supplies both the control cells the method reads and the measured
knockdowns it can be scored against (and, as it happens, the line behind the
challenge's context A). The method itself touches only control cells.

    python -m experiments.natvar.natvar --cells 20000 --genes 30
    python -m experiments.natvar.natvar --full --ablation none
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import numpy as np
import scipy.sparse as sp

os.environ.setdefault("OMP_NUM_THREADS", "4")

H5 = Path("data/raw/scperturb/NadigOConner2024_jurkat.h5ad")
PERT_COL = "perturbation"
CONTROL = "control"
OUT = Path("experiments/natvar")

S_GENES = """MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 CENPU
HELLS RFC2 RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45
CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8""".split()
G2M_GENES = """HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO
CENPF TACC3 FAM64A SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP
CDCA3 HN1 CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 KIF23 HMMR AURKA
PSRC1 ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 CENPA""".split()


# --------------------------------------------------------------------------- data
def lognorm(counts: sp.csr_matrix) -> np.ndarray:
    lib = np.asarray(counts.sum(1)).ravel()
    out = counts.multiply(1e4 / np.maximum(lib, 1)[:, None]).toarray().astype(np.float32)
    return np.log1p(out, out=out)


def score_set(Y: np.ndarray, gpos: dict[str, int], names: list[str], nbin: int = 25,
              nctrl: int = 50, rng=np.random.default_rng(0)) -> np.ndarray:
    """Seurat-style signature score: the set's mean minus the mean of
    expression-bin-matched control genes, which is what scanpy's
    score_genes_cell_cycle does and all this needs from it."""
    idx = np.array([gpos[g] for g in names if g in gpos])
    if len(idx) == 0:
        return np.zeros(len(Y), np.float32)
    mean = Y.mean(0)
    order = np.argsort(mean)
    rank = np.empty(len(mean), int)
    rank[order] = np.arange(len(mean))
    edges = np.linspace(0, len(mean), nbin + 1).astype(int)
    ctrl = []
    for i in idx:
        b = np.searchsorted(edges, rank[i], side="right") - 1
        pool = order[edges[b]:edges[b + 1]]
        if len(pool):
            ctrl.append(rng.choice(pool, size=min(nctrl, len(pool)), replace=False))
    ctrl = np.unique(np.concatenate(ctrl)) if ctrl else idx
    return (Y[:, idx].mean(1) - Y[:, ctrl].mean(1)).astype(np.float32)


def cycle_phase(Y: np.ndarray, gpos: dict) -> np.ndarray:
    """G1 / S / G2M per cell from the two signature scores, no PCA involved."""
    s_, g2 = score_set(Y, gpos, S_GENES), score_set(Y, gpos, G2M_GENES)
    ph = np.zeros(len(Y), np.int8)                       # 0 = G1
    ph[(s_ > g2) & (s_ > 0)] = 1                         # S
    ph[(g2 >= s_) & (g2 > 0)] = 2                        # G2M
    return ph


def confounders_nopca(Y: np.ndarray, lib: np.ndarray, gpos: dict) -> np.ndarray:
    """The same idea without the principal components: depth and cycle only.
    The PCA step is both the expensive one and, per the ablations, the one that
    takes the signal with it, so it is worth having a version without it."""
    Z = np.column_stack([np.log(np.maximum(lib, 1)),
                         score_set(Y, gpos, S_GENES), score_set(Y, gpos, G2M_GENES)])
    Z = (Z - Z.mean(0)) / (Z.std(0) + 1e-9)
    return Z.astype(np.float32)


def confounders(Y: np.ndarray, lib: np.ndarray, gpos: dict, n_pc: int) -> np.ndarray:
    v = Y.var(0)
    hvg = np.argsort(-v)[:2000]
    C = Y[:, hvg] - Y[:, hvg].mean(0)
    _, _, Vt = np.linalg.svd(C, full_matrices=False)
    pcs = C @ Vt[:n_pc].T
    Z = np.column_stack([np.log(np.maximum(lib, 1)), pcs,
                         score_set(Y, gpos, S_GENES), score_set(Y, gpos, G2M_GENES)])
    Z = (Z - Z.mean(0)) / (Z.std(0) + 1e-9)
    return Z.astype(np.float32)


def residualize(Y: np.ndarray, Z: np.ndarray) -> np.ndarray:
    """Remove the confounders from every gene, keeping each gene's mean so the
    values stay on the log1p scale the extrapolation target is defined on."""
    Zc = np.column_stack([np.ones(len(Z), np.float32), Z])
    beta, *_ = np.linalg.lstsq(Zc, Y, rcond=None)
    beta[0] = 0.0                                   # keep the intercept, drop only Z
    return Y - Zc @ beta


# ------------------------------------------------------------------- the estimator
def natvar_batch(Yres: np.ndarray, gis: list[int], n_bins: int, kd_frac: float,
                 min_frac_nonzero: float = 0.05, frac_nz: np.ndarray | None = None):
    """All targets at once.

    The weighted slope reduces to one contrast vector per target, because
    sum_b w_b dx_b = 0 leaves slope_j = (sum_i dx_bin(i) Y_ij) / sxx. Stacking
    those contrasts turns the whole sweep into a single matrix product, which
    is what makes a run over two thousand targets possible at all.
    """
    n = Yres.shape[0]
    edges = np.linspace(0, n, n_bins + 1).astype(int)
    w = np.diff(edges).astype(np.float64)
    keep, C, meta = [], [], []
    for gi in gis:
        x = Yres[:, gi]
        # the rule is about detection in the RAW data; residuals are signed
        fz = frac_nz[gi] if frac_nz is not None else (x > 0).mean()
        if fz < min_frac_nonzero:
            continue
        order = np.argsort(x)
        xb = np.array([x[order[edges[b]:edges[b + 1]]].mean() for b in range(n_bins)])
        xbar = (w * xb).sum() / w.sum()
        dx = xb - xbar
        sxx = (w * dx * dx).sum()
        c = np.empty(n, np.float32)
        for b in range(n_bins):
            c[order[edges[b]:edges[b + 1]]] = dx[b]
        x_kd = np.log1p(kd_frac * np.expm1(x).mean())
        C.append(c / max(sxx, 1e-12))
        keep.append(gi)
        meta.append((x_kd - xbar, x_kd - x.mean(), float(sxx), float(fz)))
    if not keep:
        return [], np.zeros((0, Yres.shape[1]), np.float32), []
    S = np.asarray(C) @ Yres                       # slopes: n_keep x n_genes
    D = S * np.array([m[0] for m in meta])[:, None]
    for i, gi in enumerate(keep):
        D[i, gi] = meta[i][1]
    return keep, D.astype(np.float32), [(m[2], m[3]) for m in meta]


def natvar_batch_strata(Y: np.ndarray, gis: list[int], strata: np.ndarray, n_bins: int,
                        kd_frac: float, min_frac_nonzero: float = 0.05,
                        frac_nz: np.ndarray | None = None):
    """Condition on the confounders instead of projecting them out.

    Cells are split into strata matched on sequencing depth and cycle phase;
    the regression is run inside each stratum and the slopes are pooled by
    their own sxx. Between-stratum differences -- which is what depth and cycle
    mostly are -- never enter the comparison, while the within-stratum
    covariation that residualisation also removed is kept. No PCA anywhere.
    """
    n = Y.shape[0]
    codes = np.unique(strata)
    keep, C, meta = [], [], []
    for gi in gis:
        x = Y[:, gi]
        fz = frac_nz[gi] if frac_nz is not None else (x > 0).mean()
        if fz < min_frac_nonzero:
            continue
        c = np.zeros(n, np.float32)
        sxx_tot, num_kd, den_w = 0.0, 0.0, 0.0
        for s_ in codes:
            idx = np.where(strata == s_)[0]
            if len(idx) < n_bins * 5:
                continue
            xs = x[idx]
            order = idx[np.argsort(xs)]
            edges = np.linspace(0, len(idx), n_bins + 1).astype(int)
            w = np.diff(edges).astype(np.float64)
            xb = np.array([x[order[edges[b]:edges[b + 1]]].mean() for b in range(n_bins)])
            xbar = (w * xb).sum() / w.sum()
            dx = xb - xbar
            sxx_tot += (w * dx * dx).sum()
            for b in range(n_bins):
                c[order[edges[b]:edges[b + 1]]] = dx[b]
            x_kd_s = np.log1p(kd_frac * np.expm1(xs).mean())
            num_kd += len(idx) * (x_kd_s - xbar)
            den_w += len(idx)
        if sxx_tot <= 0 or den_w == 0:
            continue
        C.append(c / sxx_tot)
        keep.append(gi)
        x_kd = np.log1p(kd_frac * np.expm1(x).mean())
        meta.append((num_kd / den_w, x_kd - x.mean(), float(sxx_tot), float(fz)))
    if not keep:
        return [], np.zeros((0, Y.shape[1]), np.float32), []
    S = np.asarray(C) @ Y
    D = S * np.array([m[0] for m in meta])[:, None]
    for i, gi in enumerate(keep):
        D[i, gi] = meta[i][1]
    return keep, D.astype(np.float32), [(m[2], m[3]) for m in meta]


def natvar_delta(Yres: np.ndarray, gi: int, n_bins: int, kd_frac: float,
                 min_frac_nonzero: float = 0.05):
    x = Yres[:, gi]
    if (x > 0).mean() < min_frac_nonzero:
        return None
    order = np.argsort(x)
    edges = np.linspace(0, len(x), n_bins + 1).astype(int)
    xb = np.empty(n_bins, np.float64)
    yb = np.empty((n_bins, Yres.shape[1]), np.float64)
    w = np.empty(n_bins, np.float64)
    for b in range(n_bins):
        sel = order[edges[b]:edges[b + 1]]
        w[b] = len(sel)
        xb[b] = x[sel].mean()
        yb[b] = Yres[sel].mean(0)
    wsum = w.sum()
    xbar = (w * xb).sum() / wsum
    ybar = (w[:, None] * yb).sum(0) / wsum
    dx = xb - xbar
    sxx = (w * dx * dx).sum()
    slope = (w[:, None] * dx[:, None] * (yb - ybar)).sum(0) / max(sxx, 1e-12)
    x_kd = np.log1p(kd_frac * np.expm1(x).mean())
    delta = slope * (x_kd - xbar)
    delta[gi] = x_kd - x.mean()                     # the knockdown itself is imposed
    r2 = float((w * (slope[gi] * dx) ** 2).sum() / max((w * (yb[:, gi] - ybar[gi]) ** 2).sum(), 1e-12))
    return delta.astype(np.float32), r2


# ---------------------------------------------------------------------- evaluation
def pearson_top(pred: np.ndarray, true: np.ndarray, gi: int, k: int = 200) -> float:
    m = np.ones(len(true), bool)
    m[gi] = False
    idx = np.argsort(-np.abs(true * m))[:k]
    a, b = pred[idx], true[idx]
    if a.std() < 1e-12 or b.std() < 1e-12:
        return np.nan
    return float(np.corrcoef(a, b)[0, 1])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", type=int, default=20000)
    ap.add_argument("--genes", type=int, default=30)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--n-bins", type=int, default=30)
    ap.add_argument("--n-pc", type=int, default=5)
    ap.add_argument("--kd-frac", type=float, default=0.15)
    ap.add_argument("--no-residualize", action="store_true")
    ap.add_argument("--z-mode", default="pca", choices=["pca", "nopca", "none"],
                    help="which confounders to residualise out: the full set with principal "
                         "components, depth and cycle only, or nothing")
    ap.add_argument("--stratify", type=int, default=0,
                    help="instead of residualising, run the regression inside strata matched on "
                         "depth (this many library-size bins) and cycle phase, and pool the "
                         "slopes. No PCA is computed in this mode.")
    ap.add_argument("--tag", default="base")
    ap.add_argument("--min-pert-cells", type=int, default=80)
    args = ap.parse_args()

    import anndata as ad
    A = ad.read_h5ad(H5, backed="r")
    pert = A.obs[PERT_COL].astype(str).to_numpy()
    genes = A.var_names.astype(str).to_numpy()
    gpos = {g: i for i, g in enumerate(genes)}

    rng = np.random.default_rng(0)
    ctrl_rows = np.where(pert == CONTROL)[0]
    if not args.full and len(ctrl_rows) > args.cells:
        ctrl_rows = np.sort(rng.choice(ctrl_rows, args.cells, replace=False))
    counts = sp.csr_matrix(A[ctrl_rows].to_memory().X)
    Y = lognorm(counts)
    lib = np.asarray(counts.sum(1)).ravel()
    raw_nz = counts                      # the detection rule reads the raw counts
    del counts
    print(f"controls: {Y.shape[0]} cells x {Y.shape[1]} genes")

    strata = None
    if args.stratify:
        q = np.quantile(np.log(np.maximum(lib, 1)), np.linspace(0, 1, args.stratify + 1)[1:-1])
        depth = np.digitize(np.log(np.maximum(lib, 1)), q)
        strata = depth * 3 + cycle_phase(Y, gpos)
        Yres = Y
        u, cnt = np.unique(strata, return_counts=True)
        print(f"  stratified: {len(u)} strata (depth x phase), sizes {cnt.min()}-{cnt.max()}; no PCA")
    elif args.no_residualize or args.z_mode == "none":
        Yres = Y
        print("  residualize: OFF")
    elif args.z_mode == "nopca":
        Z = confounders_nopca(Y, lib, gpos)
        Yres = residualize(Y, Z)
        print(f"  residualize: {Z.shape[1]} confounders (log lib, S, G2M) -- no PCA")
    else:
        Z = confounders(Y, lib, gpos, args.n_pc)
        Yres = residualize(Y, Z)
        print(f"  residualize: {Z.shape[1]} confounders (log lib, {args.n_pc} PC, S, G2M)")

    # training genes: perturbations with enough cells, measurable in the panel
    from collections import Counter
    cnt = Counter(pert[pert != CONTROL])
    cand = [g for g, n in cnt.most_common() if n >= args.min_pert_cells and g in gpos]
    if not args.full:
        cand = cand[:args.genes]
    print(f"  training genes: {len(cand)}")

    rows = np.sort(np.concatenate([np.where(pert == g)[0] for g in cand]))
    Xp = sp.csr_matrix(A[rows].to_memory().X)
    Yp = lognorm(Xp)
    del Xp
    pos = {r: i for i, r in enumerate(rows)}
    ctrl_mean = Yres.mean(0)

    frac_nz = np.asarray((raw_nz > 0).sum(0)).ravel() / raw_nz.shape[0]
    if strata is not None:
        keep, D, meta = natvar_batch_strata(Yres, [gpos[g] for g in cand], strata,
                                            args.n_bins, args.kd_frac, frac_nz=frac_nz)
    else:
        keep, D, meta = natvar_batch(Yres, [gpos[g] for g in cand], args.n_bins, args.kd_frac,
                                     frac_nz=frac_nz)
    kept = {gi: i for i, gi in enumerate(keep)}
    recs = []
    for g in cand:
        gi = gpos[g]
        if gi not in kept:
            continue
        sel = [pos[r] for r in np.where(pert == g)[0]]
        true = Yp[sel].mean(0) - ctrl_mean
        sxx_g, fz_g = meta[kept[gi]]
        recs.append(dict(gene=g, n_cells=len(sel), sxx=sxx_g, frac_nz=fz_g, pred=D[kept[gi]],
                         true=true, expr=float(ctrl_mean[gi]), gi=gi))
    del Yp
    print(f"  usable: {len(recs)} genes")

    P = np.stack([r["pred"] for r in recs])
    T = np.stack([r["true"] for r in recs])
    n = len(recs)
    rows_out = []
    for i, r in enumerate(recs):
        others = np.setdiff1d(np.arange(n), [i])
        mean_delta = T[others].mean(0)                       # leave-one-out baseline
        num = float((P[others] * T[others]).sum())
        den = float((P[others] ** 2).sum())
        scale = num / max(den, 1e-12)                        # leave-one-out calibration
        cal = scale * P[i]
        best_a, best_r = 0.0, -2.0
        for a in np.linspace(0, 1, 11):
            rr = pearson_top(a * cal + (1 - a) * mean_delta, T[i], r["gi"])
            if np.isfinite(rr) and rr > best_r:
                best_a, best_r = a, rr
        combo = 0.5 * cal + 0.5 * mean_delta
        rows_out.append(dict(
            gene=r["gene"], n_cells=r["n_cells"], expr=r["expr"], sxx=r["sxx"],
            frac_nz=r["frac_nz"], scale=scale,
            natvar_raw=pearson_top(P[i], T[i], r["gi"]),
            natvar_cal=pearson_top(cal, T[i], r["gi"]),
            baseline_mean=pearson_top(mean_delta, T[i], r["gi"]),
            combo=pearson_top(combo, T[i], r["gi"]),
            best_alpha=best_a, best_alpha_r=best_r,
            mae_zero=float(np.abs(T[i]).mean()),
            mae_natvar=float(np.abs(cal - T[i]).mean()),
            mae_mean=float(np.abs(mean_delta - T[i]).mean()),
        ))

    import pandas as pd
    d = pd.DataFrame(rows_out)
    OUT.mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / f"results_{args.tag}.csv", index=False)
    cols = ["natvar_raw", "natvar_cal", "baseline_mean", "combo"]
    print(f"\n[{args.tag}] Pearson on the top-200 DE genes, {len(d)} genes")
    print(d[cols].describe().loc[["mean", "50%"]].round(4).to_string())
    print(f"  MAE over all genes: zero {d.mae_zero.mean():.4f}  "
          f"natvar_cal {d.mae_natvar.mean():.4f}  mean-delta {d.mae_mean.mean():.4f}")
    print(f"  median best alpha {d.best_alpha.median():.2f} -> r {d.best_alpha_r.median():.4f}")
    if len(d) > 4:
        print(f"  natvar_cal vs control expression: rho "
              f"{d[['natvar_cal','expr']].corr(method='spearman').iloc[0,1]:.3f}"
              f" | vs the binned spread sxx: rho {d[['natvar_cal','sxx']].corr(method='spearman').iloc[0,1]:.3f}"
              f" | vs the non-zero fraction: rho {d[['natvar_cal','frac_nz']].corr(method='spearman').iloc[0,1]:.3f}")
    json.dump({k: float(v) for k, v in d[cols].median().items()},
              open(OUT / f"summary_{args.tag}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
