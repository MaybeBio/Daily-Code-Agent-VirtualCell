"""
Stage 1 -- recover the Jacobian J from interventions (PLAN.md, Stage 1).

The relation being inverted is the steady-state response of a linear system to
a sustained input:

    J R = -P            R[i,k] = logFC of gene i under perturbation k
                        P[i,k] = p_k if gene i is the target of k, else 0

P is unknown: CRISPRi knockdown strength varies per guide. It drops out under
the standard MRA normalisation J[i,i] = -1, which turns the identity into one
ordinary regression per gene -- the reformulation of Borg, Colinge and Ravel
(Bioinformatics 2023):

    for gene i, over every perturbation k that does NOT target gene i:
        sum_{j != i} J[i,j] R[j,k] = R[i,k]

i.e. regress gene i's response profile on the other genes' response profiles,
across perturbations. Every unknown scale factor p_k sits in the equations that
were dropped (k = i), so knockdown efficiency never has to be estimated.

Two estimators of the same object:

  dense    all n-1 genes as predictors, ridge only. Closed form for all rows at
           once: M = (T W R') (R W R' + lam I)^-1 is a regularised inverse of R,
           and J[i,:] = -M[i,:] / M[i,i] applies the normalisation afterwards.
  support  predictors restricted to the signed curated regulators of gene i.
           One small weighted ridge per row. This is the estimator the
           synthetic ablations favour: with a corrupted skeleton the support
           constraint buys variance reduction, not identifiability (PLAN.md,
           Measured findings).

Scope of J. The subsystem is the genes that are BOTH measured and perturbed in
the screen (1,837 in K562_essential). Genes outside it are marginalised, so
this is an effective Jacobian of the reduced system, not the cellular one --
paths through unperturbed genes are folded into the effective edges.

Weighting. Perturbations are weighted by 1/noise(n_k)^2 with noise the measured
counting-noise law from 0b.2 (a * n^b). Genes are optionally rescaled by their
own measured floor SD, so that a gene whose row is mostly noise cannot dominate
another gene's regression; the fit is done in scaled space and mapped back.

Validation is by held-out perturbations: fit J without those columns, then
score the columns of -J^-1 against the measured profiles. Both metrics are
scale-free per column (the unknown p_k cannot be recovered and does not matter).

Run: python -m src.stage1j --synthetic          # estimator self-test first
     python -m src.stage1j --line K562_essential
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

PROC = Path("data/proc")
REPORTS = Path("reports")
FIGS = REPORTS / "figs"
SEED = 0
MIN_CELLS = 20
N_FOLDS = 5
LAM_GRID = [1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0]
MAX_COMPLEX = 60               # a complex larger than this is a catalogue, not a machine
SCREEN_K = 30                  # predictors per row for the data-driven support
CURATED_SIGNED = ("omnipath_signalling", "dorothea")
CURATED_ALL = ("omnipath_signalling", "dorothea", "enzsub", "complexes")
STRATUM_KEY = {"unstratified": "Y_corrected_unstratified",
               "phase3/G1": "Ycorr_phase3/G1", "phase3/S": "Ycorr_phase3/S",
               "phase3/G2M": "Ycorr_phase3/G2M",
               "cycle2/cycling (S+G2M)": "Ycorr_cycle2/cycling (S+G2M)"}
FLOOR_STRATUM = {"unstratified": "unstratified", "phase3/G1": "G1", "phase3/S": "S",
                 "phase3/G2M": "G2M", "cycle2/cycling (S+G2M)": "cycling (S+G2M)"}


# ----------------------------------------------------------------- estimators
def mra_dense(R: np.ndarray, target: np.ndarray, w: np.ndarray, lam: float) -> np.ndarray:
    """J from a ridge-regularised inverse of R, then row-normalised to J[i,i] = -1.

    R is n x m (genes x perturbations), target[k] = row index perturbation k hits.
    """
    n = R.shape[0]
    Rw = R * w                                   # R W
    G = Rw @ R.T + lam * np.eye(n)               # R W R' + lam I
    T = np.zeros((n, R.shape[1]))
    T[target, np.arange(R.shape[1])] = 1.0
    B = (T * w) @ R.T                            # T W R'
    M = np.linalg.solve(G, B.T).T                # B G^-1  (G symmetric)
    d = np.diag(M).copy()
    d[np.abs(d) < 1e-12] = 1e-12
    J = -M / d[:, None]
    np.fill_diagonal(J, -1.0)
    return J


def mra_support(R: np.ndarray, target: np.ndarray, w: np.ndarray, lam: float,
                support: np.ndarray) -> np.ndarray:
    """One weighted ridge per gene, predictors restricted to support[i]."""
    n, m = R.shape
    J = np.zeros((n, n))
    np.fill_diagonal(J, -1.0)
    own = {int(t): k for k, t in enumerate(target)}     # gene -> its own perturbation
    for i in range(n):
        js = np.where(support[i])[0]
        js = js[js != i]
        if len(js) == 0:
            continue
        keep = np.ones(m, dtype=bool)
        if i in own:
            keep[own[i]] = False                        # drop the equation that carries p_i
        X = R[np.ix_(js, keep)]                         # |S| x m'
        y = R[i, keep]
        ww = w[keep]
        A = (X * ww) @ X.T + lam * np.eye(len(js))
        b = np.linalg.solve(A, (X * ww) @ y)
        J[i, js] = b
    return J


def stabilise(J: np.ndarray, margin: float = 0.05) -> tuple[np.ndarray, float, float]:
    """Shift the diagonal until every eigenvalue has real part < -margin."""
    lam_max = float(np.linalg.eigvals(J).real.max())
    shift = 0.0
    if lam_max > -margin:
        shift = lam_max + margin
        J = J - shift * np.eye(len(J))
    return J, lam_max, shift


def predict_R(J: np.ndarray) -> np.ndarray:
    return -np.linalg.inv(J)


# -------------------------------------------------------------------- metrics
def col_corr(R_hat: np.ndarray, R_true: np.ndarray, cols: np.ndarray,
             target: np.ndarray) -> float:
    """Mean Pearson correlation per held-out perturbation, self-effect removed.

    A prediction with no variance (which is what a gene with no regulators in
    the support produces) scores 0, not "skip": dropping those columns would
    report the estimator's score on the subset it happens to cover.
    """
    out = []
    for k in cols:
        g = target[k]
        a, b = R_hat[:, g].copy(), R_true[:, k].copy()
        a[g] = b[g] = 0.0
        if a.std() < 1e-12 or b.std() < 1e-12:
            out.append(0.0)
            continue
        out.append(np.corrcoef(a, b)[0, 1])
    return float(np.mean(out)) if out else float("nan")


def pdisc(R_hat: np.ndarray, R_true: np.ndarray, cols: np.ndarray,
          target: np.ndarray) -> float:
    """Normalised rank of the true profile among all held-out ones. 0.5 = chance."""
    P = np.stack([R_hat[:, target[k]] for k in cols])
    Y = np.stack([R_true[:, k] for k in cols])
    for r, k in enumerate(cols):
        P[r, target[k]] = Y[r, target[k]] = 0.0
    dead = P.std(1) < 1e-12          # no prediction at all -> chance, not perfect
    Pz = (P - P.mean(1, keepdims=True)) / (P.std(1, keepdims=True) + 1e-12)
    Yz = (Y - Y.mean(1, keepdims=True)) / (Y.std(1, keepdims=True) + 1e-12)
    S = Pz @ Yz.T / P.shape[1]
    m = len(cols)
    rank = (S > np.diag(S)[:, None]).sum(1) / (m - 1)
    rank[dead] = 0.5
    return float(np.mean(rank))


# ------------------------------------------------------------------ synthetic
def make_system(n: int, density: float, seed: int):
    rng = np.random.default_rng(seed)
    A = np.zeros((n, n))
    mask = rng.random((n, n)) < density
    np.fill_diagonal(mask, False)
    signs = rng.choice([-1.0, 1.0], size=(n, n), p=[0.45, 0.55])
    A[mask] = signs[mask] * rng.gamma(2.0, 0.35, mask.sum())
    J = A.copy()
    np.fill_diagonal(J, -(1.0 + rng.gamma(2.0, 0.5, n)))
    for _ in range(200):
        lam = np.linalg.eigvals(J).real.max()
        if lam < -0.05:
            break
        J[np.diag_indices(n)] -= (lam + 0.15)
    J = J / -np.diag(J)[:, None]                 # normalise rows to J[i,i] = -1
    return J


def corrupt_support(J: np.ndarray, drop: float, false_rate: float, rng) -> np.ndarray:
    S = np.abs(J) > 1e-12
    np.fill_diagonal(S, False)
    e = np.argwhere(S)
    keep = rng.random(len(e)) > drop
    S2 = np.zeros_like(S)
    S2[e[keep, 0], e[keep, 1]] = True
    n_false = int(false_rate * S.sum())
    ii = rng.integers(0, len(J), n_false)
    jj = rng.integers(0, len(J), n_false)
    S2[ii, jj] = True
    np.fill_diagonal(S2, True)
    return S2


def run_synthetic(n=200, density=0.02, seed=SEED) -> list[dict]:
    """Does the estimator recover a KNOWN J? Run before trusting it on data.

    Three regimes, because they fail differently:
      - full coverage, noiseless: the identity J = -R^-1 must come back exactly.
        This is a correctness test of the implementation, not of the method.
      - partial coverage: fewer perturbations than genes. The dense estimator
        has no identifiability here at all; the support constraint supplies it.
      - noise on R: both degrade, and the question is how fast.
    """
    rng = np.random.default_rng(seed)
    J_true = make_system(n, density, seed)
    R_true = -np.linalg.inv(J_true)
    target = np.arange(n)
    off = ~np.eye(n, dtype=bool)
    sup = corrupt_support(J_true, 0.2, 0.2, rng)
    rows = []
    for lvl in (0.0, 0.05, 0.2):
        R = R_true + lvl * np.abs(R_true).mean() * rng.normal(size=R_true.shape)
        for cover in (1.0, 0.95, 0.9, 0.75, 0.5):
            # held-out columns are removed from the fit and scored; at full
            # coverage nothing is held out, so that row is IN-SAMPLE by
            # construction and is the identifiability check, not a score.
            n_held = int(round(n * (1 - cover)))
            held = np.arange(n)[:n_held]
            train = np.setdiff1d(np.arange(n), held)
            test = held if n_held else np.arange(n)
            w = np.ones(len(train))
            for name, fit in (("dense", lambda l: mra_dense(R[:, train], target[train], w, l)),
                              ("support", lambda l: mra_support(R[:, train], target[train], w, l, sup))):
                best = None
                for lam in (1e-8, 1e-4, 1e-2, 1.0, 100.0):
                    J_hat, lam_max, shift = stabilise(fit(lam))
                    R_hat = predict_R(J_hat)
                    score = col_corr(R_hat, R_true, test, target)
                    if best is None or score > best["col_corr_test"]:
                        best = {"noise": lvl, "coverage": cover, "estimator": name, "lam": lam,
                                "J_max_abs_err": float(np.abs(J_hat - J_true)[off].max()),
                                "J_corr": float(np.corrcoef(J_hat[off], J_true[off])[0, 1]),
                                "col_corr_test": score,
                                "pdisc_test": pdisc(R_hat, R_true, test, target),
                                "eig_max_before_shift": lam_max}
                rows.append(best)
    return rows


# ------------------------------------------------------------------ real data
def build_target(line: str, form: str) -> np.ndarray:
    """Rebuild the target from the cached pseudobulk sums in a chosen form.

    stage1r.py measured that the transform matters more than anything Stage 1
    does downstream: the same cells reproduce at 0.22 as log2 ratios with a 0.1
    pseudocount and at 0.55 with a pseudocount of 5, and centring the level
    across perturbations instead of dividing by a matched control halves the
    replicate pdisc. So the form is an argument, not a constant.
    """
    z = np.load(PROC / f"{line}_strata_0b1.npz", allow_pickle=True)
    c = np.load(PROC / f"{line}_halfsplit_sums.npz")
    expressed = z["expressed"]
    xp = c["pert_sum"].astype(np.float64).sum(1) / np.maximum(c["pert_n"].sum(1), 1)[:, None]
    ntc = c["ntc_sum"].astype(np.float64).sum(1) / np.maximum(c["ntc_n"].sum(1), 1)[:, None]
    ok = c["ntc_n"].sum(1) > 0
    w = c["pert_batch_n"].sum(2)[:, ok].astype(np.float64)
    xc = (w @ ntc[ok]) / np.maximum(w.sum(1, keepdims=True), 1e-12)
    xp, xc = xp[:, expressed], xc[:, expressed]
    if form.startswith("lfc"):
        eps = float(form[3:])
        return np.log2((xp + eps) / (xc + eps)).astype(np.float32)
    if form == "centred":
        lv = np.log1p(xp)
        return (lv - lv.mean(0)).astype(np.float32)
    raise ValueError(form)


def load_R(line: str, stratum: str, gene_scale: str, target_form: str = "stage0b3"):
    z = np.load(PROC / f"{line}_stratified_targets_0b3.npz", allow_pickle=True)
    floor = np.load(PROC / f"{line}_noise_floor_0b2.npz", allow_pickle=True)
    genes = z["var_symbols"].astype(str)
    perts = z["pert_names"].astype(str)
    Y = (z[STRATUM_KEY[stratum]] if target_form == "stage0b3"
         else build_target(line, target_form))          # perturbations x genes
    n_cells = z["n_unstratified"] if stratum == "unstratified" else z[
        "n_" + stratum.replace("Ycorr_", "")]

    # a handful of symbols appear twice in the panel; an ambiguous row cannot be
    # paired with its perturbation, so those genes leave the subsystem entirely
    uniq, counts = np.unique(genes, return_counts=True)
    ambiguous = set(uniq[counts > 1])
    gmap = {}
    for i, g in enumerate(genes):
        if g not in ambiguous:
            gmap.setdefault(g, i)
    in_panel = np.array([p in gmap for p in perts])
    keep_p = (n_cells >= MIN_CELLS) & in_panel & np.isfinite(Y).all(1)
    sub = perts[keep_p]
    gi = np.array([gmap[g] for g in sub])                        # subsystem gene rows
    R = Y[np.ix_(np.where(keep_p)[0], gi)].T.astype(np.float64)  # genes x perturbations
    target = np.arange(len(sub))                                 # column k hits gene k

    # perturbation weights: inverse variance from the measured counting-noise law
    fs = list(floor["strata"].astype(str))
    fi = fs.index(FLOOR_STRATUM[stratum])
    nn, nz = floor["n_cells"].astype(float), floor["noise_median"][fi]
    ok = np.isfinite(nz)
    b, log_a = np.polyfit(np.log(nn[ok]), np.log(nz[ok]), 1)
    noise_k = np.exp(log_a) * n_cells[keep_p].astype(float) ** b
    w = 1.0 / noise_k ** 2
    w = w / w.mean()

    s_gene = np.ones(len(sub))
    if gene_scale == "floor":
        pg = floor["per_gene_sd"][fi, 1]                         # per-gene SD at 80 cells
        s_gene = np.maximum(pg[gi], 1e-3)
    meta = {"line": line, "stratum": stratum, "target_form": target_form,
            "n_genes_subsystem": int(len(sub)),
            "n_ambiguous_symbols_dropped": int(len(ambiguous)),
            "n_perturbations": int(keep_p.sum()), "gene_scale": gene_scale,
            "floor_law_a": float(np.exp(log_a)), "floor_law_b": float(b),
            "median_cells": float(np.median(n_cells[keep_p]))}
    return R, target, w, s_gene, sub, meta


def load_support(genes: np.ndarray, layers: tuple[str, ...]) -> tuple[np.ndarray, dict]:
    """Curated regulators: support[i,j] = j acts on i.

    Signed causal layers first (OmniPath signalling + DoRothEA with a consensus
    direction and a consensus sign); STRING and other unsigned aggregates stay
    out, because the synthetic ablation says a wrong sign is the most expensive
    error available. Two further curated layers are optional and reported
    separately, because this subsystem is essential genes -- ribosome,
    spliceosome, proteasome, polymerases -- which signalling databases barely
    describe:
      enzsub     enzyme -> substrate, directed, curated, sign not used
      complexes  co-membership of a curated complex (CORUM / hu.MAP),
                 symmetric; the strongest available prior for machinery genes
    """
    idx = pd.Index(genes)
    n = len(genes)
    S = np.zeros((n, n), dtype=bool)
    info = {}
    for layer in layers:
        f = PROC / "network" / f"{layer}.parquet"
        if not f.exists():
            info[layer] = "missing"
            continue
        d = pd.read_parquet(f)
        before = int(S.sum())
        if layer in ("omnipath_signalling", "dorothea"):
            d = d[d.consensus_direction & (d.consensus_stimulation | d.consensus_inhibition)]
            si = idx.get_indexer(d.source_genesymbol.astype(str))
            ti = idx.get_indexer(d.target_genesymbol.astype(str))
        elif layer == "enzsub":
            si = idx.get_indexer(d.enzyme_genesymbol.astype(str))
            ti = idx.get_indexer(d.substrate_genesymbol.astype(str))
        elif layer == "complexes":
            si, ti = [], []
            for comp in d.components_genesymbols.astype(str):
                members = idx.get_indexer(pd.Index(comp.split("_")))
                members = np.unique(members[members >= 0])
                if len(members) < 2 or len(members) > MAX_COMPLEX:
                    continue
                a, b = np.meshgrid(members, members)
                si.append(a.ravel()); ti.append(b.ravel())
            si = np.concatenate(si) if si else np.zeros(0, int)
            ti = np.concatenate(ti) if ti else np.zeros(0, int)
        else:
            raise ValueError(layer)
        ok = (np.asarray(si) >= 0) & (np.asarray(ti) >= 0) & (np.asarray(si) != np.asarray(ti))
        S[np.asarray(ti)[ok], np.asarray(si)[ok]] = True
        info[layer] = {"pairs_in_subsystem": int(ok.sum()), "new_edges": int(S.sum()) - before}
    np.fill_diagonal(S, True)
    info["edges_in_subsystem"] = int(S.sum() - n)
    info["genes_with_regulators"] = int((S.sum(1) > 1).sum())
    info["genes_that_regulate_something"] = int((S.sum(0) > 1).sum())
    info["median_regulators_per_gene"] = float(np.median(S.sum(1) - 1))
    return S, info


def screen_support(R_train: np.ndarray, k_top: int) -> np.ndarray:
    """Data-driven support: the k genes whose profiles correlate most with row i.

    Chosen on TRAINING perturbations only. This is the plan's fallback for when
    the curated skeleton does not cover the gene set, and it is the honest
    comparison for the curated prior: same estimator, same number of free
    parameters per row, support learned instead of looked up.
    """
    n = R_train.shape[0]
    Z = R_train - R_train.mean(1, keepdims=True)
    Z /= (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12)
    C = np.abs(Z @ Z.T)
    np.fill_diagonal(C, -1.0)
    S = np.zeros((n, n), dtype=bool)
    take = np.argpartition(-C, k_top, axis=1)[:, :k_top]
    S[np.arange(n)[:, None], take] = True
    np.fill_diagonal(S, True)
    return S


def folds(m: int, k: int, rng) -> list[np.ndarray]:
    idx = rng.permutation(m)
    return [np.sort(f) for f in np.array_split(idx, k)]


def evaluate(R, target, w, s_gene, supports, lam_grid, n_folds, rng, screen_k) -> pd.DataFrame:
    """K-fold over PERTURBATIONS. Each fold refits J without those columns and
    scores the corresponding columns of -J^-1 against what was measured."""
    n, m = R.shape
    Rs = R / s_gene[:, None]                       # fit in floor-scaled space
    rows = []
    for fold, test in enumerate(folds(m, n_folds, rng)):
        train = np.setdiff1d(np.arange(m), test)
        Rt, tt, wt = Rs[:, train], target[train], w[train]
        # baseline: the mean training profile, the same prediction for every
        # held-out perturbation. Its pdisc is 0.5 by construction; its col_corr
        # is the bar any estimator has to clear.
        R_mean = np.repeat(R[:, train].mean(1)[:, None], n, axis=1)
        rows.append({"fold": fold, "estimator": "mean profile", "lam": np.nan,
                     "col_corr": col_corr(R_mean, R, test, target),
                     "pdisc": pdisc(R_mean, R, test, target), "eig_max": np.nan, "shift": np.nan})
        fold_supports = dict(supports)
        fold_supports[f"screened k={screen_k}"] = screen_support(Rt, screen_k)
        for lam in lam_grid:
            fits = [("dense", mra_dense(Rt, tt, wt, lam))]
            fits += [(name, mra_support(Rt, tt, wt, lam, S)) for name, S in fold_supports.items()]
            for name, J in fits:
                J, lam_max, shift = stabilise(J)
                R_hat = s_gene[:, None] * predict_R(J)        # back to measured units
                rows.append({"fold": fold, "estimator": name, "lam": lam,
                             "col_corr": col_corr(R_hat, R, test, target),
                             "pdisc": pdisc(R_hat, R, test, target),
                             "eig_max": lam_max, "shift": shift})
        print(f"  fold {fold + 1}/{n_folds} done", flush=True)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="K562_essential")
    ap.add_argument("--stratum", default="unstratified", choices=list(STRATUM_KEY))
    ap.add_argument("--gene-scale", default="floor", choices=["floor", "none"])
    ap.add_argument("--folds", type=int, default=N_FOLDS)
    ap.add_argument("--screen-k", type=int, default=SCREEN_K)
    ap.add_argument("--target-form", default="stage0b3",
                    help="stage0b3 (the 0b.3 target), lfc<eps> e.g. lfc5, or centred")
    ap.add_argument("--synthetic", action="store_true")
    args = ap.parse_args()
    REPORTS.mkdir(exist_ok=True)
    rng = np.random.default_rng(SEED)

    if args.synthetic:
        df = pd.DataFrame(run_synthetic())
        print(df.to_string(index=False))
        df.to_csv(REPORTS / "stage1j_synthetic.csv", index=False, float_format="%.4f")
        print("wrote reports/stage1j_synthetic.csv")
        return

    R, target, w, s_gene, genes, meta = load_R(args.line, args.stratum, args.gene_scale,
                                               args.target_form)
    supports, meta["network"] = {}, {}
    for name, layers in [("curated signed", CURATED_SIGNED), ("curated + complexes", CURATED_ALL)]:
        S, info = load_support(genes, layers)
        supports[name], meta["network"][name] = S, info
        print(f"[{args.line}/{args.stratum}] {name}: {info['edges_in_subsystem']} edges, "
              f"{info['genes_with_regulators']}/{len(genes)} genes with a regulator, "
              f"{info['genes_that_regulate_something']} that regulate something")
    print(f"  R is {R.shape[0]} genes x {R.shape[1]} perturbations")

    df = evaluate(R, target, w, s_gene, supports, LAM_GRID, args.folds, rng, args.screen_k)
    agg = (df.groupby(["estimator", "lam"], dropna=False)[["col_corr", "pdisc"]]
             .mean().reset_index().sort_values("pdisc"))
    print(agg.to_string(index=False))

    best = agg.iloc[0]
    tag = (f"{args.line}_{args.stratum.replace('/', '-').replace(' ', '')}_"
           f"{args.gene_scale}_{args.target_form}")
    df.to_csv(REPORTS / f"stage1j_{tag}_folds.csv", index=False, float_format="%.4f")
    agg.to_csv(REPORTS / f"stage1j_{tag}_summary.csv", index=False, float_format="%.4f")

    # refit the winner on every perturbation and keep J
    Rs = R / s_gene[:, None]
    if best.estimator == "dense":
        J = mra_dense(Rs, target, w, best.lam)
    else:
        S = (supports[best.estimator] if best.estimator in supports
             else screen_support(Rs, args.screen_k))
        J = mra_support(Rs, target, w, best.lam, S)
    J, lam_max, shift = stabilise(J)
    np.savez_compressed(PROC / f"{args.line}_J_{args.stratum.replace('/', '-').replace(' ', '')}.npz",
                        J=J.astype(np.float32), genes=genes, s_gene=s_gene,
                        estimator=best.estimator, lam=best.lam, shift=shift)
    meta["best"] = {"estimator": best.estimator, "lam": float(best.lam),
                    "col_corr": float(best.col_corr), "pdisc": float(best.pdisc),
                    "eig_max_before_shift": lam_max, "diagonal_shift": shift}
    with open(REPORTS / f"stage1j_{tag}_summary.json", "w") as fh:
        json.dump(meta, fh, indent=1, default=str)
    print(f"best: {best.estimator} lam={best.lam} col_corr={best.col_corr:.4f} "
          f"pdisc={best.pdisc:.4f}\nwrote reports/stage1j_{tag}_*.csv/json and "
          f"data/proc/{args.line}_J_*.npz")


if __name__ == "__main__":
    main()
