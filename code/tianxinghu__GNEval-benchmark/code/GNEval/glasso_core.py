"""Network construction: graphical lasso and correlation thresholding."""
import numpy as np
import pandas as pd

from inverse_covariance import QuicGraphicalLasso, quic


# ── partial-correlation (graphical-lasso) networks ───────────────────────────

def precision_to_partial_corr(precision: np.ndarray) -> np.ndarray:
    precision = np.asarray(precision, dtype=float)
    d = np.sqrt(np.diag(precision))
    outer_d = np.outer(d, d)
    partial = np.zeros_like(precision, dtype=float)
    mask = outer_d > 0
    partial[mask] = -precision[mask] / outer_d[mask]
    np.fill_diagonal(partial, 1.0)
    return partial


def get_all_edges_from_partial(partial_corr: np.ndarray, gene_names: list) -> pd.DataFrame:
    """Upper-triangle nonzero partial-correlation edges, ranked by |strength|."""
    n = partial_corr.shape[0]
    gene_arr = np.array(gene_names)
    i_idx, j_idx = np.triu_indices(n, k=1)
    values = partial_corr[i_idx, j_idx]
    mask = values != 0
    i_idx, j_idx, values = i_idx[mask], j_idx[mask], values[mask]
    df = pd.DataFrame({
        "gene1": gene_arr[i_idx],
        "gene2": gene_arr[j_idx],
        "partial_corr": values,
        "abs_partial_corr": np.abs(values),
    })
    df["pair"] = [tuple(sorted((g1, g2))) for g1, g2 in zip(df["gene1"], df["gene2"])]
    df = df.sort_values("abs_partial_corr", ascending=False).reset_index(drop=True)
    df["rank"] = np.arange(1, len(df) + 1)
    return df


def prepare_corr_for_glasso(S: np.ndarray) -> np.ndarray:
    """Clean a co-expression matrix into a symmetric, unit-diagonal, finite correlation matrix."""
    S = np.asarray(S, dtype=float).copy()
    S = 0.5 * (S + S.T)
    S = np.nan_to_num(S, nan=0.0, posinf=0.0, neginf=0.0)
    off = ~np.eye(S.shape[0], dtype=bool)
    S[off] = np.clip(S[off], -0.999, 0.999)
    np.fill_diagonal(S, 1.0)
    return S


def density_sweep(fit_at_lam, target_density: float,
                  lam_grid=(0.5, 0.35, 0.25, 0.18, 0.12, 0.08, 0.05),
                  max_bisect: int = 4):
    """Coarse grid + bisection over lam to hit ~target_density."""
    results = []                                       # (lam, density, precision)
    for lam in lam_grid:
        Theta, dens = fit_at_lam(lam, warm=True)
        results.append((lam, dens, Theta))
        print(f"      lam={lam:.3f}  density={dens:.4f}")
        if dens >= target_density:
            break

    if len(results) >= 2:
        (lam_hi, d_hi, _), (lam_lo, d_lo, _) = results[-2], results[-1]
        if target_density and abs(d_lo - target_density) / target_density > 0.10:
            for _ in range(max_bisect):
                lam_mid = 0.5 * (lam_hi + lam_lo)
                Theta, dens = fit_at_lam(lam_mid, warm=False)
                results.append((lam_mid, dens, Theta))
                print(f"      [fine] lam={lam_mid:.3f}  density={dens:.4f}")
                if dens < target_density:
                    lam_hi = lam_mid
                else:
                    lam_lo = lam_mid
                if target_density and abs(dens - target_density) / target_density < 0.05:
                    break

    best_lam, best_d, best_T = min(results, key=lambda r: abs(r[1] - target_density))
    return best_T, float(best_lam), float(best_d)


def glasso_data_to_density(model_input: np.ndarray, target_density: float,
                           tol: float = 1e-4, max_iter: int = 200):
    """Graphical lasso on a (n_dims x n_genes) data matrix, sweeping lam to ~target_density."""
    p = model_input.shape[1]
    state = {"Theta0": None, "Sigma0": None}

    def fit_at_lam(lam, warm=True):
        kwargs = dict(lam=float(lam), init_method="corrcoef", tol=tol, max_iter=max_iter)
        if warm and state["Theta0"] is not None:
            kwargs.update(Theta0=state["Theta0"], Sigma0=state["Sigma0"])
        m = QuicGraphicalLasso(**kwargs).fit(model_input)
        if warm:
            state["Theta0"], state["Sigma0"] = m.precision_, m.covariance_
        nnz = int((np.abs(m.precision_) > 1e-8).sum() - p)
        return m.precision_, nnz / (p * (p - 1))

    best_T, best_lam, best_d = density_sweep(fit_at_lam, target_density)
    return best_T, precision_to_partial_corr(best_T), best_lam, best_d


def glasso_corr_to_density(S: np.ndarray, target_density: float,
                           tol: float = 1e-4, max_iter: int = 200):
    """Graphical lasso on a precomputed correlation matrix via skggm's quic."""
    S = prepare_corr_for_glasso(S)
    p = S.shape[0]
    state = {"Theta0": None, "Sigma0": None}

    def fit_at_lam(lam, warm=True):
        kwargs = dict(tol=tol, max_iter=max_iter)
        if warm and state["Theta0"] is not None:
            kwargs.update(Theta0=state["Theta0"], Sigma0=state["Sigma0"])
        out = quic(S, lam=float(lam), **kwargs)
        Theta, Sigma = out[0], out[1]
        if warm:
            state["Theta0"], state["Sigma0"] = Theta, Sigma
        nnz = int((np.abs(Theta) > 1e-8).sum() - p)
        return Theta, nnz / (p * (p - 1))

    best_T, best_lam, best_d = density_sweep(fit_at_lam, target_density)
    return best_T, precision_to_partial_corr(best_T), best_lam, best_d


# ── marginal Pearson-correlation networks (comparison.py) ────────────────────

def gene_pearson_corr(model_input: np.ndarray) -> np.ndarray:
    """Gene-gene Pearson correlation in embedding space."""
    corr = np.corrcoef(model_input, rowvar=False)
    corr = np.nan_to_num(corr, nan=0.0)
    np.fill_diagonal(corr, 1.0)
    return corr


def threshold_to_density(corr: np.ndarray, target_density: float):
    """Zero |corr| below the threshold giving ~target_density edges."""
    p = corr.shape[0]
    iu = np.triu_indices(p, k=1)
    abs_off = np.abs(corr[iu])
    threshold = float(np.quantile(abs_off, 1.0 - target_density))
    keep = np.abs(corr) >= threshold
    out = np.where(keep, corr, 0.0)
    np.fill_diagonal(out, 1.0)
    nnz = (np.abs(out) > 1e-8).sum() - p
    density = nnz / (p * (p - 1))
    return out, threshold, float(density)


def get_all_edges_from_corr(corr: np.ndarray, gene_names: list) -> pd.DataFrame:
    """Upper-triangle nonzero Pearson-correlation edges, sorted by |strength|."""
    n = corr.shape[0]
    gene_arr = np.array(gene_names)
    i_idx, j_idx = np.triu_indices(n, k=1)
    values = corr[i_idx, j_idx]
    mask = values != 0
    i_idx, j_idx, values = i_idx[mask], j_idx[mask], values[mask]
    df = pd.DataFrame({
        "gene1": gene_arr[i_idx],
        "gene2": gene_arr[j_idx],
        "pearson_corr": values,
        "abs_pearson_corr": np.abs(values),
    })
    df["pair"] = [tuple(sorted((g1, g2))) for g1, g2 in zip(df["gene1"], df["gene2"])]
    df = df.sort_values("abs_pearson_corr", ascending=False).reset_index(drop=True)
    df["rank"] = np.arange(1, len(df) + 1)
    return df
